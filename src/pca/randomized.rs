use rand::SeedableRng;
use rand_distr::{Distribution, Normal};

use crate::error::{Error, Result};
use crate::hvg::HVGResult;
use crate::pca::blas;
use crate::pca::{PCAConfig, PCAResult};
use crate::sparse::SparseCSC;
use crate::types::Dataset;

pub fn run_randomized_pca(
    dataset: &Dataset,
    hvg: &HVGResult,
    config: PCAConfig,
    threads_enabled: bool,
) -> Result<PCAResult> {
    let (x_row, hvg_indices, hvg_means) = build_hvg_dense(dataset, hvg)?;
    if hvg_indices.is_empty() {
        return Err(Error::invalid("no HVGs selected"));
    }

    let n_cells = dataset.matrix.n_cols;
    let n_hvg = hvg_indices.len();

    let mut x_row = x_row;
    center_rows(&mut x_row, n_cells, n_hvg, &hvg_means, threads_enabled);

    let x_col = row_to_col_major(&x_row, n_cells, n_hvg);

    let mut k = config.components + config.oversample;
    k = k.min(n_hvg).min(n_cells);
    if k == 0 {
        return Err(Error::invalid("pca components must be > 0"));
    }
    let n_components = config.components.min(k);

    blas::set_blas_threads_to_one();

    let omega = gaussian_matrix(n_hvg, k);
    let mut y = vec![0f32; n_cells * k];

    blas::sgemm(
        cblas::Layout::ColumnMajor,
        cblas::Transpose::None,
        cblas::Transpose::None,
        n_cells as i32,
        k as i32,
        n_hvg as i32,
        1.0,
        &x_col,
        n_cells as i32,
        &omega,
        n_hvg as i32,
        0.0,
        &mut y,
        n_cells as i32,
    );

    for _ in 0..config.power_iters {
        let mut z = vec![0f32; n_hvg * k];
        blas::sgemm(
            cblas::Layout::ColumnMajor,
            cblas::Transpose::Trans,
            cblas::Transpose::None,
            n_hvg as i32,
            k as i32,
            n_cells as i32,
            1.0,
            &x_col,
            n_cells as i32,
            &y,
            n_cells as i32,
            0.0,
            &mut z,
            n_hvg as i32,
        );
        blas::sgemm(
            cblas::Layout::ColumnMajor,
            cblas::Transpose::None,
            cblas::Transpose::None,
            n_cells as i32,
            k as i32,
            n_hvg as i32,
            1.0,
            &x_col,
            n_cells as i32,
            &z,
            n_hvg as i32,
            0.0,
            &mut y,
            n_cells as i32,
        );
    }

    let mut q = y;
    let mut tau = blas::geqrf(n_cells as i32, k as i32, &mut q, n_cells as i32);
    blas::orgqr(
        n_cells as i32,
        k as i32,
        k as i32,
        &mut q,
        n_cells as i32,
        &mut tau,
    );

    let mut b = vec![0f32; k * n_hvg];
    blas::sgemm(
        cblas::Layout::ColumnMajor,
        cblas::Transpose::Trans,
        cblas::Transpose::None,
        k as i32,
        n_hvg as i32,
        n_cells as i32,
        1.0,
        &q,
        n_cells as i32,
        &x_col,
        n_cells as i32,
        0.0,
        &mut b,
        k as i32,
    );

    let mut s = vec![0f32; k];
    let mut u_hat = vec![0f32; k * k];
    let mut vt = vec![0f32; k * n_hvg];
    blas::gesdd(
        b'S',
        k as i32,
        n_hvg as i32,
        &mut b,
        k as i32,
        &mut s,
        &mut u_hat,
        k as i32,
        &mut vt,
        k as i32,
    );

    let mut u_small = vec![0f32; k * n_components];
    for col in 0..n_components {
        let src = col * k;
        let dst = col * k;
        u_small[dst..dst + k].copy_from_slice(&u_hat[src..src + k]);
    }

    let mut scores_col = vec![0f32; n_cells * n_components];
    blas::sgemm(
        cblas::Layout::ColumnMajor,
        cblas::Transpose::None,
        cblas::Transpose::None,
        n_cells as i32,
        n_components as i32,
        k as i32,
        1.0,
        &q,
        n_cells as i32,
        &u_small,
        k as i32,
        0.0,
        &mut scores_col,
        n_cells as i32,
    );

    for comp in 0..n_components {
        let sigma = s[comp];
        for row in 0..n_cells {
            scores_col[comp * n_cells + row] *= sigma;
        }
    }

    let scores = col_to_row_major(&scores_col, n_cells, n_components);

    let mut components = vec![0f32; n_components * n_hvg];
    for comp in 0..n_components {
        let src = comp * n_hvg;
        let dst = comp * n_hvg;
        components[dst..dst + n_hvg].copy_from_slice(&vt[src..src + n_hvg]);
    }

    let denom = (n_cells as f32 - 1.0).max(1.0);
    let mut explained_variance = vec![0f32; n_components];
    for i in 0..n_components {
        explained_variance[i] = (s[i] * s[i]) / denom;
    }

    Ok(PCAResult {
        components,
        scores,
        explained_variance,
    })
}

fn build_hvg_dense(dataset: &Dataset, hvg: &HVGResult) -> Result<(Vec<f32>, Vec<usize>, Vec<f32>)> {
    let n_genes = dataset.matrix.n_rows;
    let n_cells = dataset.matrix.n_cols;
    if hvg.highly_variable.len() != n_genes {
        return Err(Error::invalid("HVG mask length mismatch"));
    }
    if hvg.means.len() != n_genes {
        return Err(Error::invalid("HVG means length mismatch"));
    }

    let mut hvg_indices = Vec::new();
    for (i, &hv) in hvg.highly_variable.iter().enumerate() {
        if hv {
            hvg_indices.push(i);
        }
    }
    let n_hvg = hvg_indices.len();
    let mut map = vec![-1i32; n_genes];
    for (new_idx, &old_idx) in hvg_indices.iter().enumerate() {
        map[old_idx] = new_idx as i32;
    }

    let mut hvg_means = vec![0f32; n_hvg];
    for (new_idx, &old_idx) in hvg_indices.iter().enumerate() {
        hvg_means[new_idx] = hvg.means[old_idx];
    }

    let mut x = vec![0f32; n_cells * n_hvg];
    let col_ptr = &dataset.matrix.col_ptr;
    let row_idx = &dataset.matrix.row_idx;
    let values = &dataset.matrix.values;
    for c in 0..n_cells {
        let start = col_ptr[c] as usize;
        let end = col_ptr[c + 1] as usize;
        let base = c * n_hvg;
        for i in start..end {
            let r = row_idx[i] as usize;
            let mapped = map[r];
            if mapped >= 0 {
                let idx = base + mapped as usize;
                x[idx] += values[i];
            }
        }
    }

    Ok((x, hvg_indices, hvg_means))
}

fn center_rows(x: &mut [f32], n_rows: usize, n_cols: usize, means: &[f32], threads: bool) {
    #[cfg(feature = "threads")]
    if threads {
        use rayon::prelude::*;
        x.par_chunks_mut(n_cols).for_each(|row| {
            for (v, m) in row.iter_mut().zip(means.iter()) {
                *v -= *m;
            }
        });
        return;
    }

    #[cfg(not(feature = "threads"))]
    {
        let _ = threads;
    }

    for r in 0..n_rows {
        let row = &mut x[r * n_cols..(r + 1) * n_cols];
        for (v, m) in row.iter_mut().zip(means.iter()) {
            *v -= *m;
        }
    }
}

fn gaussian_matrix(rows: usize, cols: usize) -> Vec<f32> {
    let normal = Normal::new(0.0, 1.0).unwrap();
    let mut rng = rand::rngs::StdRng::seed_from_u64(0x5EED_5EED);
    let mut out = vec![0f32; rows * cols];
    for v in out.iter_mut() {
        *v = normal.sample(&mut rng) as f32;
    }
    out
}

fn row_to_col_major(x: &[f32], rows: usize, cols: usize) -> Vec<f32> {
    let mut out = vec![0f32; rows * cols];
    for r in 0..rows {
        let row = &x[r * cols..(r + 1) * cols];
        for c in 0..cols {
            out[c * rows + r] = row[c];
        }
    }
    out
}

fn col_to_row_major(x: &[f32], rows: usize, cols: usize) -> Vec<f32> {
    let mut out = vec![0f32; rows * cols];
    for c in 0..cols {
        for r in 0..rows {
            out[r * cols + c] = x[c * rows + r];
        }
    }
    out
}
