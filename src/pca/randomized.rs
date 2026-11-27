//! Randomized PCA via faer (Halko et al. 2011): Y=X·Ω → QR → B=Qᵀ·X → SVD(B).
//! Power iterations re-orthonormalize after each round for stability.

use faer::linalg::matmul::matmul;
use faer::linalg::solvers::Svd;
use faer::{Accum, Mat, Par};
use rand::SeedableRng;
use rand_distr::{Distribution, Normal};

use crate::error::{Error, Result};
use crate::hvg::HVGResult;
use crate::pca::{PCAConfig, PCAResult};
use crate::types::Dataset;

pub fn run_randomized_pca(
    dataset: &Dataset,
    hvg: &HVGResult,
    config: PCAConfig,
    threads_enabled: bool,
) -> Result<PCAResult> {
    let (hvg_indices, hvg_means) = collect_hvg_indices_and_means(hvg)?;
    if hvg_indices.is_empty() {
        return Err(Error::invalid("no HVGs selected"));
    }

    let n_cells = dataset.n_cells();
    let n_hvg = hvg_indices.len();
    let par = make_par(threads_enabled);

    let x = build_centered_hvg_matrix(dataset, &hvg_indices, &hvg_means);

    let mut k = config.components + config.oversample;
    k = k.min(n_hvg).min(n_cells);
    if k == 0 {
        return Err(Error::invalid("pca components must be > 0"));
    }
    let n_components = config.components.min(k);

    let omega = gaussian_matrix(n_hvg, k);

    let mut y = Mat::<f32>::zeros(n_cells, k);
    matmul(
        y.as_mut(),
        Accum::Replace,
        x.as_ref(),
        omega.as_ref(),
        1.0,
        par,
    );

    for _ in 0..config.power_iters {
        let mut z = Mat::<f32>::zeros(n_hvg, k);
        matmul(
            z.as_mut(),
            Accum::Replace,
            x.as_ref().transpose(),
            y.as_ref(),
            1.0,
            par,
        );
        let z_orth = orthonormalize(&z)
            .ok_or_else(|| Error::linalg("pca:power-iter:qr-z", "QR factorization failed"))?;
        matmul(
            y.as_mut(),
            Accum::Replace,
            x.as_ref(),
            z_orth.as_ref(),
            1.0,
            par,
        );
        y = orthonormalize(&y)
            .ok_or_else(|| Error::linalg("pca:power-iter:qr-y", "QR factorization failed"))?;
    }

    let q = orthonormalize(&y)
        .ok_or_else(|| Error::linalg("pca:final-qr", "QR factorization failed"))?;

    let mut b = Mat::<f32>::zeros(k, n_hvg);
    matmul(
        b.as_mut(),
        Accum::Replace,
        q.as_ref().transpose(),
        x.as_ref(),
        1.0,
        par,
    );

    let svd = Svd::new(b.as_ref()).map_err(|e| Error::linalg("pca:svd", format!("{e:?}")))?;
    let u_hat = svd.U();
    let s_diag = svd.S();
    let vt = svd.V().transpose();

    let u_small = u_hat.subcols(0, n_components);
    let mut scores_mat = Mat::<f32>::zeros(n_cells, n_components);
    matmul(
        scores_mat.as_mut(),
        Accum::Replace,
        q.as_ref(),
        u_small,
        1.0,
        par,
    );

    let denom = (n_cells as f32 - 1.0).max(1.0);
    let mut explained_variance = vec![0f32; n_components];
    for j in 0..n_components {
        let sigma = s_diag[j];
        explained_variance[j] = sigma * sigma / denom;
        for i in 0..n_cells {
            scores_mat[(i, j)] *= sigma;
        }
    }

    let scores = mat_to_row_major(&scores_mat);
    let components = matref_to_row_major(vt.subrows(0, n_components));

    Ok(PCAResult {
        components,
        scores,
        explained_variance,
    })
}

#[inline]
#[cfg(feature = "threads")]
fn make_par(threads_enabled: bool) -> Par {
    if threads_enabled {
        Par::rayon(0)
    } else {
        Par::Seq
    }
}

#[inline]
#[cfg(not(feature = "threads"))]
fn make_par(_threads_enabled: bool) -> Par {
    Par::Seq
}

fn collect_hvg_indices_and_means(hvg: &HVGResult) -> Result<(Vec<usize>, Vec<f32>)> {
    if hvg.highly_variable.len() != hvg.means.len() {
        return Err(Error::invalid("HVG mask / means length mismatch"));
    }
    let indices: Vec<usize> = hvg
        .highly_variable
        .iter()
        .enumerate()
        .filter_map(|(i, &v)| v.then_some(i))
        .collect();
    let means: Vec<f32> = indices.iter().map(|&i| hvg.means[i]).collect();
    Ok((indices, means))
}

/// Dense `(n_cells × n_hvg)` HVG-centered view built directly from the CSC.
fn build_centered_hvg_matrix(
    dataset: &Dataset,
    hvg_indices: &[usize],
    hvg_means: &[f32],
) -> Mat<f32> {
    let n_cells = dataset.n_cells();
    let n_genes = dataset.n_genes();
    let n_hvg = hvg_indices.len();

    let mut gene_to_hvg = vec![u32::MAX; n_genes];
    for (new_idx, &old_idx) in hvg_indices.iter().enumerate() {
        gene_to_hvg[old_idx] = new_idx as u32;
    }

    // Seed with -mean so adding the sparse value yields the centered cell.
    let mut mat = Mat::<f32>::from_fn(n_cells, n_hvg, |_, j| -hvg_means[j]);

    let col_ptr = &dataset.matrix().col_ptr;
    let row_idx = &dataset.matrix().row_idx;
    let values = &dataset.matrix().values;

    for c in 0..n_cells {
        let start = col_ptr[c];
        let end = col_ptr[c + 1];
        for i in start..end {
            let g = row_idx[i];
            let mapped = gene_to_hvg[g];
            if mapped != u32::MAX {
                mat[(c, mapped as usize)] += values[i];
            }
        }
    }
    mat
}

fn orthonormalize(m: &Mat<f32>) -> Option<Mat<f32>> {
    Some(m.qr().compute_thin_Q())
}

fn gaussian_matrix(rows: usize, cols: usize) -> Mat<f32> {
    let normal = Normal::new(0.0, 1.0).expect("N(0,1) is well-defined");
    let mut rng = rand::rngs::StdRng::seed_from_u64(0x5EED_5EED);
    Mat::from_fn(rows, cols, |_, _| normal.sample(&mut rng) as f32)
}

fn mat_to_row_major(m: &Mat<f32>) -> Vec<f32> {
    let r = m.nrows();
    let c = m.ncols();
    let mut out = vec![0f32; r * c];
    for i in 0..r {
        for j in 0..c {
            out[i * c + j] = m[(i, j)];
        }
    }
    out
}

fn matref_to_row_major(m: faer::MatRef<'_, f32>) -> Vec<f32> {
    let r = m.nrows();
    let c = m.ncols();
    let mut out = vec![0f32; r * c];
    for i in 0..r {
        for j in 0..c {
            out[i * c + j] = m[(i, j)];
        }
    }
    out
}
