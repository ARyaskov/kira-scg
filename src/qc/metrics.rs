use kira_scio::SoaCscMatrix;

use crate::error::{Error, Result};
use crate::stats::cell_entries;
use crate::types::{Dataset, Gene};

pub struct CellQC {
    pub n_counts: Vec<f64>,
    pub n_genes: Vec<u32>,
    pub pct_mt: Vec<f32>,
}

pub struct GeneQC {
    pub n_cells: Vec<u32>,
}

/// Per-cell `n_counts`, expressed-gene count, and mitochondrial fraction.
pub fn compute_cell_qc(matrix: &SoaCscMatrix, genes: &[Gene]) -> Result<CellQC> {
    compute_cell_qc_with(matrix, genes, |i| f64::from(matrix.values()[i]))
}

pub(crate) fn compute_dataset_cell_qc(dataset: &Dataset) -> Result<CellQC> {
    match dataset.integer_counts() {
        Some(counts) => {
            compute_cell_qc_with(dataset.matrix(), dataset.genes(), |i| counts[i] as f64)
        }
        None => compute_cell_qc(dataset.matrix(), dataset.genes()),
    }
}

fn compute_cell_qc_with(
    matrix: &SoaCscMatrix,
    genes: &[Gene],
    value: impl Fn(usize) -> f64 + Sync,
) -> Result<CellQC> {
    if matrix.n_genes() != genes.len() {
        return Err(Error::invalid("gene metadata length mismatch"));
    }
    let n_cells = matrix.n_cells();
    let mito_flags: Vec<bool> = genes.iter().map(|g| g.is_mito).collect();

    let mut n_counts = vec![0f64; n_cells];
    let mut n_genes = vec![0u32; n_cells];
    let mut pct_mt = vec![0f32; n_cells];

    let col_ptr = matrix.col_ptr();
    let mito_flags = mito_flags.as_slice();

    let work = |c: usize, out_counts: &mut f64, out_n_genes: &mut u32, out_pct: &mut f32| {
        let start = col_ptr[c] as usize;
        let end = col_ptr[c + 1] as usize;
        let mut sum = 0f64;
        let mut mt_sum = 0f64;
        for (r, position) in cell_entries(matrix, c) {
            let v = value(position);
            sum += v;
            if mito_flags[r] {
                mt_sum += v;
            }
        }
        *out_counts = sum;
        *out_n_genes = (end - start) as u32;
        *out_pct = if sum > 0.0 {
            (mt_sum / sum) as f32
        } else {
            0.0
        };
    };

    #[cfg(feature = "threads")]
    {
        use rayon::prelude::*;
        n_counts
            .par_iter_mut()
            .zip(n_genes.par_iter_mut())
            .zip(pct_mt.par_iter_mut())
            .enumerate()
            .for_each(|(c, ((a, b), d))| work(c, a, b, d));
    }
    #[cfg(not(feature = "threads"))]
    {
        for c in 0..n_cells {
            work(c, &mut n_counts[c], &mut n_genes[c], &mut pct_mt[c]);
        }
    }

    Ok(CellQC {
        n_counts,
        n_genes,
        pct_mt,
    })
}

/// Per-gene count of cells with a non-zero entry.
pub fn compute_gene_qc(matrix: &SoaCscMatrix) -> Result<GeneQC> {
    compute_gene_qc_for_cells(matrix, None)
}

pub(crate) fn compute_gene_qc_for_cells(
    matrix: &SoaCscMatrix,
    keep_cells: Option<&[bool]>,
) -> Result<GeneQC> {
    if keep_cells.is_some_and(|keep| keep.len() != matrix.n_cells()) {
        return Err(Error::invalid("cell mask length does not match CSC"));
    }
    let keep = |&cell: &usize| keep_cells.is_none_or(|mask| mask[cell]);
    let n_genes = matrix.n_genes();
    if n_genes > u32::MAX as usize {
        return Err(Error::invalid("n_genes exceeds u32::MAX"));
    }
    let n_cells = matrix.n_cells();
    let col_ptr = matrix.col_ptr();
    let row_idx = matrix.row_idx();

    #[cfg(feature = "threads")]
    let n_cells_per_gene: Vec<u32> = {
        use rayon::prelude::*;
        (0..n_cells)
            .into_par_iter()
            .filter(keep)
            .fold(
                || vec![0u32; n_genes],
                |mut hist, c| {
                    let start = col_ptr[c] as usize;
                    let end = col_ptr[c + 1] as usize;
                    for &r in &row_idx[start..end] {
                        hist[r as usize] = hist[r as usize].saturating_add(1);
                    }
                    hist
                },
            )
            .reduce(
                || vec![0u32; n_genes],
                |mut a, b| {
                    for (x, y) in a.iter_mut().zip(b.iter()) {
                        *x = x.saturating_add(*y);
                    }
                    a
                },
            )
    };

    #[cfg(not(feature = "threads"))]
    let n_cells_per_gene: Vec<u32> = {
        let mut n_cells_per_gene = vec![0u32; n_genes];
        for c in (0..n_cells).filter(keep) {
            let start = col_ptr[c] as usize;
            let end = col_ptr[c + 1] as usize;
            for &r in &row_idx[start..end] {
                n_cells_per_gene[r as usize] = n_cells_per_gene[r as usize].saturating_add(1);
            }
        }
        n_cells_per_gene
    };

    Ok(GeneQC {
        n_cells: n_cells_per_gene,
    })
}
