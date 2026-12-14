use crate::Matrix;

use crate::error::{Error, Result};
use crate::stats::nonzero_gene_moments;

/// Per-gene population mean and variance, including implicit zeros.
pub fn gene_mean_variance(matrix: &Matrix) -> Result<(Vec<f32>, Vec<f32>)> {
    if matrix.n_cells() == 0 {
        return Err(Error::invalid("n_cells is zero"));
    }

    summarize_population(nonzero_gene_moments(matrix, f64::from), matrix.n_cells())
}

pub(super) fn summarize_population(
    moments: Vec<crate::stats::Moments>,
    n_cells: usize,
) -> Result<(Vec<f32>, Vec<f32>)> {
    let mut means = Vec::with_capacity(moments.len());
    let mut variances = Vec::with_capacity(moments.len());
    for gene in moments {
        let gene = gene
            .with_zeros(n_cells)
            .ok_or_else(|| Error::invalid("gene has more stored entries than cells"))?;
        means.push(gene.mean().unwrap_or_default() as f32);
        variances.push(gene.population_variance().unwrap_or_default() as f32);
    }
    Ok((means, variances))
}
