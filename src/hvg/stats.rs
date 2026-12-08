use kira_scio::SoaCscMatrix;

use crate::error::{Error, Result};
use crate::stats::nonzero_gene_moments;

/// Per-gene population mean and variance, including implicit zeros.
pub fn gene_mean_variance(matrix: &SoaCscMatrix) -> Result<(Vec<f32>, Vec<f32>)> {
    if matrix.n_cells() == 0 {
        return Err(Error::invalid("n_cells is zero"));
    }

    let mut means = Vec::with_capacity(matrix.n_genes());
    let mut variances = Vec::with_capacity(matrix.n_genes());
    for gene in nonzero_gene_moments(matrix, f64::from) {
        let gene = gene
            .with_zeros(matrix.n_cells())
            .ok_or_else(|| Error::invalid("gene has more stored entries than cells"))?;
        means.push(gene.mean().unwrap_or_default() as f32);
        variances.push(gene.population_variance().unwrap_or_default() as f32);
    }
    Ok((means, variances))
}
