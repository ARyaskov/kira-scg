//! Legacy centered randomized PCA entry point.

use crate::hvg::HVGResult;
use crate::pca::{OperatorPcaConfig, PCAConfig, PCAResult, operator};
use crate::scale::{ScaledExpression, ScalingConfig};
use crate::types::Dataset;
use crate::{Error, Result};

pub fn run_randomized_pca(
    dataset: &Dataset,
    hvg: &HVGResult,
    config: PCAConfig,
) -> Result<PCAResult> {
    config.requested_width()?;
    if dataset.n_cells() < 2 {
        return Err(Error::invalid("PCA requires at least two cells"));
    }
    if hvg.highly_variable.len() != dataset.n_genes() {
        return Err(Error::invalid("HVG mask length does not match dataset"));
    }
    let genes: Vec<_> = hvg
        .highly_variable
        .iter()
        .enumerate()
        .filter_map(|(gene, &keep)| keep.then_some(gene))
        .collect();
    if genes.is_empty() {
        return Err(Error::invalid("no HVGs selected"));
    }
    let projection = ScaledExpression::new(
        dataset.matrix(),
        &genes,
        ScalingConfig {
            center: true,
            scale: false,
            clip_max: None,
        },
    )?;
    Ok(operator::run(
        &projection,
        &genes,
        OperatorPcaConfig {
            pca: config,
            seed: 0x5EED_5EED,
            exact: false,
            weight_scores: true,
            memory_budget_bytes: usize::MAX,
        },
        true,
        false,
    )?
    .pca)
}
