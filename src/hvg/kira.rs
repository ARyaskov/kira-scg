use crate::error::{Error, Result};
use crate::hvg::{HVGResult, loess, select_top_indices};
use crate::types::Gene;

/// Fit a linear trend in log-mean and log-variance space and rank positive residuals.
pub fn run_kira_hvg(means: Vec<f32>, variances: Vec<f32>, top_n: usize) -> Result<HVGResult> {
    run(means, variances, top_n, None)
}

pub(super) fn run(
    means: Vec<f32>,
    variances: Vec<f32>,
    top_n: usize,
    genes: Option<&[Gene]>,
) -> Result<HVGResult> {
    if means.len() != variances.len() {
        return Err(Error::invalid("HVG mean and variance lengths differ"));
    }
    let dispersions = means
        .iter()
        .zip(&variances)
        .map(|(&mean, &variance)| if mean > 0.0 { variance / mean } else { 0.0 })
        .collect();
    let points = means
        .iter()
        .zip(&variances)
        .enumerate()
        .filter(|&(_, (&mean, &variance))| {
            mean.is_finite() && variance.is_finite() && mean > 0.0 && variance > 0.0
        })
        .map(|(gene, (&mean, &variance))| (gene, f64::from(mean).ln(), f64::from(variance).ln()))
        .collect::<Vec<_>>();
    let neighbors = ((points.len() as f64 * 0.3).round() as usize).max(5);
    let fitted = loess::fit(points, neighbors, 1, means.len());
    let residuals = fitted
        .into_iter()
        .zip(&variances)
        .map(|(prediction, &variance)| {
            if prediction.is_finite() {
                let observed = f64::from(variance).ln();
                let residual = observed - prediction;
                let tolerance = 32.0 * f64::EPSILON * observed.abs().max(prediction.abs()).max(1.0);
                if residual.abs() <= tolerance {
                    0.0
                } else {
                    residual as f32
                }
            } else {
                f32::NEG_INFINITY
            }
        })
        .collect::<Vec<_>>();
    let (highly_variable, highly_variable_rank) =
        select_top_indices(&residuals, top_n, |score| score > 0.0, genes);
    Ok(HVGResult {
        highly_variable,
        highly_variable_rank,
        residuals: Some(residuals),
        ..HVGResult::from_moments(means, variances, dispersions)
    })
}
