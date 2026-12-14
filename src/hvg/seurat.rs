use crate::Matrix;

use crate::Result;
use crate::hvg::{HVGResult, tie_break};

use crate::stats::{Moments, nonzero_gene_moments};
use crate::types::Gene;

/// Single-batch Scanpy 1.11.5 Seurat flavor with an explicit top-N cutoff.
pub(super) fn run(matrix: &Matrix, top_n: usize, bins: usize) -> Result<HVGResult> {
    let moments = nonzero_gene_moments(matrix, |value| f64::from(value).exp_m1());
    run_moments(moments, matrix.n_cells(), top_n, bins, false, None)
}

pub(super) fn run_moments(
    genes: Vec<Moments>,
    n_cells: usize,
    top_n: usize,
    bins: usize,
    filter_unexpressed: bool,
    gene_ids: Option<&[Gene]>,
) -> Result<HVGResult> {
    if bins == 0 {
        return Err(crate::Error::invalid("hvg_bins must be > 0"));
    }

    if n_cells == 0 {
        return Err(crate::Error::invalid("n_cells is zero"));
    }
    // The moments are on the original linear scale. Add implicit zeros analytically.
    let mut selection_means = Vec::with_capacity(genes.len());
    let mut variances = Vec::with_capacity(genes.len());
    let mut dispersions = Vec::with_capacity(genes.len());
    let mut excluded = Vec::with_capacity(genes.len());
    for gene in genes {
        excluded.push(filter_unexpressed && gene.count() == 0);
        let gene = gene
            .with_zeros(n_cells)
            .ok_or_else(|| crate::Error::invalid("gene has more stored entries than cells"))?;
        let mean = gene.mean().unwrap_or_default();
        let variance = gene.sample_variance().unwrap_or_default();
        if !mean.is_finite() || !variance.is_finite() || variance > f64::from(f32::MAX) {
            return Err(crate::Error::invalid(
                "Seurat dispersion moments exceed the supported range",
            ));
        }
        let safe_mean = if mean == 0.0 { 1e-12 } else { mean };
        selection_means.push(safe_mean.ln_1p());
        variances.push(variance as f32);
        dispersions.push(if variance > 0.0 {
            (variance / safe_mean).ln()
        } else {
            f64::NAN
        });
    }

    let (minimum, maximum) = selection_means
        .iter()
        .zip(&excluded)
        .filter_map(|(&mean, &excluded)| (!excluded).then_some(mean))
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(min, max), mean| {
            (min.min(mean), max.max(mean))
        });
    let bin = |mean: f64| {
        if minimum == maximum {
            return 0;
        }
        let position = (mean - minimum) / (maximum - minimum) * bins as f64;
        (position.ceil() as usize).saturating_sub(1).min(bins - 1)
    };
    let mut groups = vec![Moments::default(); bins];
    for ((&mean, &dispersion), &excluded) in selection_means.iter().zip(&dispersions).zip(&excluded)
    {
        if dispersion.is_finite() && !excluded {
            groups[bin(mean)].push(dispersion);
        }
    }

    let scores: Vec<_> = selection_means
        .iter()
        .zip(&dispersions)
        .map(|(&mean, &dispersion)| {
            let group = groups[bin(mean)];
            if !dispersion.is_finite() {
                f64::NAN
            } else if group.count() == 1 {
                if dispersion == 0.0 { f64::NAN } else { 1.0 }
            } else {
                (dispersion - group.mean().unwrap_or_default())
                    / group.sample_variance().unwrap_or(f64::NAN).sqrt()
            }
        })
        .collect();

    // Scanpy includes all genes tied at the boundary.
    let mut ranked: Vec<_> = scores
        .iter()
        .copied()
        .enumerate()
        .filter(|(_, score)| score.is_finite())
        .collect();
    ranked.sort_unstable_by(|a, b| {
        b.1.total_cmp(&a.1)
            .then_with(|| tie_break(gene_ids, a.0, b.0))
    });
    let mut result = HVGResult::from_moments(
        with_excluded_zeros(selection_means, &excluded),
        variances,
        with_excluded_zeros(dispersions, &excluded),
    );
    if let Some(cutoff) = top_n.min(ranked.len()).checked_sub(1).map(|i| ranked[i].1) {
        result.assign_ranks(
            ranked
                .into_iter()
                .take_while(|(_, score)| *score >= cutoff)
                .map(|(gene, _)| gene),
        );
    }
    result.zscores = Some(with_excluded_zeros(scores, &excluded));
    Ok(result)
}

fn with_excluded_zeros(values: Vec<f64>, excluded: &[bool]) -> Vec<f32> {
    values
        .into_iter()
        .zip(excluded)
        .map(|(value, &excluded)| if excluded { 0.0 } else { value as f32 })
        .collect()
}
