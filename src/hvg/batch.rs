use crate::stats::{Moments, cell_entries};
use crate::types::Dataset;
use crate::{Error, Result};

use super::{
    HVGMode, HVGResult, run_dispersion as run_moment_dispersion, seurat, stats, tie_break,
};

pub(super) fn partition(
    dataset: &Dataset,
    batch_key: Option<&str>,
) -> Result<Option<Vec<Vec<usize>>>> {
    let Some(batch_key) = batch_key else {
        return Ok(None);
    };
    let assignments = dataset.cell_metadata().group_by(&[batch_key], 1)?;
    let mut batches = assignments
        .groups()
        .iter()
        .map(|group| Vec::with_capacity(group.size))
        .collect::<Vec<_>>();
    for (cell, group) in assignments.iter().enumerate() {
        let group = group.ok_or_else(|| {
            Error::invalid(format!(
                "missing HVG batch label in {batch_key} for cell {}",
                dataset.cells()[cell].id
            ))
        })?;
        batches[group].push(cell);
    }
    // A category dictionary can use a different order after a tool rewrites H5AD.
    let mut named = assignments.groups().iter().zip(batches).collect::<Vec<_>>();
    named.sort_unstable_by(|a, b| a.0.labels.cmp(&b.0.labels));
    Ok(Some(named.into_iter().map(|(_, cells)| cells).collect()))
}

pub(super) fn moments_for(
    dataset: &Dataset,
    cells: impl Iterator<Item = usize>,
    value: impl Fn(usize) -> f64,
) -> Vec<Moments> {
    let mut moments = vec![Moments::default(); dataset.n_genes()];
    for cell in cells {
        for (gene, position) in cell_entries(dataset.matrix(), cell) {
            moments[gene].push(value(position));
        }
    }
    moments
}

pub(super) fn run_dispersion(
    dataset: &Dataset,
    mode: HVGMode,
    top_n: usize,
    bins: usize,
    log_factor: f64,
    batches: &[Vec<usize>],
) -> Result<HVGResult> {
    let n_genes = dataset.n_genes();
    let mut combined = vec![BatchAccumulator::default(); n_genes];
    for cells in batches {
        let values = dataset.matrix().values();
        let gene_ids = Some(dataset.genes());
        let result = if matches!(mode, HVGMode::ScanpySeurat) {
            let moments = moments_for(dataset, cells.iter().copied(), |position| {
                (f64::from(values[position]) * log_factor).exp_m1()
            });
            seurat::run_moments(moments, cells.len(), top_n, bins, true, gene_ids)?
        } else {
            let moments = moments_for(dataset, cells.iter().copied(), |position| {
                f64::from(values[position])
            });
            let (means, variances) = stats::summarize_population(moments, cells.len())?;
            run_moment_dispersion(means, variances, mode, top_n, bins, gene_ids)?
        };
        let scores = result
            .zscores
            .as_ref()
            .or(result.residuals.as_ref())
            .expect("dispersion modes return a score for every gene");

        for (gene, acc) in combined.iter_mut().enumerate() {
            acc.means.push(f64::from(result.means[gene]));
            acc.variances.push(f64::from(result.variances[gene]));
            if result.dispersions[gene].is_finite() {
                acc.dispersions.push(f64::from(result.dispersions[gene]));
            }
            if scores[gene].is_finite() {
                acc.scores.push(f64::from(scores[gene]));
                acc.eligible |= result.variances[gene] > 0.0;
            }
            acc.selected += u32::from(result.highly_variable[gene]);
        }
    }
    let means = mean_column(&combined, |acc| acc.means);
    let variances = mean_column(&combined, |acc| acc.variances);
    let dispersions = mean_column(&combined, |acc| acc.dispersions);
    let scores = mean_column(&combined, |acc| acc.scores);
    let mut ranked = (0..n_genes)
        .filter(|&gene| {
            combined[gene].eligible
                && (!matches!(mode, HVGMode::Kira) || combined[gene].selected > 0)
        })
        .collect::<Vec<_>>();
    ranked.sort_unstable_by(|&a, &b| {
        combined[b]
            .selected
            .cmp(&combined[a].selected)
            .then_with(|| scores[b].total_cmp(&scores[a]))
            .then_with(|| tie_break(Some(dataset.genes()), a, b))
    });

    let mut result = HVGResult::from_moments(means, variances, dispersions);
    result.highly_variable_nbatches = Some(combined.iter().map(|acc| acc.selected).collect());
    result.assign_ranks(ranked.into_iter().take(top_n));
    if matches!(mode, HVGMode::Kira) {
        result.residuals = Some(scores);
    } else {
        result.zscores = Some(scores);
    }
    Ok(result)
}

#[derive(Clone, Copy, Default)]
struct BatchAccumulator {
    means: Moments,
    variances: Moments,
    dispersions: Moments,
    scores: Moments,
    selected: u32,
    eligible: bool,
}

fn mean_column(
    combined: &[BatchAccumulator],
    column: impl Fn(&BatchAccumulator) -> Moments,
) -> Vec<f32> {
    combined
        .iter()
        .map(|acc| column(acc).mean().map_or(f32::NAN, |value| value as f32))
        .collect()
}
