use crate::stats::{Moments, cell_entries};
use crate::types::{Dataset, RawCounts};
use crate::{Error, Result};

use super::{HVGResult, batch::moments_for, loess, tie_break};

pub(super) fn run(
    dataset: &Dataset,
    top_n: usize,
    batches: Option<&[Vec<usize>]>,
    interpolated: bool,
) -> Result<HVGResult> {
    if !dataset.expression().scale.is_raw() {
        return Err(Error::invalid("Seurat v3 HVG requires raw counts"));
    }
    let counts = dataset
        .raw_counts()
        .ok_or_else(|| Error::invalid("Seurat v3 HVG requires retained raw counts"))?;
    if let RawCounts::Real(values) = counts
        && values.iter().any(|value| value.fract() != 0.0)
    {
        return Err(Error::invalid(
            "Seurat v3 HVG requires integral count values",
        ));
    }
    let value = |position: usize| match counts {
        RawCounts::Integer(values) => values[position] as f64,
        RawCounts::Real(values) => f64::from(values[position]),
    };

    let n_genes = dataset.n_genes();
    let mut combined = vec![Moments::default(); n_genes];
    let mut normalized_sum = vec![0.0; n_genes];
    let mut ranks = vec![Vec::new(); n_genes];
    let mut record_batch = |moments: Vec<Moments>, normalized: Vec<f64>| {
        let mut ranked = (0..n_genes)
            .filter(|&gene| normalized[gene] > 0.0)
            .collect::<Vec<_>>();
        let compare = |&a: &usize, &b: &usize| {
            if interpolated {
                // Rank on the exported score scale. Equal scores keep input
                // feature order, independent of identifiers and ULP noise.
                (normalized[b] as f32)
                    .total_cmp(&(normalized[a] as f32))
                    .then(a.cmp(&b))
            } else {
                normalized[b]
                    .total_cmp(&normalized[a])
                    .then_with(|| tie_break(Some(dataset.genes()), a, b))
            }
        };
        if top_n < ranked.len() {
            ranked.select_nth_unstable_by(top_n, compare);
            ranked.truncate(top_n);
        }
        ranked.sort_unstable_by(compare);
        for (rank, gene) in ranked.into_iter().enumerate() {
            ranks[gene].push(rank as u32);
        }
        for ((acc, sum), (moments, score)) in combined
            .iter_mut()
            .zip(&mut normalized_sum)
            .zip(moments.into_iter().zip(normalized))
        {
            acc.merge(moments);
            *sum += score;
        }
    };
    let batch_count = if let Some(batches) = batches {
        for cells in batches {
            let (moments, normalized) = scores_for(
                dataset,
                cells.iter().copied(),
                cells.len(),
                value,
                interpolated,
            )?;
            record_batch(moments, normalized);
        }
        batches.len()
    } else {
        let n_cells = dataset.n_cells();
        let (moments, normalized) = scores_for(dataset, 0..n_cells, n_cells, value, interpolated)?;
        record_batch(moments, normalized);
        1
    };

    let mut means = Vec::with_capacity(n_genes);
    let mut variances = Vec::with_capacity(n_genes);
    let mut dispersions = Vec::with_capacity(n_genes);
    for values in combined {
        let mean = values.mean().unwrap_or_default();
        let variance = values.sample_variance().unwrap_or_default();
        if variance > f64::from(f32::MAX) {
            return Err(Error::invalid("Seurat v3 count variance exceeds f32 range"));
        }
        means.push(mean as f32);
        variances.push(variance as f32);
        dispersions.push(if mean > 0.0 {
            (variance / mean) as f32
        } else {
            0.0
        });
    }
    let mut result = HVGResult::from_moments(means, variances, dispersions);
    result.variances_norm = Some(
        normalized_sum
            .into_iter()
            .map(|sum| (sum / batch_count as f64) as f32)
            .collect(),
    );
    let counts = ranks
        .iter()
        .map(|ranks| ranks.len() as u32)
        .collect::<Vec<_>>();
    let median = ranks
        .iter_mut()
        .map(|ranks| median_rank(ranks))
        .collect::<Vec<_>>();
    let mut order = (0..n_genes)
        .filter(|&gene| counts[gene] != 0)
        .collect::<Vec<_>>();
    order.sort_unstable_by(|&a, &b| {
        median[a]
            .total_cmp(&median[b])
            .then(counts[b].cmp(&counts[a]))
            .then_with(|| tie_break(Some(dataset.genes()), a, b))
    });
    result.assign_ranks(order.into_iter().take(top_n));
    result.highly_variable_nbatches = batches.is_some().then_some(counts);
    result.batch_rank = Some(median.into_iter().map(|rank| rank as f32).collect());
    Ok(result)
}

fn scores_for(
    dataset: &Dataset,
    cells: impl Iterator<Item = usize> + Clone,
    n_cells: usize,
    value: impl Fn(usize) -> f64 + Copy,
    interpolated: bool,
) -> Result<(Vec<Moments>, Vec<f64>)> {
    if n_cells < 2 {
        return Err(Error::invalid(
            "Seurat v3 HVG requires at least two cells per batch",
        ));
    }
    let mut moments = moments_for(dataset, cells.clone(), value);
    let detections = moments
        .iter()
        .map(|values| values.count())
        .collect::<Vec<_>>();
    let mut points = Vec::new();
    for (gene, values) in moments.iter_mut().enumerate() {
        *values = values
            .with_zeros(n_cells)
            .ok_or_else(|| Error::invalid("gene has more stored entries than cells"))?;
        let mean = values.mean().unwrap_or_default();
        let variance = values.sample_variance().unwrap_or_default();
        if mean > 0.0 && variance > 0.0 {
            // Raw integral counts with the same sum must share one LOESS
            // predictor, even when Welford updates arrived in different orders.
            let count_mean = if interpolated {
                values.sum().round() / n_cells as f64
            } else {
                mean
            };
            points.push((gene, count_mean.log10(), variance.log10()));
        }
    }

    let neighbors = (points.len() as f64 * 0.3) as usize;
    let expected = loess::fit_surface(points, neighbors.max(4), 2, moments.len(), interpolated);
    let root_cells = (n_cells as f64).sqrt();
    let scaled = expected
        .into_iter()
        .zip(&moments)
        .map(|(log_variance, values)| {
            let std = 10.0f64.powf(0.5 * log_variance);
            if log_variance.is_finite() && (!std.is_finite() || std <= 0.0) {
                return Err(Error::invalid(
                    "Seurat v3 fitted deviation exceeds f64 range",
                ));
            }
            Ok((values.mean().unwrap_or_default(), std))
        })
        .collect::<Result<Vec<_>>>()?;
    let mut normalized = vec![0.0; moments.len()];
    for cell in cells {
        for (gene, position) in cell_entries(dataset.matrix(), cell) {
            let (mean, std) = scaled[gene];
            if std.is_finite() && std > 0.0 {
                let z = ((value(position) - mean) / std).min(root_cells);
                normalized[gene] += z * z;
            }
        }
    }
    for (gene, score) in normalized.iter_mut().enumerate() {
        let (mean, std) = scaled[gene];
        if std.is_finite() && std > 0.0 {
            let zero = mean / std;
            *score =
                (*score + zero * zero * (n_cells - detections[gene]) as f64) / (n_cells - 1) as f64;
        }
        if !score.is_finite() || *score > f64::from(f32::MAX) {
            return Err(Error::invalid(
                "Seurat v3 normalized variance exceeds f32 range",
            ));
        }
    }
    Ok((moments, normalized))
}

fn median_rank(values: &mut [u32]) -> f64 {
    if values.is_empty() {
        return f64::NAN;
    }
    values.sort_unstable();
    let upper = values.len() / 2;
    let lower = (values.len() - 1) / 2;
    (f64::from(values[lower]) + f64::from(values[upper])) * 0.5
}
