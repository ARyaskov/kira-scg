use crate::error::{Error, Result};
use crate::hvg::{HVGResult, select_top_indices};
use crate::types::Gene;

/// Log-mean binning + within-bin z-score of dispersion; top `top_n`.
pub fn run_scanpy_hvg(
    means: Vec<f32>,
    variances: Vec<f32>,
    top_n: usize,
    bins: usize,
) -> Result<HVGResult> {
    run(means, variances, top_n, bins, None)
}

pub(super) fn run(
    means: Vec<f32>,
    variances: Vec<f32>,
    top_n: usize,
    bins: usize,
    genes: Option<&[Gene]>,
) -> Result<HVGResult> {
    if bins == 0 {
        return Err(Error::invalid("hvg_bins must be > 0"));
    }
    if means.len() != variances.len() {
        return Err(Error::invalid("HVG mean and variance lengths differ"));
    }
    let n = means.len();
    let mut dispersions = vec![0f32; n];
    let mut log_means = vec![0f32; n];
    let mut bin_idx = vec![0usize; n];
    let mut valid = vec![false; n];

    let mut min_log = f32::INFINITY;
    let mut max_log = f32::NEG_INFINITY;
    for i in 0..n {
        let m = means[i];
        let v = variances[i];
        dispersions[i] = if m > 0.0 { v / m } else { 0.0 };
        if m.is_finite() && v.is_finite() && m > 0.0 && v > 0.0 {
            let lm = m.ln();
            log_means[i] = lm;
            valid[i] = true;
            if lm < min_log {
                min_log = lm;
            }
            if lm > max_log {
                max_log = lm;
            }
        } else {
            log_means[i] = f32::NEG_INFINITY;
        }
    }

    let range = if max_log.is_finite() && min_log.is_finite() {
        (max_log - min_log).max(1e-6)
    } else {
        1.0
    };

    let mut bin_count = vec![0u32; bins];
    let mut bin_mean = vec![0f32; bins];
    let mut bin_m2 = vec![0f32; bins];

    let bins_f = bins as f32;
    for i in 0..n {
        if !valid[i] {
            continue;
        }
        let b = (((log_means[i] - min_log) / range * bins_f) as usize).min(bins - 1);
        bin_idx[i] = b;

        bin_count[b] += 1;
        let delta = dispersions[i] - bin_mean[b];
        bin_mean[b] += delta / bin_count[b] as f32;
        let delta2 = dispersions[i] - bin_mean[b];
        bin_m2[b] += delta * delta2;
    }

    let mut zscores = vec![f32::NAN; n];
    for i in 0..n {
        if !valid[i] {
            continue;
        }
        let b = bin_idx[i];
        let count = bin_count[b] as f32;
        let std = if count > 1.0 {
            (bin_m2[b] / count).sqrt()
        } else {
            0.0
        };
        let mean = bin_mean[b];
        zscores[i] = if std > 0.0 {
            (dispersions[i] - mean) / std
        } else {
            0.0
        };
    }

    let (highly_variable, highly_variable_rank) =
        select_top_indices(&zscores, top_n, |_| true, genes);

    Ok(HVGResult {
        zscores: Some(zscores),
        highly_variable,
        highly_variable_rank,
        ..HVGResult::from_moments(means, variances, dispersions)
    })
}
