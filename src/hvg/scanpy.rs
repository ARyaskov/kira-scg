use crate::error::{Error, Result};
use crate::hvg::HVGResult;

pub fn run_scanpy_hvg(
    means: Vec<f32>,
    variances: Vec<f32>,
    top_n: usize,
    bins: usize,
) -> Result<HVGResult> {
    if bins == 0 {
        return Err(Error::invalid("hvg_bins must be > 0"));
    }
    let n = means.len();
    let mut dispersions = vec![0f32; n];
    let mut log_means = vec![0f32; n];

    let mut min_log = f32::INFINITY;
    let mut max_log = f32::NEG_INFINITY;
    for i in 0..n {
        let m = means[i];
        let v = variances[i];
        let disp = if m > 0.0 { v / m } else { 0.0 };
        dispersions[i] = disp;
        if m > 0.0 {
            let lm = m.ln();
            log_means[i] = lm;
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

    let range = if max_log.is_finite() {
        (max_log - min_log).max(1e-6)
    } else {
        1.0
    };
    let mut bin_count = vec![0u32; bins];
    let mut bin_mean = vec![0f32; bins];
    let mut bin_m2 = vec![0f32; bins];

    for i in 0..n {
        let lm = log_means[i];
        let b = if lm.is_finite() {
            let mut idx = ((lm - min_log) / range * bins as f32) as usize;
            if idx >= bins {
                idx = bins - 1;
            }
            idx
        } else {
            0
        };
        bin_count[b] += 1;
        let delta = dispersions[i] - bin_mean[b];
        bin_mean[b] += delta / bin_count[b] as f32;
        let delta2 = dispersions[i] - bin_mean[b];
        bin_m2[b] += delta * delta2;
    }

    let mut zscores = vec![0f32; n];
    for i in 0..n {
        let lm = log_means[i];
        let b = if lm.is_finite() {
            let mut idx = ((lm - min_log) / range * bins as f32) as usize;
            if idx >= bins {
                idx = bins - 1;
            }
            idx
        } else {
            0
        };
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

    let mut order: Vec<(f32, usize)> = (0..n).map(|i| (zscores[i], i)).collect();
    order.sort_by(|a, b| {
        b.0.partial_cmp(&a.0)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| a.1.cmp(&b.1))
    });

    let top = top_n.min(n);
    let mut highly_variable = vec![false; n];
    let mut highly_variable_rank = vec![-1i32; n];
    for (rank, &(_, idx)) in order.iter().take(top).enumerate() {
        highly_variable[idx] = true;
        highly_variable_rank[idx] = rank as i32;
    }

    Ok(HVGResult {
        means,
        variances,
        dispersions,
        zscores: Some(zscores),
        residuals: None,
        highly_variable,
        highly_variable_rank,
    })
}
