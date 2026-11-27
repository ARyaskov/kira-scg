use crate::error::Result;
use crate::hvg::{HVGResult, select_top_indices};

/// Log-log LOESS fit of (mean, variance); rank by positive residual.
pub fn run_kira_hvg(means: Vec<f32>, variances: Vec<f32>, top_n: usize) -> Result<HVGResult> {
    let n = means.len();
    let mut dispersions = vec![0f32; n];
    let mut residuals = vec![f32::NEG_INFINITY; n];

    let mut xs: Vec<f32> = Vec::with_capacity(n);
    let mut ys: Vec<f32> = Vec::with_capacity(n);
    let mut idxs: Vec<usize> = Vec::with_capacity(n);

    for i in 0..n {
        let m = means[i];
        let v = variances[i];
        dispersions[i] = if m > 0.0 { v / m } else { 0.0 };
        if m > 0.0 && v > 0.0 {
            xs.push(m.ln());
            ys.push(v.ln());
            idxs.push(i);
        }
    }

    // Permutation-sort so xs/ys/idxs stay aligned with a single sort pass.
    let mut perm: Vec<u32> = (0..xs.len() as u32).collect();
    perm.sort_by(|&a, &b| xs[a as usize].total_cmp(&xs[b as usize]));
    let xs_sorted: Vec<f32> = perm.iter().map(|&p| xs[p as usize]).collect();
    let ys_sorted: Vec<f32> = perm.iter().map(|&p| ys[p as usize]).collect();
    let idxs_sorted: Vec<usize> = perm.iter().map(|&p| idxs[p as usize]).collect();

    let m = xs_sorted.len();
    let span = 0.3f32;
    let k = ((m as f32 * span).round() as usize).max(5).min(m);

    for i in 0..m {
        let half = k / 2;
        let mut start = i.saturating_sub(half);
        let mut end = start + k;
        if end > m {
            end = m;
            start = end.saturating_sub(k);
        }

        let x0 = xs_sorted[i];

        // Sorted xs: max distance is at one of the window endpoints.
        let left_d = (x0 - xs_sorted[start]).abs();
        let right_d = (xs_sorted[end - 1] - x0).abs();
        let max_dist = left_d.max(right_d);

        let mut sw = 0f32;
        let mut swx = 0f32;
        let mut swy = 0f32;
        let mut swxx = 0f32;
        let mut swxy = 0f32;

        for j in start..end {
            let dx = (xs_sorted[j] - x0).abs();
            let w = if max_dist > 0.0 {
                tricube(dx / max_dist)
            } else {
                1.0
            };
            let x = xs_sorted[j];
            let y = ys_sorted[j];
            sw += w;
            swx += w * x;
            swy += w * y;
            swxx += w * x * x;
            swxy += w * x * y;
        }

        let denom = sw * swxx - swx * swx;
        // Tolerance at the f32 scale of sw² (not 1e-12, which is below f32 eps).
        let tol = (sw * sw).max(1.0) * 1e-6;
        let (a, b) = if denom.abs() > tol {
            let b = (sw * swxy - swx * swy) / denom;
            let a = (swy - b * swx) / sw;
            (a, b)
        } else {
            (swy / sw, 0.0)
        };

        let pred = a + b * x0;
        let idx = idxs_sorted[i];
        residuals[idx] = ys_sorted[i] - pred;
    }

    Ok(basic_result(
        means,
        variances,
        dispersions,
        residuals,
        top_n,
    ))
}

#[inline]
fn tricube(t: f32) -> f32 {
    (1.0 - t.powi(3)).max(0.0).powi(3)
}

fn basic_result(
    means: Vec<f32>,
    variances: Vec<f32>,
    dispersions: Vec<f32>,
    residuals: Vec<f32>,
    top_n: usize,
) -> HVGResult {
    let scores: Vec<_> = residuals
        .iter()
        .map(|&value| {
            if value.is_finite() && value > 0.0 {
                value
            } else {
                f32::NEG_INFINITY
            }
        })
        .collect();
    let valid = scores.iter().filter(|score| score.is_finite()).count();
    let (highly_variable, highly_variable_rank) = select_top_indices(&scores, top_n.min(valid));
    HVGResult {
        means,
        selection_means: None,
        variances,
        dispersions,
        zscores: None,
        residuals: Some(residuals),
        highly_variable,
        highly_variable_rank,
    }
}
