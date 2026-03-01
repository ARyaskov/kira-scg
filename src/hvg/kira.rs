use crate::error::Result;
use crate::hvg::HVGResult;

pub fn run_kira_hvg(means: Vec<f32>, variances: Vec<f32>, top_n: usize) -> Result<HVGResult> {
    let n = means.len();
    let mut dispersions = vec![0f32; n];
    let mut residuals = vec![f32::NEG_INFINITY; n];

    let mut xs = Vec::new();
    let mut ys = Vec::new();
    let mut idxs = Vec::new();
    for i in 0..n {
        let m = means[i];
        let v = variances[i];
        if m > 0.0 && v > 0.0 {
            let lm = m.ln();
            let lv = v.ln();
            xs.push(lm);
            ys.push(lv);
            idxs.push(i);
        }
        dispersions[i] = if m > 0.0 { v / m } else { 0.0 };
    }

    if xs.len() < 5 {
        return Ok(basic_result(
            means,
            variances,
            dispersions,
            residuals,
            top_n,
        ));
    }

    let mut order: Vec<usize> = (0..xs.len()).collect();
    order.sort_by(|&a, &b| {
        xs[a]
            .partial_cmp(&xs[b])
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    let mut xs_sorted = vec![0f32; xs.len()];
    let mut ys_sorted = vec![0f32; ys.len()];
    let mut idxs_sorted = vec![0usize; idxs.len()];
    for (pos, &i) in order.iter().enumerate() {
        xs_sorted[pos] = xs[i];
        ys_sorted[pos] = ys[i];
        idxs_sorted[pos] = idxs[i];
    }

    let span = 0.3f32;
    let k = ((xs_sorted.len() as f32 * span).round() as usize)
        .max(5)
        .min(xs_sorted.len());

    for i in 0..xs_sorted.len() {
        let half = k / 2;
        let start = i.saturating_sub(half);
        let mut end = start + k;
        if end > xs_sorted.len() {
            end = xs_sorted.len();
        }
        let start = end.saturating_sub(k);

        let x0 = xs_sorted[i];
        let mut max_dist = 0f32;
        for j in start..end {
            let d = (xs_sorted[j] - x0).abs();
            if d > max_dist {
                max_dist = d;
            }
        }
        if max_dist == 0.0 {
            continue;
        }

        let mut sw = 0f32;
        let mut swx = 0f32;
        let mut swy = 0f32;
        let mut swxx = 0f32;
        let mut swxy = 0f32;

        for j in start..end {
            let dx = (xs_sorted[j] - x0).abs() / max_dist;
            let w = tricube(1.0 - dx);
            let x = xs_sorted[j];
            let y = ys_sorted[j];
            sw += w;
            swx += w * x;
            swy += w * y;
            swxx += w * x * x;
            swxy += w * x * y;
        }

        let denom = sw * swxx - swx * swx;
        let (a, b) = if denom.abs() > 1e-12 {
            let b = (sw * swxy - swx * swy) / denom;
            let a = (swy - b * swx) / sw;
            (a, b)
        } else {
            let a = swy / sw;
            (a, 0.0)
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

fn tricube(t: f32) -> f32 {
    if t <= 0.0 {
        0.0
    } else {
        let t3 = t * t * t;
        t3 * t3
    }
}

fn basic_result(
    means: Vec<f32>,
    variances: Vec<f32>,
    dispersions: Vec<f32>,
    residuals: Vec<f32>,
    top_n: usize,
) -> HVGResult {
    let n = means.len();
    let mut order: Vec<(f32, usize)> = (0..n).map(|i| (residuals[i], i)).collect();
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

    HVGResult {
        means,
        variances,
        dispersions,
        zscores: None,
        residuals: Some(residuals),
        highly_variable,
        highly_variable_rank,
    }
}
