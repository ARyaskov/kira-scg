//! Direct univariate LOESS with a tricube kernel and repeat weights.

/// Fit log variance at the observed log means. Each point is (gene, mean, variance)
/// on the log scale. Ineligible features have no fitted value.
pub(super) fn fit(
    mut points: Vec<(usize, f64, f64)>,
    neighbors: usize,
    degree: usize,
    n_genes: usize,
) -> Vec<f64> {
    let mut fitted = vec![f64::NAN; n_genes];
    if points.is_empty() {
        return fitted;
    }
    points.sort_unstable_by(|a, b| a.1.total_cmp(&b.1).then(a.2.total_cmp(&b.2)));
    let mut repeated = Vec::new();
    for group in points.chunk_by(|a, b| a.1 == b.1) {
        repeated.push(Repeat {
            x: group[0].1,
            count: group.len(),
            sum_y: group.iter().map(|point| point.2).sum(),
        });
    }

    let neighbors = neighbors.clamp(1, points.len());
    let mut first = 0;
    for repeat in &repeated {
        let x = repeat.x;
        let start = nearest_window(&points, x, neighbors);
        let distance = (x - points[start].1)
            .abs()
            .max((points[start + neighbors - 1].1 - x).abs());
        let prediction = if distance == 0.0 {
            repeat.sum_y / repeat.count as f64
        } else {
            let start = repeated.partition_point(|point| x - point.x >= distance);
            let window = repeated[start..]
                .iter()
                .take_while(|point| point.x - x < distance);
            predict(x, distance, window, degree)
        };
        for &(gene, _, _) in &points[first..first + repeat.count] {
            fitted[gene] = prediction;
        }
        first += repeat.count;
    }
    fitted
}

struct Repeat {
    x: f64,
    count: usize,
    sum_y: f64,
}

/// The midpoint of the two candidate endpoints determines which window is nearer.
fn nearest_window(points: &[(usize, f64, f64)], x: f64, width: usize) -> usize {
    let mut left = 0;
    let mut right = points.len() - width;
    while left < right {
        let middle = left + (right - left) / 2;
        if x - points[middle].1 > points[middle + width].1 - x {
            left = middle + 1;
        } else {
            right = middle;
        }
    }
    left
}

fn predict<'a>(
    center: f64,
    distance: f64,
    window: impl Iterator<Item = &'a Repeat>,
    degree: usize,
) -> f64 {
    let mut m = [0.0; 5];
    let mut y = [0.0; 3];
    for point in window {
        let t = (point.x - center) / distance;
        let weight = (1.0 - t.abs().powi(3)).max(0.0).powi(3);
        let mut weighted_power = weight;
        for (k, sum) in m.iter_mut().enumerate().take(2 * degree + 1) {
            *sum += weighted_power * point.count as f64;
            if k <= degree {
                y[k] += weighted_power * point.sum_y;
            }
            weighted_power *= t;
        }
    }
    // Orthogonalize the polynomial basis under the local weights. The prediction
    // is its value at t=0. Drop a term when the neighborhood cannot identify it.
    let average_y = y[0] / m[0];
    let average_t = m[1] / m[0];
    let norm_linear = m[2] - m[1] * average_t;
    let tolerance = m[0] * 1e-12;
    if norm_linear <= tolerance {
        return average_y;
    }
    let y_linear = y[1] - y[0] * average_t;
    let linear = average_y - (y_linear / norm_linear) * average_t;
    if degree == 1 {
        return linear;
    }
    let average_t2 = m[2] / m[0];
    let cross = m[3] - m[2] * average_t;
    let norm_quadratic = m[4] - m[2] * average_t2 - cross * cross / norm_linear;
    if norm_quadratic <= tolerance {
        return linear;
    }
    let linear_projection = cross / norm_linear;
    let y_quadratic = y[2] - y[0] * average_t2 - linear_projection * y_linear;
    linear + (y_quadratic / norm_quadratic) * (linear_projection * average_t - average_t2)
}

#[cfg(test)]
mod tests {
    use super::fit;

    #[test]
    fn direct_quadratic_reproduces_an_exact_curve() {
        let points = (0..25)
            .map(|gene| {
                let x = gene as f64 / 24.0;
                (gene, x, 1.0 + x + x * x)
            })
            .collect::<Vec<_>>();
        let fitted = fit(points.clone(), 8, 2, points.len());
        assert!(
            points
                .iter()
                .all(|&(gene, _, y)| (fitted[gene] - y).abs() < 1e-10)
        );
    }
}
