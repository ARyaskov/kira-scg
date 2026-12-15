//! Univariate LOESS with a tricube kernel and repeat weights.

/// Fit log variance at the observed log means. Each point is (gene, mean, variance)
/// on the log scale. Ineligible features have no fitted value.
pub(super) fn fit(
    points: Vec<(usize, f64, f64)>,
    neighbors: usize,
    degree: usize,
    n_genes: usize,
) -> Vec<f64> {
    fit_surface(points, neighbors, degree, n_genes, false)
}

pub(super) fn fit_surface(
    mut points: Vec<(usize, f64, f64)>,
    neighbors: usize,
    degree: usize,
    n_genes: usize,
    interpolated: bool,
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
    // R stats::loess and skmisc interpolate the VST trend at interior
    // points. Direct fitting is also needed for the linear Kira model
    // and tiny samples without enough points for a quadratic neighborhood.
    if interpolated && degree == 2 && neighbors >= 4 && points.len() >= 14 && repeated.len() >= 4 {
        interpolate(&points, &repeated, neighbors, &mut fitted);
        return fitted;
    }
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
            predict(x, distance, window, degree).0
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
) -> (f64, f64) {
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
        return (average_y, 0.);
    }
    let y_linear = y[1] - y[0] * average_t;
    let linear = average_y - (y_linear / norm_linear) * average_t;
    if degree == 1 {
        return (linear, y_linear / norm_linear / distance);
    }
    let average_t2 = m[2] / m[0];
    let cross = m[3] - m[2] * average_t;
    let norm_quadratic = m[4] - m[2] * average_t2 - cross * cross / norm_linear;
    if norm_quadratic <= tolerance {
        return (linear, y_linear / norm_linear / distance);
    }
    let linear_projection = cross / norm_linear;
    let y_quadratic = y[2] - y[0] * average_t2 - linear_projection * y_linear;
    let quadratic = y_quadratic / norm_quadratic;
    (
        linear + quadratic * (linear_projection * average_t - average_t2),
        (y_linear / norm_linear - quadratic * linear_projection) / distance,
    )
}

// One-dimensional LOESS tree. A leaf holds at most floor(n * span * 0.2)
// observations unless ties prevent a split. Search outwards from the median,
// preferring the right boundary at equal distance.
fn interpolate(
    points: &[(usize, f64, f64)],
    repeats: &[Repeat],
    neighbors: usize,
    fitted: &mut [f64],
) {
    let n = points.len();
    let low = points[0].1;
    let high = points[n - 1].1;
    let padding = 0.005 * (high - low).max(1e-10 * low.abs().max(high.abs()) + 1e-30);
    let mut knots = vec![low - padding, high + padding];
    let mut pending = vec![(0, n)];
    while let Some((a, b)) = pending.pop() {
        if b - a <= neighbors / 5 || points[a].1 == points[b - 1].1 {
            continue;
        }
        let mid = a + (b - a).div_ceil(2);
        let cut = (0..b - a).find_map(|delta| {
            let j = if delta % 2 == 0 {
                mid - delta / 2
            } else {
                mid + delta.div_ceil(2)
            };
            (a < j && j < b && points[j - 1].1 < points[j].1).then_some(j)
        });
        if let Some(j) = cut {
            knots.push(points[j - 1].1);
            pending.extend([(a, j), (j, b)]);
        }
    }
    knots.sort_unstable_by(f64::total_cmp);
    let local = |x: f64| {
        let first = nearest_window(points, x, neighbors);
        let width = (x - points[first].1)
            .abs()
            .max((points[first + neighbors - 1].1 - x).abs());
        let start = repeats.partition_point(|r| x - r.x >= width);
        let mut window = repeats[start..]
            .iter()
            .take_while(|r| r.x - x < width)
            .peekable();
        if window.peek().is_none() {
            let r = &repeats[repeats.partition_point(|r| r.x < points[first].1)];
            return (r.sum_y / r.count as f64, 0.);
        }
        predict(x, width, window, 2)
    };
    let mut at = 0;
    let mut left = local(knots[0]);
    for span in knots.windows(2) {
        let right = local(span[1]);
        let h = span[1] - span[0];
        while at < n && points[at].1 <= span[1] {
            let (gene, x, _) = points[at];
            let t = (x - span[0]) / h;
            let u = 1. - t;
            // Cubic Hermite interpolation of both fitted values and slopes.
            fitted[gene] = u * u * ((1. + 2. * t) * left.0 + t * h * left.1)
                + t * t * ((1. + 2. * u) * right.0 - u * h * right.1);
            at += 1;
        }
        left = right;
    }
}

#[cfg(test)]
mod tests {
    use super::fit;

    #[test]
    fn interpolated_quadratic_matches_r_loess() {
        // R 4.6.2, fitted(loess(y ~ x, span = 0.3)), x = (0:99)/10.
        let points = (0..100)
            .map(|i| {
                let x = i as f64 / 10.;
                (i, x, x.sin() + x * x / 10.)
            })
            .collect();
        let trend = super::fit_surface(points, 30, 2, 100, true);
        for (i, y) in [
            (0, -0.0378569260407311),
            (1, 0.0866494019534892),
            (5, 0.526903125220537),
            (12, 1.0713172859634),
            (46, 1.133018591251),
            (87, 8.23210087141532),
            (99, 9.28335685957525),
        ] {
            assert!((trend[i] - y).abs() < 1e-10, "{i} {}", trend[i]);
        }
    }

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
