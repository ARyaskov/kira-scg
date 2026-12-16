//! Smooth the NB offset model across genes using their geometric abundance.
use super::{GeneModel, median};
use crate::stats::Moments;

struct Estimate {
    abundance: f64,
    dispersion_factor: f64,
    intercept: f64,
}

pub(super) fn regularize(models: &mut [GeneModel]) {
    let mut points: Vec<_> = models
        .iter()
        .filter(|gene| gene.raw_overdispersion > 0.0)
        .map(|gene| Estimate {
            abundance: gene.log_abundance,
            dispersion_factor: (gene.log_abundance.exp() * gene.raw_overdispersion).ln_1p(),
            intercept: gene.raw_rate.ln(),
        })
        .collect();
    if points.is_empty() {
        return;
    }
    points.sort_unstable_by(|a, b| a.abundance.total_cmp(&b.abundance));
    if let Some(width) = bandwidth(&points) {
        let unit = (points[points.len() - 1].abundance - points[0].abundance) * width
            / (2.0 * std::f64::consts::LN_10);
        if unit > 0.0 {
            let first = outliers(&points, unit, 0.0);
            let second = outliers(&points, unit, 0.5);
            let mut index = 0;
            if first.iter().zip(&second).any(|(&a, &b)| a & b == 0) {
                points.retain(|_| {
                    let keep = first[index] & second[index] == 0;
                    index += 1;
                    keep
                });
            }
        }
    }
    let low = points[0].abundance;
    let high = points[points.len() - 1].abundance;
    // The Gaussian quartiles lie at +/- one quarter of the stated bandwidth.
    let bandwidth =
        bandwidth(&points).unwrap_or_else(|| normal_bandwidth(&points)) * 3.0 * 0.370_650_554_626_4;

    for gene in models.iter_mut().filter(|gene| gene.fit_dispersion) {
        let abundance = gene.log_abundance.clamp(low, high);
        let radius = 4.0 * bandwidth;
        let first = points.partition_point(|p| p.abundance < abundance - radius);
        let last = points.partition_point(|p| p.abundance <= abundance + radius);
        let (start, end) = if first == last {
            // The query can fall into a gap larger than the truncated kernel.
            let near =
                if abundance - points[first - 1].abundance <= points[first].abundance - abundance {
                    first - 1
                } else {
                    first
                };
            (near, near + 1)
        } else {
            (first, last)
        };
        let (mut dispersion, mut intercept, mut weight_total) = (0.0, 0.0, 0.0);
        for point in &points[start..end] {
            let weight = if bandwidth > 0.0 && first < last {
                let distance = (point.abundance - abundance) / bandwidth;
                (-0.5 * distance * distance).exp()
            } else {
                1.0
            };
            dispersion += weight * point.dispersion_factor;
            intercept += weight * point.intercept;
            weight_total += weight;
        }
        gene.overdispersion = (dispersion / weight_total).exp_m1() / gene.log_abundance.exp();
        gene.rate = (intercept / weight_total).exp();
    }
}

fn scale(points: &[Estimate]) -> (f64, f64) {
    let mut moments = Moments::default();
    for point in points {
        moments.push(point.abundance);
    }
    let quantile = |probability: f64| {
        let location = probability * (points.len() - 1) as f64;
        let i = location.floor() as usize;
        let fraction = location - i as f64;
        let a = points[i].abundance;
        let b = points[(i + 1).min(points.len() - 1)].abundance;
        a + fraction * (b - a)
    };
    let sd = moments
        .sample_variance()
        .unwrap_or_default()
        .max(0.0)
        .sqrt();
    (sd, (quantile(0.75) - quantile(0.25)) / 1.349)
}

fn normal_bandwidth(points: &[Estimate]) -> f64 {
    let (sd, iqr) = scale(points);
    let scale = if iqr > 0.0 { sd.min(iqr) } else { sd };
    0.9 * scale * (points.len() as f64).powf(-0.2)
}

// Sheather and Jones (1991), solve-the-equation plug-in estimator. Bin pair
// distances so pilot derivative estimates cost O(bins) after counting pairs.
fn bandwidth(points: &[Estimate]) -> Option<f64> {
    let (sd, iqr) = scale(points);
    let scale = sd.min(iqr);
    if points.len() < 2 || scale == 0.0 {
        return None;
    }
    let n = points.len() as f64;
    let mut frequencies = [0_f64; 1000];
    let range = points.last()?.abundance - points[0].abundance;
    let step = range * 1.01 / frequencies.len() as f64;
    let origin = (points[0].abundance / step).trunc();
    for p in points {
        let bin = ((p.abundance / step).trunc() - origin) as usize;
        frequencies[bin.min(frequencies.len() - 1)] += 1.0;
    }
    let mut pairs = [0_f64; 1000];
    for (i, &a) in frequencies.iter().enumerate() {
        if a == 0.0 {
            continue;
        }
        pairs[0] += a * (a - 1.0) / 2.0;
        for (difference, &b) in frequencies.iter().skip(i + 1).enumerate() {
            pairs[difference + 1] += a * b;
        }
    }
    let derivative = |h: f64, order: i32| {
        let gaussian = |z: f64| -> f64 {
            let q = z * z;
            let polynomial = if order == 4 {
                (q - 6.0) * q + 3.0
            } else {
                ((q - 15.0) * q + 45.0) * q - 15.0
            };
            polynomial * (-q / 2.0).exp()
        };
        let mut sum = n * gaussian(0.0);
        for (bin, pairs) in pairs.iter().enumerate() {
            let z = bin as f64 * step / h;
            if z > 32.0 {
                break;
            }
            sum += 2.0 * pairs * gaussian(z);
        }
        sum / (n * (n - 1.0) * h.powi(order + 1) * std::f64::consts::TAU.sqrt())
    };
    let pilot4 = derivative(1.24 * scale * n.powf(-1.0 / 7.0), 4);
    let pilot6 = -derivative(1.23 * scale * n.powf(-1.0 / 9.0), 6);
    if pilot4 <= 0.0 || pilot6 <= 0.0 {
        return None;
    }
    let alpha = 1.357 * (pilot4 / pilot6).powf(1.0 / 7.0);
    let c = 0.5 / (n * std::f64::consts::PI.sqrt());
    let equation = |h: f64| (c / derivative(alpha * h.powf(5.0 / 7.0), 4)).powf(0.2) - h;
    let mut hi = 1.144 * scale * n.powf(-0.2);
    let mut lo = hi * 0.1;
    for _ in 0..50 {
        let a = equation(lo);
        let b = equation(hi);
        if a.is_finite() && b.is_finite() && a >= 0.0 && b <= 0.0 {
            for _ in 0..48 {
                let mid = (lo + hi) / 2.0;
                if equation(mid) > 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            return Some((lo + hi) / 2.0);
        }
        lo /= 1.2;
        hi *= 1.2;
    }
    None
}

fn outliers(points: &[Estimate], width: f64, shift: f64) -> Vec<u8> {
    let origin = points[0].abundance;
    let bin = |p: &Estimate| ((p.abundance - origin) / width + shift).floor();
    let mut result = Vec::with_capacity(points.len());
    for chunk in points.chunk_by(|a, b| bin(a) == bin(b)) {
        let start = result.len();
        result.resize(start + chunk.len(), 0);
        for (flag, selector) in [
            (
                1,
                (|p: &Estimate| p.dispersion_factor) as fn(&Estimate) -> f64,
            ),
            (2, |p: &Estimate| p.intercept),
        ] {
            let mut values: Vec<_> = chunk.iter().map(selector).collect();
            let center = median(&mut values, f64::total_cmp, |x| x);
            for value in &mut values {
                *value = (*value - center).abs();
            }
            let deviation = median(&mut values, f64::total_cmp, |x| x) * 1.4826 + f64::EPSILON;
            for (result, point) in result[start..].iter_mut().zip(chunk) {
                if (selector(point) - center).abs() > 10.0 * deviation {
                    *result |= flag;
                }
            }
        }
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gaussian_bandwidth_agrees_with_base_r_fixture() {
        let values = [
            -2.2, -1.9, -1.7, -1.3, -1.1, -0.8, -0.55, -0.25, 0.0, 0.32, 0.57, 1.1, 1.4,
        ];
        let points: Vec<_> = values
            .iter()
            .map(|&abundance| Estimate {
                abundance,
                dispersion_factor: 0.0,
                intercept: 0.0,
            })
            .collect();
        // stats::bw.SJ(values, tol=1e-14) with the solve-the-equation estimator.
        let expected = 0.896_247_862_867_462_6;
        assert!((bandwidth(&points).unwrap() - expected).abs() < 1e-10);
    }
}
