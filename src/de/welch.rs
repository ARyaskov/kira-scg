use statrs::distribution::{ContinuousCDF, StudentsT};
use statrs::function::beta::ln_beta;

use super::{Alternative, GroupStatistics, TestStatus};

#[derive(Clone, Copy, Debug)]
pub struct WelchResult {
    pub status: TestStatus,
    pub standard_error: Option<f64>,
    pub statistic: Option<f64>,
    pub degrees_of_freedom: Option<f64>,
    pub p_value: Option<f64>,
    pub log_p_value: Option<f64>,
}

impl WelchResult {
    fn unavailable(status: TestStatus) -> Self {
        Self {
            status,
            standard_error: None,
            statistic: None,
            degrees_of_freedom: None,
            p_value: None,
            log_p_value: None,
        }
    }
}

/// Test the difference of group means with Welch's unequal-variance t-test.
///
/// Undefined tests carry a status and no p-value. Inputs include implicit zeros
/// when obtained from the sparse differential expression walker.
pub fn welch(
    group: GroupStatistics,
    reference: GroupStatistics,
    alternative: Alternative,
) -> WelchResult {
    if group.size < 2 || reference.size < 2 {
        return WelchResult::unavailable(TestStatus::InsufficientObservations);
    }
    let (Some(group_variance), Some(reference_variance)) =
        (group.sample_variance, reference.sample_variance)
    else {
        return WelchResult::unavailable(TestStatus::InvalidInput);
    };
    let difference = group.mean - reference.mean;
    if !difference.is_finite()
        || !group_variance.is_finite()
        || !reference_variance.is_finite()
        || group_variance < 0.0
        || reference_variance < 0.0
    {
        return WelchResult::unavailable(TestStatus::InvalidInput);
    }

    let n_group = group.size as f64;
    let n_reference = reference.size as f64;
    let group_sem = group_variance.sqrt() / n_group.sqrt();
    let reference_sem = reference_variance.sqrt() / n_reference.sqrt();
    let scale = group_sem.max(reference_sem);
    if scale == 0.0 {
        return WelchResult::unavailable(TestStatus::ZeroVariance);
    }
    let a = (group_sem / scale).powi(2);
    let b = (reference_sem / scale).powi(2);
    let degrees_of_freedom =
        (a + b).powi(2) / (a.powi(2) / (n_group - 1.0) + b.powi(2) / (n_reference - 1.0));
    let standard_error = scale * (a + b).sqrt();
    let statistic = difference / standard_error;
    let Ok(distribution) = StudentsT::new(0.0, 1.0, degrees_of_freedom) else {
        return WelchResult::unavailable(TestStatus::InvalidInput);
    };
    let tail = if statistic.is_infinite() {
        0.0
    } else {
        distribution.sf(statistic.abs())
    };
    if !(0.0..=0.5).contains(&tail) {
        return WelchResult::unavailable(TestStatus::InvalidInput);
    }
    let log_tail = if tail > 1.0e-300 {
        tail.ln()
    } else {
        log_t_sf(statistic.abs(), degrees_of_freedom)
    };
    WelchResult {
        status: TestStatus::Ok,
        standard_error: Some(standard_error),
        statistic: Some(statistic),
        degrees_of_freedom: Some(degrees_of_freedom),
        p_value: Some(alternative.p_value(statistic, tail)),
        log_p_value: Some(alternative.log_p_value(statistic, log_tail)),
    }
}

fn log_t_sf(t: f64, freedom: f64) -> f64 {
    // For a small upper tail, evaluate I_x(df/2, 1/2) in log space.
    // Computing log(x) before x also handles squared statistics that overflow.
    let scaled = t / freedom.sqrt();
    let log_x = if scaled <= 1.0 {
        -scaled.powi(2).ln_1p()
    } else {
        -2.0 * scaled.ln() - scaled.recip().powi(2).ln_1p()
    };
    let a = freedom / 2.0;
    let b = 0.5;
    let x = log_x.exp();
    let log_1mx = (-log_x.exp_m1()).ln();
    let fraction = beta_fraction(a, b, x);
    -std::f64::consts::LN_2 - ln_beta(a, b) + a * log_x + b * log_1mx + fraction.ln() - a.ln()
}

// Modified Lentz evaluation of the incomplete-beta continued fraction.
// This branch is used only well below the fraction's symmetry threshold.
fn beta_fraction(a: f64, b: f64, x: f64) -> f64 {
    let bounded = |value: f64| {
        if value.abs() < 1e-300 {
            1e-300_f64.copysign(value)
        } else {
            value
        }
    };
    let mut c = 1.0;
    let mut d = bounded(1.0 - (a + b) * x / (a + 1.0)).recip();
    let mut product = d;
    for m in 1..=256 {
        let m = f64::from(m);
        let sum = a + 2.0 * m;
        let even = m * (b - m) * x / ((sum - 1.0) * sum);
        let odd = -(a + m) * (a + b + m) * x / (sum * (sum + 1.0));
        d = bounded(1.0 + even * d).recip();
        c = bounded(1.0 + even / c);
        product *= d * c;
        d = bounded(1.0 + odd * d).recip();
        c = bounded(1.0 + odd / c);
        let factor = d * c;
        product *= factor;
        if (factor - 1.0).abs() < 4.0 * f64::EPSILON {
            break;
        }
    }
    product
}

#[cfg(test)]
mod tests {
    use super::log_t_sf;

    #[test]
    fn log_t_tail_stays_finite_beyond_the_f64_probability_range() {
        // I_x(50, 1/2) from direct integration of the first two terms of
        // (1 - x)^(-1/2). The remaining relative contribution is below 1e-19.
        let log_tail = log_t_sf(1e6, 100.0);
        assert!((log_tail - (-1154.5165700865107)).abs() < 1e-11);
    }
}
