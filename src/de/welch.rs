use statrs::distribution::{ContinuousCDF, StudentsT};

use super::{Alternative, GroupStatistics, TestStatus};

#[derive(Clone, Copy, Debug)]
pub struct WelchResult {
    pub status: TestStatus,
    pub standard_error: Option<f64>,
    pub statistic: Option<f64>,
    pub degrees_of_freedom: Option<f64>,
    pub p_value: Option<f64>,
}

impl WelchResult {
    fn unavailable(status: TestStatus) -> Self {
        Self {
            status,
            standard_error: None,
            statistic: None,
            degrees_of_freedom: None,
            p_value: None,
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
    WelchResult {
        status: TestStatus::Ok,
        standard_error: Some(standard_error),
        statistic: Some(statistic),
        degrees_of_freedom: Some(degrees_of_freedom),
        p_value: Some(alternative.p_value(statistic, tail)),
    }
}
