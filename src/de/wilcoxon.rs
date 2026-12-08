use statrs::function::erf::erfc;

use crate::{Error, Result};

use super::{Alternative, Comparison, Contrasts, DifferentialExpression, TestStatus};

#[derive(Clone, Copy, Debug, serde::Serialize)]
pub struct WilcoxonOptions {
    pub alternative: Alternative,
    pub tie_correction: bool,
    pub continuity_correction: bool,
}

impl Default for WilcoxonOptions {
    fn default() -> Self {
        Self {
            alternative: Alternative::TwoSided,
            tie_correction: true,
            continuity_correction: false,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct WilcoxonResult {
    pub status: TestStatus,
    pub u: Option<f64>,
    pub z_score: Option<f64>,
    pub auroc: Option<f64>,
    pub p_value: Option<f64>,
}

/// Reusable scratch space for sparse asymptotic Wilcoxon testing.
pub struct WilcoxonAnalysis<'a, 'data> {
    analysis: &'a DifferentialExpression<'data>,
    comparisons: Vec<Comparison>,
    options: WilcoxonOptions,
    work: RankWorkspace,
    results: Vec<WilcoxonResult>,
}

impl<'data> DifferentialExpression<'data> {
    pub fn wilcoxon(
        &self,
        contrasts: Contrasts,
        options: WilcoxonOptions,
    ) -> Result<WilcoxonAnalysis<'_, 'data>> {
        let comparisons = contrasts.comparisons(self.groups)?;
        let first = comparisons[0];
        let sizes = self.groups.groups().iter().enumerate().map(|(id, group)| {
            if first.reference.is_none() || first.reference == Some(id) || first.group == id {
                group.size
            } else {
                0
            }
        });
        Ok(WilcoxonAnalysis {
            analysis: self,
            work: RankWorkspace::new(sizes),
            options,
            results: Vec::with_capacity(comparisons.len()),
            comparisons,
        })
    }
}

impl WilcoxonAnalysis<'_, '_> {
    /// Evaluate one gene. Results follow the same contrast order as group statistics.
    pub fn gene(&mut self, gene: usize) -> Result<&[WilcoxonResult]> {
        let positions = self
            .analysis
            .index
            .positions(gene)
            .ok_or_else(|| Error::invalid("Wilcoxon gene index is out of bounds"))?;
        let exact = self.analysis.dataset.integer_expression();
        let values = &self.analysis.dataset.matrix().values;
        self.work.clear();
        let zero = if exact.is_some() {
            0
        } else {
            float_order_key(0.0)
        };
        for &(cell, position) in positions {
            if let Some(group) = self.analysis.groups.group_of(cell)
                && self.work.sizes[group] != 0
            {
                let value = match exact {
                    Some(exact) => exact[position],
                    None => float_order_key(f64::from(values[position])),
                };
                if value != zero {
                    self.work.add(group, value);
                }
            }
        }
        self.work.rank(zero);
        self.results.clear();
        self.results.extend(
            self.comparisons
                .iter()
                .map(|comparison| self.work.test(comparison.group, self.options)),
        );
        Ok(&self.results)
    }
}

/// Asymptotic rank-sum test on sparse signed values from a pair of groups.
///
/// Group sizes include observations omitted from the slices. Omitted values
/// are zeros. Values must be finite. AUROC is the probability a randomly
/// selected group value exceeds a reference value, with half weight for ties.
pub fn wilcoxon_sparse(
    group: &[f64],
    group_size: usize,
    reference: &[f64],
    reference_size: usize,
    options: WilcoxonOptions,
) -> Result<WilcoxonResult> {
    if group.len() > group_size || reference.len() > reference_size {
        return Err(Error::invalid("Wilcoxon sparse values exceed group size"));
    }
    group_size
        .checked_add(reference_size)
        .ok_or_else(|| Error::invalid("Wilcoxon population size overflow"))?;
    let mut work = RankWorkspace::new([group_size, reference_size].into_iter());
    for (group, values) in [group, reference].into_iter().enumerate() {
        for &value in values {
            if !value.is_finite() {
                return Err(Error::invalid("Wilcoxon requires finite expression values"));
            }
            if value != 0.0 {
                work.add(group, float_order_key(value));
            }
        }
    }
    work.rank(float_order_key(0.0));
    Ok(work.test(0, options))
}

struct RankWorkspace {
    entries: Vec<(u64, usize)>,
    sizes: Vec<usize>,
    zero_counts: Vec<usize>,
    centered_ranks: Vec<f64>,
    total: usize,
    tie_factor: f64,
}

impl RankWorkspace {
    fn new(sizes: impl Iterator<Item = usize>) -> Self {
        let sizes: Vec<_> = sizes.collect();
        Self {
            entries: Vec::new(),
            total: sizes.iter().copied().sum(),
            zero_counts: sizes.clone(),
            centered_ranks: vec![0.0; sizes.len()],
            sizes,
            tie_factor: 1.0,
        }
    }

    fn clear(&mut self) {
        self.entries.clear();
        self.zero_counts.copy_from_slice(&self.sizes);
        self.centered_ranks.fill(0.0);
    }

    fn add(&mut self, group: usize, key: u64) {
        self.entries.push((key, group));
        self.zero_counts[group] -= 1;
    }

    fn rank(&mut self, zero_key: u64) {
        self.entries.sort_unstable_by_key(|&(key, _)| key);
        let before_zero = self.entries.partition_point(|&(key, _)| key < zero_key);
        let zeros: usize = self.zero_counts.iter().copied().sum();
        let n = self.total as f64;
        let zero_rank = centered_rank(before_zero, zeros, n);
        for (rank, &count) in self.centered_ranks.iter_mut().zip(&self.zero_counts) {
            *rank = zero_rank * count as f64;
        }
        let mut correction = untied_term(zeros, n);
        for (entries, mut offset) in [
            (&self.entries[..before_zero], 0),
            (&self.entries[before_zero..], before_zero + zeros),
        ] {
            for block in entries.chunk_by(|a, b| a.0 == b.0) {
                let contribution = centered_rank(offset, block.len(), n);
                for &(_, group) in block {
                    self.centered_ranks[group] += contribution;
                }
                offset += block.len();
                correction += untied_term(block.len(), n);
            }
        }
        self.tie_factor = correction / (n * (n - 1.0) * (n + 1.0));
    }

    fn test(&self, group: usize, options: WilcoxonOptions) -> WilcoxonResult {
        let n_group = self.sizes[group];
        let n_reference = self.total - n_group;
        let mut result = WilcoxonResult {
            status: TestStatus::InsufficientObservations,
            u: None,
            z_score: None,
            auroc: None,
            p_value: None,
        };
        if n_group == 0 || n_reference == 0 {
            return result;
        }
        let pairs = n_group as f64 * n_reference as f64;
        let center = self.centered_ranks[group];
        let u = (center + pairs / 2.0).clamp(0.0, pairs);
        result.u = Some(u);
        result.auroc = Some(u / pairs);
        let variance = pairs * (self.total as f64 + 1.0) / 12.0
            * if options.tie_correction {
                self.tie_factor
            } else {
                1.0
            };
        if variance == 0.0 {
            result.status = TestStatus::ZeroVariance;
            return result;
        }
        let standard_deviation = variance.sqrt();
        let corrected_center = if options.continuity_correction {
            match options.alternative {
                Alternative::TwoSided => center.signum() * (center.abs() - 0.5).max(0.0),
                Alternative::Greater => center - 0.5,
                Alternative::Less => center + 0.5,
            }
        } else {
            center
        };
        let z = corrected_center / standard_deviation;
        let upper_tail = 0.5 * erfc(z.abs() / std::f64::consts::SQRT_2);
        result.status = TestStatus::Ok;
        result.z_score = Some(center / standard_deviation);
        result.p_value = Some(options.alternative.p_value(z, upper_tail));
        result
    }
}

fn centered_rank(offset: usize, block: usize, n: f64) -> f64 {
    offset as f64 + (block as f64 - n) / 2.0
}

fn untied_term(block: usize, n: f64) -> f64 {
    let count = block as f64;
    // Summing these terms gives n^3 - sum(count^3) without subtracting two
    // large, nearly equal quantities when an implicit zero tie dominates.
    count * (n - count) * (n + count)
}

fn float_order_key(value: f64) -> u64 {
    let bits = value.to_bits();
    let sign_bit = 1 << 63;
    if bits & sign_bit != 0 {
        !bits
    } else {
        bits ^ sign_bit
    }
}
