use libm::erfc;

use crate::{Error, Result};

use super::rank_null::{PValueMethod, RankBlock, RankPValueOptions, actual_method, rank_p_value};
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
    pub log_p_value: Option<f64>,
    pub p_value_method: Option<PValueMethod>,
}

/// Reusable scratch space for sparse Wilcoxon testing.
pub struct WilcoxonAnalysis<'a, 'data> {
    analysis: &'a DifferentialExpression<'data>,
    comparisons: Vec<Comparison>,
    options: WilcoxonOptions,
    p_value: RankPValueOptions,
    min_group: usize,
    work: RankWorkspace,
    results: Vec<WilcoxonResult>,
}

impl<'data> DifferentialExpression<'data> {
    pub fn wilcoxon(
        &self,
        contrasts: Contrasts,
        options: WilcoxonOptions,
    ) -> Result<WilcoxonAnalysis<'_, 'data>> {
        self.wilcoxon_with_p_value(
            contrasts,
            options,
            RankPValueOptions {
                method: PValueMethod::Asymptotic,
                ..RankPValueOptions::default()
            },
        )
    }

    pub fn wilcoxon_with_p_value(
        &self,
        contrasts: Contrasts,
        options: WilcoxonOptions,
        p_value: RankPValueOptions,
    ) -> Result<WilcoxonAnalysis<'_, 'data>> {
        p_value.validate()?;
        let comparisons = contrasts.comparisons(self.groups)?;
        let first = comparisons[0];
        let sizes = self.groups.groups().iter().enumerate().map(|(id, group)| {
            if first.reference.is_none() || first.reference == Some(id) || first.group == id {
                group.size
            } else {
                0
            }
        });
        let work = RankWorkspace::new(sizes);
        let min_group = comparisons
            .iter()
            .map(|comparison| {
                let group = work.sizes[comparison.group];
                group.min(work.total - group)
            })
            .min()
            .unwrap_or_default();
        Ok(WilcoxonAnalysis {
            analysis: self,
            work,
            options,
            results: Vec::with_capacity(comparisons.len()),
            comparisons,
            p_value,
            min_group,
        })
    }
}

impl WilcoxonAnalysis<'_, '_> {
    /// Evaluate one gene. Results follow the same contrast order as group statistics.
    pub fn gene(&mut self, gene: usize) -> Result<&[WilcoxonResult]> {
        let positions = self
            .analysis
            .index
            .as_ref()
            .expect("indexed differential expression")
            .position_iter(gene)
            .ok_or_else(|| Error::invalid("Wilcoxon gene index is out of bounds"))?;
        let exact = self.analysis.dataset.integer_expression();
        let values = self.analysis.dataset.matrix().values();
        self.work.clear();
        let zero = if exact.is_some() {
            0
        } else {
            float_order_key(0.0)
        };
        for (cell, position) in positions {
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
        self.work.rank(zero, self.p_value.method, self.min_group);
        self.results.clear();
        for comparison in &self.comparisons {
            self.results.push(
                self.work
                    .test(comparison.group, self.options, self.p_value)?,
            );
        }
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
    wilcoxon_sparse_with_p_value(
        group,
        group_size,
        reference,
        reference_size,
        options,
        RankPValueOptions {
            method: PValueMethod::Asymptotic,
            ..RankPValueOptions::default()
        },
    )
}

/// Evaluate sparse signed data with an explicitly selected null distribution.
pub fn wilcoxon_sparse_with_p_value(
    group: &[f64],
    group_size: usize,
    reference: &[f64],
    reference_size: usize,
    options: WilcoxonOptions,
    p_value: RankPValueOptions,
) -> Result<WilcoxonResult> {
    p_value.validate()?;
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
    work.rank(
        float_order_key(0.0),
        p_value.method,
        group_size.min(reference_size),
    );
    work.test(0, options, p_value)
}

struct RankWorkspace {
    entries: Vec<(u64, usize)>,
    sizes: Vec<usize>,
    zero_counts: Vec<usize>,
    centered_ranks: Vec<i128>,
    blocks: Vec<RankBlock>,
    block_count: usize,
    largest_block: usize,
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
            centered_ranks: vec![0; sizes.len()],
            blocks: Vec::new(),
            block_count: 0,
            largest_block: 0,
            sizes,
            tie_factor: 1.0,
        }
    }

    fn clear(&mut self) {
        self.entries.clear();
        self.zero_counts.copy_from_slice(&self.sizes);
        self.centered_ranks.fill(0);
        self.blocks.clear();
    }

    fn add(&mut self, group: usize, key: u64) {
        self.entries.push((key, group));
        self.zero_counts[group] -= 1;
    }

    fn rank(&mut self, zero_key: u64, method: PValueMethod, min_group: usize) {
        self.entries.sort_unstable_by_key(|&(key, _)| key);
        let before_zero = self.entries.partition_point(|&(key, _)| key < zero_key);
        let zeros: usize = self.zero_counts.iter().copied().sum();
        let n = self.total as f64;
        let zero_rank = centered_rank(before_zero, zeros, self.total);
        for (rank, &count) in self.centered_ranks.iter_mut().zip(&self.zero_counts) {
            *rank = zero_rank * count as i128;
        }
        let mut correction = untied_term(zeros, n);
        self.block_count = usize::from(zeros != 0);
        self.largest_block = zeros;
        for (entries, mut offset) in [
            (&self.entries[..before_zero], 0),
            (&self.entries[before_zero..], before_zero + zeros),
        ] {
            for block in entries.chunk_by(|a, b| a.0 == b.0) {
                let contribution = centered_rank(offset, block.len(), self.total);
                for &(_, group) in block {
                    self.centered_ranks[group] += contribution;
                }
                offset += block.len();
                self.block_count += 1;
                self.largest_block = self.largest_block.max(block.len());
                correction += untied_term(block.len(), n);
            }
        }
        self.tie_factor = correction / (n * (n - 1.0) * (n + 1.0));
        if self.block_count > 1 && self.method(method, min_group) != PValueMethod::Asymptotic {
            let mut offset = 0;
            for (index, entries) in [&self.entries[..before_zero], &self.entries[before_zero..]]
                .into_iter()
                .enumerate()
            {
                if index == 1 && zeros != 0 {
                    self.blocks.push(RankBlock {
                        end: offset + zeros,
                        count: zeros,
                        centered: zero_rank,
                    });
                    offset += zeros;
                }
                for block in entries.chunk_by(|a, b| a.0 == b.0) {
                    self.blocks.push(RankBlock {
                        end: offset + block.len(),
                        count: block.len(),
                        centered: centered_rank(offset, block.len(), self.total),
                    });
                    offset += block.len();
                }
            }
        }
    }

    fn method(&self, requested: PValueMethod, min_group: usize) -> PValueMethod {
        actual_method(
            requested,
            self.block_count,
            self.largest_block,
            self.total,
            min_group,
        )
    }

    fn test(
        &self,
        group: usize,
        options: WilcoxonOptions,
        p_value: RankPValueOptions,
    ) -> Result<WilcoxonResult> {
        let n_group = self.sizes[group];
        let n_reference = self.total - n_group;
        let mut result = WilcoxonResult {
            status: TestStatus::InsufficientObservations,
            u: None,
            z_score: None,
            auroc: None,
            p_value: None,
            log_p_value: None,
            p_value_method: None,
        };
        if n_group == 0 || n_reference == 0 {
            return Ok(result);
        }
        let pairs = n_group as f64 * n_reference as f64;
        let observed = self.centered_ranks[group];
        let center = observed as f64 / 2.0;
        let u = (center + pairs / 2.0).clamp(0.0, pairs);
        result.u = Some(u);
        result.auroc = Some(u / pairs);
        let variance = pairs * (self.total as f64 + 1.0) / 12.0
            * if options.tie_correction {
                self.tie_factor
            } else {
                1.0
            };
        if variance == 0.0 || (p_value.method != PValueMethod::Asymptotic && self.block_count == 1)
        {
            result.status = TestStatus::ZeroVariance;
            return Ok(result);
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
        let method = self.method(p_value.method, n_group.min(n_reference));
        let log_p_value = if method == PValueMethod::Asymptotic {
            options.alternative.log_p_value(z, log_normal_sf(z.abs()))
        } else {
            rank_p_value(
                &self.blocks,
                [n_group, n_reference],
                observed,
                options.alternative,
                p_value,
                method,
            )?
        };
        result.status = TestStatus::Ok;
        result.z_score = Some(center / standard_deviation);
        result.p_value_method = Some(method);
        result.log_p_value = Some(log_p_value);
        result.p_value = Some(log_p_value.exp());
        Ok(result)
    }
}

fn centered_rank(offset: usize, block: usize, n: usize) -> i128 {
    2 * offset as i128 + block as i128 - n as i128
}

fn log_normal_sf(z: f64) -> f64 {
    if z < 35.0 {
        (0.5 * erfc(z / std::f64::consts::SQRT_2)).ln()
    } else {
        // The alternating Mills ratio expansion is accurate here to f64
        // precision and avoids rounding the ordinary tail probability to zero.
        let x = z.recip().powi(2);
        let correction = x * (-1.0 + x * (3.0 + x * (-15.0 + x * (105.0 - 945.0 * x))));
        -0.5 * z * z - z.ln() - 0.5 * std::f64::consts::TAU.ln() + correction.ln_1p()
    }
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
