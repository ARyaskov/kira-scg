use rand::{RngExt, SeedableRng, rngs::StdRng, seq::index};
use serde::Serialize;

use super::Alternative;
use crate::{Error, Result};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, clap::ValueEnum)]
#[serde(rename_all = "snake_case")]
pub enum PValueMethod {
    #[default]
    Auto,
    Asymptotic,
    Exact,
    Permutation,
}

#[derive(Clone, Copy, Debug, Serialize)]
pub struct RankPValueOptions {
    pub method: PValueMethod,
    pub permutations: usize,
    pub seed: u64,
}

impl Default for RankPValueOptions {
    fn default() -> Self {
        Self {
            method: PValueMethod::Auto,
            permutations: 9_999,
            seed: 0,
        }
    }
}

impl RankPValueOptions {
    pub(super) fn validate(self) -> Result<()> {
        if self.permutations == 0 {
            return Err(Error::invalid("permutations must be positive"));
        }
        Ok(())
    }
}

/// Equal pooled ranks, stored as twice the distance from the overall mean rank.
pub(super) struct RankBlock {
    pub end: usize,
    pub count: usize,
    pub centered: i128,
}

pub(super) fn rank_p_value(
    blocks: &[RankBlock],
    sizes: [usize; 2],
    observed: i128,
    alternative: Alternative,
    options: RankPValueOptions,
    method: PValueMethod,
) -> Result<f64> {
    let [group, reference] = sizes;
    let total = group + reference;
    let draws = group.min(reference);
    let orientation = if group > reference { -1 } else { 1 };
    let null = Null {
        observed: observed * orientation,
        alternative: if orientation < 0 {
            match alternative {
                Alternative::Greater => Alternative::Less,
                Alternative::Less => Alternative::Greater,
                Alternative::TwoSided => Alternative::TwoSided,
            }
        } else {
            alternative
        },
    };
    match method {
        PValueMethod::Exact => exact(blocks, total, draws, null).ok_or_else(|| {
            Error::invalid("exact Wilcoxon null exceeds the enumeration limit; use permutation")
        }),
        PValueMethod::Permutation => Ok(permutation(blocks, total, draws, null, options)),
        PValueMethod::Auto | PValueMethod::Asymptotic => unreachable!(),
    }
}

pub(super) fn actual_method(
    requested: PValueMethod,
    block_count: usize,
    largest_block: usize,
    total: usize,
    min_group: usize,
) -> PValueMethod {
    if requested != PValueMethod::Auto {
        return requested;
    }
    let other = total - largest_block;
    if (block_count == 2 && min_group.min(other) <= 256) || total <= 16 || other <= 12 {
        PValueMethod::Exact
    } else if min_group <= 8 || min_group as f64 * (other as f64 / total as f64) < 5.0 {
        PValueMethod::Permutation
    } else {
        PValueMethod::Asymptotic
    }
}

#[derive(Clone, Copy)]
struct Null {
    observed: i128,
    alternative: Alternative,
}

struct TailWeights {
    lower: f64,
    upper: f64,
    total: f64,
}

impl TailWeights {
    fn new() -> Self {
        Self {
            lower: f64::NEG_INFINITY,
            upper: f64::NEG_INFINITY,
            total: f64::NEG_INFINITY,
        }
    }

    fn add(&mut self, sample: i128, log_weight: f64, null: Null) {
        self.total = log_add(self.total, log_weight);
        if sample <= null.observed {
            self.lower = log_add(self.lower, log_weight);
        }
        if sample >= null.observed {
            self.upper = log_add(self.upper, log_weight);
        }
    }

    fn log_p(self, alternative: Alternative) -> f64 {
        log_tail(self.lower, self.upper, self.total, alternative)
    }
}

fn log_tail(lower: f64, upper: f64, total: f64, alternative: Alternative) -> f64 {
    (match alternative {
        Alternative::Less => lower - total,
        Alternative::Greater => upper - total,
        Alternative::TwoSided => lower.min(upper) - total + std::f64::consts::LN_2,
    })
    .min(0.0)
}

fn log_add(a: f64, b: f64) -> f64 {
    let high = a.max(b);
    if high == f64::NEG_INFINITY {
        high
    } else {
        high + (a.min(b) - high).exp().ln_1p()
    }
}

fn exact(blocks: &[RankBlock], total: usize, draws: usize, null: Null) -> Option<f64> {
    if let [low, high] = blocks {
        // The count in the high-rank block has a hypergeometric distribution.
        let first = draws.saturating_sub(low.count);
        let last = high.count.min(draws);
        let mut log_weight = 0.0;
        let mut tails = TailWeights::new();
        for high_count in first..=last {
            let low_count = draws - high_count;
            let sample = low.centered * low_count as i128 + high.centered * high_count as i128;
            tails.add(sample, log_weight, null);
            if high_count < last {
                log_weight += log_choose_ratio(high.count, high_count)
                    - log_choose_ratio(low.count, low_count - 1);
            }
        }
        return Some(tails.log_p(null.alternative));
    }

    let (largest_index, largest) = blocks
        .iter()
        .enumerate()
        .max_by_key(|(_, block)| block.count)?;
    let other = total - largest.count;
    if total > 24 && other > 24 {
        return None;
    }
    // The largest tie block absorbs the remaining draws without enumerating zeros.
    let terms: Vec<_> = blocks
        .iter()
        .enumerate()
        .filter(|(index, _)| *index != largest_index)
        .map(|(_, block)| (block, log_choices(block.count, 0, draws)))
        .collect();
    let first = draws.saturating_sub(other);
    let mut enumeration = Enumeration {
        largest,
        largest_first: first,
        largest_weights: log_choices(largest.count, first, draws),
        null,
        tails: TailWeights::new(),
        budget: 200_000,
    };
    enumeration.visit(&terms, draws, 0, 0.0)?;
    Some(enumeration.tails.log_p(null.alternative))
}

fn log_choose_ratio(n: usize, k: usize) -> f64 {
    ((n - k) as f64).ln() - ((k + 1) as f64).ln()
}

fn log_choices(n: usize, first: usize, last: usize) -> Vec<f64> {
    let last = n.min(last);
    let mut log_weight = 0.0;
    let mut weights = vec![0.0];
    for count in first..last {
        log_weight += log_choose_ratio(n, count);
        weights.push(log_weight);
    }
    weights
}

struct Enumeration<'a> {
    largest: &'a RankBlock,
    largest_first: usize,
    largest_weights: Vec<f64>,
    null: Null,
    tails: TailWeights,
    budget: usize,
}

impl Enumeration<'_> {
    fn visit(
        &mut self,
        terms: &[(&RankBlock, Vec<f64>)],
        draws: usize,
        centered: i128,
        log_weight: f64,
    ) -> Option<()> {
        self.budget = self.budget.checked_sub(1)?;
        match terms.split_first() {
            Some(((block, weights), rest)) => {
                for (count, weight) in weights.iter().take(draws + 1).enumerate() {
                    self.visit(
                        rest,
                        draws - count,
                        centered + count as i128 * block.centered,
                        log_weight + weight,
                    )?;
                }
            }
            None if draws <= self.largest.count => {
                self.tails.add(
                    centered + draws as i128 * self.largest.centered,
                    log_weight + self.largest_weights[draws - self.largest_first],
                    self.null,
                );
            }
            None => {}
        }
        Some(())
    }
}

fn permutation(
    blocks: &[RankBlock],
    total: usize,
    draws: usize,
    null: Null,
    options: RankPValueOptions,
) -> f64 {
    let mut rng = StdRng::seed_from_u64(options.seed);
    let modal = blocks
        .iter()
        .enumerate()
        .max_by_key(|(_, block)| block.count);
    // Add the observed sample to both inclusive Monte Carlo tails.
    let mut lower = 1.0_f64;
    let mut upper = 1.0_f64;
    for _ in 0..options.permutations {
        let sample = if let Some((modal_index, modal)) = modal
            && total - modal.count < draws
        {
            // Sample membership for the rare ranks, conditional on how many
            // group labels remain, without iterating over a large zero block.
            let mut sample = modal.centered * draws as i128;
            let (mut remaining, mut population) = (draws, total);
            for (index, block) in blocks.iter().enumerate() {
                if index != modal_index {
                    let delta = block.centered - modal.centered;
                    for _ in 0..block.count {
                        if rng.random_range(0..population) < remaining {
                            sample += delta;
                            remaining -= 1;
                        }
                        population -= 1;
                    }
                }
            }
            sample
        } else {
            index::sample(&mut rng, total, draws)
                .into_iter()
                .map(|index| blocks[blocks.partition_point(|block| block.end <= index)].centered)
                .sum()
        };
        if sample <= null.observed {
            lower += 1.0;
        }
        if sample >= null.observed {
            upper += 1.0;
        }
    }
    log_tail(
        lower.ln(),
        upper.ln(),
        (options.permutations as f64 + 1.0).ln(),
        null.alternative,
    )
}
