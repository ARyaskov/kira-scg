//! Sparse group statistics and differential expression.

use serde::Serialize;

use crate::metadata::GroupAssignments;
use crate::stats::{GeneIndex, Moments, cell_positions_for_genes};
use crate::types::{Dataset, ExpressionScale};
use crate::{Error, Result};

mod rank_null;
mod welch;
mod wilcoxon;

pub use rank_null::{PValueMethod, RankPValueOptions};
pub use welch::{WelchResult, welch};
pub use wilcoxon::{
    WilcoxonAnalysis, WilcoxonOptions, WilcoxonResult, wilcoxon_sparse,
    wilcoxon_sparse_with_p_value,
};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, clap::ValueEnum)]
#[serde(rename_all = "snake_case")]
pub enum Alternative {
    #[default]
    TwoSided,
    Greater,
    Less,
}

impl Alternative {
    fn p_value(self, statistic: f64, upper_tail_at_abs: f64) -> f64 {
        match self {
            Self::TwoSided => 2.0 * upper_tail_at_abs,
            Self::Greater if statistic >= 0.0 => upper_tail_at_abs,
            Self::Less if statistic <= 0.0 => upper_tail_at_abs,
            Self::Greater | Self::Less => 1.0 - upper_tail_at_abs,
        }
    }

    fn log_p_value(self, statistic: f64, log_upper_tail_at_abs: f64) -> f64 {
        match self {
            Self::TwoSided => log_upper_tail_at_abs + std::f64::consts::LN_2,
            Self::Greater if statistic >= 0.0 => log_upper_tail_at_abs,
            Self::Less if statistic <= 0.0 => log_upper_tail_at_abs,
            Self::Greater | Self::Less => (-log_upper_tail_at_abs.exp()).ln_1p(),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum TestStatus {
    Ok,
    InsufficientObservations,
    ZeroVariance,
    InvalidInput,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
pub struct Comparison {
    pub group: usize,
    /// None denotes all other assigned cells.
    pub reference: Option<usize>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Contrasts {
    Pairwise { group: usize, reference: usize },
    OneVsRest { group: usize },
    AllVsRest,
}

impl Contrasts {
    pub fn comparisons(self, groups: &GroupAssignments) -> Result<Vec<Comparison>> {
        let count = groups.groups().len();
        if count < 2 {
            return Err(Error::invalid(
                "a contrast requires at least two nonempty groups",
            ));
        }
        let comparisons = match self {
            Self::Pairwise { group, reference }
                if group < count && reference < count && group != reference =>
            {
                vec![Comparison {
                    group,
                    reference: Some(reference),
                }]
            }
            Self::OneVsRest { group } if group < count => vec![Comparison {
                group,
                reference: None,
            }],
            Self::AllVsRest => (0..count)
                .map(|group| Comparison {
                    group,
                    reference: None,
                })
                .collect(),
            _ => {
                return Err(Error::invalid(
                    "contrast contains an invalid group or reference",
                ));
            }
        };
        Ok(comparisons)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum FoldChange {
    /// Back-transform the group mean of logged values, then add the pseudocount.
    Scanpy,
    /// Average back-transformed values, adding the pseudocount to each group sum.
    Seurat,
}

#[derive(Clone, Copy, Debug, Serialize)]
pub struct EffectConfig {
    pub convention: FoldChange,
    pub pseudocount: f64,
}

#[derive(Clone, Copy, Debug, Serialize)]
pub struct GroupStatistics {
    pub size: usize,
    pub expressing: usize,
    pub mean: f64,
    pub sample_variance: Option<f64>,
    pub detected_fraction: f64,
}

#[derive(Clone, Copy, Debug, Serialize)]
pub struct GeneEffect {
    pub comparison: Comparison,
    pub group: GroupStatistics,
    pub reference: GroupStatistics,
    pub mean_difference: f64,
    pub log2_fold_change: Option<f64>,
}

pub struct DifferentialExpression<'a> {
    dataset: &'a Dataset,
    groups: &'a GroupAssignments,
    index: Option<GeneIndex<'a>>,
}

impl<'a> DifferentialExpression<'a> {
    /// The assignments must describe the dataset's cell axis in the same order.
    pub fn new(dataset: &'a Dataset, groups: &'a GroupAssignments) -> Result<Self> {
        let mut analysis = Self::without_index(dataset, groups)?;
        analysis.index = Some(GeneIndex::compact(dataset)?);
        Ok(analysis)
    }

    pub(crate) fn without_index(
        dataset: &'a Dataset,
        groups: &'a GroupAssignments,
    ) -> Result<Self> {
        if dataset.n_cells() != groups.n_cells() {
            return Err(Error::invalid(
                "group assignments do not match dataset cell count",
            ));
        }
        Ok(Self {
            dataset,
            groups,
            index: None,
        })
    }

    pub(crate) fn indexed_block(
        dataset: &'a Dataset,
        groups: &'a GroupAssignments,
        first_gene: usize,
        counts: &[usize],
    ) -> Result<Self> {
        let mut analysis = Self::without_index(dataset, groups)?;
        analysis.index = Some(GeneIndex::compact_block(dataset, first_gene, counts)?);
        Ok(analysis)
    }

    /// Visit each gene in source order, with contrasts in group order.
    ///
    /// A single workspace is reused and the result slice is valid for the current
    /// callback only. If no fold-change configuration is supplied, group statistics
    /// are available on the stored scale.
    pub fn for_each_gene(
        &self,
        contrasts: Contrasts,
        fold_change: Option<EffectConfig>,
        mut visit: impl FnMut(usize, &[GeneEffect]) -> Result<()>,
    ) -> Result<()> {
        let mut workspace = self.effects(contrasts, fold_change)?;
        for gene in 0..self.dataset.n_genes() {
            visit(gene, workspace.gene(gene)?)?;
        }
        Ok(())
    }

    pub(crate) fn effects(
        &self,
        contrasts: Contrasts,
        fold_change: Option<EffectConfig>,
    ) -> Result<EffectWorkspace<'_, 'a>> {
        let comparisons = contrasts.comparisons(self.groups)?;
        let scale = self.dataset.expression().scale;
        if let Some(config) = fold_change {
            if !scale.supports_fold_change() {
                return Err(Error::invalid(
                    "fold change requires a known linear or log1p scale",
                ));
            }
            if !config.pseudocount.is_finite() || config.pseudocount <= 0.0 {
                return Err(Error::invalid(
                    "fold-change pseudocount must be finite and positive",
                ));
            }
        }
        let log_factor = match scale {
            ExpressionScale::Log1pNormalized { log_base, .. } => Some(log_base.ln()),
            _ => None,
        };
        let back_transform =
            log_factor.filter(|_| fold_change.is_some_and(|c| c.convention == FoldChange::Seurat));
        Ok(EffectWorkspace {
            analysis: self,
            workspace: Workspace::new(self.groups.groups().len(), &comparisons),
            results: Vec::with_capacity(comparisons.len()),
            comparisons,
            fold_change,
            log_factor,
            back_transform,
        })
    }
}

pub(crate) struct EffectWorkspace<'a, 'data> {
    analysis: &'a DifferentialExpression<'data>,
    comparisons: Vec<Comparison>,
    workspace: Workspace,
    results: Vec<GeneEffect>,
    fold_change: Option<EffectConfig>,
    log_factor: Option<f64>,
    back_transform: Option<f64>,
}

impl EffectWorkspace<'_, '_> {
    pub(crate) fn gene(&mut self, gene: usize) -> Result<&[GeneEffect]> {
        self.workspace
            .populate(self.analysis, gene, self.back_transform);
        self.collect()
    }

    pub(crate) fn for_each_gene_csc(
        &mut self,
        mut visit: impl FnMut(usize, &[GeneEffect]),
    ) -> Result<()> {
        const BLOCK_BYTES: usize = 32 * 1024 * 1024;
        let dataset = self.analysis.dataset;
        let groups = self.analysis.groups;
        let group_count = groups.groups().len();
        let block_size = (BLOCK_BYTES / size_of::<Accumulator>() / group_count)
            .max(1)
            .min(dataset.n_genes().max(1));
        let accumulator_count = block_size
            .checked_mul(group_count)
            .ok_or_else(|| Error::invalid("Welch accumulator dimensions overflow"))?;
        let mut block = Vec::new();
        block
            .try_reserve_exact(accumulator_count)
            .map_err(|_| Error::invalid("cannot allocate Welch accumulators"))?;
        block.resize(accumulator_count, Accumulator::default());
        let matrix = dataset.matrix();
        let exact = dataset.integer_expression();
        for start in (0..dataset.n_genes()).step_by(block_size) {
            let end = start.saturating_add(block_size).min(dataset.n_genes());
            let genes = start..end;
            block.fill(Accumulator::default());
            for (cell, group) in groups.iter().enumerate() {
                let Some(group) = group else { continue };
                for position in cell_positions_for_genes(matrix, cell, &genes) {
                    let value = exact.map_or_else(
                        || f64::from(matrix.values()[position]),
                        |values| values[position] as f64,
                    );
                    let gene = matrix.row_idx()[position] as usize - start;
                    block[gene * group_count + group].push(value, self.back_transform);
                }
            }
            for (offset, accumulators) in block
                .chunks_exact(group_count)
                .take(end - start)
                .enumerate()
            {
                self.workspace.groups.copy_from_slice(accumulators);
                self.workspace.finish(groups);
                visit(start + offset, self.collect()?);
            }
        }
        Ok(())
    }

    fn collect(&mut self) -> Result<&[GeneEffect]> {
        self.results.clear();
        for &comparison in &self.comparisons {
            let group = self.workspace.groups[comparison.group];
            let reference = match comparison.reference {
                Some(id) => self.workspace.groups[id],
                None => {
                    let mut prefix = self.workspace.prefix[comparison.group];
                    prefix.merge(self.workspace.suffix[comparison.group]);
                    prefix
                }
            };
            self.results.push(GeneEffect {
                comparison,
                group: group.statistics(),
                reference: reference.statistics(),
                mean_difference: group.mean() - reference.mean(),
                log2_fold_change: self
                    .fold_change
                    .map(|config| log_fold_change(group, reference, config, self.log_factor))
                    .transpose()?,
            });
        }
        Ok(&self.results)
    }
}

#[derive(Clone, Copy, Default)]
struct Accumulator {
    moments: Moments,
    expressing: usize,
    linear_sum: f64,
}

impl Accumulator {
    fn push(&mut self, value: f64, back_transform: Option<f64>) {
        self.moments.push(value);
        self.linear_sum += match back_transform {
            Some(factor) => (value * factor).exp_m1(),
            None => value,
        };
        self.expressing += 1;
    }

    fn merge(&mut self, other: Self) {
        self.moments.merge(other.moments);
        self.expressing += other.expressing;
        self.linear_sum += other.linear_sum;
    }

    fn mean(self) -> f64 {
        self.moments.mean().unwrap_or_default()
    }

    fn statistics(self) -> GroupStatistics {
        let size = self.moments.count();
        GroupStatistics {
            size,
            expressing: self.expressing,
            mean: self.mean(),
            sample_variance: self.moments.sample_variance(),
            detected_fraction: self.expressing as f64 / size as f64,
        }
    }
}

struct Workspace {
    groups: Vec<Accumulator>,
    prefix: Vec<Accumulator>,
    suffix: Vec<Accumulator>,
}

impl Workspace {
    fn new(groups: usize, comparisons: &[Comparison]) -> Self {
        let rest_count = if comparisons.iter().any(|c| c.reference.is_none()) {
            groups
        } else {
            0
        };
        Self {
            groups: vec![Accumulator::default(); groups],
            prefix: vec![Accumulator::default(); rest_count],
            suffix: vec![Accumulator::default(); rest_count],
        }
    }

    fn populate(
        &mut self,
        analysis: &DifferentialExpression<'_>,
        gene: usize,
        back_transform: Option<f64>,
    ) {
        self.groups.fill(Accumulator::default());
        let index = analysis
            .index
            .as_ref()
            .expect("indexed differential expression");
        for (cell, value) in index.values(gene).expect("valid gene index") {
            if value == 0.0 {
                continue;
            }
            if let Some(group) = analysis.groups.group_of(cell) {
                self.groups[group].push(value, back_transform);
            }
        }
        self.finish(analysis.groups);
    }

    fn finish(&mut self, groups: &GroupAssignments) {
        for (acc, group) in self.groups.iter_mut().zip(groups.groups()) {
            acc.moments = acc
                .moments
                .with_zeros(group.size)
                .expect("one entry per cell");
        }
        let mut running = Accumulator::default();
        for (prefix, &group) in self.prefix.iter_mut().zip(&self.groups) {
            *prefix = running;
            running.merge(group);
        }
        running = Accumulator::default();
        for (suffix, &group) in self.suffix.iter_mut().rev().zip(self.groups.iter().rev()) {
            *suffix = running;
            running.merge(group);
        }
    }
}

fn log_fold_change(
    group: Accumulator,
    reference: Accumulator,
    config: EffectConfig,
    log_factor: Option<f64>,
) -> Result<f64> {
    let pseudocount = config.pseudocount;
    let log_mean = |sample: Accumulator| {
        let n = sample.moments.count() as f64;
        match config.convention {
            FoldChange::Scanpy => {
                let mean = sample.mean();
                let linear = match log_factor {
                    Some(factor) => (mean * factor).exp_m1(),
                    None => mean,
                };
                log_sum(linear, pseudocount)
            }
            FoldChange::Seurat => log_sum(sample.linear_sum, pseudocount) - n.ln(),
        }
    };
    let value = (log_mean(group) - log_mean(reference)) / std::f64::consts::LN_2;
    if !value.is_finite() {
        return Err(Error::invalid(
            "nonfinite fold change on the declared expression scale",
        ));
    }
    Ok(value)
}

fn log_sum(a: f64, b: f64) -> f64 {
    let larger = a.max(b);
    let smaller = a.min(b);
    larger.ln() + (smaller / larger).ln_1p()
}
