//! Corrected, deterministically ranked exploratory cell-level markers.

use std::time::Instant;

use serde::Serialize;

use crate::de::{
    Alternative, Contrasts, DifferentialExpression, EffectConfig, EffectWorkspace, GeneEffect,
    TestStatus, WilcoxonAnalysis, WilcoxonOptions, welch,
};
use crate::metadata::GroupAssignments;
use crate::pipeline::log_step;
use crate::types::Dataset;
use crate::{Error, Result};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, clap::ValueEnum)]
#[serde(rename_all = "snake_case")]
pub enum Adjustment {
    #[default]
    Bh,
    Bonferroni,
    None,
}

/// Adjust one family of tests. Missing p-values are excluded from the family.
pub fn adjust_p_values(values: &[Option<f64>], method: Adjustment) -> Result<Vec<Option<f64>>> {
    let defined: Vec<_> = values
        .iter()
        .enumerate()
        .filter_map(|(index, &p)| p.map(|p| (index, p)))
        .collect();
    if defined.iter().any(|&(_, p)| !(0.0..=1.0).contains(&p)) {
        return Err(Error::invalid("p-values must be finite and in [0, 1]"));
    }
    let tests = defined.len() as f64;
    let mut adjusted = values.to_vec();
    match method {
        Adjustment::None => (),
        Adjustment::Bonferroni => {
            for (index, p) in defined {
                adjusted[index] = Some((p * tests).min(1.0));
            }
        }
        Adjustment::Bh => {
            let mut ordered = defined;
            ordered.sort_unstable_by(|a, b| a.1.total_cmp(&b.1).then(a.0.cmp(&b.0)));
            let mut minimum = 1.0f64;
            for (rank, (index, p)) in ordered.into_iter().enumerate().rev() {
                minimum = minimum.min(p * tests / (rank + 1) as f64);
                adjusted[index] = Some(minimum);
            }
        }
    }
    Ok(adjusted)
}

#[derive(Clone, Copy, Debug, Default, Serialize, clap::ValueEnum)]
#[serde(rename_all = "snake_case")]
pub enum Method {
    #[default]
    Wilcoxon,
    Welch,
}

#[derive(Clone, Copy, Debug, Default, Serialize, clap::ValueEnum)]
#[serde(rename_all = "snake_case")]
pub enum Direction {
    #[default]
    Both,
    Positive,
    Negative,
}

#[derive(Clone, Copy, Debug, Default, Serialize, clap::ValueEnum)]
#[serde(rename_all = "snake_case")]
pub enum RankBy {
    #[default]
    AdjustedP,
    PValue,
    Statistic,
    Log2FoldChange,
    Auroc,
}

#[derive(Clone, Debug, Serialize)]
pub struct MarkerConfig {
    pub method: Method,
    pub alternative: Alternative,
    pub tie_correction: bool,
    pub continuity_correction: bool,
    pub fold_change: Option<EffectConfig>,
    pub adjustment: Adjustment,
    pub direction: Direction,
    pub rank_by: RankBy,
    pub min_detected: f64,
    pub min_log2_fold_change: f64,
    pub top: Option<usize>,
}

impl MarkerConfig {
    fn validate(&self, dataset: &Dataset) -> Result<()> {
        let scale = dataset.expression().scale;
        if !scale.supports_markers() {
            return Err(Error::invalid(
                "marker discovery requires a declared expression scale",
            ));
        }
        if !(0.0..=1.0).contains(&self.min_detected)
            || !self.min_log2_fold_change.is_finite()
            || self.min_log2_fold_change < 0.0
        {
            return Err(Error::invalid(
                "invalid marker detection or effect threshold",
            ));
        }
        if (matches!(self.rank_by, RankBy::Log2FoldChange) || self.min_log2_fold_change > 0.0)
            && self.fold_change.is_none()
        {
            return Err(Error::invalid(
                "this marker ranking or filter requires fold change",
            ));
        }
        if matches!(self.rank_by, RankBy::Auroc) && matches!(self.method, Method::Welch) {
            return Err(Error::invalid("AUROC ranking requires Wilcoxon"));
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Marker {
    pub gene: usize,
    pub effect: GeneEffect,
    pub statistic: Option<f64>,
    pub u: Option<f64>,
    pub z_score: Option<f64>,
    pub auroc: Option<f64>,
    pub p_value: Option<f64>,
    pub p_adjusted: Option<f64>,
    pub status: TestStatus,
}

pub struct MarkerResults {
    pub contrasts: Vec<ContrastMarkers>,
}

pub struct ContrastMarkers {
    pub comparison: crate::de::Comparison,
    pub n_tests: usize,
    pub markers: Vec<Marker>,
}

pub fn discover(
    dataset: &Dataset,
    groups: &GroupAssignments,
    contrasts: Contrasts,
    config: &MarkerConfig,
) -> Result<MarkerResults> {
    config.validate(dataset)?;
    let comparisons = contrasts.comparisons(groups)?;
    let started = Instant::now();
    let analysis = DifferentialExpression::new(dataset, groups)?;
    log_step("markers-index", started, "");
    let mut families: Vec<_> = comparisons
        .iter()
        .map(|_| Vec::<Option<f64>>::new())
        .collect();
    let mut output: Vec<_> = comparisons
        .into_iter()
        .map(|comparison| ContrastMarkers {
            comparison,
            n_tests: 0,
            markers: Vec::new(),
        })
        .collect();
    let started = Instant::now();
    test_genes(
        dataset,
        &analysis,
        contrasts,
        config,
        output.len(),
        |markers| {
            for (index, &marker) in markers.iter().enumerate() {
                families[index].push(marker.p_value);
                if passes_filters(&marker, config) {
                    output[index].markers.push(marker);
                }
            }
        },
    )?;
    log_step("markers-tests", started, "");
    let started = Instant::now();
    for (contrast, p_values) in output.iter_mut().zip(families) {
        contrast.n_tests = p_values.iter().flatten().count();
        let adjusted = adjust_p_values(&p_values, config.adjustment)?;
        for marker in &mut contrast.markers {
            marker.p_adjusted = adjusted[marker.gene];
        }
        let compare = |a: &Marker, b: &Marker| {
            let key_a = ranking_key(a, config);
            let key_b = ranking_key(b, config);
            key_b
                .total_cmp(&key_a)
                .then_with(|| {
                    a.p_value
                        .unwrap_or(f64::INFINITY)
                        .total_cmp(&b.p_value.unwrap_or(f64::INFINITY))
                })
                .then_with(|| a.gene.cmp(&b.gene))
        };
        if let Some(top) = config.top
            && top < contrast.markers.len()
        {
            contrast.markers.select_nth_unstable_by(top, compare);
            contrast.markers.truncate(top);
        }
        contrast.markers.sort_unstable_by(compare);
    }
    log_step("markers-adjust", started, "");
    Ok(MarkerResults { contrasts: output })
}

struct MarkerWorkspace<'a, 'data> {
    effects: EffectWorkspace<'a, 'data>,
    ranks: Option<WilcoxonAnalysis<'a, 'data>>,
    alternative: Alternative,
}

impl<'a, 'data> MarkerWorkspace<'a, 'data> {
    fn new(
        analysis: &'a DifferentialExpression<'data>,
        contrasts: Contrasts,
        config: &MarkerConfig,
    ) -> Result<Self> {
        let effects = analysis.effects(contrasts, config.fold_change)?;
        let ranks = match config.method {
            Method::Welch => None,
            Method::Wilcoxon => Some(analysis.wilcoxon(
                contrasts,
                WilcoxonOptions {
                    alternative: config.alternative,
                    tie_correction: config.tie_correction,
                    continuity_correction: config.continuity_correction,
                },
            )?),
        };
        Ok(Self {
            effects,
            ranks,
            alternative: config.alternative,
        })
    }

    fn gene(&mut self, gene: usize, output: &mut Vec<Marker>) -> Result<()> {
        let effects = self.effects.gene(gene)?;
        let ranks = self
            .ranks
            .as_mut()
            .map(|analysis| analysis.gene(gene))
            .transpose()?;
        output.extend(effects.iter().enumerate().map(|(index, &effect)| {
            if let Some(ranks) = ranks {
                let rank = ranks[index];
                Marker {
                    gene,
                    effect,
                    statistic: rank.z_score,
                    z_score: rank.z_score,
                    u: rank.u,
                    auroc: rank.auroc,
                    p_value: rank.p_value,
                    p_adjusted: None,
                    status: rank.status,
                }
            } else {
                let result = welch(effect.group, effect.reference, self.alternative);
                Marker {
                    gene,
                    effect,
                    statistic: result.statistic,
                    z_score: None,
                    u: None,
                    auroc: None,
                    p_value: result.p_value,
                    p_adjusted: None,
                    status: result.status,
                }
            }
        }));
        Ok(())
    }
}

fn test_genes(
    dataset: &Dataset,
    analysis: &DifferentialExpression<'_>,
    contrasts: Contrasts,
    config: &MarkerConfig,
    comparisons: usize,
    mut visit: impl FnMut(&[Marker]),
) -> Result<()> {
    let make = || MarkerWorkspace::new(analysis, contrasts, config);
    #[cfg(feature = "threads")]
    {
        const BATCH_ROWS: usize = 8192;
        let workers = rayon::current_num_threads()
            .min(16)
            .min((BATCH_ROWS / comparisons).max(1));
        if workers > 1 && dataset.n_genes() >= 64 && dataset.nnz() >= 50_000 {
            use rayon::prelude::*;
            let per_worker = (BATCH_ROWS / comparisons / workers).clamp(1, 128);
            let mut workspaces = (0..workers)
                .map(|_| Ok((make()?, Vec::with_capacity(per_worker * comparisons))))
                .collect::<Result<Vec<_>>>()?;
            for batch in (0..dataset.n_genes()).step_by(workers * per_worker) {
                workspaces.par_iter_mut().enumerate().try_for_each(
                    |(index, (work, output))| -> Result<()> {
                        output.clear();
                        let first = batch + index * per_worker;
                        for gene in first..(first + per_worker).min(dataset.n_genes()) {
                            work.gene(gene, output)?;
                        }
                        Ok(())
                    },
                )?;
                for (_, rows) in &workspaces {
                    for gene in rows.chunks_exact(comparisons) {
                        visit(gene);
                    }
                }
            }
            return Ok(());
        }
    }
    let mut workspace = make()?;
    let mut rows = Vec::with_capacity(comparisons);
    for gene in 0..dataset.n_genes() {
        rows.clear();
        workspace.gene(gene, &mut rows)?;
        visit(&rows);
    }
    Ok(())
}

fn passes_filters(marker: &Marker, config: &MarkerConfig) -> bool {
    let effect = marker.effect;
    let detection = effect
        .group
        .detected_fraction
        .max(effect.reference.detected_fraction);
    let size = effect.log2_fold_change;
    let sign = size.unwrap_or(effect.mean_difference);
    if detection < config.min_detected
        || (config.min_log2_fold_change > 0.0
            && size.is_none_or(|value| value.abs() < config.min_log2_fold_change))
    {
        return false;
    }
    match config.direction {
        Direction::Both => true,
        Direction::Positive => sign > 0.0,
        Direction::Negative => sign < 0.0,
    }
}

fn ranking_key(marker: &Marker, config: &MarkerConfig) -> f64 {
    let orient = |value: f64| match config.direction {
        Direction::Both => value.abs(),
        Direction::Positive => value,
        Direction::Negative => -value,
    };
    let key = match config.rank_by {
        RankBy::AdjustedP => marker.p_adjusted.map(|p| -p),
        RankBy::PValue => marker.p_value.map(|p| -p),
        RankBy::Statistic => marker.statistic.map(orient),
        RankBy::Log2FoldChange => marker.effect.log2_fold_change.map(orient),
        RankBy::Auroc => marker.auroc.map(|auc| orient(auc - 0.5)),
    };
    key.unwrap_or(f64::NEG_INFINITY)
}
