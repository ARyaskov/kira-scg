//! Corrected, deterministically ranked exploratory cell-level markers.

use std::{cmp::Ordering, collections::BinaryHeap, ops::Range, time::Instant};

use serde::Serialize;

use crate::de::{
    Alternative, Contrasts, DifferentialExpression, EffectConfig, EffectWorkspace, GeneEffect,
    PValueMethod, RankPValueOptions, TestStatus, WilcoxonAnalysis, WilcoxonOptions, welch,
};
use crate::metadata::GroupAssignments;
use crate::pipeline::log_step;
use crate::stats::GeneIndex;
use crate::types::Dataset;
use crate::{Error, Result};

#[derive(
    serde::Deserialize, Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, clap::ValueEnum,
)]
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

#[derive(serde::Deserialize, Clone, Copy, Debug, Default, Serialize, clap::ValueEnum)]
#[serde(rename_all = "snake_case")]
pub enum Method {
    #[default]
    Wilcoxon,
    Welch,
}

#[derive(serde::Deserialize, Clone, Copy, Debug, Default, Serialize, clap::ValueEnum)]
#[serde(rename_all = "snake_case")]
pub enum Direction {
    #[default]
    Both,
    Positive,
    Negative,
}

#[derive(serde::Deserialize, Clone, Copy, Debug, Default, Serialize, clap::ValueEnum)]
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
    pub p_value: RankPValueOptions,
    pub index_memory_mb: usize,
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
        if matches!(self.method, Method::Welch) && self.p_value.method != PValueMethod::Auto {
            return Err(Error::invalid("p-value method selection requires Wilcoxon"));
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
    pub log_p_value: Option<f64>,
    pub log_p_adjusted: Option<f64>,
    pub p_value_method: Option<PValueMethod>,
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

struct RankedMarker {
    marker: Marker,
    key: f64,
}

impl RankedMarker {
    fn new(marker: Marker, config: &MarkerConfig) -> Self {
        Self {
            key: ranking_key(&marker, config),
            marker,
        }
    }
}

impl Ord for RankedMarker {
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .key
            .total_cmp(&self.key)
            .then_with(|| {
                self.marker
                    .log_p_value
                    .unwrap_or(f64::INFINITY)
                    .total_cmp(&other.marker.log_p_value.unwrap_or(f64::INFINITY))
            })
            .then_with(|| self.marker.gene.cmp(&other.marker.gene))
    }
}

impl PartialOrd for RankedMarker {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl PartialEq for RankedMarker {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for RankedMarker {}

fn adjust_log_p_values(log_p: &mut [f64], defined_count: usize, method: Adjustment) {
    // Only the per-gene family remains dense. NaN represents an undefined test.
    let log_count = (defined_count as f64).ln();
    match method {
        Adjustment::None => (),
        Adjustment::Bonferroni => {
            for p in log_p.iter_mut().filter(|p| !p.is_nan()) {
                *p = (*p + log_count).min(0.0);
            }
        }
        Adjustment::Bh => {
            let mut defined: Vec<_> = (0..log_p.len())
                .filter(|&gene| !log_p[gene].is_nan())
                .collect();
            defined.sort_unstable_by(|&a, &b| log_p[a].total_cmp(&log_p[b]).then(a.cmp(&b)));
            let mut minimum = 0.0_f64;
            for (rank, gene) in defined.into_iter().enumerate().rev() {
                minimum = minimum.min(log_p[gene] + (log_count - ((rank + 1) as f64).ln()));
                log_p[gene] = minimum;
            }
        }
    }
}

pub fn discover(
    dataset: &Dataset,
    groups: &GroupAssignments,
    contrasts: Contrasts,
    config: &MarkerConfig,
) -> Result<MarkerResults> {
    discover_with_policy(dataset, groups, contrasts, config, MarkerPolicy::default())
}
pub fn discover_with_policy(
    dataset: &Dataset,
    groups: &GroupAssignments,
    contrasts: Contrasts,
    config: &MarkerConfig,
    policy: MarkerPolicy,
) -> Result<MarkerResults> {
    if !(0.0..=1.).contains(&policy.min_detection_difference) {
        return Err(Error::invalid("detection difference must be in [0,1]"));
    }
    config.validate(dataset)?;
    let comparisons = contrasts.comparisons(groups)?;
    let mut families: Vec<_> = comparisons.iter().map(|_| Vec::<f64>::new()).collect();
    let mut heaps = config.top.map(|_| {
        (0..comparisons.len())
            .map(|_| BinaryHeap::<RankedMarker>::new())
            .collect::<Vec<_>>()
    });
    let mut output: Vec<_> = comparisons
        .into_iter()
        .map(|comparison| ContrastMarkers {
            comparison,
            n_tests: 0,
            markers: Vec::new(),
        })
        .collect();
    let started = Instant::now();
    test_dataset(
        dataset,
        groups,
        contrasts,
        config,
        output.len(),
        |markers| {
            for (index, &marker) in markers.iter().enumerate() {
                families[index].push(marker.log_p_value.unwrap_or(f64::NAN));
                if !passes_filters(&marker, config)
                    || (marker.effect.group.detected_fraction
                        - marker.effect.reference.detected_fraction)
                        .abs()
                        < policy.min_detection_difference
                {
                    continue;
                }
                if let (Some(top), Some(heaps)) = (config.top, &mut heaps) {
                    let heap = &mut heaps[index];
                    let candidate = RankedMarker::new(marker, config);
                    if heap.len() < top {
                        heap.push(candidate);
                    } else if let Some(mut worst) = heap.peek_mut()
                        && candidate < *worst
                    {
                        *worst = candidate;
                    }
                } else {
                    output[index].markers.push(marker);
                }
            }
        },
    )?;
    log_step("markers-tests", started, "");
    let started = Instant::now();
    for (index, (contrast, mut log_p)) in output.iter_mut().zip(families).enumerate() {
        contrast.n_tests = if policy.all_genes_family {
            dataset.n_genes()
        } else {
            log_p.iter().filter(|p| !p.is_nan()).count()
        };
        adjust_log_p_values(&mut log_p, contrast.n_tests, config.adjustment);
        if let Some(heaps) = &mut heaps {
            contrast.markers = std::mem::take(&mut heaps[index])
                .into_sorted_vec()
                .into_iter()
                .map(|ranked| ranked.marker)
                .collect();
        } else {
            contrast.markers.sort_unstable_by(|a, b| {
                RankedMarker::new(*a, config).cmp(&RankedMarker::new(*b, config))
            });
        }
        for marker in &mut contrast.markers {
            let adjusted = log_p[marker.gene];
            marker.log_p_adjusted = (!adjusted.is_nan()).then_some(adjusted);
            marker.p_adjusted = if config.adjustment == Adjustment::None {
                marker.p_value
            } else {
                marker.log_p_adjusted.map(f64::exp)
            };
        }
    }
    log_step("markers-adjust", started, "");
    Ok(MarkerResults { contrasts: output })
}

fn test_dataset(
    dataset: &Dataset,
    groups: &GroupAssignments,
    contrasts: Contrasts,
    config: &MarkerConfig,
    comparisons: usize,
    mut visit: impl FnMut(&[Marker]),
) -> Result<()> {
    if matches!(config.method, Method::Welch) {
        let analysis = DifferentialExpression::without_index(dataset, groups)?;
        let mut effects = analysis.effects(contrasts, config.fold_change)?;
        let mut rows = Vec::with_capacity(comparisons);
        return effects.for_each_gene_csc(|gene, effects| {
            rows.clear();
            rows.extend(
                effects
                    .iter()
                    .map(|&effect| welch_marker(gene, effect, config.alternative)),
            );
            visit(&rows);
        });
    }
    let bytes = config
        .index_memory_mb
        .checked_mul(1024 * 1024)
        .filter(|&bytes| bytes != 0)
        .ok_or_else(|| Error::invalid("index memory budget must be positive and representable"))?;
    let max_entries = bytes / GeneIndex::compact_entry_bytes(dataset);
    let counts = GeneIndex::gene_counts(dataset)?;
    let mut first = 0;
    while first < counts.len() {
        let mut remaining = max_entries;
        let end = first
            + counts[first..]
                .iter()
                .take_while(|&&count| {
                    if let Some(next) = remaining.checked_sub(count) {
                        remaining = next;
                        true
                    } else {
                        false
                    }
                })
                .count();
        if end == first {
            return Err(Error::invalid(format!(
                "Wilcoxon index budget cannot hold gene {}; raise --index-memory-mb",
                dataset.genes()[first].id
            )));
        }
        let started = Instant::now();
        let analysis =
            DifferentialExpression::indexed_block(dataset, groups, first, &counts[first..end])?;
        log_step("markers-index", started, &format!("genes={}", end - first));
        test_genes(
            dataset,
            &analysis,
            contrasts,
            config,
            comparisons,
            first..end,
            &mut visit,
        )?;
        first = end;
    }
    Ok(())
}

struct MarkerWorkspace<'a, 'data> {
    effects: EffectWorkspace<'a, 'data>,
    ranks: WilcoxonAnalysis<'a, 'data>,
}

impl<'a, 'data> MarkerWorkspace<'a, 'data> {
    fn new(
        analysis: &'a DifferentialExpression<'data>,
        contrasts: Contrasts,
        config: &MarkerConfig,
    ) -> Result<Self> {
        let effects = analysis.effects(contrasts, config.fold_change)?;
        let ranks = analysis.wilcoxon_with_p_value(
            contrasts,
            WilcoxonOptions {
                alternative: config.alternative,
                tie_correction: config.tie_correction,
                continuity_correction: config.continuity_correction,
            },
            config.p_value,
        )?;
        Ok(Self { effects, ranks })
    }

    fn gene(&mut self, gene: usize, output: &mut Vec<Marker>) -> Result<()> {
        let effects = self.effects.gene(gene)?;
        let ranks = self.ranks.gene(gene)?;
        output.extend(effects.iter().zip(ranks).map(|(&effect, rank)| Marker {
            gene,
            effect,
            statistic: rank.z_score,
            z_score: rank.z_score,
            u: rank.u,
            auroc: rank.auroc,
            p_value: rank.p_value,
            p_adjusted: None,
            log_p_value: rank.log_p_value,
            log_p_adjusted: None,
            p_value_method: rank.p_value_method,
            status: rank.status,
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
    genes: Range<usize>,
    mut visit: impl FnMut(&[Marker]),
) -> Result<()> {
    let make = || MarkerWorkspace::new(analysis, contrasts, config);
    #[cfg(feature = "threads")]
    {
        const BATCH_ROWS: usize = 8192;
        let workers = rayon::current_num_threads()
            .min(16)
            .min((BATCH_ROWS / comparisons).max(1));
        if workers > 1 && genes.len() >= 64 && dataset.nnz() >= 50_000 {
            use rayon::prelude::*;
            let per_worker = (BATCH_ROWS / comparisons / workers).clamp(1, 128);
            let mut workspaces = (0..workers)
                .map(|_| Ok((make()?, Vec::with_capacity(per_worker * comparisons))))
                .collect::<Result<Vec<_>>>()?;
            for batch in genes.clone().step_by(workers * per_worker) {
                workspaces.par_iter_mut().enumerate().try_for_each(
                    |(index, (work, output))| -> Result<()> {
                        output.clear();
                        let first = batch + index * per_worker;
                        for gene in first..first.saturating_add(per_worker).min(genes.end) {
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
    #[cfg(not(feature = "threads"))]
    let _ = dataset;
    for gene in genes {
        rows.clear();
        workspace.gene(gene, &mut rows)?;
        visit(&rows);
    }
    Ok(())
}

fn welch_marker(gene: usize, effect: GeneEffect, alternative: Alternative) -> Marker {
    let result = welch(effect.group, effect.reference, alternative);
    Marker {
        gene,
        effect,
        statistic: result.statistic,
        u: None,
        z_score: None,
        auroc: None,
        p_value: result.p_value,
        p_adjusted: None,
        log_p_value: result.log_p_value,
        log_p_adjusted: None,
        p_value_method: None,
        status: result.status,
    }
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
        // BH and Bonferroni are monotone. With the raw p-value as the
        // secondary key, these two sort orders are identical.
        RankBy::AdjustedP | RankBy::PValue => marker.log_p_value.map(|p| -p),
        RankBy::Statistic => marker.statistic.map(orient),
        RankBy::Log2FoldChange => marker.effect.log2_fold_change.map(orient),
        RankBy::Auroc => marker.auroc.map(|auc| orient(auc - 0.5)),
    };
    key.unwrap_or(f64::NEG_INFINITY)
}

/// Additional filters for cluster comparisons. Keep the legacy family by default.
#[derive(Clone, Copy, Debug, Default, serde::Serialize, serde::Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct MarkerPolicy {
    pub min_detection_difference: f64,
    pub all_genes_family: bool,
}

/// Build aligned categorical assignments directly from a partition. Supplying
/// sets pools their members and masks cells outside both sets.
pub fn partition_groups(
    labels: &[u32],
    sets: Option<(&[u32], &[u32])>,
    minimum: usize,
) -> Result<GroupAssignments> {
    use crate::metadata::{Categorical, CellMetadata, Column};
    use std::collections::{BTreeMap, BTreeSet};
    let present: BTreeSet<_> = labels.iter().copied().collect();
    let mut lookup = BTreeMap::new();
    let categories = if let Some((left, right)) = sets {
        for (code, set) in [(0, left), (1, right)] {
            if set.is_empty() {
                return Err(Error::invalid("empty cluster selection"));
            }
            for &label in set {
                if !present.contains(&label) || lookup.insert(label, code).is_some() {
                    return Err(Error::invalid(
                        "cluster sets must be present, distinct and disjoint",
                    ));
                }
            }
        }
        vec!["selected".to_owned(), "reference".to_owned()]
    } else {
        present
            .into_iter()
            .enumerate()
            .map(|(i, n)| {
                lookup.insert(n, i as i32);
                n.to_string()
            })
            .collect()
    };
    let codes = labels
        .iter()
        .map(|label| lookup.get(label).copied().unwrap_or(-1))
        .collect();
    let mut meta = CellMetadata::new(labels.len());
    meta.insert(
        "cluster".into(),
        Column::Categorical(Categorical::new(categories, codes, false)?),
    )?;
    meta.group_by(&["cluster"], minimum)
}

pub fn seurat_markers() -> MarkerConfig {
    MarkerConfig {
        method: Method::Wilcoxon,
        alternative: Alternative::TwoSided,
        tie_correction: true,
        continuity_correction: false,
        p_value: RankPValueOptions {
            method: PValueMethod::Asymptotic,
            ..Default::default()
        },
        index_memory_mb: 256,
        fold_change: Some(EffectConfig {
            convention: crate::de::FoldChange::Seurat,
            pseudocount: 1.,
        }),
        adjustment: Adjustment::Bonferroni,
        direction: Direction::Positive,
        rank_by: RankBy::PValue,
        min_detected: 0.1,
        min_log2_fold_change: 0.25,
        top: Some(20),
    }
}

#[cfg(test)]
mod partition_tests {
    use super::*;
    #[test]
    fn pooled_groups_are_disjoint_and_exclude_other_cells() {
        let labels = [7, 9, 2, 4, 8, 2];
        let g = partition_groups(&labels, Some((&[7, 2], &[4, 8])), 2).unwrap();
        assert_eq!(
            g.iter().collect::<Vec<_>>(),
            [Some(0), None, Some(0), Some(1), Some(1), Some(0)]
        );
        assert!(partition_groups(&labels, Some((&[7, 2], &[2])), 1).is_err());
        assert!(partition_groups(&labels, Some((&[7], &[2])), 2).is_err());
    }
}
