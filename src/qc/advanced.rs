use std::collections::{BTreeMap, HashSet};
use std::path::{Path, PathBuf};

use clap::{Args, ValueEnum};
use serde::Serialize;

use super::CellQC;
use crate::filter::FilterConfig;
use crate::metadata::Column;
use crate::stats::cell_entries;
use crate::types::Dataset;
use crate::{Error, Result};

const NORMAL_MAD_SCALE: f64 = 1.4826;

pub(crate) const REASONS: [(&str, u8); 7] = [
    ("zero_library", 1 << 0),
    ("below_min_counts", 1 << 1),
    ("above_max_counts", 1 << 2),
    ("above_max_genes", 1 << 3),
    ("below_mad_counts", 1 << 4),
    ("below_mad_genes", 1 << 5),
    ("above_mad_mt", 1 << 6),
];

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, ValueEnum)]
#[serde(rename_all = "kebab-case")]
pub enum ZeroLibraryPolicy {
    #[default]
    Drop,
    Keep,
}

#[derive(Clone, Debug)]
pub struct GeneSetArgument {
    name: String,
    path: PathBuf,
}

fn parse_gene_set(argument: &str) -> std::result::Result<GeneSetArgument, String> {
    let (name, path) = argument
        .split_once('=')
        .ok_or_else(|| "expected NAME=PATH".to_owned())?;
    if name.is_empty()
        || !name
            .bytes()
            .all(|byte| byte.is_ascii_alphanumeric() || byte == b'_')
        || path.is_empty()
    {
        return Err(
            "expected a gene-set name using letters, digits or underscores, and a path".into(),
        );
    }
    Ok(GeneSetArgument {
        name: name.to_owned(),
        path: path.into(),
    })
}

#[derive(Args, Debug, Default)]
pub struct AdvancedQc {
    /// Summarize QC and estimate adaptive thresholds per category of this obs column.
    #[arg(long)]
    pub qc_by: Option<String>,
    /// Flag outliers beyond this number of scaled median absolute deviations.
    #[arg(long)]
    pub mad_threshold: Option<f64>,
    /// Minimum total RNA counts before feature filtering.
    #[arg(long)]
    pub min_counts: Option<f64>,
    /// Maximum total RNA counts before feature filtering.
    #[arg(long)]
    pub max_counts: Option<f64>,
    /// Maximum detected RNA genes before feature filtering.
    #[arg(long)]
    pub max_genes: Option<u32>,
    /// File containing ribosomal feature identifiers or symbols, one per line.
    #[arg(long)]
    pub ribo_genes: Option<PathBuf>,
    /// Report a named QC gene set. Each file contains one feature ID or symbol per line.
    #[arg(long = "qc-gene-set", value_parser = parse_gene_set, value_name = "NAME=PATH")]
    pub qc_gene_sets: Vec<GeneSetArgument>,
    /// Policy for input cells with zero total counts.
    #[arg(long, value_enum, default_value = "drop")]
    pub zero_library: ZeroLibraryPolicy,
}

impl AdvancedQc {
    pub fn input_paths(&self) -> Vec<&Path> {
        self.ribo_genes
            .as_deref()
            .into_iter()
            .chain(self.qc_gene_sets.iter().map(|spec| spec.path.as_path()))
            .collect()
    }

    pub fn validate(&self) -> Result<()> {
        if self
            .mad_threshold
            .is_some_and(|threshold| !threshold.is_finite() || threshold <= 0.0)
        {
            return Err(Error::invalid("MAD threshold must be finite and positive"));
        }
        if [self.min_counts, self.max_counts]
            .into_iter()
            .flatten()
            .any(|count| !count.is_finite() || count < 0.0)
            || self
                .min_counts
                .zip(self.max_counts)
                .is_some_and(|(min, max)| min > max)
        {
            return Err(Error::invalid(
                "count thresholds must be finite, nonnegative and ordered",
            ));
        }
        let mut names = HashSet::from(["mt"]);
        if self.ribo_genes.is_some() {
            names.insert("ribo");
        }
        if let Some(duplicate) = self
            .qc_gene_sets
            .iter()
            .find(|set| !names.insert(&set.name))
        {
            return Err(Error::invalid(format!(
                "duplicate or reserved QC gene set {}",
                duplicate.name
            )));
        }
        Ok(())
    }

    pub fn apply(
        &self,
        dataset: &Dataset,
        metrics: &CellQC,
        filter: &FilterConfig,
        keep: &mut [bool],
    ) -> Result<AdvancedReport> {
        self.validate()?;
        validate_axes(dataset, metrics, keep.len())?;
        let is_requested = self.qc_by.is_some()
            || self.mad_threshold.is_some()
            || self.min_counts.is_some()
            || self.max_counts.is_some()
            || self.max_genes.is_some()
            || self.ribo_genes.is_some()
            || !self.qc_gene_sets.is_empty()
            || self.zero_library != ZeroLibraryPolicy::Drop;
        if !is_requested && !metrics.n_counts.contains(&0.0) {
            return Ok(AdvancedReport::default());
        }

        let mut report = AdvancedReport {
            qc_by: self.qc_by.clone(),
            thresholds: AdvancedThresholds {
                min_counts: self.min_counts,
                max_counts: self.max_counts,
                max_genes: self.max_genes,
                mad_threshold: self.mad_threshold,
                zero_library: self.zero_library,
            },
            cell_reasons: vec![0; dataset.n_cells()],
            gene_sets: self.load_gene_sets(dataset, metrics)?,
            ..AdvancedReport::default()
        };

        for (label, cells) in groups(dataset, self.qc_by.as_deref())? {
            let cutoffs = if self.qc_by.is_none() || label.is_some() {
                self.mad_threshold
                    .map_or_else(AdaptiveCutoffs::default, |threshold| {
                        adaptive_cutoffs(metrics, &cells, threshold)
                    })
            } else {
                AdaptiveCutoffs::default()
            };
            let mut reason_counts = [0; REASONS.len()];
            let mut retained = Vec::with_capacity(cells.len());
            for &cell in &cells {
                let total = metrics.n_counts[cell];
                let genes = metrics.n_genes[cell];
                let mt = f64::from(metrics.pct_mt[cell]);
                let flags = [
                    total == 0.0,
                    self.min_counts.is_some_and(|min| total < min),
                    self.max_counts.is_some_and(|max| total > max),
                    self.max_genes.is_some_and(|max| genes > max),
                    cutoffs.min_counts.is_some_and(|min| total < min),
                    cutoffs.min_genes.is_some_and(|min| f64::from(genes) < min),
                    cutoffs.max_mt_fraction.is_some_and(|max| mt > max),
                ];
                let mut reasons = 0;
                for (index, flag) in flags.into_iter().enumerate() {
                    if flag {
                        reasons |= REASONS[index].1;
                        reason_counts[index] += 1;
                    }
                }
                report.cell_reasons[cell] = reasons;

                let baseline = if flags[0] && self.zero_library == ZeroLibraryPolicy::Keep {
                    genes >= filter.min_genes_per_cell
                } else {
                    keep[cell]
                };
                let applicable_reasons = match self.zero_library {
                    ZeroLibraryPolicy::Drop => reasons,
                    ZeroLibraryPolicy::Keep => reasons & !REASONS[0].1,
                };
                keep[cell] = baseline && applicable_reasons == 0;
                if keep[cell] {
                    retained.push(cell);
                }
            }
            report.groups.push(QualityGroup {
                label,
                cutoffs,
                reason_counts: REASONS
                    .iter()
                    .map(|&(name, _)| name)
                    .zip(reason_counts)
                    .collect(),
                before: summarize(metrics, &cells, &report.gene_sets, false),
                retained_prefilter: summarize(metrics, &retained, &report.gene_sets, false),
                final_metrics: MetricsSummary::default(),
            });
        }
        Ok(report)
    }

    fn load_gene_sets(&self, dataset: &Dataset, metrics: &CellQC) -> Result<Vec<GeneSetReport>> {
        let sets = self
            .ribo_genes
            .as_deref()
            .map(|path| ("ribo", path))
            .into_iter()
            .chain(
                self.qc_gene_sets
                    .iter()
                    .map(|spec| (spec.name.as_str(), spec.path.as_path())),
            );
        sets.map(|(name, path)| GeneSetReport::load(name, path, dataset, metrics))
            .collect()
    }
}

#[derive(Debug, Default, Serialize)]
pub struct AdvancedReport {
    pub qc_by: Option<String>,
    pub thresholds: AdvancedThresholds,
    pub groups: Vec<QualityGroup>,
    pub gene_sets: Vec<GeneSetReport>,
    #[serde(skip)]
    pub(crate) cell_reasons: Vec<u8>,
}

impl AdvancedReport {
    pub fn is_empty(&self) -> bool {
        self.groups.is_empty()
            && self.gene_sets.is_empty()
            && self.qc_by.is_none()
            && self.thresholds.mad_threshold.is_none()
            && self.thresholds.min_counts.is_none()
            && self.thresholds.max_counts.is_none()
            && self.thresholds.max_genes.is_none()
            && self.thresholds.zero_library == ZeroLibraryPolicy::Drop
    }

    pub fn finish(&mut self, dataset: &Dataset, post: &CellQC) -> Result<()> {
        if self.is_empty() {
            return Ok(());
        }
        validate_axes(dataset, post, dataset.n_cells())?;
        for set in &mut self.gene_sets {
            (
                set.final_counts,
                set.final_fractions,
                set.n_final_matched_features,
            ) = measure_gene_set(dataset, post, &set.members);
        }

        let final_groups = groups(dataset, self.qc_by.as_deref())?;
        for group in &mut self.groups {
            let cells = final_groups
                .get(&group.label)
                .map_or(&[][..], Vec::as_slice);
            group.final_metrics = summarize(post, cells, &self.gene_sets, true);
        }
        Ok(())
    }
}

#[derive(Debug, Default, Serialize)]
pub struct AdvancedThresholds {
    min_counts: Option<f64>,
    max_counts: Option<f64>,
    max_genes: Option<u32>,
    mad_threshold: Option<f64>,
    zero_library: ZeroLibraryPolicy,
}

#[derive(Debug, Serialize)]
pub struct QualityGroup {
    pub label: Option<String>,
    pub cutoffs: AdaptiveCutoffs,
    pub reason_counts: BTreeMap<&'static str, usize>,
    pub before: MetricsSummary,
    pub retained_prefilter: MetricsSummary,
    pub final_metrics: MetricsSummary,
}

#[derive(Debug, Default, Serialize)]
pub struct AdaptiveCutoffs {
    pub min_counts: Option<f64>,
    pub min_genes: Option<f64>,
    pub max_mt_fraction: Option<f64>,
}

#[derive(Debug, Default, Serialize)]
pub struct MetricsSummary {
    pub n_cells: usize,
    pub n_zero_libraries: usize,
    pub total_counts: Option<Distribution>,
    pub detected_genes: Option<Distribution>,
    pub mt_fraction: Option<Distribution>,
    pub qc_gene_set_fractions: BTreeMap<String, Option<Distribution>>,
}

#[derive(Debug, Serialize)]
pub struct Distribution {
    n: usize,
    minimum: f64,
    median: f64,
    maximum: f64,
    mad: f64,
}

#[derive(Debug, Serialize)]
pub struct GeneSetReport {
    pub name: String,
    pub source: PathBuf,
    pub n_declared_identifiers: usize,
    pub n_matched_features: usize,
    pub n_final_matched_features: usize,
    #[serde(skip)]
    members: HashSet<String>,
    #[serde(skip)]
    pub input_counts: Vec<f64>,
    #[serde(skip)]
    pub input_fractions: Vec<f64>,
    #[serde(skip)]
    pub final_counts: Vec<f64>,
    #[serde(skip)]
    pub final_fractions: Vec<f64>,
}

impl GeneSetReport {
    fn load(name: &str, path: &Path, dataset: &Dataset, metrics: &CellQC) -> Result<Self> {
        let content = std::fs::read_to_string(path).map_err(|error| Error::io(path, error))?;
        let members: HashSet<_> = content
            .lines()
            .map(str::trim)
            .filter(|line| !line.is_empty() && !line.starts_with('#'))
            .map(str::to_owned)
            .collect();
        if members.is_empty() {
            return Err(Error::invalid(format!(
                "QC gene set {name} has no feature identifiers"
            )));
        }
        let (input_counts, input_fractions, n_matched_features) =
            measure_gene_set(dataset, metrics, &members);
        Ok(Self {
            name: name.to_owned(),
            source: path.to_path_buf(),
            n_declared_identifiers: members.len(),
            n_matched_features,
            n_final_matched_features: 0,
            members,
            input_counts,
            input_fractions,
            final_counts: Vec::new(),
            final_fractions: Vec::new(),
        })
    }
}

fn validate_axes(dataset: &Dataset, metrics: &CellQC, length: usize) -> Result<()> {
    let cells = dataset.n_cells();
    if [
        length,
        metrics.n_counts.len(),
        metrics.n_genes.len(),
        metrics.pct_mt.len(),
    ]
    .into_iter()
    .any(|length| length != cells)
    {
        return Err(Error::invalid(
            "QC metrics and cell mask must match the cell axis",
        ));
    }
    Ok(())
}

fn groups(dataset: &Dataset, column: Option<&str>) -> Result<BTreeMap<Option<String>, Vec<usize>>> {
    let Some(column) = column else {
        return Ok(BTreeMap::from([(None, (0..dataset.n_cells()).collect())]));
    };
    let Some(Column::Categorical(categories)) = dataset.cell_metadata().column(column) else {
        return Err(Error::invalid(format!(
            "QC grouping column {column} must be categorical"
        )));
    };
    let mut by_code = BTreeMap::<i32, Vec<usize>>::new();
    for (cell, &code) in categories.codes().iter().enumerate() {
        by_code.entry(code).or_default().push(cell);
    }
    Ok(by_code
        .into_iter()
        .map(|(code, cells)| {
            let label = usize::try_from(code)
                .ok()
                .map(|code| categories.categories()[code].clone());
            (label, cells)
        })
        .collect())
}

fn measure_gene_set(
    dataset: &Dataset,
    metrics: &CellQC,
    members: &HashSet<String>,
) -> (Vec<f64>, Vec<f64>, usize) {
    let genes: Vec<_> = dataset
        .genes()
        .iter()
        .map(|feature| {
            members.contains(feature.id.as_ref()) || members.contains(feature.name.as_ref())
        })
        .collect();
    let matrix = dataset.matrix();
    let counts = dataset.integer_counts();
    let (totals, fractions) = (0..dataset.n_cells())
        .map(|cell| {
            let subset = cell_entries(matrix, cell)
                .filter(|(gene, _)| genes[*gene])
                .map(|(_, position)| {
                    counts.map_or_else(
                        || f64::from(matrix.values()[position]),
                        |exact| exact[position] as f64,
                    )
                })
                .sum::<f64>();
            (subset, subset / metrics.n_counts[cell])
        })
        .unzip();
    (
        totals,
        fractions,
        genes.into_iter().filter(|&matched| matched).count(),
    )
}

fn median(values: &mut [f64]) -> f64 {
    let even = values.len().is_multiple_of(2);
    let middle = values.len() / 2;
    let (lower, upper_midpoint, _) = values.select_nth_unstable_by(middle, f64::total_cmp);
    if even {
        let lower_midpoint = lower.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        (lower_midpoint + *upper_midpoint) / 2.0
    } else {
        *upper_midpoint
    }
}

fn distribution(values: impl Iterator<Item = f64>) -> Option<Distribution> {
    let mut values: Vec<_> = values.filter(|value| value.is_finite()).collect();
    if values.is_empty() {
        return None;
    }
    let (minimum, maximum) = values
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &value| {
            (lo.min(value), hi.max(value))
        });
    let midpoint = median(&mut values);
    for value in &mut values {
        *value = (*value - midpoint).abs();
    }
    Some(Distribution {
        n: values.len(),
        minimum,
        median: midpoint,
        maximum,
        mad: median(&mut values),
    })
}

fn adaptive_cutoffs(metrics: &CellQC, cells: &[usize], threshold: f64) -> AdaptiveCutoffs {
    let difference = |distribution: Distribution| {
        (distribution.n >= 3 && distribution.mad > 0.0).then_some((
            distribution.median,
            threshold * (NORMAL_MAD_SCALE * distribution.mad),
        ))
    };
    let log_counts = cells
        .iter()
        .map(|&cell| metrics.n_counts[cell])
        .filter(|&total| total > 0.0)
        .map(f64::ln_1p);
    let log_genes = cells
        .iter()
        .map(|&cell| metrics.n_genes[cell])
        .filter(|&genes| genes > 0)
        .map(|genes| f64::from(genes).ln_1p());
    let mito = cells.iter().map(|&cell| f64::from(metrics.pct_mt[cell]));
    let lower = |(median, distance): (f64, f64)| (median - distance).max(0.0).exp_m1();
    AdaptiveCutoffs {
        min_counts: distribution(log_counts).and_then(difference).map(lower),
        min_genes: distribution(log_genes).and_then(difference).map(lower),
        max_mt_fraction: distribution(mito)
            .and_then(difference)
            .map(|(median, distance)| (median + distance).min(1.0)),
    }
}

fn summarize(
    metrics: &CellQC,
    cells: &[usize],
    gene_sets: &[GeneSetReport],
    final_stage: bool,
) -> MetricsSummary {
    let qc_gene_set_fractions = gene_sets
        .iter()
        .map(|set| {
            let fractions = if final_stage {
                &set.final_fractions
            } else {
                &set.input_fractions
            };
            (
                set.name.clone(),
                distribution(cells.iter().map(|&cell| fractions[cell])),
            )
        })
        .collect();
    MetricsSummary {
        n_cells: cells.len(),
        n_zero_libraries: cells
            .iter()
            .filter(|&&cell| metrics.n_counts[cell] == 0.0)
            .count(),
        total_counts: distribution(cells.iter().map(|&cell| metrics.n_counts[cell])),
        detected_genes: distribution(cells.iter().map(|&cell| f64::from(metrics.n_genes[cell]))),
        mt_fraction: distribution(cells.iter().map(|&cell| f64::from(metrics.pct_mt[cell]))),
        qc_gene_set_fractions,
    }
}
