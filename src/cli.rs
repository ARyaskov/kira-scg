use std::path::PathBuf;

use clap::{Args, Parser, Subcommand, ValueEnum};
use serde::Serialize;

use crate::de::Alternative;
use crate::filter::FilterOrder;
use crate::markers::{Adjustment, Direction, Method, RankBy};

#[derive(Debug, Parser)]
#[command(
    name = "kira-scg",
    version,
    about = "Single-cell genomics preprocessing engine"
)]
pub struct Cli {
    #[command(subcommand)]
    pub command: Command,
}

#[derive(Debug, Subcommand)]
pub enum Command {
    Load {
        #[arg(long)]
        input: PathBuf,
        #[command(flatten)]
        expression: ExpressionArgs,
        #[arg(long)]
        out: PathBuf,
        #[arg(long)]
        threads: Option<usize>,
    },
    /// Discover exploratory cell-level markers.
    Markers(MarkersArgs),
    /// Aggregate exact raw counts by biological sample and other cell metadata.
    Pseudobulk(PseudobulkArgs),
    Qc {
        #[arg(long)]
        input: PathBuf,
        #[command(flatten)]
        expression: ExpressionArgs,
        #[arg(long)]
        out: PathBuf,
        #[arg(long)]
        export_h5ad: Option<PathBuf>,
        /// Write per-cell RNA QC metrics and filtering decisions before filtering.
        #[arg(long)]
        cell_qc_tsv: Option<PathBuf>,
        #[arg(long, default_value_t = 200)]
        min_genes: u32,
        #[arg(long, default_value_t = 3)]
        min_cells: u32,
        #[arg(long, default_value_t = 0.2)]
        max_mt: f32,
        /// Calculate gene thresholds before filtering or only on retained cells.
        #[arg(long, value_enum, default_value_t = FilterOrder::Simultaneous)]
        filter_order: FilterOrder,
        #[command(flatten)]
        metadata_args: MetadataArgs,
        /// One mitochondrial gene identifier or symbol per line.
        #[arg(long)]
        mito_genes: Option<PathBuf>,
        #[arg(long)]
        normalize: bool,
        #[arg(long, default_value_t = 10000.0)]
        scale_factor: f32,
        /// Defaults to legacy-dispersion when normalization is enabled.
        #[arg(long, value_enum)]
        hvg_mode: Option<HvgModeCli>,
        /// Run normalization without selecting highly variable genes.
        #[arg(long, conflicts_with = "hvg_mode")]
        no_hvg: bool,
        #[arg(long, default_value_t = 2000)]
        hvg_top: usize,
        #[arg(long, default_value_t = 20)]
        hvg_bins: usize,
        #[arg(long)]
        pca: bool,
        #[arg(long, default_value_t = 50)]
        pca_components: usize,
        #[arg(long, default_value_t = 10)]
        pca_oversample: usize,
        #[arg(long, default_value_t = 1)]
        pca_power_iters: usize,
        #[arg(long)]
        threads: Option<usize>,
    },
}

#[derive(Debug, Args)]
pub struct PseudobulkArgs {
    #[arg(long)]
    pub input: PathBuf,
    #[command(flatten)]
    pub expression: ExpressionArgs,
    #[command(flatten)]
    pub grouping: GroupingArgs,
    #[arg(long)]
    pub out: PathBuf,
    #[arg(long, default_value_t = 1)]
    pub min_cells: usize,
    #[arg(long, default_value = "sample_id")]
    pub sample_column: String,
    #[arg(long)]
    pub donor_column: Option<String>,
    #[arg(long)]
    pub condition_column: Option<String>,
    /// Explicitly allow groups containing more than one biological sample.
    #[arg(long)]
    pub allow_mixed_samples: bool,
    #[arg(long, value_enum, default_value = "sum")]
    pub aggregation: Aggregation,
    #[arg(long, value_enum, default_value = "matrix-market")]
    pub format: CountFormat,
    /// Also write pseudobulk.h5ad.
    #[arg(long)]
    pub export_h5ad: bool,
}

#[derive(Debug, Clone, Copy, Serialize, ValueEnum)]
#[serde(rename_all = "snake_case")]
pub enum Aggregation {
    Sum,
}

#[derive(Debug, Clone, Copy, ValueEnum)]
pub enum CountFormat {
    MatrixMarket,
    Tsv,
    Both,
}

#[derive(Debug, Args)]
pub struct MarkersArgs {
    #[arg(long)]
    pub input: PathBuf,
    #[command(flatten)]
    pub expression: ExpressionArgs,
    #[command(flatten)]
    pub grouping: GroupingArgs,
    #[arg(long)]
    pub out: PathBuf,
    #[arg(long)]
    pub threads: Option<usize>,
    #[arg(long, value_enum, default_value = "wilcoxon")]
    pub method: Method,
    #[arg(long, value_enum)]
    pub contrast: Option<ContrastMode>,
    #[arg(long)]
    pub group: Option<String>,
    #[arg(long, requires = "group")]
    pub reference: Option<String>,
    #[arg(long, value_enum, default_value = "two-sided")]
    pub alternative: Alternative,
    #[arg(long)]
    pub continuity_correction: bool,
    #[arg(long)]
    pub no_tie_correction: bool,
    #[arg(long, value_enum, default_value = "scanpy")]
    pub fold_change: FoldChangeMode,
    #[arg(long)]
    pub pseudocount: Option<f64>,
    #[arg(long, value_enum, default_value = "bh")]
    pub adjust_method: Adjustment,
    #[arg(long, value_enum, default_value = "both")]
    pub direction: Direction,
    #[arg(long, value_enum, default_value = "adjusted-p")]
    pub rank_by: RankBy,
    #[arg(long, default_value_t = 0.0)]
    pub min_pct: f64,
    #[arg(long, default_value_t = 0.0)]
    pub min_log2fc: f64,
    #[arg(long)]
    pub min_group_size: Option<usize>,
    #[arg(long)]
    pub top: Option<usize>,
    #[arg(long)]
    pub normalize: bool,
    #[arg(long, requires = "normalize")]
    pub scale_factor: Option<f32>,
}

#[derive(Debug, Clone, Copy, ValueEnum)]
pub enum ContrastMode {
    OneVsRest,
    Pairwise,
}

#[derive(Debug, Clone, Copy, ValueEnum)]
pub enum FoldChangeMode {
    Scanpy,
    Seurat,
    None,
}

#[derive(Debug, Args)]
pub struct GroupingArgs {
    #[command(flatten)]
    pub metadata_args: MetadataArgs,
    /// Comma-separated categorical metadata columns.
    #[arg(long, required = true, value_delimiter = ',')]
    pub group_by: Vec<String>,
}

#[derive(Debug, Args)]
pub struct ExpressionArgs {
    /// AnnData matrix to read: X, counts, layers/<name>, or raw.
    #[arg(long)]
    pub layer: Option<String>,
    /// Declare the scale of the selected AnnData matrix.
    #[arg(long, value_enum)]
    pub expression_scale: Option<ExpressionScaleCli>,
    /// Logarithm base of imported log1p expression. Defaults to natural log.
    #[arg(long, requires = "expression_scale")]
    pub log_base: Option<f64>,
    /// Library-size target of imported normalized expression, when known.
    #[arg(long, requires = "expression_scale")]
    pub expression_scale_factor: Option<f64>,
}

impl ExpressionArgs {
    pub fn options(&self) -> crate::Result<crate::input::InputOptions<'_>> {
        use crate::types::ExpressionScale;

        let factor = self.expression_scale_factor;
        if self.log_base.is_some()
            && !matches!(self.expression_scale, Some(ExpressionScaleCli::Log1p))
        {
            return Err(crate::Error::invalid(
                "--log-base requires log1p expression",
            ));
        }
        if factor.is_some()
            && !matches!(
                self.expression_scale,
                Some(ExpressionScaleCli::Log1p | ExpressionScaleCli::LibrarySize)
            )
        {
            return Err(crate::Error::invalid(
                "--expression-scale-factor requires normalized expression",
            ));
        }
        let expression_scale = self.expression_scale.map(|scale| match scale {
            ExpressionScaleCli::RawInteger => ExpressionScale::RawIntegerCounts,
            ExpressionScaleCli::RawReal => ExpressionScale::RawRealCounts,
            ExpressionScaleCli::LibrarySize => ExpressionScale::LibrarySizeNormalized {
                scale_factor: factor,
            },
            ExpressionScaleCli::Log1p => ExpressionScale::Log1pNormalized {
                scale_factor: factor,
                log_base: self.log_base.unwrap_or(std::f64::consts::E),
            },
            ExpressionScaleCli::Transformed => ExpressionScale::OtherTransformed,
            ExpressionScaleCli::Unknown => ExpressionScale::Unknown,
        });
        Ok(crate::input::InputOptions {
            layer: self.layer.as_deref(),
            expression_scale,
        })
    }
}

#[derive(Debug, Clone, Copy, ValueEnum)]
pub enum ExpressionScaleCli {
    RawInteger,
    RawReal,
    LibrarySize,
    Log1p,
    Transformed,
    Unknown,
}

#[derive(Debug, Args)]
pub struct MetadataArgs {
    /// Cell annotations with a barcode column, in CSV or TSV format.
    #[arg(long)]
    pub metadata: Option<PathBuf>,
    /// Allow missing dataset barcodes and extra metadata barcodes.
    #[arg(long, requires = "metadata")]
    pub metadata_permissive: bool,
    /// Comma-separated names of numeric metadata columns.
    #[arg(long, value_delimiter = ',', requires = "metadata")]
    pub metadata_numeric: Vec<String>,
}

impl MetadataArgs {
    pub fn import(
        &self,
        dataset: &mut crate::types::Dataset,
    ) -> crate::Result<Option<crate::metadata::MatchReport>> {
        use crate::metadata::{ImportOptions, MatchPolicy};

        let Some(path) = &self.metadata else {
            return Ok(None);
        };
        let numeric: Vec<_> = self.metadata_numeric.iter().map(String::as_str).collect();
        let options = ImportOptions {
            matching: if self.metadata_permissive {
                MatchPolicy::Permissive
            } else {
                MatchPolicy::Strict
            },
            numeric: &numeric,
        };
        dataset.import_cell_metadata(path, &options).map(Some)
    }
}

#[derive(Debug, Clone, Copy, ValueEnum)]
pub enum HvgModeCli {
    #[value(alias = "scanpy")]
    LegacyDispersion,
    ScanpySeurat,
    Kira,
}
