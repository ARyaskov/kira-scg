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
    about = "Sparse single-cell analysis engine"
)]
pub struct Cli {
    #[command(subcommand)]
    pub command: Command,
}

#[derive(Debug, Subcommand)]
pub enum Command {
    /// Build, split, join or export multi-assay experiments.
    Layers(crate::layers::Args),
    /// Integrate and map query expression to an annotated reference.
    MapQuery(crate::mapping::Args),
    /// Index sparse data on disk, sketch cells and project all cells.
    Sketch(crate::sketch::Args),
    /// Correct shared coordinates and transfer reference labels between batches.
    Integrate(crate::integration::Args),
    /// Fit depth-offset negative binomial models and export Pearson residuals.
    Sct(crate::sct::Args),
    #[command(flatten)]
    Geometry(crate::geometry_cli::Geometry),
    /// Analyze raw counts using sequential QC, PCA, graphs, clustering and embeddings.
    Analyze(Box<AnalyzeArgs>),
    /// Estimate gene scaling parameters on normalized expression.
    Scale(Box<AnalyzeArgs>),
    /// Compute a projection for standalone neighborhood analysis.
    Pca(Box<AnalyzeArgs>),
    /// Score cell-type signatures on supplied group labels.
    Annotate(Box<AnalyzeArgs>),
    /// Render a saved analysis without rerunning clustering.
    #[cfg(feature = "plots")]
    Plot(Box<AnalyzeArgs>),
    /// Validate saved analysis arrays and axis alignment.
    Validate(Box<AnalyzeArgs>),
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
        #[arg(long, conflicts_with = "no_hvg")]
        batch_key: Option<String>,
        #[arg(long, value_enum, default_value = "replace")]
        metadata_conflicts: crate::metadata::ConflictPolicy,
        /// Keep an additional aligned AnnData layer by name.
        #[arg(long, requires = "export_h5ad", value_delimiter = ',')]
        keep_layer: Vec<String>,
        #[command(flatten)]
        advanced: Box<crate::qc::AdvancedQc>,
        /// Defaults to scanpy-seurat when normalization is enabled.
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
    /// Restrict normalization, tests and aggregation to one feature type.
    #[arg(long, default_value = "Gene Expression")]
    pub feature_type: String,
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
    /// Composite biological sample identity, e.g. donor_id,visit.
    #[arg(long, value_delimiter = ',', conflicts_with = "sample_column")]
    pub sample_key: Vec<String>,
    #[arg(long)]
    pub donor_column: Option<String>,
    #[arg(long)]
    pub condition_column: Option<String>,
    /// Technical batch label to retain in the sample design.
    #[arg(long)]
    pub batch_column: Option<String>,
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
    /// Restrict normalization, tests and aggregation to one feature type.
    #[arg(long, default_value = "Gene Expression")]
    pub feature_type: String,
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
    #[arg(long, value_enum, default_value = "auto")]
    pub pvalue_method: crate::de::PValueMethod,
    #[arg(long, default_value_t = 9999)]
    pub permutations: usize,
    #[arg(long, default_value_t = 0)]
    pub seed: u64,
    /// Budget for the marker gene index, in MiB.
    #[arg(long, default_value_t = 1024)]
    pub index_memory_mb: usize,
    #[arg(long, value_enum)]
    pub contrast: Option<ContrastMode>,
    /// Repeat for a union of groups. Use one JSON tuple per multi-column group.
    #[arg(long)]
    pub group: Vec<String>,
    /// Repeat for a pooled reference. Other groups are excluded.
    #[arg(long, requires = "group")]
    pub reference: Vec<String>,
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
    /// Use this AnnData var column for stable feature identifiers.
    #[arg(long)]
    pub gene_id_column: Option<String>,
    /// Use this AnnData var column for gene symbols.
    #[arg(long)]
    pub gene_symbol_column: Option<String>,
    /// Validate floating point raw counts before converting to integers.
    #[arg(long)]
    pub coerce_integral_counts: bool,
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
            gene_id_column: self.gene_id_column.as_deref(),
            gene_symbol_column: self.gene_symbol_column.as_deref(),
            coerce_integral_counts: self.coerce_integral_counts,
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
    /// Explicitly treat these integer identifiers as categories.
    #[arg(long, value_delimiter = ',')]
    pub categorical: Vec<String>,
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
            dataset.categorize_metadata(&self.categorical)?;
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
        let report = dataset.import_cell_metadata(path, &options)?;
        dataset.categorize_metadata(&self.categorical)?;
        Ok(Some(report))
    }
}

#[derive(Debug, Clone, Copy, ValueEnum)]
pub enum HvgModeCli {
    LegacyDispersion,
    #[value(alias = "scanpy")]
    ScanpySeurat,
    #[value(name = "seurat-v3")]
    SeuratV3,
    /// Count VST with interpolated quadratic LOESS and source-order ties.
    SeuratVst,
    Kira,
}

#[derive(Debug, Args)]
pub struct AnalyzeArgs {
    /// Categorical metadata key for standalone annotation or plots.
    #[arg(long)]
    pub cluster_key: Option<String>,
    /// Save an integrity-checked projection checkpoint.
    #[arg(long)]
    pub checkpoint: bool,
    /// Reuse a compatible PCA checkpoint after revalidating input counts and order.
    #[arg(long)]
    pub resume: Option<PathBuf>,
    /// Render the plot collection as SVG, PNG or both.
    #[cfg(feature = "plots")]
    #[arg(long,value_parser=["all","svg","png"])]
    pub plots: Option<String>,
    #[arg(long)]
    pub input: PathBuf,
    #[command(flatten)]
    pub expression: ExpressionArgs,
    #[arg(long)]
    pub out: PathBuf,
    /// Resolved JSON configuration. Explicit command line settings take precedence.
    #[arg(long)]
    pub config: Option<PathBuf>,
    #[arg(long)]
    pub metadata: Option<PathBuf>,
    #[arg(long, value_delimiter = ',')]
    pub numeric: Vec<String>,
    #[arg(long)]
    pub features_first: bool,
    #[arg(long)]
    pub initial_min_cells: Option<u32>,
    #[arg(long)]
    pub initial_min_genes: Option<u32>,
    #[arg(long)]
    pub min_genes_exclusive: Option<u32>,
    #[arg(long)]
    pub max_genes_exclusive: Option<u32>,
    #[arg(long)]
    pub max_mt_exclusive: Option<f64>,
    #[arg(long)]
    pub scale_factor: Option<f32>,
    #[arg(long)]
    pub hvg_top: Option<usize>,
    #[arg(long)]
    pub scale_max: Option<f64>,
    #[arg(long, value_delimiter = ',')]
    pub regress: Vec<String>,
    #[arg(long)]
    pub pca_components: Option<usize>,
    /// One-based inclusive PC range, for example 1:10.
    #[arg(long)]
    pub dims: Option<String>,
    #[arg(long)]
    pub neighbors: Option<usize>,
    #[arg(long)]
    pub neighbor_method: Option<crate::neighbors::NeighborMethod>,
    #[arg(long)]
    pub metric: Option<crate::neighbors::Metric>,
    #[arg(long)]
    pub snn_prune: Option<f64>,
    #[arg(long)]
    pub cluster_method: Option<crate::clustering::ClusterMethod>,
    #[arg(long)]
    pub resolution: Option<f64>,
    #[arg(long)]
    pub random_starts: Option<usize>,
    /// Select a full-data clustering start by agreement under QC perturbations.
    #[arg(long)]
    pub stable_clustering: bool,
    #[arg(long)]
    pub umap_neighbors: Option<usize>,
    #[arg(long)]
    pub umap_min_dist: Option<f64>,
    #[arg(long)]
    pub umap_metric: Option<crate::neighbors::Metric>,
    #[arg(long)]
    pub no_umap: bool,
    #[arg(long)]
    pub tsne: bool,
    #[arg(long)]
    pub no_markers: bool,
    #[arg(long)]
    pub marker_direction: Option<Direction>,
    #[arg(long)]
    pub marker_adjust_method: Option<Adjustment>,
    #[arg(long)]
    pub signatures: Option<PathBuf>,
    #[arg(long)]
    pub no_h5ad: bool,
    #[arg(long)]
    pub no_tables: bool,
    #[arg(long)]
    pub threads: Option<usize>,
    #[arg(long)]
    pub seed: Option<u64>,
}
