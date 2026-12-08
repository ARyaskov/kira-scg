use std::path::PathBuf;

use clap::{Args, Parser, Subcommand, ValueEnum};

use crate::filter::FilterOrder;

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
        #[arg(long)]
        out: PathBuf,
        #[arg(long)]
        threads: Option<usize>,
    },
    Qc {
        #[arg(long)]
        input: PathBuf,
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
