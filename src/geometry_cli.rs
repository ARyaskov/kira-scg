//! Arguments for composable algorithms over cell coordinates and graphs.

use std::path::PathBuf;

use clap::{Args, Subcommand, ValueEnum};

use crate::{
    clustering::{ClusterMethod, Objective},
    neighbors::{Metric, NeighborMethod},
};

#[derive(Debug, Subcommand)]
pub enum Geometry {
    /// Search a TSV coordinate matrix and write ranked neighbors to JSON.
    Neighbors(NeighborsArgs),
    /// Build a sparse KNN, SNN, or UMAP fuzzy graph from ranked neighbors.
    Graph(GraphArgs),
    /// Cluster a symmetric similarity graph and write cell memberships.
    Cluster(ClusterArgs),
    /// Fit UMAP from coordinates, ranked neighbors, or a fuzzy graph.
    Umap(UmapArgs),
    /// Fit t-SNE from coordinates or Barnes-Hut affinities from ranked neighbors.
    Tsne(TsneArgs),
}

#[derive(Debug, Args)]
pub struct StagePaths {
    #[arg(long)]
    pub input: PathBuf,
    #[arg(long)]
    pub out: PathBuf,
    /// Memory budget for input buffers and each computational stage.
    #[arg(long, default_value_t = 512)]
    pub memory_mib: usize,
}

#[derive(Debug, Args)]
pub struct SearchArgs {
    /// Select one-based columns after the ID, e.g. 1:10 or 1,2,5.
    #[arg(long)]
    pub dims: Option<String>,
    #[arg(long, value_enum, default_value_t = NeighborMethod::Exact)]
    pub neighbor_method: NeighborMethod,
    #[arg(long, default_value_t = 128)]
    pub search_effort: usize,
    #[arg(long, default_value_t = 128)]
    pub construction_effort: usize,
    #[arg(long, default_value_t = 100_000)]
    pub auto_threshold: usize,
    #[arg(long)]
    pub threads: Option<usize>,
}

#[derive(Debug, Args)]
pub struct NeighborsArgs {
    #[command(flatten)]
    pub paths: StagePaths,
    #[command(flatten)]
    pub search: SearchArgs,
    #[arg(long, default_value_t = 20)]
    pub neighbors: usize,
    #[arg(long, value_enum, default_value_t = Metric::Euclidean)]
    pub metric: Metric,
    #[arg(long)]
    pub include_self: bool,
    #[arg(long)]
    pub l2_normalize: bool,
    #[arg(long, default_value_t = 42)]
    pub seed: u64,
    /// Load a compatible persisted HNSW index.
    #[arg(long)]
    pub index_in: Option<PathBuf>,
    /// Persist the HNSW index used for this search.
    #[arg(long)]
    pub index_out: Option<PathBuf>,
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum GraphKind {
    Knn,
    Snn,
    Fuzzy,
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum Symmetry {
    Directed,
    Union,
    Mutual,
}

#[derive(Debug, Args)]
pub struct GraphArgs {
    #[command(flatten)]
    pub paths: StagePaths,
    #[arg(long, value_enum, default_value = "snn")]
    pub kind: GraphKind,
    #[arg(long, value_enum, default_value = "union")]
    pub symmetry: Symmetry,
    #[arg(long)]
    pub distance_weights: bool,
    #[arg(long)]
    pub include_self: bool,
    #[arg(long, default_value_t = 1.0 / 15.0)]
    pub prune: f64,
    /// UMAP neighborhood size including the observation itself.
    #[arg(long, default_value_t = 15)]
    pub neighbors: usize,
    #[arg(long, default_value_t = 1.0)]
    pub local_connectivity: f64,
    #[arg(long, default_value_t = 1.0)]
    pub set_op_mix_ratio: f64,
}

#[derive(Debug, Args)]
pub struct ClusterArgs {
    #[command(flatten)]
    pub paths: StagePaths,
    #[arg(long, value_enum, default_value_t = ClusterMethod::Louvain)]
    pub method: ClusterMethod,
    #[arg(long, value_enum, default_value_t = Objective::Modularity)]
    pub objective: Objective,
    /// One or more clustering resolutions separated by commas.
    #[arg(long, value_delimiter = ',', default_value = "1.0")]
    pub resolution: Vec<f64>,
    #[arg(long, default_value_t = 1)]
    pub random_starts: usize,
    #[arg(long, default_value_t = 42)]
    pub seed: u64,
    /// Optional aligned two-column TSV of initial memberships.
    #[arg(long)]
    pub initial: Option<PathBuf>,
    /// Optional JSON of modularity, convergence, and random-start diagnostics.
    #[arg(long)]
    pub diagnostics: Option<PathBuf>,
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum UmapSource {
    Points,
    Neighbors,
    Fuzzy,
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum InitKind {
    Spectral,
    Random,
    Pca,
}

#[derive(Debug, Args)]
pub struct EmbedArgs {
    #[arg(long, default_value_t = 2)]
    pub components: usize,
    #[arg(long, default_value_t = 42)]
    pub seed: u64,
    #[arg(long, value_enum, conflicts_with = "init_coordinates")]
    pub init: Option<InitKind>,
    /// Aligned TSV with exactly the requested number of output coordinates.
    #[arg(long)]
    pub init_coordinates: Option<PathBuf>,
}

#[derive(Debug, Args)]
pub struct UmapArgs {
    #[command(flatten)]
    pub paths: StagePaths,
    #[command(flatten)]
    pub search: SearchArgs,
    #[command(flatten)]
    pub embedding: EmbedArgs,
    #[arg(long, value_enum, default_value = "points")]
    pub source: UmapSource,
    #[arg(long, value_enum, default_value_t = Metric::Cosine)]
    pub metric: Metric,
    #[arg(long, default_value_t = 15)]
    pub neighbors: usize,
    #[arg(long, default_value_t = 0.1)]
    pub min_dist: f64,
    #[arg(long, default_value_t = 1.0)]
    pub spread: f64,
    #[arg(long, default_value_t = 1.0)]
    pub local_connectivity: f64,
    #[arg(long, default_value_t = 1.0)]
    pub set_op_mix_ratio: f64,
    #[arg(long, default_value_t = 1.0)]
    pub repulsion_strength: f64,
    #[arg(long, default_value_t = 5)]
    pub negative_sample_rate: usize,
    #[arg(long, default_value_t = 1.0)]
    pub learning_rate: f64,
    #[arg(long, default_value_t = 500)]
    pub epochs: usize,
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum TsneBackend {
    Exact,
    BarnesHut,
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum TsneSource {
    Points,
    Neighbors,
}

#[derive(Debug, Args)]
pub struct TsneArgs {
    #[command(flatten)]
    pub paths: StagePaths,
    #[command(flatten)]
    pub search: SearchArgs,
    #[command(flatten)]
    pub embedding: EmbedArgs,
    #[arg(long, value_enum, default_value = "exact")]
    pub method: TsneBackend,
    #[arg(long, value_enum, default_value = "points")]
    pub source: TsneSource,
    #[arg(long, default_value_t = 30.0)]
    pub perplexity: f64,
    #[arg(long, default_value_t = 12.0)]
    pub early_exaggeration: f64,
    #[arg(long, default_value_t = 250)]
    pub exaggeration_iters: usize,
    #[arg(long, default_value_t = 200.0)]
    pub learning_rate: f64,
    #[arg(long, default_value_t = 0.5)]
    pub initial_momentum: f64,
    #[arg(long, default_value_t = 0.8)]
    pub final_momentum: f64,
    #[arg(long, default_value_t = 1000)]
    pub iterations: usize,
    #[arg(long, default_value_t = 0.5)]
    pub theta: f64,
}
