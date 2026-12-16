pub mod analysis;
pub mod annotation;
pub mod cli;
pub mod clustering;
pub mod de;
pub mod embedding;
pub mod error;
pub mod export;
pub mod filter;
pub mod geometry_cli;
pub mod graph;
pub mod hvg;
pub mod input;
pub mod integration;
pub mod layers;
pub mod mapping;
pub mod markers;
pub mod metadata;
pub mod neighbors;
pub mod normalize;
pub mod output;
pub mod pca;
pub mod pipeline;
pub mod pseudobulk;
pub mod qc;
pub mod scale;
pub mod sct;
pub mod simd;
pub mod sketch;
pub mod stats;
pub mod types;
#[cfg(feature = "plots")]
pub mod visualization;

pub use error::{Error, Result};

mod matrix;
pub use matrix::Matrix;
