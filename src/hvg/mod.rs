mod batch;
pub mod kira;
mod loess;
pub mod scanpy;
mod seurat;
mod seurat_v3;
pub mod stats;

use std::cmp::Ordering;

use crate::Matrix;

use crate::types::{Dataset, ExpressionScale, Gene};
use crate::{Error, Result};

#[derive(Debug, Clone, Copy)]
pub enum HVGMode {
    LegacyDispersion,
    ScanpySeurat,
    SeuratV3,
    SeuratVst,
    Kira,
}

impl HVGMode {
    pub fn name(self) -> &'static str {
        match self {
            Self::LegacyDispersion => "legacy-dispersion",
            Self::ScanpySeurat => "scanpy-seurat",
            Self::SeuratV3 => "seurat-v3",
            Self::SeuratVst => "seurat-vst",
            Self::Kira => "kira",
        }
    }
}

pub struct HVGResult {
    pub means: Vec<f32>,
    pub variances: Vec<f32>,
    pub dispersions: Vec<f32>,
    pub zscores: Option<Vec<f32>>,
    pub residuals: Option<Vec<f32>>,
    pub variances_norm: Option<Vec<f32>>,
    pub highly_variable_nbatches: Option<Vec<u32>>,
    pub batch_rank: Option<Vec<f32>>,
    pub highly_variable: Vec<bool>,
    pub highly_variable_rank: Vec<i32>,
}

impl HVGResult {
    fn from_moments(means: Vec<f32>, variances: Vec<f32>, dispersions: Vec<f32>) -> Self {
        let n_genes = means.len();
        Self {
            means,
            variances,
            dispersions,
            zscores: None,
            residuals: None,
            variances_norm: None,
            highly_variable_nbatches: None,
            batch_rank: None,
            highly_variable: vec![false; n_genes],
            highly_variable_rank: vec![-1; n_genes],
        }
    }

    fn assign_ranks(&mut self, ranked: impl IntoIterator<Item = usize>) {
        for (rank, gene) in ranked.into_iter().enumerate() {
            self.highly_variable[gene] = true;
            self.highly_variable_rank[gene] = rank as i32;
        }
    }
}

/// Select genes using the expression scale and optional batch labels of a dataset.
pub fn run_dataset_hvg(
    dataset: &Dataset,
    mode: HVGMode,
    top_n: usize,
    bins: usize,
    batch_key: Option<&str>,
) -> Result<HVGResult> {
    let matrix = dataset.matrix();
    if matrix.n_cells() == 0 {
        return Err(Error::invalid("HVG requires at least one cell"));
    }
    let batches = batch::partition(dataset, batch_key)?;
    if matches!(mode, HVGMode::SeuratV3 | HVGMode::SeuratVst) {
        return seurat_v3::run(
            dataset,
            top_n,
            batches.as_deref(),
            matches!(mode, HVGMode::SeuratVst),
        );
    }
    let ExpressionScale::Log1pNormalized { log_base, .. } = dataset.expression().scale else {
        return Err(Error::invalid("dispersion HVG requires log1p expression"));
    };
    let gene_ids = Some(dataset.genes());
    let log_factor = log_base.ln();
    if let Some(batches) = batches {
        return batch::run_dispersion(dataset, mode, top_n, bins, log_factor, &batches);
    }
    if matches!(mode, HVGMode::ScanpySeurat) {
        let moments = crate::stats::nonzero_gene_moments(matrix, |value| {
            (f64::from(value) * log_factor).exp_m1()
        });
        return seurat::run_moments(moments, matrix.n_cells(), top_n, bins, false, gene_ids);
    }
    let (means, variances) = stats::gene_mean_variance(matrix)?;
    run_dispersion(means, variances, mode, top_n, bins, gene_ids)
}

/// Select dispersion HVGs from a matrix of log1p expression in natural units.
pub fn run_hvg(matrix: &Matrix, mode: HVGMode, top_n: usize, bins: usize) -> Result<HVGResult> {
    if matches!(mode, HVGMode::ScanpySeurat) {
        return seurat::run(matrix, top_n, bins);
    }
    let (means, variances) = stats::gene_mean_variance(matrix)?;
    run_dispersion(means, variances, mode, top_n, bins, None)
}

fn run_dispersion(
    means: Vec<f32>,
    variances: Vec<f32>,
    mode: HVGMode,
    top_n: usize,
    bins: usize,
    genes: Option<&[Gene]>,
) -> Result<HVGResult> {
    match mode {
        HVGMode::LegacyDispersion => scanpy::run(means, variances, top_n, bins, genes),
        HVGMode::Kira => kira::run(means, variances, top_n, genes),
        HVGMode::ScanpySeurat => unreachable!(),
        HVGMode::SeuratV3 | HVGMode::SeuratVst => {
            Err(Error::invalid("Seurat v3 requires a raw-count dataset"))
        }
    }
}

fn tie_break(genes: Option<&[Gene]>, left: usize, right: usize) -> Ordering {
    genes
        .map_or(Ordering::Equal, |genes| {
            genes[left].id.cmp(&genes[right].id)
        })
        .then(left.cmp(&right))
}

/// Partially select the top eligible scores and then sort the selected genes.
fn select_top_indices(
    scores: &[f32],
    top_n: usize,
    eligible: impl Fn(f32) -> bool,
    genes: Option<&[Gene]>,
) -> (Vec<bool>, Vec<i32>) {
    let mut indices = (0..scores.len())
        .filter(|&gene| scores[gene].is_finite() && eligible(scores[gene]))
        .collect::<Vec<_>>();
    let top = top_n.min(indices.len());
    let compare = |&a: &usize, &b: &usize| {
        scores[b]
            .total_cmp(&scores[a])
            .then_with(|| tie_break(genes, a, b))
    };
    if top > 0 && top < indices.len() {
        indices.select_nth_unstable_by(top - 1, compare);
    }
    indices[..top].sort_unstable_by(compare);
    let mut keep = vec![false; scores.len()];
    let mut rank = vec![-1i32; scores.len()];
    for (index, &gene) in indices[..top].iter().enumerate() {
        keep[gene] = true;
        rank[gene] = index as i32;
    }
    (keep, rank)
}
