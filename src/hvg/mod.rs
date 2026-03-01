pub mod kira;
pub mod scanpy;
pub mod stats;

#[derive(Debug, Clone, Copy)]
pub enum HVGMode {
    Scanpy,
    Kira,
}

pub struct HVGResult {
    pub means: Vec<f32>,
    pub variances: Vec<f32>,
    pub dispersions: Vec<f32>,
    pub zscores: Option<Vec<f32>>,
    pub residuals: Option<Vec<f32>>,
    pub highly_variable: Vec<bool>,
    pub highly_variable_rank: Vec<i32>,
}

pub fn run_hvg(
    matrix: &crate::sparse::SparseCSC,
    mode: HVGMode,
    top_n: usize,
    bins: usize,
) -> crate::error::Result<HVGResult> {
    let (means, variances) = stats::gene_mean_variance(matrix)?;
    match mode {
        HVGMode::Scanpy => scanpy::run_scanpy_hvg(means, variances, top_n, bins),
        HVGMode::Kira => kira::run_kira_hvg(means, variances, top_n),
    }
}
