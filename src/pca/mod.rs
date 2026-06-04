pub mod randomized;

#[derive(Debug, Clone, Copy)]
pub struct PCAConfig {
    pub components: usize,
    pub oversample: usize,
    pub power_iters: usize,
}

pub struct PCAResult {
    /// Row-major `[n_components × n_hvg]`.
    pub components: Vec<f32>,
    /// Row-major `[n_cells × n_components]`.
    pub scores: Vec<f32>,
    pub explained_variance: Vec<f32>,
}

pub fn run_pca(
    dataset: &crate::types::Dataset,
    hvg: &crate::hvg::HVGResult,
    config: PCAConfig,
    threads_enabled: bool,
) -> crate::error::Result<PCAResult> {
    randomized::run_randomized_pca(dataset, hvg, config, threads_enabled)
}
