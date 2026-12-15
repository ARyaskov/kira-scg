pub(crate) mod operator;
pub use operator::{
    LinearOperator, OperatorPcaConfig, OperatorPcaResult, PcaDiagnostics, run_krylov_pca,
    run_operator_pca,
};
pub mod randomized;

#[derive(Debug, Clone, Copy)]
pub struct PCAConfig {
    pub components: usize,
    pub oversample: usize,
    pub power_iters: usize,
}

impl PCAConfig {
    pub(crate) fn requested_width(self) -> crate::Result<usize> {
        self.components
            .checked_add(self.oversample)
            .filter(|_| self.components > 0)
            .ok_or_else(|| crate::Error::invalid("invalid PCA components or oversampling"))
    }
}

pub struct PCAResult {
    /// Row-major `[n_components × n_hvg]`.
    pub components: Vec<f32>,
    /// Indices of the genes represented by the component columns.
    pub genes: Vec<usize>,
    /// Row-major `[n_cells × n_components]`.
    pub scores: Vec<f32>,
    pub explained_variance: Vec<f32>,
    pub explained_variance_ratio: Vec<f32>,
}

pub fn run_pca(
    dataset: &crate::types::Dataset,
    hvg: &crate::hvg::HVGResult,
    config: PCAConfig,
) -> crate::error::Result<PCAResult> {
    randomized::run_randomized_pca(dataset, hvg, config)
}
