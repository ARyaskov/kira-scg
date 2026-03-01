#[cfg(not(target_os = "windows"))]
pub mod blas;
#[cfg(not(target_os = "windows"))]
pub mod randomized;

#[derive(Debug, Clone, Copy)]
pub struct PCAConfig {
    pub components: usize,
    pub oversample: usize,
    pub power_iters: usize,
}

pub struct PCAResult {
    pub components: Vec<f32>,
    pub scores: Vec<f32>,
    pub explained_variance: Vec<f32>,
}

pub fn run_pca(
    dataset: &crate::types::Dataset,
    hvg: &crate::hvg::HVGResult,
    config: PCAConfig,
    threads_enabled: bool,
) -> crate::error::Result<PCAResult> {
    #[cfg(not(target_os = "windows"))]
    {
        randomized::run_randomized_pca(dataset, hvg, config, threads_enabled)
    }
    #[cfg(target_os = "windows")]
    {
        let _ = (dataset, hvg, config, threads_enabled);
        Err(crate::error::Error::invalid(
            "PCA is not supported on Windows in this build",
        ))
    }
}
