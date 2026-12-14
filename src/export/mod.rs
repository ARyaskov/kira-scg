#[cfg(feature = "hdf5-io")]
pub mod h5ad;

#[cfg(feature = "hdf5-io")]
pub use h5ad::{export_h5ad, export_h5ad_with_policy, export_pseudobulk_h5ad, export_with_layers};

#[cfg(not(feature = "hdf5-io"))]
pub fn export_h5ad(path: &std::path::Path, _: &crate::pipeline::QcResult) -> crate::Result<()> {
    Err(crate::Error::FeatureDisabled {
        feature: "hdf5-io",
        path: path.to_path_buf(),
    })
}

#[cfg(not(feature = "hdf5-io"))]
pub fn export_pseudobulk_h5ad(
    path: &std::path::Path,
    _: &[crate::types::Gene],
    _: &crate::pseudobulk::Pseudobulk,
) -> crate::Result<()> {
    Err(crate::Error::FeatureDisabled {
        feature: "hdf5-io",
        path: path.to_path_buf(),
    })
}

#[cfg(not(feature = "hdf5-io"))]
pub fn export_h5ad_with_policy(
    path: &std::path::Path,
    result: &crate::pipeline::QcResult,
    _: crate::metadata::ConflictPolicy,
) -> crate::Result<()> {
    export_h5ad(path, result)
}

#[cfg(not(feature = "hdf5-io"))]
pub fn export_with_layers(
    path: &std::path::Path,
    result: &crate::pipeline::QcResult,
    policy: crate::metadata::ConflictPolicy,
    _: &[(String, crate::types::Dataset)],
) -> crate::Result<()> {
    export_h5ad_with_policy(path, result, policy)
}
