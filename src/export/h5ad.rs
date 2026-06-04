use std::path::Path;
use std::str::FromStr;

use hdf5::types::VarLenUnicode;

use crate::error::{Error, Result};
use crate::hvg::{HVGMode, HVGResult};
use crate::pca::PCAResult;
use crate::pipeline::PipelineConfig;
use crate::qc::{CellQC, GeneQC};
use crate::types::Dataset;

/// Write a Scanpy-compatible `.h5ad`. Overwrites any existing file at `path`.
pub fn export_h5ad(
    path: &Path,
    dataset: &Dataset,
    cell_qc: &CellQC,
    gene_qc: &GeneQC,
    hvg: Option<&HVGResult>,
    pca: Option<&PCAResult>,
    config: &PipelineConfig,
) -> Result<()> {
    if dataset.cells.len() != dataset.n_cells() {
        return Err(Error::invalid("cell count mismatch"));
    }
    if dataset.genes.len() != dataset.n_genes() {
        return Err(Error::invalid("gene count mismatch"));
    }
    if cell_qc.n_counts.len() != dataset.n_cells() {
        return Err(Error::invalid("cell QC length mismatch"));
    }
    if gene_qc.n_cells.len() != dataset.n_genes() {
        return Err(Error::invalid("gene QC length mismatch"));
    }

    let file = hdf5::File::create(path).map_err(|e| Error::hdf5("open", e))?;

    write_root_attrs(&file, dataset)?;
    write_x(&file, dataset)?;
    write_obs(&file, dataset, cell_qc)?;
    write_var(&file, dataset, hvg)?;
    if let Some(pca) = pca {
        write_obsm(&file, dataset, pca)?;
    }
    write_uns(&file, config)?;

    Ok(())
}

fn write_root_attrs(file: &hdf5::File, dataset: &Dataset) -> Result<()> {
    let n_obs = dataset.cells.len() as i64;
    let n_vars = dataset.genes.len() as i64;
    write_attr_string(file, "encoding-type", "anndata")?;
    write_attr_string(file, "encoding-version", "0.1.0")?;
    write_attr_scalar(file, "n_obs", n_obs)?;
    write_attr_scalar(file, "n_vars", n_vars)?;
    Ok(())
}

fn write_x(file: &hdf5::File, dataset: &Dataset) -> Result<()> {
    let x = file
        .create_group("X")
        .map_err(|e| Error::hdf5("X/group", e))?;

    // CSC[n_genes, n_cells] and CSR[n_cells, n_genes] share the same byte layout,
    // so the transposed-view in AnnData semantics is a zero-copy relabel.
    let m = &dataset.matrix;
    let nnz = m.values.len();
    let n_obs = m.n_cells as i64;
    let n_vars = m.n_genes as i64;

    let indices_i32: Vec<i32> = m
        .row_idx
        .iter()
        .map(|&v| i32::try_from(v).map_err(|_| Error::invalid("indices exceed i32::MAX")))
        .collect::<Result<Vec<_>>>()?;
    let indptr_i64: Vec<i64> = m
        .col_ptr
        .iter()
        .map(|&v| i64::try_from(v).map_err(|_| Error::invalid("indptr exceeds i64::MAX")))
        .collect::<Result<Vec<_>>>()?;

    x.new_dataset::<f32>()
        .shape(nnz)
        .create("data")
        .map_err(|e| Error::hdf5("X/data", e))?
        .write(&m.values)
        .map_err(|e| Error::hdf5("X/data:write", e))?;
    x.new_dataset::<i32>()
        .shape(nnz)
        .create("indices")
        .map_err(|e| Error::hdf5("X/indices", e))?
        .write(&indices_i32)
        .map_err(|e| Error::hdf5("X/indices:write", e))?;
    x.new_dataset::<i64>()
        .shape(indptr_i64.len())
        .create("indptr")
        .map_err(|e| Error::hdf5("X/indptr", e))?
        .write(&indptr_i64)
        .map_err(|e| Error::hdf5("X/indptr:write", e))?;

    let shape = [n_obs, n_vars];
    x.new_attr::<i64>()
        .shape([2])
        .create("shape")
        .map_err(|e| Error::hdf5("X/shape", e))?
        .write(&shape)
        .map_err(|e| Error::hdf5("X/shape:write", e))?;

    write_group_attr_string(&x, "encoding-type", "csr_matrix")?;
    write_group_attr_string(&x, "encoding-version", "0.1.0")?;
    Ok(())
}

fn write_obs(file: &hdf5::File, dataset: &Dataset, cell_qc: &CellQC) -> Result<()> {
    let obs = file
        .create_group("obs")
        .map_err(|e| Error::hdf5("obs/group", e))?;
    write_group_attr_string(&obs, "_index", "_index")?;

    let ids: Vec<VarLenUnicode> = checked_strings(dataset.cells.iter().map(|c| c.id.as_ref()))?;
    write_string_vec(&obs, "_index", &ids)?;

    write_dataset(&obs, "n_counts", &cell_qc.n_counts)?;
    let n_genes: Vec<i32> = cell_qc.n_genes.iter().map(|&v| v as i32).collect();
    write_dataset(&obs, "n_genes", &n_genes)?;
    write_dataset(&obs, "pct_mt", &cell_qc.pct_mt)?;

    let obs_columns = checked_strings(["n_counts", "n_genes", "pct_mt"].iter().copied())?;
    write_group_attr_strings(&obs, "column-order", &obs_columns)?;
    set_group_encoding(&obs, "dataframe", "0.2.0")?;
    Ok(())
}

fn write_var(file: &hdf5::File, dataset: &Dataset, hvg: Option<&HVGResult>) -> Result<()> {
    let var = file
        .create_group("var")
        .map_err(|e| Error::hdf5("var/group", e))?;
    write_group_attr_string(&var, "_index", "_index")?;

    let ids: Vec<VarLenUnicode> = checked_strings(dataset.genes.iter().map(|g| g.id.as_ref()))?;
    write_string_vec(&var, "_index", &ids)?;

    let names: Vec<VarLenUnicode> = checked_strings(dataset.genes.iter().map(|g| g.name.as_ref()))?;
    write_string_vec(&var, "gene_name", &names)?;

    let n_genes = dataset.genes.len();
    let (highly_variable, highly_variable_rank, means, variances): (
        &[bool],
        &[i32],
        &[f32],
        &[f32],
    ) = if let Some(h) = hvg {
        (
            &h.highly_variable,
            &h.highly_variable_rank,
            &h.means,
            &h.variances,
        )
    } else {
        let hv = vec![false; n_genes];
        let hvr = vec![-1i32; n_genes];
        let mn = vec![0f32; n_genes];
        let vr = vec![0f32; n_genes];
        write_dataset(&var, "highly_variable", &hv)?;
        write_dataset(&var, "highly_variable_rank", &hvr)?;
        write_dataset(&var, "means", &mn)?;
        write_dataset(&var, "variances", &vr)?;
        let var_columns = checked_strings(
            [
                "gene_name",
                "highly_variable",
                "highly_variable_rank",
                "means",
                "variances",
            ]
            .iter()
            .copied(),
        )?;
        write_group_attr_strings(&var, "column-order", &var_columns)?;
        set_group_encoding(&var, "dataframe", "0.2.0")?;
        return Ok(());
    };

    write_dataset(&var, "highly_variable", highly_variable)?;
    write_dataset(&var, "highly_variable_rank", highly_variable_rank)?;
    write_dataset(&var, "means", means)?;
    write_dataset(&var, "variances", variances)?;

    let var_columns = checked_strings(
        [
            "gene_name",
            "highly_variable",
            "highly_variable_rank",
            "means",
            "variances",
        ]
        .iter()
        .copied(),
    )?;
    write_group_attr_strings(&var, "column-order", &var_columns)?;
    set_group_encoding(&var, "dataframe", "0.2.0")?;
    Ok(())
}

fn write_obsm(file: &hdf5::File, dataset: &Dataset, pca: &PCAResult) -> Result<()> {
    let obsm = file
        .create_group("obsm")
        .map_err(|e| Error::hdf5("obsm/group", e))?;
    set_group_encoding(&obsm, "dict", "0.1.0")?;
    let n_cells = dataset.cells.len();
    let n_components = pca.explained_variance.len();
    let expected_len = n_cells
        .checked_mul(n_components)
        .ok_or_else(|| Error::invalid("obsm/X_pca dimensions overflow usize when multiplied"))?;
    if pca.scores.len() != expected_len {
        return Err(Error::invalid(format!(
            "PCA scores length {} does not match n_cells*n_components = {}",
            pca.scores.len(),
            expected_len
        )));
    }
    let view = ndarray::ArrayView2::from_shape((n_cells, n_components), &pca.scores)
        .map_err(|e| Error::hdf5("obsm/X_pca:reshape", e))?;
    obsm.new_dataset::<f32>()
        .shape([n_cells, n_components])
        .create("X_pca")
        .map_err(|e| Error::hdf5("obsm/X_pca", e))?
        .write(view)
        .map_err(|e| Error::hdf5("obsm/X_pca:write", e))?;
    Ok(())
}

fn write_uns(file: &hdf5::File, config: &PipelineConfig) -> Result<()> {
    let uns = file
        .create_group("uns")
        .map_err(|e| Error::hdf5("uns/group", e))?;
    set_group_encoding(&uns, "dict", "0.1.0")?;
    let ks = uns
        .create_group("kira_scg")
        .map_err(|e| Error::hdf5("uns/kira_scg", e))?;
    set_group_encoding(&ks, "dict", "0.1.0")?;

    let qc = ks
        .create_group("qc")
        .map_err(|e| Error::hdf5("uns/kira_scg/qc", e))?;
    write_dataset_scalar(
        &qc,
        "min_genes_per_cell",
        config.qc.min_genes_per_cell as i32,
    )?;
    write_dataset_scalar(&qc, "max_pct_mt", config.qc.max_pct_mt)?;
    write_dataset_scalar(
        &qc,
        "min_cells_per_gene",
        config.qc.min_cells_per_gene as i32,
    )?;

    if let Some(norm) = &config.normalization {
        let g = ks
            .create_group("normalization")
            .map_err(|e| Error::hdf5("uns/normalization", e))?;
        write_string_dataset_scalar(&g, "method", "log1p")?;
        write_dataset_scalar(&g, "scale_factor", norm.scale_factor)?;
    }

    if let Some(hvg) = &config.hvg {
        let g = ks
            .create_group("hvg")
            .map_err(|e| Error::hdf5("uns/hvg", e))?;
        let mode = match hvg.mode {
            HVGMode::Scanpy => "scanpy",
            HVGMode::Kira => "kira",
        };
        write_string_dataset_scalar(&g, "mode", mode)?;
        write_dataset_scalar(&g, "top_n", hvg.top_n as i32)?;
    }

    if let Some(pca) = &config.pca {
        let g = ks
            .create_group("pca")
            .map_err(|e| Error::hdf5("uns/pca", e))?;
        write_dataset_scalar(&g, "components", pca.components as i32)?;
        write_dataset_scalar(&g, "oversample", pca.oversample as i32)?;
        write_dataset_scalar(&g, "power_iters", pca.power_iters as i32)?;
    }

    Ok(())
}

// ---------- helpers ----------

fn write_dataset<T: hdf5::H5Type>(group: &hdf5::Group, name: &str, values: &[T]) -> Result<()> {
    group
        .new_dataset::<T>()
        .shape(values.len())
        .create(name)
        .map_err(|e| Error::hdf5("dataset:create", e))?
        .write(values)
        .map_err(|e| Error::hdf5("dataset:write", e))?;
    Ok(())
}

fn write_dataset_scalar<T: hdf5::H5Type>(group: &hdf5::Group, name: &str, value: T) -> Result<()> {
    group
        .new_dataset::<T>()
        .shape(())
        .create(name)
        .map_err(|e| Error::hdf5("dataset_scalar:create", e))?
        .write_scalar(&value)
        .map_err(|e| Error::hdf5("dataset_scalar:write", e))?;
    Ok(())
}

fn write_string_dataset_scalar(group: &hdf5::Group, name: &str, value: &str) -> Result<()> {
    let v = checked_string(value)?;
    group
        .new_dataset::<VarLenUnicode>()
        .shape(())
        .create(name)
        .map_err(|e| Error::hdf5("str_scalar:create", e))?
        .write_scalar(&v)
        .map_err(|e| Error::hdf5("str_scalar:write", e))?;
    Ok(())
}

fn write_string_vec(group: &hdf5::Group, name: &str, values: &[VarLenUnicode]) -> Result<()> {
    group
        .new_dataset::<VarLenUnicode>()
        .shape([values.len()])
        .create(name)
        .map_err(|e| Error::hdf5("str_vec:create", e))?
        .write(values)
        .map_err(|e| Error::hdf5("str_vec:write", e))?;
    Ok(())
}

fn write_attr_string(file: &hdf5::File, name: &str, value: &str) -> Result<()> {
    let v = checked_string(value)?;
    file.new_attr::<VarLenUnicode>()
        .create(name)
        .map_err(|e| Error::hdf5("attr_str:create", e))?
        .write_scalar(&v)
        .map_err(|e| Error::hdf5("attr_str:write", e))?;
    Ok(())
}

fn write_attr_scalar<T: hdf5::H5Type>(file: &hdf5::File, name: &str, value: T) -> Result<()> {
    file.new_attr::<T>()
        .create(name)
        .map_err(|e| Error::hdf5("attr_scalar:create", e))?
        .write_scalar(&value)
        .map_err(|e| Error::hdf5("attr_scalar:write", e))?;
    Ok(())
}

fn set_group_encoding(group: &hdf5::Group, enc_type: &str, enc_ver: &str) -> Result<()> {
    write_group_attr_string(group, "encoding-type", enc_type)?;
    write_group_attr_string(group, "encoding-version", enc_ver)?;
    Ok(())
}

fn write_group_attr_string(group: &hdf5::Group, name: &str, value: &str) -> Result<()> {
    let v = checked_string(value)?;
    group
        .new_attr::<VarLenUnicode>()
        .create(name)
        .map_err(|e| Error::hdf5("group_attr_str:create", e))?
        .write_scalar(&v)
        .map_err(|e| Error::hdf5("group_attr_str:write", e))?;
    Ok(())
}

fn write_group_attr_strings(
    group: &hdf5::Group,
    name: &str,
    values: &[VarLenUnicode],
) -> Result<()> {
    group
        .new_attr::<VarLenUnicode>()
        .shape([values.len()])
        .create(name)
        .map_err(|e| Error::hdf5("group_attr_strs:create", e))?
        .write(values)
        .map_err(|e| Error::hdf5("group_attr_strs:write", e))?;
    Ok(())
}

/// Validate-then-construct a `VarLenUnicode`. Replaces the previous
/// `from_str_unchecked` shortcut so we never invoke UB on malformed input.
#[inline]
fn checked_string(s: &str) -> Result<VarLenUnicode> {
    VarLenUnicode::from_str(s).map_err(|e| {
        Error::hdf5(
            "varlen_unicode",
            format!("invalid unicode for HDF5 string: {e}"),
        )
    })
}

#[inline]
fn checked_strings<'a, I: IntoIterator<Item = &'a str>>(it: I) -> Result<Vec<VarLenUnicode>> {
    it.into_iter().map(checked_string).collect()
}
