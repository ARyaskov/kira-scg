use std::path::Path;

use hdf5::types::VarLenUnicode;

use crate::error::{Error, Result};
use crate::hvg::{HVGMode, HVGResult};
use crate::pca::PCAResult;
use crate::pipeline::PipelineConfig;
use crate::qc::{CellQC, GeneQC};
use crate::types::{Cell, Dataset, Gene};

pub fn export_h5ad(
    path: &Path,
    dataset: &Dataset,
    cell_qc: &CellQC,
    gene_qc: &GeneQC,
    hvg: Option<&HVGResult>,
    pca: Option<&PCAResult>,
    config: &PipelineConfig,
) -> Result<()> {
    if dataset.cells.len() != dataset.matrix.n_cols {
        return Err(Error::invalid("cell count mismatch"));
    }
    if dataset.genes.len() != dataset.matrix.n_rows {
        return Err(Error::invalid("gene count mismatch"));
    }
    if cell_qc.n_counts.len() != dataset.matrix.n_cols {
        return Err(Error::invalid("cell QC length mismatch"));
    }
    if gene_qc.n_cells.len() != dataset.matrix.n_rows {
        return Err(Error::invalid("gene QC length mismatch"));
    }

    let file = hdf5::File::create(path).map_err(|e| Error::invalid(e.to_string()))?;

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
    file.new_attr::<VarLenUnicode>()
        .create("encoding-type")
        .map_err(|e| Error::invalid(e.to_string()))?
        .write_scalar(&vls("anndata"))
        .map_err(|e| Error::invalid(e.to_string()))?;
    file.new_attr::<VarLenUnicode>()
        .create("encoding-version")
        .map_err(|e| Error::invalid(e.to_string()))?
        .write_scalar(&vls("0.1.0"))
        .map_err(|e| Error::invalid(e.to_string()))?;

    file.new_attr::<i64>()
        .create("n_obs")
        .map_err(|e| Error::invalid(e.to_string()))?
        .write_scalar(&n_obs)
        .map_err(|e| Error::invalid(e.to_string()))?;
    file.new_attr::<i64>()
        .create("n_vars")
        .map_err(|e| Error::invalid(e.to_string()))?
        .write_scalar(&n_vars)
        .map_err(|e| Error::invalid(e.to_string()))?;
    Ok(())
}

fn write_x(file: &hdf5::File, dataset: &Dataset) -> Result<()> {
    let x = file
        .create_group("X")
        .map_err(|e| Error::invalid(e.to_string()))?;

    let (data, indices, indptr) = csc_to_csr(&dataset.matrix);
    let nnz = data.len();
    let n_obs = dataset.cells.len() as i64;
    let n_vars = dataset.genes.len() as i64;

    x.new_dataset::<f32>()
        .shape(nnz)
        .create("data")
        .map_err(|e| Error::invalid(e.to_string()))?
        .write(&data)
        .map_err(|e| Error::invalid(e.to_string()))?;

    x.new_dataset::<i32>()
        .shape(nnz)
        .create("indices")
        .map_err(|e| Error::invalid(e.to_string()))?
        .write(&indices)
        .map_err(|e| Error::invalid(e.to_string()))?;

    x.new_dataset::<i32>()
        .shape(indptr.len())
        .create("indptr")
        .map_err(|e| Error::invalid(e.to_string()))?
        .write(&indptr)
        .map_err(|e| Error::invalid(e.to_string()))?;

    let shape = [n_obs, n_vars];
    x.new_attr::<i64>()
        .shape([2])
        .create("shape")
        .map_err(|e| Error::invalid(e.to_string()))?
        .write(&shape)
        .map_err(|e| Error::invalid(e.to_string()))?;

    x.new_attr::<VarLenUnicode>()
        .create("encoding-type")
        .map_err(|e| Error::invalid(e.to_string()))?
        .write_scalar(&vls("csr_matrix"))
        .map_err(|e| Error::invalid(e.to_string()))?;
    x.new_attr::<VarLenUnicode>()
        .create("encoding-version")
        .map_err(|e| Error::invalid(e.to_string()))?
        .write_scalar(&vls("0.1.0"))
        .map_err(|e| Error::invalid(e.to_string()))?;

    Ok(())
}

fn write_obs(file: &hdf5::File, dataset: &Dataset, cell_qc: &CellQC) -> Result<()> {
    let obs = file
        .create_group("obs")
        .map_err(|e| Error::invalid(e.to_string()))?;
    write_group_attr_string(&obs, "_index", "_index")?;

    let ids = collect_cell_ids(&dataset.cells);
    write_string_vec(&obs, "_index", &ids)?;

    obs.new_dataset::<f32>()
        .shape(cell_qc.n_counts.len())
        .create("n_counts")
        .map_err(|e| Error::invalid(e.to_string()))?
        .write(&cell_qc.n_counts)
        .map_err(|e| Error::invalid(e.to_string()))?;

    let n_genes: Vec<i32> = cell_qc.n_genes.iter().map(|&v| v as i32).collect();
    obs.new_dataset::<i32>()
        .shape(n_genes.len())
        .create("n_genes")
        .map_err(|e| Error::invalid(e.to_string()))?
        .write(&n_genes)
        .map_err(|e| Error::invalid(e.to_string()))?;

    obs.new_dataset::<f32>()
        .shape(cell_qc.pct_mt.len())
        .create("pct_mt")
        .map_err(|e| Error::invalid(e.to_string()))?
        .write(&cell_qc.pct_mt)
        .map_err(|e| Error::invalid(e.to_string()))?;

    let obs_columns = [vls("n_counts"), vls("n_genes"), vls("pct_mt")];
    write_group_attr_strings(&obs, "column-order", &obs_columns)?;
    set_group_encoding(&obs, "dataframe", "0.2.0")?;

    Ok(())
}

fn write_var(file: &hdf5::File, dataset: &Dataset, hvg: Option<&HVGResult>) -> Result<()> {
    let var = file
        .create_group("var")
        .map_err(|e| Error::invalid(e.to_string()))?;
    write_group_attr_string(&var, "_index", "_index")?;

    let ids = collect_gene_ids(&dataset.genes);
    write_string_vec(&var, "_index", &ids)?;

    let names = collect_gene_names(&dataset.genes);
    write_string_vec(&var, "gene_name", &names)?;

    let n_genes = dataset.genes.len();
    let (highly_variable, highly_variable_rank, means, variances) = if let Some(hvg) = hvg {
        (
            hvg.highly_variable.clone(),
            hvg.highly_variable_rank.clone(),
            hvg.means.clone(),
            hvg.variances.clone(),
        )
    } else {
        (
            vec![false; n_genes],
            vec![-1i32; n_genes],
            vec![0f32; n_genes],
            vec![0f32; n_genes],
        )
    };

    var.new_dataset::<bool>()
        .shape(highly_variable.len())
        .create("highly_variable")
        .map_err(|e| Error::invalid(e.to_string()))?
        .write(&highly_variable)
        .map_err(|e| Error::invalid(e.to_string()))?;

    var.new_dataset::<i32>()
        .shape(highly_variable_rank.len())
        .create("highly_variable_rank")
        .map_err(|e| Error::invalid(e.to_string()))?
        .write(&highly_variable_rank)
        .map_err(|e| Error::invalid(e.to_string()))?;

    var.new_dataset::<f32>()
        .shape(means.len())
        .create("means")
        .map_err(|e| Error::invalid(e.to_string()))?
        .write(&means)
        .map_err(|e| Error::invalid(e.to_string()))?;

    var.new_dataset::<f32>()
        .shape(variances.len())
        .create("variances")
        .map_err(|e| Error::invalid(e.to_string()))?
        .write(&variances)
        .map_err(|e| Error::invalid(e.to_string()))?;

    let var_columns = [
        vls("gene_name"),
        vls("highly_variable"),
        vls("highly_variable_rank"),
        vls("means"),
        vls("variances"),
    ];
    write_group_attr_strings(&var, "column-order", &var_columns)?;
    set_group_encoding(&var, "dataframe", "0.2.0")?;

    Ok(())
}

fn write_obsm(file: &hdf5::File, dataset: &Dataset, pca: &PCAResult) -> Result<()> {
    let obsm = file
        .create_group("obsm")
        .map_err(|e| Error::invalid(e.to_string()))?;
    set_group_encoding(&obsm, "dict", "0.1.0")?;
    let n_cells = dataset.cells.len();
    let n_components = pca.explained_variance.len();
    let shape = [n_cells, n_components];
    obsm.new_dataset::<f32>()
        .shape(shape)
        .create("X_pca")
        .map_err(|e| Error::invalid(e.to_string()))?
        .write(&pca.scores)
        .map_err(|e| Error::invalid(e.to_string()))?;
    Ok(())
}

fn write_uns(file: &hdf5::File, config: &PipelineConfig) -> Result<()> {
    let uns = file
        .create_group("uns")
        .map_err(|e| Error::invalid(e.to_string()))?;
    set_group_encoding(&uns, "dict", "0.1.0")?;
    let ks = uns
        .create_group("kira_scg")
        .map_err(|e| Error::invalid(e.to_string()))?;
    set_group_encoding(&ks, "dict", "0.1.0")?;

    let qc = ks
        .create_group("qc")
        .map_err(|e| Error::invalid(e.to_string()))?;
    write_scalar(
        &qc,
        "min_genes_per_cell",
        config.qc.min_genes_per_cell as i32,
    )?;
    write_scalar(&qc, "max_pct_mt", config.qc.max_pct_mt)?;
    write_scalar(
        &qc,
        "min_cells_per_gene",
        config.qc.min_cells_per_gene as i32,
    )?;

    if let Some(norm) = &config.normalization {
        let norm_g = ks
            .create_group("normalization")
            .map_err(|e| Error::invalid(e.to_string()))?;
        write_string_scalar(&norm_g, "method", "log1p")?;
        write_scalar(&norm_g, "scale_factor", norm.scale_factor)?;
    }

    if let Some(hvg) = &config.hvg {
        let hvg_g = ks
            .create_group("hvg")
            .map_err(|e| Error::invalid(e.to_string()))?;
        let mode = match hvg.mode {
            HVGMode::Scanpy => "scanpy",
            HVGMode::Kira => "kira",
        };
        write_string_scalar(&hvg_g, "mode", mode)?;
        write_scalar(&hvg_g, "top_n", hvg.top_n as i32)?;
    }

    if let Some(pca) = &config.pca {
        let pca_g = ks
            .create_group("pca")
            .map_err(|e| Error::invalid(e.to_string()))?;
        write_scalar(&pca_g, "components", pca.components as i32)?;
        write_scalar(&pca_g, "oversample", pca.oversample as i32)?;
        write_scalar(&pca_g, "power_iters", pca.power_iters as i32)?;
    }

    Ok(())
}

fn write_scalar<T: hdf5::H5Type>(group: &hdf5::Group, name: &str, value: T) -> Result<()> {
    group
        .new_dataset::<T>()
        .shape(())
        .create(name)
        .map_err(|e| Error::invalid(e.to_string()))?
        .write_scalar(&value)
        .map_err(|e| Error::invalid(e.to_string()))?;
    Ok(())
}

fn write_string_scalar(group: &hdf5::Group, name: &str, value: &str) -> Result<()> {
    group
        .new_dataset::<VarLenUnicode>()
        .shape(())
        .create(name)
        .map_err(|e| Error::invalid(e.to_string()))?
        .write_scalar(&vls(value))
        .map_err(|e| Error::invalid(e.to_string()))?;
    Ok(())
}

fn write_string_vec(group: &hdf5::Group, name: &str, values: &[VarLenUnicode]) -> Result<()> {
    group
        .new_dataset::<VarLenUnicode>()
        .shape([values.len()])
        .create(name)
        .map_err(|e| Error::invalid(e.to_string()))?
        .write(values)
        .map_err(|e| Error::invalid(e.to_string()))?;
    Ok(())
}

fn set_group_encoding(group: &hdf5::Group, enc_type: &str, enc_ver: &str) -> Result<()> {
    write_group_attr_string(group, "encoding-type", enc_type)?;
    write_group_attr_string(group, "encoding-version", enc_ver)?;
    Ok(())
}

fn write_group_attr_string(group: &hdf5::Group, name: &str, value: &str) -> Result<()> {
    group
        .new_attr::<VarLenUnicode>()
        .create(name)
        .map_err(|e| Error::invalid(e.to_string()))?
        .write_scalar(&vls(value))
        .map_err(|e| Error::invalid(e.to_string()))?;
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
        .map_err(|e| Error::invalid(e.to_string()))?
        .write(values)
        .map_err(|e| Error::invalid(e.to_string()))?;
    Ok(())
}

fn vls(s: &str) -> VarLenUnicode {
    unsafe { VarLenUnicode::from_str_unchecked(s) }
}

fn collect_cell_ids(cells: &[Cell]) -> Vec<VarLenUnicode> {
    cells.iter().map(|c| vls(c.id.as_str())).collect()
}

fn collect_gene_ids(genes: &[Gene]) -> Vec<VarLenUnicode> {
    genes.iter().map(|g| vls(g.id.as_str())).collect()
}

fn collect_gene_names(genes: &[Gene]) -> Vec<VarLenUnicode> {
    genes.iter().map(|g| vls(g.name.as_str())).collect()
}

fn csc_to_csr(matrix: &crate::sparse::SparseCSC) -> (Vec<f32>, Vec<i32>, Vec<i32>) {
    let data = matrix.values.clone();
    let indices: Vec<i32> = matrix.row_idx.iter().map(|&v| v as i32).collect();
    let indptr: Vec<i32> = matrix.col_ptr.iter().map(|&v| v as i32).collect();
    (data, indices, indptr)
}
