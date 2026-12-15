pub mod readback;

use std::path::Path;
use std::str::FromStr;

use hdf5::types::VarLenUnicode;

use crate::error::{Error, Result};
use crate::hvg::HVGResult;
use crate::metadata::{CellMetadata, Column, ConflictPolicy};
use crate::output::write_atomic;
use crate::pca::PCAResult;
use crate::pipeline::{QcResult, QcSummary};
use crate::pseudobulk::Pseudobulk;
use crate::qc::{CellQC, GeneQC};
use crate::types::{Dataset, ExpressionScale, Gene};

const OBS_QC_COLUMNS: &[&str] = &[
    "n_counts",
    "n_genes",
    "pct_mt",
    "total_counts",
    "n_genes_by_counts",
    "pct_counts_mt",
];

/// Write a Scanpy-compatible `.h5ad`. Overwrites any existing file at `path`.
pub fn export_h5ad(path: &Path, result: &QcResult) -> Result<()> {
    export_h5ad_with_policy(path, result, ConflictPolicy::Error)
}

pub fn export_h5ad_with_policy(
    path: &Path,
    result: &QcResult,
    policy: ConflictPolicy,
) -> Result<()> {
    export_with_layers(path, result, policy, &[])
}

pub fn export_with_layers(
    path: &Path,
    result: &QcResult,
    policy: ConflictPolicy,
    layers: &[(String, Dataset)],
) -> Result<()> {
    export_expression(path, result, policy, layers, None)
}

/// Write a resolved analysis projection, including its actual PCA options.
pub fn export_projection(
    path: &Path,
    result: &QcResult,
    config: &crate::analysis::Config,
    policy: ConflictPolicy,
) -> Result<()> {
    export_expression(path, result, policy, &[], Some(config))
}

fn export_expression(
    path: &Path,
    result: &QcResult,
    policy: ConflictPolicy,
    layers: &[(String, Dataset)],
    config: Option<&crate::analysis::Config>,
) -> Result<()> {
    validate_result(result)?;
    let dataset = &result.dataset;
    write_atomic(path, |temporary| {
        let file = hdf5::File::create(temporary).map_err(|error| Error::hdf5("open", error))?;
        write_root_attrs(&file, dataset.n_cells(), dataset.n_genes())?;
        write_matrices(&file, result)?;
        for (name, extra) in layers {
            if extra
                .cells()
                .iter()
                .map(|c| &c.id)
                .ne(dataset.cells().iter().map(|c| &c.id))
                || extra
                    .genes()
                    .iter()
                    .map(|g| &g.id)
                    .ne(dataset.genes().iter().map(|g| &g.id))
            {
                return Err(Error::invalid("extra layer axes differ from QC output"));
            }
            if !file.link_exists("layers") {
                let group = file
                    .create_group("layers")
                    .map_err(|e| Error::hdf5("layers", e))?;
                set_encoding(&group, "dict", "0.1.0")?;
            }
            if name.is_empty()
                || name.contains('/')
                || matches!(name.as_str(), "." | "..")
                || file.link_exists(&format!("layers/{name}"))
            {
                return Err(Error::invalid("invalid or duplicate output layer name"));
            }
            let group = file
                .create_group(&format!("layers/{name}"))
                .map_err(|e| Error::hdf5("layer", e))?;
            let m = extra.matrix();
            let shape = [extra.n_cells() as i64, extra.n_genes() as i64];
            let idx = m
                .row_idx()
                .iter()
                .map(|&v| i32::try_from(v).map_err(|_| Error::invalid("layer index overflow")))
                .collect::<Result<Vec<_>>>()?;
            let ptr = m.col_ptr().iter().map(|&v| v as i64).collect::<Vec<_>>();
            if let Some(values) = extra.integer_expression() {
                write_csr(&group, shape, &idx, &ptr, values)?;
            } else {
                write_csr(&group, shape, &idx, &ptr, m.values())?;
            }
        }
        write_obs(
            &file,
            dataset,
            &result.cell_qc,
            policy,
            result.summary.advanced.as_ref(),
        )?;
        write_var(&file, dataset, &result.gene_qc, result.hvg.as_ref(), policy)?;
        write_uns(&file, &result.summary, dataset)?;
        if let Some(pca) = &result.pca {
            write_pca(&file, dataset, pca, config)?;
        }
        file.close().map_err(|error| Error::hdf5("close", error))
    })
}

/// Write a sample-by-gene H5AD matrix of exact integer pseudobulk counts.
pub fn export_pseudobulk_h5ad(path: &Path, genes: &[Gene], result: &Pseudobulk) -> Result<()> {
    if genes.len() != result.n_genes
        || result.samples.iter().any(|sample| {
            !sample.counts.is_sorted_by(|a, b| a.0 < b.0)
                || sample
                    .counts
                    .iter()
                    .any(|&(gene, count)| gene >= genes.len() || count == 0)
        })
    {
        return Err(Error::invalid("invalid pseudobulk count matrix"));
    }
    let shape = [
        i64::try_from(result.samples.len())
            .map_err(|_| Error::invalid("H5AD sample axis exceeds i64"))?,
        i64::try_from(genes.len()).map_err(|_| Error::invalid("H5AD gene axis exceeds i64"))?,
    ];
    let mut pointers = vec![0];
    let mut indices = Vec::with_capacity(result.nnz());
    let mut counts = Vec::with_capacity(result.nnz());
    for sample in &result.samples {
        for &(gene, count) in &sample.counts {
            indices.push(
                i32::try_from(gene).map_err(|_| Error::invalid("H5AD gene index exceeds i32"))?,
            );
            counts.push(count);
        }
        pointers.push(
            i64::try_from(counts.len())
                .map_err(|_| Error::invalid("H5AD sparse pointer exceeds i64"))?,
        );
    }
    write_atomic(path, |temporary| {
        let file =
            hdf5::File::create(temporary).map_err(|error| Error::hdf5("pseudobulk/open", error))?;
        write_root_attrs(&file, result.samples.len(), genes.len())?;
        let x = file
            .create_group("X")
            .map_err(|error| Error::hdf5("pseudobulk/X", error))?;
        write_csr(&x, shape, &indices, &pointers, &counts)?;
        let obs = file
            .create_group("obs")
            .map_err(|error| Error::hdf5("pseudobulk/obs", error))?;
        write_group_attr_string(&obs, "_index", "_index")?;
        set_encoding(&obs, "dataframe", "0.2.0")?;
        let ids = checked_strings(result.samples.iter().map(|sample| sample.id.as_str()))?;
        write_string_vec(&obs, "_index", &ids)?;
        let library_sizes: Vec<_> = result
            .samples
            .iter()
            .map(|sample| sample.library_size)
            .collect();
        let cell_counts: Vec<_> = result
            .samples
            .iter()
            .map(|sample| sample.n_cells as u64)
            .collect();
        write_dataset(&obs, "library_size", &library_sizes)?;
        write_dataset(&obs, "n_cells", &cell_counts)?;
        for (name, values) in [
            (
                "group_labels",
                result
                    .samples
                    .iter()
                    .map(|sample| {
                        serde_json::to_string(&sample.labels).expect("strings serialize as JSON")
                    })
                    .collect::<Vec<_>>(),
            ),
            (
                "sample_ids",
                result
                    .samples
                    .iter()
                    .map(|sample| {
                        serde_json::to_string(&sample.sample_ids)
                            .expect("strings serialize as JSON")
                    })
                    .collect(),
            ),
            (
                "donor",
                result
                    .samples
                    .iter()
                    .map(|sample| sample.donor.clone().unwrap_or_default())
                    .collect(),
            ),
            (
                "condition",
                result
                    .samples
                    .iter()
                    .map(|sample| sample.condition.clone().unwrap_or_default())
                    .collect(),
            ),
        ] {
            let strings = checked_strings(values.iter().map(String::as_str))?;
            write_string_vec(&obs, name, &strings)?;
        }
        let mut names = vec![
            "library_size",
            "n_cells",
            "group_labels",
            "sample_ids",
            "donor",
            "condition",
        ];
        let ids = checked_strings(result.samples.iter().map(|s| {
            if s.sample_ids.len() == 1 {
                s.sample_ids[0].as_str()
            } else {
                ""
            }
        }))?;
        write_string_vec(&obs, "sample_id", &ids)?;
        names.push("sample_id");
        let donors = checked_strings(
            result
                .samples
                .iter()
                .map(|s| s.donor.as_deref().unwrap_or("")),
        )?;
        write_string_vec(&obs, "donor_id", &donors)?;
        names.push("donor_id");
        let batches = checked_strings(
            result
                .samples
                .iter()
                .map(|s| s.batch.as_deref().unwrap_or("")),
        )?;
        write_string_vec(&obs, "batch", &batches)?;
        names.push("batch");
        let pooled = result
            .samples
            .iter()
            .map(|s| s.sample_ids.len() > 1)
            .collect::<Vec<_>>();
        write_dataset(&obs, "pooled", &pooled)?;
        names.push("pooled");
        for (i, key) in result.group_keys.iter().enumerate() {
            if names.contains(&key.as_str()) || key == "_index" {
                continue;
            }
            let labels = checked_strings(result.samples.iter().map(|s| s.labels[i].as_str()))?;
            write_string_vec(&obs, key, &labels)?;
            names.push(key);
        }
        let columns = checked_strings(names)?;
        write_group_attr_strings(&obs, "column-order", &columns)?;

        let var = file
            .create_group("var")
            .map_err(|error| Error::hdf5("pseudobulk/var", error))?;
        write_group_attr_string(&var, "_index", "_index")?;
        set_encoding(&var, "dataframe", "0.2.0")?;
        let columns = checked_strings(["gene_name", "feature_type", "mt"])?;
        write_group_attr_strings(&var, "column-order", &columns)?;
        write_gene_columns(&var, genes)?;
        let uns = file
            .create_group("uns")
            .map_err(|error| Error::hdf5("pseudobulk/uns", error))?;
        set_encoding(&uns, "dict", "0.1.0")?;
        let kira = uns
            .create_group("kira_scg")
            .map_err(|error| Error::hdf5("pseudobulk/provenance", error))?;
        set_encoding(&kira, "dict", "0.1.0")?;
        write_expression_scale(&kira, ExpressionScale::RawIntegerCounts)?;
        file.close()
            .map_err(|error| Error::hdf5("pseudobulk/close", error))
    })
}

fn write_expression_scale(group: &hdf5::Group, scale: ExpressionScale) -> Result<()> {
    let scale = serde_json::to_string(&scale)
        .map_err(|error| Error::invalid(format!("cannot serialize expression scale: {error}")))?;
    write_string_dataset_scalar(group, "expression_scale", &scale)
}

fn validate_result(result: &QcResult) -> Result<()> {
    let dataset = &result.dataset;
    let cells = dataset.n_cells();
    let genes = dataset.n_genes();
    let qc = &result.cell_qc;
    check_lengths(
        cells,
        [
            ("cell QC n_counts", qc.n_counts.len()),
            ("cell QC n_genes", qc.n_genes.len()),
            ("cell QC pct_mt", qc.pct_mt.len()),
        ],
    )?;
    check_lengths(genes, [("gene QC n_cells", result.gene_qc.n_cells.len())])?;

    let integer = dataset.integer_counts();
    if let Some(counts) = integer {
        check_lengths(dataset.nnz(), [("integer counts", counts.len())])?;
    }
    if let Some(counts) = &result.counts {
        check_lengths(dataset.nnz(), [("retained counts", counts.len())])?;
        if integer.is_some() || result.summary.normalization.is_none() {
            return Err(Error::invalid(
                "retained floating-point counts do not match the expression stage",
            ));
        }
    }
    if result.summary.normalization.is_some() && integer.is_none() && result.counts.is_none() {
        return Err(Error::invalid(
            "normalized H5AD export requires retained counts",
        ));
    }

    if let Some(hvg) = &result.hvg {
        check_lengths(
            genes,
            [
                ("HVG mask", hvg.highly_variable.len()),
                ("HVG ranks", hvg.highly_variable_rank.len()),
                ("HVG means", hvg.means.len()),
                ("HVG variances", hvg.variances.len()),
                ("HVG dispersions", hvg.dispersions.len()),
            ],
        )?;
        if let Some(scores) = &hvg.zscores {
            check_lengths(genes, [("HVG dispersion scores", scores.len())])?;
        }
        if let Some(values) = &hvg.variances_norm {
            check_lengths(genes, [("HVG variance scores", values.len())])?;
        }
        if let Some(values) = &hvg.highly_variable_nbatches {
            check_lengths(genes, [("HVG batch counts", values.len())])?;
        }
        if let Some(values) = &hvg.batch_rank {
            check_lengths(genes, [("HVG batch ranks", values.len())])?;
        }
        if let Some(residuals) = &hvg.residuals {
            check_lengths(genes, [("HVG residuals", residuals.len())])?;
        }
    }
    if let Some(pca) = &result.pca {
        let components = pca.explained_variance.len();
        if cells.checked_mul(components) != Some(pca.scores.len()) {
            return Err(Error::invalid(
                "PCA scores do not match cell and component dimensions",
            ));
        }
        let mut unique_pca_genes = std::collections::HashSet::with_capacity(pca.genes.len());
        if genes.checked_mul(components).is_none()
            || pca.genes.len().checked_mul(components) != Some(pca.components.len())
            || pca
                .genes
                .iter()
                .any(|&gene| gene >= genes || !unique_pca_genes.insert(gene))
        {
            return Err(Error::invalid(
                "PCA loadings do not match their gene indices",
            ));
        }
        check_lengths(
            components,
            [("PCA variance ratios", pca.explained_variance_ratio.len())],
        )?;
    }
    Ok(())
}

fn check_lengths(
    expected: usize,
    actual: impl IntoIterator<Item = (&'static str, usize)>,
) -> Result<()> {
    for (field, length) in actual {
        if length != expected {
            return Err(Error::invalid(format!(
                "{field} length {length} does not match expected length {expected}"
            )));
        }
    }
    Ok(())
}

fn write_root_attrs(file: &hdf5::File, cells: usize, genes: usize) -> Result<()> {
    let n_obs = i64::try_from(cells).map_err(|_| Error::invalid("H5AD cell axis exceeds i64"))?;
    let n_vars = i64::try_from(genes).map_err(|_| Error::invalid("H5AD gene axis exceeds i64"))?;
    write_attr_string(file, "encoding-type", "anndata")?;
    write_attr_string(file, "encoding-version", "0.1.0")?;
    write_attr_scalar(file, "n_obs", n_obs)?;
    write_attr_scalar(file, "n_vars", n_vars)?;
    Ok(())
}

fn write_matrices(file: &hdf5::File, result: &QcResult) -> Result<()> {
    let dataset = &result.dataset;
    let normalized = result.summary.normalization.is_some();
    let exact = dataset.integer_counts();
    // Gene-by-cell CSC and cell-by-gene CSR use the same index layout.
    let m = dataset.matrix();
    let indices_i32: Vec<i32> = m
        .row_idx()
        .iter()
        .map(|&v| i32::try_from(v).map_err(|_| Error::invalid("indices exceed i32::MAX")))
        .collect::<Result<Vec<_>>>()?;
    let indptr_i64: Vec<i64> = m
        .col_ptr()
        .iter()
        .map(|&v| i64::try_from(v).map_err(|_| Error::invalid("indptr exceeds i64::MAX")))
        .collect::<Result<Vec<_>>>()?;

    let shape = [m.n_cells() as i64, m.n_genes() as i64];
    let x = file
        .create_group("X")
        .map_err(|e| Error::hdf5("X/group", e))?;
    match exact {
        Some(counts) if !normalized => write_csr(&x, shape, &indices_i32, &indptr_i64, counts)?,
        _ => write_csr(&x, shape, &indices_i32, &indptr_i64, m.values())?,
    }
    if normalized {
        let layers = file
            .create_group("layers")
            .map_err(|error| Error::hdf5("layers", error))?;
        set_encoding(&layers, "dict", "0.1.0")?;
        let group = layers
            .create_group("counts")
            .map_err(|error| Error::hdf5("layers/counts", error))?;
        if let Some(counts) = exact {
            write_csr(&group, shape, &indices_i32, &indptr_i64, counts)?;
        } else if let Some(counts) = &result.counts {
            write_csr(&group, shape, &indices_i32, &indptr_i64, counts)?;
        }
    }
    Ok(())
}

fn write_csr<T: hdf5::H5Type>(
    x: &hdf5::Group,
    shape: [i64; 2],
    indices: &[i32],
    indptr: &[i64],
    values: &[T],
) -> Result<()> {
    if values.len() != indices.len() {
        return Err(Error::invalid("CSR values and indices lengths differ"));
    }
    write_dataset(x, "data", values)?;
    // AnnData can preserve mixed index widths, but in-place SciPy kernels
    // require the row pointers and column indices to share one signed dtype.
    if i32::try_from(indices.len()).is_ok() && shape.iter().all(|&n| i32::try_from(n).is_ok()) {
        let ptr = indptr
            .iter()
            .copied()
            .map(i32::try_from)
            .collect::<std::result::Result<Vec<_>, _>>()
            .map_err(|_| Error::invalid("invalid CSR pointer"))?;
        write_dataset(x, "indices", indices)?;
        write_dataset(x, "indptr", &ptr)?;
    } else {
        write_dataset(
            x,
            "indices",
            &indices.iter().copied().map(i64::from).collect::<Vec<_>>(),
        )?;
        write_dataset(x, "indptr", indptr)?;
    }
    x.new_attr::<i64>()
        .shape([2])
        .create("shape")
        .map_err(|e| Error::hdf5("X/shape", e))?
        .write(&shape)
        .map_err(|e| Error::hdf5("X/shape:write", e))?;

    write_group_attr_string(x, "encoding-type", "csr_matrix")?;
    write_group_attr_string(x, "encoding-version", "0.1.0")?;
    Ok(())
}

fn write_obs(
    file: &hdf5::File,
    dataset: &Dataset,
    cell_qc: &CellQC,
    policy: ConflictPolicy,
    advanced: Option<&crate::qc::AdvancedReport>,
) -> Result<()> {
    let obs = file
        .create_group("obs")
        .map_err(|e| Error::hdf5("obs/group", e))?;
    write_group_attr_string(&obs, "_index", "_index")?;

    let ids: Vec<VarLenUnicode> = checked_strings(dataset.cells().iter().map(|c| c.id.as_ref()))?;
    write_string_vec(&obs, "_index", &ids)?;

    write_dataset(&obs, "n_counts", &cell_qc.n_counts)?;
    write_dataset(&obs, "n_genes", &cell_qc.n_genes)?;
    write_dataset(&obs, "pct_mt", &cell_qc.pct_mt)?;
    write_dataset(&obs, "total_counts", &cell_qc.n_counts)?;
    write_dataset(&obs, "n_genes_by_counts", &cell_qc.n_genes)?;
    let mt_percentage: Vec<_> = cell_qc
        .pct_mt
        .iter()
        .map(|fraction| fraction * 100.0)
        .collect();
    write_dataset(&obs, "pct_counts_mt", &mt_percentage)?;
    let mut names = Vec::new();
    if let Some(report) = advanced {
        for set in &report.gene_sets {
            let total = format!("total_counts_{}", set.name);
            let pct = format!("pct_counts_{}", set.name);
            write_dataset(&obs, &total, &set.final_counts)?;
            let values: Vec<_> = set.final_fractions.iter().map(|v| v * 100.0).collect();
            write_dataset(&obs, &pct, &values)?;
            names.extend([total, pct]);
        }
    }
    let mut columns = OBS_QC_COLUMNS.to_vec();
    columns.extend(names.iter().map(String::as_str));
    finish_frame(&obs, dataset.cell_metadata(), &columns, policy)
}

fn finish_frame(
    group: &hdf5::Group,
    metadata: &CellMetadata,
    generated: &[&str],
    policy: ConflictPolicy,
) -> Result<()> {
    let mut columns: Vec<String> = generated.iter().map(|name| name.to_string()).collect();
    for (source, column) in metadata.columns() {
        let mut name = source.to_owned();
        if source == "_index" || generated.contains(&source) {
            match policy {
                ConflictPolicy::Error => {
                    return Err(Error::invalid(format!(
                        "metadata column {source} conflicts with H5AD export"
                    )));
                }
                ConflictPolicy::Replace => continue,
                ConflictPolicy::Rename => {
                    name = format!("input_{source}");
                    while metadata.column(&name).is_some() || columns.contains(&name) {
                        name.insert_str(0, "input_");
                    }
                }
            }
        }
        match column {
            Column::Categorical(values) => {
                let category = group
                    .create_group(name.as_str())
                    .map_err(|e| Error::hdf5("categorical", e))?;
                set_encoding(&category, "categorical", "0.2.0")?;
                category
                    .new_attr::<bool>()
                    .create("ordered")
                    .and_then(|attr| attr.write_scalar(&values.ordered()))
                    .map_err(|e| Error::hdf5("categorical", e))?;
                write_dataset(&category, "codes", values.codes())?;
                let categories = checked_strings(values.categories().iter().map(String::as_str))?;
                write_string_vec(&category, "categories", &categories)?;
            }
            Column::NullableInteger(values, mask) => {
                write_nullable(group, &name, "nullable-integer", values, mask)?
            }
            Column::NullableUnsigned(values, mask) => {
                write_nullable(group, &name, "nullable-integer", values, mask)?
            }
            Column::NullableBoolean(values, mask) => {
                write_nullable(group, &name, "nullable-boolean", values, mask)?
            }
            Column::Numeric(values) => write_dataset(group, &name, values)?,
            Column::Integer(values) => write_dataset(group, &name, values)?,
            Column::Unsigned(values) => write_dataset(group, &name, values)?,
            Column::Boolean(values) => write_dataset(group, &name, values)?,
        }
        columns.push(name);
    }
    let names = checked_strings(columns.iter().map(String::as_str))?;
    write_group_attr_strings(group, "column-order", &names)?;
    set_encoding(group, "dataframe", "0.2.0")
}

fn write_var(
    file: &hdf5::File,
    dataset: &Dataset,
    gene_qc: &GeneQC,
    hvg: Option<&HVGResult>,
    policy: ConflictPolicy,
) -> Result<()> {
    let var = file
        .create_group("var")
        .map_err(|e| Error::hdf5("var/group", e))?;
    write_group_attr_string(&var, "_index", "_index")?;
    let genes = dataset.genes();
    write_gene_columns(&var, genes)?;
    write_dataset(&var, "n_cells_by_counts", &gene_qc.n_cells)?;
    let mut columns = vec!["gene_name", "feature_type", "mt", "n_cells_by_counts"];
    if let Some(hvg) = hvg {
        write_dataset(&var, "highly_variable", &hvg.highly_variable)?;
        if let Some(median) = &hvg.batch_rank {
            write_dataset(&var, "highly_variable_rank", median)?;
            write_dataset(&var, "kira_hvg_rank", &hvg.highly_variable_rank)?;
            columns.push("kira_hvg_rank");
        } else {
            write_dataset(&var, "highly_variable_rank", &hvg.highly_variable_rank)?;
        }
        if let Some(values) = &hvg.highly_variable_nbatches {
            write_dataset(&var, "highly_variable_nbatches", values)?;
            columns.push("highly_variable_nbatches");
        }
        if let Some(values) = &hvg.variances_norm {
            write_dataset(&var, "variances_norm", values)?;
            columns.push("variances_norm");
        }
        if let Some(values) = &hvg.residuals {
            write_dataset(
                &var,
                "kira_hvg_residual",
                &values
                    .iter()
                    .map(|&r| if r.is_finite() { r } else { f32::NAN })
                    .collect::<Vec<_>>(),
            )?;
            columns.push("kira_hvg_residual");
        }
        write_dataset(&var, "means", &hvg.means)?;
        write_dataset(&var, "variances", &hvg.variances)?;
        write_dataset(&var, "dispersions", &hvg.dispersions)?;
        columns.extend([
            "highly_variable",
            "highly_variable_rank",
            "means",
            "variances",
            "dispersions",
        ]);
        if let Some(scores) = &hvg.zscores {
            write_dataset(&var, "dispersions_norm", scores)?;
            columns.push("dispersions_norm");
        }
    }
    finish_frame(&var, dataset.feature_metadata(), &columns, policy)
}

fn write_gene_columns(var: &hdf5::Group, genes: &[Gene]) -> Result<()> {
    let ids = checked_strings(genes.iter().map(|gene| gene.id.as_ref()))?;
    let names = checked_strings(genes.iter().map(|gene| gene.name.as_ref()))?;
    let kinds = checked_strings(genes.iter().map(|gene| gene.feature_type()))?;
    write_string_vec(var, "_index", &ids)?;
    write_string_vec(var, "gene_name", &names)?;
    write_string_vec(var, "feature_type", &kinds)?;
    let mito: Vec<_> = genes.iter().map(|gene| gene.is_mito).collect();
    write_dataset(var, "mt", &mito)
}

fn write_pca(
    file: &hdf5::File,
    dataset: &Dataset,
    pca: &PCAResult,
    config: Option<&crate::analysis::Config>,
) -> Result<()> {
    let k = pca.explained_variance.len();
    let obsm = file
        .create_group("obsm")
        .map_err(|error| Error::hdf5("obsm", error))?;
    set_encoding(&obsm, "dict", "0.1.0")?;
    write_matrix(&obsm, "X_pca", (dataset.n_cells(), k), &pca.scores)?;

    let n_genes = dataset.n_genes();
    let mut loadings = vec![0.0; n_genes * k];
    for (selected, &gene) in pca.genes.iter().enumerate() {
        for component in 0..k {
            loadings[gene * k + component] = pca.components[component * pca.genes.len() + selected];
        }
    }
    let varm = file
        .create_group("varm")
        .map_err(|error| Error::hdf5("varm", error))?;
    set_encoding(&varm, "dict", "0.1.0")?;
    write_matrix(&varm, "PCs", (n_genes, k), &loadings)?;

    let info = file
        .create_group("uns/pca")
        .map_err(|error| Error::hdf5("uns/pca", error))?;
    set_encoding(&info, "dict", "0.1.0")?;
    write_dataset(&info, "variance", &pca.explained_variance)?;
    write_dataset(&info, "variance_ratio", &pca.explained_variance_ratio)?;
    let params = info
        .create_group("params")
        .map_err(|error| Error::hdf5("uns/pca/params", error))?;
    set_encoding(&params, "dict", "0.1.0")?;
    write_dataset_scalar(
        &params,
        "zero_center",
        config.is_none_or(|c| c.scaling.center),
    )?;
    write_dataset_scalar(
        &params,
        "use_highly_variable",
        config.is_none_or(|c| !c.all_genes && c.feature_ids.is_empty()),
    )?;
    if let Some(c) = config {
        write_dataset_scalar(&params, "scale", c.scaling.scale)?;
        write_dataset_scalar(&params, "exact", c.exact_pca)?;
        write_dataset_scalar(&params, "seed", c.seed)?;
        write_dataset_scalar(&params, "weight_scores", c.weight_scores)?;
        if let Some(clip) = c.scaling.clip_max {
            write_dataset_scalar(&params, "clip_max", clip)?;
        }
    }
    Ok(())
}

fn write_matrix(
    group: &hdf5::Group,
    name: &str,
    shape: (usize, usize),
    values: &[f32],
) -> Result<()> {
    let view = ndarray::ArrayView2::from_shape(shape, values)
        .map_err(|error| Error::hdf5("matrix:reshape", error))?;
    let data = group
        .new_dataset::<f32>()
        .shape(shape)
        .create(name)
        .map_err(|error| Error::hdf5("matrix:create", error))?;
    data.write(view)
        .map_err(|error| Error::hdf5("matrix:write", error))?;
    set_encoding(&data, "array", "0.2.0")
}

fn write_uns(file: &hdf5::File, summary: &QcSummary, dataset: &Dataset) -> Result<()> {
    let uns = file
        .create_group("uns")
        .map_err(|e| Error::hdf5("uns/group", e))?;
    set_encoding(&uns, "dict", "0.1.0")?;
    let ks = uns
        .create_group("kira_scg")
        .map_err(|e| Error::hdf5("uns/kira_scg", e))?;
    set_encoding(&ks, "dict", "0.1.0")?;

    write_expression_scale(&ks, dataset.expression().scale)?;
    write_dataset_scalar(&ks, "feature_index_is_id", true)?;
    if let Some(input) = &summary.input_expression {
        write_string_dataset_scalar(
            &ks,
            "input_expression",
            &serde_json::to_string(input).map_err(|e| Error::invalid(e.to_string()))?,
        )?;
    }
    write_string_dataset_scalar(&ks, "tool_version", summary.tool_version)?;
    write_dataset_scalar(&ks, "threads", summary.threads as u64)?;
    let qc = ks
        .create_group("qc")
        .map_err(|e| Error::hdf5("uns/kira_scg/qc", e))?;
    set_encoding(&qc, "dict", "0.1.0")?;
    write_dataset_scalar(
        &qc,
        "min_genes_per_cell",
        summary.thresholds.min_genes_per_cell,
    )?;
    write_dataset_scalar(&qc, "max_pct_mt", summary.thresholds.max_pct_mt)?;
    write_dataset_scalar(
        &qc,
        "min_cells_per_gene",
        summary.thresholds.min_cells_per_gene,
    )?;

    write_string_dataset_scalar(&qc, "filter_order", summary.filter_order.name())?;
    write_dataset_scalar(
        &qc,
        "excluded_non_rna_features",
        summary.excluded_non_rna_features as u64,
    )?;
    write_string_dataset_scalar(
        &qc,
        "mitochondrial_annotation",
        &summary.mitochondrial_annotation,
    )?;

    if let Some(norm) = &summary.normalization {
        let g = ks
            .create_group("normalization")
            .map_err(|e| Error::hdf5("uns/normalization", e))?;
        set_encoding(&g, "dict", "0.1.0")?;
        write_string_dataset_scalar(&g, "method", &norm.method)?;
        write_dataset_scalar(&g, "scale_factor", norm.scale_factor)?;
    }

    if let Some(hvg) = &summary.hvg {
        let standard = uns
            .create_group("hvg")
            .map_err(|e| Error::hdf5("uns/hvg", e))?;
        set_encoding(&standard, "dict", "0.1.0")?;
        let flavor = match hvg.mode.as_str() {
            "seurat-v3" => "seurat_v3",
            "scanpy-seurat" => "seurat",
            mode => mode,
        };
        write_string_dataset_scalar(&standard, "flavor", flavor)?;
        if let Some(key) = &summary.batch_key {
            write_string_dataset_scalar(&standard, "batch_key", key)?;
        }
        let g = ks
            .create_group("hvg")
            .map_err(|e| Error::hdf5("uns/hvg", e))?;
        set_encoding(&g, "dict", "0.1.0")?;
        write_string_dataset_scalar(&g, "mode", &hvg.mode)?;
        write_dataset_scalar(&g, "top_n", hvg.top_n as u64)?;
        write_dataset_scalar(&g, "bins", hvg.bins as u64)?;
        write_dataset_scalar(&g, "n_selected", hvg.n_selected as u64)?;
    }

    if let Some(pca) = &summary.pca {
        let g = ks
            .create_group("pca")
            .map_err(|e| Error::hdf5("uns/pca", e))?;
        set_encoding(&g, "dict", "0.1.0")?;
        write_dataset_scalar(&g, "components", pca.components as u64)?;
        write_dataset_scalar(&g, "actual_components", pca.actual_components as u64)?;
        write_dataset_scalar(&g, "oversample", pca.oversample as u64)?;
        write_dataset_scalar(&g, "power_iters", pca.power_iters as u64)?;
    }

    Ok(())
}

// ---------- helpers ----------

fn write_nullable<T: hdf5::H5Type>(
    group: &hdf5::Group,
    name: &str,
    encoding: &str,
    values: &[T],
    mask: &[bool],
) -> Result<()> {
    let column = group
        .create_group(name)
        .map_err(|e| Error::hdf5("nullable column", e))?;
    set_encoding(&column, encoding, "0.1.0")?;
    write_dataset(&column, "values", values)?;
    write_dataset(&column, "mask", mask)
}

fn write_dataset<T: hdf5::H5Type>(group: &hdf5::Group, name: &str, values: &[T]) -> Result<()> {
    let ds = group
        .new_dataset::<T>()
        .shape(values.len())
        .create(name)
        .map_err(|e| Error::hdf5("dataset:create", e))?;
    ds.write(values)
        .map_err(|e| Error::hdf5("dataset:write", e))?;
    set_encoding(&ds, "array", "0.2.0")
}

fn write_dataset_scalar<T: hdf5::H5Type>(group: &hdf5::Group, name: &str, value: T) -> Result<()> {
    let ds = group
        .new_dataset::<T>()
        .shape(())
        .create(name)
        .map_err(|e| Error::hdf5("dataset_scalar:create", e))?;
    ds.write_scalar(&value)
        .map_err(|e| Error::hdf5("dataset_scalar:write", e))?;
    set_encoding(&ds, "numeric-scalar", "0.2.0")
}

fn write_string_dataset_scalar(group: &hdf5::Group, name: &str, value: &str) -> Result<()> {
    let v = checked_string(value)?;
    let ds = group
        .new_dataset::<VarLenUnicode>()
        .shape(())
        .create(name)
        .map_err(|e| Error::hdf5("str_scalar:create", e))?;
    ds.write_scalar(&v)
        .map_err(|e| Error::hdf5("str_scalar:write", e))?;
    set_encoding(&ds, "string", "0.2.0")
}

fn write_string_vec(group: &hdf5::Group, name: &str, values: &[VarLenUnicode]) -> Result<()> {
    let ds = group
        .new_dataset::<VarLenUnicode>()
        .shape([values.len()])
        .create(name)
        .map_err(|e| Error::hdf5("str_vec:create", e))?;
    ds.write(values)
        .map_err(|e| Error::hdf5("str_vec:write", e))?;
    set_encoding(&ds, "string-array", "0.2.0")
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

fn set_encoding(group: &hdf5::Location, enc_type: &str, enc_ver: &str) -> Result<()> {
    write_group_attr_string(group, "encoding-type", enc_type)?;
    write_group_attr_string(group, "encoding-version", enc_ver)?;
    Ok(())
}

fn write_group_attr_string(group: &hdf5::Location, name: &str, value: &str) -> Result<()> {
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

fn metric_name(metric: crate::neighbors::Metric) -> &'static str {
    use crate::neighbors::Metric;
    match metric {
        Metric::Euclidean => "euclidean",
        Metric::SquaredEuclidean => "squared-euclidean",
        Metric::Manhattan => "manhattan",
        Metric::Cosine => "cosine",
    }
}

/// Extend the validated expression export in the same atomic transaction.
pub fn export_analysis(path: &Path, r: &crate::analysis::AnalysisResult) -> Result<()> {
    let n = r.qc.dataset.n_cells();
    let n32 = i32::try_from(n).map_err(|_| Error::invalid("graph export exceeds i32"))?;
    if r.neighbors.n_nodes() != n
        || r.snn.n_nodes() != n
        || r.umap.as_ref().is_some_and(|u| u.graph.n_nodes() != n)
    {
        return Err(Error::invalid("graph and dataset cell axes differ"));
    }
    write_atomic(path, |temp| {
        export_projection(temp, &r.qc, &r.config, ConflictPolicy::Rename)?;
        let file = hdf5::File::open_rw(temp).map_err(|e| Error::hdf5("analysis", e))?;
        let group = |name: &str| {
            file.group(name)
                .map_err(|e| Error::hdf5("analysis group", e))
        };
        let create = |name: &str| {
            file.create_group(name)
                .map_err(|e| Error::hdf5("analysis group", e))
        };
        let dict = |name: &str| -> Result<hdf5::Group> {
            let g = create(name)?;
            set_encoding(&g, "dict", "0.1.0")?;
            Ok(g)
        };
        dict("obsp")?;
        let shape = [i64::from(n32); 2];
        let indices = |v: &[u32]| v.iter().map(|&i| i as i32).collect::<Vec<_>>();
        let weighted = |name: &str, g: &crate::graph::WeightedGraph| {
            write_csr(
                &create(name)?,
                shape,
                &indices(g.indices()),
                &g.offsets().iter().map(|&i| i as i64).collect::<Vec<_>>(),
                g.weights(),
            )
        };
        weighted("obsp/snn", &r.snn)?;
        let knn = &r.neighbors;
        let ptr = (0..=n).map(|i| (i * knn.k()) as i64).collect::<Vec<_>>();
        write_csr(
            &create("obsp/distances")?,
            shape,
            &indices(knn.indices()),
            &ptr,
            knn.distances(),
        )?;
        let info = dict("uns/neighbors")?;
        write_string_dataset_scalar(&info, "distances_key", "distances")?;
        let params = dict("uns/neighbors/params")?;
        write_dataset_scalar(&params, "n_neighbors", knn.k() as i64)?;
        write_string_dataset_scalar(&params, "metric", metric_name(knn.metric()))?;
        write_string_dataset_scalar(
            &params,
            "method",
            &format!("{:?}", knn.method()).to_lowercase(),
        )?;
        let obsm = group("obsm")?;
        let embed = |name: &str, e: &crate::embedding::EmbeddingResult| {
            if e.n_cells != n {
                return Err(Error::invalid("unaligned embedding"));
            }
            write_matrix(&obsm, name, (n, e.n_components), &e.coordinates)
        };
        if let Some(u) = &r.umap {
            weighted("obsp/connectivities", &u.graph)?;
            write_string_dataset_scalar(&info, "connectivities_key", "connectivities")?;
            embed("X_umap", &u.embedding)?;
            let meta = dict("uns/umap")?;
            write_dataset(&meta, "rho", &u.rho)?;
            write_dataset(&meta, "sigma", &u.sigma)?;
            if let Some(c) = &r.config.umap {
                let params = dict("uns/umap/params")?;
                write_dataset_scalar(&params, "n_neighbors", c.n_neighbors as i64)?;
                write_dataset_scalar(&params, "min_dist", c.min_dist)?;
                write_dataset_scalar(&params, "spread", c.spread)?;
                write_string_dataset_scalar(&params, "metric", metric_name(r.config.umap_metric))?;
            }
        }
        if let Some(t) = &r.tsne {
            embed("X_tsne", t)?;
        }
        let provenance = group("uns/kira_scg")?;
        write_dataset_scalar(&provenance, "analysis_version", 1i32)?;
        write_string_dataset_scalar(
            &provenance,
            "analysis_config",
            &serde_json::to_string(&r.config).map_err(|e| Error::invalid(e.to_string()))?,
        )?;
        write_string_dataset_scalar(&provenance, "diagnostics", &r.diagnostics.to_string())?;
        for (key, value) in [
            ("zero_center", r.config.scaling.center),
            (
                "use_highly_variable",
                !r.config.all_genes && r.config.feature_ids.is_empty(),
            ),
        ] {
            file.dataset(&format!("uns/pca/params/{key}"))
                .and_then(|d| d.write_scalar(&value))
                .map_err(|e| Error::hdf5("pca params", e))?;
        }
        file.flush().map_err(|e| Error::hdf5("analysis flush", e))
    })
}
