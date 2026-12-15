//! Read persisted analysis matrices on validated cell and feature axes.

use std::path::Path;

use hdf5::{
    Dataset as H5Dataset, File, Group, H5Type, Location,
    types::{TypeDescriptor, VarLenAscii, VarLenUnicode},
};

use crate::{
    Error, Result,
    graph::WeightedGraph,
    neighbors::{KnnGraph, Metric},
    types::Dataset,
};

#[derive(Clone, Copy, Debug)]
pub struct ReadOptions {
    /// Override the distance metric if the file omits or uses a custom metric name.
    pub metric: Option<Metric>,
    /// Maximum bytes of analysis arrays and their numeric loading workspace.
    pub memory_budget_bytes: usize,
}

impl Default for ReadOptions {
    fn default() -> Self {
        Self {
            metric: None,
            memory_budget_bytes: 512 * 1024 * 1024,
        }
    }
}

#[derive(Debug)]
pub struct DenseArray {
    pub n_rows: usize,
    pub n_columns: usize,
    /// Row-major storage.
    pub values: Vec<f32>,
}

pub struct AnalysisArrays {
    pub pca: Option<DenseArray>,
    pub loadings: Option<DenseArray>,
    pub variance: Option<Vec<f32>>,
    pub variance_ratio: Option<Vec<f32>>,
    pub neighbors: Option<KnnGraph>,
    pub snn: Option<WeightedGraph>,
    pub connectivities: Option<WeightedGraph>,
    pub umap: Option<DenseArray>,
    pub tsne: Option<DenseArray>,
}

/// Load analysis matrices while checking every persisted barcode and feature ID.
///
/// The supplied dataset can be loaded from this file with the regular AnnData
/// loader, choosing X or an integer count layer as needed. Distances require a
/// fixed neighbor count per row. Weighted graphs use square CSR storage.
pub fn read_analysis(path: &Path, axes: &Dataset, options: &ReadOptions) -> Result<AnalysisArrays> {
    let file = File::open(path).map_err(hdf_error)?;
    encoding(&file, "anndata", "0.1.0")?;
    validate_index(
        &file.group("obs").map_err(hdf_error)?,
        axes.cells().iter().map(|c| c.id.as_ref()),
    )?;
    validate_index(
        &file.group("var").map_err(hdf_error)?,
        axes.genes().iter().map(|g| g.id.as_ref()),
    )?;
    let mut bytes = Budget(options.memory_budget_bytes);
    let cells = axes.n_cells();
    let features = axes.n_genes();

    let pca = read_dense(&file, "obsm", "X_pca", cells, &mut bytes)?;
    let loadings = read_dense(&file, "varm", "PCs", features, &mut bytes)?;
    let variance = read_variance(&file, "variance", pca.as_ref(), &mut bytes)?;
    let variance_ratio = read_variance(&file, "variance_ratio", pca.as_ref(), &mut bytes)?;
    if let (Some(pca), Some(loadings)) = (&pca, &loadings)
        && pca.n_columns != loadings.n_columns
    {
        return Err(Error::invalid(
            "H5AD PCA loadings and scores have different component counts",
        ));
    }

    let neighbors = if let Some(group) = optional_group(&file, "obsp/distances")? {
        let metric = match options.metric {
            Some(metric) => metric,
            None => read_metric(&file)?,
        };
        let Csr {
            offsets,
            mut indices,
            mut values,
        } = read_csr::<f64>(&group, cells, &mut bytes)?;
        let k = offsets.get(1).copied().unwrap_or(0) as usize;
        if offsets.windows(2).any(|pair| pair[1] - pair[0] != k as u64) {
            return Err(Error::invalid(
                "H5AD distance graph has variable row lengths",
            ));
        }
        if values
            .iter()
            .any(|value| !value.is_finite() || *value < 0.0)
        {
            return Err(Error::invalid(
                "H5AD distances must be finite and nonnegative",
            ));
        }
        // AnnData may canonicalize CSR into increasing column order. Recover
        // ranked distances while preserving already ranked native output.
        if k > 0 {
            bytes.check(k, size_of::<(u32, f64)>())?;
            let mut ranked = Vec::with_capacity(k);
            for (row, (indices, values)) in
                indices.chunks_mut(k).zip(values.chunks_mut(k)).enumerate()
            {
                if values.is_sorted() {
                    continue;
                }
                ranked.clear();
                ranked.extend(indices.iter().copied().zip(values.iter().copied()));
                ranked.sort_unstable_by(|a, b| {
                    a.1.total_cmp(&b.1)
                        .then((a.0 as usize != row).cmp(&(b.0 as usize != row)))
                        .then(a.0.cmp(&b.0))
                });
                for (index, (neighbor, value)) in ranked.iter().enumerate() {
                    indices[index] = *neighbor;
                    values[index] = *value;
                }
            }
        }
        bytes.check(cells, size_of::<usize>())?;
        Some(KnnGraph::new(cells, k, indices, values, metric)?)
    } else {
        None
    };
    let snn = read_weighted(&file, "snn", cells, &mut bytes)?;
    let connectivities = read_weighted(&file, "connectivities", cells, &mut bytes)?;
    let umap = read_dense(&file, "obsm", "X_umap", cells, &mut bytes)?;
    let tsne = read_dense(&file, "obsm", "X_tsne", cells, &mut bytes)?;
    Ok(AnalysisArrays {
        pca,
        loadings,
        variance,
        variance_ratio,
        neighbors,
        snn,
        connectivities,
        umap,
        tsne,
    })
}

fn read_metric(file: &File) -> Result<Metric> {
    let group = optional_group(file, "uns/neighbors/params")?
        .filter(|group| group.link_exists("metric"))
        .ok_or_else(|| {
            Error::invalid(
                "H5AD distance graph needs uns/neighbors/params/metric or a metric override",
            )
        })?;
    let data = group.dataset("metric").map_err(hdf_error)?;
    encoding(&data, "string", "0.2.0")?;
    let metric = match dtype(&data)? {
        TypeDescriptor::VarLenUnicode => checked_text(
            data.read_scalar::<VarLenUnicode>()
                .map_err(hdf_error)?
                .as_bytes(),
        )?,
        TypeDescriptor::VarLenAscii => checked_text(
            data.read_scalar::<VarLenAscii>()
                .map_err(hdf_error)?
                .as_bytes(),
        )?,
        _ => {
            return Err(Error::invalid(
                "H5AD neighbor metric must be a variable-length string",
            ));
        }
    };
    match metric.as_str() {
        "euclidean" => Ok(Metric::Euclidean),
        "squared-euclidean" | "sqeuclidean" => Ok(Metric::SquaredEuclidean),
        "cosine" => Ok(Metric::Cosine),
        "manhattan" | "cityblock" => Ok(Metric::Manhattan),
        _ => Err(Error::invalid(format!(
            "unsupported H5AD distance metric {metric}; supply a metric override"
        ))),
    }
}

fn validate_index<'a>(
    table: &Group,
    mut expected: impl ExactSizeIterator<Item = &'a str>,
) -> Result<()> {
    encoding(table, "dataframe", "0.2.0")?;
    let index = text_attr(table, "_index")?;
    if index.is_empty() || index.contains('/') || matches!(index.as_str(), "." | "..") {
        return Err(Error::invalid(format!(
            "invalid index dataset name for H5AD {}",
            table.name()
        )));
    }
    let data = table.dataset(&index).map_err(hdf_error)?;
    encoding(&data, "string-array", "0.2.0")?;
    let n = expected.len();
    if data.shape() != [n] {
        return Err(Error::invalid(format!(
            "H5AD {} axis length does not match the supplied dataset",
            table.name()
        )));
    }
    let kind = dtype(&data)?;
    for start in (0..n).step_by(1024) {
        let range = start..n.min(start + 1024);
        match kind {
            TypeDescriptor::VarLenUnicode => {
                let values = data
                    .read_slice_1d::<VarLenUnicode, _>(range)
                    .map_err(hdf_error)?;
                for (index, value) in values.iter().enumerate() {
                    validate_id(table, expected.next(), value.as_bytes(), start + index)?;
                }
            }
            TypeDescriptor::VarLenAscii => {
                let values = data
                    .read_slice_1d::<VarLenAscii, _>(range)
                    .map_err(hdf_error)?;
                for (index, value) in values.iter().enumerate() {
                    validate_id(table, expected.next(), value.as_bytes(), start + index)?;
                }
            }
            _ => {
                return Err(Error::invalid(
                    "H5AD axis IDs require variable-length strings",
                ));
            }
        }
    }
    Ok(())
}

fn validate_id(table: &Group, expected: Option<&str>, actual: &[u8], index: usize) -> Result<()> {
    if expected.is_none_or(|name| name.as_bytes() != actual) {
        return Err(Error::invalid(format!(
            "H5AD {} axis order or ID differs at position {index}",
            table.name()
        )));
    }
    Ok(())
}

fn read_dense(
    file: &File,
    parent: &str,
    name: &str,
    rows: usize,
    budget: &mut Budget,
) -> Result<Option<DenseArray>> {
    let Some(group) = optional_group(file, parent)?.filter(|group| group.link_exists(name)) else {
        return Ok(None);
    };
    let data = group.dataset(name).map_err(hdf_error)?;
    encoding(&data, "array", "0.2.0")?;
    let shape = data.shape();
    let [height, columns] = shape.as_slice() else {
        return Err(Error::invalid(format!(
            "H5AD {parent}/{name} must be a two-dimensional array"
        )));
    };
    if *height != rows || *columns == 0 {
        return Err(Error::invalid(format!(
            "H5AD {parent}/{name} has mismatched dimensions"
        )));
    }
    budget.reserve(checked_size(rows, *columns)?, size_of::<f32>())?;
    let values = numeric::<f32>(&data)?;
    if values.iter().any(|value| !value.is_finite()) {
        return Err(Error::invalid(format!(
            "H5AD {parent}/{name} contains nonfinite values"
        )));
    }
    Ok(Some(DenseArray {
        n_rows: rows,
        n_columns: *columns,
        values,
    }))
}

fn read_variance(
    file: &File,
    name: &str,
    pca: Option<&DenseArray>,
    budget: &mut Budget,
) -> Result<Option<Vec<f32>>> {
    let Some(group) = optional_group(file, "uns/pca")?.filter(|group| group.link_exists(name))
    else {
        return Ok(None);
    };
    let data = group.dataset(name).map_err(hdf_error)?;
    encoding(&data, "array", "0.2.0")?;
    let count = vector_len(&data)?;
    if pca.is_none_or(|pca| count != pca.n_columns) {
        return Err(Error::invalid(
            "H5AD PCA variance length differs from the score width",
        ));
    }
    budget.reserve(count, size_of::<f32>())?;
    let values = numeric::<f32>(&data)?;
    if values
        .iter()
        .any(|value| !value.is_finite() || *value < 0.0)
    {
        return Err(Error::invalid(
            "H5AD PCA variances must be finite nonnegative values",
        ));
    }
    Ok(Some(values))
}

fn read_weighted(
    file: &File,
    name: &str,
    nodes: usize,
    budget: &mut Budget,
) -> Result<Option<WeightedGraph>> {
    let Some(group) = optional_group(file, &format!("obsp/{name}"))? else {
        return Ok(None);
    };
    let Csr {
        offsets,
        indices,
        values,
    } = read_csr::<f32>(&group, nodes, budget)?;
    Ok(Some(WeightedGraph::new(offsets, indices, values)?))
}

struct Csr<T> {
    offsets: Vec<u64>,
    indices: Vec<u32>,
    values: Vec<T>,
}

fn read_csr<T: H5Type>(group: &Group, nodes: usize, budget: &mut Budget) -> Result<Csr<T>> {
    encoding(group, "csr_matrix", "0.1.0")?;
    let shape = group.attr("shape").map_err(hdf_error)?;
    if shape.shape() != [2] {
        return Err(Error::invalid("H5AD graph shape must contain two axes"));
    }
    let shape = shape.read_raw::<i64>().map_err(hdf_error)?;
    if shape != [nodes as i64, nodes as i64] {
        return Err(Error::invalid(
            "H5AD graph axes differ from the dataset barcodes",
        ));
    }
    let index = group.dataset("indices").map_err(hdf_error)?;
    let pointer = group.dataset("indptr").map_err(hdf_error)?;
    let data = group.dataset("data").map_err(hdf_error)?;
    let entries = vector_len(&data)?;
    let pointers = vector_len(&pointer)?;
    if vector_len(&index)? != entries || pointers.checked_sub(1) != Some(nodes) {
        return Err(Error::invalid("invalid H5AD graph CSR dimensions"));
    }
    budget.reserve(entries, size_of::<T>() + size_of::<u32>())?;
    budget.reserve(pointers, size_of::<u64>())?;
    budget.check(entries.max(pointers), size_of::<i64>())?;

    let offsets = signed_integers(&pointer)?
        .into_iter()
        .map(u64::try_from)
        .collect::<std::result::Result<Vec<_>, _>>()
        .map_err(|_| Error::invalid("negative H5AD graph offset"))?;
    if offsets.first() != Some(&0)
        || offsets.last() != Some(&(entries as u64))
        || !offsets.is_sorted()
    {
        return Err(Error::invalid("invalid H5AD graph CSR offsets"));
    }
    let indices = signed_integers(&index)?
        .into_iter()
        .map(|node| {
            u32::try_from(node)
                .ok()
                .filter(|&node| (node as usize) < nodes)
                .ok_or_else(|| Error::invalid("H5AD graph column index is out of bounds"))
        })
        .collect::<Result<Vec<_>>>()?;
    let values = numeric::<T>(&data)?;
    Ok(Csr {
        offsets,
        indices,
        values,
    })
}

struct Budget(usize);

impl Budget {
    fn check(&self, count: usize, width: usize) -> Result<usize> {
        let bytes = checked_size(count, width)?;
        if bytes > self.0 {
            return Err(Error::invalid(
                "H5AD analysis arrays exceed the readback memory budget",
            ));
        }
        Ok(bytes)
    }

    fn reserve(&mut self, count: usize, width: usize) -> Result<()> {
        self.0 -= self.check(count, width)?;
        Ok(())
    }
}

fn checked_size(count: usize, width: usize) -> Result<usize> {
    count
        .checked_mul(width)
        .filter(|&size| size <= isize::MAX as usize)
        .ok_or_else(|| Error::invalid("H5AD analysis array dimensions overflow"))
}

fn vector_len(data: &H5Dataset) -> Result<usize> {
    let shape = data.shape();
    if let [length] = shape.as_slice() {
        Ok(*length)
    } else {
        Err(Error::invalid(format!(
            "H5AD {} must be one-dimensional",
            data.name()
        )))
    }
}

fn optional_group(file: &File, path: &str) -> Result<Option<Group>> {
    let mut group = file.group("/").map_err(hdf_error)?;
    for part in path.split('/') {
        if !group.link_exists(part) {
            return Ok(None);
        }
        group = group.group(part).map_err(hdf_error)?;
    }
    Ok(Some(group))
}

fn encoding(location: &Location, kind: &str, version: &str) -> Result<()> {
    if text_attr(location, "encoding-type")? != kind
        || text_attr(location, "encoding-version")? != version
    {
        return Err(Error::invalid(format!(
            "H5AD {} requires {kind} encoding version {version}",
            location.name()
        )));
    }
    Ok(())
}

fn text_attr(location: &Location, name: &str) -> Result<String> {
    let attr = location.attr(name).map_err(hdf_error)?;
    match attr
        .dtype()
        .and_then(|dtype| dtype.to_descriptor())
        .map_err(hdf_error)?
    {
        TypeDescriptor::VarLenUnicode => checked_text(
            attr.read_scalar::<VarLenUnicode>()
                .map_err(hdf_error)?
                .as_bytes(),
        ),
        TypeDescriptor::VarLenAscii => checked_text(
            attr.read_scalar::<VarLenAscii>()
                .map_err(hdf_error)?
                .as_bytes(),
        ),
        _ => Err(Error::invalid(format!(
            "H5AD {} attribute {name} must be variable-length text",
            location.name()
        ))),
    }
}

fn checked_text(bytes: &[u8]) -> Result<String> {
    std::str::from_utf8(bytes)
        .map(str::to_owned)
        .map_err(|error| Error::hdf5("analysis text UTF-8", error))
}

fn dtype(data: &H5Dataset) -> Result<TypeDescriptor> {
    data.dtype()
        .and_then(|dtype| dtype.to_descriptor())
        .map_err(hdf_error)
}

fn signed_integers(data: &H5Dataset) -> Result<Vec<i64>> {
    if !matches!(dtype(data)?, TypeDescriptor::Integer(_)) {
        return Err(Error::invalid(format!(
            "H5AD {} must contain signed integers",
            data.name()
        )));
    }
    data.read_raw().map_err(hdf_error)
}

fn numeric<T: H5Type>(data: &H5Dataset) -> Result<Vec<T>> {
    if !matches!(dtype(data)?, TypeDescriptor::Float(_)) {
        return Err(Error::invalid(format!(
            "H5AD {} must contain floating-point numbers",
            data.name()
        )));
    }
    data.read_raw().map_err(hdf_error)
}

fn hdf_error(error: hdf5::Error) -> Error {
    Error::hdf5("analysis readback", error)
}

#[cfg(test)]
mod tests {
    use std::{
        fs,
        path::{Path, PathBuf},
        time::{SystemTime, UNIX_EPOCH},
    };

    use crate::{
        analysis::{self, Config},
        embedding::{tsne::TsneConfig, umap::UmapConfig},
        input::{self, InputOptions},
    };

    use super::*;

    struct TempDir(PathBuf);

    impl Drop for TempDir {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }

    #[test]
    fn native_analysis_round_trip_checks_axes_graphs_and_embeddings() {
        let path = std::env::temp_dir().join(format!(
            "kira-analysis-readback-{}-{}",
            std::process::id(),
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .unwrap()
                .as_nanos(),
        ));
        fs::create_dir(&path).unwrap();
        let temp = TempDir(path);
        let path = temp.0.join("analysis.h5ad");
        let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/clean_10x");
        let counts = input::load(&fixture).unwrap().dataset;
        let mut config = Config::default();
        config.filter.initial_min_cells = 1;
        config.filter.initial_min_genes = 1;
        config.filter.min_genes = 1;
        config.filter.max_mt = 1.0;
        config.filter.strict_mt = false;
        config.hvg_top = 4;
        config.components = 2;
        config.neighbors.dimensions = vec![0, 1];
        config.neighbors.k = 2;
        config.umap = Some(UmapConfig {
            n_neighbors: 3,
            n_epochs: 16,
            ..Default::default()
        });
        config.tsne = Some(TsneConfig {
            perplexity: 2.0,
            iterations: 20,
            exaggeration_iters: 5,
            learning_rate: 10.0,
            ..Default::default()
        });
        config.markers = false;
        let result = analysis::run(counts, config).unwrap();
        super::super::export_analysis(&path, &result).unwrap();

        let dataset = input::load(&path).unwrap().dataset;
        let counts = input::load_with_options(
            &path,
            InputOptions {
                layer: Some("counts"),
                ..Default::default()
            },
        )
        .unwrap()
        .dataset;
        assert_eq!(counts.integer_counts(), result.qc.dataset.integer_counts());
        assert!(dataset.cell_metadata().column("louvain").is_some());
        let observed = read_analysis(&path, &dataset, &ReadOptions::default()).unwrap();

        let pca = result.qc.pca.unwrap();
        assert_eq!(observed.pca.unwrap().values, pca.scores);
        assert_eq!(observed.variance.unwrap(), pca.explained_variance);
        assert_eq!(
            observed.variance_ratio.unwrap(),
            pca.explained_variance_ratio
        );
        let loadings = observed.loadings.unwrap();
        for (slot, &feature) in pca.genes.iter().enumerate() {
            for pc in 0..loadings.n_columns {
                assert_eq!(
                    loadings.values[feature * loadings.n_columns + pc],
                    pca.components[pc * pca.genes.len() + slot]
                );
            }
        }
        assert_eq!(
            observed.neighbors.as_ref().unwrap().distances(),
            result.neighbors.distances()
        );
        assert_eq!(
            observed.neighbors.unwrap().indices(),
            result.neighbors.indices()
        );
        assert_eq!(
            observed.snn.as_ref().unwrap().weights(),
            result.snn.weights()
        );
        assert_eq!(observed.snn.unwrap().indices(), result.snn.indices());
        let umap = result.umap.unwrap();
        assert_eq!(
            observed.connectivities.unwrap().weights(),
            umap.graph.weights()
        );
        assert_eq!(observed.umap.unwrap().values, umap.embedding.coordinates);
        assert_eq!(
            observed.tsne.unwrap().values,
            result.tsne.unwrap().coordinates
        );

        let mut cells = dataset.cells().to_vec();
        cells.swap(0, 1);
        let wrong_order =
            Dataset::new(dataset.matrix().clone(), dataset.genes().to_vec(), cells).unwrap();
        let error = read_analysis(&path, &wrong_order, &ReadOptions::default())
            .err()
            .unwrap();
        assert!(error.to_string().contains("axis order"));
        let error = read_analysis(
            &path,
            &dataset,
            &ReadOptions {
                memory_budget_bytes: 1,
                ..Default::default()
            },
        )
        .err()
        .unwrap();
        assert!(error.to_string().contains("memory budget"));
    }
}
