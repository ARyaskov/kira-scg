use std::collections::HashSet;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::{Path, PathBuf};

use flate2::read::GzDecoder;
use kira_scio::{SoaCscMatrix, discover};
use serde::{Serialize, Serializer};

use crate::types::{
    Cell, CscBuffers, Dataset, ExpressionProvenance, ExpressionScale, Gene, RNA_FEATURE_TYPE,
    canonical_column, is_mitochondrial, sum_integer_counts, sum_real_counts,
};
use crate::{Error, Result};

#[cfg(feature = "hdf5-io")]
mod anndata;
#[cfg(feature = "hdf5-io")]
mod cell_ranger;
#[cfg(feature = "hdf5-io")]
mod hdf5_sparse;
#[cfg(feature = "hdf5-io")]
mod hdf5_strings;

pub struct DatasetAndSummary {
    pub dataset: Dataset,
    pub summary: Summary,
}

#[derive(Debug, Serialize)]
pub struct Summary {
    pub input_dir: String,
    pub input_format: &'static str,
    pub files: SummaryFiles,
    pub n_genes: usize,
    pub n_cells: usize,
    pub nnz: usize,
    pub non_rna_features: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub matrix_market: Option<MatrixMarketSummary>,
    pub duplicates_handling: &'static str,
    pub col_sorted: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub expression: Option<ExpressionProvenance>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub exact_integer_expression: Option<bool>,
}

#[derive(Debug, Serialize)]
pub struct SummaryFiles {
    #[serde(serialize_with = "serialize_path")]
    pub matrix: PathBuf,
    #[serde(
        skip_serializing_if = "Option::is_none",
        serialize_with = "serialize_optional_path"
    )]
    pub features: Option<PathBuf>,
    #[serde(
        skip_serializing_if = "Option::is_none",
        serialize_with = "serialize_optional_path"
    )]
    pub barcodes: Option<PathBuf>,
}

impl SummaryFiles {
    pub fn paths(&self) -> impl Iterator<Item = &Path> {
        [
            Some(self.matrix.as_path()),
            self.features.as_deref(),
            self.barcodes.as_deref(),
        ]
        .into_iter()
        .flatten()
    }
}

fn serialize_path<S: Serializer>(
    path: &Path,
    serializer: S,
) -> std::result::Result<S::Ok, S::Error> {
    serializer.serialize_str(&path.to_string_lossy())
}

fn serialize_optional_path<S: Serializer>(
    path: &Option<PathBuf>,
    serializer: S,
) -> std::result::Result<S::Ok, S::Error> {
    match path {
        Some(path) => serialize_path(path, serializer),
        None => serializer.serialize_none(),
    }
}

#[derive(Debug, Serialize)]
pub struct MatrixMarketSummary {
    pub reported_rows: usize,
    pub reported_cols: usize,
    pub reported_nnz: usize,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct InputOptions<'a> {
    pub layer: Option<&'a str>,
    pub gene_id_column: Option<&'a str>,
    pub gene_symbol_column: Option<&'a str>,
    pub coerce_integral_counts: bool,
    pub expression_scale: Option<ExpressionScale>,
}

pub fn load(path: &Path) -> Result<DatasetAndSummary> {
    load_with_options(path, InputOptions::default())
}

pub fn load_with_options(path: &Path, options: InputOptions<'_>) -> Result<DatasetAndSummary> {
    if path.is_file() && path.extension().is_some_and(|ext| ext == "scg") {
        if options.gene_id_column.is_some()
            || options.gene_symbol_column.is_some()
            || options.expression_scale.is_some()
            || options.coerce_integral_counts
        {
            return Err(Error::invalid(
                "experiment axes and expression provenance are fixed on import",
            ));
        }
        let name = options.layer.unwrap_or("RNA/counts");
        let (assay, layer) = name
            .split_once('/')
            .ok_or_else(|| Error::invalid("expected --layer ASSAY/LAYER"))?;
        let mut dataset = crate::layers::Experiment::open(path)?.dataset(assay, layer)?;
        dataset.set_source_matrix(name);
        return Ok(summarize(
            path,
            "scg",
            SummaryFiles {
                matrix: path.to_owned(),
                features: None,
                barcodes: None,
            },
            None,
            dataset,
        ));
    }
    let h5ad = path
        .extension()
        .and_then(|ext| ext.to_str())
        .is_some_and(|ext| ext.eq_ignore_ascii_case("h5ad"));
    if h5ad {
        #[cfg(feature = "hdf5-io")]
        return anndata::load(path, options);
        #[cfg(not(feature = "hdf5-io"))]
        return Err(Error::FeatureDisabled {
            feature: "hdf5-io",
            path: path.to_path_buf(),
        });
    }
    if options.layer.is_some()
        || options.expression_scale.is_some()
        || options.gene_id_column.is_some()
        || options.gene_symbol_column.is_some()
        || (options.coerce_integral_counts && path.is_file())
    {
        return Err(Error::invalid(
            "layer and expression scale options require AnnData H5AD input, as do column overrides. Count coercion requires H5AD or MEX",
        ));
    }
    if path.is_file() {
        #[cfg(feature = "hdf5-io")]
        return cell_ranger::load(path);
        #[cfg(not(feature = "hdf5-io"))]
        return Err(Error::FeatureDisabled {
            feature: "hdf5-io",
            path: path.to_path_buf(),
        });
    }
    load_mex(path, options.coerce_integral_counts)
}

fn open_maybe_gz(path: &Path) -> Result<impl BufRead + use<>> {
    let file = File::open(path).map_err(|error| Error::io(path, error))?;
    let reader: Box<dyn Read> = if path
        .extension()
        .is_some_and(|extension| extension.eq_ignore_ascii_case("gz"))
    {
        Box::new(GzDecoder::new(file))
    } else {
        Box::new(file)
    };
    Ok(BufReader::with_capacity(256 * 1024, reader))
}

fn matches_mex_prefix(path: &Path, prefix: Option<&str>, base: &str) -> bool {
    // Discovery can fall back to an unprefixed file. Keep the matrix and
    // annotations of a prefixed dataset together.
    let Some(prefix) = prefix else { return true };
    path.file_name()
        .and_then(|name| name.to_str())
        .and_then(|name| name.strip_prefix(prefix))
        .and_then(|rest| rest.strip_prefix(['_', '.']))
        .is_some_and(|name| name.strip_suffix(".gz").unwrap_or(name) == base)
}

pub fn load_10x_dir(path: &Path) -> Result<DatasetAndSummary> {
    load_mex(path, false)
}

fn load_mex(path: &Path, require_integer_tokens: bool) -> Result<DatasetAndSummary> {
    let paths = discover(path).map_err(|error| Error::scio(path, error))?;
    let prefix = paths.prefix.as_deref();
    if !matches_mex_prefix(&paths.matrix, prefix, "matrix.mtx") {
        return Err(Error::invalid(
            "missing matrix.mtx(.gz) for the detected dataset prefix",
        ));
    }
    let features = paths
        .features
        .filter(|path| matches_mex_prefix(path, prefix, "features.tsv"))
        .or_else(|| {
            paths
                .genes
                .filter(|path| matches_mex_prefix(path, prefix, "genes.tsv"))
        })
        .ok_or_else(|| {
            Error::invalid("missing required file: features.tsv(.gz) or genes.tsv(.gz)")
        })?;
    let barcodes = paths
        .barcodes
        .filter(|path| matches_mex_prefix(path, prefix, "barcodes.tsv"))
        .ok_or_else(|| Error::invalid("missing required file: barcodes.tsv(.gz)"))?;

    let mut reader = open_maybe_gz(&paths.matrix)?;
    let (matrix_market, integer) =
        read_matrix_market_header(&paths.matrix, &mut reader.by_ref().lines())?;
    let mut genes = Vec::new();
    for row in open_maybe_gz(&features)?.lines() {
        let row = row.map_err(|error| Error::io(&features, error))?;
        let mut fields = row.split('\t').map(str::trim);
        let id = fields.next().unwrap_or_default();
        let name = fields.next().filter(|name| !name.is_empty()).unwrap_or(id);
        let kind = fields
            .next()
            .filter(|kind| !kind.is_empty())
            .unwrap_or(RNA_FEATURE_TYPE);
        genes.push(make_gene(id, name, kind));
    }
    let cells: Vec<_> = open_maybe_gz(&barcodes)?
        .lines()
        .map(|line| {
            let line = line.map_err(|error| Error::io(&barcodes, error))?;
            Ok(Cell {
                id: line.trim().into(),
            })
        })
        .collect::<Result<_>>()?;

    if genes.len() != matrix_market.reported_rows || cells.len() != matrix_market.reported_cols {
        return Err(Error::mtx(
            &paths.matrix,
            "matrix dimensions and metadata lengths differ",
        ));
    }
    validate_axes(&genes, &cells)?;
    // When requested, parse integer literals directly even under a real
    // banner. Never round through f32 or accept fractional input.
    let dataset = if integer || require_integer_tokens {
        let counts = read_matrix_market_entries(
            &paths.matrix,
            &mut reader,
            &matrix_market,
            |_: u64| true,
            |entries| sum_integer_counts(entries.iter().map(|&(_, count)| count)),
        )?;
        Dataset::from_integer_csc(counts, genes, cells, ExpressionScale::RawIntegerCounts)?
    } else {
        let counts = read_matrix_market_entries(
            &paths.matrix,
            &mut reader,
            &matrix_market,
            |count: f32| count.is_finite() && count >= 0.0,
            |entries| sum_real_counts(entries.iter().map(|&(_, count)| count)),
        )?;
        let matrix = counts.into_matrix(cells.len(), genes.len())?;
        Dataset::new(matrix, genes, cells)?
    };
    let files = SummaryFiles {
        matrix: paths.matrix,
        features: Some(features),
        barcodes: Some(barcodes),
    };
    Ok(finish(path, "10x-mex", files, Some(matrix_market), dataset))
}

fn read_matrix_market_header(
    path: &Path,
    header: &mut impl Iterator<Item = std::io::Result<String>>,
) -> Result<(MatrixMarketSummary, bool)> {
    let banner = header
        .next()
        .transpose()
        .map_err(|error| Error::io(path, error))?
        .ok_or_else(|| Error::mtx(path, "missing Matrix Market banner"))?;
    let words: Vec<_> = banner
        .split_whitespace()
        .map(str::to_ascii_lowercase)
        .collect();
    if !matches!(words.as_slice(), [magic, matrix, coordinate, field, general]
        if magic == "%%matrixmarket" && matrix == "matrix" && coordinate == "coordinate"
        && matches!(field.as_str(), "integer" | "real") && general == "general")
    {
        return Err(Error::mtx(
            path,
            "expected a general coordinate matrix with integer or real counts",
        ));
    }
    for line in header {
        let line = line.map_err(|error| Error::io(path, error))?;
        let line = line.trim();
        if line.is_empty() || line.starts_with('%') {
            continue;
        }
        let dims: Vec<_> = line
            .split_whitespace()
            .map(str::parse::<usize>)
            .collect::<std::result::Result<_, _>>()
            .map_err(|_| Error::mtx(path, "invalid matrix dimensions"))?;
        if let [reported_rows, reported_cols, reported_nnz] = dims.as_slice() {
            SoaCscMatrix::check_dims(*reported_cols, *reported_rows)
                .map_err(|error| Error::mtx(path, error.to_string()))?;
            reported_rows
                .checked_mul(*reported_cols)
                .ok_or_else(|| Error::mtx(path, "matrix dimensions overflow usize"))?;
            return Ok((
                MatrixMarketSummary {
                    reported_rows: *reported_rows,
                    reported_cols: *reported_cols,
                    reported_nnz: *reported_nnz,
                },
                words[3] == "integer",
            ));
        }
        break;
    }
    Err(Error::mtx(path, "missing matrix dimensions"))
}

fn read_matrix_market_entries<T: std::str::FromStr + Copy + Default + PartialEq>(
    path: &Path,
    reader: &mut impl BufRead,
    header: &MatrixMarketSummary,
    valid_value: impl Fn(T) -> bool,
    combine: impl Fn(&[(u32, T)]) -> Result<T>,
) -> Result<CscBuffers<T>> {
    // Stream sorted cell columns directly into the final CSC buffers. On a
    // backwards column jump recover the original entries before coalescing.
    let mut columns: Option<Vec<Vec<(u32, T)>>> = None;
    let mut sorted = CscBuffers {
        col_ptr: vec![0],
        row_idx: Vec::new(),
        values: Vec::new(),
    };
    let mut current = 0;
    let mut records = 0;
    let mut buffer = Vec::with_capacity(128);
    loop {
        buffer.clear();
        if reader
            .read_until(b'\n', &mut buffer)
            .map_err(|error| Error::io(path, error))?
            == 0
        {
            break;
        }
        let line = std::str::from_utf8(&buffer)
            .map_err(|error| Error::utf8(path, error))?
            .trim_ascii();
        if line.is_empty() || line.starts_with('%') {
            continue;
        }
        if records == header.reported_nnz {
            return Err(Error::mtx(path, "coordinate record count exceeds header"));
        }
        records += 1;
        let invalid = || Error::mtx(path, format!("invalid coordinate record {records}"));
        let mut fields = line.split_ascii_whitespace();
        let row = fields
            .next()
            .and_then(|text| text.parse::<u32>().ok())
            .and_then(|row| row.checked_sub(1))
            .filter(|&row| (row as usize) < header.reported_rows)
            .ok_or_else(invalid)?;
        let col = fields
            .next()
            .and_then(|text| text.parse::<usize>().ok())
            .and_then(|col| col.checked_sub(1))
            .filter(|&col| col < header.reported_cols)
            .ok_or_else(invalid)?;
        let text = fields.next().ok_or_else(invalid)?;
        let value = text.parse::<T>().map_err(|_| invalid())?;
        if fields.next().is_some() {
            return Err(invalid());
        }
        if !valid_value(value) {
            return Err(Error::invalid(
                "CSC expression must be finite and non-negative",
            ));
        }
        if columns.is_none() && col < current {
            let mut buckets = vec![Vec::new(); header.reported_cols];
            sorted.col_ptr.push(sorted.values.len() as u64);
            for (bucket, bounds) in buckets.iter_mut().zip(sorted.col_ptr.windows(2)) {
                let range = bounds[0] as usize..bounds[1] as usize;
                bucket.extend(
                    sorted.row_idx[range.clone()]
                        .iter()
                        .copied()
                        .zip(sorted.values[range].iter().copied()),
                );
            }
            sorted = CscBuffers {
                col_ptr: Vec::new(),
                row_idx: Vec::new(),
                values: Vec::new(),
            };
            columns = Some(buckets);
        }
        if let Some(unordered) = &mut columns {
            unordered[col].push((row, value));
        } else {
            if col != current {
                sorted.col_ptr.resize(col + 1, sorted.values.len() as u64);
                current = col;
            }
            sorted.row_idx.push(row);
            sorted.values.push(value);
        }
    }
    if records != header.reported_nnz {
        return Err(Error::mtx(
            path,
            format!(
                "coordinate record count mismatch: expected {}, found {records}",
                header.reported_nnz
            ),
        ));
    }

    let Some(columns) = columns else {
        sorted
            .col_ptr
            .resize(header.reported_cols + 1, sorted.values.len() as u64);
        sorted.compact_columns(combine)?;
        return Ok(sorted);
    };
    let mut col_ptr = Vec::with_capacity(header.reported_cols + 1);
    let mut row_idx = Vec::with_capacity(records);
    let mut values = Vec::with_capacity(records);
    col_ptr.push(0);
    for mut column in columns {
        canonical_column(&mut column, &combine, |row, value| {
            row_idx.push(row);
            values.push(value);
        })?;
        col_ptr.push(values.len() as u64);
    }
    Ok(CscBuffers {
        col_ptr,
        row_idx,
        values,
    })
}

fn make_gene(id: &str, name: &str, kind: &str) -> Gene {
    Gene {
        id: id.into(),
        name: name.into(),
        kind: Some(kind.into()),
        is_mito: kind == RNA_FEATURE_TYPE && is_mitochondrial(id, name),
    }
}

fn finish(
    path: &Path,
    input_format: &'static str,
    files: SummaryFiles,
    matrix_market: Option<MatrixMarketSummary>,
    mut dataset: Dataset,
) -> DatasetAndSummary {
    dataset.set_source_matrix(if matrix_market.is_some() {
        "matrix.mtx"
    } else {
        "/matrix"
    });
    summarize(path, input_format, files, matrix_market, dataset)
}

fn validate_axes(genes: &[Gene], cells: &[Cell]) -> Result<()> {
    let mut feature_ids = HashSet::with_capacity(genes.len());
    if genes
        .iter()
        .any(|gene| gene.id.is_empty() || !feature_ids.insert((gene.feature_type(), &*gene.id)))
    {
        return Err(Error::invalid(
            "feature identifiers must be non-empty and unique within a modality",
        ));
    }
    let mut barcodes = HashSet::with_capacity(cells.len());
    if cells
        .iter()
        .any(|cell| cell.id.is_empty() || !barcodes.insert(&*cell.id))
    {
        return Err(Error::invalid("barcodes must be non-empty and unique"));
    }

    Ok(())
}

fn summarize(
    path: &Path,
    input_format: &'static str,
    files: SummaryFiles,
    matrix_market: Option<MatrixMarketSummary>,
    dataset: Dataset,
) -> DatasetAndSummary {
    let non_rna_features = dataset.genes().iter().filter(|gene| !gene.is_rna()).count();
    let summary = Summary {
        input_dir: path.to_string_lossy().into_owned(),
        input_format,
        files,
        n_genes: dataset.n_genes(),
        n_cells: dataset.n_cells(),
        nnz: dataset.nnz(),
        non_rna_features,
        matrix_market,
        duplicates_handling: "sum",
        col_sorted: true,
        expression: matches!(input_format, "h5ad" | "scg").then(|| dataset.expression().clone()),
        exact_integer_expression: matches!(input_format, "h5ad" | "scg")
            .then(|| dataset.integer_expression().is_some()),
    };
    DatasetAndSummary { dataset, summary }
}
