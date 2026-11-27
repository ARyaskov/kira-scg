use std::collections::HashSet;
use std::io::BufRead;
use std::path::{Path, PathBuf};

use kira_scio::{SoaCscMatrix, discover, open_maybe_gz_existing};
use serde::{Serialize, Serializer};

use crate::types::{Cell, Dataset, Gene, RNA_FEATURE_TYPE, is_mitochondrial};
use crate::{Error, Result};

#[cfg(feature = "hdf5-io")]
mod cell_ranger;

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

pub fn load(path: &Path) -> Result<DatasetAndSummary> {
    if path.is_file() {
        #[cfg(feature = "hdf5-io")]
        return cell_ranger::load(path);
        #[cfg(not(feature = "hdf5-io"))]
        return Err(Error::FeatureDisabled {
            feature: "hdf5-io",
            path: path.to_path_buf(),
        });
    }
    load_10x_dir(path)
}

pub fn load_10x_dir(path: &Path) -> Result<DatasetAndSummary> {
    let paths = discover(path).map_err(|error| Error::scio(path, error))?;
    let features = paths.features.or(paths.genes).ok_or_else(|| {
        Error::invalid("missing required file: features.tsv(.gz) or genes.tsv(.gz)")
    })?;
    let barcodes = paths
        .barcodes
        .ok_or_else(|| Error::invalid("missing required file: barcodes.tsv(.gz)"))?;

    let matrix_market = read_matrix_market_header(&paths.matrix)?;
    let matrix = kira_scio::formats::mtx10x::read_matrix(path, true)
        .map_err(|error| Error::scio(path, error))?;

    // kira-scio 0.1 returns symbols for both identifier fields and drops modality.
    let mut genes = Vec::with_capacity(matrix.n_genes);
    for row in open_maybe_gz_existing(&features)
        .map_err(|error| Error::scio(&features, error))?
        .lines()
    {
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
    let cells: Vec<_> = open_maybe_gz_existing(&barcodes)
        .map_err(|error| Error::scio(&barcodes, error))?
        .lines()
        .map(|line| {
            let line = line.map_err(|error| Error::io(&barcodes, error))?;
            Ok(Cell {
                id: line.trim().into(),
            })
        })
        .collect::<Result<_>>()?;

    let files = SummaryFiles {
        matrix: paths.matrix,
        features: Some(features),
        barcodes: Some(barcodes),
    };
    finish(
        path,
        "10x-mex",
        files,
        Some(matrix_market),
        matrix,
        genes,
        cells,
    )
}

fn read_matrix_market_header(path: &Path) -> Result<MatrixMarketSummary> {
    let mut header = open_maybe_gz_existing(path)
        .map_err(|error| Error::scio(path, error))?
        .lines();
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
            reported_rows
                .checked_mul(*reported_cols)
                .ok_or_else(|| Error::mtx(path, "matrix dimensions overflow usize"))?;
            return Ok(MatrixMarketSummary {
                reported_rows: *reported_rows,
                reported_cols: *reported_cols,
                reported_nnz: *reported_nnz,
            });
        }
        break;
    }
    Err(Error::mtx(path, "missing matrix dimensions"))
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
    matrix: SoaCscMatrix,
    genes: Vec<Gene>,
    cells: Vec<Cell>,
) -> Result<DatasetAndSummary> {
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

    let dataset = Dataset::new(matrix, genes, cells)?;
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
    };
    Ok(DatasetAndSummary { dataset, summary })
}
