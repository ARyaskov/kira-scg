use std::path::Path;

use hdf5::types::TypeDescriptor;
use hdf5::{Dataset, Group, H5Type};

use crate::types::{
    Cell, CscBuffers, Dataset as ExpressionDataset, ExpressionScale, sum_integer_counts,
    sum_real_counts,
};
use crate::{Error, Result};

use super::hdf5_sparse::CompressedLayout;
use super::{DatasetAndSummary, SummaryFiles, finish, make_gene, validate_axes};

pub(super) fn load(path: &Path) -> Result<DatasetAndSummary> {
    let file = hdf5::File::open(path).map_err(|error| Error::hdf5("10x/open", error))?;
    let group = file
        .group("matrix")
        .map_err(|error| Error::hdf5("10x/matrix", error))?;
    let features = group
        .group("features")
        .map_err(|error| Error::hdf5("10x/features", error))?;
    let shape = read_vector::<i64>(&group, "shape")?;
    let [n_genes, n_cells] = shape.as_slice() else {
        return Err(Error::invalid(
            "10x HDF5 matrix/shape must have two dimensions",
        ));
    };
    let n_genes = to_usize(*n_genes)?;
    let n_cells = to_usize(*n_cells)?;
    let data = vector(&group, "data")?;
    let CompressedLayout {
        pointers: col_ptr,
        indices: row_idx,
    } = CompressedLayout::read(
        &vector(&group, "indptr")?,
        &vector(&group, "indices")?,
        n_cells,
        n_genes,
        data.size(),
        "10x HDF5",
    )?;
    let dtype = data
        .dtype()
        .and_then(|dtype| dtype.to_descriptor())
        .map_err(|error| Error::hdf5("10x/data-type", error))?;

    let ids = read_strings(&features, "id")?;
    let names = read_strings(&features, "name")?;
    let kinds = read_strings(&features, "feature_type")?;
    if ids.len() != n_genes || names.len() != ids.len() || kinds.len() != ids.len() {
        return Err(Error::invalid(
            "10x HDF5 feature annotations do not match the matrix",
        ));
    }
    let genes: Vec<_> = ids
        .iter()
        .zip(&names)
        .zip(&kinds)
        .map(|((id, name), kind)| make_gene(id, name, kind))
        .collect();
    let cells: Vec<_> = read_strings(&group, "barcodes")?
        .into_iter()
        .map(|id| Cell { id: id.into() })
        .collect();

    validate_axes(&genes, &cells)?;
    if cells.len() != n_cells {
        return Err(Error::invalid("CSC dimensions and metadata lengths differ"));
    }
    let dataset = match dtype {
        TypeDescriptor::Integer(_) | TypeDescriptor::Unsigned(_) => {
            let values = if matches!(dtype, TypeDescriptor::Integer(_)) {
                read_data::<i64>(&data)?
                    .into_iter()
                    .map(|value| {
                        u64::try_from(value)
                            .map_err(|_| Error::invalid("10x counts must be non-negative"))
                    })
                    .collect::<Result<_>>()?
            } else {
                read_data::<u64>(&data)?
            };
            let mut counts = CscBuffers {
                col_ptr,
                row_idx,
                values,
            };
            counts
                .compact_columns(|entries| sum_integer_counts(entries.iter().map(|&(_, v)| v)))?;
            ExpressionDataset::from_integer_csc(
                counts,
                genes,
                cells,
                ExpressionScale::RawIntegerCounts,
            )?
        }
        TypeDescriptor::Float(_) => {
            let values = read_data::<f32>(&data)?;
            if values
                .iter()
                .any(|&value| !value.is_finite() || value < 0.0)
            {
                return Err(Error::invalid(
                    "CSC expression must be finite and non-negative",
                ));
            }
            let mut counts = CscBuffers {
                col_ptr,
                row_idx,
                values,
            };
            counts.compact_columns(|entries| sum_real_counts(entries.iter().map(|&(_, v)| v)))?;
            ExpressionDataset::new(counts.into_matrix(n_cells, n_genes)?, genes, cells)?
        }
        _ => return Err(Error::invalid("10x HDF5 data must contain numeric counts")),
    };
    let files = SummaryFiles {
        matrix: path.to_path_buf(),
        features: None,
        barcodes: None,
    };
    Ok(finish(path, "10x-hdf5", files, None, dataset))
}

fn to_usize(value: i64) -> Result<usize> {
    usize::try_from(value).map_err(|_| Error::invalid("10x dimensions or indices overflow usize"))
}

fn vector(group: &Group, name: &str) -> Result<Dataset> {
    let dataset = group
        .dataset(name)
        .map_err(|error| Error::hdf5("10x/dataset", format!("{name}: {error}")))?;
    if dataset.ndim() != 1 {
        return Err(Error::invalid(format!(
            "10x HDF5 dataset {name} must be one-dimensional"
        )));
    }
    Ok(dataset)
}

fn read_vector<T: H5Type>(group: &Group, name: &str) -> Result<Vec<T>> {
    vector(group, name)?
        .read_raw()
        .map_err(|error| Error::hdf5("10x/read", format!("{name}: {error}")))
}

fn read_data<T: H5Type>(data: &Dataset) -> Result<Vec<T>> {
    data.read_raw()
        .map_err(|error| Error::hdf5("10x/data", error))
}

fn read_strings(group: &Group, name: &str) -> Result<Vec<String>> {
    let dataset = vector(group, name)?;
    Ok(super::hdf5_strings::read_strings(&dataset)?
        .into_iter()
        .map(|value| value.trim().to_owned())
        .collect())
}
