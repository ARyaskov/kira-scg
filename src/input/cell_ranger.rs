use std::path::Path;

use hdf5::types::{FixedAscii, FixedUnicode, TypeDescriptor, VarLenAscii, VarLenUnicode};
use hdf5::{Dataset, Group, H5Type};

use crate::types::{Cell, CscInput};
use crate::{Error, Result};

use super::{DatasetAndSummary, InputMatrix, SummaryFiles, finish, make_gene};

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
    let col_ptr = read_vector::<i64>(&group, "indptr")?
        .into_iter()
        .map(to_usize)
        .collect::<Result<_>>()?;
    let row_idx = read_vector::<i64>(&group, "indices")?
        .into_iter()
        .map(to_usize)
        .collect::<Result<_>>()?;
    let data = vector(&group, "data")?;
    let dtype = data
        .dtype()
        .and_then(|dtype| dtype.to_descriptor())
        .map_err(|error| Error::hdf5("10x/data-type", error))?;
    let matrix = match dtype {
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
            InputMatrix::Integer(CscInput {
                n_genes,
                n_cells,
                col_ptr,
                row_idx,
                values,
            })
        }
        TypeDescriptor::Float(_) => InputMatrix::Real(CscInput {
            n_genes,
            n_cells,
            col_ptr,
            row_idx,
            values: read_data::<f32>(&data)?,
        }),
        _ => return Err(Error::invalid("10x HDF5 data must contain numeric counts")),
    };

    let ids = read_strings(&features, "id")?;
    let names = read_strings(&features, "name")?;
    let kinds = read_strings(&features, "feature_type")?;
    if ids.len() != n_genes || names.len() != ids.len() || kinds.len() != ids.len() {
        return Err(Error::invalid(
            "10x HDF5 feature annotations do not match the matrix",
        ));
    }
    let genes = ids
        .iter()
        .zip(&names)
        .zip(&kinds)
        .map(|((id, name), kind)| make_gene(id, name, kind))
        .collect();
    let cells = read_strings(&group, "barcodes")?
        .into_iter()
        .map(|id| Cell { id: id.into() })
        .collect();

    let files = SummaryFiles {
        matrix: path.to_path_buf(),
        features: None,
        barcodes: None,
    };
    finish(path, "10x-hdf5", files, None, matrix, genes, cells)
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
    let encoding = dataset
        .dtype()
        .and_then(|dtype| dtype.to_descriptor())
        .map_err(|error| Error::hdf5("10x/string-type", error))?;

    macro_rules! fixed_strings {
        ($kind:ident, $width:expr) => {
            match $width {
                0..=32 => decode(&dataset, $kind::<32>::as_bytes),
                33..=128 => decode(&dataset, $kind::<128>::as_bytes),
                129..=512 => decode(&dataset, $kind::<512>::as_bytes),
                513..=4096 => decode(&dataset, $kind::<4096>::as_bytes),
                _ => Err(Error::invalid(format!(
                    "10x HDF5 string width exceeds 4096 in {name}"
                ))),
            }
        };
    }

    match encoding {
        TypeDescriptor::FixedAscii(width) => fixed_strings!(FixedAscii, width),
        TypeDescriptor::FixedUnicode(width) => fixed_strings!(FixedUnicode, width),
        TypeDescriptor::VarLenAscii => decode(&dataset, VarLenAscii::as_bytes),
        TypeDescriptor::VarLenUnicode => decode(&dataset, VarLenUnicode::as_bytes),
        _ => Err(Error::invalid(format!(
            "10x HDF5 dataset {name} must contain strings"
        ))),
    }
}

fn decode<T: H5Type>(dataset: &Dataset, bytes: fn(&T) -> &[u8]) -> Result<Vec<String>> {
    dataset
        .read_raw::<T>()
        .map_err(|error| Error::hdf5("10x/strings", error))?
        .iter()
        .map(|value| {
            std::str::from_utf8(bytes(value))
                .map(|text| text.trim().to_owned())
                .map_err(|error| Error::hdf5("10x/string-utf8", error))
        })
        .collect()
}
