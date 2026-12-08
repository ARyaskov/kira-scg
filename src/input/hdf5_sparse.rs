use hdf5::Dataset;
use hdf5::types::{IntSize, TypeDescriptor};
use kira_scio::SoaCscMatrix;

use crate::{Error, Result};

pub(super) struct CompressedLayout {
    pub pointers: Vec<u64>,
    pub indices: Vec<u32>,
}

impl CompressedLayout {
    pub(super) fn read(
        indptr: &Dataset,
        indices: &Dataset,
        outer: usize,
        inner: usize,
        nnz: usize,
        format: &'static str,
    ) -> Result<Self> {
        SoaCscMatrix::check_dims(outer, inner)
            .map_err(|error| Error::invalid(error.to_string()))?;
        let pointers = read_pointers(indptr, format)?;
        let indices = read_indices(indices, format)?;
        if pointers.len() != outer + 1
            || pointers.first() != Some(&0)
            || pointers.last() != Some(&(nnz as u64))
            || !pointers.is_sorted()
            || indices.len() != nnz
            || indices.iter().any(|&index| (index as usize) >= inner)
        {
            return Err(Error::invalid(format!(
                "invalid {format} sparse pointers, indices, or data length"
            )));
        }
        Ok(Self { pointers, indices })
    }
}

fn index_type(data: &Dataset, format: &'static str) -> Result<TypeDescriptor> {
    data.dtype()
        .and_then(|dtype| dtype.to_descriptor())
        .map_err(|error| Error::hdf5(format, error))
}

fn read_pointers(data: &Dataset, format: &'static str) -> Result<Vec<u64>> {
    let hdf_error = |error| Error::hdf5(format, error);
    match index_type(data, format)? {
        TypeDescriptor::Integer(_) => data
            .read_raw::<i64>()
            .map_err(hdf_error)?
            .into_iter()
            .map(|offset| u64::try_from(offset).map_err(|_| invalid_index(format)))
            .collect(),
        TypeDescriptor::Unsigned(_) => data.read_raw::<u64>().map_err(hdf_error),
        _ => Err(Error::invalid(format!(
            "{format} sparse pointers must be integers"
        ))),
    }
}

fn read_indices(data: &Dataset, format: &'static str) -> Result<Vec<u32>> {
    let hdf_error = |error| Error::hdf5(format, error);
    // HDF5 can clamp conversions across sign or width. Narrow in Rust when
    // the source type can represent values outside the target range.
    match index_type(data, format)? {
        TypeDescriptor::Integer(IntSize::U8) => data
            .read_raw::<i64>()
            .map_err(hdf_error)?
            .into_iter()
            .map(|index| u32::try_from(index).map_err(|_| invalid_index(format)))
            .collect(),
        TypeDescriptor::Integer(_) => data
            .read_raw::<i32>()
            .map_err(hdf_error)?
            .into_iter()
            .map(|index| u32::try_from(index).map_err(|_| invalid_index(format)))
            .collect(),
        TypeDescriptor::Unsigned(IntSize::U8) => data
            .read_raw::<u64>()
            .map_err(hdf_error)?
            .into_iter()
            .map(|index| u32::try_from(index).map_err(|_| invalid_index(format)))
            .collect(),
        TypeDescriptor::Unsigned(_) => data.read_raw::<u32>().map_err(hdf_error),
        _ => Err(Error::invalid(format!(
            "{format} sparse indices must be integers"
        ))),
    }
}

fn invalid_index(format: &'static str) -> Error {
    Error::invalid(format!("{format} sparse index or offset is out of range"))
}
