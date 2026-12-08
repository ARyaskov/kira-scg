use hdf5::Dataset;
use hdf5::H5Type;
use hdf5::types::{FixedAscii, FixedUnicode, TypeDescriptor, VarLenAscii, VarLenUnicode};

use crate::{Error, Result};

pub(super) fn read_strings(dataset: &Dataset) -> Result<Vec<String>> {
    let name = dataset.name();
    let encoding = dataset
        .dtype()
        .and_then(|dtype| dtype.to_descriptor())
        .map_err(|error| Error::hdf5("input/string-type", error))?;

    macro_rules! fixed_strings {
        ($kind:ident, $width:expr) => {
            match $width {
                0..=32 => decode(dataset, $kind::<32>::as_bytes),
                33..=128 => decode(dataset, $kind::<128>::as_bytes),
                129..=512 => decode(dataset, $kind::<512>::as_bytes),
                513..=4096 => decode(dataset, $kind::<4096>::as_bytes),
                _ => Err(Error::invalid(format!(
                    "HDF5 string width exceeds 4096 in {name}"
                ))),
            }
        };
    }

    match encoding {
        TypeDescriptor::FixedAscii(width) => fixed_strings!(FixedAscii, width),
        TypeDescriptor::FixedUnicode(width) => fixed_strings!(FixedUnicode, width),
        TypeDescriptor::VarLenAscii => decode(dataset, VarLenAscii::as_bytes),
        TypeDescriptor::VarLenUnicode => decode(dataset, VarLenUnicode::as_bytes),
        _ => Err(Error::invalid(format!(
            "HDF5 dataset {name} must contain strings"
        ))),
    }
}

fn decode<T: H5Type>(dataset: &Dataset, bytes: fn(&T) -> &[u8]) -> Result<Vec<String>> {
    dataset
        .read_raw::<T>()
        .map_err(|error| Error::hdf5("input/strings", error))?
        .iter()
        .map(|value| {
            std::str::from_utf8(bytes(value))
                .map(|text| text.to_owned())
                .map_err(|error| Error::hdf5("input/string-utf8", error))
        })
        .collect()
}
