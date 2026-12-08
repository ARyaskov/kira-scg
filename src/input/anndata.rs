use std::collections::HashSet;
use std::path::Path;

use hdf5::types::{TypeDescriptor, VarLenAscii, VarLenUnicode};
use hdf5::{Dataset as H5Dataset, File, Group, H5Type, Location, LocationType};
use ndarray::s;

use crate::metadata::{Categorical, CellMetadata, Column};
use crate::types::{Cell, CscInput, Dataset, ExpressionScale, RNA_FEATURE_TYPE};
use crate::{Error, Result};

use super::{DatasetAndSummary, InputOptions, SummaryFiles, make_gene, summarize};

const DENSE_BLOCK_ELEMENTS: usize = 1 << 18;

pub(super) fn load(path: &Path, options: InputOptions<'_>) -> Result<DatasetAndSummary> {
    let file = File::open(path).map_err(hdf_error)?;
    require_encoding(&file, "anndata", "0.1.0")?;

    let (parent, matrix_name, var_parent, source) = match options.layer.unwrap_or("X") {
        "X" => (
            file.group("/").map_err(hdf_error)?,
            "X",
            "/var",
            "X".to_owned(),
        ),
        "raw" => {
            let raw = file.group("raw").map_err(hdf_error)?;
            require_encoding(&raw, "raw", "0.1.0")?;
            (raw, "X", "/raw/var", "raw/X".to_owned())
        }
        layer => {
            let name = if layer == "counts" {
                "counts"
            } else {
                layer.strip_prefix("layers/").unwrap_or_default()
            };
            if !valid_component(name) {
                return Err(Error::invalid(
                    "layer must be X, counts, raw, or layers/<name>",
                ));
            }
            let layers = file.group("layers").map_err(hdf_error)?;
            require_encoding(&layers, "dict", "0.1.0")?;
            (layers, name, "/var", format!("layers/{name}"))
        }
    };
    let (barcodes, obs) = dataframe(&file.group("obs").map_err(hdf_error)?)?;
    let (identifiers, var) = dataframe(&file.group(var_parent).map_err(hdf_error)?)?;
    let genes = identifiers
        .iter()
        .enumerate()
        .map(|(row, id)| {
            let name = categorical_at(&var, "gene_name", row)
                .or_else(|| categorical_at(&var, "feature_name", row))
                .unwrap_or(id);
            let kind = categorical_at(&var, "feature_type", row)
                .or_else(|| categorical_at(&var, "feature_types", row))
                .unwrap_or(RNA_FEATURE_TYPE);
            let mut gene = make_gene(id, name, kind);
            if let Some(Column::Numeric(flags)) = var.column("mt")
                && matches!(flags[row], 0.0 | 1.0)
            {
                gene.is_mito = gene.is_rna() && flags[row] == 1.0;
            }
            gene
        })
        .collect();
    let cells = barcodes
        .into_iter()
        .map(|id| Cell { id: id.into() })
        .collect::<Vec<_>>();
    let matrix = MatrixReader::new(&parent, matrix_name, [cells.len(), identifiers.len()])?;
    let dtype = descriptor(&matrix.data)?;
    let integer = matches!(
        dtype,
        TypeDescriptor::Integer(_) | TypeDescriptor::Unsigned(_)
    );
    let scale = match options.expression_scale {
        Some(scale) => scale,
        None if source == "layers/counts" && integer => ExpressionScale::RawIntegerCounts,
        None if source == "layers/counts" => ExpressionScale::RawRealCounts,
        None if source == "X" => saved_scale(&file)?.unwrap_or(ExpressionScale::Unknown),
        None => ExpressionScale::Unknown,
    };
    scale.validate()?;
    let mut dataset = match dtype {
        TypeDescriptor::Integer(_) => {
            let input = map_values(matrix.read::<i64>()?, |v| {
                u64::try_from(v)
                    .map_err(|_| Error::invalid("negative H5AD expression is unsupported"))
            })?;
            Dataset::new_integer_expression(input, genes, cells, scale)?
        }
        TypeDescriptor::Unsigned(_) => {
            Dataset::new_integer_expression(matrix.read::<u64>()?, genes, cells, scale)?
        }
        TypeDescriptor::Float(_) => {
            let input = map_values(matrix.read::<f64>()?, real_expression)?;
            Dataset::new_expression(input.try_into()?, genes, cells, scale)?
        }
        _ => {
            return Err(Error::invalid(
                "H5AD expression must be an integer or floating-point array",
            ));
        }
    };
    dataset.set_source_matrix(source);
    dataset.attach_axis_metadata(obs, var)?;
    let files = SummaryFiles {
        matrix: path.to_path_buf(),
        features: None,
        barcodes: None,
    };
    Ok(summarize(path, "h5ad", files, None, dataset))
}

fn categorical_at<'a>(meta: &'a CellMetadata, name: &str, index: usize) -> Option<&'a str> {
    match meta.column(name) {
        Some(Column::Categorical(column)) => column.value(index).filter(|value| !value.is_empty()),
        _ => None,
    }
}

fn saved_scale(file: &File) -> Result<Option<ExpressionScale>> {
    if !file.link_exists("uns") {
        return Ok(None);
    }
    let uns = file.group("uns").map_err(hdf_error)?;
    if !uns.link_exists("kira_scg") {
        return Ok(None);
    }
    let metadata = uns.group("kira_scg").map_err(hdf_error)?;
    if !metadata.link_exists("expression_scale") {
        return Ok(None);
    }
    let data = metadata.dataset("expression_scale").map_err(hdf_error)?;
    require_encoding(&data, "string", "0.2.0")?;
    let text = data.read_scalar::<VarLenUnicode>().map_err(hdf_error)?;
    serde_json::from_slice(text.as_bytes())
        .map(Some)
        .map_err(|e| Error::invalid(format!("invalid H5AD expression provenance: {e}")))
}

fn real_expression(value: f64) -> Result<f32> {
    let converted = value as f32;
    if value < 0.0 || !converted.is_finite() || (value != 0.0 && converted == 0.0) {
        return Err(Error::invalid(
            "H5AD expression must be finite, non-negative, and within f32 range",
        ));
    }
    Ok(converted)
}

fn map_values<T, U>(input: CscInput<T>, convert: impl Fn(T) -> Result<U>) -> Result<CscInput<U>> {
    Ok(CscInput {
        n_cells: input.n_cells,
        n_genes: input.n_genes,
        col_ptr: input.col_ptr,
        row_idx: input.row_idx,
        values: input
            .values
            .into_iter()
            .map(convert)
            .collect::<Result<_>>()?,
    })
}

struct MatrixReader {
    data: H5Dataset,
    shape: [usize; 2],
    sparse: Option<SparseLayout>,
}

struct SparseLayout {
    pointers: Vec<usize>,
    indices: Vec<usize>,
    csr: bool,
}

impl MatrixReader {
    fn new(parent: &Group, name: &str, shape: [usize; 2]) -> Result<Self> {
        match parent.loc_type_by_name(name).map_err(hdf_error)? {
            LocationType::Dataset => {
                let data = parent.dataset(name).map_err(hdf_error)?;
                require_encoding(&data, "array", "0.2.0")?;
                if data.shape() != shape {
                    return Err(Error::invalid(
                        "H5AD dense dimensions do not match obs and var",
                    ));
                }
                Ok(Self {
                    data,
                    shape,
                    sparse: None,
                })
            }
            LocationType::Group => {
                let group = parent.group(name).map_err(hdf_error)?;
                let kind = string_attr(&group, "encoding-type")?;
                let csr = match kind.as_str() {
                    "csr_matrix" => true,
                    "csc_matrix" => false,
                    _ => {
                        return Err(Error::invalid(format!(
                            "unsupported H5AD matrix encoding {kind}"
                        )));
                    }
                };
                require_encoding(&group, &kind, "0.1.0")?;
                let recorded = shape_attr(&group)?;
                if recorded != shape {
                    return Err(Error::invalid(
                        "H5AD sparse dimensions do not match obs and var",
                    ));
                }
                let pointers = read_indices(&vector(&group, "indptr")?)?;
                let indices = read_indices(&vector(&group, "indices")?)?;
                let data = vector(&group, "data")?;
                let [outer, inner] = if csr { shape } else { [shape[1], shape[0]] };
                if outer.checked_add(1) != Some(pointers.len())
                    || pointers.first() != Some(&0)
                    || pointers.last() != Some(&indices.len())
                    || !pointers.is_sorted()
                    || data.size() != indices.len()
                    || indices.iter().any(|&idx| idx >= inner)
                {
                    return Err(Error::invalid(
                        "invalid H5AD sparse pointers, indices, or data length",
                    ));
                }
                Ok(Self {
                    data,
                    shape,
                    sparse: Some(SparseLayout {
                        pointers,
                        indices,
                        csr,
                    }),
                })
            }
            _ => Err(Error::invalid(
                "H5AD expression must be a dataset or a sparse group",
            )),
        }
    }

    fn read<T: H5Type + Copy + Default + PartialEq>(self) -> Result<CscInput<T>> {
        let [n_cells, n_genes] = self.shape;
        let (col_ptr, row_idx, values) = match self.sparse {
            Some(layout) => {
                let values = self.data.read_raw::<T>().map_err(hdf_error)?;
                if layout.csr {
                    (layout.pointers, layout.indices, values)
                } else {
                    transpose_csc(&layout, &values, n_cells)?
                }
            }
            None => dense_to_sparse::<T>(&self.data, n_cells, n_genes)?,
        };
        Ok(CscInput {
            n_cells,
            n_genes,
            col_ptr,
            row_idx,
            values,
        })
    }
}

type SparseBuffers<T> = (Vec<usize>, Vec<usize>, Vec<T>);

fn transpose_csc<T: Copy + Default>(
    layout: &SparseLayout,
    values: &[T],
    n_cells: usize,
) -> Result<SparseBuffers<T>> {
    let mut pointers = pointers_for(n_cells)?;
    for &cell in &layout.indices {
        pointers[cell + 1] += 1;
    }
    for i in 1..pointers.len() {
        pointers[i] += pointers[i - 1];
    }
    let mut cursors = pointers[..n_cells].to_vec();
    let mut output_indices = vec![0; values.len()];
    let mut output_values = vec![T::default(); values.len()];
    for (gene, range) in layout.pointers.windows(2).enumerate() {
        for (offset, &cell) in layout.indices[range[0]..range[1]].iter().enumerate() {
            let destination = cursors[cell];
            cursors[cell] += 1;
            output_indices[destination] = gene;
            output_values[destination] = values[range[0] + offset];
        }
    }
    Ok((pointers, output_indices, output_values))
}

fn dense_to_sparse<T: H5Type + Copy + Default + PartialEq>(
    data: &H5Dataset,
    n_cells: usize,
    n_genes: usize,
) -> Result<SparseBuffers<T>> {
    let mut pointers = pointers_for(n_cells)?;
    let mut indices = Vec::new();
    let mut values = Vec::new();
    if n_genes == 0 {
        return Ok((pointers, indices, values));
    }
    let rows_per_block = (DENSE_BLOCK_ELEMENTS / n_genes).max(1);
    for start in (0..n_cells).step_by(rows_per_block) {
        let end = start.saturating_add(rows_per_block).min(n_cells);
        let rows = data
            .read_slice_2d::<T, _>(s![start..end, ..])
            .map_err(hdf_error)?;
        for (cell, row) in rows.outer_iter().enumerate() {
            for (gene, &value) in row.iter().enumerate() {
                if value != T::default() {
                    indices.push(gene);
                    values.push(value);
                }
            }
            pointers[start + cell + 1] = values.len();
        }
    }
    Ok((pointers, indices, values))
}

fn pointers_for(n_cells: usize) -> Result<Vec<usize>> {
    let len = n_cells
        .checked_add(1)
        .ok_or_else(|| Error::invalid("H5AD cell axis overflow"))?;
    let mut pointers = Vec::new();
    pointers
        .try_reserve_exact(len)
        .map_err(|_| Error::invalid("cannot allocate H5AD sparse pointers"))?;
    pointers.resize(len, 0);
    Ok(pointers)
}

fn read_indices(data: &H5Dataset) -> Result<Vec<usize>> {
    match descriptor(data)? {
        TypeDescriptor::Integer(_) => data
            .read_raw::<i64>()
            .map_err(hdf_error)?
            .into_iter()
            .map(|value| usize::try_from(value).map_err(invalid_index))
            .collect(),
        TypeDescriptor::Unsigned(_) => data
            .read_raw::<u64>()
            .map_err(hdf_error)?
            .into_iter()
            .map(|value| usize::try_from(value).map_err(invalid_index))
            .collect(),
        _ => Err(Error::invalid("H5AD sparse indices must be integers")),
    }
}

fn shape_attr(group: &Group) -> Result<[usize; 2]> {
    let attr = group.attr("shape").map_err(hdf_error)?;
    if attr.shape() != [2] {
        return Err(Error::invalid("H5AD sparse shape must have two dimensions"));
    }
    match attr
        .dtype()
        .and_then(|dtype| dtype.to_descriptor())
        .map_err(hdf_error)?
    {
        TypeDescriptor::Integer(_) => {
            let shape = attr.read_raw::<i64>().map_err(hdf_error)?;
            Ok([
                usize::try_from(shape[0]).map_err(invalid_index)?,
                usize::try_from(shape[1]).map_err(invalid_index)?,
            ])
        }
        TypeDescriptor::Unsigned(_) => {
            let shape = attr.read_raw::<u64>().map_err(hdf_error)?;
            Ok([
                usize::try_from(shape[0]).map_err(invalid_index)?,
                usize::try_from(shape[1]).map_err(invalid_index)?,
            ])
        }
        _ => Err(Error::invalid("H5AD sparse shape must contain integers")),
    }
}

fn invalid_index(_: std::num::TryFromIntError) -> Error {
    Error::invalid("H5AD dimension or index is negative or overflows usize")
}

fn dataframe(group: &Group) -> Result<(Vec<String>, CellMetadata)> {
    require_encoding(group, "dataframe", "0.2.0")?;
    let index_name = string_attr(group, "_index")?;
    if !valid_component(&index_name) {
        return Err(Error::invalid(
            "H5AD dataframe index must name a direct column",
        ));
    }
    let index = vector(group, &index_name)?;
    require_encoding(&index, "string-array", "0.2.0")?;
    let ids = super::hdf5_strings::read_strings(&index)?;
    let mut seen = HashSet::new();
    if ids.iter().any(|id| id.is_empty() || !seen.insert(id)) {
        return Err(Error::invalid(format!(
            "H5AD {} identifiers must be non-empty and unique",
            group.name()
        )));
    }

    let order = group.attr("column-order").map_err(hdf_error)?;
    if order.ndim() != 1 {
        return Err(Error::invalid(
            "H5AD dataframe column-order must be one-dimensional",
        ));
    }
    let names = match order
        .dtype()
        .and_then(|dtype| dtype.to_descriptor())
        .map_err(hdf_error)?
    {
        TypeDescriptor::VarLenUnicode => order
            .read_raw::<VarLenUnicode>()
            .map_err(hdf_error)?
            .iter()
            .map(|name| decode_attr(name.as_bytes()))
            .collect::<Result<Vec<_>>>()?,
        TypeDescriptor::VarLenAscii => order
            .read_raw::<VarLenAscii>()
            .map_err(hdf_error)?
            .iter()
            .map(|name| decode_attr(name.as_bytes()))
            .collect::<Result<Vec<_>>>()?,
        _ if order.size() == 0 => Vec::new(),
        _ => {
            return Err(Error::invalid(
                "H5AD dataframe column-order must contain strings",
            ));
        }
    };
    let mut metadata = CellMetadata::new(ids.len());
    for name in names {
        if name == index_name || !valid_component(&name) {
            return Err(Error::invalid(
                "H5AD dataframe contains an ambiguous column name",
            ));
        }
        let column = match group.loc_type_by_name(&name).map_err(hdf_error)? {
            LocationType::Group => read_encoded_column(&group.group(&name).map_err(hdf_error)?)?,
            LocationType::Dataset => read_array_column(&vector(group, &name)?)?,
            _ => return Err(Error::invalid("unsupported H5AD dataframe column")),
        };
        metadata.insert(name, column)?;
    }
    Ok((ids, metadata))
}

fn read_array_column(data: &H5Dataset) -> Result<Column> {
    match descriptor(data)? {
        TypeDescriptor::Integer(_) | TypeDescriptor::Unsigned(_) | TypeDescriptor::Float(_) => {
            require_encoding(data, "array", "0.2.0")?;
            Ok(Column::Numeric(data.read_raw::<f64>().map_err(hdf_error)?))
        }
        TypeDescriptor::Boolean => {
            require_encoding(data, "array", "0.2.0")?;
            Ok(Column::Numeric(
                data.read_raw::<bool>()
                    .map_err(hdf_error)?
                    .into_iter()
                    .map(|v| f64::from(u8::from(v)))
                    .collect(),
            ))
        }
        _ => {
            require_encoding(data, "string-array", "0.2.0")?;
            let values = super::hdf5_strings::read_strings(data)?
                .into_iter()
                .map(Some)
                .collect::<Vec<_>>();
            Ok(Column::Categorical(Categorical::from_values(&values)?))
        }
    }
}

fn read_encoded_column(group: &Group) -> Result<Column> {
    let kind = string_attr(group, "encoding-type")?;
    match kind.as_str() {
        "categorical" => {
            require_encoding(group, &kind, "0.2.0")?;
            let categories = vector(group, "categories")?;
            let categories = match descriptor(&categories)? {
                TypeDescriptor::Integer(_) => numeric_labels::<i64>(&categories)?,
                TypeDescriptor::Unsigned(_) => numeric_labels::<u64>(&categories)?,
                TypeDescriptor::Float(_) => numeric_labels::<f64>(&categories)?,
                TypeDescriptor::Boolean => numeric_labels::<bool>(&categories)?,
                _ => {
                    require_encoding(&categories, "string-array", "0.2.0")?;
                    super::hdf5_strings::read_strings(&categories)?
                }
            };
            let codes = vector(group, "codes")?;
            let codes = match descriptor(&codes)? {
                TypeDescriptor::Integer(_) => codes
                    .read_raw::<i64>()
                    .map_err(hdf_error)?
                    .into_iter()
                    .map(i32::try_from)
                    .collect::<std::result::Result<Vec<_>, _>>(),
                TypeDescriptor::Unsigned(_) => codes
                    .read_raw::<u64>()
                    .map_err(hdf_error)?
                    .into_iter()
                    .map(i32::try_from)
                    .collect(),
                _ => return Err(Error::invalid("H5AD categorical codes must be integers")),
            }
            .map_err(|_| Error::invalid("H5AD categorical code overflows i32"))?;
            let ordered = group
                .attr("ordered")
                .and_then(|attr| attr.read_scalar::<bool>())
                .map_err(hdf_error)?;
            Ok(Column::Categorical(Categorical::new(
                categories, codes, ordered,
            )?))
        }
        "nullable-integer" | "nullable-boolean" | "nullable-string-array" => {
            require_encoding(group, &kind, "0.1.0")?;
            let mask = vector(group, "mask")?
                .read_raw::<bool>()
                .map_err(hdf_error)?;
            let values = vector(group, "values")?;
            if mask.len() != values.size() {
                return Err(Error::invalid(
                    "H5AD nullable column values and mask differ in length",
                ));
            }
            match kind.as_str() {
                "nullable-string-array" => {
                    let values = super::hdf5_strings::read_strings(&values)?
                        .into_iter()
                        .zip(mask)
                        .map(|(value, missing)| (!missing).then_some(value))
                        .collect::<Vec<_>>();
                    Ok(Column::Categorical(Categorical::from_values(&values)?))
                }
                _ => {
                    let Column::Numeric(mut values) = read_array_column(&values)? else {
                        return Err(Error::invalid(
                            "H5AD nullable numeric column has non-numeric values",
                        ));
                    };
                    for (value, missing) in values.iter_mut().zip(mask) {
                        if missing {
                            *value = f64::NAN;
                        }
                    }
                    Ok(Column::Numeric(values))
                }
            }
        }
        _ => Err(Error::invalid(format!(
            "unsupported H5AD column encoding {kind}"
        ))),
    }
}

fn numeric_labels<T: H5Type + ToString>(data: &H5Dataset) -> Result<Vec<String>> {
    require_encoding(data, "array", "0.2.0")?;
    Ok(data
        .read_raw::<T>()
        .map_err(hdf_error)?
        .iter()
        .map(ToString::to_string)
        .collect())
}

fn vector(group: &Group, name: &str) -> Result<H5Dataset> {
    let data = group.dataset(name).map_err(hdf_error)?;
    if data.ndim() != 1 {
        return Err(Error::invalid(format!(
            "H5AD {} must be one-dimensional",
            data.name()
        )));
    }
    Ok(data)
}

fn descriptor(data: &H5Dataset) -> Result<TypeDescriptor> {
    data.dtype()
        .and_then(|dtype| dtype.to_descriptor())
        .map_err(hdf_error)
}

fn string_attr(location: &Location, name: &str) -> Result<String> {
    let attr = location.attr(name).map_err(hdf_error)?;
    match attr
        .dtype()
        .and_then(|dtype| dtype.to_descriptor())
        .map_err(hdf_error)?
    {
        TypeDescriptor::VarLenUnicode => decode_attr(
            attr.read_scalar::<VarLenUnicode>()
                .map_err(hdf_error)?
                .as_bytes(),
        ),
        TypeDescriptor::VarLenAscii => decode_attr(
            attr.read_scalar::<VarLenAscii>()
                .map_err(hdf_error)?
                .as_bytes(),
        ),
        _ => Err(Error::invalid(format!(
            "H5AD {} attribute {name} must be a string",
            location.name()
        ))),
    }
}

fn decode_attr(value: &[u8]) -> Result<String> {
    std::str::from_utf8(value)
        .map(str::to_owned)
        .map_err(|error| Error::hdf5("AnnData attribute UTF-8", error))
}

fn valid_component(name: &str) -> bool {
    !name.is_empty() && !name.contains(['/', '\0']) && name != "." && name != ".."
}

fn require_encoding(location: &Location, kind: &str, version: &str) -> Result<()> {
    if string_attr(location, "encoding-type")? != kind
        || string_attr(location, "encoding-version")? != version
    {
        return Err(Error::invalid(format!(
            "H5AD {} requires {kind} encoding version {version}",
            location.name()
        )));
    }
    Ok(())
}

fn hdf_error(error: hdf5::Error) -> Error {
    Error::hdf5("AnnData input", error)
}
