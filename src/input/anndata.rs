use std::collections::HashSet;
use std::path::Path;

use hdf5::types::{FloatSize, TypeDescriptor, VarLenAscii, VarLenUnicode};
use hdf5::{Dataset as H5Dataset, File, Group, H5Type, Location, LocationType};
use ndarray::s;

use crate::metadata::{Categorical, CellMetadata, Column};
use crate::types::{
    Cell, CscBuffers, Dataset, ExpressionScale, RNA_FEATURE_TYPE, sum_integer_counts,
    sum_real_counts,
};
use crate::{Error, Result};

use super::hdf5_sparse::CompressedLayout;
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
    let (identifiers, mut var) = dataframe(&file.group(var_parent).map_err(hdf_error)?)?;
    // A QC export has already resolved its feature axis. A retained alternative
    // identifier column must not override a user-selected ID on re-import.
    let canonical_index = var_parent == "/var"
        && file.link_exists("uns")
        && file
            .group("uns")
            .map_err(hdf_error)?
            .link_exists("kira_scg")
        && file
            .group("uns/kira_scg")
            .map_err(hdf_error)?
            .link_exists("feature_index_is_id")
        && file
            .dataset("uns/kira_scg/feature_index_is_id")
            .and_then(|d| d.read_scalar::<bool>())
            .map_err(hdf_error)?;
    let id_column = options.gene_id_column.or_else(|| {
        if canonical_index {
            return None;
        }
        ["gene_ids", "gene_id"]
            .into_iter()
            .find(|key| var.column(key).is_some())
    });
    let symbol_column = options.gene_symbol_column.or_else(|| {
        ["gene_name", "gene_symbols", "gene_symbol", "feature_name"]
            .into_iter()
            .find(|key| var.column(key).is_some())
    });
    for key in [id_column, symbol_column].into_iter().flatten() {
        var.categorize(key)?;
    }
    let type_column = ["feature_type", "feature_types"]
        .into_iter()
        .find(|key| var.column(key).is_some());
    let mut ids = HashSet::new();
    let mut genes = Vec::with_capacity(identifiers.len());
    for (row, index) in identifiers.iter().enumerate() {
        let resolve = |key: Option<&str>| match key {
            Some(key) => categorical_at(&var, key, row).ok_or_else(|| {
                Error::invalid(format!("empty feature annotation {key} at {index}"))
            }),
            None => Ok(index.as_str()),
        };
        let id = resolve(id_column)?;
        let name = resolve(symbol_column)?;
        let kind = match type_column {
            Some(key) => resolve(Some(key))?,
            None => RNA_FEATURE_TYPE,
        };
        if !ids.insert((kind, id)) {
            return Err(Error::invalid(format!(
                "duplicate feature ID {id} within {kind}"
            )));
        }
        let mut gene = make_gene(id, name, kind);
        if let Some(flag) = var.binary_flag("mt", row) {
            gene.is_mito = gene.is_rna() && flag;
        }
        genes.push(gene);
    }
    if genes
        .iter()
        .zip(&identifiers)
        .any(|(gene, index)| gene.id.as_ref() != index)
    {
        let key = "kira_original_index";
        if var.column(key).is_some() {
            return Err(Error::invalid(
                "reserved var column kira_original_index already exists",
            ));
        }
        var.insert(
            key.into(),
            Column::Categorical(Categorical::from_values(
                &identifiers.iter().cloned().map(Some).collect::<Vec<_>>(),
            )?),
        )?;
    }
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
    let combine_integer =
        |entries: &[(u32, u64)]| sum_integer_counts(entries.iter().map(|&(_, value)| value));
    let combine_real =
        |entries: &[(u32, f32)]| sum_real_counts(entries.iter().map(|&(_, value)| value));
    if options.coerce_integral_counts
        && (!scale.is_raw() || !matches!(dtype, TypeDescriptor::Float(_)))
    {
        return Err(Error::invalid(
            "--coerce-integral-counts requires floating point raw counts",
        ));
    }
    let mut dataset = match dtype {
        TypeDescriptor::Float(size) if options.coerce_integral_counts => {
            let limit = if size == FloatSize::U4 {
                16777216.0
            } else {
                9007199254740992.0
            };
            let counts = matrix.read(|value: f64| {
                if !(0.0..limit).contains(&value) || value.fract() != 0.0 {
                    return Err(Error::invalid("raw counts must be nonnegative exact integers below the source precision boundary"));
                }
                Ok(value as u64)
            }, combine_integer)?;
            let mut dataset =
                Dataset::from_integer_csc(counts, genes, cells, ExpressionScale::RawIntegerCounts)?;
            dataset.mark_coerced_counts(size == FloatSize::U4);
            dataset
        }
        TypeDescriptor::Integer(_) => {
            let counts = matrix.read(
                |value: i64| {
                    u64::try_from(value)
                        .map_err(|_| Error::invalid("negative H5AD expression is unsupported"))
                },
                combine_integer,
            )?;
            Dataset::from_integer_csc(counts, genes, cells, scale)?
        }
        TypeDescriptor::Unsigned(_) => {
            let counts = matrix.read(Ok::<u64, Error>, combine_integer)?;
            Dataset::from_integer_csc(counts, genes, cells, scale)?
        }
        TypeDescriptor::Float(size) => {
            let counts = match size {
                FloatSize::U4 => {
                    matrix.read(|value: f32| real_expression(f64::from(value)), combine_real)?
                }
                FloatSize::U8 => matrix.read(real_expression, combine_real)?,
            };
            let matrix = counts.into_matrix(cells.len(), identifiers.len())?;
            Dataset::new_expression(matrix, genes, cells, scale)?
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

struct MatrixReader {
    data: H5Dataset,
    shape: [usize; 2],
    sparse: Option<SparseLayout>,
}

struct SparseLayout {
    compressed: CompressedLayout,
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
                let data = vector(&group, "data")?;
                let [outer, inner] = if csr { shape } else { [shape[1], shape[0]] };
                let compressed = CompressedLayout::read(
                    &vector(&group, "indptr")?,
                    &vector(&group, "indices")?,
                    outer,
                    inner,
                    data.size(),
                    "H5AD",
                )?;
                Ok(Self {
                    data,
                    shape,
                    sparse: Some(SparseLayout { compressed, csr }),
                })
            }
            _ => Err(Error::invalid(
                "H5AD expression must be a dataset or a sparse group",
            )),
        }
    }

    fn read<T, U>(
        self,
        convert: impl Fn(T) -> Result<U>,
        combine: impl Fn(&[(u32, U)]) -> Result<U>,
    ) -> Result<CscBuffers<U>>
    where
        T: H5Type + Copy + Default + PartialEq,
        U: Copy + Default + PartialEq,
    {
        let [n_cells, n_genes] = self.shape;
        let Some(SparseLayout { compressed, csr }) = self.sparse else {
            return dense_to_sparse(&self.data, n_cells, n_genes, convert);
        };
        let values = self
            .data
            .read_raw::<T>()
            .map_err(hdf_error)?
            .into_iter()
            .map(convert)
            .collect::<Result<Vec<_>>>()?;
        if compressed.indices.len() != values.len() {
            return Err(Error::invalid(
                "H5AD sparse indices and data differ in length",
            ));
        }
        let mut counts = if csr {
            CscBuffers {
                col_ptr: compressed.pointers,
                row_idx: compressed.indices,
                values,
            }
        } else {
            transpose_csc(compressed, &values, n_cells)?
        };
        counts.compact_columns(combine)?;
        Ok(counts)
    }
}

fn transpose_csc<T: Copy + Default>(
    layout: CompressedLayout,
    values: &[T],
    n_cells: usize,
) -> Result<CscBuffers<T>> {
    let mut col_ptr = pointers_for(n_cells)?;
    for &cell in &layout.indices {
        col_ptr[cell as usize + 1] += 1;
    }
    for i in 1..col_ptr.len() {
        col_ptr[i] += col_ptr[i - 1];
    }
    let mut cursors = col_ptr[..n_cells].to_vec();
    let mut row_idx = vec![0; values.len()];
    let mut output_values = vec![T::default(); values.len()];
    for (gene, range) in layout.pointers.windows(2).enumerate() {
        let start = range[0] as usize;
        let end = range[1] as usize;
        for (&cell, &value) in layout.indices[start..end].iter().zip(&values[start..end]) {
            let cursor = &mut cursors[cell as usize];
            row_idx[*cursor as usize] = gene as u32;
            output_values[*cursor as usize] = value;
            *cursor += 1;
        }
    }
    Ok(CscBuffers {
        col_ptr,
        row_idx,
        values: output_values,
    })
}

fn dense_to_sparse<T, U>(
    data: &H5Dataset,
    n_cells: usize,
    n_genes: usize,
    convert: impl Fn(T) -> Result<U>,
) -> Result<CscBuffers<U>>
where
    T: H5Type + Copy + Default + PartialEq,
{
    kira_scio::SoaCscMatrix::check_dims(n_cells, n_genes)
        .map_err(|error| Error::invalid(error.to_string()))?;
    let mut counts = CscBuffers {
        col_ptr: pointers_for(n_cells)?,
        row_idx: Vec::new(),
        values: Vec::new(),
    };
    if n_genes == 0 {
        return Ok(counts);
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
                    counts.row_idx.push(gene as u32);
                    counts.values.push(convert(value)?);
                }
            }
            counts.col_ptr[start + cell + 1] = counts.values.len() as u64;
        }
    }
    Ok(counts)
}

fn pointers_for(n_cells: usize) -> Result<Vec<u64>> {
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
    let ids = if group.loc_type_by_name(&index_name).map_err(hdf_error)? == LocationType::Group {
        non_null_labels(&group.group(&index_name).map_err(hdf_error)?)?
    } else {
        let index = vector(group, &index_name)?;
        require_encoding(&index, "string-array", "0.2.0")?;
        super::hdf5_strings::read_strings(&index)?
    };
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
        kind @ (TypeDescriptor::Integer(_)
        | TypeDescriptor::Unsigned(_)
        | TypeDescriptor::Float(_)
        | TypeDescriptor::Boolean) => {
            require_encoding(data, "array", "0.2.0")?;
            Ok(match kind {
                TypeDescriptor::Integer(_) => {
                    Column::Integer(data.read_raw::<i64>().map_err(hdf_error)?)
                }
                TypeDescriptor::Unsigned(_) => {
                    Column::Unsigned(data.read_raw::<u64>().map_err(hdf_error)?)
                }
                TypeDescriptor::Boolean => {
                    Column::Boolean(data.read_raw::<bool>().map_err(hdf_error)?)
                }
                _ => Column::Numeric(data.read_raw::<f64>().map_err(hdf_error)?),
            })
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

fn read_nullable_strings(group: &Group) -> Result<Vec<Option<String>>> {
    require_encoding(group, "nullable-string-array", "0.1.0")?;
    let mask = vector(group, "mask")?;
    require_encoding(&mask, "array", "0.2.0")?;
    if descriptor(&mask)? != TypeDescriptor::Boolean {
        return Err(Error::invalid("H5AD nullable string mask must be boolean"));
    }
    let values = vector(group, "values")?;
    require_encoding(&values, "string-array", "0.2.0")?;
    if mask.size() != values.size() {
        return Err(Error::invalid(
            "H5AD nullable column values and mask differ in length",
        ));
    }
    Ok(super::hdf5_strings::read_strings(&values)?
        .into_iter()
        .zip(mask.read_raw::<bool>().map_err(hdf_error)?)
        .map(|(value, missing)| (!missing).then_some(value))
        .collect())
}

fn non_null_labels(group: &Group) -> Result<Vec<String>> {
    read_nullable_strings(group)?
        .into_iter()
        .map(|value| {
            value.ok_or_else(|| {
                Error::invalid(format!("H5AD {} contains a missing label", group.name()))
            })
        })
        .collect()
}

fn read_encoded_column(group: &Group) -> Result<Column> {
    let kind = string_attr(group, "encoding-type")?;
    match kind.as_str() {
        "categorical" => {
            require_encoding(group, &kind, "0.2.0")?;
            let categories = if group.loc_type_by_name("categories").map_err(hdf_error)?
                == LocationType::Group
            {
                non_null_labels(&group.group("categories").map_err(hdf_error)?)?
            } else {
                let categories = vector(group, "categories")?;
                match descriptor(&categories)? {
                    TypeDescriptor::Integer(_) => numeric_labels::<i64>(&categories)?,
                    TypeDescriptor::Unsigned(_) => numeric_labels::<u64>(&categories)?,
                    TypeDescriptor::Float(_) => numeric_labels::<f64>(&categories)?,
                    TypeDescriptor::Boolean => numeric_labels::<bool>(&categories)?,
                    _ => {
                        require_encoding(&categories, "string-array", "0.2.0")?;
                        super::hdf5_strings::read_strings(&categories)?
                    }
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
        "nullable-string-array" => Ok(Column::Categorical(Categorical::from_values(
            &read_nullable_strings(group)?,
        )?)),
        "nullable-integer" | "nullable-boolean" => {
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
            match (kind.as_str(), read_array_column(&values)?) {
                ("nullable-integer", Column::Integer(v)) => Ok(Column::NullableInteger(v, mask)),
                ("nullable-integer", Column::Unsigned(v)) => Ok(Column::NullableUnsigned(v, mask)),
                ("nullable-boolean", Column::Boolean(v)) => Ok(Column::NullableBoolean(v, mask)),
                _ => Err(Error::invalid("unexpected nullable annotation data type")),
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
