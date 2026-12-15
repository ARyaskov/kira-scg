//! Barcode-aligned cell annotations and deterministic categorical grouping.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::Path;

use serde::Serialize;

use crate::types::Cell;
use crate::{Error, Result};

const MISSING_GROUP: u32 = u32::MAX;

/// AnnData-compatible codes use -1 for missing values.
#[derive(Debug, Clone)]
pub struct Categorical {
    categories: Vec<String>,
    codes: Vec<i32>,
    ordered: bool,
}

impl Categorical {
    pub fn new(categories: Vec<String>, codes: Vec<i32>, ordered: bool) -> Result<Self> {
        let mut seen = HashSet::new();
        if categories.iter().any(|value| !seen.insert(value))
            || codes
                .iter()
                .any(|&code| code < -1 || (code >= 0 && code as usize >= categories.len()))
        {
            return Err(Error::invalid("invalid categorical dictionary or code"));
        }
        Ok(Self {
            categories,
            codes,
            ordered,
        })
    }

    pub fn from_values(values: &[Option<String>]) -> Result<Self> {
        let mut column = CategoryBuilder::new(values.len());
        for (cell, value) in values.iter().enumerate() {
            if let Some(value) = value {
                column.set(cell, value)?;
            }
        }
        Ok(column.finish())
    }

    pub fn categories(&self) -> &[String] {
        &self.categories
    }

    pub fn codes(&self) -> &[i32] {
        &self.codes
    }

    pub fn ordered(&self) -> bool {
        self.ordered
    }

    pub fn value(&self, cell: usize) -> Option<&str> {
        let code = usize::try_from(*self.codes.get(cell)?).ok()?;
        self.categories.get(code).map(String::as_str)
    }
}

struct CategoryBuilder {
    ids: HashMap<String, i32>,
    codes: Vec<i32>,
}

impl CategoryBuilder {
    fn new(rows: usize) -> Self {
        Self {
            ids: HashMap::new(),
            codes: vec![-1; rows],
        }
    }

    fn set(&mut self, cell: usize, value: &str) -> Result<()> {
        let code = if let Some(&id) = self.ids.get(value) {
            id
        } else {
            let id = i32::try_from(self.ids.len())
                .map_err(|_| Error::invalid("too many metadata categories"))?;
            self.ids.insert(value.to_owned(), id);
            id
        };
        self.codes[cell] = code;
        Ok(())
    }

    fn finish(mut self) -> Categorical {
        let mut labels: Vec<_> = self.ids.into_iter().collect();
        labels.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        let mut mapping = vec![0; labels.len()];
        let categories = labels
            .into_iter()
            .enumerate()
            .map(|(new_id, (label, old_id))| {
                mapping[old_id as usize] = new_id as i32;
                label
            })
            .collect();
        for code in &mut self.codes {
            if *code >= 0 {
                *code = mapping[*code as usize];
            }
        }
        Categorical {
            categories,
            codes: self.codes,
            ordered: false,
        }
    }
}

enum ImportColumn {
    Categorical(CategoryBuilder),
    Numeric(Vec<f64>),
}

#[derive(Debug, Default, Clone, Copy, clap::ValueEnum)]
pub enum ConflictPolicy {
    Error,
    #[default]
    Replace,
    Rename,
}

#[derive(Debug, Clone)]
pub enum Column {
    Integer(Vec<i64>),
    NullableInteger(Vec<i64>, Vec<bool>),
    Unsigned(Vec<u64>),
    NullableUnsigned(Vec<u64>, Vec<bool>),
    Boolean(Vec<bool>),
    NullableBoolean(Vec<bool>, Vec<bool>),
    Categorical(Categorical),
    /// NaN denotes a missing value.
    Numeric(Vec<f64>),
}

#[derive(Debug)]
pub struct CellMetadata {
    rows: usize,
    columns: BTreeMap<String, Column>,
}

impl CellMetadata {
    pub fn new(rows: usize) -> Self {
        Self {
            rows,
            columns: BTreeMap::new(),
        }
    }

    pub fn insert(&mut self, name: String, column: Column) -> Result<()> {
        if name.is_empty() || name.contains(['/', '\0']) || name == "." || name == ".." {
            return Err(Error::invalid("invalid metadata column name"));
        }
        let len = match &column {
            Column::Integer(v) => v.len(),
            Column::NullableInteger(v, mask) => {
                if mask.len() != v.len() {
                    return Err(Error::invalid("metadata mask length mismatch"));
                }
                v.len()
            }
            Column::Unsigned(v) => v.len(),
            Column::NullableUnsigned(v, mask) => {
                if mask.len() != v.len() {
                    return Err(Error::invalid("metadata mask length mismatch"));
                }
                v.len()
            }
            Column::Boolean(v) => v.len(),
            Column::NullableBoolean(v, mask) => {
                if mask.len() != v.len() {
                    return Err(Error::invalid("metadata mask length mismatch"));
                }
                v.len()
            }
            Column::Categorical(values) => values.codes().len(),
            Column::Numeric(values) => {
                if values.iter().any(|value| value.is_infinite()) {
                    return Err(Error::invalid(format!(
                        "metadata column {name} contains infinity"
                    )));
                }
                values.len()
            }
        };
        if len != self.rows {
            return Err(Error::invalid(format!(
                "metadata column {name} has incorrect length"
            )));
        }
        if self.columns.contains_key(&name) {
            return Err(Error::invalid(format!("duplicate metadata column {name}")));
        }
        self.columns.insert(name, column);
        Ok(())
    }

    pub(crate) fn composite_key(&mut self, columns: &[String], name: &str) -> Result<()> {
        let names: Vec<_> = columns.iter().map(String::as_str).collect();
        let groups = self.group_by(&names, 1)?;
        let labels = groups
            .groups
            .iter()
            .map(|g| {
                if g.labels.iter().any(String::is_empty) {
                    return Err(Error::invalid("empty composite sample key"));
                }
                serde_json::to_string(&g.labels).map_err(|e| Error::invalid(e.to_string()))
            })
            .collect::<Result<Vec<_>>>()?;
        let codes = groups
            .iter()
            .map(|v| {
                v.map_or(Ok(-1), |i| {
                    i32::try_from(i).map_err(|_| Error::invalid("too many sample keys"))
                })
            })
            .collect::<Result<Vec<_>>>()?;
        self.insert(
            name.to_owned(),
            Column::Categorical(Categorical::new(labels, codes, false)?),
        )
    }

    pub(crate) fn categorize(&mut self, name: &str) -> Result<()> {
        let column = self
            .columns
            .get_mut(name)
            .ok_or_else(|| Error::invalid(format!("missing metadata column {name}")))?;
        if matches!(column, Column::Categorical(_)) {
            return Ok(());
        }
        let mut builder = CategoryBuilder::new(self.rows);
        for row in 0..self.rows {
            let label = match &*column {
                Column::Integer(v) => v[row].to_string(),
                Column::NullableInteger(v, mask) => {
                    if mask[row] {
                        continue;
                    }
                    v[row].to_string()
                }
                Column::Unsigned(v) => v[row].to_string(),
                Column::NullableUnsigned(v, mask) => {
                    if mask[row] {
                        continue;
                    }
                    v[row].to_string()
                }
                Column::Boolean(v) => v[row].to_string(),
                Column::NullableBoolean(v, mask) => {
                    if mask[row] {
                        continue;
                    }
                    v[row].to_string()
                }
                Column::Numeric(v) if v[row].is_nan() => continue,
                Column::Numeric(v)
                    if v[row].fract() == 0.0 && v[row].abs() < 9007199254740992.0 =>
                {
                    (v[row] as i64).to_string()
                }
                _ => {
                    return Err(Error::invalid(format!(
                        "column {name} requires exact integer labels"
                    )));
                }
            };
            builder.set(row, &label)?;
        }
        *column = Column::Categorical(builder.finish());
        Ok(())
    }

    pub fn binary_flag(&self, name: &str, row: usize) -> Option<bool> {
        match self.column(name)? {
            Column::Boolean(v) => Some(v[row]),
            Column::NullableBoolean(v, mask) if !mask[row] => Some(v[row]),
            Column::NullableInteger(v, mask) if !mask[row] && matches!(v[row], 0 | 1) => {
                Some(v[row] == 1)
            }
            Column::NullableUnsigned(v, mask) if !mask[row] && v[row] < 2 => Some(v[row] == 1),
            Column::Integer(v) if matches!(v[row], 0 | 1) => Some(v[row] == 1),
            Column::Unsigned(v) if v[row] < 2 => Some(v[row] == 1),
            Column::Numeric(v) if matches!(v[row], 0.0 | 1.0) => Some(v[row] == 1.0),
            _ => None,
        }
    }

    pub fn column(&self, name: &str) -> Option<&Column> {
        self.columns.get(name)
    }

    pub fn columns(&self) -> impl Iterator<Item = (&str, &Column)> {
        self.columns
            .iter()
            .map(|(name, column)| (name.as_str(), column))
    }

    pub(crate) fn merge(&mut self, other: Self) -> Result<()> {
        if self.rows != other.rows {
            return Err(Error::invalid(
                "metadata row count does not match cell axis",
            ));
        }
        if let Some(name) = other
            .columns
            .keys()
            .find(|name| self.columns.contains_key(*name))
        {
            return Err(Error::invalid(format!("duplicate metadata column {name}")));
        }
        self.columns.extend(other.columns);
        Ok(())
    }

    pub(crate) fn filter(mut self, keep: &[bool], kept: usize) -> Self {
        self.rows = kept;
        for column in self.columns.values_mut() {
            match column {
                Column::Categorical(values) => retain_cells(&mut values.codes, keep),
                Column::Numeric(values) => retain_cells(values, keep),
                Column::Integer(values) => retain_cells(values, keep),
                Column::NullableInteger(values, mask) => {
                    retain_cells(values, keep);
                    retain_cells(mask, keep);
                }
                Column::Unsigned(values) => retain_cells(values, keep),
                Column::NullableUnsigned(values, mask) => {
                    retain_cells(values, keep);
                    retain_cells(mask, keep);
                }
                Column::Boolean(values) => retain_cells(values, keep),
                Column::NullableBoolean(values, mask) => {
                    retain_cells(values, keep);
                    retain_cells(mask, keep);
                }
            }
        }
        self
    }

    /// Assign cells to tuples of category codes. Cells missing any key are excluded.
    pub fn group_by(&self, names: &[&str], min_size: usize) -> Result<GroupAssignments> {
        if names.is_empty() || names.iter().collect::<HashSet<_>>().len() != names.len() {
            return Err(Error::invalid(
                "grouping requires distinct categorical columns",
            ));
        }
        let columns = names
            .iter()
            .map(|&name| match self.column(name) {
                Some(Column::Categorical(values)) => Ok(values),
                _ => Err(Error::invalid(format!(
                    "grouping column {name} is missing or numeric"
                ))),
            })
            .collect::<Result<Vec<_>>>()?;
        let mut assignments = Vec::with_capacity(self.rows);
        let mut ids = HashMap::<Vec<i32>, u32>::new();
        let mut sizes = Vec::new();
        let mut key = vec![-1; columns.len()];
        for cell in 0..self.rows {
            for (code, column) in key.iter_mut().zip(&columns) {
                *code = column.codes[cell];
            }
            if key.contains(&-1) {
                assignments.push(MISSING_GROUP);
                continue;
            }
            let group = if let Some(&id) = ids.get(&key) {
                id
            } else {
                let id = u32::try_from(sizes.len())
                    .ok()
                    .filter(|&id| id != MISSING_GROUP)
                    .ok_or_else(|| Error::invalid("too many groups"))?;
                ids.insert(key.clone(), id);
                sizes.push(0);
                id
            };
            sizes[group as usize] += 1;
            assignments.push(group);
        }
        let mut ordered: Vec<_> = ids.into_iter().collect();
        ordered.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        let mut groups = Vec::with_capacity(ordered.len());
        let mut remap = vec![0; ordered.len()];
        for (index, (key, id)) in ordered.into_iter().enumerate() {
            let labels = key
                .iter()
                .zip(&columns)
                .map(|(&code, column)| column.categories[code as usize].clone())
                .collect::<Vec<_>>();
            let size = sizes[id as usize];
            if size < min_size {
                return Err(Error::invalid(format!(
                    "group {labels:?} has {size} cells, below minimum {min_size}"
                )));
            }
            remap[id as usize] = index as u32;
            groups.push(Group { labels, size });
        }
        for id in &mut assignments {
            if *id != MISSING_GROUP {
                *id = remap[*id as usize];
            }
        }
        Ok(GroupAssignments {
            keys: names.iter().map(|&s| s.to_owned()).collect(),
            assignments,
            groups,
        })
    }
}

fn retain_cells<T>(values: &mut Vec<T>, keep: &[bool]) {
    let mut keep = keep.iter();
    values.retain(|_| *keep.next().expect("metadata has the validated cell axis"));
}

#[derive(Debug, Serialize)]
pub struct Group {
    pub labels: Vec<String>,
    pub size: usize,
}

#[derive(Debug)]
pub struct GroupAssignments {
    pub(crate) keys: Vec<String>,
    assignments: Vec<u32>,
    groups: Vec<Group>,
}

impl GroupAssignments {
    /// Pool disjoint group sets in the original cell order. Without a reference
    /// the complement contains every assigned cell outside the selected set.
    pub fn pooled(&self, selected: &[usize], reference: &[usize], minimum: usize) -> Result<Self> {
        if selected.is_empty() || minimum == 0 {
            return Err(Error::invalid(
                "pooling requires a nonempty selection and positive minimum",
            ));
        }
        let mut mapping = vec![MISSING_GROUP; self.groups.len()];
        for (target, set) in [(0, selected), (1, reference)] {
            for &source in set {
                let slot = mapping
                    .get_mut(source)
                    .ok_or_else(|| Error::invalid("unknown group in pool"))?;
                if *slot != MISSING_GROUP {
                    return Err(Error::invalid(
                        "pooled groups must be distinct and disjoint",
                    ));
                }
                *slot = target;
            }
        }
        if reference.is_empty() {
            mapping
                .iter_mut()
                .filter(|x| **x == MISSING_GROUP)
                .for_each(|x| *x = 1);
        }
        let mut sizes = [0; 2];
        let assignments = self
            .iter()
            .map(|id| {
                let code = id.map_or(MISSING_GROUP, |i| mapping[i]);
                if code != MISSING_GROUP {
                    sizes[code as usize] += 1;
                }
                code
            })
            .collect();
        if sizes.iter().any(|&size| size < minimum) {
            return Err(Error::invalid(
                "pooled contrast has fewer cells than the requested minimum",
            ));
        }
        let groups = sizes
            .into_iter()
            .enumerate()
            .map(|(target, size)| {
                let members: Vec<_> = self
                    .groups
                    .iter()
                    .zip(&mapping)
                    .filter_map(|(g, &code)| (code == target as u32).then_some(&g.labels))
                    .collect();
                let name =
                    serde_json::to_string(&members).map_err(|e| Error::invalid(e.to_string()))?;
                Ok(Group {
                    labels: vec![name],
                    size,
                })
            })
            .collect::<Result<_>>()?;
        Ok(Self {
            keys: vec!["pool".into()],
            assignments,
            groups,
        })
    }

    pub fn groups(&self) -> &[Group] {
        &self.groups
    }

    pub fn n_cells(&self) -> usize {
        self.assignments.len()
    }

    pub fn iter(&self) -> impl ExactSizeIterator<Item = Option<usize>> + '_ {
        self.assignments.iter().map(|&id| group_id(id))
    }

    pub fn group_of(&self, cell: usize) -> Option<usize> {
        self.assignments.get(cell).and_then(|&id| group_id(id))
    }
}

fn group_id(id: u32) -> Option<usize> {
    (id != MISSING_GROUP).then_some(id as usize)
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum MatchPolicy {
    #[default]
    Strict,
    Permissive,
}

#[derive(Default)]
pub struct ImportOptions<'a> {
    pub matching: MatchPolicy,
    pub numeric: &'a [&'a str],
}

#[derive(Debug, Serialize)]
pub struct MatchReport {
    pub matched: usize,
    pub missing: Vec<String>,
    pub unmatched: Vec<String>,
}

pub(crate) fn read_aligned(
    path: &Path,
    cells: &[Cell],
    options: &ImportOptions<'_>,
) -> Result<(CellMetadata, MatchReport)> {
    let delimiter = match path.extension().and_then(|ext| ext.to_str()) {
        Some(ext) if ext.eq_ignore_ascii_case("csv") => b',',
        Some(ext) if ext.eq_ignore_ascii_case("tsv") => b'\t',
        _ => {
            return Err(Error::invalid(
                "cell metadata file must end in .csv or .tsv",
            ));
        }
    };
    let parse_error = |error| Error::invalid(format!("metadata {}: {error}", path.display()));
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(delimiter)
        .from_path(path)
        .map_err(parse_error)?;
    let headers = reader.headers().map_err(parse_error)?.clone();
    let names: HashSet<_> = headers.iter().collect();
    if names.len() != headers.len() {
        return Err(Error::invalid("duplicate metadata headers"));
    }
    let barcode = headers
        .iter()
        .position(|name| name == "barcode")
        .ok_or_else(|| Error::invalid("metadata requires a barcode column"))?;
    if options
        .numeric
        .iter()
        .any(|&name| name == "barcode" || !names.contains(name))
    {
        return Err(Error::invalid(
            "numeric metadata column is absent or is the barcode",
        ));
    }
    let mut cell_indices = HashMap::with_capacity(cells.len());
    for (index, cell) in cells.iter().enumerate() {
        if cell.id.is_empty() || cell_indices.insert(cell.id.as_ref(), index).is_some() {
            return Err(Error::invalid(
                "dataset barcodes must be non-empty and unique",
            ));
        }
    }
    let mut columns: Vec<_> = headers
        .iter()
        .enumerate()
        .filter(|(index, _)| *index != barcode)
        .map(|(index, name)| {
            let column = if options.numeric.contains(&name) {
                ImportColumn::Numeric(vec![f64::NAN; cells.len()])
            } else {
                ImportColumn::Categorical(CategoryBuilder::new(cells.len()))
            };
            (index, column)
        })
        .collect();
    let mut report = MatchReport {
        matched: 0,
        missing: Vec::new(),
        unmatched: Vec::new(),
    };
    let mut unseen_ids = HashSet::new();
    let mut matched = vec![false; cells.len()];
    let mut row = csv::StringRecord::new();
    while reader.read_record(&mut row).map_err(parse_error)? {
        let id = &row[barcode];
        let position = cell_indices.get(id).copied();
        let duplicate = match position {
            Some(cell) => matched[cell],
            None => !unseen_ids.insert(id.to_owned()),
        };
        if id.is_empty() || duplicate {
            return Err(Error::invalid(format!(
                "empty or duplicate metadata barcode {id:?}"
            )));
        }
        let Some(cell) = position else {
            report.unmatched.push(id.to_owned());
            continue;
        };
        report.matched += 1;
        matched[cell] = true;
        for (index, column) in &mut columns {
            let value = &row[*index];
            if value.is_empty() {
                continue;
            }
            match column {
                ImportColumn::Categorical(builder) => builder.set(cell, value)?,
                ImportColumn::Numeric(values) => {
                    values[cell] = value
                        .parse::<f64>()
                        .ok()
                        .filter(|value| value.is_finite())
                        .ok_or_else(|| {
                            Error::invalid(format!(
                                "invalid numeric metadata in {}",
                                &headers[*index]
                            ))
                        })?;
                }
            }
        }
    }
    report.missing = cells
        .iter()
        .zip(matched)
        .filter(|(_, matched)| !matched)
        .map(|(cell, _)| cell.id.to_string())
        .collect();
    if options.matching == MatchPolicy::Strict
        && (!report.missing.is_empty() || !report.unmatched.is_empty())
    {
        return Err(Error::invalid(format!(
            "metadata barcode mismatch: {} missing (first {:?}), {} unmatched (first {:?})",
            report.missing.len(),
            report.missing.first(),
            report.unmatched.len(),
            report.unmatched.first()
        )));
    }
    let mut metadata = CellMetadata::new(cells.len());
    for (index, column) in columns {
        let column = match column {
            ImportColumn::Numeric(values) => Column::Numeric(values),
            ImportColumn::Categorical(builder) => Column::Categorical(builder.finish()),
        };
        metadata.insert(headers[index].to_owned(), column)?;
    }
    Ok((metadata, report))
}
