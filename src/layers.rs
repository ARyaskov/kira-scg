//! Assays have independent feature universes and share a barcode registry.
//! Each layer owns its CSC columns and explicit axes, including partial assays.
use crate::{
    Error, Matrix, Result,
    types::{Cell, CscBuffers, Dataset, ExpressionScale, Gene, is_mitochondrial},
};
use flate2::{Compression, read::GzDecoder, write::GzEncoder};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, HashMap, HashSet},
    fs::File,
    io::{BufReader, BufWriter, Write},
    path::Path,
};
mod command;
pub use command::{Args, run};

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
struct Feature {
    id: String,
    symbol: String,
    kind: String,
}

#[derive(Debug, Serialize, Deserialize)]
enum Values {
    Integer(Vec<u64>),
    Float(Vec<f32>),
}

#[derive(Debug, Serialize, Deserialize)]
struct Layer {
    cells: Vec<String>,
    features: Vec<Feature>,
    scale: ExpressionScale,
    offsets: Vec<u64>,
    rows: Vec<u32>,
    values: Values,
}

fn valid(s: &str) -> bool {
    !s.trim().is_empty() && !s.contains(['\t', '\r', '\n', '\0'])
}
fn key(s: &str) -> bool {
    valid(s) && !s.contains('/')
}

impl Layer {
    fn from_data(data: &Dataset) -> Self {
        let matrix = data.matrix();
        Self {
            cells: data.cells().iter().map(|c| c.id.to_string()).collect(),
            features: data
                .genes()
                .iter()
                .map(|g| Feature {
                    id: g.id.to_string(),
                    symbol: g.name.to_string(),
                    kind: g.feature_type().to_string(),
                })
                .collect(),
            scale: data.expression().scale,
            offsets: matrix.col_ptr().to_vec(),
            rows: matrix.row_idx().to_vec(),
            values: match data.integer_expression() {
                Some(v) => Values::Integer(v.to_vec()),
                None => Values::Float(matrix.values().to_vec()),
            },
        }
    }
    fn validate(&self) -> Result<()> {
        self.scale.validate()?;
        let mut ids = HashSet::new();
        if self.features.is_empty()
            || self.cells.is_empty()
            || self.features.iter().any(|g| {
                !valid(&g.id)
                    || !valid(&g.kind)
                    || g.symbol.contains(['\t', '\r', '\n'])
                    || !ids.insert(&g.id)
            })
        {
            return Err(Error::invalid("invalid or duplicate assay features"));
        }
        ids.clear();
        if self.cells.iter().any(|x| !valid(x) || !ids.insert(x)) {
            return Err(Error::invalid("invalid or duplicate layer barcodes"));
        }
        Matrix::check_dims(self.cells.len(), self.features.len())?;
        let nz = self.rows.len();
        let invalid = match &self.values {
            Values::Integer(v) => {
                v.len() != nz || v.contains(&0) || self.scale == ExpressionScale::RawRealCounts
            }
            Values::Float(v) => {
                v.len() != nz
                    || self.scale == ExpressionScale::RawIntegerCounts
                    || v.iter().any(|&x| {
                        !x.is_finite()
                            || x == 0.
                            || (x < 0. && self.scale != ExpressionScale::OtherTransformed)
                    })
            }
        };
        if invalid
            || self.offsets.len() != self.cells.len() + 1
            || self.offsets.first() != Some(&0)
            || self.offsets.last() != Some(&(nz as u64))
            || !self.offsets.is_sorted()
            || self.rows.iter().any(|&r| r as usize >= self.features.len())
            || self
                .offsets
                .windows(2)
                .any(|p| !self.rows[p[0] as usize..p[1] as usize].is_sorted_by(|a, b| a < b))
        {
            return Err(Error::invalid("invalid layer CSC or expression scale"));
        }
        Ok(())
    }
    fn dataset(&self) -> Result<Dataset> {
        let genes: Vec<_> = self
            .features
            .iter()
            .map(|g| Gene {
                id: g.id.as_str().into(),
                name: g.symbol.as_str().into(),
                kind: Some(g.kind.as_str().into()),
                is_mito: is_mitochondrial(&g.id, &g.symbol),
            })
            .collect();
        let cells: Vec<_> = self
            .cells
            .iter()
            .map(|id| Cell {
                id: id.as_str().into(),
            })
            .collect();
        match &self.values {
            Values::Integer(v) => Dataset::from_integer_csc(
                CscBuffers {
                    col_ptr: self.offsets.clone(),
                    row_idx: self.rows.clone(),
                    values: v.clone(),
                },
                genes,
                cells,
                self.scale,
            ),
            Values::Float(v) => Dataset::new_expression(
                Matrix::try_from_csc(
                    cells.len(),
                    genes.len(),
                    self.offsets.clone(),
                    self.rows.clone(),
                    v.clone(),
                )?,
                genes,
                cells,
                self.scale,
            ),
        }
    }
    fn empty(&self, features: Vec<Feature>) -> Self {
        Self {
            cells: vec![],
            features,
            scale: self.scale,
            offsets: vec![0],
            rows: vec![],
            values: match self.values {
                Values::Integer(_) => Values::Integer(vec![]),
                Values::Float(_) => Values::Float(vec![]),
            },
        }
    }
    fn append(&mut self, source: &Self, col: usize, remap: Option<&[u32]>) -> Result<()> {
        let range = source.offsets[col] as usize..source.offsets[col + 1] as usize;
        if self.scale != source.scale {
            return Err(Error::invalid("incompatible layer scales"));
        }
        let mut positions: Vec<_> = range
            .map(|i| {
                (
                    remap.map_or(source.rows[i], |m| m[source.rows[i] as usize]),
                    i,
                )
            })
            .collect();
        if remap.is_some() {
            positions.sort_unstable();
        }
        for (row, i) in positions {
            self.rows.push(row);
            match (&mut self.values, &source.values) {
                (Values::Integer(a), Values::Integer(b)) => a.push(b[i]),
                (Values::Float(a), Values::Float(b)) => a.push(b[i]),
                _ => return Err(Error::invalid("incompatible layer encodings")),
            }
        }
        self.offsets.push(self.rows.len() as u64);
        self.cells.push(source.cells[col].clone());
        Ok(())
    }
}

#[derive(Debug, Serialize, Deserialize)]
struct Assay {
    layers: BTreeMap<String, Layer>,
    // Registry order is independent of layer names or the order of a join.
    features: Vec<Feature>,
    cells: Vec<String>,
}

#[derive(Debug, Serialize, Deserialize)]
pub struct Experiment {
    version: u32,
    cells: Vec<String>,
    assays: BTreeMap<String, Assay>,
}

impl Default for Experiment {
    fn default() -> Self {
        Self {
            version: 1,
            cells: vec![],
            assays: BTreeMap::new(),
        }
    }
}
fn extend(axis: &mut Vec<String>, values: &[String]) {
    let known: HashSet<_> = axis.iter().cloned().collect();
    axis.extend(values.iter().filter(|x| !known.contains(*x)).cloned());
}
impl Experiment {
    pub fn cells(&self) -> &[String] {
        &self.cells
    }
    pub fn assays(&self) -> impl Iterator<Item = &str> {
        self.assays.keys().map(String::as_str)
    }
    fn assay(&self, key: &str) -> Result<&Assay> {
        self.assays
            .get(key)
            .ok_or_else(|| Error::invalid("unknown assay"))
    }
    pub fn layers(&self, assay: &str) -> Result<impl Iterator<Item = &str>> {
        Ok(self.assay(assay)?.layers.keys().map(String::as_str))
    }
    fn get(&self, a: &str, l: &str) -> Result<&Layer> {
        self.assay(a)?
            .layers
            .get(l)
            .ok_or_else(|| Error::invalid("unknown layer"))
    }
    pub fn dataset(&self, assay: &str, layer: &str) -> Result<Dataset> {
        self.get(assay, layer)?.dataset()
    }
    pub fn insert(&mut self, a: &str, l: &str, data: &Dataset) -> Result<()> {
        self.add(a, l, Layer::from_data(data))
    }
    fn add(&mut self, a: &str, l: &str, layer: Layer) -> Result<()> {
        if !key(a) || !key(l) {
            return Err(Error::invalid("invalid assay or layer name"));
        }
        layer.validate()?;
        let assay = self.assays.entry(a.to_owned()).or_insert_with(|| Assay {
            layers: BTreeMap::new(),
            features: vec![],
            cells: vec![],
        });
        if assay.layers.contains_key(l) {
            return Err(Error::invalid("duplicate layer"));
        }
        let known: HashMap<_, _> = assay.features.iter().map(|g| (&g.id, g)).collect();
        let mut more = vec![];
        for g in &layer.features {
            if let Some(prev) = known.get(&g.id) {
                if *prev != g {
                    return Err(Error::invalid(
                        "conflicting feature annotations within assay",
                    ));
                }
            } else {
                more.push(g.clone());
            }
        }
        assay.features.extend(more);
        extend(&mut self.cells, &layer.cells);
        extend(&mut assay.cells, &layer.cells);
        assay.layers.insert(l.to_owned(), layer);
        Ok(())
    }
    /// Split a layer by keyed groups. Check every destination before mutation.
    pub fn split(&mut self, a: &str, l: &str, groups: &HashMap<String, String>) -> Result<()> {
        let src = self.get(a, l)?;
        let mut output = BTreeMap::new();
        for (i, cell) in src.cells.iter().enumerate() {
            let group = groups
                .get(cell)
                .filter(|x| key(x))
                .ok_or_else(|| Error::invalid("missing or invalid group for layer cell"))?;
            let name = format!("{l}.{group}");
            if self.assay(a)?.layers.contains_key(&name) {
                return Err(Error::invalid("split destination exists"));
            }
            output
                .entry(name)
                .or_insert_with(|| src.empty(src.features.clone()))
                .append(src, i, None)?;
        }
        let assay = self.assays.get_mut(a).unwrap();
        assay.layers.remove(l);
        assay.layers.extend(output);
        Ok(())
    }
    /// Join disjoint cell sets. Absent features are structural zeros.
    pub fn join(&mut self, a: &str, names: &[String], target: &str) -> Result<()> {
        let assay = self.assay(a)?;
        if names.len() < 2 || !key(target) || assay.layers.contains_key(target) {
            return Err(Error::invalid(
                "join requires multiple layers and a new destination",
            ));
        }
        let mut columns = HashMap::new();
        let mut genes = HashSet::new();
        let mut sources = vec![];
        for name in names {
            let layer = self.get(a, name)?;
            for (i, c) in layer.cells.iter().enumerate() {
                if columns.insert(c, (sources.len(), i)).is_some() {
                    return Err(Error::invalid("join contains overlapping cell IDs"));
                }
            }
            genes.extend(layer.features.iter().map(|g| &g.id));
            sources.push(layer);
        }
        let features: Vec<_> = assay
            .features
            .iter()
            .filter(|g| genes.contains(&g.id))
            .cloned()
            .collect();
        let map: HashMap<_, _> = features
            .iter()
            .enumerate()
            .map(|(i, g)| (&g.id, i as u32))
            .collect();
        let remaps: Vec<Vec<_>> = sources
            .iter()
            .map(|s| s.features.iter().map(|g| map[&g.id]).collect())
            .collect();
        let mut joined = sources[0].empty(features);
        for cell in &assay.cells {
            if let Some(&(j, col)) = columns.get(cell) {
                joined.append(sources[j], col, Some(&remaps[j]))?;
            }
        }
        joined.validate()?;
        let assay = self.assays.get_mut(a).unwrap();
        for name in names {
            assay.layers.remove(name);
        }
        assay.layers.insert(target.into(), joined);
        Ok(())
    }
    pub fn save(&self, path: &Path) -> Result<()> {
        if self.assays.is_empty() {
            return Err(Error::invalid("empty experiment"));
        }
        crate::output::write_atomic(path, |tmp| {
            let file = File::create(tmp).map_err(|e| Error::io(tmp, e))?;
            let mut out = BufWriter::new(GzEncoder::new(BufWriter::new(file), Compression::fast()));
            serde_json::to_writer(&mut out, self).map_err(|e| Error::invalid(e.to_string()))?;
            out.into_inner()
                .map_err(|e| Error::io(tmp, e.into_error()))?
                .finish()
                .and_then(|mut f| f.flush())
                .map_err(|e| Error::io(tmp, e))
        })
    }
    pub fn open(path: &Path) -> Result<Self> {
        let f = File::open(path).map_err(|e| Error::io(path, e))?;
        let exp: Self = serde_json::from_reader(BufReader::new(GzDecoder::new(BufReader::new(f))))
            .map_err(|e| Error::invalid(e.to_string()))?;
        if exp.version != 1 || exp.assays.is_empty() {
            return Err(Error::invalid("invalid experiment version or empty object"));
        }
        let mut all = HashSet::new();
        for (a, assay) in &exp.assays {
            if !key(a) || assay.layers.is_empty() {
                return Err(Error::invalid("invalid assay"));
            }
            let mut cells = HashSet::new();
            let mut features = HashMap::new();
            for (l, layer) in &assay.layers {
                if !key(l) {
                    return Err(Error::invalid("invalid layer name"));
                }
                layer.validate()?;
                cells.extend(&layer.cells);
                for g in &layer.features {
                    if features.insert(&g.id, g).is_some_and(|prev| prev != g) {
                        return Err(Error::invalid("conflicting feature annotations"));
                    }
                }
            }
            all.extend(cells.iter().copied());
            if assay.cells.iter().any(|c| !cells.remove(c))
                || !cells.is_empty()
                || assay
                    .features
                    .iter()
                    .any(|g| features.remove(&g.id) != Some(g))
                || !features.is_empty()
            {
                return Err(Error::invalid("inconsistent assay axes"));
            }
        }
        if exp.cells.iter().any(|x| !all.remove(x)) || !all.is_empty() {
            return Err(Error::invalid("inconsistent cell registry"));
        }
        Ok(exp)
    }
}
