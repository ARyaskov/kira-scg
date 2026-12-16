use std::{
    collections::{BTreeMap, HashMap, HashSet},
    fs::File,
    io::{BufReader, Write},
    path::Path,
};

use serde::{Deserialize, Serialize};

use super::{
    disk::DiskMatrix,
    leverage::{library, normalized},
    writer,
};
use crate::{
    Error, Result,
    mapping::projection::{ProjectionConfig, project_neighbors},
};

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Feature {
    pub id: String,
    pub offset: f64,
    pub multiplier: f64,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Model {
    version: u32,
    seed: u64,
    features: Vec<Feature>,
    loadings: Vec<f32>,
    pub components: usize,
    clip: Option<f64>,
    barcodes: Vec<String>,
    pub scores: Vec<f32>,
    pub labels: Vec<u32>,
    pub embedding: Vec<f32>,
}

impl Model {
    pub fn new(
        seed: u64,
        features: Vec<Feature>,
        loadings: Vec<f32>,
        components: usize,
        clip: Option<f64>,
        barcodes: Vec<String>,
    ) -> Self {
        Self {
            version: 1,
            seed,
            features,
            loadings,
            components,
            clip,
            barcodes,
            scores: Vec::new(),
            labels: Vec::new(),
            embedding: Vec::new(),
        }
    }

    pub fn read(path: &Path, budget: usize) -> Result<Self> {
        let file = File::open(path).map_err(|e| Error::io(path, e))?;
        let size = file.metadata().map_err(|e| Error::io(path, e))?.len();
        if size > (budget / 3) as u64 {
            return Err(Error::invalid("projection model exceeds memory budget"));
        }
        let model: Self = serde_json::from_reader(BufReader::new(file))
            .map_err(|e| Error::invalid(format!("invalid sketch projection model: {e}")))?;
        let valid = model.version == 1
            && !model.features.is_empty()
            && model.components > 0
            && model.barcodes.len() >= 3
            && model.barcodes.len().checked_mul(model.components) == Some(model.scores.len())
            && model.barcodes.len().checked_mul(2) == Some(model.embedding.len())
            && model.barcodes.len() == model.labels.len()
            && model.features.len().checked_mul(model.components) == Some(model.loadings.len())
            && model.clip.is_none_or(f64::is_finite)
            && model.features.iter().all(|x| {
                !x.id.is_empty()
                    && x.offset.is_finite()
                    && x.multiplier.is_finite()
                    && x.multiplier >= 0.
            })
            && model
                .barcodes
                .iter()
                .all(|x| !x.is_empty() && !x.contains(['\t', '\n', '\r']))
            && model.barcodes.iter().collect::<HashSet<_>>().len() == model.barcodes.len()
            && model
                .features
                .iter()
                .map(|f| &f.id)
                .collect::<HashSet<_>>()
                .len()
                == model.features.len()
            && model
                .scores
                .iter()
                .chain(&model.embedding)
                .chain(&model.loadings)
                .all(|x| x.is_finite());
        if !valid {
            return Err(Error::invalid(
                "inconsistent sketch model dimensions or invalid model data",
            ));
        }
        Ok(model)
    }

    pub fn score_reference(&mut self, disk: &DiskMatrix, selected: &[usize]) -> Result<()> {
        let basis = Projector::new(self, disk)?;
        let mut scores = Vec::with_capacity(self.components * self.barcodes.len());
        let mut selected = selected.iter().copied().peekable();
        let mut row = vec![0.; self.components];
        let mut cell = 0;
        disk.visit(|i, id, counts| {
            if selected.next_if_eq(&i).is_some() {
                if self.barcodes.get(cell).is_none_or(|barcode| barcode != id) {
                    return Err(Error::invalid(
                        "sketch model changed its reference cell order",
                    ));
                }
                let total = library(disk, counts)?;
                basis.score(counts, total, &mut row);
                scores.extend(row.iter().map(|&x| x as f32));
                cell += 1;
            }
            Ok(())
        })?;
        if cell != self.barcodes.len() || scores.iter().any(|x| !x.is_finite()) {
            return Err(Error::invalid("invalid sketch PCA reference coordinates"));
        }
        self.scores = scores;
        Ok(())
    }

    fn header(&self, out: &mut impl Write) -> std::io::Result<()> {
        write!(out, "barcode\tcluster")?;
        for i in 1..=self.components {
            write!(out, "\tPC{i}")?;
        }
        writeln!(out, "\tUMAP1\tUMAP2")
    }

    fn write_row(
        &self,
        out: &mut impl Write,
        id: &str,
        label: u32,
        scores: &[f32],
        embedding: [f32; 2],
    ) -> std::io::Result<()> {
        write!(out, "{id}\t{label}")?;
        for value in scores {
            write!(out, "\t{value}")?;
        }
        writeln!(out, "\t{}\t{}", embedding[0], embedding[1])
    }

    pub fn write_reference(&self, path: &Path) -> Result<()> {
        let mut out = writer(path)?;
        self.header(&mut out).map_err(|e| Error::io(path, e))?;
        for (i, id) in self.barcodes.iter().enumerate() {
            let coords = [self.embedding[i * 2], self.embedding[i * 2 + 1]];
            let scores = &self.scores[i * self.components..(i + 1) * self.components];
            self.write_row(&mut out, id, self.labels[i], scores, coords)
                .map_err(|e| Error::io(path, e))?;
        }
        out.flush().map_err(|e| Error::io(path, e))
    }

    pub fn project(&self, disk: &DiskMatrix, path: &Path, k: usize) -> Result<()> {
        if k < 2 {
            return Err(Error::invalid("projection requires at least two neighbors"));
        }
        let k = k.min(self.barcodes.len());
        let lookup: HashMap<_, _> = self
            .barcodes
            .iter()
            .enumerate()
            .map(|(i, id)| (id.as_str(), i))
            .collect();
        let basis = Projector::new(self, disk)?;
        let mut out = writer(path)?;
        self.header(&mut out).map_err(|e| Error::io(path, e))?;
        let mut pc = vec![0.; self.components];
        let mut scores = vec![0.; self.components];
        let mut nearest = Vec::with_capacity(k);
        let curve = crate::embedding::umap::curve_parameters(0.3, 1.0)?;
        let reference: Vec<_> = self
            .embedding
            .as_chunks::<2>()
            .0
            .iter()
            .map(|row| [f64::from(row[0]), f64::from(row[1])])
            .collect();
        disk.visit(|_, id, row| {
            let total = library(disk, row)?;
            if total == 0 {
                write!(out, "{id}").map_err(|e| Error::io(path, e))?;
                for _ in 0..self.components + 3 {
                    write!(out, "\t").map_err(|e| Error::io(path, e))?;
                }
                return writeln!(out).map_err(|e| Error::io(path, e));
            }
            basis.score(row, total, &mut pc);
            for (x, &y) in scores.iter_mut().zip(&pc) {
                *x = y as f32;
                if !x.is_finite() {
                    return Err(Error::invalid("nonfinite projection coordinate"));
                }
            }
            let (label, embedding) = if let Some(&i) = lookup.get(id)
                && self.scores[i * self.components..(i + 1) * self.components] == scores[..]
            {
                (
                    self.labels[i],
                    [self.embedding[i * 2], self.embedding[i * 2 + 1]],
                )
            } else {
                let label = self.predict(&scores, k, &mut nearest);
                let coords = project_neighbors(
                    &nearest,
                    &reference,
                    id,
                    ProjectionConfig {
                        neighbors: k,
                        min_dist: 0.3,
                        spread: 1.0,
                        epochs: 30,
                        seed: self.seed,
                    },
                    curve,
                )?;
                (label, coords.map(|x| x as f32))
            };
            self.write_row(&mut out, id, label, &scores, embedding)
                .map_err(|e| Error::io(path, e))
        })?;
        out.flush().map_err(|e| Error::io(path, e))
    }

    fn predict(&self, pc: &[f32], k: usize, nearest: &mut Vec<(usize, f64)>) -> u32 {
        nearest.clear();
        for (i, target) in self.scores.chunks_exact(self.components).enumerate() {
            let distance = pc
                .iter()
                .zip(target)
                .map(|(&x, &y)| (f64::from(x) - f64::from(y)).powi(2))
                .sum::<f64>()
                .sqrt();
            let at = nearest.partition_point(|&(_, d)| d <= distance);
            if at < k {
                if nearest.len() == k {
                    nearest.pop();
                }
                nearest.insert(at, (i, distance));
            }
        }
        let min = nearest[0].1;
        let mut votes = BTreeMap::<u32, f64>::new();
        for &(i, d) in nearest.iter() {
            // Exact matches receive all the weight if their distance is zero.
            let weight = if min == 0. {
                f64::from(d == 0.)
            } else {
                min / d
            };
            *votes.entry(self.labels[i]).or_default() += weight;
        }
        votes
            .into_iter()
            .max_by(|a, b| a.1.total_cmp(&b.1).then(b.0.cmp(&a.0)))
            .unwrap()
            .0
    }
}

struct Projector<'a> {
    model: &'a Model,
    index: Vec<Option<usize>>,
    implicit: Vec<f64>,
}

impl<'a> Projector<'a> {
    fn new(model: &'a Model, disk: &DiskMatrix) -> Result<Self> {
        let lookup: HashMap<_, _> = model
            .features
            .iter()
            .enumerate()
            .map(|(i, x)| (x.id.as_str(), i))
            .collect();
        let index: Vec<_> = disk
            .genes
            .iter()
            .map(|x| {
                if x.is_rna() {
                    lookup.get(x.id.as_ref()).copied()
                } else {
                    None
                }
            })
            .collect();
        if index.iter().flatten().count() != model.features.len() {
            return Err(Error::invalid(
                "projection input lacks one or more model features",
            ));
        }
        let mut implicit = vec![0.; model.components];
        for (component, value) in implicit.iter_mut().enumerate() {
            *value = model
                .features
                .iter()
                .enumerate()
                .map(|(i, feature)| {
                    transform(feature, 0., model.clip)
                        * f64::from(model.loadings[component * model.features.len() + i])
                })
                .sum();
        }
        Ok(Self {
            model,
            index,
            implicit,
        })
    }

    fn score(&self, row: &[(u32, u64)], total: u64, out: &mut [f64]) {
        out.copy_from_slice(&self.implicit);
        let count = self.model.features.len();
        for &(gene, value) in row {
            if let Some(i) = self.index[gene as usize] {
                let feature = &self.model.features[i];
                let value = transform(feature, normalized(value, total), self.model.clip)
                    - transform(feature, 0., self.model.clip);
                for (component, acc) in out.iter_mut().enumerate() {
                    *acc += value * f64::from(self.model.loadings[component * count + i]);
                }
            }
        }
    }
}

fn transform(feature: &Feature, x: f64, clip: Option<f64>) -> f64 {
    let x = (x + feature.offset) * feature.multiplier;
    clip.map_or(x, |bound| x.min(bound))
}
