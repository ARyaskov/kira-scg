use std::{
    collections::{BTreeMap, BTreeSet},
    fs::{self, File},
    io::{self, BufReader, BufWriter, Write},
    path::{Path, PathBuf},
};

use serde::{Deserialize, Serialize};
use serde_json::json;

use super::{Args, Transform, bytes, median, memory_error, remaining};
use crate::{
    Error, Result,
    input::{InputOptions, load_with_options},
    output::{write_atomic, write_json},
    stats::cell_entries,
    types::Dataset,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Batch {
    input: PathBuf,
    model: PathBuf,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Model {
    schema_version: u32,
    correction_depth: f64,
    variance_floor: f64,
    clip: f64,
    rna_features: Vec<String>,
    genes: Vec<Gene>,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Gene {
    id: String,
    name: String,
    rate: f64,
    overdispersion: f64,
    residual_center: f64,
    rank: Option<usize>,
}

pub(super) fn integer_counts(data: &Dataset) -> Result<&[u64]> {
    data.integer_counts().ok_or_else(|| {
        Error::invalid("SCT requires raw integer UMI counts. Use --coerce-integral-counts for an input with integral real counts")
    })
}

pub(super) fn depths(data: &Dataset, counts: &[u64]) -> Result<Vec<f64>> {
    data.cells()
        .iter()
        .enumerate()
        .map(|(cell, axis)| {
            let depth = cell_entries(data.matrix(), cell)
                .filter(|&(gene, _)| data.genes()[gene].is_rna())
                .try_fold(0u64, |depth, (_, position)| {
                    depth
                        .checked_add(counts[position])
                        .ok_or_else(|| Error::invalid("SCT RNA library size overflows u64"))
                })?;
            if depth == 0 {
                return Err(Error::invalid(format!(
                    "SCT cell {} has zero RNA library size",
                    axis.id
                )));
            }
            Ok(depth as f64)
        })
        .collect()
}

fn log_median(depths: &[f64]) -> f64 {
    let mut values = depths.to_vec();
    let (lower, middle, _) = values.select_nth_unstable_by(depths.len() / 2, f64::total_cmp);
    if depths.len().is_multiple_of(2) {
        let lo = lower.iter().copied().fold(0.0, f64::max);
        (lo * *middle).sqrt()
    } else {
        *middle
    }
}

fn targets(data: &Dataset, model: &Model) -> Result<Vec<(usize, usize)>> {
    let indexed: BTreeMap<_, _> = data
        .genes()
        .iter()
        .enumerate()
        .filter(|(_, gene)| gene.is_rna())
        .map(|(i, gene)| (gene.id.as_ref(), i))
        .collect();
    if indexed.len() != model.rna_features.len()
        || model
            .rna_features
            .iter()
            .any(|id| !indexed.contains_key(id.as_str()))
    {
        return Err(Error::invalid(
            "SCT RNA features do not match the saved model",
        ));
    }
    let mut mapped: Vec<_> = model
        .genes
        .iter()
        .enumerate()
        .map(|(i, gene)| (indexed[gene.id.as_str()], i))
        .collect();
    mapped.sort_unstable();
    Ok(mapped)
}

fn correct(count: u64, gene: &Gene, depth: f64, target: f64) -> Result<u64> {
    if depth == target {
        return Ok(count);
    }
    let old_mean = gene.rate * depth;
    let new_mean = gene.rate * target;
    // Count correction uses the unbounded Pearson residual. Residual clipping,
    // centering and the variance floor apply to the scaled expression only.
    let ratio = ((target / depth)
        * (gene.overdispersion.mul_add(new_mean, 1.0)
            / gene.overdispersion.mul_add(old_mean, 1.0)))
    .sqrt();
    let corrected = (count as f64 - old_mean)
        .mul_add(ratio, new_mean)
        .round_ties_even();
    if !corrected.is_finite() || corrected >= u64::MAX as f64 {
        return Err(Error::invalid("SCT corrected count overflows u64"));
    }
    Ok(corrected.max(0.0) as u64)
}

struct MatrixWriter {
    dir: PathBuf,
    counts: BufWriter<File>,
    normalized: BufWriter<File>,
    barcodes: BufWriter<File>,
    cells: usize,
    entries: usize,
}

fn file(path: &Path) -> Result<BufWriter<File>> {
    File::create(path)
        .map(BufWriter::new)
        .map_err(|e| Error::io(path, e))
}

impl MatrixWriter {
    fn new(root: &Path) -> Result<Self> {
        let dir = root.join("corrected");
        fs::create_dir(&dir).map_err(|e| Error::io(&dir, e))?;
        let counts = file(&dir.join("counts.body"))?;
        let normalized = file(&dir.join("log1p.body"))?;
        let barcodes = file(&dir.join("barcodes.tsv"))?;
        Ok(Self {
            dir,
            counts,
            normalized,
            barcodes,
            cells: 0,
            entries: 0,
        })
    }

    fn append(
        &mut self,
        data: &Dataset,
        depths: &[f64],
        model: &Model,
        features: &BTreeMap<&str, (&str, usize)>,
        depth: f64,
    ) -> Result<()> {
        let counts = integer_counts(data)?;
        let genes: Vec<_> = targets(data, model)?
            .into_iter()
            .map(|(local, m)| {
                let gene = &model.genes[m];
                (local, gene, features[gene.id.as_str()].1)
            })
            .collect();
        for (cell, &cell_depth) in depths.iter().enumerate() {
            self.cells = self.cells.checked_add(1).ok_or_else(memory_error)?;
            let barcode = data.cells()[cell].id.as_ref();
            check_tsv_field(barcode)?;
            writeln!(self.barcodes, "{barcode}").map_err(|e| Error::io(&self.dir, e))?;
            let mut raw = cell_entries(data.matrix(), cell).peekable();
            for &(local_gene, model, output_gene) in &genes {
                while raw.peek().is_some_and(|&(gene, _)| gene < local_gene) {
                    raw.next();
                }
                let count = match raw.peek() {
                    Some(&(gene, index)) if gene == local_gene => counts[index],
                    _ => 0,
                };
                let count = correct(count, model, cell_depth, depth)?;
                if count == 0 {
                    continue;
                }
                let column = self.cells;
                writeln!(self.counts, "{output_gene} {column} {count}")
                    .map_err(|e| Error::io(&self.dir, e))?;
                let normalized = (count as f64).ln_1p();
                writeln!(self.normalized, "{output_gene} {column} {normalized}")
                    .map_err(|e| Error::io(&self.dir, e))?;
                self.entries = self.entries.checked_add(1).ok_or_else(memory_error)?;
            }
        }
        Ok(())
    }

    fn finish(mut self, features: &BTreeMap<&str, (&str, usize)>) -> Result<()> {
        for writer in [&mut self.barcodes, &mut self.counts, &mut self.normalized] {
            writer.flush().map_err(|e| Error::io(&self.dir, e))?;
        }
        drop(self.counts);
        drop(self.normalized);
        let path = self.dir.join("features.tsv");
        let mut axis = file(&path)?;
        let mut by_index: Vec<_> = features.iter().collect();
        by_index.sort_unstable_by_key(|(_, (_, row))| *row);
        for (id, (name, _)) in by_index {
            check_tsv_field(id)?;
            check_tsv_field(name)?;
            writeln!(axis, "{id}\t{name}\tGene Expression").map_err(|e| Error::io(&path, e))?;
        }
        axis.flush().map_err(|e| Error::io(&path, e))?;

        for (body, output, field) in [
            ("counts.body", "matrix.mtx", "integer"),
            ("log1p.body", "log1p.mtx", "real"),
        ] {
            let body = self.dir.join(body);
            let output = self.dir.join(output);
            let mut destination = file(&output)?;
            let mut source = File::open(&body).map_err(|e| Error::io(&body, e))?;
            writeln!(
                destination,
                "%%MatrixMarket matrix coordinate {field} general\n{} {} {}",
                features.len(),
                self.cells,
                self.entries
            )
            .map_err(|e| Error::io(&output, e))?;
            io::copy(&mut source, &mut destination).map_err(|e| Error::io(&output, e))?;
            destination.flush().map_err(|e| Error::io(&output, e))?;
            drop(source);
            fs::remove_file(&body).map_err(|e| Error::io(&body, e))?;
        }
        Ok(())
    }
}

fn check_tsv_field(field: &str) -> Result<()> {
    if field.is_empty() || field.contains(['\t', '\r', '\n']) {
        return Err(Error::invalid(
            "SCT MEX identifiers and names must be nonempty single TSV fields",
        ));
    }
    Ok(())
}

fn feature_index(models: &[Model]) -> BTreeMap<&str, (&str, usize)> {
    let mut features = BTreeMap::new();
    for gene in models.iter().flat_map(|model| &model.genes) {
        let index = features.len() + 1;
        features
            .entry(gene.id.as_str())
            .or_insert((gene.name.as_str(), index));
    }
    features
}

pub(super) fn write_fit(root: &Path, data: &Dataset, result: &Transform) -> Result<f64> {
    let depth = log_median(&result.depths);
    let mut ranks = vec![None; data.n_genes()];
    for (rank, &gene) in result.selected.iter().enumerate() {
        ranks[gene] = Some(rank + 1);
    }
    let model = Model {
        schema_version: 1,
        correction_depth: depth,
        variance_floor: result.min_variance,
        clip: result.clip,
        rna_features: data
            .genes()
            .iter()
            .filter(|g| g.is_rna())
            .map(|g| g.id.to_string())
            .collect(),
        genes: data
            .genes()
            .iter()
            .zip(&result.models)
            .zip(ranks)
            .filter(|((_, model), _)| !model.counts.is_empty())
            .map(|((gene, model), rank)| Gene {
                id: gene.id.to_string(),
                name: gene.name.to_string(),
                rate: model.rate,
                overdispersion: model.overdispersion,
                residual_center: model.residual_mean,
                rank,
            })
            .collect(),
    };
    write_json(&root.join("model.json"), &model)?;
    let models = [model];
    let features = feature_index(&models);
    let mut output = MatrixWriter::new(root)?;
    output.append(data, &result.depths, &models[0], &features, depth)?;
    output.finish(&features)?;
    Ok(depth)
}

fn read_json<T: serde::de::DeserializeOwned>(path: &Path) -> Result<T> {
    let file = File::open(path).map_err(|e| Error::io(path, e))?;
    serde_json::from_reader(BufReader::new(file))
        .map_err(|e| Error::invalid(format!("{}: {e}", path.display())))
}

fn validate(model: &Model) -> Result<()> {
    let positive = |x: f64| x.is_finite() && x > 0.0;
    let ids: BTreeSet<_> = model.rna_features.iter().map(String::as_str).collect();
    let mut gene_ids = BTreeSet::new();
    if model.schema_version != 1
        || !positive(model.correction_depth)
        || !positive(model.variance_floor)
        || !positive(model.clip)
        || model.genes.is_empty()
        || ids.len() != model.rna_features.len()
        || ids.contains("")
        || model.genes.iter().any(|gene| {
            !ids.contains(gene.id.as_str())
                || !gene_ids.insert(gene.id.as_str())
                || !positive(gene.rate)
                || !gene.overdispersion.is_finite()
                || gene.overdispersion < 0.0
                || !gene.residual_center.is_finite()
        })
    {
        return Err(Error::invalid("invalid or unsupported SCT model"));
    }
    Ok(())
}

fn load(path: &Path, args: &Args, budget: usize) -> Result<(Dataset, Vec<f64>)> {
    let data = load_with_options(
        path,
        InputOptions {
            coerce_integral_counts: args.coerce_integral_counts,
            ..Default::default()
        },
    )?
    .dataset;
    remaining(
        budget,
        &[
            bytes(data.nnz(), 1, 16)?,
            bytes(data.n_cells(), 1, 96)?,
            bytes(data.n_genes(), 1, 128)?,
            128 * 1024,
        ],
    )?;
    if data.n_cells() == 0 {
        return Err(Error::invalid(
            "SCT recorrection requires at least one retained cell per batch",
        ));
    }
    let depths = depths(&data, integer_counts(&data)?)?;
    Ok((data, depths))
}

pub(super) fn run(path: &Path, args: &Args, mut budget: usize) -> Result<()> {
    let manifest_bytes = fs::metadata(path).map_err(|e| Error::io(path, e))?.len();
    budget = remaining(
        budget,
        &[bytes(
            usize::try_from(manifest_bytes).map_err(|_| memory_error())?,
            1,
            8,
        )?],
    )?;
    let batches: Vec<Batch> = read_json(path)?;
    if batches.is_empty() {
        return Err(Error::invalid(
            "SCT recorrection manifest has no input/model pairs",
        ));
    }
    let base = path.parent().unwrap_or_else(|| Path::new("."));
    let mut models: Vec<Model> = Vec::with_capacity(batches.len());
    let mut medians = Vec::with_capacity(batches.len());
    for batch in &batches {
        let path = base.join(&batch.model);
        let model_bytes = fs::metadata(&path).map_err(|e| Error::io(&path, e))?.len();
        budget = remaining(
            budget,
            &[bytes(
                usize::try_from(model_bytes).map_err(|_| memory_error())?,
                1,
                4,
            )?],
        )?;
        let model = read_json(&path)?;
        validate(&model)?;
        let (data, mut depths) = load(&base.join(&batch.input), args, budget)?;
        targets(&data, &model)?;
        medians.push(median(&mut depths, f64::total_cmp, |x| x));
        models.push(model);
    }
    let depth = if models.len() == 1 {
        models[0].correction_depth
    } else {
        medians.iter().copied().fold(f64::INFINITY, f64::min)
    };
    let features = feature_index(&models);
    write_atomic(&args.out, |root| {
        fs::create_dir(root).map_err(|e| Error::io(root, e))?;
        let mut output = MatrixWriter::new(root)?;
        let mut barcodes = BTreeSet::new();
        for (batch, model) in batches.iter().zip(&models) {
            let (data, depths) = load(&base.join(&batch.input), args, budget)?;
            for cell in data.cells() {
                budget = remaining(budget, &[cell.id.len().saturating_add(80)])?;
                if !barcodes.insert(cell.id.to_string()) {
                    return Err(Error::invalid(format!(
                        "SCT recorrection needs globally unique barcodes; duplicate {}",
                        cell.id
                    )));
                }
            }
            output.append(&data, &depths, model, &features, depth)?;
        }
        output.finish(&features)?;
        write_json(
            &root.join("summary.json"),
            &json!({
                "method": "sct_common_depth_correction",
                "models": models.len(),
                "batch_median_depths": medians,
                "correction_depth": depth,
                "cells": barcodes.len(),
                "modeled_genes": features.len(),
            }),
        )
    })
}
