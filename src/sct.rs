//! Depth-offset negative binomial transformation for single-cell UMI counts.

mod correction;
mod trend;

use std::{
    fs::{self, File},
    ops::Range,
    path::{Path, PathBuf},
};

use faer::linalg::matmul::matmul;
use faer::{Accum, Mat, Par};
use serde_json::json;

use crate::input::{InputOptions, load_with_options};
use crate::output::{write_atomic, write_json};
use crate::pca::{LinearOperator, OperatorPcaConfig, PCAConfig, run_operator_pca};
use crate::stats::{Moments, cell_entries};
use crate::types::Dataset;
use crate::{Error, Result};

#[derive(Debug, clap::Args)]
pub struct Args {
    /// 10x Matrix Market directory containing raw UMI counts.
    #[arg(
        long,
        required_unless_present = "recorrect",
        conflicts_with = "recorrect"
    )]
    pub input: Option<PathBuf>,
    /// JSON array of raw input and saved SCT model pairs for common-depth correction.
    #[arg(long, conflicts_with_all = ["pca_components", "clip", "min_variance"])]
    pub recorrect: Option<PathBuf>,
    /// New directory for transformation results.
    #[arg(long)]
    pub out: PathBuf,
    /// Accept integer literals in a real Matrix Market file.
    #[arg(long)]
    pub coerce_integral_counts: bool,
    /// Smooth dispersion and intercept over log geometric abundance.
    #[arg(long, conflicts_with = "recorrect")]
    pub kernel_trend: bool,
    /// Maximum number of genes selected by residual variance.
    #[arg(long, default_value_t = 3000)]
    pub hvg: usize,
    /// Minimum number of cells with a positive count for a modeled gene.
    #[arg(long, default_value_t = 5)]
    pub min_cells: usize,
    /// Symmetric clipping threshold, defaulting to sqrt(number of cells / 30).
    #[arg(long)]
    pub clip: Option<f64>,
    /// Lower bound on the modeled variance, defaulting to (positive count median / 5)^2.
    #[arg(long)]
    pub min_variance: Option<f64>,
    /// Budget for transformation data and PCA workspace, in MiB.
    #[arg(long, default_value_t = 1024)]
    pub memory_mib: usize,
    /// Compute this many principal components from the selected residuals.
    #[arg(long)]
    pub pca_components: Option<usize>,
}

#[derive(Default)]
struct GeneModel {
    counts: Vec<(usize, u64)>,
    mean: f64,
    log_abundance: f64,
    raw_rate: f64,
    fit_dispersion: bool,
    raw_overdispersion: f64,
    overdispersion: f64,
    rate: f64,
    residual_mean: f64,
    residual_variance: f64,
    ranking_variance: f64,
}

struct Transform {
    depths: Vec<f64>,
    models: Vec<GeneModel>,
    selected: Vec<usize>,
    clip: f64,
    min_variance: f64,
}

impl GeneModel {
    fn observations<'a>(&'a self, depths: &'a [f64]) -> impl Iterator<Item = (f64, f64)> + 'a {
        let mut nonzero = self.counts.iter().peekable();
        depths.iter().enumerate().map(move |(cell, &depth)| {
            let count = match nonzero.peek() {
                Some(&&(entry_cell, count)) if entry_cell == cell => {
                    nonzero.next();
                    count as f64
                }
                _ => 0.0,
            };
            (depth, count)
        })
    }

    fn residuals<'a>(
        &'a self,
        depths: &'a [f64],
        clip: f64,
        floor: f64,
    ) -> impl Iterator<Item = f64> + 'a {
        self.observations(depths).map(move |(depth, count)| {
            let mean = self.rate * depth;
            let variance = mean * self.overdispersion.mul_add(mean, 1.0);
            ((count - mean) / variance.max(floor).sqrt()).clamp(-clip, clip)
        })
    }

    // Conditional NB likelihood score in the size parameter. The difference
    // of digammas is a short harmonic sum for typical sparse UMI counts.
    fn fit_dispersion(&self, depths: &[f64], rate: f64) -> f64 {
        fn harmonic(t: f64, count: u64) -> f64 {
            if count <= 32 {
                return (0..count).map(|j| 1.0 / (t + j as f64)).sum();
            }
            fn digamma(mut x: f64) -> f64 {
                let mut correction = 0.0;
                while x < 12.0 {
                    correction -= 1.0 / x;
                    x += 1.0;
                }
                let z = 1.0 / (x * x);
                correction + x.ln()
                    - 0.5 / x
                    - z * (1.0 / 12.0 - z * (1.0 / 120.0 - z * (1.0 / 252.0 - z / 240.0)))
            }
            digamma(t + count as f64) - digamma(t)
        }
        let score = |t: f64| {
            let mut value = 0.0;
            for &depth in depths {
                let mu = rate * depth;
                value += mu / (t + mu) - (mu / t).ln_1p();
            }
            for &(cell, count) in &self.counts {
                value += harmonic(t, count) - count as f64 / (t + rate * depths[cell]);
            }
            value
        };
        let (mut lo, mut hi) = (1e-8_f64, 1e6_f64);
        if score(hi) >= 0.0 {
            return 0.0;
        }
        for _ in 0..48 {
            let mid = (lo * hi).sqrt();
            if score(mid) > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        1.0 / (lo * hi).sqrt()
    }

    fn fit_rate(&self, depths: &[f64], poisson_rate: f64) -> f64 {
        if self.overdispersion == 0.0 {
            return poisson_rate;
        }
        // The score is strictly decreasing as a function of rate. The
        // bracket follows from the minimum and maximum observed count/depth.
        let mut lower = 0.0;
        let mut upper = self
            .counts
            .iter()
            .map(|&(cell, count)| count as f64 / depths[cell])
            .fold(poisson_rate, f64::max);
        let mut rate = poisson_rate;
        for _ in 0..80 {
            let (mut score, mut derivative) = (0.0, 0.0);
            for (depth, count) in self.observations(depths) {
                let denom = self.overdispersion.mul_add(rate * depth, 1.0);
                score += (count - rate * depth) / denom;
                derivative -= (depth / denom) * (self.overdispersion.mul_add(count, 1.0) / denom);
            }
            let delta = score / derivative;
            if delta.abs() <= 1e-10 * rate {
                break;
            }
            if score > 0.0 {
                lower = rate;
            } else {
                upper = rate;
            }
            let updated = rate - delta;
            rate = if updated > lower && updated < upper {
                updated
            } else {
                lower + (upper - lower) * 0.5
            };
        }
        rate
    }
}

fn median<T: Copy>(
    values: &mut [T],
    compare: impl Fn(&T, &T) -> std::cmp::Ordering,
    into_float: impl Fn(T) -> f64,
) -> f64 {
    let even = values.len().is_multiple_of(2);
    let (lower, midpoint, _) = values.select_nth_unstable_by(values.len() / 2, &compare);
    let midpoint = into_float(*midpoint);
    if even {
        let predecessor = lower
            .iter()
            .copied()
            .max_by(compare)
            .expect("nonempty median");
        (into_float(predecessor) + midpoint) * 0.5
    } else {
        midpoint
    }
}

/// Fit a robust abundance trend of log(1 + mean * overdispersion). Form
/// roughly equal-size bins, then interpolate their median estimates.
fn regularize(models: &mut [GeneModel]) {
    let mut indices: Vec<_> = (0..models.len())
        .filter(|&gene| models[gene].raw_overdispersion > 0.0)
        .collect();
    if indices.is_empty() {
        return;
    }
    indices.sort_unstable_by(|&a, &b| models[a].mean.total_cmp(&models[b].mean).then(a.cmp(&b)));
    let bins = (indices.len() / 64).max(1);
    let width = indices.len().div_ceil(bins);
    let mut knots: Vec<(f64, f64, usize)> = Vec::new();
    let mut dispersion = Vec::with_capacity(width);
    let chunks = indices.chunks(width);
    for chunk in chunks {
        let middle = chunk.len() / 2;
        let center = if chunk.len().is_multiple_of(2) {
            (models[chunk[middle]].mean.ln() + models[chunk[middle - 1]].mean.ln()) * 0.5
        } else {
            models[chunk[middle]].mean.ln()
        };
        dispersion.clear();
        dispersion.extend(
            chunk
                .iter()
                .map(|&g| (models[g].mean * models[g].raw_overdispersion).ln_1p()),
        );
        let level = median(&mut dispersion, f64::total_cmp, |x| x);
        // Equal-abundance bins share a knot so that all genes with the same
        // mean get the same regularized dispersion.
        if let Some((x, y, n)) = knots.last_mut()
            && *x == center
        {
            *n += 1;
            *y += (level - *y) / *n as f64;
        } else {
            knots.push((center, level, 1));
        }
    }
    for model in models.iter_mut().filter(|m| m.fit_dispersion) {
        let x = model.mean.ln();
        let bin = knots.partition_point(|&(center, _, _)| center <= x);
        let level = if bin == 0 {
            knots[0].1
        } else if bin == knots.len() {
            knots[bin - 1].1
        } else {
            let (left_x, left_level, _) = knots[bin - 1];
            let (right_x, right_level, _) = knots[bin];
            let fraction = (x - left_x) / (right_x - left_x);
            left_level + fraction * (right_level - left_level)
        };
        model.overdispersion = level.exp_m1() / model.mean;
    }
}

fn fit(data: &Dataset, args: &Args) -> Result<Transform> {
    let counts = correction::integer_counts(data)?;
    let n = data.n_cells();
    if n < 2 {
        return Err(Error::invalid("SCT requires at least two cells"));
    }
    let depths = correction::depths(data, counts)?;
    let mut moments = vec![Moments::default(); data.n_genes()];
    let mut totals = vec![0.0; data.n_genes()];

    for cell in 0..n {
        for (gene, position) in cell_entries(data.matrix(), cell) {
            let count = counts[position];
            if data.genes()[gene].is_rna() && count > 0 {
                let value = count as f64;
                totals[gene] += value;
                moments[gene].push(value);
            }
        }
    }
    let total_depth: f64 = depths.iter().sum();

    let mut models: Vec<_> = moments
        .into_iter()
        .zip(totals)
        .map(|(moments, total)| {
            if moments.count() < args.min_cells {
                return GeneModel::default();
            }
            let mean = total / n as f64;
            let variance = moments
                .with_zeros(n)
                .and_then(Moments::sample_variance)
                .unwrap_or_default();
            GeneModel {
                counts: Vec::with_capacity(moments.count()),
                mean,
                fit_dispersion: mean >= 0.001 && variance > mean,
                rate: total / total_depth,
                ..Default::default()
            }
        })
        .collect();

    for cell in 0..n {
        for (gene, position) in cell_entries(data.matrix(), cell) {
            let model = &mut models[gene];
            if model.mean > 0.0 && counts[position] > 0 {
                model.counts.push((cell, counts[position]));
            }
        }
    }
    if models.iter().all(|model| model.counts.is_empty()) {
        return Err(Error::invalid(
            "no RNA genes meet the SCT minimum detection threshold",
        ));
    }
    let min_variance = args.min_variance.unwrap_or_else(|| {
        let mut positive: Vec<_> = models
            .iter()
            .flat_map(|model| model.counts.iter().map(|&(_, count)| count))
            .collect();
        (median(&mut positive, u64::cmp, |count| count as f64) / 5.0).powi(2)
    });
    let clip = args.clip.unwrap_or_else(|| (n as f64 / 30.0).sqrt());
    let estimate = |model: &mut GeneModel| {
        if args.kernel_trend && model.fit_dispersion {
            // Shift by one before the geometric mean to include implicit zeros.
            let log_mean = model
                .counts
                .iter()
                .map(|&(_, count)| (count as f64).ln_1p())
                .sum::<f64>()
                / n as f64;
            model.log_abundance = log_mean.exp_m1().ln();
        }
        if !model.fit_dispersion {
            return;
        }
        let mut rate = model.rate;
        for _ in 0..2 {
            model.overdispersion = model.fit_dispersion(&depths, rate);
            if model.overdispersion == 0.0 {
                break;
            }
            rate = model.fit_rate(&depths, rate);
        }
        model.raw_overdispersion = model.overdispersion;
        model.raw_rate = rate;
    };
    #[cfg(feature = "threads")]
    {
        use rayon::prelude::*;
        models.par_iter_mut().for_each(estimate);
    }
    #[cfg(not(feature = "threads"))]
    models.iter_mut().for_each(estimate);
    if args.kernel_trend {
        trend::regularize(&mut models);
    } else {
        regularize(&mut models);
    }
    let ranking_clip = (n as f64).sqrt();
    let fit_gene = |model: &mut GeneModel| {
        if model.counts.is_empty() {
            return;
        }
        if !args.kernel_trend {
            model.rate = model.fit_rate(&depths, model.rate);
        }
        let mut stats = Moments::default();
        let mut ranking = Moments::default();
        for r in model.residuals(&depths, clip.max(ranking_clip), min_variance) {
            stats.push(r.clamp(-clip, clip));
            ranking.push(r.clamp(-ranking_clip, ranking_clip));
        }
        model.ranking_variance = ranking.sample_variance().unwrap_or_default().max(0.0);
        model.residual_mean = stats.mean().unwrap_or_default();
        model.residual_variance = stats.sample_variance().unwrap_or_default().max(0.0);
    };
    #[cfg(feature = "threads")]
    {
        use rayon::prelude::*;
        models.par_iter_mut().for_each(fit_gene);
    }
    #[cfg(not(feature = "threads"))]
    models.iter_mut().for_each(fit_gene);
    let mut selected: Vec<_> = (0..models.len())
        .filter(|&gene| !models[gene].counts.is_empty())
        .collect();
    selected.sort_unstable_by(|&a, &b| {
        models[b]
            .ranking_variance
            .total_cmp(&models[a].ranking_variance)
            .then(data.genes()[a].id.cmp(&data.genes()[b].id))
    });
    selected.truncate(args.hvg);

    Ok(Transform {
        depths,
        models,
        selected,
        clip,
        min_variance,
    })
}

struct ResidualMatrix {
    values: Mat<f64>,
    energy: f64,
}

impl LinearOperator for ResidualMatrix {
    fn nrows(&self) -> usize {
        self.values.nrows()
    }
    fn ncols(&self) -> usize {
        self.values.ncols()
    }

    fn multiply(&self, rhs: &Mat<f64>, par: Par) -> Result<Mat<f64>> {
        let mut result = Mat::zeros(self.nrows(), rhs.ncols());
        matmul(
            result.as_mut(),
            Accum::Replace,
            self.values.as_ref(),
            rhs.as_ref(),
            1.0,
            par,
        );
        Ok(result)
    }

    fn transpose_multiply(&self, rhs: &Mat<f64>, par: Par) -> Result<Mat<f64>> {
        let mut result = Mat::zeros(self.ncols(), rhs.ncols());
        matmul(
            result.as_mut(),
            Accum::Replace,
            self.values.as_ref().transpose(),
            rhs.as_ref(),
            1.0,
            par,
        );
        Ok(result)
    }

    fn block(&self, rows: Range<usize>, cols: Range<usize>, budget: usize) -> Result<Mat<f64>> {
        let size = bytes(rows.len(), cols.len(), size_of::<f64>())?;
        if size > budget {
            return Err(memory_error());
        }
        Ok(self
            .values
            .as_ref()
            .submatrix(rows.start, cols.start, rows.len(), cols.len())
            .to_owned())
    }

    fn sum_squares(&self) -> f64 {
        self.energy
    }
}

fn memory_error() -> Error {
    Error::invalid("SCT workspace estimate exceeds --memory-mib")
}

fn bytes(n: usize, m: usize, element: usize) -> Result<usize> {
    n.checked_mul(m)
        .and_then(|x| x.checked_mul(element))
        .filter(|&n| n <= isize::MAX as usize)
        .ok_or_else(memory_error)
}

fn remaining(budget: usize, allocations: &[usize]) -> Result<usize> {
    allocations.iter().try_fold(budget, |left, &size| {
        left.checked_sub(size).ok_or_else(memory_error)
    })
}

fn writer(path: &Path) -> Result<csv::Writer<File>> {
    let file = File::create(path).map_err(|e| Error::io(path, e))?;
    Ok(csv::WriterBuilder::new().delimiter(b'\t').from_writer(file))
}

fn csv_error(path: &Path, error: csv::Error) -> Error {
    Error::invalid(format!("{}: {error}", path.display()))
}

fn write_result(
    root: &Path,
    data: &Dataset,
    result: &Transform,
    args: &Args,
    budget: usize,
) -> Result<()> {
    fs::create_dir(root).map_err(|e| Error::io(root, e))?;
    let path = root.join("genes.tsv");
    let mut table = writer(&path)?;
    table
        .write_record([
            "gene_id",
            "gene_name",
            "detected_cells",
            "mean",
            "intercept",
            "raw_overdispersion",
            "overdispersion",
            "residual_mean",
            "residual_variance",
            "ranking_variance",
            "rank",
        ])
        .map_err(|e| csv_error(&path, e))?;
    let mut ranks = vec![None; data.n_genes()];
    for (rank, &gene) in result.selected.iter().enumerate() {
        ranks[gene] = Some(rank + 1);
    }
    for (index, model) in result.models.iter().enumerate() {
        if model.counts.is_empty() {
            continue;
        }
        let axis = &data.genes()[index];
        table
            .serialize((
                axis.id.as_ref(),
                axis.name.as_ref(),
                model.counts.len(),
                model.mean,
                model.rate.ln(),
                model.raw_overdispersion,
                model.overdispersion,
                model.residual_mean,
                model.residual_variance,
                model.ranking_variance,
                ranks[index],
            ))
            .map_err(|e| csv_error(&path, e))?;
    }
    table.flush().map_err(|e| Error::io(&path, e))?;

    let path = root.join("residuals.tsv");
    let mut table = writer(&path)?;
    table
        .write_record(
            std::iter::once("gene_id").chain(data.cells().iter().map(|cell| cell.id.as_ref())),
        )
        .map_err(|e| csv_error(&path, e))?;
    for &index in &result.selected {
        let model = &result.models[index];
        table
            .write_field(data.genes()[index].id.as_ref())
            .map_err(|e| csv_error(&path, e))?;
        for residual in model.residuals(&result.depths, result.clip, result.min_variance) {
            table
                .write_field((residual - model.residual_mean).to_string())
                .map_err(|e| csv_error(&path, e))?;
        }
        table
            .write_record(None::<&str>)
            .map_err(|e| csv_error(&path, e))?;
    }
    table.flush().map_err(|e| Error::io(&path, e))?;
    if let Some(components) = args.pca_components {
        write_pca(root, data, result, components, budget)?;
    }
    let correction_depth = correction::write_fit(root, data, result)?;
    write_json(
        &root.join("summary.json"),
        &json!({
            "method": "sctransform_v2_style",
            "cells": data.n_cells(),
            "modeled_genes": result.models.iter().filter(|m| !m.counts.is_empty()).count(),
            "selected_genes": result.selected.len(),
            "minimum_detected_cells": args.min_cells,
            "regularization": if args.kernel_trend { "geometric_abundance_kernel" } else { "median_bins" },
            "clip": result.clip,
            "ranking_clip": (result.depths.len() as f64).sqrt(),
            "min_variance": result.min_variance,
            "count_provenance": data.expression(),
            "correction_depth": correction_depth,
        }),
    )
}

fn write_pca(
    root: &Path,
    data: &Dataset,
    result: &Transform,
    components: usize,
    budget: usize,
) -> Result<()> {
    let n = data.n_cells();
    let p = result.selected.len();
    let components = components.min(n - 1).min(p);
    let padded = n.checked_add(15).ok_or_else(memory_error)? & !15;
    let budget = remaining(budget, &[bytes(padded, p, size_of::<f64>())?])?;
    let mut values = Mat::zeros(n, p);
    let mut energy = 0.0;
    for (col, &index) in result.selected.iter().enumerate() {
        let model = &result.models[index];
        for (row, residual) in model
            .residuals(&result.depths, result.clip, result.min_variance)
            .enumerate()
        {
            let centered = residual - model.residual_mean;
            energy += centered * centered;
            values[(row, col)] = centered;
        }
    }
    let pca = run_operator_pca(
        &ResidualMatrix { values, energy },
        &result.selected,
        OperatorPcaConfig {
            pca: PCAConfig {
                components,
                oversample: 10,
                power_iters: 2,
            },
            seed: 42,
            exact: false,
            weight_scores: true,
            memory_budget_bytes: budget,
        },
    )?;
    let path = root.join("embeddings.tsv");
    let mut table = writer(&path)?;
    table
        .write_record(
            std::iter::once("id".to_owned()).chain((1..=components).map(|i| format!("PC{i}"))),
        )
        .map_err(|e| csv_error(&path, e))?;
    for (cell, scores) in data
        .cells()
        .iter()
        .zip(pca.pca.scores.chunks_exact(components))
    {
        table
            .write_record(
                std::iter::once(cell.id.to_string()).chain(scores.iter().map(f32::to_string)),
            )
            .map_err(|e| csv_error(&path, e))?;
    }
    table.flush().map_err(|e| Error::io(&path, e))?;
    write_json(
        &root.join("pca.json"),
        &json!({
            "explained_variance": pca.pca.explained_variance,
            "explained_variance_ratio": pca.pca.explained_variance_ratio,
            "singular_values": pca.singular_values,
            "diagnostics": pca.diagnostics,
        }),
    )
}

/// Fit and publish the SCT results as one directory.
pub fn run(args: Args) -> Result<()> {
    if args.hvg == 0 || args.min_cells == 0 || args.pca_components == Some(0) {
        return Err(Error::invalid(
            "SCT gene, cell and PCA component limits must be positive",
        ));
    }
    for (name, value) in [("clip", args.clip), ("min-variance", args.min_variance)] {
        if value.is_some_and(|x| !x.is_finite() || x <= 0.0) {
            return Err(Error::invalid(format!(
                "SCT --{name} must be positive and finite"
            )));
        }
    }
    if args.out.symlink_metadata().is_ok() {
        return Err(Error::invalid("SCT output must be a new directory"));
    }
    let budget = bytes(args.memory_mib, 1024, 1024)?;
    if let Some(parent) = args.out.parent().filter(|p| !p.as_os_str().is_empty()) {
        fs::create_dir_all(parent).map_err(|e| Error::io(parent, e))?;
    }
    if let Some(manifest) = &args.recorrect {
        return correction::run(manifest, &args, budget);
    }
    let input = args
        .input
        .as_deref()
        .ok_or_else(|| Error::invalid("SCT requires --input or --recorrect"))?;
    let data = load_with_options(
        input,
        InputOptions {
            coerce_integral_counts: args.coerce_integral_counts,
            ..Default::default()
        },
    )?
    .dataset;
    let baseline = [
        // Source CSC values and index, plus the transposed positive counts.
        bytes(data.nnz(), 1, 16 + size_of::<(usize, u64)>())?,
        bytes(data.n_genes(), 1, size_of::<GeneModel>() + 96)?,
        bytes(data.n_cells(), 1, 96)?,
        data.genes()
            .iter()
            .map(|g| g.id.len().saturating_add(g.name.len()))
            .fold(0, usize::saturating_add),
        data.cells()
            .iter()
            .map(|c| c.id.len())
            .fold(0, usize::saturating_add),
        128 * 1024,
    ];
    let budget = remaining(budget, &baseline)?;
    if args.min_variance.is_none() {
        remaining(budget, &[bytes(data.nnz(), 1, size_of::<u64>())?])?;
    }
    let result = fit(&data, &args)?;
    write_atomic(&args.out, |root| {
        write_result(root, &data, &result, &args, budget)
    })
}
