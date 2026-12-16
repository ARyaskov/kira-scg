//! Disk-backed RNA count matrices, leverage-score sampling, and projection.
pub mod disk;
mod leverage;
mod model;

use std::{
    fs::{self, File},
    io::{BufRead, BufReader, BufWriter, Write},
    path::{Path, PathBuf},
};

use crate::embedding::{Initialization, umap};
use crate::filter::sequential::SequentialFilter;
use crate::types::{Cell, CscBuffers, Dataset, ExpressionScale};
use crate::{Error, Result, analysis, clustering, graph, neighbors, output};
use clap::{Subcommand, ValueEnum};
use model::Model;

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum Sampling {
    Leverage,
    Uniform,
}

#[derive(clap::Args, Debug)]
pub struct Args {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand, Debug)]
enum Command {
    /// Build a reusable disk matrix from a raw 10x MEX matrix.
    Index {
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        out: PathBuf,
        #[arg(long)]
        coerce_integral_counts: bool,
        #[arg(long, default_value_t = 512)]
        memory_mib: usize,
    },
    /// Sample cells and fit a reference PCA, clusters, and UMAP.
    Fit {
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        out: PathBuf,
        #[arg(long)]
        cells: usize,
        #[arg(long, default_value_t = 2000)]
        features: usize,
        #[arg(long, default_value_t = 30)]
        components: usize,
        #[arg(long, default_value_t = 32)]
        leverage_rank: usize,
        #[arg(long, value_enum, default_value = "leverage")]
        sampling: Sampling,
        #[arg(long, default_value_t = 42)]
        seed: u64,
        #[arg(long, default_value_t = 512)]
        memory_mib: usize,
    },
    /// Project the disk matrix and transfer sketch labels.
    Project {
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        model: PathBuf,
        #[arg(long)]
        out: PathBuf,
        #[arg(long, default_value_t = 10)]
        neighbors: usize,
        #[arg(long, default_value_t = 512)]
        memory_mib: usize,
    },
}

fn bytes(mib: usize) -> Result<usize> {
    mib.checked_mul(1 << 20)
        .filter(|&value| value > 0 && value <= isize::MAX as usize)
        .ok_or_else(|| Error::invalid("invalid memory budget"))
}

pub fn run(args: Args) -> Result<()> {
    match args.command {
        Command::Index {
            input,
            out,
            coerce_integral_counts,
            memory_mib,
        } => disk::index(&input, &out, coerce_integral_counts, bytes(memory_mib)?),
        Command::Fit {
            input,
            out,
            cells,
            features,
            components,
            leverage_rank,
            sampling,
            seed,
            memory_mib,
        } => {
            let budget = bytes(memory_mib)?;
            let disk = disk::DiskMatrix::open(&input, budget)?;
            let config = Fit {
                cells,
                features,
                components,
                leverage_rank,
                sampling,
                seed,
                budget,
            };
            build_directory(&out, |stage| fit(&disk, stage, &config))
        }
        Command::Project {
            input,
            model,
            out,
            neighbors,
            memory_mib,
        } => {
            let budget = bytes(memory_mib)?;
            let disk = disk::DiskMatrix::open(&input, budget)?;
            let model = Model::read(&model, budget)?;
            build_directory(&out, |stage| {
                model.project(&disk, &stage.join("projected.tsv"), neighbors)
            })
        }
    }
}

fn build_directory(out: &Path, write: impl FnOnce(&Path) -> Result<()>) -> Result<()> {
    if out.exists() {
        return Err(Error::invalid("sketch output directory must not exist"));
    }
    output::write_atomic(out, |stage| {
        fs::create_dir(stage).map_err(|e| Error::io(stage, e))?;
        write(stage)
    })
}

fn writer(path: &Path) -> Result<BufWriter<File>> {
    Ok(BufWriter::new(
        File::create(path).map_err(|e| Error::io(path, e))?,
    ))
}

struct Fit {
    cells: usize,
    features: usize,
    components: usize,
    leverage_rank: usize,
    sampling: Sampling,
    seed: u64,
    budget: usize,
}

fn fit(disk: &disk::DiskMatrix, out: &Path, cfg: &Fit) -> Result<()> {
    if cfg.cells < 3
        || cfg.cells > disk.cells
        || cfg.features == 0
        || cfg.components == 0
        || cfg.leverage_rank == 0
    {
        return Err(Error::invalid(
            "invalid sketch size, feature count, component count, or leverage rank",
        ));
    }
    if cfg.cells.saturating_mul(128) > cfg.budget {
        return Err(Error::invalid(
            "sketch sampling workspace exceeds memory budget",
        ));
    }
    let scores = out.join("scores.tmp");
    let mut score_file = writer(&scores)?;
    let selected = leverage::sample(
        disk,
        cfg.sampling,
        cfg.cells,
        cfg.leverage_rank.min(disk.genes.len()),
        cfg.seed,
        cfg.budget,
        |_, barcode, score| {
            writeln!(score_file, "{barcode}\t{score}").map_err(|e| Error::io(&scores, e))
        },
    )?;
    score_file.flush().map_err(|e| Error::io(&scores, e))?;
    drop(score_file);
    let dataset = materialize(disk, &selected, cfg.budget)?;
    let count = dataset.n_cells();
    let mut config = analysis::Config {
        filter: SequentialFilter {
            initial_min_cells: 0,
            initial_min_genes: 0,
            min_genes: 0,
            max_genes: u32::MAX,
            max_mt: 1.,
            strict_min: false,
            strict_max: false,
            strict_mt: false,
            final_min_cells: 0,
            ..Default::default()
        },
        components: cfg.components.min(count - 1),
        hvg_top: cfg.features,
        all_genes: cfg.features >= dataset.n_genes(),
        export_h5ad: false,
        markers: false,
        seed: cfg.seed,
        memory_budget_bytes: cfg.budget,
        ..Default::default()
    };
    config.resolve()?;
    let (mut qc, _) = analysis::preprocess(dataset, &config)?;
    let (scaling, _) = analysis::project(&mut qc, &config)?;
    let pca = qc
        .pca
        .as_ref()
        .ok_or_else(|| Error::invalid("missing sketch PCA"))?;
    let barcodes = qc
        .dataset
        .cells()
        .iter()
        .map(|cell| cell.id.to_string())
        .collect();
    let features = scaling
        .iter()
        .map(|p| model::Feature {
            id: qc.dataset.genes()[p.gene].id.to_string(),
            offset: p.offset,
            multiplier: p.multiplier,
        })
        .collect();
    let mut reference = Model::new(
        cfg.seed,
        features,
        pca.components.clone(),
        pca.explained_variance.len(),
        config.scaling.clip_max,
        barcodes,
    );
    // Project the selected cells through the saved loading/scale basis as
    // well, so clustering and subsequent projection use the same coordinates.
    reference.score_reference(disk, &selected)?;
    let k = count.min(20);
    let knn = neighbors::search(
        &reference.scores,
        count,
        reference.components,
        &neighbors::NeighborConfig {
            dimensions: Vec::new(),
            k,
            include_self: true,
            ..config.neighbors.clone()
        },
    )?;
    let snn = graph::snn(&knn, config.prune, config.loops, cfg.budget)?;
    reference.labels = clustering::cluster(&snn, &config.clustering, None)?.memberships;
    let result = umap::fit_points(
        &reference.scores,
        count,
        reference.components,
        &neighbors::NeighborConfig {
            dimensions: Vec::new(),
            metric: config.umap_metric,
            ..config.neighbors
        },
        &umap::UmapConfig {
            n_neighbors: count.min(30),
            min_dist: 0.3,
            seed: cfg.seed,
            memory_budget_bytes: cfg.budget,
            ..Default::default()
        },
        Initialization::Spectral,
    )?;
    reference.embedding = result.embedding.coordinates;
    reference.write_reference(&out.join("sketch_coordinates.tsv"))?;
    output::write_json(&out.join("model.json"), &reference)?;

    let ranked = out.join("sketch.tsv");
    let mut file = writer(&ranked)?;
    writeln!(file, "barcode\tleverage\tselected").map_err(|e| Error::io(&ranked, e))?;
    let source = BufReader::new(File::open(&scores).map_err(|e| Error::io(&scores, e))?);
    let mut selected = selected.into_iter().peekable();
    for (i, line) in source.lines().enumerate() {
        let line = line.map_err(|e| Error::io(&scores, e))?;
        let keep = selected.next_if_eq(&i).is_some();
        writeln!(file, "{line}\t{keep}").map_err(|e| Error::io(&ranked, e))?;
    }
    file.flush().map_err(|e| Error::io(&ranked, e))?;
    fs::remove_file(&scores).map_err(|e| Error::io(&scores, e))?;
    Ok(())
}

fn materialize(disk: &disk::DiskMatrix, selected: &[usize], budget: usize) -> Result<Dataset> {
    let mut genes = Vec::new();
    let mut map = Vec::with_capacity(disk.genes.len());
    for gene in &disk.genes {
        if gene.is_rna() {
            map.push(Some(genes.len() as u32));
            genes.push(gene.clone());
        } else {
            map.push(None);
        }
    }
    let mut cells = Vec::with_capacity(selected.len());
    let mut counts = CscBuffers {
        col_ptr: vec![0],
        row_idx: Vec::new(),
        values: Vec::new(),
    };
    let mut selected = selected.iter().copied().peekable();
    disk.visit(|i, barcode, column| {
        if selected.next_if_eq(&i).is_some() {
            cells.push(Cell { id: barcode.into() });
            // Allow simultaneous filtered counts and normalized matrix allocations.
            if counts
                .values
                .len()
                .saturating_add(column.len())
                .saturating_mul(64)
                .saturating_add(disk.genes.len().saturating_mul(192))
                .saturating_add(cells.len().saturating_mul(192))
                > budget
            {
                return Err(Error::invalid("materialized sketch exceeds memory budget"));
            }
            for &(gene, count) in column {
                if let Some(gene) = map[gene as usize] {
                    counts.row_idx.push(gene);
                    counts.values.push(count);
                }
            }
            counts.col_ptr.push(counts.values.len() as u64);
        }
        Ok(())
    })?;
    Dataset::from_integer_csc(counts, genes, cells, ExpressionScale::RawIntegerCounts)
}
