//! Reference-based expression integration and transfer.
mod alignment;
pub(crate) mod projection;
mod tables;

use faer::Mat;
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, HashMap, HashSet},
    fs::File,
    io::{BufReader, BufWriter},
    path::{Path, PathBuf},
};

use crate::{
    Error, Result,
    hvg::{self, HVGMode},
    input, output,
    types::Dataset,
};

#[derive(Debug, Copy, Clone, clap::ValueEnum)]
pub enum Method {
    Rpca,
    Cca,
}

/// Align an RNA expression matrix to a reference by RPCA or CCA anchors.
#[derive(clap::Args, Debug, Clone)]
pub struct Args {
    /// Reference RNA counts (10x MEX, Cell Ranger HDF5 or H5AD counts)
    #[arg(
        long,
        required_unless_present = "reference_model",
        conflicts_with = "reference_model"
    )]
    pub reference: Option<PathBuf>,
    /// Reuse the feature selection and annotations from a native reference bundle
    #[arg(long)]
    pub reference_model: Option<PathBuf>,
    /// Persist the prepared reference for subsequent queries
    #[arg(long, requires = "reference")]
    pub save_reference: Option<PathBuf>,
    /// Query RNA counts
    #[arg(long)]
    pub query: PathBuf,
    /// H5AD count layer used for the reference
    #[arg(long, requires = "reference")]
    pub reference_layer: Option<String>,
    /// H5AD count layer used for the query
    #[arg(long)]
    pub query_layer: Option<String>,
    #[arg(long, value_enum, default_value = "rpca")]
    pub method: Method,
    /// TSV with an id column and reference annotations
    #[arg(long, requires = "reference")]
    pub reference_metadata: Option<PathBuf>,
    /// Reference metadata column to transfer as categorical values, repeatable
    #[arg(long)]
    pub categorical: Vec<String>,
    /// Reference metadata column to transfer as continuous values, repeatable
    #[arg(long)]
    pub continuous: Vec<String>,
    /// Fixed reference UMAP coordinates keyed by id
    #[arg(long, requires = "reference")]
    pub reference_umap: Option<PathBuf>,
    /// Fit a reference UMAP before projecting query cells
    #[arg(long, requires = "reference", conflicts_with = "reference_umap")]
    pub fit_reference_umap: bool,
    #[arg(long, default_value_t = 2000)]
    pub features: usize,
    #[arg(long, default_value_t = 20)]
    pub dimensions: usize,
    #[arg(long, default_value_t = 5)]
    pub anchor_k: usize,
    #[arg(long, default_value_t = 50)]
    pub transfer_k: usize,
    #[arg(long, default_value_t = 30)]
    pub umap_neighbors: usize,
    #[arg(long, default_value_t = 0.3)]
    pub umap_min_dist: f64,
    #[arg(long, default_value_t = 1.0)]
    pub umap_spread: f64,
    #[arg(long, default_value_t = 30)]
    pub umap_epochs: usize,
    #[arg(long, default_value_t = 42)]
    pub seed: u64,
    /// Budget for mapping workspaces after sparse input loading
    #[arg(long, default_value_t = 1024)]
    pub memory_mib: usize,
    #[arg(long)]
    pub out_dir: PathBuf,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Reference {
    version: u32,
    genes: Vec<String>,
    cells: Vec<String>,
    /// Gene-major standardized expression for reproducible anchor construction.
    scaled_bits: Vec<u64>,
    metadata: BTreeMap<String, Vec<String>>,
    umap: Option<Vec<[f64; 2]>>,
}

fn read_counts(path: &Path, layer: Option<&str>) -> Result<Dataset> {
    let options = input::InputOptions {
        layer,
        ..Default::default()
    };
    let data = input::load_with_options(path, options)?.dataset;
    if !data.expression().scale.is_raw() {
        return Err(Error::invalid(
            "reference mapping requires a raw count matrix",
        ));
    }
    if data.n_cells() < 2 {
        return Err(Error::invalid(
            "reference mapping requires at least two cells per dataset",
        ));
    }
    if data.genes().iter().all(|gene| gene.is_rna()) {
        Ok(data)
    } else {
        data.select_feature_type(crate::types::RNA_FEATURE_TYPE)
    }
}

fn gene_indices(data: &Dataset) -> HashMap<&str, usize> {
    data.genes()
        .iter()
        .enumerate()
        .map(|(index, gene)| (gene.id.as_ref(), index))
        .collect()
}

fn standardize(
    data: &Dataset,
    genes: &[String],
    indices: &HashMap<&str, usize>,
) -> Result<Mat<f64>> {
    let matrix = data.matrix();
    let integer = data.integer_counts();
    let mut target = vec![None; data.n_genes()];
    for (index, gene) in genes.iter().enumerate() {
        let source = indices.get(gene.as_str()).ok_or_else(|| {
            Error::invalid(format!(
                "query is missing prepared reference RNA feature {gene}"
            ))
        })?;
        target[*source] = Some(index);
    }
    let mut result = Mat::zeros(data.n_cells(), genes.len());
    for cell in 0..data.n_cells() {
        let mut library = 0.0;
        let range = crate::stats::cell_range(matrix, cell);
        for index in range.clone() {
            library +=
                integer.map_or_else(|| f64::from(matrix.values()[index]), |x| x[index] as f64);
        }
        if !library.is_finite() || library <= 0.0 {
            return Err(Error::invalid(format!(
                "invalid RNA library size for cell {}",
                data.cells()[cell].id
            )));
        }
        for index in range {
            if let Some(gene) = target[matrix.row_idx()[index] as usize] {
                let count =
                    integer.map_or_else(|| f64::from(matrix.values()[index]), |x| x[index] as f64);
                result[(cell, gene)] = (count / library * 1e4).ln_1p();
            }
        }
    }
    for gene in 0..genes.len() {
        let n = data.n_cells() as f64;
        let mean = (0..data.n_cells()).map(|i| result[(i, gene)]).sum::<f64>() / n;
        let sd = ((0..data.n_cells())
            .map(|i| (result[(i, gene)] - mean).powi(2))
            .sum::<f64>()
            / (n - 1.0))
            .sqrt();
        for i in 0..data.n_cells() {
            result[(i, gene)] = if sd == 0.0 {
                0.0
            } else {
                ((result[(i, gene)] - mean) / sd).min(10.0)
            };
        }
    }
    Ok(result)
}

fn budget(reference: usize, query: usize, features: usize, args: &Args) -> Result<()> {
    // Account for matrices, thin SVD factors and temporary storage. The input
    // loader and annotation strings have separate allocation lifetimes.
    let estimate = (|| {
        let total = reference.checked_add(query)?;
        let expression = total.checked_mul(features)?;
        let cca = if matches!(args.method, Method::Cca) {
            reference.checked_mul(query)?
        } else {
            0
        };
        expression
            .checked_add(cca)?
            .checked_mul(8 * 8)?
            .checked_add(
                total
                    .checked_mul(args.anchor_k.min(reference.max(query)))?
                    .checked_mul(64)?,
            )
    })();
    if estimate.is_none_or(|required| required > args.memory_mib.saturating_mul(1024 * 1024)) {
        return Err(Error::invalid(
            "mapping workspaces exceed the memory budget",
        ));
    }
    Ok(())
}

fn validate_reference(reference: &Reference) -> Result<()> {
    let n = reference.cells.len();
    if reference.version != 1
        || n < 2
        || reference.genes.len() < 2
        || n.checked_mul(reference.genes.len()) != Some(reference.scaled_bits.len())
        || reference
            .scaled_bits
            .iter()
            .any(|&v| !f64::from_bits(v).is_finite())
        || reference.cells.iter().any(String::is_empty)
        || reference.cells.iter().collect::<HashSet<_>>().len() != n
        || reference.genes.iter().collect::<HashSet<_>>().len() != reference.genes.len()
        || reference.metadata.values().any(|v| v.len() != n)
        || reference
            .umap
            .as_ref()
            .is_some_and(|u| u.len() != n || u.iter().flatten().any(|v| !v.is_finite()))
    {
        return Err(Error::invalid(
            "invalid reference bundle or unsupported version",
        ));
    }
    Ok(())
}

pub fn run(args: Args) -> Result<()> {
    if args.features < 2
        || args.dimensions == 0
        || args.anchor_k == 0
        || args.transfer_k == 0
        || args.umap_neighbors < 2
        || args.umap_epochs == 0
    {
        return Err(Error::invalid(
            "invalid mapping dimensions, feature limit or neighbor count",
        ));
    }
    // A MEX input is a directory. Protect its members as well as direct inputs.
    if let Some(path) = &args.save_reference
        && path.try_exists().map_err(|e| Error::io(path, e))?
    {
        return Err(Error::invalid("saved reference must use a new file"));
    }
    let query = read_counts(&args.query, args.query_layer.as_deref())?;
    let query_indices = gene_indices(&query);
    let (mut reference, x) = if let Some(path) = &args.reference {
        let data = read_counts(path, args.reference_layer.as_deref())?;
        let ref_indices = gene_indices(&data);
        let upper_bound = args
            .features
            .min(ref_indices.len())
            .min(query_indices.len());
        budget(data.n_cells(), query.n_cells(), upper_bound, &args)?;
        let hvg = hvg::run_dataset_hvg(&data, HVGMode::SeuratVst, data.n_genes(), 20, None)?;
        let mut ranked: Vec<_> = data
            .genes()
            .iter()
            .enumerate()
            .filter(|(i, g)| {
                hvg.highly_variable_rank[*i] >= 0
                    && hvg.variances[*i] > 0.0
                    && ref_indices.contains_key(g.id.as_ref())
                    && query_indices.contains_key(g.id.as_ref())
            })
            .collect();
        ranked.sort_unstable_by_key(|(i, _)| hvg.highly_variable_rank[*i]);
        let genes: Vec<_> = ranked
            .into_iter()
            .take(args.features)
            .map(|(_, g)| g.id.to_string())
            .collect();
        if genes.len() < 2 {
            return Err(Error::invalid(
                "reference and query need at least two variable shared RNA genes",
            ));
        }
        let x = standardize(&data, &genes, &ref_indices)?;
        let cells: Vec<_> = data.cells().iter().map(|c| c.id.to_string()).collect();
        let metadata = args
            .reference_metadata
            .as_deref()
            .map(|path| tables::metadata(path, &cells))
            .transpose()?
            .unwrap_or_default();
        let umap = args
            .reference_umap
            .as_deref()
            .map(|path| tables::coordinates(path, &cells))
            .transpose()?;
        let mut reference = Reference {
            version: 1,
            genes,
            cells,
            scaled_bits: Vec::new(),
            metadata,
            umap,
        };
        if args.save_reference.is_some() {
            reference.scaled_bits = (0..x.ncols())
                .flat_map(|gene| {
                    (0..x.nrows()).map({
                        let x = &x;
                        move |cell| x[(cell, gene)].to_bits()
                    })
                })
                .collect();
        }
        (reference, x)
    } else if let Some(path) = &args.reference_model {
        let file = File::open(path).map_err(|e| Error::io(path, e))?;
        let limit = args.memory_mib.saturating_mul(1024 * 1024);
        if file.metadata().map_err(|e| Error::io(path, e))?.len() > limit as u64 {
            return Err(Error::invalid("reference bundle exceeds the memory budget"));
        }
        let mut reference: Reference = serde_json::from_reader(BufReader::new(file))
            .map_err(|e| Error::invalid(format!("cannot decode reference bundle: {e}")))?;
        validate_reference(&reference)?;
        budget(
            reference.cells.len(),
            query.n_cells(),
            reference.genes.len(),
            &args,
        )?;
        let n = reference.cells.len();
        let x = Mat::from_fn(n, reference.genes.len(), |row, col| {
            f64::from_bits(reference.scaled_bits[col * n + row])
        });
        reference.scaled_bits = Vec::new();
        (reference, x)
    } else {
        return Err(Error::invalid(
            "a raw reference or a reference bundle is required",
        ));
    };

    let y = standardize(&query, &reference.genes, &query_indices)?;
    let query_cells: Vec<_> = query.cells().iter().map(|c| c.id.to_string()).collect();
    let mapped = alignment::align(&x, &y, &reference.cells, &query_cells, &args)?;
    if args.fit_reference_umap {
        reference.umap = Some(projection::fit_reference(&mapped.reference, &args)?);
    }
    let predictions = tables::predict(&reference, &mapped, &args)?;
    let projected = reference
        .umap
        .as_ref()
        .map(|umap| projection::project(&mapped, umap, &reference.cells, &query_cells, &args))
        .transpose()?;
    tables::outputs(
        &reference,
        &query_cells,
        &mapped,
        &predictions,
        projected.as_deref(),
        &args,
    )?;
    if let Some(path) = &args.save_reference {
        output::write_atomic(path, |p| {
            let mut writer = BufWriter::new(File::create(p).map_err(|e| Error::io(p, e))?);
            serde_json::to_writer(&mut writer, &reference)
                .map_err(|e| Error::invalid(format!("cannot encode reference bundle: {e}")))?;
            std::io::Write::flush(&mut writer).map_err(|e| Error::io(p, e))
        })?;
    }
    Ok(())
}
