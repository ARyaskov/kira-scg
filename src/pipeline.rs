use std::collections::HashSet;
use std::path::Path;
use std::sync::{Arc, OnceLock};
use std::time::Instant;

use kira_scio::{Reader, discover as discover_mtx_dataset};
use serde::Serialize;

use crate::error::{Error, Result};
use crate::filter::{FilterConfig, FilterOrder, build_cell_mask, build_gene_mask, filter_dataset};
use crate::hvg::{HVGMode, HVGResult, run_hvg};
use crate::normalize::{NormalizeConfig, log_normalize_csc};
use crate::pca::{PCAConfig, PCAResult, run_pca};
use crate::qc::{CellQC, GeneQC, compute_cell_qc, compute_gene_qc, compute_gene_qc_for_cells};
use crate::simd;
use crate::types::{Cell, Dataset, Gene, is_mitochondrial};

pub struct DatasetAndSummary {
    pub dataset: Dataset,
    pub summary: Summary,
}

#[derive(Debug, Serialize)]
pub struct Summary {
    pub input_dir: String,
    pub files: SummaryFiles,
    pub n_genes: usize,
    pub n_cells: usize,
    pub nnz: usize,
    pub matrix_market: MatrixMarketSummary,
    pub duplicates_handling: String,
    pub col_sorted: bool,
}

#[derive(Debug, Serialize)]
pub struct SummaryFiles {
    pub matrix: String,
    pub features: String,
    pub barcodes: String,
}

#[derive(Debug, Serialize)]
pub struct MatrixMarketSummary {
    pub reported_rows: usize,
    pub reported_cols: usize,
    pub reported_nnz: usize,
}

pub struct QcResult {
    pub dataset: Dataset,
    /// Filtered input counts aligned to the dataset CSC indices after normalization.
    pub counts: Option<Vec<f32>>,
    pub cell_qc: CellQC,
    pub gene_qc: GeneQC,
    pub hvg: Option<HVGResult>,
    pub pca: Option<PCAResult>,
    pub summary: QcSummary,
}

#[derive(Debug, Serialize)]
pub struct QcSummary {
    pub stage: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub input_dir: Option<String>,
    pub tool_version: &'static str,
    pub threads: usize,
    pub thresholds: QcThresholds,
    pub filter_order: FilterOrder,
    pub mitochondrial_annotation: String,
    pub removal_reasons: RemovalReasons,
    pub before: QcCounts,
    pub after: QcCounts,
    pub removed: QcRemoved,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub normalization: Option<NormalizationSummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub hvg: Option<HvgSummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pca: Option<PcaSummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub export: Option<ExportSummary>,
}

#[derive(Debug, Serialize)]
pub struct QcThresholds {
    pub min_genes_per_cell: u32,
    pub max_pct_mt: f32,
    pub min_cells_per_gene: u32,
}

#[derive(Debug, Serialize)]
pub struct QcCounts {
    pub n_cells: usize,
    pub n_genes: usize,
    pub nnz: usize,
}

#[derive(Debug, Serialize)]
pub struct QcRemoved {
    pub cells: usize,
    pub genes: usize,
}

#[derive(Debug, Serialize)]
pub struct RemovalReasons {
    pub cells_below_min_genes: usize,
    pub cells_above_max_mito_fraction: usize,
    pub genes_below_min_cells: usize,
}

#[derive(Debug, Serialize)]
pub struct NormalizationSummary {
    pub method: String,
    pub scale_factor: f32,
    pub dtype: String,
    pub simd: String,
}

#[derive(Debug, Serialize)]
pub struct HvgSummary {
    pub mode: String,
    pub top_n: usize,
    pub bins: usize,
    pub n_selected: usize,
}

#[derive(Debug, Serialize)]
pub struct PcaSummary {
    pub components: usize,
    pub actual_components: usize,
    pub oversample: usize,
    pub power_iters: usize,
}

pub struct PipelinePlan {
    pub qc: FilterConfig,
    pub filter_order: FilterOrder,
    pub mito_genes: Option<MitoAnnotation>,
    pub threads: Option<usize>,
    pub normalization: Option<NormalizeConfig>,
    pub hvg: Option<HvgConfig>,
    pub pca: Option<PCAConfig>,
}

pub struct MitoAnnotation {
    source: String,
    genes: HashSet<String>,
}

impl MitoAnnotation {
    pub fn from_file(path: &Path) -> Result<Self> {
        let list = std::fs::read_to_string(path).map_err(|error| Error::io(path, error))?;
        let genes = list
            .lines()
            .map(str::trim)
            .filter(|line| !line.is_empty() && !line.starts_with('#'))
            .map(str::to_owned)
            .collect();
        Ok(Self {
            source: path.to_string_lossy().into_owned(),
            genes,
        })
    }
}

impl PipelinePlan {
    pub fn validate(&self) -> Result<()> {
        validate_threads(self.threads)?;
        if !(0.0..=1.0).contains(&self.qc.max_pct_mt) {
            return Err(Error::invalid("max_mt must be a fraction between 0 and 1"));
        }
        if let Some(normalization) = self.normalization
            && !(normalization.scale_factor.is_finite() && normalization.scale_factor > 0.0)
        {
            return Err(Error::invalid("scale_factor must be finite and > 0"));
        }
        if let Some(hvg) = &self.hvg {
            if self.normalization.is_none() {
                return Err(Error::invalid("HVG requires normalization"));
            }
            if hvg.top_n == 0 || (!matches!(hvg.mode, HVGMode::Kira) && hvg.bins == 0) {
                return Err(Error::invalid("HVG top and dispersion bins must be > 0"));
            }
        }
        if let Some(pca) = self.pca {
            if self.hvg.is_none() {
                return Err(Error::invalid("PCA requires HVG"));
            }
            if pca.components == 0 || pca.components.checked_add(pca.oversample).is_none() {
                return Err(Error::invalid("invalid PCA components or oversampling"));
            }
        }
        Ok(())
    }
}

pub fn validate_threads(threads: Option<usize>) -> Result<()> {
    if threads == Some(0) {
        return Err(Error::invalid("threads must be > 0"));
    }
    if threads.is_some() && !cfg!(feature = "threads") {
        return Err(Error::FeatureDisabled {
            feature: "threads",
            path: "(threads)".into(),
        });
    }
    Ok(())
}

pub struct HvgConfig {
    pub mode: HVGMode,
    pub top_n: usize,
    pub bins: usize,
}

#[derive(Debug, Serialize)]
pub struct ExportSummary {
    pub format: String,
    pub path: String,
}

pub fn stats_enabled() -> bool {
    static CACHE: OnceLock<bool> = OnceLock::new();
    *CACHE.get_or_init(|| matches!(std::env::var("KIRA_STATS").as_deref(), Ok("1")))
}

pub fn log_step(label: &str, start: Instant, extra: &str) {
    if !stats_enabled() {
        return;
    }
    let ms = start.elapsed().as_millis();
    if extra.is_empty() {
        eprintln!("[kira-scg] {label} {ms}ms");
    } else {
        eprintln!("[kira-scg] {label} {ms}ms {extra}");
    }
}

pub fn load_10x_dir(input_dir: &Path) -> Result<DatasetAndSummary> {
    let paths = discover_mtx_dataset(input_dir).map_err(|e| Error::scio(input_dir, e))?;

    let features_path = paths
        .features
        .clone()
        .or(paths.genes.clone())
        .ok_or_else(|| {
            Error::invalid("missing required file: features.tsv(.gz) or genes.tsv(.gz)")
        })?;
    let barcodes_path = paths
        .barcodes
        .clone()
        .ok_or_else(|| Error::invalid("missing required file: barcodes.tsv(.gz)"))?;

    let canonical = Reader::new(input_dir)
        .read_all()
        .map_err(|e| Error::scio(input_dir, e))?;
    let kira_scio::CanonicalData { metadata, matrix } = canonical;

    let n_rows = matrix.n_genes;
    let n_cols = matrix.n_cells;
    let nnz = matrix.values.len();

    if metadata.gene_ids.len() != n_rows || metadata.gene_symbols.len() != n_rows {
        return Err(Error::invalid(
            "kira-scio returned inconsistent gene metadata lengths",
        ));
    }
    if metadata.barcodes.len() != n_cols {
        return Err(Error::invalid(
            "kira-scio returned inconsistent barcode metadata length",
        ));
    }

    let genes: Vec<Gene> = metadata
        .gene_ids
        .iter()
        .zip(metadata.gene_symbols.iter())
        .map(|(id, symbol)| Gene {
            id: Arc::<str>::from(id.as_str()),
            name: Arc::<str>::from(symbol.as_str()),
            kind: None,
            is_mito: is_mitochondrial(id, symbol),
        })
        .collect();
    let cells: Vec<Cell> = metadata
        .barcodes
        .iter()
        .map(|id| Cell {
            id: Arc::<str>::from(id.as_str()),
        })
        .collect();

    let dataset = Dataset::new(matrix, genes, cells)?;

    let summary = Summary {
        input_dir: input_dir.to_string_lossy().into_owned(),
        files: SummaryFiles {
            matrix: paths.matrix.to_string_lossy().into_owned(),
            features: features_path.to_string_lossy().into_owned(),
            barcodes: barcodes_path.to_string_lossy().into_owned(),
        },
        n_genes: dataset.n_genes(),
        n_cells: dataset.n_cells(),
        nnz: dataset.nnz(),
        matrix_market: MatrixMarketSummary {
            reported_rows: n_rows,
            reported_cols: n_cols,
            reported_nnz: nnz,
        },
        duplicates_handling: "sum".to_string(),
        col_sorted: true,
    };

    Ok(DatasetAndSummary { dataset, summary })
}

/// Run the validated plan on a dataset supplied by any input adapter.
pub fn run(dataset: Dataset, plan: &PipelinePlan) -> Result<QcResult> {
    plan.validate()?;
    #[cfg(feature = "threads")]
    if let Some(threads) = plan.threads {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .map_err(|error| Error::ThreadPool {
                message: error.to_string(),
            })?;
        return pool.install(|| run_stages(dataset, plan));
    }
    run_stages(dataset, plan)
}

fn run_stages(mut dataset: Dataset, plan: &PipelinePlan) -> Result<QcResult> {
    let cfg = plan.qc;
    #[cfg(feature = "threads")]
    let threads = rayon::current_num_threads();
    #[cfg(not(feature = "threads"))]
    let threads = 1;
    let overall = Instant::now();
    let mitochondrial_annotation = if let Some(annotation) = &plan.mito_genes {
        for gene in dataset.genes_mut() {
            gene.is_mito =
                annotation.genes.contains(&*gene.id) || annotation.genes.contains(&*gene.name);
        }
        annotation.source.clone()
    } else {
        "prefixes".to_string()
    };
    let before = QcCounts {
        n_cells: dataset.n_cells(),
        n_genes: dataset.n_genes(),
        nnz: dataset.nnz(),
    };

    let t_qc = Instant::now();
    let pre_cell_qc = compute_cell_qc(dataset.matrix(), dataset.genes())?;
    let keep_cell = build_cell_mask(&pre_cell_qc, &cfg);
    let gene_cell_mask = match plan.filter_order {
        FilterOrder::Simultaneous => None,
        FilterOrder::CellsFirst => Some(keep_cell.as_slice()),
    };
    let pre_gene_qc = compute_gene_qc_for_cells(dataset.matrix(), gene_cell_mask)?;
    let keep_gene = build_gene_mask(&pre_gene_qc, &cfg);
    let removal_reasons = RemovalReasons {
        cells_below_min_genes: pre_cell_qc
            .n_genes
            .iter()
            .filter(|&&n| n < cfg.min_genes_per_cell)
            .count(),
        cells_above_max_mito_fraction: pre_cell_qc
            .pct_mt
            .iter()
            .filter(|&&fraction| fraction > cfg.max_pct_mt)
            .count(),
        genes_below_min_cells: keep_gene.iter().filter(|&&keep| !keep).count(),
    };
    log_step("qc-pre", t_qc, "");

    let t_filter = Instant::now();
    let mut dataset = filter_dataset(dataset, &keep_gene, &keep_cell)?;
    log_step(
        "filter",
        t_filter,
        &format!(
            "n_cells={} n_genes={} nnz={}",
            dataset.n_cells(),
            dataset.n_genes(),
            dataset.nnz()
        ),
    );

    let t_qc_post = Instant::now();
    let cell_qc = compute_cell_qc(dataset.matrix(), dataset.genes())?;
    let gene_qc = compute_gene_qc(dataset.matrix())?;
    log_step("qc-post", t_qc_post, "");

    let counts = plan.normalization.map(|_| dataset.matrix().values.clone());
    let normalization = if let Some(cfg) = plan.normalization {
        let t_norm = Instant::now();
        let out = run_normalization(&mut dataset, cfg, threads > 1)?;
        log_step(
            "normalize",
            t_norm,
            &format!("scale_factor={}", cfg.scale_factor),
        );
        out
    } else {
        None
    };

    let mut hvg_result = None;
    let mut hvg_summary = None;
    if let Some(config) = &plan.hvg {
        let t_hvg = Instant::now();
        let hvg_top = config.top_n;
        let hvg = run_hvg(dataset.matrix(), config.mode, hvg_top, config.bins)?;
        let n_selected = hvg.highly_variable.iter().filter(|&&v| v).count();
        log_step(
            "hvg",
            t_hvg,
            &format!("selected={n_selected} top_n={hvg_top}"),
        );
        hvg_summary = Some(HvgSummary {
            mode: config.mode.name().to_string(),
            top_n: hvg_top,
            bins: config.bins,
            n_selected,
        });
        hvg_result = Some(hvg);
    }

    let mut pca_result = None;
    let mut pca_summary = None;
    if let Some(cfg) = plan.pca {
        let hvg = hvg_result
            .as_ref()
            .ok_or_else(|| Error::invalid("PCA requires HVG"))?;
        let t_pca = Instant::now();
        let result = run_pca(&dataset, hvg, cfg, threads > 1)?;
        log_step(
            "pca",
            t_pca,
            &format!(
                "components={} oversample={} power_iters={}",
                cfg.components, cfg.oversample, cfg.power_iters
            ),
        );
        pca_summary = Some(PcaSummary {
            components: cfg.components,
            actual_components: result.explained_variance.len(),
            oversample: cfg.oversample,
            power_iters: cfg.power_iters,
        });
        pca_result = Some(result);
    }

    let after = QcCounts {
        n_cells: dataset.n_cells(),
        n_genes: dataset.n_genes(),
        nnz: dataset.nnz(),
    };
    let removed = QcRemoved {
        cells: before.n_cells.saturating_sub(after.n_cells),
        genes: before.n_genes.saturating_sub(after.n_genes),
    };

    let summary = QcSummary {
        stage: "qc".to_string(),
        input_dir: None,
        tool_version: env!("CARGO_PKG_VERSION"),
        threads,
        thresholds: QcThresholds {
            min_genes_per_cell: cfg.min_genes_per_cell,
            max_pct_mt: cfg.max_pct_mt,
            min_cells_per_gene: cfg.min_cells_per_gene,
        },
        filter_order: plan.filter_order,
        mitochondrial_annotation,
        removal_reasons,
        before,
        after,
        removed,
        normalization,
        hvg: hvg_summary,
        pca: pca_summary,
        export: None,
    };
    log_step("total", overall, "");

    Ok(QcResult {
        dataset,
        counts,
        cell_qc,
        gene_qc,
        hvg: hvg_result,
        pca: pca_result,
        summary,
    })
}

pub fn run_normalization(
    dataset: &mut Dataset,
    cfg: NormalizeConfig,
    threads_enabled: bool,
) -> Result<Option<NormalizationSummary>> {
    log_normalize_csc(dataset.matrix_mut(), cfg.scale_factor, threads_enabled)?;
    Ok(Some(NormalizationSummary {
        method: "log1p".to_string(),
        scale_factor: cfg.scale_factor,
        dtype: "f32".to_string(),
        simd: simd::backend_name().to_string(),
    }))
}
