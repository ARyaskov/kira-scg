use std::path::Path;
use std::time::Instant;

use kira_scio::{Reader, discover as discover_mtx_dataset};
use serde::Serialize;

use crate::error::{Error, Result};
use crate::filter::{
    FilterConfig, build_cell_mask, build_gene_mask, build_index_map, filter_dataset,
};
use crate::hvg::{HVGMode, HVGResult, run_hvg};
use crate::normalize::{NormalizeConfig, log_normalize_csc};
use crate::pca::{PCAConfig, PCAResult, run_pca};
use crate::qc::{CellQC, GeneQC, compute_cell_qc, compute_gene_qc};
use crate::simd;
use crate::sparse::SparseCSC;
use crate::types::Dataset;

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
    pub cell_qc: CellQC,
    pub gene_qc: GeneQC,
    pub hvg: Option<HVGResult>,
    pub pca: Option<PCAResult>,
    pub summary: QcSummary,
}

#[derive(Debug, Serialize)]
pub struct QcSummary {
    pub stage: String,
    pub input_dir: String,
    pub thresholds: QcThresholds,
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
    pub n_selected: usize,
}

#[derive(Debug, Serialize)]
pub struct PcaSummary {
    pub components: usize,
    pub oversample: usize,
    pub power_iters: usize,
}

pub struct PipelineConfig {
    pub qc: FilterConfig,
    pub normalization: Option<NormalizeConfig>,
    pub hvg: Option<HvgConfig>,
    pub pca: Option<PCAConfig>,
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

fn stats_enabled() -> bool {
    matches!(std::env::var("KIRA_STATS").as_deref(), Ok("1"))
}

fn log_step(label: &str, start: Instant, extra: &str) {
    if stats_enabled() {
        let ms = start.elapsed().as_millis();
        if extra.is_empty() {
            println!("[kira-scg] {label} {ms}ms");
        } else {
            println!("[kira-scg] {label} {ms}ms {extra}");
        }
    }
}

pub fn load_10x_dir(input_dir: &Path) -> Result<DatasetAndSummary> {
    let paths = discover_mtx_dataset(input_dir)
        .map_err(|e| Error::invalid(format!("kira-scio discover error: {e}")))?;

    let features_path = paths.features.or(paths.genes).ok_or_else(|| {
        Error::invalid("missing required file: features.tsv(.gz) or genes.tsv(.gz)")
    })?;
    let barcodes_path = paths
        .barcodes
        .ok_or_else(|| Error::invalid("missing required file: barcodes.tsv(.gz)"))?;

    let canonical = Reader::new(input_dir)
        .read_all()
        .map_err(|e| Error::invalid(format!("kira-scio read error: {e}")))?;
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

    let genes = metadata
        .gene_ids
        .iter()
        .zip(metadata.gene_symbols.iter())
        .map(|(id, name)| {
            let is_mito = id.starts_with("MT-") || name.starts_with("MT-");
            crate::types::Gene {
                id: id.clone(),
                name: name.clone(),
                kind: None,
                is_mito,
            }
        })
        .collect::<Vec<_>>();
    let cells = metadata
        .barcodes
        .into_iter()
        .map(|id| crate::types::Cell { id })
        .collect::<Vec<_>>();

    if n_rows != genes.len() {
        return Err(Error::invalid(format!(
            "features count ({}) does not match matrix rows ({})",
            genes.len(),
            n_rows
        )));
    }
    if n_cols != cells.len() {
        return Err(Error::invalid(format!(
            "barcodes count ({}) does not match matrix cols ({})",
            cells.len(),
            n_cols
        )));
    }

    let col_ptr = matrix
        .col_ptr
        .into_iter()
        .map(|v| u32::try_from(v).map_err(|_| Error::invalid("col_ptr entry exceeds u32::MAX")))
        .collect::<Result<Vec<_>>>()?;
    let row_idx = matrix
        .row_idx
        .into_iter()
        .map(|v| u32::try_from(v).map_err(|_| Error::invalid("row_idx entry exceeds u32::MAX")))
        .collect::<Result<Vec<_>>>()?;
    let matrix = SparseCSC {
        n_rows,
        n_cols,
        col_ptr,
        row_idx,
        values: matrix.values,
    };
    matrix.validate()?;

    let dataset = Dataset {
        matrix,
        genes,
        cells,
    };

    let summary = Summary {
        input_dir: input_dir.to_string_lossy().to_string(),
        files: SummaryFiles {
            matrix: paths.matrix.to_string_lossy().to_string(),
            features: features_path.to_string_lossy().to_string(),
            barcodes: barcodes_path.to_string_lossy().to_string(),
        },
        n_genes: dataset.genes.len(),
        n_cells: dataset.cells.len(),
        nnz: dataset.matrix.nnz(),
        matrix_market: MatrixMarketSummary {
            reported_rows: n_rows,
            reported_cols: n_cols,
            reported_nnz: nnz,
        },
        duplicates_handling: "none".to_string(),
        col_sorted: false,
    };

    Ok(DatasetAndSummary { dataset, summary })
}

pub fn run_qc_and_filter(
    input_dir: &Path,
    cfg: FilterConfig,
    normalize: Option<NormalizeConfig>,
    hvg_mode: Option<HVGMode>,
    hvg_top: usize,
    hvg_bins: usize,
    pca: Option<PCAConfig>,
    threads_enabled: bool,
) -> Result<QcResult> {
    let overall = Instant::now();
    let t_load = Instant::now();
    let loaded = load_10x_dir(input_dir)?;
    log_step(
        "load",
        t_load,
        &format!(
            "n_cells={} n_genes={} nnz={}",
            loaded.dataset.cells.len(),
            loaded.dataset.genes.len(),
            loaded.dataset.matrix.nnz()
        ),
    );
    let before = QcCounts {
        n_cells: loaded.dataset.cells.len(),
        n_genes: loaded.dataset.genes.len(),
        nnz: loaded.dataset.matrix.nnz(),
    };

    let t_qc = Instant::now();
    let pre_cell_qc = compute_cell_qc(&loaded.dataset.matrix, &loaded.dataset.genes)?;
    let pre_gene_qc = compute_gene_qc(&loaded.dataset.matrix)?;
    log_step("qc-pre", t_qc, "");

    let t_filter = Instant::now();
    let keep_cell = build_cell_mask(&pre_cell_qc, &cfg);
    let keep_gene = build_gene_mask(&pre_gene_qc, &cfg);

    let (cell_map, new_n_cells) = build_index_map(&keep_cell);
    let (gene_map, new_n_genes) = build_index_map(&keep_gene);

    let mut dataset = filter_dataset(
        &loaded.dataset,
        &keep_gene,
        &keep_cell,
        &gene_map,
        &cell_map,
        new_n_genes,
        new_n_cells,
    )?;
    log_step(
        "filter",
        t_filter,
        &format!(
            "n_cells={} n_genes={} nnz={}",
            dataset.cells.len(),
            dataset.genes.len(),
            dataset.matrix.nnz()
        ),
    );

    let t_qc_post = Instant::now();
    let cell_qc = compute_cell_qc(&dataset.matrix, &dataset.genes)?;
    let gene_qc = compute_gene_qc(&dataset.matrix)?;
    log_step("qc-post", t_qc_post, "");

    let normalization = if let Some(cfg) = normalize {
        let t_norm = Instant::now();
        let out = run_normalization(&mut dataset, cfg, threads_enabled)?;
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
    if let Some(mode) = hvg_mode {
        if normalization.is_none() {
            return Err(Error::invalid("HVG requires normalization"));
        }
        let t_hvg = Instant::now();
        let hvg = run_hvg(&dataset.matrix, mode, hvg_top, hvg_bins)?;
        let n_selected = hvg.highly_variable.iter().filter(|&&v| v).count();
        log_step(
            "hvg",
            t_hvg,
            &format!("selected={} top_n={}", n_selected, hvg_top),
        );
        hvg_summary = Some(HvgSummary {
            mode: match mode {
                HVGMode::Scanpy => "scanpy".to_string(),
                HVGMode::Kira => "kira".to_string(),
            },
            top_n: hvg_top,
            n_selected,
        });
        hvg_result = Some(hvg);
    }

    let mut pca_result = None;
    let mut pca_summary = None;
    if let Some(cfg) = pca {
        let hvg = hvg_result
            .as_ref()
            .ok_or_else(|| Error::invalid("PCA requires HVG"))?;
        let t_pca = Instant::now();
        let result = run_pca(&dataset, hvg, cfg, threads_enabled)?;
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
            oversample: cfg.oversample,
            power_iters: cfg.power_iters,
        });
        pca_result = Some(result);
    }

    let after = QcCounts {
        n_cells: dataset.cells.len(),
        n_genes: dataset.genes.len(),
        nnz: dataset.matrix.nnz(),
    };

    let removed = QcRemoved {
        cells: before.n_cells.saturating_sub(after.n_cells),
        genes: before.n_genes.saturating_sub(after.n_genes),
    };

    let summary = QcSummary {
        stage: "qc".to_string(),
        input_dir: input_dir.to_string_lossy().to_string(),
        thresholds: QcThresholds {
            min_genes_per_cell: cfg.min_genes_per_cell,
            max_pct_mt: cfg.max_pct_mt,
            min_cells_per_gene: cfg.min_cells_per_gene,
        },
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
    log_normalize_csc(&mut dataset.matrix, cfg.scale_factor, threads_enabled)?;
    Ok(Some(NormalizationSummary {
        method: "log1p".to_string(),
        scale_factor: cfg.scale_factor,
        dtype: "f32".to_string(),
        simd: simd::backend_name().to_string(),
    }))
}
