use std::collections::HashSet;
use std::path::Path;
use std::sync::OnceLock;
use std::time::Instant;

use serde::Serialize;

use crate::error::{Error, Result};
use crate::filter::{FilterConfig, FilterOrder, build_cell_mask, build_gene_mask, filter_dataset};
use crate::hvg::{HVGMode, HVGResult, run_dataset_hvg};
use crate::metadata::MatchReport;
use crate::normalize::{NormalizeConfig, log_normalize_with_counts};
use crate::pca::{PCAConfig, PCAResult, run_pca};
use crate::qc::{
    CellQC, CellQcReport, GeneQC, compute_dataset_cell_qc, compute_gene_qc,
    compute_gene_qc_for_cells,
};
use crate::simd;
use crate::types::{Dataset, RawCounts};

pub use crate::input::{
    DatasetAndSummary, MatrixMarketSummary, Summary, SummaryFiles, load_10x_dir,
};

pub struct QcResult {
    pub dataset: Dataset,
    /// Filtered real-valued counts retained after normalization. Integer counts live in the dataset.
    pub counts: Option<Vec<f32>>,
    pub cell_qc: CellQC,
    pub pre_filter_cell_qc: Option<CellQcReport>,
    pub gene_qc: GeneQC,
    pub hvg: Option<HVGResult>,
    pub pca: Option<PCAResult>,
    pub summary: QcSummary,
}

impl QcResult {
    /// Borrow the filtered raw counts when the pipeline retained them.
    pub fn raw_counts(&self) -> Option<RawCounts<'_>> {
        self.dataset
            .raw_counts()
            .or_else(|| self.counts.as_deref().map(RawCounts::Real))
    }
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
    pub excluded_non_rna_features: usize,
    pub mitochondrial_annotation: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    #[serde(rename = "advanced_qc")]
    pub advanced: Option<crate::qc::AdvancedReport>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub batch_key: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub input_expression: Option<crate::types::ExpressionProvenance>,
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
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cell_qc_tsv: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub metadata_match: Option<MatchReport>,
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
    /// Keep counts after normalization for export or other consumers.
    pub retain_counts: bool,
    /// Retain the input barcodes, metrics and filtering decisions for reporting.
    pub report_cell_qc: bool,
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
            if self.normalization.is_none()
                && !matches!(hvg.mode, HVGMode::SeuratV3 | HVGMode::SeuratVst)
            {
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
            if self.normalization.is_none() {
                return Err(Error::invalid("PCA requires normalization"));
            }
            pca.requested_width()?;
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

/// Run the validated plan on a dataset supplied by any input adapter.
pub fn run(dataset: Dataset, plan: &PipelinePlan) -> Result<QcResult> {
    run_with_options(dataset, plan, &crate::qc::AdvancedQc::default(), None)
}

pub fn run_with_options(
    dataset: Dataset,
    plan: &PipelinePlan,
    advanced: &crate::qc::AdvancedQc,
    batch_key: Option<&str>,
) -> Result<QcResult> {
    plan.validate()?;
    if batch_key.is_some() && plan.hvg.is_none() {
        return Err(Error::invalid("--batch-key requires HVG selection"));
    }
    if !dataset.expression().scale.is_raw() {
        return Err(Error::invalid(
            "count-based QC requires raw count expression",
        ));
    }
    with_threads(plan.threads, || {
        run_stages(dataset, plan, advanced, batch_key)
    })
}

pub fn with_threads<T: Send>(
    threads: Option<usize>,
    operation: impl FnOnce() -> Result<T> + Send,
) -> Result<T> {
    validate_threads(threads)?;
    #[cfg(feature = "threads")]
    if let Some(threads) = threads {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .map_err(|error| Error::ThreadPool {
                message: error.to_string(),
            })?;
        return pool.install(operation);
    }
    operation()
}

fn run_stages(
    mut dataset: Dataset,
    plan: &PipelinePlan,
    advanced: &crate::qc::AdvancedQc,
    batch_key: Option<&str>,
) -> Result<QcResult> {
    let cfg = plan.qc;
    #[cfg(feature = "threads")]
    let threads = rayon::current_num_threads();
    #[cfg(not(feature = "threads"))]
    let threads = 1;
    let overall = Instant::now();
    let excluded_non_rna_features = dataset.genes().iter().filter(|gene| !gene.is_rna()).count();
    if excluded_non_rna_features != 0 {
        dataset = dataset.select_feature_type(crate::types::RNA_FEATURE_TYPE)?;
    }
    let input_expression = dataset.expression().clone();
    let imported_flags = (0..dataset.n_genes())
        .filter(|&row| dataset.feature_metadata().binary_flag("mt", row).is_some())
        .count();
    let mitochondrial_annotation = if let Some(annotation) = &plan.mito_genes {
        for gene in dataset.genes_mut() {
            gene.is_mito =
                annotation.genes.contains(&*gene.id) || annotation.genes.contains(&*gene.name);
        }
        annotation.source.clone()
    } else if imported_flags > 0 {
        if imported_flags == dataset.n_genes() {
            "var/mt"
        } else {
            "var/mt+prefixes"
        }
        .to_owned()
    } else {
        "prefixes".to_string()
    };
    if !dataset.genes().iter().any(|g| g.is_mito) {
        eprintln!("Warning: no mitochondrial genes identified using {mitochondrial_annotation}");
    }
    let before = QcCounts {
        n_cells: dataset.n_cells(),
        n_genes: dataset.n_genes(),
        nnz: dataset.nnz(),
    };

    let t_qc = Instant::now();
    let pre_cell_qc = compute_dataset_cell_qc(&dataset)?;
    let mut keep_cell = build_cell_mask(&pre_cell_qc, &cfg);
    let mut additional = advanced.apply(&dataset, &pre_cell_qc, &cfg, &mut keep_cell)?;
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
    let input_cells = plan.report_cell_qc.then(|| dataset.cells().to_vec());
    let mut dataset = filter_dataset(dataset, &keep_gene, &keep_cell)?;
    let pre_filter_cell_qc =
        input_cells.map(|cells| CellQcReport::new(cells, pre_cell_qc, keep_cell, cfg));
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
    let cell_qc = compute_dataset_cell_qc(&dataset)?;
    additional.finish(&dataset, &cell_qc)?;
    let gene_qc = compute_gene_qc(dataset.matrix())?;
    log_step("qc-post", t_qc_post, "");

    let select_hvg = |dataset: &Dataset, config: &HvgConfig| -> Result<HVGResult> {
        let started = Instant::now();
        let hvg = run_dataset_hvg(dataset, config.mode, config.top_n, config.bins, batch_key)?;
        let selected = hvg.highly_variable.iter().filter(|&&v| v).count();
        log_step(
            "hvg",
            started,
            &format!("selected={selected} top_n={}", config.top_n),
        );
        Ok(hvg)
    };
    let raw_hvg = plan
        .hvg
        .as_ref()
        .filter(|h| matches!(h.mode, HVGMode::SeuratV3 | HVGMode::SeuratVst))
        .map(|h| select_hvg(&dataset, h))
        .transpose()?;
    let counts =
        (plan.retain_counts && plan.normalization.is_some() && dataset.integer_counts().is_none())
            .then(|| dataset.matrix().values().to_vec());
    let normalization = if let Some(cfg) = plan.normalization {
        let t_norm = Instant::now();
        let out = run_normalization(&mut dataset, cfg, threads > 1)?;
        if !plan.retain_counts {
            dataset.discard_integer_counts();
        }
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
        let hvg = match raw_hvg {
            Some(hvg) => hvg,
            None => select_hvg(&dataset, config)?,
        };
        let n_selected = hvg.highly_variable.iter().filter(|&&v| v).count();
        hvg_summary = Some(HvgSummary {
            mode: config.mode.name().to_string(),
            top_n: config.top_n,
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
        let result = run_pca(&dataset, hvg, cfg)?;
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
        excluded_non_rna_features,
        mitochondrial_annotation,
        advanced: (!additional.is_empty()).then_some(additional),
        batch_key: batch_key.map(str::to_owned),
        input_expression: input_expression
            .source_matrix
            .as_deref()
            .is_some_and(|m| !matches!(m, "matrix.mtx" | "/matrix"))
            .then_some(input_expression),
        removal_reasons,
        before,
        after,
        removed,
        normalization,
        hvg: hvg_summary,
        pca: pca_summary,
        export: None,
        cell_qc_tsv: None,
        metadata_match: None,
    };
    log_step("total", overall, "");

    Ok(QcResult {
        dataset,
        counts,
        cell_qc,
        pre_filter_cell_qc,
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
    if !dataset.expression().scale.is_raw() {
        return Err(Error::invalid(
            "normalization requires raw count expression",
        ));
    }
    let (matrix, counts) = dataset.normalization_input();
    log_normalize_with_counts(matrix, counts, cfg.scale_factor, threads_enabled)?;
    dataset.mark_log_normalized(cfg.scale_factor);
    Ok(Some(NormalizationSummary {
        method: "log1p".to_string(),
        scale_factor: cfg.scale_factor,
        dtype: "f32".to_string(),
        simd: simd::backend_name().to_string(),
    }))
}
