//! Single-load, cell-aligned analysis. All indices in this module are zero-based.
pub mod checkpoint;
mod output;
mod stability;
use crate::{
    Error, Result,
    annotation::{self, AnnotationResult, Evidence, Signature},
    clustering::{self, ClusterMethod, ClusteringConfig, ClusteringResult},
    de::Contrasts,
    embedding::{
        EmbeddingResult, Initialization,
        tsne::{self, TsneConfig},
        umap::{self, UmapConfig, UmapResult},
    },
    filter::{
        FilterConfig, FilterOrder,
        sequential::{FilterReport, SequentialFilter, sequential},
    },
    graph::{self, WeightedGraph},
    hvg::HVGMode,
    markers::{self, MarkerPolicy, MarkerResults},
    metadata::{Categorical, CellMetadata, Column},
    neighbors::{self, KnnGraph, Metric, NeighborConfig},
    normalize::NormalizeConfig,
    pca::{self, OperatorPcaConfig, PCAConfig},
    pipeline::{self, HvgConfig, PcaSummary, PipelinePlan, QcResult},
    scale::{
        Covariate, RegressedExpression, RegressionConfig, ScaledExpression, ScalingConfig,
        ScalingParameters,
    },
    types::Dataset,
};
pub use output::write;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::{collections::BTreeMap, time::Instant};

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Config {
    pub filter: SequentialFilter,
    pub scale_factor: f32,
    pub hvg_top: usize,
    pub scaling: ScalingConfig,
    pub all_genes: bool,
    pub feature_ids: Vec<String>,
    pub regress: Vec<String>,
    pub regression: RegressionConfig,
    pub components: usize,
    pub power_iters: usize,
    pub oversample: usize,
    pub exact_pca: bool,
    pub krylov_pca: bool,
    pub weight_scores: bool,
    pub neighbors: NeighborConfig,
    pub prune: f64,
    pub loops: bool,
    pub clustering: ClusteringConfig,
    /// Select a full partition by agreement after perturbing cell QC.
    pub stable_clustering: bool,
    pub additional_resolutions: Vec<f64>,
    pub umap: Option<UmapConfig>,
    pub umap_metric: Metric,
    pub tsne: Option<TsneConfig>,
    pub markers: bool,
    pub marker_policy: MarkerPolicy,
    pub marker_direction: markers::Direction,
    pub marker_adjustment: markers::Adjustment,
    pub marker_rank: markers::RankBy,
    pub marker_min_detected: f64,
    pub marker_min_log2fc: f64,
    pub marker_top: Option<usize>,
    pub min_group: usize,
    pub evidence: Evidence,
    pub signatures: Vec<Signature>,
    pub seed: u64,
    pub threads: Option<usize>,
    pub memory_budget_bytes: usize,
    pub export_h5ad: bool,
    pub tables: bool,
    pub checkpoint: bool,
    #[cfg(feature = "plots")]
    pub plots: Option<crate::visualization::PlotConfig>,
}
impl Default for Config {
    fn default() -> Self {
        Self {
            filter: SequentialFilter {
                initial_cells_first: true,
                ..Default::default()
            },
            scale_factor: 10000.,
            hvg_top: 2000,
            scaling: ScalingConfig::default(),
            all_genes: false,
            feature_ids: vec![],
            regress: vec![],
            regression: RegressionConfig::default(),
            components: 50,
            power_iters: 5,
            oversample: 20,
            exact_pca: false,
            krylov_pca: true,
            weight_scores: true,
            neighbors: NeighborConfig {
                include_self: true,
                dimensions: (0..10).collect(),
                ..Default::default()
            },
            prune: 1. / 15.,
            loops: true,
            stable_clustering: false,
            clustering: ClusteringConfig {
                method: ClusterMethod::SeuratLouvain,
                resolution: 0.5,
                random_starts: 10,
                ..Default::default()
            },
            additional_resolutions: vec![],
            umap: Some(UmapConfig {
                n_neighbors: 30,
                min_dist: 0.3,
                ..Default::default()
            }),
            umap_metric: Metric::Cosine,
            tsne: None,
            markers: true,
            marker_policy: MarkerPolicy {
                all_genes_family: true,
                ..Default::default()
            },
            marker_direction: markers::Direction::Positive,
            marker_adjustment: markers::Adjustment::Bonferroni,
            marker_rank: markers::RankBy::PValue,
            marker_min_detected: 0.1,
            marker_min_log2fc: 0.25,
            marker_top: Some(20),
            min_group: 1,
            evidence: Evidence::default(),
            signatures: vec![],
            seed: 42,
            threads: None,
            memory_budget_bytes: 512 << 20,
            export_h5ad: cfg!(feature = "hdf5-io"),
            tables: true,
            checkpoint: false,
            #[cfg(feature = "plots")]
            plots: None,
        }
    }
}
impl Config {
    /// Merge nested partial settings over the analysis defaults. Arrays and
    /// explicit nulls replace the corresponding value.
    pub fn from_json(bytes: &[u8]) -> Result<Self> {
        fn overlay(dst: &mut Value, src: Value) {
            if let (Some(d), Value::Object(s)) = (dst.as_object_mut(), &src) {
                for (k, v) in s {
                    overlay(d.entry(k).or_insert(Value::Null), v.clone());
                }
            } else {
                *dst = src;
            }
        }
        let mut value = json!(Self::default());
        let invalid = |e| Error::invalid(format!("analysis configuration: {e}"));
        overlay(&mut value, serde_json::from_slice(bytes).map_err(invalid)?);
        serde_json::from_value(value).map_err(invalid)
    }

    pub fn resolve(&mut self) -> Result<()> {
        pipeline::validate_threads(self.threads)?;
        if self.checkpoint && !self.regress.is_empty() {
            return Err(Error::invalid(
                "checkpointing with regression is unsupported",
            ));
        }
        if self.memory_budget_bytes == 0
            || self.components == 0
            || self.min_group == 0
            || self.all_genes && !self.feature_ids.is_empty()
        {
            return Err(Error::invalid(
                "invalid budget, component count, group size or feature selection",
            ));
        }
        if self.export_h5ad && !cfg!(feature = "hdf5-io") {
            return Err(Error::invalid("analysis export requires hdf5-io"));
        }
        self.clustering.seed = self.seed;
        self.neighbors.seed = self.seed;
        self.neighbors.memory_budget_bytes = self.memory_budget_bytes;
        self.regression.memory_budget_bytes = self.memory_budget_bytes;
        if let Some(u) = &mut self.umap {
            u.seed = self.seed;
            u.memory_budget_bytes = self.memory_budget_bytes;
        }
        if let Some(t) = &mut self.tsne {
            t.seed = self.seed;
            t.memory_budget_bytes = self.memory_budget_bytes;
        }
        Ok(())
    }
    pub fn cluster_key(&self) -> &'static str {
        match self.clustering.method {
            ClusterMethod::Louvain | ClusterMethod::SeuratLouvain => "louvain",
            ClusterMethod::Leiden => "leiden",
        }
    }
}
pub struct AnalysisResult {
    pub config: Config,
    pub qc: QcResult,
    pub filter: FilterReport,
    pub scaling: Vec<ScalingParameters>,
    pub diagnostics: Value,
    pub neighbors: KnnGraph,
    pub snn: WeightedGraph,
    pub pruned: u64,
    pub clusters: Vec<ClusteringResult>,
    pub umap: Option<UmapResult>,
    pub tsne: Option<EmbeddingResult>,
    pub markers: Option<MarkerResults>,
    pub annotations: Vec<AnnotationResult>,
    pub seconds: BTreeMap<&'static str, f64>,
}

pub fn preprocess(data: Dataset, cfg: &Config) -> Result<(QcResult, FilterReport)> {
    let start = Instant::now();
    let (data, report) = sequential(data, &cfg.filter)?;
    pipeline::log_step("sequential", start, "");
    if data.n_cells() < 2
        || data.n_genes() == 0
        || data.matrix().col_ptr().windows(2).any(|w| w[0] == w[1])
    {
        return Err(Error::invalid(
            "QC must leave at least two nonempty cells and one feature; review thresholds",
        ));
    }
    let result = normalize_retained(data, cfg)?;
    Ok((result, report))
}

fn normalize_retained(data: Dataset, cfg: &Config) -> Result<QcResult> {
    let plan = PipelinePlan {
        qc: FilterConfig {
            min_genes_per_cell: 0,
            max_pct_mt: 1.,
            min_cells_per_gene: 0,
        },
        filter_order: FilterOrder::Simultaneous,
        mito_genes: None,
        threads: None,
        normalization: Some(NormalizeConfig {
            scale_factor: cfg.scale_factor,
        }),
        retain_counts: true,
        report_cell_qc: false,
        hvg: Some(HvgConfig {
            mode: HVGMode::SeuratVst,
            top_n: cfg.hvg_top,
            bins: 20,
        }),
        pca: None,
    };
    pipeline::run(data, &plan)
}

fn selected(q: &QcResult, c: &Config) -> Result<Vec<usize>> {
    if !c.feature_ids.is_empty() {
        let lookup: BTreeMap<_, _> = q
            .dataset
            .genes()
            .iter()
            .enumerate()
            .map(|(i, g)| (g.id.as_ref(), i))
            .collect();
        return c
            .feature_ids
            .iter()
            .map(|id| {
                lookup
                    .get(id.as_str())
                    .copied()
                    .ok_or_else(|| Error::invalid(format!("unknown retained feature ID {id}")))
            })
            .collect();
    }
    let h = q
        .hvg
        .as_ref()
        .ok_or_else(|| Error::invalid("HVG results required"))?;
    Ok((0..q.dataset.n_genes())
        .filter(|&i| c.all_genes || h.highly_variable[i])
        .collect())
}

fn regression_numeric<'a>(q: &QcResult, c: &'a Config) -> Result<BTreeMap<&'a String, Vec<f64>>> {
    let mut numeric = BTreeMap::new();
    for name in &c.regress {
        let v = match name.as_str() {
            "n_counts" => q.cell_qc.n_counts.clone(),
            "n_genes" => q.cell_qc.n_genes.iter().map(|&x| x as f64).collect(),
            "pct_mt" => q.cell_qc.pct_mt.iter().map(|&x| x as f64).collect(),
            _ => match q.dataset.cell_metadata().column(name) {
                Some(Column::Categorical(_)) => continue,
                Some(Column::Numeric(v)) => v.clone(),
                Some(Column::Integer(v)) => v.iter().map(|&x| x as f64).collect(),
                Some(Column::Unsigned(v)) => v.iter().map(|&x| x as f64).collect(),
                _ => {
                    return Err(Error::invalid(format!(
                        "missing or unsupported covariate {name}"
                    )));
                }
            },
        };
        numeric.insert(name, v);
    }
    Ok(numeric)
}

fn regression_covariates<'a>(
    q: &'a QcResult,
    c: &'a Config,
    numeric: &'a BTreeMap<&String, Vec<f64>>,
) -> Result<Vec<Covariate<'a>>> {
    c.regress
        .iter()
        .map(|name| {
            if let Some(values) = numeric.get(name) {
                Ok(Covariate::Numeric { name, values })
            } else if let Some(Column::Categorical(v)) = q.dataset.cell_metadata().column(name) {
                Ok(Covariate::Categorical {
                    name,
                    codes: v.codes(),
                })
            } else {
                Err(Error::invalid("unknown covariate"))
            }
        })
        .collect()
}

/// Calculate feature scaling and optional OLS diagnostics without computing PCA.
pub fn scale_parameters(q: &QcResult, c: &Config) -> Result<(Vec<ScalingParameters>, Value)> {
    let genes = selected(q, c)?;
    if c.regress.is_empty() {
        let operator = ScaledExpression::new(q.dataset.matrix(), &genes, c.scaling)?;
        Ok((operator.parameters().to_vec(), json!({"regression":null})))
    } else {
        let numeric = regression_numeric(q, c)?;
        let covariates = regression_covariates(q, c, &numeric)?;
        let operator = RegressedExpression::new(
            q.dataset.matrix(),
            &genes,
            &covariates,
            c.scaling,
            c.regression,
        )?;
        Ok((
            operator.parameters().to_vec(),
            json!({"regression":operator.diagnostics()}),
        ))
    }
}

/// Rehydrate a compatible checkpoint and restore feature metadata.
pub fn resume_projection(
    path: &std::path::Path,
    qc: &mut QcResult,
    config: &Config,
) -> Result<(Vec<ScalingParameters>, Value)> {
    let output = checkpoint::resume(path, qc, config)?;
    attach_parameters(qc, &output.0)?;
    Ok(output)
}

pub fn project(q: &mut QcResult, c: &Config) -> Result<(Vec<ScalingParameters>, Value)> {
    let genes = selected(q, c)?;
    let plan = OperatorPcaConfig {
        pca: PCAConfig {
            components: c.components,
            oversample: c.oversample,
            power_iters: c.power_iters,
        },
        seed: c.seed,
        weight_scores: c.weight_scores,
        exact: c.exact_pca,
        memory_budget_bytes: c.memory_budget_bytes,
    };
    let start = Instant::now();
    let (params, reg, result) = if c.regress.is_empty() {
        let op = ScaledExpression::new(q.dataset.matrix(), &genes, c.scaling)?;
        pipeline::log_step("scale", start, "");
        (
            op.parameters().to_vec(),
            Value::Null,
            if c.krylov_pca {
                pca::run_krylov_pca(&op, &genes, plan)?
            } else {
                pca::run_operator_pca(&op, &genes, plan)?
            },
        )
    } else {
        let numeric = regression_numeric(q, c)?;
        let cov = regression_covariates(q, c, &numeric)?;
        let op =
            RegressedExpression::new(q.dataset.matrix(), &genes, &cov, c.scaling, c.regression)?;
        pipeline::log_step("regress-scale", start, "");
        (
            op.parameters().to_vec(),
            json!(op.diagnostics()),
            if c.krylov_pca {
                pca::run_krylov_pca(&op, &genes, plan)?
            } else {
                pca::run_operator_pca(&op, &genes, plan)?
            },
        )
    };
    let k = result.pca.explained_variance.len();
    let top = (0..k)
        .map(|i| result.top_genes(i, 10))
        .collect::<Result<Vec<_>>>()?;
    let diagnostics = json!({"regression":reg,"pca":result.diagnostics,"sd":result.component_standard_deviations().collect::<Vec<_>>(),"singular_values":result.singular_values,"cumulative":result.cumulative_explained_variance,"top_positive_negative_indices":top,"feature_indices":genes});
    q.summary.pca = Some(PcaSummary {
        components: c.components,
        actual_components: k,
        oversample: c.oversample,
        power_iters: c.power_iters,
    });
    q.pca = Some(result.pca);
    attach_parameters(q, &params)?;
    Ok((params, diagnostics))
}
fn attach_parameters(q: &mut QcResult, params: &[ScalingParameters]) -> Result<()> {
    let mut var = CellMetadata::new(q.dataset.n_genes());
    for (key, get) in [
        (
            "scale_mean",
            (|p: &ScalingParameters| p.mean) as fn(&ScalingParameters) -> f64,
        ),
        ("scale_sd", |p| p.standard_deviation),
        ("scale_offset", |p| p.offset),
        ("scale_multiplier", |p| p.multiplier),
    ] {
        let mut v = vec![f64::NAN; q.dataset.n_genes()];
        for p in params {
            v[p.gene] = get(p);
        }
        var.insert(key.into(), Column::Numeric(v))?;
    }
    q.dataset
        .attach_axis_metadata(CellMetadata::new(q.dataset.n_cells()), var)
}

pub fn run(data: Dataset, config: Config) -> Result<AnalysisResult> {
    run_with_checkpoint(data, config, None)
}
pub fn run_with_checkpoint(
    data: Dataset,
    mut config: Config,
    resume: Option<&std::path::Path>,
) -> Result<AnalysisResult> {
    config.resolve()?;
    pipeline::with_threads(config.threads, || analyze(data, config, resume))
}
fn analyze(
    data: Dataset,
    config: Config,
    resume: Option<&std::path::Path>,
) -> Result<AnalysisResult> {
    let mut seconds = BTreeMap::new();
    let mut last = Instant::now();
    let mut mark = |key| {
        seconds.insert(key, last.elapsed().as_secs_f64());
        last = Instant::now();
    };
    let (mut qc, filter) = preprocess(data, &config)?;
    mark("preprocessing");
    let (scaling, diagnostics) = if let Some(path) = resume {
        resume_projection(path, &mut qc, &config)?
    } else {
        project(&mut qc, &config)?
    };
    mark("projection");
    let p = qc
        .pca
        .as_ref()
        .ok_or_else(|| Error::invalid("missing projection"))?;
    let n = qc.dataset.n_cells();
    let d = p.explained_variance.len();
    let neighbors = neighbors::search(&p.scores, n, d, &config.neighbors)?;
    mark("neighbors");
    let (snn, pruned) = graph::snn_with_diagnostics(
        &neighbors,
        config.prune,
        config.loops,
        config.memory_budget_bytes,
    )?;
    mark("snn");
    let mut clusters = Vec::new();
    let mut obs = CellMetadata::new(n);
    for res in std::iter::once(config.clustering.resolution)
        .chain(config.additional_resolutions.iter().copied())
    {
        let cfg = ClusteringConfig {
            resolution: res,
            ..config.clustering
        };
        let mut probes = if config.stable_clustering && cfg.random_starts > 1 {
            stability::perturb(&qc, &config, &cfg)?
        } else {
            None
        };
        let r = clustering::cluster_with_selection(&snn, &cfg, None, probes.as_mut())?;
        let key = if clusters.is_empty() {
            config.cluster_key().into()
        } else {
            format!("{}_{}", config.cluster_key(), res)
        };
        obs.insert(
            key,
            Column::Categorical(Categorical::new(
                (0..r.cluster_sizes.len()).map(|i| i.to_string()).collect(),
                r.memberships.iter().map(|&x| x as i32).collect(),
                false,
            )?),
        )?;
        clusters.push(r);
    }
    mark("clustering");
    let labels = &clusters[0].memberships;
    let umap = config
        .umap
        .as_ref()
        .map(|u| {
            umap::fit_points(
                &p.scores,
                n,
                d,
                &NeighborConfig {
                    metric: config.umap_metric,
                    ..config.neighbors.clone()
                },
                u,
                Initialization::Spectral,
            )
        })
        .transpose()?;
    mark("umap");
    let tsne = if let Some(t) = &config.tsne {
        let dims = &config.neighbors.dimensions;
        let width = if dims.is_empty() { d } else { dims.len() };
        let points = p
            .scores
            .chunks_exact(d)
            .flat_map(|row| {
                if dims.is_empty() {
                    row.to_vec()
                } else {
                    dims.iter().map(|&i| row[i]).collect()
                }
            })
            .collect::<Vec<_>>();
        Some(tsne::fit(
            &points,
            width,
            t,
            Initialization::Pca {
                scores: &points,
                dimensions: width,
            },
        )?)
    } else {
        None
    };
    mark("tsne");
    let markers = if config.markers && clusters[0].cluster_sizes.len() > 1 {
        let groups = markers::partition_groups(labels, None, config.min_group)?;
        let cfg = markers::MarkerConfig {
            direction: config.marker_direction,
            adjustment: config.marker_adjustment,
            rank_by: config.marker_rank,
            min_detected: config.marker_min_detected,
            min_log2_fold_change: config.marker_min_log2fc,
            top: config.marker_top,
            index_memory_mb: (config.memory_budget_bytes >> 20).max(1),
            ..markers::seurat_markers()
        };
        Some(markers::discover_with_policy(
            &qc.dataset,
            &groups,
            Contrasts::AllVsRest,
            &cfg,
            config.marker_policy,
        )?)
    } else {
        None
    };
    mark("markers");
    let annotations = if config.signatures.is_empty() {
        vec![]
    } else {
        let r = annotation::score(&qc.dataset, labels, &config.signatures, &config.evidence)?;
        let lookup: BTreeMap<_, _> = r.iter().map(|a| (a.cluster, a)).collect();
        let names = labels
            .iter()
            .map(|l| Some(lookup[l].cell_type.clone()))
            .collect::<Vec<_>>();
        obs.insert(
            "cell_type".into(),
            Column::Categorical(Categorical::from_values(&names)?),
        )?;
        obs.insert(
            "annotation_score".into(),
            Column::Numeric(labels.iter().map(|l| lookup[l].score).collect()),
        )?;
        r
    };
    mark("annotation");
    qc.dataset
        .attach_axis_metadata(obs, CellMetadata::new(qc.dataset.n_genes()))?;
    Ok(AnalysisResult {
        config,
        qc,
        filter,
        scaling,
        diagnostics,
        neighbors,
        snn,
        pruned,
        clusters,
        umap,
        tsne,
        markers,
        annotations,
        seconds,
    })
}
