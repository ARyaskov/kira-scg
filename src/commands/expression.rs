use std::{
    fs::{self, File},
    path::Path,
};

use kira_scg::{
    Error, Result, analysis, annotation,
    cli::AnalyzeArgs,
    normalize::NormalizeConfig,
    output::{write_atomic, write_json},
    pipeline::{self, with_threads},
    types::Dataset,
};
use serde_json::json;

use crate::analyze_command;

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Stage {
    Scale,
    Pca,
    Annotate,
    #[cfg(feature = "plots")]
    Plot,
    Validate,
}

pub fn run(args: AnalyzeArgs, stage: Stage) -> Result<()> {
    check_args(&args, stage)?;
    let config = analyze_command::configuration(&args)?;
    if args.out.try_exists().map_err(|e| Error::io(&args.out, e))? {
        return Err(Error::invalid("choose a new output directory"));
    }
    if let Some(parent) = args.out.parent().filter(|p| !p.as_os_str().is_empty()) {
        fs::create_dir_all(parent).map_err(|e| Error::io(parent, e))?;
    }
    if is_readback_stage(stage)
        && !args
            .input
            .extension()
            .and_then(|x| x.to_str())
            .is_some_and(|x| x.eq_ignore_ascii_case("h5ad"))
    {
        return Err(Error::invalid(
            "this command requires an annotated H5AD input",
        ));
    }
    let data = analyze_command::load_dataset(&args)?;
    with_threads(config.threads, || {
        write_atomic(&args.out, |dir| {
            fs::create_dir(dir).map_err(|e| Error::io(dir, e))?;
            match stage {
                Stage::Scale | Stage::Pca => projection(dir, data, &config, &args, stage),
                Stage::Annotate => annotate(
                    dir,
                    data,
                    &config,
                    args.cluster_key.as_deref().unwrap_or("cluster"),
                ),
                #[cfg(feature = "plots")]
                Stage::Plot => plot(dir, data, &config, &args),
                Stage::Validate => validate(dir, &data, &config, &args),
            }
        })
    })
}

fn is_readback_stage(stage: Stage) -> bool {
    match stage {
        Stage::Validate => true,
        #[cfg(feature = "plots")]
        Stage::Plot => true,
        _ => false,
    }
}

fn check_args(args: &AnalyzeArgs, stage: Stage) -> Result<()> {
    let projection = matches!(stage, Stage::Scale | Stage::Pca);
    #[cfg(feature = "plots")]
    if args.plots.is_some() && !matches!(stage, Stage::Plot) {
        return Err(Error::invalid(
            "--plots applies to the plot or analyze command",
        ));
    }
    if args.dims.is_some()
        || args.neighbors.is_some()
        || args.neighbor_method.is_some()
        || args.metric.is_some() && !is_readback_stage(stage)
        || args.snn_prune.is_some()
        || args.cluster_method.is_some()
        || args.resolution.is_some()
        || args.random_starts.is_some()
        || args.stable_clustering
        || args.umap_neighbors.is_some()
        || args.umap_min_dist.is_some()
        || args.umap_metric.is_some()
        || args.no_umap
        || args.tsne
        || args.no_markers
        || args.marker_direction.is_some()
        || args.marker_adjust_method.is_some()
        || args.no_tables
    {
        return Err(Error::invalid(
            "graph construction, embedding, markers and analysis output options apply to analyze or geometry commands",
        ));
    }
    if stage != Stage::Pca
        && (args.checkpoint || args.resume.is_some() || args.pca_components.is_some())
    {
        return Err(Error::invalid(
            "checkpoint and component options require the pca command",
        ));
    }
    if !projection
        && (args.features_first
            || args.initial_min_cells.is_some()
            || args.initial_min_genes.is_some()
            || args.min_genes_exclusive.is_some()
            || args.max_genes_exclusive.is_some()
            || args.max_mt_exclusive.is_some()
            || args.hvg_top.is_some()
            || args.scale_max.is_some()
            || !args.regress.is_empty())
    {
        return Err(Error::invalid(
            "filtering, HVG selection and scaling options require scale or pca",
        ));
    }
    if args.scale_factor.is_some() && is_readback_stage(stage) {
        return Err(Error::invalid(
            "readback does not renormalize persisted expression",
        ));
    }
    if args.signatures.is_some() && stage != Stage::Annotate {
        return Err(Error::invalid(
            "--signatures applies to annotate or analyze",
        ));
    }
    if args.cluster_key.is_some() && (projection || stage == Stage::Validate) {
        return Err(Error::invalid("--cluster-key applies to annotate or plot"));
    }
    if is_readback_stage(stage) && args.metadata.is_some() && stage == Stage::Validate {
        return Err(Error::invalid(
            "validate checks persisted arrays without importing new metadata",
        ));
    }
    Ok(())
}

fn projection(
    dir: &Path,
    data: Dataset,
    config: &analysis::Config,
    args: &AnalyzeArgs,
    stage: Stage,
) -> Result<()> {
    let (mut qc, report) = analysis::preprocess(data, config)?;
    let (params, diagnostics) = if stage == Stage::Scale {
        analysis::scale_parameters(&qc, config)?
    } else if let Some(path) = &args.resume {
        analysis::resume_projection(path, &mut qc, config)?
    } else {
        analysis::project(&mut qc, config)?
    };
    write_json(&dir.join("config.json"), config)?;
    write_json(&dir.join("qc.json"), &report)?;
    write_json(&dir.join("diagnostics.json"), &diagnostics)?;
    tsv(&dir.join("scaling.tsv"), |w| {
        w.write_record([
            "gene_id",
            "gene_symbol",
            "mean",
            "sample_variance",
            "standard_deviation",
            "offset",
            "multiplier",
            "implicit_zero",
        ])?;
        for p in &params {
            let g = &qc.dataset.genes()[p.gene];
            w.serialize((
                g.id.as_ref(),
                g.name.as_ref(),
                p.mean,
                p.sample_variance,
                p.standard_deviation,
                p.offset,
                p.multiplier,
                p.implicit_zero,
            ))?;
        }
        Ok(())
    })?;
    if let Some(pca) = qc.pca.as_ref() {
        let k = pca.explained_variance.len();
        tsv(&dir.join("embeddings.tsv"), |w| {
            w.write_record(
                std::iter::once("id".to_string()).chain((1..=k).map(|i| format!("PC{i}"))),
            )?;
            for (cell, row) in qc.dataset.cells().iter().zip(pca.scores.chunks_exact(k)) {
                w.write_record(
                    std::iter::once(cell.id.to_string()).chain(row.iter().map(f32::to_string)),
                )?;
            }
            Ok(())
        })?;
        tsv(&dir.join("loadings.tsv"), |w| {
            w.write_record(
                std::iter::once("id".to_string()).chain((1..=k).map(|i| format!("PC{i}"))),
            )?;
            for (idx, &g) in pca.genes.iter().enumerate() {
                w.write_record(
                    std::iter::once(qc.dataset.genes()[g].id.to_string()).chain(
                        (0..k).map(|i| pca.components[i * pca.genes.len() + idx].to_string()),
                    ),
                )?;
            }
            Ok(())
        })?;
        tsv(&dir.join("variance.tsv"), |w| {
            w.write_record([
                "component",
                "variance",
                "variance_ratio",
                "standard_deviation",
            ])?;
            for (i, (&v, &r)) in pca
                .explained_variance
                .iter()
                .zip(&pca.explained_variance_ratio)
                .enumerate()
            {
                w.serialize((i + 1, v, r, v.sqrt()))?;
            }
            Ok(())
        })?;
        if config.checkpoint {
            analysis::checkpoint::save(
                &dir.join("projection.bin"),
                &qc,
                config,
                &params,
                &diagnostics,
            )?;
        }
        #[cfg(feature = "hdf5-io")]
        if config.export_h5ad {
            kira_scg::export::h5ad::export_projection(
                &dir.join("projection.h5ad"),
                &qc,
                config,
                kira_scg::metadata::ConflictPolicy::Rename,
            )?;
        }
    }
    Ok(())
}

fn membership(data: &Dataset, key: &str) -> Result<(Vec<u32>, Vec<String>)> {
    let groups = data.cell_metadata().group_by(&[key], 1)?;
    let labels = groups
        .iter()
        .map(|id| {
            id.and_then(|i| u32::try_from(i).ok())
                .ok_or_else(|| Error::invalid(format!("missing cluster key {key:?} values")))
        })
        .collect::<Result<Vec<_>>>()?;
    let names = groups
        .groups()
        .iter()
        .map(|g| g.labels[0].clone())
        .collect();
    Ok((labels, names))
}

fn annotate(dir: &Path, mut data: Dataset, config: &analysis::Config, key: &str) -> Result<()> {
    if data.expression().scale.is_raw() {
        pipeline::run_normalization(
            &mut data,
            NormalizeConfig {
                scale_factor: config.scale_factor,
            },
            config.threads.is_some_and(|n| n > 1),
        )?;
    }
    let (labels, names) = membership(&data, key)?;
    let annotations = annotation::score(&data, &labels, &config.signatures, &config.evidence)?;
    let by_cluster: std::collections::BTreeMap<_, _> =
        annotations.iter().map(|row| (row.cluster, row)).collect();
    write_json(
        &dir.join("annotations.json"),
        &json!({"cluster_key":key,"cluster_labels":names,"annotations":annotations}),
    )?;
    tsv(&dir.join("annotations.tsv"), |w| {
        w.write_record([
            "barcode",
            "cluster",
            "cell_type",
            "annotation_status",
            "score",
            "margin",
        ])?;
        for (cell, &cluster) in data.cells().iter().zip(&labels) {
            let row = by_cluster[&cluster];
            w.serialize((
                cell.id.as_ref(),
                &names[cluster as usize],
                &row.cell_type,
                row.status,
                row.score,
                row.margin,
            ))?;
        }
        Ok(())
    })
}

#[cfg(feature = "hdf5-io")]
fn readback(
    data: &Dataset,
    config: &analysis::Config,
    args: &AnalyzeArgs,
) -> Result<kira_scg::export::h5ad::readback::AnalysisArrays> {
    use kira_scg::export::h5ad::readback::{ReadOptions, read_analysis};
    read_analysis(
        &args.input,
        data,
        &ReadOptions {
            metric: args.metric,
            memory_budget_bytes: config.memory_budget_bytes,
        },
    )
}

#[cfg(feature = "hdf5-io")]
fn validate(
    dir: &Path,
    data: &Dataset,
    config: &analysis::Config,
    args: &AnalyzeArgs,
) -> Result<()> {
    let arrays = readback(data, config, args)?;
    let dense = |array: Option<&kira_scg::export::h5ad::readback::DenseArray>| {
        array.map(|matrix| [matrix.n_rows, matrix.n_columns])
    };
    write_json(
        &dir.join("validation.json"),
        &json!({
            "status":"passed","scope":"H5AD decoding, analysis array validity and axis alignment",
            "cells":data.n_cells(),"genes":data.n_genes(),"nonzeros":data.nnz(),"expression":data.expression(),
            "pca":dense(arrays.pca.as_ref()),"loadings":dense(arrays.loadings.as_ref()),
            "umap":dense(arrays.umap.as_ref()),"tsne":dense(arrays.tsne.as_ref()),
            "neighbors_per_cell":arrays.neighbors.as_ref().map(|g|g.k()),
            "snn_edges":arrays.snn.as_ref().map(|g|g.indices().len()),
            "connectivity_edges":arrays.connectivities.as_ref().map(|g|g.indices().len()),
        }),
    )
}

#[cfg(not(feature = "hdf5-io"))]
fn validate(_: &Path, _: &Dataset, _: &analysis::Config, args: &AnalyzeArgs) -> Result<()> {
    Err(Error::FeatureDisabled {
        feature: "hdf5-io",
        path: args.input.clone(),
    })
}

#[cfg(all(feature = "plots", not(feature = "hdf5-io")))]
fn plot(_: &Path, _: Dataset, _: &analysis::Config, args: &AnalyzeArgs) -> Result<()> {
    Err(Error::FeatureDisabled {
        feature: "hdf5-io",
        path: args.input.clone(),
    })
}

fn tsv(path: &Path, fill: impl FnOnce(&mut csv::Writer<File>) -> csv::Result<()>) -> Result<()> {
    let file = File::create(path).map_err(|e| Error::io(path, e))?;
    let mut w = csv::WriterBuilder::new().delimiter(b'\t').from_writer(file);
    fill(&mut w).map_err(|e| Error::invalid(format!("{}: {e}", path.display())))?;
    w.flush().map_err(|e| Error::io(path, e))
}

#[cfg(all(feature = "plots", feature = "hdf5-io"))]
fn plot(dir: &Path, data: Dataset, config: &analysis::Config, args: &AnalyzeArgs) -> Result<()> {
    use kira_scg::{
        filter::FilterOrder,
        hvg::HVGResult,
        pca::PCAResult,
        pipeline::{QcCounts, QcRemoved, QcResult, QcSummary, QcThresholds, RemovalReasons},
        qc::{CellQC, compute_gene_qc},
        visualization,
    };
    let arrays = readback(&data, config, args)?;
    let cell_meta = data.cell_metadata();
    let persisted = |name| {
        numeric_column(cell_meta, name)
            .ok_or_else(|| Error::invalid(format!("plot requires persisted obs/{name}")))
    };
    let counts = persisted("n_counts")?;
    let detected = persisted("n_genes")?;
    let mt = persisted("pct_mt")?;
    if counts.iter().any(|x| !x.is_finite() || *x < 0.0)
        || detected
            .iter()
            .any(|x| !x.is_finite() || *x < 0.0 || *x > u32::MAX as f64 || x.fract() != 0.0)
        || mt.iter().any(|x| !x.is_nan() && !(0.0..=1.0).contains(x))
    {
        return Err(Error::invalid("persisted H5AD QC values are invalid"));
    }
    let key = args.cluster_key.as_deref().or_else(|| {
        ["louvain", "leiden", "cluster"]
            .into_iter()
            .find(|name| cell_meta.column(name).is_some())
    });
    let (labels, _) = key
        .map(|name| membership(&data, name))
        .transpose()?
        .unwrap_or_default();
    let feature_meta = data.feature_metadata();
    let hvg = (|| {
        let means = numeric_column(feature_meta, "means")?
            .into_iter()
            .map(|x| x as f32)
            .collect();
        let variances = numeric_column(feature_meta, "variances")?
            .into_iter()
            .map(|x| x as f32)
            .collect();
        let highly_variable_rank = numeric_column(feature_meta, "highly_variable_rank")?
            .into_iter()
            .map(|x| if x.is_finite() { x as i32 } else { -1 })
            .collect();
        let highly_variable = (0..data.n_genes())
            .map(|i| feature_meta.binary_flag("highly_variable", i))
            .collect::<Option<Vec<_>>>()?;
        Some(HVGResult {
            means,
            variances,
            highly_variable,
            highly_variable_rank,
            dispersions: Vec::new(),
            zscores: None,
            residuals: None,
            variances_norm: None,
            highly_variable_nbatches: None,
            batch_rank: None,
        })
    })();
    let n_genes = data.n_genes();
    let dimensions = || QcCounts {
        n_cells: data.n_cells(),
        n_genes,
        nnz: data.nnz(),
    };
    let summary = QcSummary {
        stage: "readback".into(),
        input_dir: None,
        tool_version: env!("CARGO_PKG_VERSION"),
        threads: config.threads.unwrap_or(1),
        thresholds: QcThresholds {
            min_genes_per_cell: 0,
            max_pct_mt: 1.0,
            min_cells_per_gene: 0,
        },
        filter_order: FilterOrder::Simultaneous,
        excluded_non_rna_features: 0,
        mitochondrial_annotation: "persisted".into(),
        advanced: None,
        batch_key: None,
        input_expression: Some(data.expression().clone()),
        removal_reasons: RemovalReasons {
            cells_below_min_genes: 0,
            cells_above_max_mito_fraction: 0,
            genes_below_min_cells: 0,
        },
        before: dimensions(),
        after: dimensions(),
        removed: QcRemoved { cells: 0, genes: 0 },
        normalization: None,
        hvg: None,
        pca: None,
        export: None,
        cell_qc_tsv: None,
        metadata_match: None,
    };
    let mut qc = QcResult {
        gene_qc: compute_gene_qc(data.matrix())?,
        dataset: data,
        counts: None,
        cell_qc: CellQC {
            n_counts: counts,
            n_genes: detected.into_iter().map(|x| x as u32).collect(),
            pct_mt: mt.into_iter().map(|x| x as f32).collect(),
        },
        pre_filter_cell_qc: None,
        hvg,
        pca: None,
        summary,
    };
    if let (Some(pca), Some(loadings), Some(variance), Some(variance_ratio)) = (
        arrays.pca,
        arrays.loadings,
        arrays.variance,
        arrays.variance_ratio,
    ) {
        let cols = pca.n_columns;
        let components = (0..cols)
            .flat_map(|i| loadings.values.chunks_exact(cols).map(move |gene| gene[i]))
            .collect();
        qc.pca = Some(PCAResult {
            scores: pca.values,
            components,
            genes: (0..n_genes).collect(),
            explained_variance: variance,
            explained_variance_ratio: variance_ratio,
        });
    }
    let umap = arrays
        .umap
        .as_ref()
        .map(|x| (x.values.as_slice(), x.n_columns));
    let tsne = arrays
        .tsne
        .as_ref()
        .map(|x| (x.values.as_slice(), x.n_columns));
    let default = visualization::PlotConfig::default();
    visualization::render(
        dir,
        &qc,
        &labels,
        umap,
        tsne,
        None,
        config.plots.as_ref().unwrap_or(&default),
    )
}

#[cfg(all(feature = "plots", feature = "hdf5-io"))]
fn numeric_column(meta: &kira_scg::metadata::CellMetadata, name: &str) -> Option<Vec<f64>> {
    use kira_scg::metadata::Column;
    match meta.column(name)? {
        Column::Numeric(v) => Some(v.clone()),
        Column::Integer(v) => Some(v.iter().map(|&x| x as f64).collect()),
        Column::Unsigned(v) => Some(v.iter().map(|&x| x as f64).collect()),
        _ => None,
    }
}
