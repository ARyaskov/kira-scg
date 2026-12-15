use std::fs::File;
use std::path::Path;

use serde::Serialize;

use kira_scg::cli::{ContrastMode, FoldChangeMode, MarkersArgs};
use kira_scg::de::{
    Contrasts, EffectConfig, FoldChange, PValueMethod, RankPValueOptions, TestStatus,
};
use kira_scg::input::load_with_options;
use kira_scg::markers::{MarkerConfig, MarkerResults, discover};
use kira_scg::metadata::GroupAssignments;
use kira_scg::normalize::NormalizeConfig;
use kira_scg::output::{prepare_output_files, write_atomic, write_json};
use kira_scg::pipeline::{run_normalization, with_threads};
use kira_scg::types::Dataset;
use kira_scg::{Error, Result};

pub fn run(args: MarkersArgs) -> Result<()> {
    with_threads(args.threads, || run_in_pool(args))
}

fn run_in_pool(args: MarkersArgs) -> Result<()> {
    let mut loaded = load_with_options(&args.input, args.expression.options()?)?;
    loaded.dataset = loaded.dataset.select_feature_type(&args.feature_type)?;
    let metadata_match = args.grouping.metadata_args.import(&mut loaded.dataset)?;
    let keys: Vec<_> = args.grouping.group_by.iter().map(String::as_str).collect();
    let pooled = args.group.len() > 1 || args.reference.len() > 1;
    let mut assignments = loaded.dataset.cell_metadata().group_by(
        &keys,
        if pooled {
            1
        } else {
            args.min_group_size.unwrap_or(1)
        },
    )?;
    let contrasts = resolve_contrasts(&mut assignments, &args)?;
    let inputs: Vec<_> = loaded
        .summary
        .files
        .paths()
        .chain(args.grouping.metadata_args.metadata.as_deref())
        .collect();
    let [table, summary, provenance] = prepare_output_files(
        &args.out,
        ["markers.tsv", "summary.json", "pipeline_step.json"],
        &inputs,
    )?;
    let source_expression = loaded.dataset.expression().clone();
    let normalization = if args.normalize {
        let config = NormalizeConfig {
            scale_factor: args.scale_factor.unwrap_or(10_000.0),
        };
        let summary = run_normalization(&mut loaded.dataset, config, args.threads != Some(1))?;
        loaded.dataset.discard_integer_counts();
        summary
    } else {
        None
    };
    let default_effect = match args.fold_change {
        FoldChangeMode::Scanpy => Some((FoldChange::Scanpy, 1e-9)),
        FoldChangeMode::Seurat => Some((FoldChange::Seurat, 1.0)),
        FoldChangeMode::None => None,
    };
    let config = MarkerConfig {
        method: args.method,
        alternative: args.alternative,
        tie_correction: !args.no_tie_correction,
        continuity_correction: args.continuity_correction,
        p_value: RankPValueOptions {
            method: args.pvalue_method,
            permutations: args.permutations,
            seed: args.seed,
        },
        index_memory_mb: args.index_memory_mb,
        fold_change: default_effect.map(|(convention, pseudocount)| EffectConfig {
            convention,
            pseudocount: args.pseudocount.unwrap_or(pseudocount),
        }),
        adjustment: args.adjust_method,
        direction: args.direction,
        rank_by: args.rank_by,
        min_detected: args.min_pct,
        min_log2_fold_change: args.min_log2fc,
        top: args.top,
    };
    let result = discover(&loaded.dataset, &assignments, contrasts, &config)?;
    let labels: Vec<_> = assignments
        .groups()
        .iter()
        .map(|group| group_label(&group.labels))
        .collect();
    write_table(&table, &loaded.dataset, &result, &labels)?;
    let contrast_summaries = result
        .contrasts
        .iter()
        .map(|contrast| {
            serde_json::json!({
                "group": assignments.groups()[contrast.comparison.group].labels,
                "reference": contrast.comparison.reference.map(|i| &assignments.groups()[i].labels),
                "tested_genes": contrast.n_tests,
                "selected_markers": contrast.markers.len(),
            })
        })
        .collect::<Vec<_>>();
    write_json(
        &summary,
        &serde_json::json!({
            "n_cells": loaded.dataset.n_cells(),
            "n_genes": loaded.dataset.n_genes(),
            "unassigned_cells": assignments.iter().filter(Option::is_none).count(),
            "groups": assignments.groups(),
            "contrasts": contrast_summaries,
            "metadata_match": metadata_match,
        }),
    )?;
    write_json(
        &provenance,
        &serde_json::json!({
            "stage": "markers",
            "tool_version": env!("CARGO_PKG_VERSION"),
            "input": loaded.summary,
            "group_by": keys,
            "selected_groups": args.group,
            "reference_groups": args.reference,
            "feature_type": args.feature_type,
            "external_metadata": args.grouping.metadata_args.metadata,
            "source_expression": source_expression,
            "expression": loaded.dataset.expression(),
            "normalization": normalization,
            "config": config,
            "threads_requested": args.threads,
            "testing_family": "Defined p-values across all tested genes within each contrast",
            "interpretation": "Exploratory cell-level marker discovery",
        }),
    )
}

pub(super) fn group_label(labels: &[String]) -> String {
    match labels {
        [label] => label.clone(),
        _ => serde_json::to_string(labels).expect("strings serialize as JSON"),
    }
}

fn resolve_contrasts(groups: &mut GroupAssignments, args: &MarkersArgs) -> Result<Contrasts> {
    let lookup = |selector: &str| -> Result<usize> {
        let keys = if args.grouping.group_by.len() == 1 {
            vec![selector.to_owned()]
        } else {
            serde_json::from_str::<Vec<String>>(selector).map_err(|_| {
                Error::invalid("select a multi-column group with a JSON array of labels")
            })?
        };
        groups
            .groups()
            .iter()
            .position(|group| group.labels == keys)
            .ok_or_else(|| Error::invalid(format!("unknown group {selector}")))
    };
    if args.group.len() > 1 || args.reference.len() > 1 {
        if matches!(args.contrast, Some(ContrastMode::OneVsRest)) && !args.reference.is_empty() {
            return Err(Error::invalid("one-vs-rest cannot select reference groups"));
        }
        if matches!(args.contrast, Some(ContrastMode::Pairwise)) && args.reference.is_empty() {
            return Err(Error::invalid("pairwise requires reference groups"));
        }
        let select =
            |values: &[String]| values.iter().map(|s| lookup(s)).collect::<Result<Vec<_>>>();
        let left = select(&args.group)?;
        let right = select(&args.reference)?;
        *groups = groups.pooled(&left, &right, args.min_group_size.unwrap_or(1))?;
        return Ok(Contrasts::Pairwise {
            group: 0,
            reference: 1,
        });
    }
    let group = args.group.first().map(|s| lookup(s)).transpose()?;
    let reference = args.reference.first().map(|s| lookup(s)).transpose()?;
    match (args.contrast, group, reference) {
        (Some(ContrastMode::OneVsRest), _, Some(_)) => Err(Error::invalid(
            "one-vs-rest cannot select a reference group",
        )),
        (_, Some(group), Some(reference)) => Ok(Contrasts::Pairwise { group, reference }),
        (Some(ContrastMode::Pairwise), _, _) => {
            Err(Error::invalid("pairwise requires --group and --reference"))
        }
        (_, Some(group), None) => Ok(Contrasts::OneVsRest { group }),
        (_, None, None) => Ok(Contrasts::AllVsRest),
        _ => Err(Error::invalid("a reference requires a group")),
    }
}

const HEADER: &[&str] = &[
    "gene_id",
    "gene_name",
    "group",
    "reference",
    "n_group",
    "n_reference",
    "mean_group",
    "mean_reference",
    "log2_fold_change",
    "pct_group",
    "pct_reference",
    "statistic",
    "u_statistic",
    "z_score",
    "auroc",
    "p_value",
    "p_adjusted",
    "neg_log10_p",
    "neg_log10_p_adjusted",
    "pvalue_method",
    "rank",
    "status",
];

#[derive(Serialize)]
struct Row<'a> {
    gene_id: &'a str,
    gene_name: &'a str,
    group: &'a str,
    reference: &'a str,
    n_group: usize,
    n_reference: usize,
    mean_group: f64,
    mean_reference: f64,
    log2_fold_change: Option<f64>,
    pct_group: f64,
    pct_reference: f64,
    statistic: Option<f64>,
    u_statistic: Option<f64>,
    z_score: Option<f64>,
    auroc: Option<f64>,
    p_value: Option<f64>,
    p_adjusted: Option<f64>,
    neg_log10_p: Option<f64>,
    neg_log10_p_adjusted: Option<f64>,
    pvalue_method: Option<PValueMethod>,
    rank: usize,
    status: TestStatus,
}

fn write_table(
    path: &Path,
    dataset: &Dataset,
    result: &MarkerResults,
    labels: &[String],
) -> Result<()> {
    write_atomic(path, |temporary| {
        let data = File::create(temporary).map_err(|error| Error::io(path, error))?;
        let mut writer = csv::WriterBuilder::new()
            .delimiter(b'\t')
            .has_headers(false)
            .from_writer(data);
        let write_error =
            |error| Error::invalid(format!("could not write {}: {error}", path.display()));
        writer
            .write_record(HEADER.iter().copied())
            .map_err(write_error)?;
        for contrast in &result.contrasts {
            let group = &labels[contrast.comparison.group];
            let reference = contrast
                .comparison
                .reference
                .map_or("rest", |index| labels[index].as_str());
            for (index, marker) in contrast.markers.iter().enumerate() {
                let gene = &dataset.genes()[marker.gene];
                let effect = marker.effect;
                writer
                    .serialize(Row {
                        gene_id: &gene.id,
                        gene_name: &gene.name,
                        group,
                        reference,
                        n_group: effect.group.size,
                        n_reference: effect.reference.size,
                        mean_group: effect.group.mean,
                        mean_reference: effect.reference.mean,
                        log2_fold_change: effect.log2_fold_change,
                        pct_group: effect.group.detected_fraction,
                        pct_reference: effect.reference.detected_fraction,
                        statistic: marker.statistic,
                        u_statistic: marker.u,
                        z_score: marker.z_score,
                        auroc: marker.auroc,
                        p_value: marker.p_value,
                        p_adjusted: marker.p_adjusted,
                        neg_log10_p: marker.log_p_value.map(negative_log10),
                        neg_log10_p_adjusted: marker.log_p_adjusted.map(negative_log10),
                        pvalue_method: marker.p_value_method,
                        rank: index + 1,
                        status: marker.status,
                    })
                    .map_err(write_error)?;
            }
        }
        writer.flush().map_err(|error| Error::io(path, error))?;
        writer
            .get_ref()
            .sync_all()
            .map_err(|error| Error::io(path, error))
    })
}

fn negative_log10(log_probability: f64) -> f64 {
    -log_probability / std::f64::consts::LN_10
}
