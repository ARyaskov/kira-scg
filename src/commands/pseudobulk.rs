use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::Instant;

use kira_scg::cli::{CountFormat, PseudobulkArgs};
use kira_scg::export::export_pseudobulk_h5ad;
use kira_scg::input::load_with_options;
use kira_scg::output::{prepare_output_paths, write_atomic, write_json};
use kira_scg::pipeline::log_step;
use kira_scg::pseudobulk::{Pseudobulk, PseudobulkConfig, aggregate};
use kira_scg::types::Gene;
use kira_scg::{Error, Result};

pub fn run(args: PseudobulkArgs) -> Result<()> {
    let h5ad = args.out.join("pseudobulk.h5ad");
    if args.export_h5ad && !cfg!(feature = "hdf5-io") {
        return Err(Error::FeatureDisabled {
            feature: "hdf5-io",
            path: h5ad,
        });
    }
    let mut loaded = load_with_options(&args.input, args.expression.options()?)?;
    loaded.dataset = loaded.dataset.select_feature_type(&args.feature_type)?;
    let metadata_match = args.grouping.metadata_args.import(&mut loaded.dataset)?;
    let sample_column = if args.sample_key.is_empty() {
        args.sample_column
    } else {
        loaded
            .dataset
            .compose_sample_key(&args.sample_key, "kira_sample_key")?;
        "kira_sample_key".to_owned()
    };
    let keys: Vec<_> = args.grouping.group_by.iter().map(String::as_str).collect();
    let groups = loaded.dataset.cell_metadata().group_by(&keys, 1)?;
    let config = PseudobulkConfig {
        min_cells: args.min_cells,
        sample_column,
        donor_column: args.donor_column,
        condition_column: args.condition_column,
        batch_column: args.batch_column,
        allow_mixed_samples: args.allow_mixed_samples,
    };
    let started = Instant::now();
    let result = aggregate(&loaded.dataset, &groups, &config)?;
    log_step("pseudobulk-aggregate", started, "");
    let matrix_market = args.out.join("counts.mtx");
    let tsv = args.out.join("counts.tsv");
    let design = args.out.join("design.tsv");
    let samples = args.out.join("samples.tsv");
    let genes = args.out.join("genes.tsv");
    let summary = args.out.join("summary.json");
    let provenance = args.out.join("pipeline_step.json");
    let write_mtx = matches!(args.format, CountFormat::MatrixMarket | CountFormat::Both);
    let write_count_tsv = matches!(args.format, CountFormat::Tsv | CountFormat::Both);
    let mut outputs = vec![
        samples.clone(),
        design.clone(),
        genes.clone(),
        summary.clone(),
        provenance.clone(),
    ];
    if write_mtx {
        outputs.push(matrix_market.clone());
    }
    if write_count_tsv {
        outputs.push(tsv.clone());
    }
    if args.export_h5ad {
        outputs.push(h5ad.clone());
    }
    let inputs: Vec<_> = loaded
        .summary
        .files
        .paths()
        .chain(args.grouping.metadata_args.metadata.as_deref())
        .collect();
    prepare_output_paths(&args.out, &outputs, &inputs)?;
    let features = loaded.dataset.genes();
    if write_mtx {
        write_matrix_market(&matrix_market, &result)?;
    }
    if write_count_tsv {
        write_counts_tsv(&tsv, &result, features)?;
    }
    if args.export_h5ad {
        export_pseudobulk_h5ad(&h5ad, features, &result)?;
    }
    let replicates = result.replicates();
    for stratum in &replicates {
        if stratum.distinct_units < 2 || stratum.pooled_columns > 0 {
            eprintln!(
                "Warning: insufficient independent units or pooled observations: {stratum:?}"
            );
        }
    }
    write_samples(&samples, &keys, &result)?;
    write_tsv(&design, |writer| {
        writer.write_record(
            [
                "pseudobulk_id",
                "sample_id",
                "donor_id",
                "condition",
                "batch",
                "mixed_or_missing_batch",
                "n_cells",
                "library_size",
                "pooled",
            ]
            .into_iter()
            .map(str::to_owned)
            .chain(keys.iter().map(|k| format!("group_{k}"))),
        )?;
        for s in &result.samples {
            let pooled = s.sample_ids.len() != 1;
            let single = if pooled {
                String::new()
            } else {
                s.sample_ids[0].clone()
            };
            writer.write_record(
                [
                    s.id.clone(),
                    single,
                    s.donor.clone().unwrap_or_default(),
                    s.condition.clone().unwrap_or_default(),
                    s.batch.clone().unwrap_or_default(),
                    s.mixed_or_missing_batch.to_string(),
                    s.n_cells.to_string(),
                    s.library_size.to_string(),
                    pooled.to_string(),
                ]
                .into_iter()
                .chain(s.labels.iter().cloned()),
            )?;
        }
        Ok(())
    })?;
    write_genes(&genes, features)?;
    write_json(
        &summary,
        &serde_json::json!({
            "n_genes": result.n_genes,
            "n_samples": result.samples.len(),
            "replicates": replicates,
            "nnz": result.nnz(),
            "unassigned_cells": result.unassigned_cells,
            "excluded_small_groups": result.excluded_small_groups,
            "mixed_sample_groups": result.samples.iter().filter(|sample| sample.sample_ids.len() > 1).map(|sample| &sample.id).collect::<Vec<_>>(),
            "samples": result.samples,
            "metadata_match": metadata_match,
        }),
    )?;
    write_json(
        &provenance,
        &serde_json::json!({
            "stage": "pseudobulk",
            "feature_type": args.feature_type,
            "tool_version": env!("CARGO_PKG_VERSION"),
            "input": loaded.summary,
            "group_by": keys,
            "sample_key": args.sample_key,
            "external_metadata": args.grouping.metadata_args.metadata,
            "expression": loaded.dataset.expression(),
            "config": config,
            "aggregation": args.aggregation,
        }),
    )
}

fn write_matrix_market(path: &Path, result: &Pseudobulk) -> Result<()> {
    write_atomic(path, |temporary| {
        let file = File::create(temporary).map_err(|error| Error::io(path, error))?;
        let mut writer = BufWriter::new(file);
        let write = |writer: &mut BufWriter<File>| -> std::io::Result<()> {
            writeln!(writer, "%%MatrixMarket matrix coordinate integer general")?;
            writeln!(
                writer,
                "{} {} {}",
                result.n_genes,
                result.samples.len(),
                result.nnz()
            )?;
            for (column, sample) in result.samples.iter().enumerate() {
                for &(gene, count) in &sample.counts {
                    writeln!(writer, "{} {} {count}", gene + 1, column + 1)?;
                }
            }
            writer.flush()?;
            writer.get_ref().sync_all()
        };
        write(&mut writer).map_err(|error| Error::io(path, error))
    })
}

fn write_counts_tsv(path: &Path, result: &Pseudobulk, genes: &[Gene]) -> Result<()> {
    write_tsv(path, |writer| {
        writer.write_record(
            std::iter::once("gene_id")
                .chain(result.samples.iter().map(|sample| sample.id.as_str())),
        )?;
        let mut positions: Vec<_> = result
            .samples
            .iter()
            .map(|sample| sample.counts.iter().peekable())
            .collect();
        let mut record = csv::StringRecord::new();
        for (gene, feature) in genes.iter().enumerate() {
            record.clear();
            record.push_field(&feature.id);
            for position in &mut positions {
                let count = if position.peek().is_some_and(|entry| entry.0 == gene) {
                    position.next().expect("present after peek").1
                } else {
                    0
                };
                record.push_field(&count.to_string());
            }
            writer.write_record(&record)?;
        }
        Ok(())
    })
}

fn write_samples(path: &Path, keys: &[&str], result: &Pseudobulk) -> Result<()> {
    write_tsv(path, |writer| {
        let fixed = [
            "pseudobulk_id",
            "n_cells",
            "library_size",
            "sample_ids",
            "donor",
            "condition",
        ];
        let columns: Vec<_> = keys.iter().map(|key| format!("group_{key}")).collect();
        writer.write_record(fixed.into_iter().chain(columns.iter().map(String::as_str)))?;
        for sample in &result.samples {
            let row = [
                sample.id.clone(),
                sample.n_cells.to_string(),
                sample.library_size.to_string(),
                serde_json::to_string(&sample.sample_ids).expect("strings serialize as JSON"),
                sample.donor.clone().unwrap_or_default(),
                sample.condition.clone().unwrap_or_default(),
            ];
            writer.write_record(row.iter().chain(&sample.labels))?;
        }
        Ok(())
    })
}

fn write_genes(path: &Path, genes: &[Gene]) -> Result<()> {
    write_tsv(path, |writer| {
        writer.write_record(["gene_id", "gene_name", "feature_type"])?;
        for gene in genes {
            writer.write_record([gene.id.as_ref(), gene.name.as_ref(), gene.feature_type()])?;
        }
        Ok(())
    })
}

fn write_tsv(
    path: &Path,
    write: impl FnOnce(&mut csv::Writer<File>) -> csv::Result<()>,
) -> Result<()> {
    write_atomic(path, |temporary| {
        let file = File::create(temporary).map_err(|error| Error::io(path, error))?;
        let mut writer = csv::WriterBuilder::new().delimiter(b'\t').from_writer(file);
        write(&mut writer).map_err(|error| {
            Error::invalid(format!("could not write {}: {error}", path.display()))
        })?;
        writer.flush().map_err(|error| Error::io(path, error))?;
        writer
            .get_ref()
            .sync_all()
            .map_err(|error| Error::io(path, error))
    })
}
