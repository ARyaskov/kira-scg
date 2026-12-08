use std::fs::File;
use std::io::{BufWriter, Write};
use std::time::Instant;

use clap::Parser;

use kira_scg::cli::{Cli, Command, HvgModeCli};
use kira_scg::error::{Error, Result};
use kira_scg::export::export_h5ad;
use kira_scg::filter::FilterConfig;
use kira_scg::hvg::HVGMode;
use kira_scg::input::{SummaryFiles, load_with_options};
use kira_scg::normalize::NormalizeConfig;
use kira_scg::output::{check_distinct_outputs, check_input_output, write_atomic};
use kira_scg::pca::PCAConfig;
use kira_scg::pipeline::{
    ExportSummary, HvgConfig, MitoAnnotation, PipelinePlan, log_step, run, validate_threads,
};

fn main() -> Result<()> {
    let cli = Cli::parse();

    match cli.command {
        Command::Load {
            input,
            expression,
            out,
            threads,
        } => {
            validate_threads(threads)?;
            let result = load_with_options(&input, expression.options()?)?;
            validate_outputs(&result.summary.files, &out)?;
            write_summary(&out, &result.summary)?;
        }
        Command::Qc {
            input,
            expression,
            out,
            export_h5ad: export_h5ad_path,
            cell_qc_tsv,
            min_genes,
            min_cells,
            max_mt,
            filter_order,
            metadata_args,
            mito_genes,
            normalize,
            scale_factor,
            hvg_mode,
            no_hvg,
            hvg_top,
            hvg_bins,
            pca,
            pca_components,
            pca_oversample,
            pca_power_iters,
            threads,
        } => {
            if !cfg!(feature = "hdf5-io")
                && let Some(path) = &export_h5ad_path
            {
                return Err(Error::FeatureDisabled {
                    feature: "hdf5-io",
                    path: path.clone(),
                });
            }
            let outputs: Vec<_> = [
                Some(out.as_path()),
                export_h5ad_path.as_deref(),
                cell_qc_tsv.as_deref(),
            ]
            .into_iter()
            .flatten()
            .collect();
            for (index, &path) in outputs.iter().enumerate() {
                for &previous in &outputs[..index] {
                    check_distinct_outputs(previous, path)?;
                }
                for annotation in [&mito_genes, &metadata_args.metadata].into_iter().flatten() {
                    check_input_output(annotation, path)?;
                }
            }
            let hvg_mode =
                hvg_mode.or_else(|| (normalize && !no_hvg).then_some(HvgModeCli::LegacyDispersion));
            let plan = PipelinePlan {
                qc: FilterConfig {
                    min_genes_per_cell: min_genes,
                    max_pct_mt: max_mt,
                    min_cells_per_gene: min_cells,
                },
                filter_order,
                mito_genes: mito_genes
                    .as_deref()
                    .map(MitoAnnotation::from_file)
                    .transpose()?,
                threads,
                normalization: normalize.then_some(NormalizeConfig { scale_factor }),
                retain_counts: export_h5ad_path.is_some(),
                report_cell_qc: cell_qc_tsv.is_some(),
                hvg: hvg_mode.map(|mode| HvgConfig {
                    mode: match mode {
                        HvgModeCli::LegacyDispersion => HVGMode::LegacyDispersion,
                        HvgModeCli::ScanpySeurat => HVGMode::ScanpySeurat,
                        HvgModeCli::Kira => HVGMode::Kira,
                    },
                    top_n: hvg_top,
                    bins: hvg_bins,
                }),
                pca: pca.then_some(PCAConfig {
                    components: pca_components,
                    oversample: pca_oversample,
                    power_iters: pca_power_iters,
                }),
            };
            plan.validate()?;

            let t_load = Instant::now();
            let mut loaded = load_with_options(&input, expression.options()?)?;
            for path in outputs {
                validate_outputs(&loaded.summary.files, path)?;
            }
            log_step(
                "load",
                t_load,
                &format!(
                    "n_cells={} n_genes={} nnz={}",
                    loaded.dataset.n_cells(),
                    loaded.dataset.n_genes(),
                    loaded.dataset.nnz()
                ),
            );
            let metadata_match = metadata_args.import(&mut loaded.dataset)?;
            let mut result = run(loaded.dataset, &plan)?;
            result.summary.metadata_match = metadata_match;
            result.summary.input_dir = Some(input.to_string_lossy().into_owned());

            if let Some(path) = export_h5ad_path {
                let t_export = Instant::now();
                export_h5ad(&path, &result)?;
                log_step(
                    "export-h5ad",
                    t_export,
                    &format!("path={}", path.to_string_lossy()),
                );
                result.summary.export = Some(ExportSummary {
                    format: "h5ad".to_string(),
                    path: path.to_string_lossy().into_owned(),
                });
            }
            if let Some(path) = cell_qc_tsv {
                let report = result
                    .pre_filter_cell_qc
                    .as_ref()
                    .ok_or_else(|| Error::invalid("requested cell QC report was not produced"))?;
                write_atomic(&path, |temporary| {
                    let file = File::create(temporary).map_err(|error| Error::io(&path, error))?;
                    let mut writer = BufWriter::new(&file);
                    report
                        .write_tsv(&mut writer)
                        .map_err(|error| Error::io(&path, error))?;
                    writer.flush().map_err(|error| Error::io(&path, error))?;
                    file.sync_all().map_err(|error| Error::io(&path, error))
                })?;
                result.summary.cell_qc_tsv = Some(path.to_string_lossy().into_owned());
            }
            write_summary(&out, &result.summary)?;
        }
    }

    Ok(())
}

fn validate_outputs(files: &SummaryFiles, output: &std::path::Path) -> Result<()> {
    for input in files.paths() {
        check_input_output(input, output)?;
    }
    Ok(())
}

fn write_summary<T: serde::Serialize>(out: &std::path::Path, value: &T) -> Result<()> {
    write_atomic(out, |temporary| {
        let file = File::create(temporary).map_err(|error| Error::io(out, error))?;
        serde_json::to_writer_pretty(&file, value)
            .map_err(|error| Error::invalid(format!("JSON write error: {error}")))?;
        file.sync_all().map_err(|error| Error::io(out, error))
    })
}
