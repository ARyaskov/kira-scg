use std::fs::File;
use std::io::{BufWriter, Write};
use std::time::Instant;

use clap::Parser;

use kira_scg::cli::{Cli, Command, HvgModeCli};
use kira_scg::error::{Error, Result};
use kira_scg::export::export_with_layers;
use kira_scg::filter::FilterConfig;
use kira_scg::hvg::HVGMode;
use kira_scg::input::{SummaryFiles, load_with_options};
use kira_scg::normalize::NormalizeConfig;
use kira_scg::output::{check_distinct_outputs, check_input_output, write_atomic, write_json};
use kira_scg::pca::PCAConfig;
use kira_scg::pipeline::{
    ExportSummary, HvgConfig, MitoAnnotation, PipelinePlan, log_step, run_with_options,
    validate_threads,
};

#[path = "commands/markers.rs"]
mod markers_command;
#[path = "commands/pseudobulk.rs"]
mod pseudobulk_command;

#[path = "commands/analyze.rs"]
mod analyze_command;

#[path = "commands/geometry.rs"]
mod geometry_command;

#[path = "commands/expression.rs"]
mod expression_command;
use expression_command::Stage;

fn main() -> Result<()> {
    let cli = Cli::parse();

    match cli.command {
        Command::Layers(args) => kira_scg::layers::run(args)?,
        Command::MapQuery(args) => kira_scg::mapping::run(args)?,
        Command::Sketch(args) => kira_scg::sketch::run(args)?,
        Command::Integrate(args) => kira_scg::integration::run(args)?,
        Command::Sct(args) => kira_scg::sct::run(args)?,
        Command::Scale(args) => expression_command::run(*args, Stage::Scale)?,
        Command::Pca(args) => expression_command::run(*args, Stage::Pca)?,
        Command::Annotate(args) => expression_command::run(*args, Stage::Annotate)?,
        #[cfg(feature = "plots")]
        Command::Plot(args) => expression_command::run(*args, Stage::Plot)?,
        Command::Validate(args) => expression_command::run(*args, Stage::Validate)?,
        Command::Geometry(args) => geometry_command::run(args)?,
        Command::Analyze(args) => analyze_command::run(*args)?,
        Command::Markers(args) => markers_command::run(args)?,
        Command::Pseudobulk(args) => pseudobulk_command::run(args)?,
        Command::Load {
            input,
            expression,
            out,
            threads,
        } => {
            validate_threads(threads)?;
            let result = load_with_options(&input, expression.options()?)?;
            validate_outputs(&result.summary.files, &out)?;
            write_json(&out, &result.summary)?;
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
            batch_key,
            advanced,
            metadata_conflicts,
            keep_layer,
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
                for annotation in advanced.input_paths() {
                    check_input_output(annotation, path)?;
                }
                for annotation in [&mito_genes, &metadata_args.metadata].into_iter().flatten() {
                    check_input_output(annotation, path)?;
                }
            }
            let hvg_mode =
                hvg_mode.or_else(|| (normalize && !no_hvg).then_some(HvgModeCli::ScanpySeurat));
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
                        HvgModeCli::SeuratV3 => HVGMode::SeuratV3,
                        HvgModeCli::SeuratVst => HVGMode::SeuratVst,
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
            let mut result =
                run_with_options(loaded.dataset, &plan, &advanced, batch_key.as_deref())?;
            result.summary.metadata_match = metadata_match;
            result.summary.input_dir = Some(input.to_string_lossy().into_owned());

            if let Some(path) = export_h5ad_path {
                let t_export = Instant::now();
                let mut layers = Vec::new();
                if result.summary.input_expression.is_some() {
                    eprintln!(
                        "H5AD export rebuilds X, QC and derived results. Only requested extra layers are copied. Source raw, embeddings, graphs and uns are omitted."
                    );
                }
                for name in keep_layer {
                    let layer = format!("layers/{name}");
                    let opts = kira_scg::input::InputOptions {
                        layer: Some(&layer),
                        expression_scale: None,
                        coerce_integral_counts: false,
                        ..expression.options()?
                    };
                    let extra = load_with_options(&input, opts)?.dataset;
                    let ids: std::collections::HashSet<_> =
                        result.dataset.genes().iter().map(|g| &g.id).collect();
                    let cells: std::collections::HashSet<_> =
                        result.dataset.cells().iter().map(|c| &c.id).collect();
                    let keep_genes: Vec<_> = extra
                        .genes()
                        .iter()
                        .map(|g| g.is_rna() && ids.contains(&g.id))
                        .collect();
                    let keep_cells: Vec<_> = extra
                        .cells()
                        .iter()
                        .map(|c| cells.contains(&c.id))
                        .collect();
                    layers.push((
                        name,
                        kira_scg::filter::filter_dataset(extra, &keep_genes, &keep_cells)?,
                    ));
                }
                export_with_layers(&path, &result, metadata_conflicts, &layers)?;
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
                        .write_tsv_with_advanced(&mut writer, result.summary.advanced.as_ref())
                        .map_err(|error| Error::io(&path, error))?;
                    writer.flush().map_err(|error| Error::io(&path, error))?;
                    file.sync_all().map_err(|error| Error::io(&path, error))
                })?;
                result.summary.cell_qc_tsv = Some(path.to_string_lossy().into_owned());
            }
            write_json(&out, &result.summary)?;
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
