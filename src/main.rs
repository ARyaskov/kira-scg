use std::fs::File;
use std::time::Instant;

use clap::Parser;

use kira_scg::cli::{Cli, Command, HvgModeCli};
use kira_scg::error::{Error, Result};
use kira_scg::export::export_h5ad;
use kira_scg::filter::FilterConfig;
use kira_scg::hvg::HVGMode;
use kira_scg::normalize::NormalizeConfig;
use kira_scg::output::{check_distinct_outputs, write_atomic};
use kira_scg::pca::PCAConfig;
use kira_scg::pipeline::{
    ExportSummary, HvgConfig, PipelineConfig, QcRequest, load_10x_dir, log_step, run_qc_and_filter,
};

fn main() -> Result<()> {
    let cli = Cli::parse();

    match cli.command {
        Command::Load {
            input,
            out,
            threads,
        } => {
            configure_threads(threads)?;
            let result = load_10x_dir(&input)?;
            write_summary(&out, &result.summary)?;
        }
        Command::Qc {
            input,
            out,
            export_h5ad: export_h5ad_path,
            min_genes,
            min_cells,
            max_mt,
            filter_order,
            mito_genes,
            normalize,
            scale_factor,
            hvg_mode,
            hvg_top,
            hvg_bins,
            pca,
            pca_components,
            pca_oversample,
            pca_power_iters,
            threads,
        } => {
            configure_threads(threads)?;
            if let Some(path) = &export_h5ad_path {
                check_distinct_outputs(&out, path)?;
            }
            let threads_enabled = cfg!(feature = "threads");

            let cfg = FilterConfig {
                min_genes_per_cell: min_genes,
                max_pct_mt: max_mt,
                min_cells_per_gene: min_cells,
            };
            let normalize_cfg = normalize.then_some(NormalizeConfig { scale_factor });
            let hvg_mode = normalize.then_some(match hvg_mode {
                HvgModeCli::LegacyDispersion => HVGMode::LegacyDispersion,
                HvgModeCli::ScanpySeurat => HVGMode::ScanpySeurat,
                HvgModeCli::Kira => HVGMode::Kira,
            });
            let pca_cfg = pca.then_some(PCAConfig {
                components: pca_components,
                oversample: pca_oversample,
                power_iters: pca_power_iters,
            });

            let mut result = run_qc_and_filter(QcRequest {
                input_dir: &input,
                filter: cfg,
                filter_order,
                mito_genes: mito_genes.as_deref(),
                normalize: normalize_cfg,
                hvg_mode,
                hvg_top,
                hvg_bins,
                pca: pca_cfg,
                threads_enabled,
            })?;

            if let Some(path) = export_h5ad_path {
                let t_export = Instant::now();
                let hvg_cfg = hvg_mode.map(|mode| HvgConfig {
                    mode,
                    top_n: hvg_top,
                    bins: hvg_bins,
                });
                let pipeline_cfg = PipelineConfig {
                    qc: cfg,
                    normalization: normalize_cfg,
                    hvg: hvg_cfg,
                    pca: pca_cfg,
                };
                export_h5ad(&path, &result, &pipeline_cfg)?;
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
            write_summary(&out, &result.summary)?;
        }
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

fn configure_threads(threads: Option<usize>) -> Result<()> {
    let Some(n) = threads else {
        return Ok(());
    };
    if n == 0 {
        return Err(Error::invalid("threads must be > 0"));
    }
    #[cfg(feature = "threads")]
    {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build_global()
            .map_err(|e| Error::ThreadPool {
                message: e.to_string(),
            })?;
        Ok(())
    }
    #[cfg(not(feature = "threads"))]
    {
        let _ = n;
        Err(Error::FeatureDisabled {
            feature: "threads",
            path: std::path::PathBuf::from("(threads)"),
        })
    }
}
