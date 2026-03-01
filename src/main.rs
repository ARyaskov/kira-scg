use std::fs::File;
use std::time::Instant;

use clap::Parser;

use kira_scg::cli::{Cli, Command, HvgModeCli};
use kira_scg::error::{Error, Result};
use kira_scg::export::export_h5ad;
use kira_scg::filter::FilterConfig;
use kira_scg::hvg::HVGMode;
use kira_scg::normalize::NormalizeConfig;
use kira_scg::pca::PCAConfig;
use kira_scg::pipeline::{
    ExportSummary, HvgConfig, PipelineConfig, load_10x_dir, run_qc_and_filter,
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
            let file = File::create(&out).map_err(|e| Error::io(&out, e))?;
            serde_json::to_writer_pretty(file, &result.summary)
                .map_err(|e| Error::invalid(format!("JSON write error: {e}")))?;
        }
        Command::Qc {
            input,
            out,
            export_h5ad: export_h5ad_path,
            min_genes,
            min_cells,
            max_mt,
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
            let cfg = FilterConfig {
                min_genes_per_cell: min_genes,
                max_pct_mt: max_mt,
                min_cells_per_gene: min_cells,
            };
            let normalize_cfg = if normalize {
                Some(NormalizeConfig { scale_factor })
            } else {
                None
            };
            let hvg_mode = if normalize {
                Some(match hvg_mode {
                    HvgModeCli::Scanpy => HVGMode::Scanpy,
                    HvgModeCli::Kira => HVGMode::Kira,
                })
            } else {
                None
            };
            let pca_cfg = if pca {
                Some(PCAConfig {
                    components: pca_components,
                    oversample: pca_oversample,
                    power_iters: pca_power_iters,
                })
            } else {
                None
            };
            let mut result = run_qc_and_filter(
                &input,
                cfg,
                normalize_cfg,
                hvg_mode,
                hvg_top,
                hvg_bins,
                pca_cfg,
                true,
            )?;
            if let Some(path) = export_h5ad_path {
                let t_export = Instant::now();
                let hvg_cfg = if let Some(mode) = hvg_mode {
                    Some(HvgConfig {
                        mode,
                        top_n: hvg_top,
                        bins: hvg_bins,
                    })
                } else {
                    None
                };
                let pipeline_cfg = PipelineConfig {
                    qc: cfg,
                    normalization: normalize_cfg,
                    hvg: hvg_cfg,
                    pca: pca_cfg,
                };
                export_h5ad(
                    &path,
                    &result.dataset,
                    &result.cell_qc,
                    &result.gene_qc,
                    result.hvg.as_ref(),
                    result.pca.as_ref(),
                    &pipeline_cfg,
                )?;
                log_step(
                    "export-h5ad",
                    t_export,
                    &format!("path={}", path.to_string_lossy()),
                );
                result.summary.export = Some(ExportSummary {
                    format: "h5ad".to_string(),
                    path: path.to_string_lossy().to_string(),
                });
            }
            let file = File::create(&out).map_err(|e| Error::io(&out, e))?;
            serde_json::to_writer_pretty(file, &result.summary)
                .map_err(|e| Error::invalid(format!("JSON write error: {e}")))?;
        }
    }

    Ok(())
}

fn configure_threads(threads: Option<usize>) -> Result<()> {
    if let Some(n) = threads {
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
        }
        #[cfg(not(feature = "threads"))]
        {
            return Err(Error::FeatureDisabled {
                feature: "threads",
                path: std::path::PathBuf::from("(threads)"),
            });
        }
    }
    Ok(())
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
