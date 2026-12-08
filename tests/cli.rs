use std::fs;
use std::mem::DropGuard;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

fn scratch() -> DropGuard<PathBuf, impl FnOnce(PathBuf)> {
    static NEXT: AtomicUsize = AtomicUsize::new(0);
    let path = loop {
        let id = NEXT.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!("kira-scg-cli-{}-{id}", std::process::id()));
        match fs::create_dir(&path) {
            Ok(()) => break path,
            Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(error) => panic!("{error}"),
        }
    };
    DropGuard::new(path, |path| {
        let _ = fs::remove_dir_all(path);
    })
}

fn fixture() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/dirty_10x")
}

fn cli() -> Command {
    Command::new(env!("CARGO_BIN_EXE_kira-scg"))
}

#[test]
fn qc_outputs_cannot_replace_the_mitochondrial_annotation() {
    let scratch = scratch();
    let mito = scratch.join("mito.txt");
    let alias = scratch.join("alias");
    fs::create_dir(&alias).unwrap();
    fs::write(&mito, "GeneX\n").unwrap();

    let input = fixture();
    let alias = alias.join("../mito.txt");
    let mut destinations = vec![
        ("--out", alias.as_path()),
        ("--cell-qc-tsv", alias.as_path()),
    ];
    if cfg!(feature = "hdf5-io") {
        destinations.push(("--export-h5ad", alias.as_path()));
    }
    for (flag, destination) in destinations {
        let mut command = cli();
        command.args(["qc", "--input"]).arg(&input);
        if flag != "--out" {
            command.arg("--out").arg(scratch.join("summary.json"));
        }
        let output = command
            .arg(flag)
            .arg(destination)
            .arg("--mito-genes")
            .arg(&mito)
            .output()
            .unwrap();
        assert!(!output.status.success());
        assert!(
            String::from_utf8_lossy(&output.stderr).contains("would replace an input file"),
            "{:?}",
            output
        );
        assert_eq!(fs::read_to_string(&mito).unwrap(), "GeneX\n");
        assert!(!scratch.join("summary.json").exists());
    }
}

#[test]
fn matrix_market_checks_record_count_before_canonicalization() {
    let scratch = scratch();
    let input = scratch.join("input");
    fs::create_dir(&input).unwrap();
    fs::write(input.join("genes.tsv"), "g1\tG1\ng2\tG2\n").unwrap();
    fs::write(input.join("barcodes.tsv"), "c1\nc2\n").unwrap();
    let matrix = input.join("matrix.mtx");
    let report = scratch.join("summary.json");
    let records = "1 1 5\n1 1 7\n2 1 0\n2 2 3\n";
    for declared in [3, 4, 5] {
        fs::write(
            &matrix,
            format!("%%MatrixMarket matrix coordinate integer general\n2 2 {declared}\n{records}"),
        )
        .unwrap();
        let output = cli()
            .args(["load", "--input"])
            .arg(&input)
            .arg("--out")
            .arg(&report)
            .output()
            .unwrap();
        if declared == 4 {
            assert!(output.status.success(), "{:?}", output);
            let summary: serde_json::Value =
                serde_json::from_slice(&fs::read(&report).unwrap()).unwrap();
            assert_eq!(summary["matrix_market"]["reported_nnz"], 4);
            assert_eq!(summary["nnz"], 2);
            fs::remove_file(&report).unwrap();
        } else {
            assert!(!output.status.success());
            assert!(String::from_utf8_lossy(&output.stderr).contains("coordinate record count"));
            assert!(!report.exists());
        }
    }
}

#[cfg(feature = "hdf5-io")]
#[test]
fn h5ad_api_rejects_unaligned_annotations_before_writing() {
    use kira_scg::export::export_h5ad;
    use kira_scg::filter::FilterConfig;
    use kira_scg::hvg::HVGMode;
    use kira_scg::normalize::NormalizeConfig;
    use kira_scg::pca::PCAConfig;
    use kira_scg::pipeline::{HvgConfig, PipelinePlan, run};

    let scratch = scratch();
    let output = scratch.join("output.h5ad");
    fs::write(&output, b"original").unwrap();
    let input = kira_scg::input::load(&fixture()).unwrap();
    let plan = PipelinePlan {
        qc: FilterConfig {
            min_genes_per_cell: 1,
            min_cells_per_gene: 1,
            max_pct_mt: 1.0,
        },
        filter_order: Default::default(),
        mito_genes: None,
        threads: None,
        normalization: Some(NormalizeConfig {
            scale_factor: 10000.0,
        }),
        retain_counts: true,
        report_cell_qc: false,
        hvg: Some(HvgConfig {
            mode: HVGMode::LegacyDispersion,
            top_n: 2,
            bins: 2,
        }),
        pca: Some(PCAConfig {
            components: 1,
            oversample: 1,
            power_iters: 0,
        }),
    };
    let mut result = run(input.dataset, &plan).unwrap();

    let fraction = result.cell_qc.pct_mt.pop().unwrap();
    assert!(
        export_h5ad(&output, &result)
            .unwrap_err()
            .to_string()
            .contains("cell QC pct_mt")
    );
    result.cell_qc.pct_mt.push(fraction);

    let mean = result.hvg.as_mut().unwrap().means.pop().unwrap();
    assert!(
        export_h5ad(&output, &result)
            .unwrap_err()
            .to_string()
            .contains("HVG means")
    );
    result.hvg.as_mut().unwrap().means.push(mean);

    result.pca.as_mut().unwrap().scores.pop().unwrap();
    assert!(
        export_h5ad(&output, &result)
            .unwrap_err()
            .to_string()
            .contains("PCA scores")
    );
    assert_eq!(fs::read(&output).unwrap(), b"original");
}

#[test]
fn normalization_retains_counts_only_when_requested() {
    use kira_scg::filter::FilterConfig;
    use kira_scg::normalize::NormalizeConfig;
    use kira_scg::pipeline::{PipelinePlan, run};
    use kira_scg::types::{CountProvenance, Dataset, ExpressionScale, RawCounts};

    let load = |integer: bool| {
        let dataset = kira_scg::input::load(&fixture()).unwrap().dataset;
        if integer {
            dataset
        } else {
            Dataset::new(
                dataset.matrix().clone(),
                dataset.genes().to_vec(),
                dataset.cells().to_vec(),
            )
            .unwrap()
        }
    };
    let mut plan = PipelinePlan {
        qc: FilterConfig {
            min_genes_per_cell: 1,
            min_cells_per_gene: 1,
            max_pct_mt: 1.0,
        },
        filter_order: Default::default(),
        mito_genes: None,
        threads: None,
        normalization: Some(NormalizeConfig {
            scale_factor: 10000.0,
        }),
        retain_counts: false,
        report_cell_qc: false,
        hvg: None,
        pca: None,
    };
    for integer in [false, true] {
        plan.retain_counts = false;
        let summary_only = run(load(integer), &plan).unwrap();
        assert!(summary_only.counts.is_none());
        assert!(summary_only.dataset.integer_counts().is_none());
        assert!(summary_only.raw_counts().is_none());
        assert_eq!(
            summary_only.dataset.expression().count_provenance,
            if integer {
                CountProvenance::IntegerEncoded
            } else {
                CountProvenance::RealValued
            }
        );
        assert_eq!(
            summary_only.dataset.expression().scale,
            ExpressionScale::Log1pNormalized {
                scale_factor: Some(10_000.0),
                log_base: std::f64::consts::E,
            }
        );

        plan.retain_counts = true;
        let retained = run(load(integer), &plan).unwrap();
        assert_eq!(retained.dataset.integer_counts().is_some(), integer);
        assert_eq!(retained.counts.is_some(), !integer);
        assert!(if integer {
            matches!(retained.raw_counts(), Some(RawCounts::Integer(_)))
        } else {
            matches!(retained.raw_counts(), Some(RawCounts::Real(_)))
        });
        assert_eq!(
            summary_only.dataset.matrix().values,
            retained.dataset.matrix().values
        );

        #[cfg(feature = "hdf5-io")]
        {
            let scratch = scratch();
            let output = scratch.join("output.h5ad");
            let error = kira_scg::export::export_h5ad(&output, &summary_only).unwrap_err();
            assert!(error.to_string().contains("requires retained counts"));
            assert!(!output.exists());
        }
    }
}

#[test]
fn optional_cell_qc_tsv_records_pre_filter_metrics_and_both_reasons() {
    let scratch = scratch();
    let report = scratch.join("summary.json");
    let tsv = scratch.join("cells.tsv");
    let input = fixture();
    let output = cli()
        .args(["qc", "--input"])
        .arg(&input)
        .arg("--out")
        .arg(&report)
        .arg("--cell-qc-tsv")
        .arg(&tsv)
        .args(["--min-genes", "2", "--min-cells", "1", "--max-mt", "0.2"])
        .output()
        .unwrap();
    assert!(output.status.success(), "{:?}", output);
    let rows = fs::read_to_string(&tsv).unwrap();
    assert_eq!(
        rows.lines().collect::<Vec<_>>(),
        [
            "barcode\ttotal_counts\tn_genes_by_counts\tmt_fraction\tpct_counts_mt\tkept\tbelow_min_genes\tabove_max_mt",
            "dirty-1\t5\t2\t0.8\t80\tfalse\tfalse\ttrue",
            "dirty-2\t2\t2\t0\t0\ttrue\tfalse\tfalse",
            "dirty-3\t1\t1\t0\t0\tfalse\ttrue\tfalse",
            "dirty-4\t1\t1\t1\t100\tfalse\ttrue\ttrue",
        ]
    );
    let summary: serde_json::Value = serde_json::from_slice(&fs::read(&report).unwrap()).unwrap();
    assert_eq!(summary["after"]["n_cells"], 1);
    assert_eq!(summary["cell_qc_tsv"], tsv.to_str().unwrap());

    let output = cli()
        .args(["qc", "--input"])
        .arg(&input)
        .arg("--out")
        .arg(&tsv)
        .arg("--cell-qc-tsv")
        .arg(&tsv)
        .output()
        .unwrap();
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("output paths must differ"));
    assert_eq!(fs::read_to_string(&tsv).unwrap(), rows);
}
