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
    let records = "1 1 5\r\n% comment between records\r\n\r\n1 1 7\r\n2 1 0\r\n2 2 3";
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

#[test]
fn matrix_market_canonicalizes_native_indices_and_preserves_exact_counts() {
    use kira_scg::input::load_10x_dir;

    let input = scratch();
    fs::write(input.join("genes.tsv"), "g1\tG1\ng2\tG2\n").unwrap();
    fs::write(input.join("barcodes.tsv"), "c1\nc2\nc3\n").unwrap();
    let matrix = input.join("matrix.mtx");
    let write = |field, records, coordinates| {
        fs::write(
            &matrix,
            format!(
                "%%MatrixMarket matrix coordinate {field} general\n2 3 {records}\n{coordinates}"
            ),
        )
        .unwrap();
    };

    write(
        "integer",
        6,
        "2 3 7\n2 1 9007199254740992\n1 3 1\n1 1 0\n2 1 1\n2 2 0\n",
    );
    let dataset = load_10x_dir(&input).unwrap().dataset;
    assert_eq!(dataset.matrix().col_ptr(), [0, 1, 1, 3]);
    assert_eq!(dataset.matrix().row_idx(), [1, 0, 1]);
    assert_eq!(dataset.integer_counts().unwrap(), [9007199254740993, 1, 7]);

    // A late out-of-order record must merge with an already finalized column.
    write(
        "integer",
        7,
        "2 1 2\n1 1 9\n2 1 4\n1 2 0\n2 3 8\n1 3 3\n2 1 1\n",
    );
    let dataset = load_10x_dir(&input).unwrap().dataset;
    assert_eq!(dataset.matrix().col_ptr(), [0, 2, 2, 4]);
    assert_eq!(dataset.matrix().row_idx(), [0, 1, 0, 1]);
    assert_eq!(dataset.integer_counts().unwrap(), [9, 7, 3, 8]);

    write("real", 5, "2 3 0\n2 1 1.25\n1 1 0.5\n2 1 2.5\n2 2 -0.0\n");
    let dataset = load_10x_dir(&input).unwrap().dataset;
    assert_eq!(dataset.matrix().col_ptr(), [0, 2, 2, 2]);
    assert_eq!(dataset.matrix().row_idx(), [0, 1]);
    assert_eq!(dataset.matrix().values(), [0.5, 3.75]);
    assert!(dataset.integer_counts().is_none());

    for (field, coordinates, expected) in [
        ("integer", "4294967297 1 1\n1 1 1\n", "invalid coordinate"),
        ("integer", "1 4 1\n1 1 1\n", "invalid coordinate"),
        (
            "integer",
            "1 1 18446744073709551615\n1 1 1\n",
            "exceeds u64 range",
        ),
        ("real", "1 1 3e38\n1 1 3e38\n", "exceeds f32 range"),
        ("real", "1 1 -1\n1 1 2\n", "finite and non-negative"),
        ("real", "1 1 NaN\n1 1 2\n", "finite and non-negative"),
    ] {
        write(field, 2, coordinates);
        let result = load_10x_dir(&input);
        assert!(matches!(result, Err(error) if error.to_string().contains(expected)));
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
            summary_only.dataset.matrix().values(),
            retained.dataset.matrix().values()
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

#[test]
fn metadata_join_uses_barcodes_and_keeps_groups_aligned_after_filtering() {
    use kira_scg::filter::filter_dataset;
    use kira_scg::metadata::{Column, ImportOptions, MatchPolicy};

    let scratch = scratch();
    let metadata = scratch.join("metadata.csv");
    fs::write(
        &metadata,
        "barcode,cluster,sample,age\ndirty-4,B,S2,11\ndirty-1,\"A,1\",S1,19\ndirty-2,\"A,1\",S2,\nextra,B,S3,40\n",
    )
    .unwrap();
    let mut dataset = kira_scg::input::load(&fixture()).unwrap().dataset;
    let error = dataset
        .import_cell_metadata(&metadata, &ImportOptions::default())
        .unwrap_err();
    assert!(error.to_string().contains("1 missing"));
    assert!(error.to_string().contains("1 unmatched"));
    let options = ImportOptions {
        matching: MatchPolicy::Permissive,
        numeric: &["age"],
    };
    let report = dataset.import_cell_metadata(&metadata, &options).unwrap();
    assert_eq!(report.matched, 3);
    assert_eq!(report.missing, ["dirty-3"]);
    assert_eq!(report.unmatched, ["extra"]);
    assert!(dataset.import_cell_metadata(&metadata, &options).is_err());
    let annotations = dataset.cell_metadata();
    let assignments = annotations.group_by(&["cluster", "sample"], 1).unwrap();
    assert_eq!(
        assignments.iter().collect::<Vec<_>>(),
        [Some(0), Some(1), None, Some(2)]
    );
    assert_eq!(assignments.groups()[0].labels, ["A,1", "S1"]);
    assert!(annotations.group_by(&["cluster", "sample"], 2).is_err());
    assert!(annotations.group_by(&["age"], 1).is_err());

    let subset = filter_dataset(dataset, &[true; 3], &[true, false, false, true]).unwrap();
    let Some(Column::Numeric(age)) = subset.cell_metadata().column("age") else {
        panic!("age should be numeric");
    };
    assert_eq!(age, &[19.0, 11.0]);
    let Some(Column::Categorical(cluster)) = subset.cell_metadata().column("cluster") else {
        panic!("cluster should be categorical");
    };
    assert_eq!(cluster.codes(), &[0, 1]);
    assert_eq!(cluster.categories(), &["A,1", "B"]);

    fs::write(&metadata, "barcode,other\ndirty-1,A\ndirty-1,B\n").unwrap();
    let mut subset = subset;
    let error = subset
        .import_cell_metadata(&metadata, &ImportOptions::default())
        .unwrap_err();
    assert!(error.to_string().contains("duplicate metadata barcode"));
}

#[cfg(feature = "hdf5-io")]
#[test]
fn qc_exports_categorical_metadata_and_rejects_reserved_columns() {
    use hdf5::types::VarLenUnicode;

    let scratch = scratch();
    let report = scratch.join("summary.json");
    let output = scratch.join("output.h5ad");
    let metadata = scratch.join("metadata.tsv");
    let annotate = |column| {
        fs::write(
            &metadata,
            format!("barcode\t{column}\ncell-4\tB\ncell-2\t\ncell-1\tA\ncell-3\tA\n"),
        )
        .unwrap();
        cli()
            .args([
                "qc",
                "--min-genes",
                "1",
                "--min-cells",
                "1",
                "--max-mt",
                "1",
                "--input",
            ])
            .arg(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/clean_10x"))
            .arg("--out")
            .arg(&report)
            .arg("--export-h5ad")
            .arg(&output)
            .args(["--metadata-conflicts", "error"])
            .arg("--metadata")
            .arg(&metadata)
            .output()
            .unwrap()
    };
    let process = annotate("cluster");
    assert!(process.status.success(), "{process:?}");
    let file = hdf5::File::open(&output).unwrap();
    let codes = file
        .dataset("obs/cluster/codes")
        .unwrap()
        .read_raw::<i32>()
        .unwrap();
    assert_eq!(codes, [0, -1, 0, 1]);
    let categories = file
        .dataset("obs/cluster/categories")
        .unwrap()
        .read_raw::<VarLenUnicode>()
        .unwrap();
    assert_eq!(
        categories
            .iter()
            .map(VarLenUnicode::as_str)
            .collect::<Vec<_>>(),
        ["A", "B"]
    );
    file.close().unwrap();
    let roundtrip = kira_scg::input::load(&output).unwrap().dataset;
    assert_eq!(roundtrip.expression().source_matrix.as_deref(), Some("X"));
    assert_eq!(roundtrip.integer_counts(), roundtrip.integer_expression());
    assert!(roundtrip.integer_counts().is_some());
    let groups = roundtrip.cell_metadata().group_by(&["cluster"], 1).unwrap();
    assert_eq!(
        groups.iter().collect::<Vec<_>>(),
        [Some(0), None, Some(0), Some(1)]
    );
    let original = fs::read(&output).unwrap();
    let process = annotate("total_counts");
    assert!(!process.status.success());
    assert!(String::from_utf8_lossy(&process.stderr).contains("conflicts with H5AD export"));
    assert_eq!(fs::read(&output).unwrap(), original);
}

#[test]
fn markers_adjust_before_selection_and_validate_all_output_paths() {
    let scratch = scratch();
    let metadata = scratch.join("cells.tsv");
    fs::write(
        &metadata,
        "barcode\tcluster\ndirty-4\tB\ndirty-1\tA\ndirty-2\tA\ndirty-3\tB\n",
    )
    .unwrap();
    let run_markers = |directory: &Path, top: Option<&str>| {
        let mut command = cli();
        command
            .args([
                "markers",
                "--group-by",
                "cluster",
                "--group",
                "A",
                "--reference",
                "B",
            ])
            .arg("--input")
            .arg(fixture())
            .arg("--metadata")
            .arg(&metadata)
            .arg("--out")
            .arg(directory);
        if let Some(top) = top {
            command.args(["--top", top]);
        }
        command.output().unwrap()
    };
    let full = scratch.join("full");
    let selected = scratch.join("selected");
    let first = run_markers(&full, None);
    let second = run_markers(&selected, Some("1"));
    assert!(first.status.success(), "{first:?}");
    assert!(second.status.success(), "{second:?}");
    let full_table = fs::read_to_string(full.join("markers.tsv")).unwrap();
    let selected_table = fs::read_to_string(selected.join("markers.tsv")).unwrap();
    assert_eq!(full_table.lines().count(), 4);
    assert_eq!(
        selected_table.lines().collect::<Vec<_>>(),
        full_table.lines().take(2).collect::<Vec<_>>()
    );
    let summary: serde_json::Value =
        serde_json::from_slice(&fs::read(selected.join("summary.json")).unwrap()).unwrap();
    assert_eq!(summary["contrasts"][0]["selected_markers"], 1);
    assert_eq!(summary["contrasts"][0]["tested_genes"], 3);
    let provenance: serde_json::Value =
        serde_json::from_slice(&fs::read(selected.join("pipeline_step.json")).unwrap()).unwrap();
    assert_eq!(provenance["stage"], "markers");

    let blocked = scratch.join("blocked");
    fs::create_dir_all(blocked.join("pipeline_step.json")).unwrap();
    assert!(!run_markers(&blocked, None).status.success());
    assert!(!blocked.join("markers.tsv").exists());
    assert!(!blocked.join("summary.json").exists());
}

#[test]
fn pseudobulk_preserves_exact_counts_and_protects_replicates() {
    let scratch = scratch();
    let input = scratch.join("mex");
    fs::create_dir(&input).unwrap();
    fs::write(input.join("genes.tsv"), "g1\tGene 1\ng2\tGene 2\n").unwrap();
    fs::write(input.join("barcodes.tsv"), "c1\nc2\nc3\nc4\n").unwrap();
    let exact = (1u64 << 54) + 1;
    let matrix = input.join("matrix.mtx");
    let write_matrix = |value| {
        fs::write(
            &matrix,
            format!("%%MatrixMarket matrix coordinate integer general\n2 4 5\n1 1 {value}\n1 2 3\n2 2 4\n1 3 5\n2 4 7\n"),
        ).unwrap();
    };
    write_matrix(exact);
    let metadata = scratch.join("metadata.tsv");
    fs::write(
        &metadata,
        "barcode\tcell_type\tsample_id\tdonor_id\tcondition\nc4\tB\ts3\td2\ty\nc2\tA\ts1\td1\tx\nc1\tA\ts1\td1\tx\nc3\tA\ts2\td1\tx\n",
    ).unwrap();
    let run = |grouping, out: &Path, more: &[&str]| {
        cli()
            .args([
                "pseudobulk",
                "--group-by",
                grouping,
                "--format",
                "both",
                "--input",
            ])
            .arg(&input)
            .arg("--metadata")
            .arg(&metadata)
            .arg("--out")
            .arg(out)
            .args(more)
            .output()
            .unwrap()
    };
    let out = scratch.join("selected");
    let process = run("cell_type,sample_id", &out, &["--min-cells", "2"]);
    assert!(process.status.success(), "{process:?}");
    let official = fs::read_to_string(out.join("counts.mtx")).unwrap();
    assert_eq!(
        official,
        format!(
            "%%MatrixMarket matrix coordinate integer general\n2 1 2\n1 1 {}\n2 1 4\n",
            exact + 3
        )
    );
    assert_eq!(
        fs::read_to_string(out.join("counts.tsv")).unwrap(),
        format!("gene_id\tpseudobulk_1\ng1\t{}\ng2\t4\n", exact + 3)
    );
    let summary: serde_json::Value =
        serde_json::from_slice(&fs::read(out.join("summary.json")).unwrap()).unwrap();
    assert_eq!(summary["samples"][0]["library_size"], exact + 7);
    assert_eq!(summary["excluded_small_groups"], 2);
    let failed = run("cell_type", &scratch.join("failed"), &[]);
    assert!(!failed.status.success());
    assert!(String::from_utf8_lossy(&failed.stderr).contains("multiple biological samples"));

    let mixed = scratch.join("mixed");
    let process = run("cell_type", &mixed, &["--allow-mixed-samples"]);
    assert!(process.status.success(), "{process:?}");
    let summary: serde_json::Value =
        serde_json::from_slice(&fs::read(mixed.join("summary.json")).unwrap()).unwrap();
    assert_eq!(
        summary["samples"][0]["sample_ids"],
        serde_json::json!(["s1", "s2"])
    );

    #[cfg(feature = "hdf5-io")]
    {
        let h5ad = scratch.join("h5ad");
        let process = run(
            "cell_type,sample_id",
            &h5ad,
            &["--export-h5ad", "--min-cells", "2"],
        );
        assert!(process.status.success(), "{process:?}");
        let roundtrip = kira_scg::input::load(&h5ad.join("pseudobulk.h5ad")).unwrap();
        assert_eq!(
            roundtrip.dataset.integer_counts(),
            Some([exact + 3, 4].as_slice())
        );
    }

    let changed = fs::read_to_string(&metadata)
        .unwrap()
        .replace("s2\td1\tx", "s2\td1\ty");
    fs::write(&metadata, changed).unwrap();
    let failed = run(
        "cell_type",
        &scratch.join("condition"),
        &["--allow-mixed-samples"],
    );
    assert!(!failed.status.success());
    assert!(String::from_utf8_lossy(&failed.stderr).contains("inconsistent condition"));

    write_matrix(u64::MAX);
    let failed = run("cell_type,sample_id", &scratch.join("overflow"), &[]);
    assert!(!failed.status.success());
    assert!(String::from_utf8_lossy(&failed.stderr).contains("gene count overflow"));
    assert!(!scratch.join("overflow").exists());

    write_matrix(u64::MAX - 3);
    let failed = run(
        "cell_type,sample_id",
        &scratch.join("library-overflow"),
        &[],
    );
    assert!(!failed.status.success());
    assert!(String::from_utf8_lossy(&failed.stderr).contains("library size overflow"));
}

#[cfg(feature = "threads")]
#[test]
fn markers_parallel_batches_preserve_results_and_gene_order() {
    use std::fmt::Write;

    let scratch = scratch();
    let input = scratch.join("mex");
    fs::create_dir(&input).unwrap();
    let cells = 800;
    let genes = 70;
    let mut barcodes = String::new();
    let mut features = String::new();
    let mut annotations = String::from("barcode\tcluster\n");
    let mut matrix = format!(
        "%%MatrixMarket matrix coordinate integer general\n{genes} {cells} {}\n",
        cells * genes
    );
    for gene in 1..=genes {
        writeln!(features, "g{gene}\tGene{gene}").unwrap();
    }
    for cell in 1..=cells {
        let cluster = cell % 4;
        writeln!(barcodes, "c{cell}").unwrap();
        writeln!(annotations, "c{cell}\tcluster{cluster}").unwrap();
        for gene in 1..=genes {
            let count = 1 + (cell + gene * cluster) % (gene % 13 + 2);
            writeln!(matrix, "{gene} {cell} {count}").unwrap();
        }
    }
    fs::write(input.join("barcodes.tsv"), barcodes).unwrap();
    fs::write(input.join("genes.tsv"), features).unwrap();
    fs::write(input.join("matrix.mtx"), matrix).unwrap();
    let metadata = scratch.join("metadata.tsv");
    fs::write(&metadata, annotations).unwrap();
    for method in ["welch", "wilcoxon"] {
        let run = |threads: &str| {
            let output = scratch.join(format!("{method}-{threads}"));
            let process = cli()
                .args([
                    "markers",
                    "--group-by",
                    "cluster",
                    "--threads",
                    threads,
                    "--method",
                    method,
                    "--top",
                    "12",
                ])
                .arg("--input")
                .arg(&input)
                .arg("--metadata")
                .arg(&metadata)
                .arg("--out")
                .arg(&output)
                .output()
                .unwrap();
            assert!(process.status.success(), "{process:?}");
            fs::read(output.join("markers.tsv")).unwrap()
        };
        assert_eq!(run("1"), run("4"));
    }
}

#[test]
fn prefixed_mex_does_not_use_unprefixed_barcodes() {
    let scratch = scratch();
    let input = scratch.join("mex");
    fs::create_dir(&input).unwrap();
    fs::write(
        input.join("sample_matrix.mtx"),
        "%%MatrixMarket matrix coordinate integer general\n1 1 1\n1 1 7\n",
    )
    .unwrap();
    fs::write(input.join("sample_genes.tsv"), "gene1\tGene 1\n").unwrap();
    fs::write(input.join("barcodes.tsv"), "unrelated-cell\n").unwrap();
    let report = scratch.join("report.json");
    let run_load = || {
        cli()
            .args(["load", "--input"])
            .arg(&input)
            .arg("--out")
            .arg(&report)
            .output()
            .unwrap()
    };

    let rejected = run_load();
    assert!(!rejected.status.success());
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("missing required file: barcodes"));
    assert!(!report.exists());

    fs::write(input.join("sample_barcodes.tsv"), "sample-cell\n").unwrap();
    let accepted = run_load();
    assert!(accepted.status.success(), "{accepted:?}");
    let report: serde_json::Value = serde_json::from_slice(&fs::read(report).unwrap()).unwrap();
    assert!(
        report["files"]["barcodes"]
            .as_str()
            .unwrap()
            .ends_with("sample_barcodes.tsv")
    );
}

#[test]
fn mex_integer_override_parses_original_text_without_rounding() {
    let dir = scratch();
    fs::write(dir.join("features.tsv"), "x\tx\tGene Expression\n").unwrap();
    fs::write(dir.join("barcodes.tsv"), "a\n").unwrap();
    for (value, ok) in [("16777217", true), ("1.0000000001", false)] {
        fs::write(
            dir.join("matrix.mtx"),
            format!("%%MatrixMarket matrix coordinate real general\n1 1 1\n1 1 {value}\n"),
        )
        .unwrap();
        let result = kira_scg::input::load_with_options(
            &dir,
            kira_scg::input::InputOptions {
                coerce_integral_counts: true,
                ..Default::default()
            },
        );
        assert_eq!(result.is_ok(), ok);
        if ok {
            assert_eq!(
                result.unwrap().dataset.integer_counts().unwrap(),
                [16777217]
            );
        }
    }
}
#[test]
fn analysis_config_replays_and_rejects_invalid_ranges() {
    let dir = scratch();
    let mut base = cli();
    base.args(["analyze", "--input", "tests/fixtures/clean_10x", "--out"])
        .arg(dir.join("first"))
        .args([
            "--initial-min-cells",
            "1",
            "--initial-min-genes",
            "0",
            "--min-genes-exclusive",
            "0",
            "--max-mt-exclusive",
            "1",
            "--neighbors",
            "2",
            "--pca-components",
            "2",
            "--dims",
            "1:2",
            "--umap-neighbors",
            "3",
            "--seed",
            "77",
            "--no-h5ad",
            "--checkpoint",
        ]);
    let out = base.output().unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(!base.status().unwrap().success());
    let cfg = dir.join("first/config.json");
    let mut replay = cli();
    replay
        .args(["analyze", "--input", "tests/fixtures/clean_10x", "--config"])
        .arg(&cfg)
        .arg("--out")
        .arg(dir.join("again"));
    replay
        .arg("--resume")
        .arg(dir.join("first/pca/checkpoint.bin"));
    assert!(replay.status().unwrap().success());
    for path in [
        "config.json",
        "pca/embeddings.tsv",
        "clustering/clusters.tsv",
        "embedding/umap.tsv",
    ] {
        assert_eq!(
            fs::read(dir.join("first").join(path)).unwrap(),
            fs::read(dir.join("again").join(path)).unwrap()
        );
    }
    let mut changed: serde_json::Value = serde_json::from_slice(&fs::read(&cfg).unwrap()).unwrap();
    changed["krylov_pca"] = false.into();
    let other = dir.join("other-solver.json");
    fs::write(&other, serde_json::to_vec(&changed).unwrap()).unwrap();
    let incompatible = cli()
        .args(["analyze", "--input", "tests/fixtures/clean_10x", "--config"])
        .arg(other)
        .arg("--resume")
        .arg(dir.join("first/pca/checkpoint.bin"))
        .arg("--out")
        .arg(dir.join("incompatible"))
        .output()
        .unwrap();
    assert!(!incompatible.status.success());
    assert!(String::from_utf8_lossy(&incompatible.stderr).contains("checkpoint"));
    assert!(!dir.join("incompatible").exists());
    let bad = cli()
        .args([
            "analyze",
            "--input",
            "tests/fixtures/clean_10x",
            "--dims",
            "0:2",
            "--out",
        ])
        .arg(dir.join("bad"))
        .output()
        .unwrap();
    assert!(!bad.status.success());
    assert!(!dir.join("bad").exists());
    let partial = kira_scg::analysis::Config::from_json(br#"{"neighbors":{"k":7}}"#).unwrap();
    assert_eq!(partial.neighbors.k, 7);
    assert!(partial.neighbors.include_self);
}

#[test]
fn pooled_marker_cli_preserves_alignment_and_excludes_unselected_cells() {
    let d = scratch();
    let meta = d.join("groups.tsv");
    fs::write(
        &meta,
        "barcode\tgroup\ncell-4\tD\ncell-3\tC\ncell-1\tA\ncell-2\tB\n",
    )
    .unwrap();
    let run = |out: &str, args: &[&str]| {
        cli()
            .args([
                "markers",
                "--input",
                "tests/fixtures/clean_10x",
                "--group-by",
                "group",
                "--metadata",
            ])
            .arg(&meta)
            .args(["--normalize", "--out"])
            .arg(d.join(out))
            .args(args)
            .output()
            .unwrap()
    };
    let ok = run(
        "pair",
        &["--group", "A", "--reference", "B", "--reference", "C"],
    );
    assert!(
        ok.status.success(),
        "{}",
        String::from_utf8_lossy(&ok.stderr)
    );
    let summary: serde_json::Value =
        serde_json::from_slice(&fs::read(d.join("pair/summary.json")).unwrap()).unwrap();
    assert_eq!(summary["unassigned_cells"], 1);
    assert_eq!(summary["groups"][1]["size"], 2);
    let rest = run(
        "rest",
        &["--group", "A", "--group", "B", "--min-group-size", "2"],
    );
    assert!(
        rest.status.success(),
        "{}",
        String::from_utf8_lossy(&rest.stderr)
    );
    for bad in ["A", "B", "missing"] {
        let r = run(
            "bad",
            &["--group", "A", "--reference", "B", "--reference", bad],
        );
        assert!(!r.status.success());
        assert!(!d.join("bad").exists());
    }
}
