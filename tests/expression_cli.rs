use std::{
    fs,
    path::{Path, PathBuf},
    process::Command,
    sync::atomic::{AtomicU64, Ordering},
    time::{SystemTime, UNIX_EPOCH},
};

struct Fixture {
    directory: PathBuf,
    input: PathBuf,
}

impl Fixture {
    fn new() -> Self {
        static UNIQUE: AtomicU64 = AtomicU64::new(0);
        let serial = UNIQUE.fetch_add(1, Ordering::Relaxed);
        let nonce = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let directory = std::env::temp_dir().join(format!(
            "kira-stages-{}-{nonce}-{serial}",
            std::process::id()
        ));
        fs::create_dir(&directory).unwrap();
        fs::write(directory.join("config.json"),r#"{"feature_ids":["ENSG000003","ENSG000002"],"components":2,"filter":{"initial_min_genes":1,"initial_min_cells":1,"min_genes":0,"max_mt":1.0}}"#).unwrap();
        let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/clean_10x");
        Self { directory, input }
    }

    fn run(&self, stage: &str, input: &Path, output: &str, args: &[&str]) {
        let result = Command::new(env!("CARGO_BIN_EXE_kira-scg"))
            .arg(stage)
            .arg("--input")
            .arg(input)
            .arg("--out")
            .arg(self.directory.join(output))
            .args(args)
            .output()
            .unwrap();
        assert!(
            result.status.success(),
            "{stage} failed: {}",
            String::from_utf8_lossy(&result.stderr)
        );
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.directory).unwrap();
    }
}

#[test]
fn scaling_projection_checkpoint_and_annotation_reuse_aligned_ids() {
    let f = Fixture::new();
    let config = f.directory.join("config.json");
    let common = ["--config", config.to_str().unwrap()];
    f.run("scale", &f.input, "scale", &common);
    let tab = fs::read_to_string(f.directory.join("scale/scaling.tsv")).unwrap();
    assert_eq!(
        tab.lines().nth(1).unwrap().split('\t').next(),
        Some("ENSG000003")
    );
    assert_eq!(
        tab.lines().nth(2).unwrap().split('\t').next(),
        Some("ENSG000002")
    );
    assert!(!f.directory.join("scale/embeddings.tsv").exists());

    f.run(
        "scale",
        &f.input,
        "regression",
        &[common[0], common[1], "--regress", "n_counts"],
    );
    let diagnostics: serde_json::Value =
        serde_json::from_slice(&fs::read(f.directory.join("regression/diagnostics.json")).unwrap())
            .unwrap();
    assert_eq!(diagnostics["regression"]["effective_rank"], 2);

    f.run(
        "pca",
        &f.input,
        "projection",
        &[common[0], common[1], "--checkpoint", "--no-h5ad"],
    );
    let checkpoint = f.directory.join("projection/projection.bin");
    f.run(
        "pca",
        &f.input,
        "resumed",
        &[
            common[0],
            common[1],
            "--resume",
            checkpoint.to_str().unwrap(),
            "--no-h5ad",
        ],
    );
    let embedded = fs::read_to_string(f.directory.join("projection/embeddings.tsv")).unwrap();
    assert_eq!(embedded.lines().next(), Some("id\tPC1\tPC2"));
    assert_eq!(
        embedded.lines().nth(1).unwrap().split('\t').next(),
        Some("cell-1")
    );
    assert_eq!(
        fs::read_to_string(f.directory.join("resumed/embeddings.tsv")).unwrap(),
        embedded
    );

    let metadata = f.directory.join("metadata.tsv");
    let signatures = f.directory.join("signatures.tsv");
    fs::write(
        &metadata,
        "barcode\tpopulation\ncell-3\tBlue\ncell-1\tRed\ncell-4\tBlue\ncell-2\tRed\n",
    )
    .unwrap();
    fs::write(
        &signatures,
        "label\tgene\tweight\tmin_evidence\nType A\tGeneA\t1\t1\nType B\tGeneC\t1\t1\n",
    )
    .unwrap();
    f.run(
        "annotate",
        &f.input,
        "annotation",
        &[
            "--metadata",
            metadata.to_str().unwrap(),
            "--cluster-key",
            "population",
            "--signatures",
            signatures.to_str().unwrap(),
        ],
    );
    let annotation = fs::read_to_string(f.directory.join("annotation/annotations.tsv")).unwrap();
    assert!(
        annotation
            .lines()
            .nth(1)
            .unwrap()
            .starts_with("cell-1\tRed\tType A\t")
    );
    assert!(
        annotation
            .lines()
            .nth(3)
            .unwrap()
            .starts_with("cell-3\tBlue\tType B\t")
    );
}

#[cfg(feature = "hdf5-io")]
#[test]
fn validates_persisted_pca_and_renders_readback_plots() {
    let f = Fixture::new();
    let config = f.directory.join("config.json");
    f.run(
        "pca",
        &f.input,
        "projection",
        &["--config", config.to_str().unwrap()],
    );
    let h5ad = f.directory.join("projection/projection.h5ad");
    {
        let native = hdf5::File::open(&h5ad).unwrap();
        let hvg = native
            .dataset("uns/pca/params/use_highly_variable")
            .unwrap()
            .read_scalar::<bool>()
            .unwrap();
        assert!(!hvg);
        let loadings = native
            .dataset("varm/PCs")
            .unwrap()
            .read_raw::<f32>()
            .unwrap();
        let tsv = fs::read_to_string(f.directory.join("projection/loadings.tsv")).unwrap();
        for (line, gene) in tsv.lines().skip(1).zip([2, 1]) {
            let selected: Vec<f32> = line
                .split('\t')
                .skip(1)
                .map(|v| v.parse().unwrap())
                .collect();
            assert_eq!(selected, &loadings[gene * 2..gene * 2 + 2]);
        }
    }
    f.run("validate", &h5ad, "validation", &[]);
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(f.directory.join("validation/validation.json")).unwrap())
            .unwrap();
    assert_eq!(report["status"], "passed");
    assert_eq!(report["cells"], 4);
    assert_eq!(report["pca"], serde_json::json!([4, 2]));
    #[cfg(feature = "plots")]
    {
        f.run("plot", &h5ad, "figures", &["--plots", "svg"]);
        assert!(f.directory.join("figures/qc_violin.svg").is_file());
        assert!(f.directory.join("figures/pca.svg").is_file());
    }
}

#[test]
fn stability_uses_only_qc_probes_and_keeps_the_complete_cell_axis() {
    let fixture = Fixture::new();
    let input = fixture.directory.join("counts");
    fs::create_dir(&input).unwrap();
    fs::write(input.join("genes.tsv"), "x\tG1\ny\tG2\nz\tG3\n").unwrap();
    let config = fixture.directory.join("config.json");
    fs::write(&config,r#"{"feature_ids":["x","y","z"],"components":2,"neighbors":{"k":4,"dimensions":[0,1]},"filter":{"initial_min_genes":1,"initial_min_cells":1,"min_genes":0,"max_mt":1.0}}"#).unwrap();
    for n in [12, 40] {
        let mut matrix = format!(
            "%%MatrixMarket matrix coordinate integer general\n3 {n} {}\n",
            3 * n
        );
        let mut ids = String::new();
        for i in 1..=n {
            ids.push_str(&format!("cell{i}\n"));
            for gene in 1..=3 {
                let count = 1 + (gene * i) % 7 + if gene == 1 + i % 3 { 3 * i } else { 0 };
                matrix.push_str(&format!("{gene} {i} {count}\n"));
            }
        }
        fs::write(input.join("barcodes.tsv"), &ids).unwrap();
        fs::write(input.join("matrix.mtx"), matrix).unwrap();
        let dest = format!("run{n}");
        fixture.run(
            "analyze",
            &input,
            &dest,
            &[
                "--config",
                config.to_str().unwrap(),
                "--stable-clustering",
                "--random-starts",
                "3",
                "--no-markers",
                "--no-h5ad",
                "--no-umap",
            ],
        );
        let root = fixture.directory.join(dest);
        let summary: serde_json::Value =
            serde_json::from_slice(&fs::read(root.join("clustering/summary.json")).unwrap())
                .unwrap();
        let item = &summary[0];
        let chosen = item["selected_start"].as_u64().unwrap() as usize;
        let starts = item["starts"].as_array().unwrap();
        let metric = if n == 12 {
            assert!(item.get("mean_agreement").is_none());
            starts
                .iter()
                .map(|x| x["objective_value"].as_f64().unwrap())
                .collect::<Vec<_>>()
        } else {
            item["mean_agreement"]
                .as_array()
                .unwrap()
                .iter()
                .map(|x| x.as_f64().unwrap())
                .collect()
        };
        assert_eq!(metric.len(), 3);
        assert!(metric.iter().all(|&x| x <= metric[chosen]));
        assert_eq!(item["objective_value"], starts[chosen]["objective_value"]);
        let clusters = fs::read_to_string(root.join("clustering/clusters.tsv")).unwrap();
        assert!(
            clusters
                .lines()
                .skip(1)
                .map(|line| line.split_once('\t').unwrap().0)
                .eq(ids.lines())
        );
    }
}
