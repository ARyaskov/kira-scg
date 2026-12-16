use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::sync::atomic::{AtomicU64, Ordering};

struct Fixture(PathBuf);

impl Fixture {
    fn new(field: &str, cells: &[&[u64]], genes: &[(&str, &str)]) -> Self {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        let id = NEXT.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!("kira-sct-{}-{id}", std::process::id()));
        fs::create_dir(&path).unwrap();
        let input = path.join("input");
        fs::create_dir(&input).unwrap();
        let mut entries = String::new();
        let mut nnz = 0;
        for (cell, counts) in cells.iter().enumerate() {
            for (gene, &count) in counts.iter().enumerate() {
                if count > 0 {
                    entries.push_str(&format!("{} {} {count}\n", gene + 1, cell + 1));
                    nnz += 1;
                }
            }
        }
        fs::write(
            input.join("matrix.mtx"),
            format!(
                "%%MatrixMarket matrix coordinate {field} general\n{} {} {nnz}\n{entries}",
                genes.len(),
                cells.len()
            ),
        )
        .unwrap();
        let annotation: String = genes
            .iter()
            .map(|(id, kind)| format!("{id}\t{id}\t{kind}\n"))
            .collect();
        fs::write(input.join("features.tsv"), annotation).unwrap();
        let barcodes: String = (1..=cells.len()).map(|i| format!("cell{i}\n")).collect();
        fs::write(input.join("barcodes.tsv"), barcodes).unwrap();
        Self(path)
    }

    fn run(&self, options: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_kira-scg"))
            .arg("sct")
            .arg("--input")
            .arg(self.0.join("input"))
            .arg("--out")
            .arg(self.0.join("results"))
            .args(options)
            .output()
            .unwrap()
    }

    fn read(&self, file: &str) -> String {
        fs::read_to_string(self.0.join("results").join(file)).unwrap()
    }

    fn results(&self) -> PathBuf {
        self.0.join("results")
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

const RNA: &str = "Gene Expression";

fn close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "got {actual}, expected {expected}"
    );
}

fn success(output: Output) {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

fn failure(output: Output, message: &str, path: &Path) {
    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains(message), "{stderr}");
    assert!(!path.exists());
}

#[test]
fn offset_nb_models_and_centered_residual_pca_match_analytic_fixture() {
    let fixture = Fixture::new(
        "integer",
        &[
            &[8, 0, 2, 1000],
            &[8, 0, 2, 0],
            &[8, 0, 2, 0],
            &[0, 8, 2, 0],
            &[0, 8, 2, 0],
            &[0, 8, 2, 0],
        ],
        &[
            ("left", RNA),
            ("right", RNA),
            ("steady", RNA),
            ("adt", "Antibody Capture"),
        ],
    );
    success(fixture.run(&[
        "--min-cells",
        "1",
        "--hvg",
        "2",
        "--clip",
        "10",
        "--pca-components",
        "1",
    ]));
    let models = fixture.read("genes.tsv");
    let row = |id| {
        models
            .lines()
            .skip(1)
            .map(|line| line.split('\t').collect::<Vec<_>>())
            .find(|fields| fields[0] == id)
            .unwrap()
    };
    // Base R uniroot of the size score using digamma(y + theta) - digamma(theta).
    let overdispersion: f64 = 2.873_471_475_309_98;
    let expected = 4.0 / (4.0 + 16.0 * overdispersion).sqrt();
    for id in ["left", "right"] {
        let model = row(id);
        let number = |index: usize| model[index].parse().unwrap();
        close(number(3), 4.0, 1e-12);
        close(number(4), 0.4_f64.ln(), 1e-12);
        close(number(5), overdispersion, 1e-12);
        close(number(6), overdispersion, 1e-12);
        close(number(7), 0.0, 1e-12);
        close(number(8), expected.powi(2) * 6.0 / 5.0, 1e-12);
    }
    assert_eq!(row("steady")[6], "0.0");
    assert!(!models.contains("adt"));
    let residuals = fixture.read("residuals.tsv");
    assert_eq!(
        residuals.lines().next().unwrap(),
        "gene_id\tcell1\tcell2\tcell3\tcell4\tcell5\tcell6"
    );
    assert_eq!(residuals.lines().count(), 3);
    for line in residuals.lines().skip(1) {
        let (id, values) = line.split_once('\t').unwrap();
        for (cell, value) in values.split('\t').enumerate() {
            let sign = if (id == "left") == (cell < 3) {
                1.0
            } else {
                -1.0
            };
            close(value.parse().unwrap(), sign * expected, 1e-12);
        }
    }
    let embeddings = fixture.read("embeddings.tsv");
    assert_eq!(embeddings.lines().next().unwrap(), "id\tPC1");
    let mut sum = 0.0;
    for (cell, line) in embeddings.lines().skip(1).enumerate() {
        let (barcode, score) = line.split_once('\t').unwrap();
        assert_eq!(barcode, format!("cell{}", cell + 1));
        let score: f64 = score.parse().unwrap();
        close(score.abs(), expected * 2.0_f64.sqrt(), 1e-6);
        sum += score;
    }
    close(sum, 0.0, 1e-6);
    let pca: serde_json::Value = serde_json::from_str(&fixture.read("pca.json")).unwrap();
    close(
        pca["explained_variance_ratio"][0].as_f64().unwrap(),
        1.0,
        1e-6,
    );
}

#[test]
fn depth_offset_clips_before_centering_and_rejects_noncount_input() {
    let fixture = Fixture::new(
        "real",
        &[&[1, 9], &[2, 18], &[0, 10], &[3, 7]],
        &[("probe", RNA), ("background", RNA)],
    );
    failure(
        fixture.run(&["--min-cells", "1"]),
        "requires raw integer UMI counts",
        &fixture.results(),
    );
    success(fixture.run(&[
        "--coerce-integral-counts",
        "--min-cells",
        "1",
        "--min-variance",
        "4",
        "--clip",
        "0.2",
    ]));
    let residuals = fixture.read("residuals.tsv");
    let row = residuals
        .lines()
        .find_map(|line| line.strip_prefix("probe\t"))
        .unwrap();
    let table = fixture.read("genes.tsv");
    let values: Vec<_> = table.lines().nth(1).unwrap().split('\t').collect();
    // The HVG variance uses a separate sqrt(n) cap, independent of --clip.
    close(values[9].parse().unwrap(), 1.22 / 3.0, 1e-12);
    // Poisson MLE: six counts divided by fifty RNA UMIs. The fitted means
    // are [1.2, 2.4, 1.2, 1.2], and the variance floor gives unclipped
    // residuals [-0.1, -0.2, -0.6, 0.9]. The clipped mean is -0.075.
    for (value, expected) in row.split('\t').zip([-0.025, -0.125, -0.125, 0.275]) {
        close(value.parse().unwrap(), expected, 1e-12);
    }
}

#[test]
fn invalid_depth_and_memory_fail_without_publishing_results() {
    let empty = Fixture::new(
        "integer",
        &[&[1, 0], &[0, 10]],
        &[("g", RNA), ("adt", "Antibody Capture")],
    );
    failure(
        empty.run(&["--min-cells", "1"]),
        "cell cell2 has zero RNA library size",
        &empty.results(),
    );
    let limited = Fixture::new("integer", &[&[1], &[1]], &[("g", RNA)]);
    failure(
        limited.run(&["--memory-mib", "0"]),
        "exceeds --memory-mib",
        &limited.results(),
    );
    failure(limited.run(&[]), "no RNA genes meet", &limited.results());
}

#[test]
fn negative_binomial_intercept_satisfies_offset_likelihood_score() {
    let fixture = Fixture::new(
        "integer",
        &[&[8, 2], &[0, 40], &[12, 8], &[0, 30], &[10, 5], &[0, 25]],
        &[("probe", RNA), ("background", RNA)],
    );
    success(fixture.run(&["--min-cells", "1"]));
    let models = fixture.read("genes.tsv");
    let probe: Vec<_> = models
        .lines()
        .find(|line| line.starts_with("probe\t"))
        .unwrap()
        .split('\t')
        .collect();
    let rate = probe[4].parse::<f64>().unwrap().exp();
    let overdispersion = probe[6].parse::<f64>().unwrap();
    // Independent base R median and uniroot calculation under the same model.
    close(overdispersion, 1.907_760_770_384_768, 1e-12);
    close(rate, 0.333_541_946_942_784_2, 1e-10);
    let depths = [10.0, 40.0, 20.0, 30.0, 15.0, 25.0];
    let observed = [8.0, 0.0, 12.0, 0.0, 10.0, 0.0];
    let score: f64 = depths
        .into_iter()
        .zip(observed)
        .map(|(depth, count)| {
            let mean = rate * depth;
            (count - mean) / (1.0 + overdispersion * mean)
        })
        .sum();
    close(score, 0.0, 1e-8);
}

#[test]
fn saved_models_recorrect_to_minimum_observed_median_and_align_by_feature_id() {
    let a = Fixture::new(
        "integer",
        &[&[1, 9], &[2, 8]],
        &[("probe", RNA), ("background", RNA)],
    );
    let b = Fixture::new(
        "integer",
        &[&[15, 5], &[13, 7]],
        &[("background", RNA), ("probe", RNA)],
    );
    fs::write(b.0.join("input/barcodes.tsv"), "query1\nquery2\n").unwrap();
    for fixture in [&a, &b] {
        success(fixture.run(&[
            "--min-cells",
            "1",
            "--hvg",
            "1",
            "--clip",
            "0.01",
            "--min-variance",
            "100",
        ]));
    }
    assert_eq!(
        a.read("corrected/matrix.mtx"),
        "%%MatrixMarket matrix coordinate integer general\n2 2 4\n1 1 1\n2 1 9\n1 2 2\n2 2 8\n"
    );
    let manifest = a.0.join("manifest.json");
    let pair = |fixture: &Fixture| {
        serde_json::json!({
            "input": fixture.0.join("input"),
            "model": fixture.results().join("model.json")
        })
    };
    let write_manifest = |value| fs::write(&manifest, serde_json::to_vec(&value).unwrap()).unwrap();
    write_manifest(serde_json::json!([pair(&a), pair(&b)]));
    let recorrect = |out: &Path| {
        Command::new(env!("CARGO_BIN_EXE_kira-scg"))
            .args(["sct", "--recorrect"])
            .arg(&manifest)
            .arg("--out")
            .arg(out)
            .output()
            .unwrap()
    };
    let out = a.0.join("recorrected");
    success(recorrect(&out));
    let read = |relative: &str| fs::read_to_string(out.join(relative)).unwrap();
    assert_eq!(
        read("corrected/barcodes.tsv"),
        "cell1\ncell2\nquery1\nquery2\n"
    );
    assert_eq!(
        read("corrected/features.tsv"),
        "probe\tprobe\tGene Expression\nbackground\tbackground\tGene Expression\n"
    );
    // Batch B has Poisson means (6, 14) at depth 20 and (3, 7) at depth 10.
    // The deviations of one count are scaled by sqrt(1/2) before rounding.
    assert_eq!(
        read("corrected/matrix.mtx"),
        "%%MatrixMarket matrix coordinate integer general\n2 4 8\n1 1 1\n2 1 9\n1 2 2\n2 2 8\n2 3 8\n1 3 2\n2 4 6\n1 4 4\n"
    );
    let log1p = read("corrected/log1p.mtx");
    let normalized = log1p.lines().find_map(|s| s.strip_prefix("1 3 ")).unwrap();
    close(normalized.parse().unwrap(), 2.0_f64.ln_1p(), 1e-12);
    let summary: serde_json::Value = serde_json::from_str(&read("summary.json")).unwrap();
    assert_eq!(summary["correction_depth"].as_f64(), Some(10.0));

    let rejected = a.0.join("rejected");
    write_manifest(serde_json::json!([pair(&a), pair(&a)]));
    failure(recorrect(&rejected), "globally unique barcodes", &rejected);
    write_manifest(serde_json::json!([pair(&a), pair(&b)]));
    fs::write(
        b.0.join("input/features.tsv"),
        "background\tbackground\nother\tother\n",
    )
    .unwrap();
    failure(recorrect(&rejected), "features do not match", &rejected);

    let model_path = a.results().join("model.json");
    let mut model: serde_json::Value = serde_json::from_str(&a.read("model.json")).unwrap();
    model["schema_version"] = serde_json::json!(2);
    fs::write(model_path, serde_json::to_vec(&model).unwrap()).unwrap();
    failure(recorrect(&rejected), "unsupported SCT model", &rejected);
}
