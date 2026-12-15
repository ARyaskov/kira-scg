use std::{
    fs,
    io::ErrorKind,
    path::{Path, PathBuf},
    process::Command,
    sync::atomic::{AtomicUsize, Ordering},
};

use serde_json::Value;

struct Fixture(PathBuf);

impl Fixture {
    fn new() -> Self {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let path = loop {
            let id = NEXT.fetch_add(1, Ordering::Relaxed);
            let path =
                std::env::temp_dir().join(format!("kira-geometry-{}-{id}", std::process::id()));
            match fs::create_dir(&path) {
                Ok(()) => break path,
                Err(error) if error.kind() == ErrorKind::AlreadyExists => continue,
                Err(error) => panic!("Failed to create {}: {error}", path.display()),
            }
        };
        fs::write(
            path.join("points.tsv"),
            "id\tPC1\tPC2\tPC3\nccc\t503\t0\t0\naaa\t100\t0\t1\nbbb\t250\t1\t0\nfff\t504\t10\t0\nddd\t101\t10\t1\neee\t251\t11\t0\n",
        ).unwrap();
        Self(path)
    }

    fn path(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }

    fn run(&self, command: &str, input: &str, out: &str, args: &[&str]) {
        let result = self
            .command(command, input, out)
            .args(args)
            .output()
            .unwrap();
        assert!(
            result.status.success(),
            "{command}: {}",
            String::from_utf8_lossy(&result.stderr)
        );
    }

    fn command(&self, command: &str, input: &str, out: &str) -> Command {
        let mut process = Command::new(env!("CARGO_BIN_EXE_kira-scg"));
        process
            .arg(command)
            .arg("--input")
            .arg(self.path(input))
            .arg("--out")
            .arg(self.path(out));
        process
    }

    fn json(&self, name: &str) -> Value {
        serde_json::from_reader(fs::File::open(self.path(name)).unwrap()).unwrap()
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

fn tsv(path: &Path) -> Vec<Vec<String>> {
    csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .has_headers(false)
        .from_path(path)
        .unwrap()
        .records()
        .map(|row| row.unwrap().iter().map(str::to_owned).collect())
        .collect()
}

const IDS: [&str; 6] = ["ccc", "aaa", "bbb", "fff", "ddd", "eee"];

#[test]
fn ranked_neighbors_to_csr_clusters_and_fuzzy_umap() {
    let fixture = Fixture::new();
    fixture.run(
        "neighbors",
        "points.tsv",
        "knn.json",
        &["--dims", "2:3", "--neighbors", "2"],
    );
    let knn = fixture.json("knn.json");
    assert_eq!(knn["ids"], serde_json::json!(IDS));
    assert_eq!(
        knn["indices"],
        serde_json::json!([1, 2, 0, 2, 0, 1, 4, 5, 3, 5, 3, 4])
    );
    assert_eq!(knn["distances"][0].as_f64(), Some(1.0));

    fixture.run("graph", "knn.json", "snn.json", &["--kind", "snn"]);
    let snn = fixture.json("snn.json");
    assert_eq!(snn["ids"], knn["ids"]);
    assert_eq!(snn["offsets"], serde_json::json!([0, 2, 4, 6, 8, 10, 12]));
    assert_eq!(snn["kind"], "snn");
    fixture.run(
        "cluster",
        "snn.json",
        "clusters.tsv",
        &["--method", "leiden", "--resolution", "0.5,1.0"],
    );
    let clusters = tsv(&fixture.path("clusters.tsv"));
    assert_eq!(clusters[0], ["barcode", "cluster_0.5", "cluster_1"]);
    assert_eq!(
        clusters[1..]
            .iter()
            .map(|row| row[0].as_str())
            .collect::<Vec<_>>(),
        IDS
    );
    assert_eq!(&clusters[1][1..], &clusters[2][1..]);
    assert_eq!(&clusters[2][1..], &clusters[3][1..]);
    assert_eq!(&clusters[4][1..], &clusters[6][1..]);
    assert_ne!(&clusters[1][1..], &clusters[4][1..]);

    fixture.run(
        "graph",
        "knn.json",
        "fuzzy.json",
        &["--kind", "fuzzy", "--neighbors", "3"],
    );
    let args = [
        "--source",
        "fuzzy",
        "--neighbors",
        "3",
        "--epochs",
        "30",
        "--seed",
        "28",
    ];
    fixture.run("umap", "fuzzy.json", "umap.tsv", &args);
    fixture.run("umap", "fuzzy.json", "umap-repeat.tsv", &args);
    fixture.run(
        "umap",
        "knn.json",
        "umap-from-ranks.tsv",
        &[
            "--source",
            "neighbors",
            "--neighbors",
            "3",
            "--epochs",
            "30",
            "--seed",
            "28",
        ],
    );
    let first = fs::read(fixture.path("umap.tsv")).unwrap();
    assert_eq!(first, fs::read(fixture.path("umap-repeat.tsv")).unwrap());
    assert_eq!(
        first,
        fs::read(fixture.path("umap-from-ranks.tsv")).unwrap()
    );
    let rows = tsv(&fixture.path("umap.tsv"));
    assert_eq!(rows[0], ["id", "UMAP1", "UMAP2"]);
    assert_eq!(
        rows[1..]
            .iter()
            .map(|row| row[0].as_str())
            .collect::<Vec<_>>(),
        IDS
    );
    assert!(rows[1..].iter().all(|row| {
        row[1..]
            .iter()
            .all(|x| x.parse::<f32>().unwrap().is_finite())
    }));
}

#[test]
fn tsne_and_malformed_inputs_follow_public_cli_contract() {
    let fixture = Fixture::new();
    fixture.run(
        "tsne",
        "points.tsv",
        "tsne.tsv",
        &[
            "--dims",
            "2,3",
            "--perplexity",
            "2",
            "--iterations",
            "35",
            "--exaggeration-iters",
            "8",
            "--learning-rate",
            "20",
        ],
    );
    let rows = tsv(&fixture.path("tsne.tsv"));
    assert_eq!(rows[0], ["id", "TSNE1", "TSNE2"]);
    assert_eq!(
        rows[1..]
            .iter()
            .map(|row| row[0].as_str())
            .collect::<Vec<_>>(),
        IDS
    );
    assert!(rows[1..].iter().all(|row| {
        row[1..]
            .iter()
            .all(|value| value.parse::<f32>().unwrap().is_finite())
    }));

    fixture.run(
        "neighbors",
        "points.tsv",
        "tsne-ranks.json",
        &[
            "--dims",
            "2,3",
            "--neighbors",
            "5",
            "--metric",
            "squared-euclidean",
        ],
    );
    fixture.run(
        "tsne",
        "tsne-ranks.json",
        "sparse-tsne.tsv",
        &[
            "--source",
            "neighbors",
            "--method",
            "barnes-hut",
            "--perplexity",
            "2",
            "--iterations",
            "35",
            "--exaggeration-iters",
            "8",
            "--learning-rate",
            "20",
        ],
    );
    assert_eq!(tsv(&fixture.path("sparse-tsne.tsv")).len(), 7);

    let original = fs::read(fixture.path("points.tsv")).unwrap();
    let invalid = fixture
        .command("neighbors", "points.tsv", "points.tsv")
        .arg("--neighbors=2")
        .output()
        .unwrap();
    assert!(!invalid.status.success());
    assert_eq!(fs::read(fixture.path("points.tsv")).unwrap(), original);

    let invalid_dims = fixture
        .command("neighbors", "points.tsv", "other.json")
        .args(["--neighbors", "2", "--dims", "3,2:3"])
        .output()
        .unwrap();
    assert!(!invalid_dims.status.success());
    assert!(!fixture.path("other.json").exists());

    fixture.run("neighbors", "points.tsv", "knn.json", &["--neighbors", "2"]);
    let mut malformed = fixture.json("knn.json");
    malformed["indices"][0] = serde_json::json!(1000);
    fs::write(
        fixture.path("bad.json"),
        serde_json::to_string(&malformed).unwrap(),
    )
    .unwrap();
    let invalid_shape = fixture
        .command("graph", "bad.json", "other.json")
        .output()
        .unwrap();
    assert!(!invalid_shape.status.success());
    assert!(String::from_utf8_lossy(&invalid_shape.stderr).contains("out of bounds"));
    assert!(!fixture.path("other.json").exists());
}
