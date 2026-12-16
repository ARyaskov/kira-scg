use std::{
    fs,
    path::{Path, PathBuf},
    process::{Command, Output},
};

struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Self {
        let path = std::env::temp_dir().join(format!("kira-map-{}-{name}", std::process::id()));
        fs::create_dir(&path).unwrap();
        Self(path)
    }

    fn run(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_kira-scg"))
            .current_dir(&self.0)
            .arg("map-query")
            .args(args)
            .output()
            .unwrap()
    }

    fn read(&self, path: &str) -> String {
        fs::read_to_string(self.0.join(path)).unwrap()
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

const COUNTS: [[u64; 5]; 8] = [
    [40, 3, 8, 2, 12],
    [46, 2, 10, 3, 8],
    [34, 6, 7, 3, 9],
    [32, 12, 5, 4, 11],
    [5, 31, 2, 14, 9],
    [7, 42, 3, 8, 7],
    [3, 37, 6, 12, 11],
    [2, 32, 7, 10, 9],
];

fn write_mex(path: &Path, prefix: &str, gene_order: &[usize], cell_order: &[usize]) {
    fs::create_dir(path).unwrap();
    let mut matrix = format!(
        "%%MatrixMarket matrix coordinate integer general\n{} {} {}\n",
        gene_order.len(),
        cell_order.len(),
        gene_order.len() * cell_order.len()
    );
    let genes: String = gene_order
        .iter()
        .map(|i| format!("G{i}\tfeature{i}\tGene Expression\n"))
        .collect();
    let cells: String = cell_order
        .iter()
        .map(|i| format!("{prefix}{i}\n"))
        .collect();
    for (col, &i) in cell_order.iter().enumerate() {
        for (row, &gene) in gene_order.iter().enumerate() {
            matrix.push_str(&format!("{} {} {}\n", row + 1, col + 1, COUNTS[i][gene]));
        }
    }
    fs::write(path.join("matrix.mtx"), matrix).unwrap();
    fs::write(path.join("features.tsv"), genes).unwrap();
    fs::write(path.join("barcodes.tsv"), cells).unwrap();
}

fn fixture(f: &Scratch) {
    write_mex(
        &f.0.join("reference"),
        "r",
        &[0, 1, 2, 3, 4],
        &[0, 1, 2, 3, 4, 5, 6, 7],
    );
    write_mex(
        &f.0.join("query"),
        "q",
        &[4, 0, 3, 1, 2],
        &[4, 2, 7, 0, 5, 1, 6, 3],
    );
    let mut metadata = String::from("id\tlabel\tdose\n");
    let mut umap = String::from("id\tx\ty\n");
    for cell in (0..8).rev() {
        let label = if cell < 4 { "first" } else { "second" };
        metadata.push_str(&format!("r{cell}\t{label}\t{}\n", cell * 10));
        let x = if cell < 4 { -10.0 } else { 10.0 };
        umap.push_str(&format!("r{cell}\t{x}\t{}\n", cell % 4));
    }
    fs::write(f.0.join("metadata.tsv"), metadata).unwrap();
    fs::write(f.0.join("coordinates.tsv"), umap).unwrap();
}

fn check_output(out: Output) {
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
}

#[test]
fn anchors_transfer_values_and_project_into_a_fixed_reference() {
    let f = Scratch::new("projection");
    fixture(&f);
    for method in ["rpca", "cca"] {
        check_output(f.run(&[
            "--reference",
            "reference",
            "--query",
            "query",
            "--method",
            method,
            "--reference-metadata",
            "metadata.tsv",
            "--reference-umap",
            "coordinates.tsv",
            "--save-reference",
            &format!("{method}.json"),
            "--categorical",
            "label",
            "--continuous",
            "dose",
            "--dimensions",
            "3",
            "--anchor-k",
            "1",
            "--transfer-k",
            "1",
            "--umap-neighbors",
            "2",
            "--out-dir",
            method,
        ]));
        let labels = f.read(&format!("{method}/predictions.tsv"));
        assert_eq!(
            labels.lines().next().unwrap(),
            "id\tlabel\tlabel_score\tdose"
        );
        let projection = f.read(&format!("{method}/umap.tsv"));
        for (row, projection) in labels.lines().skip(1).zip(projection.lines().skip(1)) {
            let col: Vec<_> = row.split('\t').collect();
            let coordinates: Vec<_> = projection.split('\t').collect();
            let cell: usize = col[0].trim_start_matches('q').parse().unwrap();
            assert_eq!(col[1], if cell < 4 { "first" } else { "second" });
            assert_eq!(col[2], "1");
            assert_eq!(col[3].parse::<usize>().unwrap(), cell * 10);
            assert_eq!(coordinates[0], col[0]);
            let x = coordinates[1].parse::<f64>().unwrap();
            assert_eq!(x.is_sign_negative(), cell < 4);
        }
        assert_eq!(labels.lines().count(), 9);
        assert_eq!(projection.lines().count(), 9);
        let reference_positions = f.read(&format!("{method}/reference-umap.tsv"));
        assert_eq!(reference_positions.lines().nth(1).unwrap(), "r0\t-10\t0");
        assert_eq!(reference_positions.lines().last().unwrap(), "r7\t10\t3");

        let replay = format!("{method}-replay");
        check_output(f.run(&[
            "--reference-model",
            &format!("{method}.json"),
            "--query",
            "query",
            "--method",
            method,
            "--categorical",
            "label",
            "--continuous",
            "dose",
            "--dimensions",
            "3",
            "--anchor-k",
            "1",
            "--transfer-k",
            "1",
            "--umap-neighbors",
            "2",
            "--out-dir",
            &replay,
        ]));
        for file in [
            "anchors.tsv",
            "embeddings.tsv",
            "predictions.tsv",
            "umap.tsv",
            "features.tsv",
        ] {
            assert_eq!(
                f.read(&format!("{method}/{file}")),
                f.read(&format!("{replay}/{file}"))
            );
        }
    }
}

#[test]
fn duplicate_reference_metadata_and_missing_bundle_features_fail_before_output() {
    let f = Scratch::new("invalid");
    fixture(&f);
    let original = f.read("reference/matrix.mtx");
    let collision = f.run(&[
        "--reference",
        "reference",
        "--query",
        "query",
        "--save-reference",
        "reference/matrix.mtx",
        "--out-dir",
        "collision",
    ]);
    assert!(!collision.status.success());
    assert_eq!(original, f.read("reference/matrix.mtx"));
    assert!(!f.0.join("collision").exists());
    let reference_metadata = f.0.join("metadata.tsv");
    let mut metadata = f.read("metadata.tsv");
    metadata.push_str("r0\tfirst\t0\n");
    fs::write(reference_metadata, metadata).unwrap();
    let bad = f.run(&[
        "--reference",
        "reference",
        "--query",
        "query",
        "--reference-metadata",
        "metadata.tsv",
        "--categorical",
        "label",
        "--out-dir",
        "invalid",
    ]);
    assert!(!bad.status.success());
    assert!(String::from_utf8_lossy(&bad.stderr).contains("duplicate reference cell"));
    assert!(!f.0.join("invalid/embeddings.tsv").exists());

    check_output(f.run(&[
        "--reference",
        "reference",
        "--query",
        "query",
        "--save-reference",
        "reference.json",
        "--out-dir",
        "valid",
    ]));
    write_mex(
        &f.0.join("incomplete"),
        "q",
        &[0, 1, 2],
        &[0, 1, 2, 3, 4, 5, 6, 7],
    );
    let missing = f.run(&[
        "--reference-model",
        "reference.json",
        "--query",
        "incomplete",
        "--out-dir",
        "bad-bundle",
    ]);
    assert!(!missing.status.success());
    assert!(
        String::from_utf8_lossy(&missing.stderr).contains("missing prepared reference RNA feature")
    );
    assert!(!f.0.join("bad-bundle/embeddings.tsv").exists());
}
