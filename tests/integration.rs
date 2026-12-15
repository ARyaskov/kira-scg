use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

struct Fixture(PathBuf);

impl Fixture {
    fn new() -> Self {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let nonce = NEXT.fetch_add(1, Ordering::Relaxed);
        let root =
            std::env::temp_dir().join(format!("kira-integration-{}-{nonce}", std::process::id()));
        fs::create_dir(&root).unwrap();
        Self(root)
    }

    fn put(&self, name: &str, contents: &str) {
        fs::write(self.0.join(name), contents).unwrap();
    }

    fn command(&self, out: &str) -> Command {
        let mut command = Command::new(env!("CARGO_BIN_EXE_kira-scg"));
        command
            .args(["integrate", "--reference-batch", "ref", "--input"])
            .arg(self.0.join("coordinates.tsv"))
            .arg("--metadata")
            .arg(self.0.join("metadata.tsv"))
            .arg("--out-dir")
            .arg(self.0.join(out));
        command
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

fn rows(path: &Path) -> BTreeMap<(String, String), Vec<String>> {
    csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(path)
        .unwrap()
        .records()
        .map(|record| {
            let record = record.unwrap();
            (
                (record[0].to_owned(), record[1].to_owned()),
                record.iter().skip(2).map(str::to_owned).collect(),
            )
        })
        .collect()
}

fn key(batch: &str, id: &str) -> (String, String) {
    (batch.to_owned(), id.to_owned())
}

#[test]
fn public_integration_corrects_multiple_batches_and_rejects_an_unsupported_cell() {
    let fixture = Fixture::new();
    let mut coordinates = String::from("batch_id\tcell_id\tPC1\tPC2\n");
    let mut metadata = String::from("batch_id\tcell_id\tlabel\nq1\tcell0\twrong\n");
    for row in [4, 2, 5, 0, 3, 1] {
        let position = if row < 3 { row } else { row + 27 };
        let label = if row < 3 { "TypeA" } else { "TypeB" };
        for (batch, offset) in [("q2", -3), ("ref", 0), ("q1", 4)] {
            coordinates.push_str(&format!("{batch}\tcell{row}\t{position}\t{offset}\n"));
        }
        metadata.push_str(&format!("ref\tcell{row}\t{label}\n"));
    }
    coordinates.push_str("q1\tnovel\t300\t30\n");
    fixture.put("coordinates.tsv", &coordinates);
    fixture.put("metadata.tsv", &metadata);

    let result = fixture.command("out").output().unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );

    let output = fixture.0.join("out");
    let corrected = rows(&output.join("embeddings.tsv"));
    let calls = rows(&output.join("labels.tsv"));
    assert_eq!(corrected.len(), 19);
    assert_eq!(calls.len(), 19);
    for row in 0..6 {
        let id = format!("cell{row}");
        let position = if row < 3 { row } else { row + 27 };
        let expected = [position.to_string(), "0".to_owned()];
        let label = if row < 3 { "TypeA" } else { "TypeB" };
        assert_eq!(corrected[&key("ref", &id)], expected);
        assert_eq!(calls[&key("ref", &id)], [label, "1.0", "reference"]);
        for batch in ["q1", "q2"] {
            let cell = key(batch, &id);
            assert_eq!(corrected[&cell], expected);
            assert_eq!(calls[&cell][0], label);
            assert!((0.65..1.0).contains(&calls[&cell][1].parse::<f64>().unwrap()));
            assert_eq!(calls[&cell][2], "transferred");
        }
    }
    assert_eq!(corrected[&key("q1", "novel")], ["300", "30"]);
    assert_eq!(calls[&key("q1", "novel")], ["", "0.0", "no_anchor_support"]);

    // The geometry companion supports the existing geometry CLI without a join.
    let geometry = Command::new(env!("CARGO_BIN_EXE_kira-scg"))
        .args(["neighbors", "--neighbors", "2", "--input"])
        .arg(output.join("geometry.tsv"))
        .arg("--out")
        .arg(output.join("neighbors.json"))
        .output()
        .unwrap();
    assert!(
        geometry.status.success(),
        "{}",
        String::from_utf8_lossy(&geometry.stderr)
    );
    let graph: serde_json::Value =
        serde_json::from_reader(fs::File::open(output.join("neighbors.json")).unwrap()).unwrap();
    let ids = graph["ids"].as_array().unwrap();
    assert_eq!(ids.len(), 19);
    assert!(ids.contains(&serde_json::json!("3:refcell0")));
    assert!(ids.contains(&serde_json::json!("2:q1cell0")));

    let strict = fixture
        .command("strict")
        .args(["--min-confidence", "0.95"])
        .output()
        .unwrap();
    assert!(
        strict.status.success(),
        "{}",
        String::from_utf8_lossy(&strict.stderr)
    );
    let strict = rows(&fixture.0.join("strict/labels.tsv"));
    assert_eq!(strict[&key("q1", "cell0")][0], "");
    assert_eq!(strict[&key("q1", "cell0")][2], "low_confidence");
}

#[test]
fn public_integration_rejects_invalid_compound_joins_before_writing() {
    let fixture = Fixture::new();
    fixture.put(
        "coordinates.tsv",
        "batch_id\tcell_id\tPC1\nref\ta\t0\nquery\ta\t1\n",
    );
    fixture.put(
        "metadata.tsv",
        "batch_id\tcell_id\tlabel\nref\ta\tTypeA\nmissing\ta\tTypeA\n",
    );
    let result = fixture.command("out").output().unwrap();
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("unknown cell key"));
    assert!(!fixture.0.join("out").exists());

    fixture.put(
        "coordinates.tsv",
        "batch_id\tcell_id\tPC1\nref\ta\t0\nquery\ta\t1\nquery\ta\t2\n",
    );
    let result = fixture.command("out").output().unwrap();
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("duplicate cell key"));
    assert!(!fixture.0.join("out").exists());
}

#[test]
fn separated_pair_is_supported_even_when_the_vote_window_spans_a_larger_class() {
    let fixture = Fixture::new();
    let mut coordinates = String::from("batch_id\tcell_id\tx\nquery\ta\t0\n");
    let mut metadata = String::from("batch_id\tcell_id\tlabel\n");
    // With either rare cell left out, the only peer is closer than every
    // other class, but 14 distant votes would outnumber the single peer.
    for i in 0..18 {
        let x = if i < 2 {
            i as f64
        } else {
            4.0 + i as f64 / 20.0
        };
        let class = if i < 2 { "pair" } else { "cloud" };
        coordinates.push_str(&format!("ref\tc{i}\t{x}\n"));
        metadata.push_str(&format!("ref\tc{i}\t{class}\n"));
    }
    fixture.put("coordinates.tsv", &coordinates);
    fixture.put("metadata.tsv", &metadata);
    assert!(fixture.command("out").status().unwrap().success());
    let calls = rows(&fixture.0.join("out/labels.tsv"));
    assert_eq!(calls[&key("query", "a")], ["pair", "0.75", "transferred"]);
}

#[test]
fn local_voting_preserves_coincident_conflicts_and_rejects_singletons() {
    for (idx, label, status) in [(0, "B", "ambiguous_vote"), (1, "A", "uncalibrated_label")] {
        let fixture = Fixture::new();
        fixture.put(
            "coordinates.tsv",
            &format!("batch_id\tcell_id\tx\nref\ta\t0\nref\tb\t{idx}\nref\tc\t3\nquery\ta\t0\n"),
        );
        fixture.put(
            "metadata.tsv",
            &format!("batch_id\tcell_id\tlabel\nref\tc\tA\nref\tb\t{label}\nref\ta\tC\n"),
        );
        assert!(fixture.command("out").status().unwrap().success());
        let calls = rows(&fixture.0.join("out/labels.tsv"));
        assert_eq!(calls[&key("query", "a")], ["", "0.0", status]);
    }
}
