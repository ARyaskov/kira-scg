use std::{
    fs,
    path::{Path, PathBuf},
    process::{Command, Output},
    sync::atomic::{AtomicUsize, Ordering},
};

struct Temp(PathBuf);

impl Temp {
    fn new() -> Self {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        loop {
            let n = NEXT.fetch_add(1, Ordering::Relaxed);
            let path = std::env::temp_dir().join(format!("kira-sketch-{}-{n}", std::process::id()));
            match fs::create_dir(&path) {
                Ok(()) => return Self(path),
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => panic!("cannot create fixture directory: {e}"),
            }
        }
    }

    fn path(&self, child: &str) -> PathBuf {
        self.0.join(child)
    }

    fn run(&self, command: &str, input: &str, out: &str, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_kira-scg"))
            .args(["sketch", command, "--input"])
            .arg(self.path(input))
            .arg("--out")
            .arg(self.path(out))
            .args(args)
            .output()
            .unwrap()
    }
}

impl Drop for Temp {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn success(output: Output) {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

fn write_mex(input: &Path, reversed: bool) {
    fs::create_dir(input).unwrap();
    let mut counts = Vec::new();
    let mut cells = String::new();
    let mut genes = String::new();
    for gene in 1..=12 {
        genes.push_str(&format!("gene{gene}\tGene{gene}\tGene Expression\n"));
    }
    for cell in 1..=48 {
        cells.push_str(&format!("cell{cell}\n"));
        for gene in 1..=12 {
            let base = 1 + ((gene * 37 + 17 * cell + cell * cell) % 11);
            let value = if (gene - 1) / 4 == (cell - 1) % 3 {
                base * 3
            } else {
                base
            };
            counts.push(format!("{gene} {cell} {value}\n"));
        }
    }
    cells.push_str("empty-cell\n");
    if reversed {
        // Exercise unsorted coordinates and checked duplicate coalescing.
        counts[0] = "1 1 2\n".into();
        counts.push("1 1 27\n".into());
        counts.reverse();
    }
    let matrix = format!(
        "%%MatrixMarket matrix coordinate integer general\n12 49 {}\n{}",
        counts.len(),
        counts.concat()
    );
    fs::write(input.join("features.tsv"), genes).unwrap();
    fs::write(input.join("barcodes.tsv"), cells).unwrap();
    fs::write(input.join("matrix.mtx"), matrix).unwrap();
}

#[test]
fn disk_sketch_and_project_keep_axes_and_reproduce_sampled_coordinates() {
    let tmp = Temp::new();
    write_mex(&tmp.path("raw"), true);
    success(tmp.run("index", "raw", "index", &[]));
    let disk = kira_scg::sketch::disk::DiskMatrix::open(&tmp.path("index"), 4 << 20).unwrap();
    assert_eq!(disk.cells, 49);
    let mut first = None;
    disk.visit(|cell, id, row| {
        if cell == 0 {
            assert_eq!(id, "cell1");
            first = Some(row[0]);
        }
        Ok(())
    })
    .unwrap();
    assert_eq!(first, Some((0, 29)));
    let opts = [
        "--cells",
        "24",
        "--components",
        "4",
        "--features",
        "10",
        "--leverage-rank",
        "5",
    ];
    success(tmp.run("fit", "index", "fitted", &opts));
    success(tmp.run("fit", "index", "repeat", &opts));
    let rank = fs::read_to_string(tmp.path("fitted/sketch.tsv")).unwrap();
    assert_eq!(
        rank,
        fs::read_to_string(tmp.path("repeat/sketch.tsv")).unwrap()
    );
    assert_eq!(rank.lines().filter(|l| l.ends_with("\ttrue")).count(), 24);
    let leverages: f64 = rank
        .lines()
        .skip(1)
        .map(|l| l.split('\t').nth(1).unwrap().parse::<f64>().unwrap())
        .sum();
    assert!((leverages - 5.).abs() < 1e-7);
    let model = tmp.path("fitted/model.json");
    success(tmp.run(
        "project",
        "index",
        "projection",
        &["--model", model.to_str().unwrap()],
    ));
    let projected = fs::read_to_string(tmp.path("projection/projected.tsv")).unwrap();
    let reference = fs::read_to_string(tmp.path("fitted/sketch_coordinates.tsv")).unwrap();
    assert_eq!(projected.lines().count(), 50);
    for line in reference.lines() {
        assert!(projected.lines().any(|x| x == line));
    }
    let model: serde_json::Value = serde_json::from_slice(&fs::read(model).unwrap()).unwrap();
    let features = model["features"].as_array().unwrap();
    let loadings = model["loadings"].as_array().unwrap();
    let rows: Vec<_> = projected.lines().skip(1).collect();
    disk.visit(|i, _, counts| {
        if counts.is_empty() {
            return Ok(());
        }
        let library = counts.iter().map(|&(_, x)| x).sum::<u64>() as f64;
        let scores: Vec<_> = rows[i]
            .split('\t')
            .skip(2)
            .take(4)
            .map(|x| x.parse::<f64>().unwrap())
            .collect();
        for (pc, &actual) in scores.iter().enumerate() {
            let dense = features
                .iter()
                .enumerate()
                .map(|(j, f)| {
                    let id = f["id"].as_str().unwrap();
                    let gene = disk.genes.iter().position(|g| g.id.as_ref() == id).unwrap();
                    let value = counts
                        .iter()
                        .find(|&&(k, _)| k as usize == gene)
                        .map_or(0, |&(_, x)| x) as f64;
                    let x = (10000.0 * value / library).ln_1p();
                    let standardized =
                        (x + f["offset"].as_f64().unwrap()) * f["multiplier"].as_f64().unwrap();
                    standardized.min(10.0) * loadings[pc * features.len() + j].as_f64().unwrap()
                })
                .sum::<f64>();
            assert!((dense - actual).abs() < 1e-5);
        }
        Ok(())
    })
    .unwrap();
    for (i, row) in rows.iter().take(48).enumerate() {
        let (id, coords) = row.split_once('\t').unwrap();
        assert_eq!(id, format!("cell{}", i + 1));
        assert_eq!(coords.split('\t').count(), 7);
        assert!(
            coords
                .split('\t')
                .all(|x| x.parse::<f64>().unwrap().is_finite())
        );
    }
    let empty = projected.lines().last().unwrap();
    assert_eq!(empty, format!("empty-cell{}", "\t".repeat(7)));
}

#[test]
fn malformed_input_does_not_publish_index() {
    let tmp = Temp::new();
    write_mex(&tmp.path("raw"), false);
    let path = tmp.path("raw/matrix.mtx");
    let matrix = fs::read_to_string(&path)
        .unwrap()
        .replacen("1 1 ", "0 1 ", 1);
    assert!(matrix.contains("\n0 1 "));
    fs::write(path, matrix).unwrap();
    assert!(!tmp.run("index", "raw", "index", &[]).status.success());
    assert!(!tmp.path("index").exists());
}
