use kira_scg::{input, layers::Experiment};
use std::{fs, path::Path, process::Command};

fn cli(root: &Path, args: &[&str], ok: bool) {
    let out = Command::new(env!("CARGO_BIN_EXE_kira-scg"))
        .current_dir(root)
        .args(args)
        .output()
        .unwrap();
    assert_eq!(
        out.status.success(),
        ok,
        "{args:?}: {}",
        String::from_utf8_lossy(&out.stderr)
    );
}

#[test]
fn multiple_assays_partial_axes_signed_layers_and_keyed_roundtrip() {
    let root = std::env::temp_dir().join(format!(
        "kira-layers-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    fs::create_dir(&root).unwrap();
    let _guard = std::mem::DropGuard::new(&root, |p| {
        let _ = fs::remove_dir_all(p);
    });
    let source = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/clean_10x");
    fs::write(
        root.join("scaled.tsv"),
        "id\tcell-4\tcell-2\nENSG000003\t1.25\t-2\n",
    )
    .unwrap();
    fs::write(
        root.join("manifest.json"),
        serde_json::to_vec(&serde_json::json!([
         {"assay":"RNA","layer":"counts","input":source},
         {"assay":"RNA","layer":"scale.data","input":"scaled.tsv","signed_tsv":true},
         {"assay":"protein","layer":"counts","input":source}
        ]))
        .unwrap(),
    )
    .unwrap();
    cli(
        &root,
        &[
            "layers",
            "create",
            "--manifest",
            "manifest.json",
            "--out",
            "data.scg",
        ],
        true,
    );
    let groups = root.join("groups.tsv");
    let split = [
        "layers",
        "split",
        "--input",
        "data.scg",
        "--assay",
        "RNA",
        "--layers",
        "counts",
        "--groups",
        "groups.tsv",
        "--out",
        "split.scg",
    ];
    fs::write(&groups, "barcode\tgroup\ncell-3\tb\n").unwrap();
    cli(&root, &split, false);
    assert!(!root.join("split.scg").exists());
    fs::write(
        groups,
        "barcode\tgroup\ncell-3\tb\ncell-4\ta\ncell-2\ta\ncell-1\tb\n",
    )
    .unwrap();
    cli(&root, &split, true);
    let residual = input::load_with_options(
        &root.join("split.scg"),
        input::InputOptions {
            layer: Some("RNA/scale.data"),
            ..Default::default()
        },
    )
    .unwrap()
    .dataset;
    assert_eq!(residual.matrix().values(), &[1.25, -2.0]);
    assert_eq!(residual.cells()[0].id.as_ref(), "cell-4");
    assert!(residual.raw_counts().is_none());
    let mut exp = Experiment::open(&root.join("split.scg")).unwrap();
    assert_eq!(exp.assays().count(), 2);
    assert_eq!(exp.dataset("protein", "counts").unwrap().n_cells(), 4);
    let part = exp.dataset("RNA", "counts.b").unwrap();
    assert_eq!(part.cells()[0].id.as_ref(), "cell-1");
    assert_eq!(part.integer_counts().unwrap(), &[5, 3, 4, 1]);
    exp.insert("RNA", "extra", &part).unwrap();
    assert!(
        exp.join("RNA", &["extra".into(), "counts.b".into()], "bad")
            .is_err()
    );
    assert!(exp.dataset("RNA", "counts.b").is_ok());
    cli(
        &root,
        &[
            "layers",
            "join",
            "--input",
            "split.scg",
            "--assay",
            "RNA",
            "--layers",
            "counts.a,counts.b",
            "--name",
            "counts",
            "--out",
            "merged.scg",
        ],
        true,
    );
    cli(
        &root,
        &[
            "layers",
            "export",
            "--input",
            "merged.scg",
            "--assay",
            "RNA",
            "--layer",
            "scale.data",
            "--out",
            "scaled",
        ],
        true,
    );
    assert!(
        fs::read_to_string(root.join("scaled/matrix.mtx"))
            .unwrap()
            .contains("1 2 -2\n")
    );
    cli(
        &root,
        &[
            "load",
            "--input",
            "merged.scg",
            "--layer",
            "protein/counts",
            "--out",
            "summary.json",
        ],
        true,
    );
    let original = input::load(&source).unwrap().dataset;
    let result = input::load(&root.join("merged.scg")).unwrap().dataset;
    assert_eq!(result.integer_counts(), original.integer_counts());
    assert_eq!(result.matrix().col_ptr(), original.matrix().col_ptr());
    assert_eq!(result.matrix().row_idx(), original.matrix().row_idx());
    assert!(
        result
            .cells()
            .iter()
            .zip(original.cells())
            .all(|(a, b)| a.id == b.id)
    );
}

#[test]
fn join_reindexes_different_feature_sets_and_preserves_large_counts() {
    use kira_scg::types::{Cell, CscInput, Dataset, Gene};
    let source = |id: &str, genes: &[&str], counts: Vec<u64>| {
        Dataset::new_integer(
            CscInput {
                n_cells: 1,
                n_genes: genes.len(),
                col_ptr: vec![0, genes.len()],
                row_idx: (0..genes.len()).collect(),
                values: counts,
            },
            genes
                .iter()
                .map(|&g| Gene {
                    id: g.into(),
                    name: g.into(),
                    kind: None,
                    is_mito: false,
                })
                .collect(),
            vec![Cell { id: id.into() }],
        )
        .unwrap()
    };
    let mut obj = Experiment::default();
    obj.insert("RNA", "a", &source("B", &["x", "z"], vec![1, 16_777_217]))
        .unwrap();
    obj.insert("RNA", "b", &source("A", &["y", "x"], vec![3, 4]))
        .unwrap();
    obj.join("RNA", &["b".into(), "a".into()], "counts")
        .unwrap();
    let data = obj.dataset("RNA", "counts").unwrap();
    assert_eq!(data.matrix().row_idx(), &[0, 1, 0, 2]);
    assert_eq!(data.integer_counts().unwrap(), &[1, 16_777_217, 4, 3]);
    assert_eq!(data.genes()[2].id.as_ref(), "y");
}
