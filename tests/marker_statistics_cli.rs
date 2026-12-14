use std::fmt::Write;
use std::fs;
use std::mem::DropGuard;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

fn scratch() -> DropGuard<PathBuf, impl FnOnce(PathBuf)> {
    static NEXT: AtomicUsize = AtomicUsize::new(0);
    let path = loop {
        let id = NEXT.fetch_add(1, Ordering::Relaxed);
        let path =
            std::env::temp_dir().join(format!("kira-scg-marker-{}-{id}", std::process::id()));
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

fn write_input(
    input: &Path,
    genes: &[&str],
    small: usize,
    large: usize,
    value: impl Fn(usize, usize) -> u32,
) {
    fs::create_dir(input).unwrap();
    let name = |index| format!("cell-{index}");
    let mut matrix = String::new();
    let mut n_records = 0;
    let mut barcodes = String::new();
    let mut metadata = "barcode\tcluster\n".to_owned();
    for cell in 0..small + large {
        writeln!(barcodes, "{}", name(cell)).unwrap();
        writeln!(
            metadata,
            "{}\t{}",
            name(cell),
            if cell < small { "A" } else { "B" }
        )
        .unwrap();
        for gene in 0..genes.len() {
            let value = value(gene, cell);
            if value != 0 {
                writeln!(matrix, "{} {} {value}", gene + 1, cell + 1).unwrap();
                n_records += 1;
            }
        }
    }
    let features: String = genes
        .iter()
        .map(|gene| format!("{gene}\t{gene}\n"))
        .collect();
    fs::write(input.join("genes.tsv"), features).unwrap();
    fs::write(input.join("barcodes.tsv"), barcodes).unwrap();
    fs::write(input.join("annotations.tsv"), metadata).unwrap();
    fs::write(
        input.join("matrix.mtx"),
        format!(
            "%%MatrixMarket matrix coordinate integer general\n{} {} {n_records}\n{matrix}",
            genes.len(),
            small + large,
        ),
    )
    .unwrap();
}

fn markers(input: &Path, output: &Path, args: &[&str]) -> String {
    let process = Command::new(env!("CARGO_BIN_EXE_kira-scg"))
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
        .arg(input)
        .arg("--metadata")
        .arg(input.join("annotations.tsv"))
        .arg("--out")
        .arg(output)
        .args(args)
        .output()
        .unwrap();
    assert!(
        process.status.success(),
        "{}",
        String::from_utf8_lossy(&process.stderr)
    );
    fs::read_to_string(output.join("markers.tsv")).unwrap()
}

fn field<'a>(table: &'a str, row: usize, key: &str) -> &'a str {
    let column = table
        .lines()
        .next()
        .unwrap()
        .split('\t')
        .position(|field| field == key)
        .unwrap();
    table
        .lines()
        .nth(row + 1)
        .unwrap()
        .split('\t')
        .nth(column)
        .unwrap()
}

#[test]
fn cli_auto_reports_exact_p_value_for_a_single_expressing_cell() {
    let root = scratch();
    let input = root.join("input");
    write_input(&input, &["rare"], 10, 990, |_, cell| u32::from(cell == 0));
    let actual = markers(&input, &root.join("auto"), &["--alternative", "greater"]);
    assert_eq!(field(&actual, 0, "pvalue_method"), "exact");
    assert!((field(&actual, 0, "p_value").parse::<f64>().unwrap() - 0.01).abs() < 1e-14);
    let normal = markers(
        &input,
        &root.join("normal"),
        &["--alternative", "greater", "--pvalue-method", "asymptotic"],
    );
    assert_eq!(field(&normal, 0, "pvalue_method"), "asymptotic");
    assert!(field(&normal, 0, "p_value").parse::<f64>().unwrap() < 2e-23);
    assert_eq!(
        field(&normal, 0, "u_statistic"),
        field(&actual, 0, "u_statistic")
    );
}

#[test]
fn cli_top_keeps_the_stronger_marker_when_both_p_values_round_to_zero() {
    let root = scratch();
    let input = root.join("input");
    write_input(&input, &["weaker", "stronger"], 2000, 2000, |gene, cell| {
        u32::from(cell < [1500, 2000][gene])
    });
    let full = markers(
        &input,
        &root.join("full"),
        &["--pvalue-method", "asymptotic"],
    );
    let top = markers(
        &input,
        &root.join("top"),
        &["--pvalue-method", "asymptotic", "--top", "1"],
    );
    assert_eq!(field(&top, 0, "gene_id"), "stronger");
    for column in ["p_value", "p_adjusted"] {
        assert_eq!(field(&full, 0, column).parse::<f64>().unwrap(), 0.0);
        assert_eq!(field(&full, 1, column).parse::<f64>().unwrap(), 0.0);
    }
    for column in ["neg_log10_p", "neg_log10_p_adjusted"] {
        let strong = field(&full, 0, column).parse::<f64>().unwrap();
        let weak = field(&full, 1, column).parse::<f64>().unwrap();
        assert!(strong > weak && weak > 500.0);
    }
    let strong = field(&full, 0, "neg_log10_p").parse::<f64>().unwrap();
    let weak = field(&full, 1, "neg_log10_p").parse::<f64>().unwrap();
    // Reference values from SciPy's log_ndtr at the tie-corrected z scores.
    assert!((strong - 870.2709607390958).abs() < 1e-10);
    assert!((weak - 522.8113820181857).abs() < 1e-10);
    assert!(full.starts_with(&top));
}

#[test]
fn cli_wilcoxon_memory_bounded_gene_blocks_match_single_index() {
    let root = scratch();
    let input = root.join("input");
    let names = (0..192).map(|i| format!("feature-{i}")).collect::<Vec<_>>();
    let genes = names.iter().map(String::as_str).collect::<Vec<_>>();
    write_input(&input, &genes, 500, 500, |gene, cell| {
        u32::try_from(1 + (gene + cell * (1 + gene % 17)) % 61).unwrap()
    });
    let blocks = markers(&input, &root.join("blocks"), &["--index-memory-mb", "1"]);
    let single = markers(&input, &root.join("single"), &["--index-memory-mb", "2"]);
    assert_eq!(single.lines().count(), 193);
    assert_eq!(blocks, single);
}
