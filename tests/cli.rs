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
    let mut destinations = vec![("--out", alias.as_path())];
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
