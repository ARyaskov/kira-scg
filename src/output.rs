use std::fs;
use std::io::{ErrorKind, Write};
use std::mem::DropGuard;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use crate::{Error, Result};

pub fn check_distinct_outputs(first: &Path, second: &Path) -> Result<()> {
    if same_path(first, second)? {
        return Err(Error::invalid("output paths must differ"));
    }
    Ok(())
}

pub fn check_input_output(input: &Path, output: &Path) -> Result<()> {
    if same_path(input, output)? {
        return Err(Error::invalid("output path would replace an input file"));
    }
    Ok(())
}

fn same_path(first: &Path, second: &Path) -> Result<bool> {
    let first = resolved_path(first)?;
    let second = resolved_path(second)?;
    #[cfg(windows)]
    return Ok(first.to_string_lossy().to_lowercase() == second.to_string_lossy().to_lowercase());
    #[cfg(not(windows))]
    Ok(first == second)
}

fn resolved_path(path: &Path) -> Result<PathBuf> {
    match fs::canonicalize(path) {
        Ok(path) => Ok(path),
        Err(error) if error.kind() == ErrorKind::NotFound => {
            let (parent, name) = path_parts(path)?;
            Ok(fs::canonicalize(parent)
                .map_err(|error| Error::io(parent, error))?
                .join(name))
        }
        Err(error) => Err(Error::io(path, error)),
    }
}

fn path_parts(path: &Path) -> Result<(&Path, &std::ffi::OsStr)> {
    let name = path
        .file_name()
        .ok_or_else(|| Error::invalid("output path must name a file"))?;
    let parent = path
        .parent()
        .filter(|parent| !parent.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    Ok((parent, name))
}

/// Build a complete file next to its destination before replacing the previous file.
pub fn write_atomic(path: &Path, write: impl FnOnce(&Path) -> Result<()>) -> Result<()> {
    static NEXT: AtomicU64 = AtomicU64::new(0);
    let (parent, _) = path_parts(path)?;
    let scratch = loop {
        let number = NEXT.fetch_add(1, Ordering::Relaxed);
        let scratch = parent.join(format!(".kira-scg-{}-{number}.tmp", std::process::id()));
        match fs::create_dir(&scratch) {
            Ok(()) => break scratch,
            Err(error) if error.kind() == ErrorKind::AlreadyExists => continue,
            Err(error) => return Err(Error::io(&scratch, error)),
        }
    };
    let scratch = DropGuard::new(scratch, |path| {
        let _ = fs::remove_dir_all(path);
    });
    let temporary = scratch.join("output");
    write(&temporary)?;
    fs::rename(&temporary, path).map_err(|error| Error::io(path, error))
}

/// Validate the destinations of a multi-file CLI command before writing artifacts.
pub fn prepare_output_files<const N: usize>(
    directory: &Path,
    names: [&str; N],
    inputs: &[&Path],
) -> Result<[PathBuf; N]> {
    let outputs = names.map(|name| directory.join(name));
    prepare_output_paths(directory, &outputs, inputs)?;
    Ok(outputs)
}

pub fn prepare_output_paths(directory: &Path, outputs: &[PathBuf], inputs: &[&Path]) -> Result<()> {
    fs::create_dir_all(directory).map_err(|error| Error::io(directory, error))?;
    for (index, path) in outputs.iter().enumerate() {
        for input in inputs {
            check_input_output(input, path)?;
        }
        for previous in &outputs[..index] {
            check_distinct_outputs(previous, path)?;
        }
        match fs::metadata(path) {
            Ok(metadata) if !metadata.is_file() => {
                return Err(Error::invalid(format!(
                    "output {} must be a regular file",
                    path.display()
                )));
            }
            Ok(_) => (),
            Err(error) if error.kind() == ErrorKind::NotFound => (),
            Err(error) => return Err(Error::io(path, error)),
        }
    }
    Ok(())
}

pub fn write_json(path: &Path, value: &impl serde::Serialize) -> Result<()> {
    write_atomic(path, |temporary| {
        let file = fs::File::create(temporary).map_err(|error| Error::io(path, error))?;
        let mut file = std::io::BufWriter::new(file);
        serde_json::to_writer_pretty(&mut file, value)
            .map_err(|error| Error::invalid(format!("JSON write error: {error}")))?;
        file.flush().map_err(|error| Error::io(path, error))?;
        file.get_ref()
            .sync_all()
            .map_err(|error| Error::io(path, error))
    })
}
