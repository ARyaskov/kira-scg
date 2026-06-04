use std::path::{Path, PathBuf};

pub type Result<T> = std::result::Result<T, Error>;

#[derive(thiserror::Error, Debug)]
pub enum Error {
    #[error("I/O error for {path}: {source}")]
    Io {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },

    #[error("UTF-8 error in {path}: {source}")]
    Utf8 {
        path: PathBuf,
        #[source]
        source: std::str::Utf8Error,
    },

    #[error("Invalid TSV format in {path}: {message}")]
    Tsv { path: PathBuf, message: String },

    #[error("Invalid MatrixMarket format in {path}: {message}")]
    Mtx { path: PathBuf, message: String },

    #[error("Feature disabled: {feature} required for {path}")]
    FeatureDisabled {
        feature: &'static str,
        path: PathBuf,
    },

    #[error("Invalid data: {message}")]
    InvalidData { message: String },

    #[error("Thread pool error: {message}")]
    ThreadPool { message: String },

    #[error("HDF5 error in stage `{stage}`: {message}")]
    Hdf5 {
        stage: &'static str,
        message: String,
    },

    #[error("Linear algebra error in stage `{stage}`: {message}")]
    Linalg {
        stage: &'static str,
        message: String,
    },

    #[error("kira-scio read error in {path}: {message}")]
    Scio { path: PathBuf, message: String },
}

impl Error {
    pub fn io(path: &Path, source: std::io::Error) -> Self {
        Self::Io {
            path: path.to_path_buf(),
            source,
        }
    }

    pub fn utf8(path: &Path, source: std::str::Utf8Error) -> Self {
        Self::Utf8 {
            path: path.to_path_buf(),
            source,
        }
    }

    pub fn tsv(path: &Path, message: impl Into<String>) -> Self {
        Self::Tsv {
            path: path.to_path_buf(),
            message: message.into(),
        }
    }

    pub fn mtx(path: &Path, message: impl Into<String>) -> Self {
        Self::Mtx {
            path: path.to_path_buf(),
            message: message.into(),
        }
    }

    pub fn invalid(message: impl Into<String>) -> Self {
        Self::InvalidData {
            message: message.into(),
        }
    }

    pub fn hdf5(stage: &'static str, source: impl std::fmt::Display) -> Self {
        Self::Hdf5 {
            stage,
            message: source.to_string(),
        }
    }

    pub fn linalg(stage: &'static str, message: impl Into<String>) -> Self {
        Self::Linalg {
            stage,
            message: message.into(),
        }
    }

    pub fn scio(path: &Path, source: impl std::fmt::Display) -> Self {
        Self::Scio {
            path: path.to_path_buf(),
            message: source.to_string(),
        }
    }
}
