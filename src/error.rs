use std::path::PathBuf;

pub type Result<T> = std::result::Result<T, Error>;

#[derive(thiserror::Error, Debug)]
pub enum Error {
    #[error("I/O error for {path}: {source}")]
    Io {
        path: PathBuf,
        source: std::io::Error,
    },
    #[error("UTF-8 error in {path}: {source}")]
    Utf8 {
        path: PathBuf,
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
}

impl Error {
    pub fn io(path: &std::path::Path, source: std::io::Error) -> Self {
        Self::Io {
            path: path.to_path_buf(),
            source,
        }
    }

    pub fn utf8(path: &std::path::Path, source: std::str::Utf8Error) -> Self {
        Self::Utf8 {
            path: path.to_path_buf(),
            source,
        }
    }

    pub fn tsv(path: &std::path::Path, message: impl Into<String>) -> Self {
        Self::Tsv {
            path: path.to_path_buf(),
            message: message.into(),
        }
    }

    pub fn mtx(path: &std::path::Path, message: impl Into<String>) -> Self {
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
}
