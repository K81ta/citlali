use std::fmt;
use std::io;

#[derive(Debug)]
pub enum ReferenceError {
    Io(io::Error),
    Json(serde_json::Error),
    Resource(String),
    Invalid(String),
}

impl fmt::Display for ReferenceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(error) => write!(f, "I/O error: {error}"),
            Self::Json(error) => write!(f, "JSON error: {error}"),
            Self::Resource(message) => write!(f, "resource error: {message}"),
            Self::Invalid(message) => f.write_str(message),
        }
    }
}

impl std::error::Error for ReferenceError {}

impl From<io::Error> for ReferenceError {
    fn from(value: io::Error) -> Self {
        Self::Io(value)
    }
}

impl From<serde_json::Error> for ReferenceError {
    fn from(value: serde_json::Error) -> Self {
        Self::Json(value)
    }
}

pub type Result<T> = std::result::Result<T, ReferenceError>;

pub(super) fn invalid(message: impl Into<String>) -> ReferenceError {
    ReferenceError::Invalid(message.into())
}

pub(super) fn resource(message: impl Into<String>) -> ReferenceError {
    ReferenceError::Resource(message.into())
}
