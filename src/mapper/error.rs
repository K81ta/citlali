use crate::reference::ReferenceError;
use crate::runtime::memory::MemoryError;
use crate::search::SearchError;
use std::{error::Error, fmt};

#[derive(Debug)]
pub(crate) enum MapperError {
    Memory(MemoryError),
    Reference(ReferenceError),
    Search(SearchError),
    Invalid(String),
}

impl fmt::Display for MapperError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Memory(error) => error.fmt(f),
            Self::Reference(error) => error.fmt(f),
            Self::Search(error) => error.fmt(f),
            Self::Invalid(message) => f.write_str(message),
        }
    }
}

impl Error for MapperError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            Self::Memory(error) => Some(error),
            Self::Reference(error) => Some(error),
            Self::Search(error) => Some(error),
            Self::Invalid(_) => None,
        }
    }
}

impl From<MemoryError> for MapperError {
    fn from(error: MemoryError) -> Self {
        Self::Memory(error)
    }
}

impl From<ReferenceError> for MapperError {
    fn from(error: ReferenceError) -> Self {
        Self::Reference(error)
    }
}

impl From<String> for MapperError {
    fn from(message: String) -> Self {
        Self::Invalid(message)
    }
}

impl From<&str> for MapperError {
    fn from(message: &str) -> Self {
        Self::Invalid(message.to_owned())
    }
}
