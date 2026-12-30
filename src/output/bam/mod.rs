//! BAM projection, coordinate sorting and encoding from owned FragmentRecord streams.

use std::error::Error;
use std::fmt;
use std::io;
use std::path::{Path, PathBuf};

use crate::runtime::external_sort::{ExternalSortConfig, ExternalSortError};
use crate::runtime::memory::MemoryError;

mod consumer;
mod duplicate_states;
mod encode;
mod index;
mod projection;
mod sort_record;
mod writer;

pub(crate) use consumer::{BamConsumer, BamInput, BamProjector};
pub(crate) use duplicate_states::{DuplicateState, DuplicateStates};
use index::{choose_index_kind, BamIndexKind};
#[cfg(test)]
pub(crate) use projection::project_and_encode_with_scratch;
pub(crate) use projection::BamProjectionScratch;
pub(crate) use sort_record::BamRecord;

#[derive(Debug, Clone)]
pub struct BamOutputConfig {
    pub bam_path: PathBuf,
    pub external_sort: ExternalSortConfig,
    pub compression_level: u32,
    pub output_threads: usize,
}

#[derive(Debug)]
pub enum BamOutputError {
    Configuration(String),
    Projection(String),
    Sort(ExternalSortError),
    Resource(MemoryError),
    Io {
        operation: &'static str,
        path: PathBuf,
        source: io::Error,
    },
}

impl fmt::Display for BamOutputError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Configuration(message) => {
                write!(f, "invalid BAM output configuration: {message}")
            }
            Self::Projection(message) => write!(f, "BAM projection failed: {message}"),
            Self::Sort(error) => write!(f, "BAM coordinate ordering failed: {error}"),
            Self::Resource(error) => write!(f, "BAM resource admission failed: {error}"),
            Self::Io {
                operation,
                path,
                source,
            } => write!(f, "BAM {operation} failed for {}: {source}", path.display()),
        }
    }
}

impl Error for BamOutputError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            Self::Sort(error) => Some(error),
            Self::Resource(error) => Some(error),
            Self::Io { source, .. } => Some(source),
            _ => None,
        }
    }
}

impl From<ExternalSortError> for BamOutputError {
    fn from(value: ExternalSortError) -> Self {
        Self::Sort(value)
    }
}

impl From<MemoryError> for BamOutputError {
    fn from(value: MemoryError) -> Self {
        Self::Resource(value)
    }
}

fn io_error(operation: &'static str, path: &Path, source: io::Error) -> BamOutputError {
    BamOutputError::Io {
        operation,
        path: path.to_owned(),
        source,
    }
}
