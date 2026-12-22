//! BAM projection, coordinate sorting and encoding from owned FragmentRecord streams.

use std::error::Error;
use std::fmt;
use std::io;
use std::path::{Path, PathBuf};

use crate::runtime::external_sort::{ExternalSortConfig, ExternalSortError};
use crate::runtime::memory::MemoryError;

mod consumer;
mod index;
mod projection;
mod quantification;
mod sort_record;
mod writer;

pub(crate) use consumer::BamConsumer;
use index::{choose_index_kind, BamIndexKind};
pub(crate) use projection::raw_aligned_spans;
pub(crate) use sort_record::{BamDuplicateState, BamProjectedRecord};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum BamProjection {
    #[default]
    Raw,
    Quantification,
}

impl BamProjection {
    pub(crate) fn filename(self) -> &'static str {
        match self {
            Self::Raw => "alignments.bam",
            Self::Quantification => "quantification.bam",
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct SamPlatform(&'static str);

impl std::str::FromStr for SamPlatform {
    type Err = String;

    fn from_str(value: &str) -> Result<Self, Self::Err> {
        const PLATFORMS: &[&str] = &[
            "CAPILLARY",
            "DNBSEQ",
            "ELEMENT",
            "HELICOS",
            "ILLUMINA",
            "IONTORRENT",
            "LS454",
            "ONT",
            "PACBIO",
            "SINGULAR",
            "SOLID",
            "ULTIMA",
        ];
        PLATFORMS
            .iter()
            .find(|name| name.eq_ignore_ascii_case(value))
            .map(|name| Self(name))
            .ok_or_else(|| {
                format!(
                    "unknown SAM platform {value:?}; expected {}",
                    PLATFORMS.join(", ")
                )
            })
    }
}

#[derive(Debug, Clone, Copy, Default)]
pub struct BamOptions {
    pub projection: BamProjection,
    pub platform: Option<SamPlatform>,
}

#[derive(Debug, Clone)]
pub struct BamOutputConfig {
    pub options: BamOptions,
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
