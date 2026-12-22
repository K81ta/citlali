//! Direct FragmentRecord methylation evidence, site reduction, and Bismark coverage.

use std::error::Error;
use std::fmt;
use std::io;
use std::path::PathBuf;

use serde::Serialize;

use crate::fragment_record::GenomicOrientation;
use crate::input::SampleId;
use crate::methylation::CytosineContext;

pub(crate) mod call_records;
mod coverage;
mod cpg_report;
mod mbias;
mod molecule;
mod pat;

pub use mbias::MbiasData;
pub(crate) use molecule::MolecularEvidence;
pub use molecule::{MethylationDetails, MethylationSettings, MolecularMethylationConsumer};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MethylationSiteKey {
    pub sample_id: SampleId,
    pub contig_id: u64,
    pub reference_coordinate: u64,
    /// Canonical cytosine strand: forward C2T or reverse G2A.
    pub genomic_orientation: GenomicOrientation,
    pub context: CytosineContext,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub struct CoverageContextPolicy {
    pub cg: bool,
    pub chg: bool,
    pub chh: bool,
}

impl Default for CoverageContextPolicy {
    fn default() -> Self {
        Self {
            cg: true,
            chg: false,
            chh: false,
        }
    }
}

impl CoverageContextPolicy {
    pub const fn all() -> Self {
        Self {
            cg: true,
            chg: true,
            chh: true,
        }
    }

    pub const fn includes(self, context: CytosineContext) -> bool {
        match context {
            CytosineContext::Cg => self.cg,
            CytosineContext::Chg => self.chg,
            CytosineContext::Chh => self.chh,
            CytosineContext::Unresolved => false,
        }
    }

    pub(crate) const fn any(self) -> bool {
        self.cg || self.chg || self.chh
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum CoverageTarget {
    Sample(SampleId),
}

#[derive(Debug, Clone)]
pub struct BismarkCoverageConfig {
    pub path: PathBuf,
    pub(crate) write_coverage: bool,
    pub trace_path: Option<PathBuf>,
    pub(crate) calibration_only: bool,
    pub(crate) calibration_calls: Option<PathBuf>,
    pub(crate) pat_root: Option<PathBuf>,
    pub(crate) cytosine_path: Option<PathBuf>,
    pub(crate) cpg_report_path: Option<PathBuf>,
    pub(crate) merged_coverage_path: Option<PathBuf>,
    pub mbias_report: bool,
    pub target: CoverageTarget,
    pub contexts: CoverageContextPolicy,
    pub compression_level: u32,
}

impl BismarkCoverageConfig {
    pub fn cpg(path: impl Into<PathBuf>, target: CoverageTarget) -> Self {
        Self {
            path: path.into(),
            write_coverage: true,
            trace_path: None,
            calibration_only: false,
            calibration_calls: None,
            pat_root: None,
            cytosine_path: None,
            cpg_report_path: None,
            merged_coverage_path: None,
            mbias_report: false,
            target,
            contexts: CoverageContextPolicy::default(),
            compression_level: 6,
        }
    }
}

#[derive(Debug)]
pub enum SiteAggregationError {
    Configuration(String),
    Io {
        operation: &'static str,
        path: PathBuf,
        source: io::Error,
    },
}

impl fmt::Display for SiteAggregationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Configuration(message) => {
                write!(
                    f,
                    "invalid methylation aggregation configuration: {message}"
                )
            }
            Self::Io {
                operation,
                path,
                source,
            } => write!(
                f,
                "methylation coverage {operation} failed for {}: {source}",
                path.display()
            ),
        }
    }
}

impl Error for SiteAggregationError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            Self::Io { source, .. } => Some(source),
            _ => None,
        }
    }
}
