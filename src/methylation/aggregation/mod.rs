//! Direct FragmentRecord methylation evidence, site reduction, and Bismark coverage.

use std::error::Error;
use std::fmt;
use std::io;
use std::path::PathBuf;

use crate::fragment_record::GenomicOrientation;
use crate::methylation::CytosineContext;
use crate::reference::{CanonicalReference, ContigRecord};

pub(crate) mod call_records;
mod coverage;
mod cpg_counts;
mod cytosine_report;
mod fragment_length;
mod mbias;
mod molecule;
mod pat;

pub use mbias::MbiasData;
#[cfg(test)]
pub(crate) use molecule::NonConversion;
pub(crate) use molecule::{observation_can_call, ContigCalls, EvidenceBuilder, MolecularEvidence};
pub use molecule::{
    ContextBreakdown, MethylationDetails, MethylationSettings, MolecularMethylationConsumer,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MethylationSiteKey {
    pub contig_id: u64,
    pub reference_coordinate: u64,
    /// Canonical cytosine strand: forward C2T or reverse G2A.
    pub genomic_orientation: GenomicOrientation,
    pub context: CytosineContext,
}

/// Keeps the contig descriptor from site to site, which mostly stay on one contig.
struct ContigCursor<'a> {
    reference: &'a CanonicalReference,
    current: Option<&'a ContigRecord>,
}

impl<'a> ContigCursor<'a> {
    fn new(reference: &'a CanonicalReference) -> Self {
        Self {
            reference,
            current: None,
        }
    }

    fn get(&mut self, id: u64) -> Result<&'a ContigRecord, String> {
        match self.current {
            Some(contig) if contig.internal_id == id => Ok(contig),
            _ => {
                let contig = self.reference.contig_by_internal_id(id);
                let contig = contig.map_err(|error| error.to_string())?;
                self.current = Some(contig);
                Ok(contig)
            }
        }
    }
}

#[derive(Debug, Clone)]
pub struct BismarkCoverageConfig {
    pub(crate) coverage_path: Option<PathBuf>,
    pub(crate) cpg_only: bool,
    pub(crate) non_conversion_filter: Option<super::non_conversion::NonConversionFilter>,
    pub(crate) calibration_calls: Option<PathBuf>,
    pub(crate) pat_root: Option<PathBuf>,
    pub(crate) cx_report_path: Option<PathBuf>,
    pub(crate) cpg_report_path: Option<PathBuf>,
    pub(crate) merged_coverage_path: Option<PathBuf>,
    pub(crate) fragment_length_methylation_path: Option<PathBuf>,
    pub mbias_report: bool,
    pub compression_level: u32,
    pub output_threads: usize,
}

impl BismarkCoverageConfig {
    pub(crate) fn cpg(coverage_path: Option<PathBuf>) -> Self {
        Self {
            coverage_path,
            ..Self::new()
        }
    }

    pub(crate) fn calibration(comparison: Option<PathBuf>) -> Self {
        Self {
            cpg_only: true,
            calibration_calls: comparison,
            ..Self::new()
        }
    }

    fn new() -> Self {
        Self {
            coverage_path: None,
            cpg_only: false,
            non_conversion_filter: None,
            calibration_calls: None,
            pat_root: None,
            cx_report_path: None,
            cpg_report_path: None,
            merged_coverage_path: None,
            fragment_length_methylation_path: None,
            mbias_report: false,
            compression_level: 6,
            output_threads: 1,
        }
    }
}

#[derive(Debug)]
pub enum SiteAggregationError {
    Io {
        operation: &'static str,
        path: PathBuf,
        source: io::Error,
    },
}

impl fmt::Display for SiteAggregationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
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
        }
    }
}
