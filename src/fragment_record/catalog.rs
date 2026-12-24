//! Run metadata stored with the fragment records.

use std::error::Error;
use std::fmt;

use serde::{Deserialize, Serialize};

use super::AnalysisMode;
use crate::input::ReadRole;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SemanticError(String);

impl fmt::Display for SemanticError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "mapped semantic contract: {}", self.0)
    }
}

impl Error for SemanticError {}

pub(super) fn invalid(message: impl Into<String>) -> SemanticError {
    SemanticError(message.into())
}

use super::ends::FragmentEndIntervals;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum EvidenceRole {
    R1,
    R2,
}

impl From<ReadRole> for EvidenceRole {
    fn from(value: ReadRole) -> Self {
        match value {
            ReadRole::R1 => Self::R1,
            ReadRole::R2 => Self::R2,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LibraryMetadata {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub read_group: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sample_label: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub library_label: Option<String>,
    pub paired: bool,
    pub molecule_grouping: super::MoleculeGroupingPolicy,
    pub end_intervals: FragmentEndIntervals,
    pub adapter_candidates: Vec<AdapterCandidateSummary>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AdapterCandidateSummary {
    pub role: EvidenceRole,
    pub name: String,
    pub sequence: String,
}

impl LibraryMetadata {
    pub fn new(paired: bool, end_intervals: FragmentEndIntervals) -> Self {
        Self {
            read_group: None,
            sample_label: None,
            library_label: None,
            paired,
            molecule_grouping: super::MoleculeGroupingPolicy::None,
            end_intervals,
            adapter_candidates: Vec::new(),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct CatalogData {
    reference_identity: String,
    producer_version: String,
    analysis_mode: AnalysisMode,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    max_mate_gap: Option<u64>,
    library: LibraryMetadata,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RunSemanticCatalog {
    data: CatalogData,
}

impl RunSemanticCatalog {
    pub fn new(
        reference_identity: impl Into<String>,
        analysis_mode: AnalysisMode,
        library: LibraryMetadata,
    ) -> Result<Self, SemanticError> {
        Self::from_data(CatalogData {
            reference_identity: reference_identity.into(),
            producer_version: crate::version().to_owned(),
            analysis_mode,
            max_mate_gap: None,
            library,
        })
    }

    fn from_data(data: CatalogData) -> Result<Self, SemanticError> {
        let library = &data.library;
        for (kind, label) in [
            ("read group", library.read_group.as_deref()),
            ("sample", library.sample_label.as_deref()),
            ("library", library.library_label.as_deref()),
        ] {
            if label.is_some_and(|value| {
                value.is_empty()
                    || value
                        .bytes()
                        .any(|byte| byte < 0x20 || byte == 0x7f || byte == b'\t')
            }) {
                return Err(invalid(format!(
                    "{kind} label must be printable text without tabs"
                )));
            }
        }
        for candidate in &library.adapter_candidates {
            if (candidate.role == EvidenceRole::R2 && !library.paired)
                || candidate.name.is_empty()
                || candidate.sequence.is_empty()
                || candidate
                    .sequence
                    .bytes()
                    .any(|base| !crate::fragment::adapters::is_adapter_base(base))
            {
                return Err(invalid("catalog adapter candidate is invalid"));
            }
        }
        Ok(Self { data })
    }

    pub(crate) fn with_max_mate_gap(mut self, gap: u64) -> Self {
        self.data.max_mate_gap =
            (gap != crate::mapper::policy::SearchPolicy::DEFAULT_MAX_MATE_GAP).then_some(gap);
        self
    }

    pub(crate) fn max_mate_gap(&self) -> u64 {
        self.data
            .max_mate_gap
            .unwrap_or(crate::mapper::policy::SearchPolicy::DEFAULT_MAX_MATE_GAP)
    }

    pub const fn analysis_mode(&self) -> AnalysisMode {
        self.data.analysis_mode
    }

    pub fn reference_identity(&self) -> &str {
        &self.data.reference_identity
    }

    pub(crate) fn producer_version(&self) -> &str {
        &self.data.producer_version
    }

    pub fn library(&self) -> &LibraryMetadata {
        &self.data.library
    }
    pub(crate) fn owned_bytes(&self) -> usize {
        let mut bytes = self
            .data
            .reference_identity
            .capacity()
            .saturating_add(self.data.producer_version.capacity());
        let library = &self.data.library;
        for label in [
            &library.read_group,
            &library.sample_label,
            &library.library_label,
        ]
        .into_iter()
        .flatten()
        {
            bytes = bytes.saturating_add(label.capacity());
        }
        bytes = bytes.saturating_add(
            library
                .adapter_candidates
                .capacity()
                .saturating_mul(std::mem::size_of::<AdapterCandidateSummary>()),
        );
        for adapter in &library.adapter_candidates {
            bytes = bytes
                .saturating_add(adapter.name.capacity())
                .saturating_add(adapter.sequence.capacity());
        }
        bytes
    }
    pub fn encode_json(&self) -> Result<Vec<u8>, SemanticError> {
        serde_json::to_vec(&self.data).map_err(|error| invalid(error.to_string()))
    }

    pub(crate) fn encoded_json_len(&self) -> Result<usize, SemanticError> {
        struct Count(usize);
        impl std::io::Write for Count {
            fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
                self.0 = self
                    .0
                    .checked_add(bytes.len())
                    .ok_or_else(|| std::io::Error::other("catalog encoded size overflow"))?;
                Ok(bytes.len())
            }
            fn flush(&mut self) -> std::io::Result<()> {
                Ok(())
            }
        }
        let mut count = Count(0);
        serde_json::to_writer(&mut count, &self.data)
            .map_err(|error| invalid(error.to_string()))?;
        Ok(count.0)
    }

    pub fn decode_json(bytes: &[u8], byte_limit: usize) -> Result<Self, SemanticError> {
        check_size(bytes, byte_limit)?;
        let data: CatalogData =
            serde_json::from_slice(bytes).map_err(|error| invalid(error.to_string()))?;
        Self::from_data(data)
    }
}

fn check_size(bytes: &[u8], byte_limit: usize) -> Result<(), SemanticError> {
    if bytes.len() > byte_limit {
        return Err(invalid(
            "encoded semantic record exceeds configured byte limit",
        ));
    }
    Ok(())
}
