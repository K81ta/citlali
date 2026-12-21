//! Source catalog and stable semantic identities.
//!

use std::collections::BTreeMap;
use std::error::Error;
use std::fmt;

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use super::AnalysisMode;
use crate::input::{IdentifiedInputSource, ReadRole};

pub type SemanticDigest = [u8; 32];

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

fn digest(domain: &[u8], bytes: &[u8]) -> SemanticDigest {
    let mut hasher = Sha256::new();
    hasher.update(domain);
    hasher.update((bytes.len() as u64).to_le_bytes());
    hasher.update(bytes);
    hasher.finalize().into()
}

use super::policy::MappingPolicyProvenance;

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
pub struct SourceCatalogEntry {
    pub source_id: u64,
    pub sample_id: u64,
    pub library_id: u64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub read_group: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sample_label: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub library_label: Option<String>,
    pub roles: Vec<EvidenceRole>,
    pub molecule_grouping: super::MoleculeGroupingPolicy,
    pub policies: MappingPolicyProvenance,
    pub adapter_candidates: Vec<AdapterCandidateSummary>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AdapterCandidateSummary {
    pub role: EvidenceRole,
    pub name: String,
    pub sequence: String,
}

impl SourceCatalogEntry {
    pub fn from_identified_source(
        source: &IdentifiedInputSource,
        policies: MappingPolicyProvenance,
    ) -> Self {
        let input = source.input_source();
        let mut roles = vec![EvidenceRole::R1];
        if input.has_r2() {
            roles.push(EvidenceRole::R2);
        }
        Self {
            source_id: source.source_id(),
            sample_id: source.assignment().sample_id().get(),
            library_id: source.assignment().library_id().get(),
            read_group: None,
            sample_label: source.assignment().sample_label().map(str::to_owned),
            library_label: source.assignment().library_label().map(str::to_owned),
            roles,
            molecule_grouping: super::MoleculeGroupingPolicy::None,
            policies,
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
    sources: Vec<SourceCatalogEntry>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RunSemanticCatalog {
    data: CatalogData,
    digest: SemanticDigest,
}

impl RunSemanticCatalog {
    pub fn new(
        reference_identity: impl Into<String>,
        analysis_mode: AnalysisMode,
        sources: Vec<SourceCatalogEntry>,
    ) -> Result<Self, SemanticError> {
        Self::from_data(CatalogData {
            reference_identity: reference_identity.into(),
            producer_version: crate::version().to_owned(),
            analysis_mode,
            sources,
        })
    }

    fn from_data(mut data: CatalogData) -> Result<Self, SemanticError> {
        let sources = &mut data.sources;
        sources.sort_by_key(|source| source.source_id);
        if sources.is_empty() {
            return Err(invalid("source catalog is empty"));
        }
        let mut previous_source = None;
        let mut libraries = BTreeMap::<u64, u64>::new();
        for source in sources {
            if previous_source == Some(source.source_id) {
                return Err(invalid("duplicate source id in catalog"));
            }
            previous_source = Some(source.source_id);
            if let Some(sample_id) = libraries.insert(source.library_id, source.sample_id) {
                if sample_id != source.sample_id {
                    return Err(invalid("one library id maps to multiple sample ids"));
                }
            }
            source.policies.validate()?;
            for (kind, label) in [
                ("read group", source.read_group.as_deref()),
                ("sample", source.sample_label.as_deref()),
                ("library", source.library_label.as_deref()),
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
            source.roles.sort();
            source.roles.dedup();
            if source.roles.first() != Some(&EvidenceRole::R1) {
                return Err(invalid("source catalog must contain R1"));
            }
            for candidate in &source.adapter_candidates {
                if !matches!(candidate.role, EvidenceRole::R1 | EvidenceRole::R2)
                    || !source.roles.contains(&candidate.role)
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
        }
        let bytes = serde_json::to_vec(&data).map_err(|error| invalid(error.to_string()))?;
        let digest = digest(b"citlali-semantic-catalog\0", &bytes);
        Ok(Self { data, digest })
    }

    pub const fn digest(&self) -> SemanticDigest {
        self.digest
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

    pub fn sources(&self) -> &[SourceCatalogEntry] {
        &self.data.sources
    }
    pub(crate) fn owned_bytes(&self) -> usize {
        let mut bytes = self
            .data
            .reference_identity
            .capacity()
            .saturating_add(self.data.producer_version.capacity())
            .saturating_add(
                self.data
                    .sources
                    .capacity()
                    .saturating_mul(std::mem::size_of::<SourceCatalogEntry>()),
            );
        for source in &self.data.sources {
            for label in [
                &source.read_group,
                &source.sample_label,
                &source.library_label,
            ]
            .into_iter()
            .flatten()
            {
                bytes = bytes.saturating_add(label.capacity());
            }
            bytes = bytes.saturating_add(
                source
                    .roles
                    .capacity()
                    .saturating_mul(std::mem::size_of::<EvidenceRole>()),
            );
            let policies = &source.policies;
            if let Some(calibration) = &policies.calibration {
                bytes = bytes.saturating_add(calibration.description.capacity());
            }
            for policy in [
                &policies.fragment_interpretation,
                &policies.annotation,
                &policies.search,
                &policies.alignment,
                &policies.decision,
                &policies.validity_floor,
                &policies.mapq_policy,
                &policies.base_event_schema,
            ] {
                bytes = bytes.saturating_add(policy.name.capacity());
            }
            bytes = bytes.saturating_add(
                source
                    .adapter_candidates
                    .capacity()
                    .saturating_mul(std::mem::size_of::<AdapterCandidateSummary>()),
            );
            for adapter in &source.adapter_candidates {
                bytes = bytes
                    .saturating_add(adapter.name.capacity())
                    .saturating_add(adapter.sequence.capacity());
            }
        }
        bytes
    }
    pub fn source(&self, source_id: u64) -> Result<&SourceCatalogEntry, SemanticError> {
        self.data
            .sources
            .binary_search_by_key(&source_id, |source| source.source_id)
            .map(|index| &self.data.sources[index])
            .map_err(|_| invalid("source id is absent from the catalog"))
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
