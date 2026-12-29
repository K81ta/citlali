//! Run metadata stored with the fragment records.

use std::error::Error;
use std::fmt;

use serde::{Deserialize, Serialize};

use super::ends::FragmentEndIntervals;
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

/// A sequencing technology in the `PL` list of the SAM specification.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub struct SamPlatform(&'static str);

impl SamPlatform {
    pub const fn as_str(self) -> &'static str {
        self.0
    }
}

impl<'de> Deserialize<'de> for SamPlatform {
    fn deserialize<D: serde::Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        let name = String::deserialize(deserializer)?;
        name.parse().map_err(serde::de::Error::custom)
    }
}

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

/// The `@RG` values of an export. An absent value keeps the saved one.
#[derive(Debug, Clone, Default)]
pub struct ReadGroupOverrides {
    pub read_group: Option<String>,
    pub sample: Option<String>,
    pub library: Option<String>,
    pub platform: Option<SamPlatform>,
}

impl ReadGroupOverrides {
    /// Refuse a value that BAM cannot hold.
    pub(crate) fn validate(&self) -> Result<(), String> {
        match invalid_bam_field(
            self.read_group.as_deref(),
            self.sample.as_deref(),
            self.library.as_deref(),
            self.platform,
        ) {
            Some((tag, option)) => {
                Err(format!("{option} ({tag}) must be nonempty printable ASCII"))
            }
            None => Ok(()),
        }
    }
}

// BAM requires printable ASCII. The archive itself permits non-ASCII labels.
fn invalid_bam_field(
    read_group: Option<&str>,
    sample: Option<&str>,
    library: Option<&str>,
    platform: Option<SamPlatform>,
) -> Option<(&'static str, &'static str)> {
    [
        ("ID", "--rg", read_group),
        ("SM", "--sample", sample),
        ("LB", "--library", library),
        ("PL", "--platform", platform.map(SamPlatform::as_str)),
    ]
    .into_iter()
    .find_map(|(tag, option, value)| {
        value
            .is_some_and(|s| s.is_empty() || s.bytes().any(|b| !(b' '..=b'~').contains(&b)))
            .then_some((tag, option))
    })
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
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub platform: Option<SamPlatform>,
    pub paired: bool,
    pub molecule_grouping: super::MoleculeGroupingPolicy,
    pub end_intervals: FragmentEndIntervals,
    pub adapter_candidates: Vec<AdapterCandidateSummary>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub adapter_selection: Option<super::AdapterSelection>,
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
            platform: None,
            paired,
            molecule_grouping: super::MoleculeGroupingPolicy::None,
            end_intervals,
            adapter_candidates: Vec::new(),
            adapter_selection: None,
        }
    }

    /// The first given `@RG` value that BAM cannot hold, as its tag and option.
    pub(crate) fn invalid_read_group_field(&self) -> Option<(&'static str, &'static str)> {
        invalid_bam_field(
            self.read_group.as_deref(),
            self.sample_label.as_deref(),
            self.library_label.as_deref(),
            self.platform,
        )
    }

    fn labels(&self) -> impl Iterator<Item = (&'static str, &String)> {
        [
            ("read group", self.read_group.as_ref()),
            ("sample", self.sample_label.as_ref()),
            ("library", self.library_label.as_ref()),
        ]
        .into_iter()
        .filter_map(|(kind, label)| label.map(|label| (kind, label)))
    }

    fn override_read_group(&mut self, given: ReadGroupOverrides) {
        self.read_group = given.read_group.or(self.read_group.take());
        self.sample_label = given.sample.or(self.sample_label.take());
        self.library_label = given.library.or(self.library_label.take());
        self.platform = given.platform.or(self.platform);
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct CatalogData {
    reference_identity: String,
    producer_version: String,
    analysis_mode: AnalysisMode,
    max_mate_gap: u64,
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
            max_mate_gap: crate::mapper::policy::DEFAULT_MAX_MATE_GAP,
            library,
        })
    }

    fn from_data(data: CatalogData) -> Result<Self, SemanticError> {
        let library = &data.library;
        for (kind, value) in library.labels() {
            if value.is_empty() || value.bytes().any(|byte| byte.is_ascii_control()) {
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

    /// Replace the saved `@RG` values that an export gives, once they are checked.
    pub(crate) fn with_read_group(mut self, given: ReadGroupOverrides) -> Self {
        self.data.library.override_read_group(given);
        self
    }

    pub(crate) fn with_max_mate_gap(mut self, gap: u64) -> Self {
        self.data.max_mate_gap = gap;
        self
    }

    pub(crate) fn max_mate_gap(&self) -> u64 {
        self.data.max_mate_gap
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
        for (_, label) in library.labels() {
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
        if bytes.len() > byte_limit {
            return Err(invalid(
                "encoded semantic record exceeds configured byte limit",
            ));
        }
        let data: CatalogData =
            serde_json::from_slice(bytes).map_err(|error| invalid(error.to_string()))?;
        Self::from_data(data)
    }
}
