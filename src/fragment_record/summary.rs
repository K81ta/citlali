//! Run-level mapping summary, counts, and logical input identity tallying.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use super::{
    AdapterCandidateSummary, EvidenceRole, FragmentRecord, KeyUnavailableReason,
    MappingPolicyProvenance, MappingState, MapqStatus, MoleculeKeyDerivability,
    ObservationAnnotation, PhysicalResolution, RunSemanticCatalog, SourceCatalogEntry,
};
use crate::input::ReadRole;
use crate::runtime::memory::{btree_bytes, MemoryAccount, MemoryBudget, MemoryCredit, MemoryError};

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct MappingCounts {
    pub equal_best_distinct_identity: u64,
    pub physical: PhysicalCounts,
    pub search: SearchCounts,
    pub component_confidence: ComponentCounts,
    pub reads_by_role: ReadCounts,
    pub molecule_keys: MoleculeKeyCounts,
    pub mapq_status: MapqStatusCounts,
    pub calibrated_mapq: BTreeMap<u8, u64>,
}

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct PhysicalCounts {
    pub paired_fragments: u64,
    pub direct_overlap_resolved: u64,
    pub adapter_resolved: u64,
    pub reference_resolved: u64,
    pub unresolved_pairs: u64,
    pub short_insert: u64,
    pub adapter_read_through: u64,
    pub overlap_adapter_conflict: u64,
    pub primer_observations: u64,
    pub technical_observations: u64,
    pub same_physical_observations: u64,
}

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct SearchCounts {
    pub seed_occurrences: u64,
    pub retained_anchors: u64,
    pub genomic_candidates: u64,
    pub unlocated_occurrences: u64,
    pub anchor_budget_reached: u64,
    pub route_anchors: [u64; 18],
}

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct ComponentCounts {
    pub multi_source_fragments: u64,
    pub components: u64,
    pub mapq_status: MapqStatusCounts,
    pub calibrated_mapq: BTreeMap<u8, u64>,
}

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct ReadCounts {
    pub r1: u64,
    pub r2: u64,
}

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct MoleculeKeyCounts {
    pub complete: u64,
    pub no_placement: u64,
    pub equal_best: u64,
    pub source_unresolved: u64,
    pub assay_not_enabled: u64,
    pub endpoint_unresolved: u64,
}

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct MapqStatusCounts {
    pub not_applicable: u64,
    pub calibrated: u64,
    pub uncalibrated: u64,
}

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct MappingMeasurements {
    /// Peak bytes charged to the mapper's managed MemoryBudget.
    pub mapper_memory_budget_high_water_bytes: Option<u64>,
    /// Present only when mapping temporary files have an instrumented peak.
    pub temporary_disk_high_water_bytes: Option<u64>,
    pub wall_time_ms: Option<u64>,
    pub cpu_time_ms: Option<u64>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct MappingSummary {
    pub fragments: u64,
    pub states: [u64; 2],
    pub counts: MappingCounts,
    pub measurements: MappingMeasurements,
    pub policies: Vec<MappingPolicyProvenance>,
    pub adapter: Vec<SourceAdapterSummary>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SourceAdapterSummary {
    pub source_id: u64,
    pub effective_source: String,
    pub candidates: Vec<AdapterCandidateSummary>,
}

impl MappingSummary {
    pub(crate) fn owned_bytes(&self) -> usize {
        let mut bytes = mapq_bytes(
            self.counts.calibrated_mapq.len(),
            self.counts.component_confidence.calibrated_mapq.len(),
        )
        .saturating_add(
            self.policies
                .capacity()
                .saturating_mul(std::mem::size_of::<MappingPolicyProvenance>()),
        )
        .saturating_add(
            self.adapter
                .capacity()
                .saturating_mul(std::mem::size_of::<SourceAdapterSummary>()),
        );
        for policies in &self.policies {
            bytes = bytes.saturating_add(policies_owned_bytes(policies));
        }
        for source in &self.adapter {
            bytes = bytes
                .saturating_add(source.effective_source.capacity())
                .saturating_add(
                    source
                        .candidates
                        .capacity()
                        .saturating_mul(std::mem::size_of::<AdapterCandidateSummary>()),
                );
            for candidate in &source.candidates {
                bytes = bytes
                    .saturating_add(candidate.name.capacity())
                    .saturating_add(candidate.sequence.capacity());
            }
        }
        bytes
    }
}

fn mapq_bytes(fragment_entries: usize, component_entries: usize) -> usize {
    btree_bytes::<u8, u64>(fragment_entries) + btree_bytes::<u8, u64>(component_entries)
}

fn policies_owned_bytes(p: &MappingPolicyProvenance) -> usize {
    [
        &p.fragment_interpretation,
        &p.annotation,
        &p.search,
        &p.alignment,
        &p.decision,
        &p.validity_floor,
        &p.mapq_policy,
        &p.base_event_schema,
    ]
    .into_iter()
    .map(|identity| identity.name.capacity())
    .sum::<usize>()
    .saturating_add(
        p.calibration
            .as_ref()
            .map_or(0, |c| c.description.capacity()),
    )
}

fn summary_catalog_bytes(catalog: &RunSemanticCatalog) -> usize {
    let sources = catalog.sources();
    let mut bytes = sources.len().saturating_mul(
        std::mem::size_of::<MappingPolicyProvenance>()
            + std::mem::size_of::<SourceAdapterSummary>(),
    );
    for source in sources {
        bytes = bytes
            .saturating_add(policies_owned_bytes(&source.policies))
            .saturating_add(source.policies.fragment_interpretation.name.capacity())
            .saturating_add(
                source
                    .adapter_candidates
                    .len()
                    .saturating_mul(std::mem::size_of::<AdapterCandidateSummary>()),
            );
        for candidate in &source.adapter_candidates {
            bytes = bytes
                .saturating_add(candidate.name.capacity())
                .saturating_add(candidate.sequence.capacity());
        }
    }
    bytes
}

pub(super) fn adapter_effective_source(source: &SourceCatalogEntry) -> &str {
    let name = &source.policies.fragment_interpretation.name;
    name.strip_prefix("fragment-interpretation/")
        .unwrap_or(name)
}

fn adapter_summaries(catalog: &RunSemanticCatalog) -> Vec<SourceAdapterSummary> {
    catalog
        .sources()
        .iter()
        .map(|source| SourceAdapterSummary {
            source_id: source.source_id,
            effective_source: adapter_effective_source(source).to_owned(),
            candidates: source.adapter_candidates.clone(),
        })
        .collect()
}

fn hash_bytes(hasher: &mut Sha256, bytes: &[u8]) {
    hasher.update((bytes.len() as u64).to_le_bytes());
    hasher.update(bytes);
}

fn add_input_identity(hasher: &mut Sha256, record: &FragmentRecord) {
    hasher.update(record.fragment_id.source_id().to_le_bytes());
    hasher.update(record.fragment_id.source_ordinal().to_le_bytes());
    hash_bytes(hasher, &record.qname);
    for read in [Some(&record.r1), record.r2.as_ref()] {
        hasher.update([u8::from(read.is_some())]);
        if let Some(read) = read {
            hash_bytes(hasher, &read.sequence);
            hash_bytes(hasher, &read.quality);
        }
    }
}

fn covered_observations(
    annotations: &[ObservationAnnotation],
    role: ReadRole,
    read_len: u64,
    predicate: impl Fn(&ObservationAnnotation) -> bool,
) -> u64 {
    let mut first: Option<(u64, u64)> = None;
    let mut intervals: Vec<(u64, u64)> = Vec::new();
    for annotation in annotations {
        if annotation.role != role || !predicate(annotation) {
            continue;
        }
        let start = annotation.raw_start.min(read_len);
        let end = annotation.raw_end.min(read_len);
        if start >= end {
            continue;
        }
        if intervals.is_empty() {
            match first {
                None => first = Some((start, end)),
                Some(prev) => {
                    intervals.push(prev);
                    intervals.push((start, end));
                }
            }
        } else {
            intervals.push((start, end));
        }
    }
    if intervals.is_empty() {
        return first.map_or(0, |(start, end)| end - start);
    }
    intervals.sort_unstable();
    let mut total = 0u64;
    let (mut cur_start, mut cur_end) = intervals[0];
    for (start, end) in intervals.into_iter().skip(1) {
        if start <= cur_end {
            cur_end = cur_end.max(end);
        } else {
            total += cur_end - cur_start;
            cur_start = start;
            cur_end = end;
        }
    }
    total + (cur_end - cur_start)
}

fn count_state(counts: &mut [u64; 2], state: MappingState) {
    let index = match state {
        MappingState::Mapped => 0,
        MappingState::Unmapped => 1,
    };
    counts[index] += 1;
}

fn add_unbounded(total: &mut u64, value: u64, field: &'static str) -> Result<(), TallyError> {
    *total = total
        .checked_add(value)
        .ok_or(TallyError::Overflow(field))?;
    Ok(())
}

#[derive(Debug)]
pub(crate) enum TallyError {
    Resource(MemoryError),
    Overflow(&'static str),
}

impl std::fmt::Display for TallyError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Resource(error) => error.fmt(f),
            Self::Overflow(field) => write!(f, "mapping summary counter overflow: {field}"),
        }
    }
}

impl std::error::Error for TallyError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Resource(error) => Some(error),
            Self::Overflow(_) => None,
        }
    }
}

impl From<MemoryError> for TallyError {
    fn from(error: MemoryError) -> Self {
        Self::Resource(error)
    }
}

fn count_record(
    counts: &mut MappingCounts,
    record: &FragmentRecord,
    source: &SourceCatalogEntry,
) -> Result<MoleculeKeyDerivability, TallyError> {
    if record.equal_best_distinct_identity {
        counts.equal_best_distinct_identity += 1;
    }
    if let Some(r2) = &record.r2 {
        counts.physical.paired_fragments += 1;
        match record.physical.resolution {
            PhysicalResolution::DirectOverlap => counts.physical.direct_overlap_resolved += 1,
            PhysicalResolution::AdapterSupported => counts.physical.adapter_resolved += 1,
            PhysicalResolution::ReferenceSupported => counts.physical.reference_resolved += 1,
            PhysicalResolution::Unresolved => counts.physical.unresolved_pairs += 1,
            PhysicalResolution::SingleEnd => {}
        }
        if record
            .physical
            .fragment_length
            .is_some_and(|length| length < record.r1.sequence.len().min(r2.sequence.len()) as u64)
        {
            counts.physical.short_insert += 1;
        }
    }
    if record.physical.adapter_read_through {
        counts.physical.adapter_read_through += 1;
    }
    if record.physical.overlap_adapter_conflict {
        counts.physical.overlap_adapter_conflict += 1;
    }
    add_unbounded(
        &mut counts.physical.same_physical_observations,
        record.physical.same_physical_observations,
        "physical.same_physical_observations",
    )?;
    for (role, read) in [
        (ReadRole::R1, Some(&record.r1)),
        (ReadRole::R2, record.r2.as_ref()),
    ] {
        if let Some(read) = read {
            let read_len = read.sequence.len() as u64;
            counts.physical.primer_observations +=
                covered_observations(&record.annotations, role, read_len, |a| a.primer);
            counts.physical.technical_observations +=
                covered_observations(&record.annotations, role, read_len, |a| a.technical);
        }
    }
    let search = record.search;
    add_unbounded(
        &mut counts.search.seed_occurrences,
        search.seed_occurrences,
        "search.seed_occurrences",
    )?;
    add_unbounded(
        &mut counts.search.retained_anchors,
        search.retained_anchors,
        "search.retained_anchors",
    )?;
    add_unbounded(
        &mut counts.search.genomic_candidates,
        search.genomic_candidates,
        "search.genomic_candidates",
    )?;
    add_unbounded(
        &mut counts.search.unlocated_occurrences,
        search.unlocated_occurrences,
        "search.unlocated_occurrences",
    )?;
    if search.anchor_budget_reached {
        counts.search.anchor_budget_reached += 1;
    }
    for (total, value) in counts
        .search
        .route_anchors
        .iter_mut()
        .zip(search.route_anchors)
    {
        add_unbounded(total, value, "search.route_anchors")?;
    }
    if record.component_confidence.len() > 1 {
        counts.component_confidence.multi_source_fragments += 1;
        for component in &record.component_confidence {
            counts.component_confidence.components += 1;
            match component.mapq_status {
                MapqStatus::NotApplicable => {
                    counts.component_confidence.mapq_status.not_applicable += 1;
                }
                MapqStatus::Uncalibrated => {
                    counts.component_confidence.mapq_status.uncalibrated += 1;
                }
                MapqStatus::Calibrated(q) => {
                    counts.component_confidence.mapq_status.calibrated += 1;
                    *counts
                        .component_confidence
                        .calibrated_mapq
                        .entry(q)
                        .or_default() += 1;
                }
            }
        }
    }
    for role in &source.roles {
        match role {
            EvidenceRole::R1 => counts.reads_by_role.r1 += 1,
            EvidenceRole::R2 => counts.reads_by_role.r2 += 1,
        }
    }
    let derivability = record.molecule_key(source.molecule_grouping);
    match &derivability {
        MoleculeKeyDerivability::Complete(_) => counts.molecule_keys.complete += 1,
        MoleculeKeyDerivability::Unavailable(KeyUnavailableReason::NoPlacement) => {
            counts.molecule_keys.no_placement += 1;
        }
        MoleculeKeyDerivability::Unavailable(KeyUnavailableReason::EqualBest) => {
            counts.molecule_keys.equal_best += 1;
        }
        MoleculeKeyDerivability::Unavailable(KeyUnavailableReason::SourceUnresolved) => {
            counts.molecule_keys.source_unresolved += 1;
        }
        MoleculeKeyDerivability::Unavailable(KeyUnavailableReason::AssayNotEnabled) => {
            counts.molecule_keys.assay_not_enabled += 1;
        }
        MoleculeKeyDerivability::Unavailable(KeyUnavailableReason::EndpointUnresolved) => {
            counts.molecule_keys.endpoint_unresolved += 1;
        }
    }
    match record.mapq_status {
        MapqStatus::NotApplicable => counts.mapq_status.not_applicable += 1,
        MapqStatus::Calibrated(value) => {
            *counts.calibrated_mapq.entry(value).or_default() += 1;
            counts.mapq_status.calibrated += 1;
        }
        MapqStatus::Uncalibrated => counts.mapq_status.uncalibrated += 1,
    }
    Ok(derivability)
}

pub(crate) struct MappingTally {
    input_hash: Sha256,
    fragments: u64,
    states: [u64; 2],
    counts: MappingCounts,
    account: MemoryAccount,
}

impl MappingTally {
    pub(crate) fn new(memory: &MemoryBudget) -> Self {
        let mut input_hash = Sha256::new();
        input_hash.update(b"CITLALI-LOGICAL-INPUT-V1\0");
        Self {
            input_hash,
            fragments: 0,
            states: [0; 2],
            counts: MappingCounts::default(),
            account: MemoryAccount::new(memory, 0),
        }
    }

    pub(crate) fn push(
        &mut self,
        record: &FragmentRecord,
        catalog: &RunSemanticCatalog,
    ) -> Result<MoleculeKeyDerivability, TallyError> {
        let mut fragment_entries = self.counts.calibrated_mapq.len();
        let component_mapq = &self.counts.component_confidence.calibrated_mapq;
        let mut component_entries = component_mapq.len();
        if let MapqStatus::Calibrated(q) = record.mapq_status {
            fragment_entries += usize::from(!self.counts.calibrated_mapq.contains_key(&q));
        }
        if record.component_confidence.len() > 1 {
            let mut seen = [false; 256];
            for component in &record.component_confidence {
                if let MapqStatus::Calibrated(q) = component.mapq_status
                    && !std::mem::replace(&mut seen[usize::from(q)], true)
                    && !component_mapq.contains_key(&q)
                {
                    component_entries += 1;
                }
            }
        }
        self.account
            .ensure(mapq_bytes(fragment_entries, component_entries))?;
        let source = catalog
            .source(record.fragment_id.source_id())
            .expect("record source is present in run catalog");
        let derivability = count_record(&mut self.counts, record, source)?;
        count_state(&mut self.states, record.state);
        add_input_identity(&mut self.input_hash, record);
        self.fragments += 1;
        Ok(derivability)
    }

    pub(crate) fn finish(
        mut self,
        catalog: &RunSemanticCatalog,
    ) -> Result<([u8; 32], MappingSummary, MemoryCredit), MemoryError> {
        let logical_input_identity = self.logical_input_identity();
        self.account
            .ensure(summary_catalog_bytes(catalog).saturating_add(self.account.accounted_bytes))?;
        let summary = MappingSummary {
            fragments: self.fragments,
            states: self.states,
            counts: self.counts,
            measurements: MappingMeasurements::default(),
            policies: catalog
                .sources()
                .iter()
                .map(|source| source.policies.clone())
                .collect(),
            adapter: adapter_summaries(catalog),
        };
        let credit = self
            .account
            .split_off_bytes(self.account.accounted_bytes)
            .expect("accounted bytes fit");
        Ok((logical_input_identity, summary, credit))
    }

    pub(super) fn fragments(&self) -> u64 {
        self.fragments
    }

    pub(super) fn states(&self) -> [u64; 2] {
        self.states
    }

    pub(super) fn counts(&self) -> &MappingCounts {
        &self.counts
    }

    pub(super) fn logical_input_identity(&self) -> [u8; 32] {
        self.input_hash.clone().finalize().into()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn covered_observations_matches_per_base_union_for_overlapping_annotations() {
        let annotations = vec![
            ObservationAnnotation {
                role: ReadRole::R1,
                raw_start: 5,
                raw_end: 10,
                primer: true,
                technical: false,
                terminal_technical: false,
            },
            ObservationAnnotation {
                role: ReadRole::R1,
                raw_start: 0,
                raw_end: 6,
                primer: true,
                technical: true,
                terminal_technical: false,
            },
            ObservationAnnotation {
                role: ReadRole::R1,
                raw_start: 2,
                raw_end: 4,
                primer: true,
                technical: false,
                terminal_technical: false,
            },
            ObservationAnnotation {
                role: ReadRole::R1,
                raw_start: 10,
                raw_end: 13,
                primer: true,
                technical: true,
                terminal_technical: true,
            },
            ObservationAnnotation {
                role: ReadRole::R1,
                raw_start: 15,
                raw_end: 20,
                primer: false,
                technical: true,
                terminal_technical: true,
            },
            ObservationAnnotation {
                role: ReadRole::R2,
                raw_start: 0,
                raw_end: 8,
                primer: true,
                technical: true,
                terminal_technical: false,
            },
        ];
        for role in [ReadRole::R1, ReadRole::R2] {
            let read_len = 18_u64;
            let brute_primer = (0..read_len)
                .filter(|&offset| {
                    annotations.iter().any(|a| {
                        a.role == role && a.primer && a.raw_start <= offset && offset < a.raw_end
                    })
                })
                .count() as u64;
            let brute_technical = (0..read_len)
                .filter(|&offset| {
                    annotations.iter().any(|a| {
                        a.role == role && a.technical && a.raw_start <= offset && offset < a.raw_end
                    })
                })
                .count() as u64;
            assert_eq!(
                covered_observations(&annotations, role, read_len, |a| a.primer),
                brute_primer
            );
            assert_eq!(
                covered_observations(&annotations, role, read_len, |a| a.technical),
                brute_technical
            );
        }
    }

    #[test]
    fn tally_rejects_overflowing_unbounded_wire_counters() {
        use crate::fragment_record::{
            AnalysisMode, MappingPolicyProvenance, MoleculeGroupingPolicy, PhysicalFragmentFacts,
            PolicyIdentity, RawInterval, RawTemplateRead, SearchDiagnostics,
        };

        let policy = || PolicyIdentity {
            name: "test".to_owned(),
            parameters: [0; 32],
        };
        let catalog = RunSemanticCatalog::new(
            "sha256:0000000000000000000000000000000000000000000000000000000000000000",
            AnalysisMode::Dna,
            vec![SourceCatalogEntry {
                molecule_grouping: MoleculeGroupingPolicy::None,
                source_id: 1,
                sample_id: 1,
                library_id: 1,
                read_group: None,
                sample_label: None,
                library_label: None,
                roles: vec![EvidenceRole::R1],
                policies: MappingPolicyProvenance {
                    calibration: None,
                    fragment_interpretation: policy(),
                    annotation: policy(),
                    search: policy(),
                    alignment: policy(),
                    decision: policy(),
                    validity_floor: policy(),
                    mapq_policy: policy(),
                    base_event_schema: policy(),
                },
                adapter_candidates: Vec::new(),
            }],
        )
        .unwrap();
        let make_record =
            |ordinal: u64, seed_occurrences: u64, same_physical: u64| FragmentRecord {
                fragment_id: serde_json::from_value(serde_json::json!({
                    "source_id": 1,
                    "source_ordinal": ordinal,
                }))
                .unwrap(),
                global_ordinal: ordinal,
                qname: b"r".to_vec(),
                r1: RawTemplateRead {
                    sequence: b"ACGT".to_vec(),
                    quality: b"IIII".to_vec(),
                    template_intervals: vec![RawInterval { start: 0, end: 4 }],
                },
                r2: None,
                annotations: Vec::new(),
                physical: PhysicalFragmentFacts {
                    same_physical_observations: same_physical,
                    ..PhysicalFragmentFacts::default()
                },
                state: MappingState::Unmapped,
                equal_best_distinct_identity: false,
                search: SearchDiagnostics {
                    seed_occurrences,
                    ..SearchDiagnostics::default()
                },
                representative: None,
                all_best: None,
                mapq_status: MapqStatus::NotApplicable,
                mapq_evidence: None,
                component_confidence: Vec::new(),
            };
        let memory = MemoryBudget::new(1024 * 1024).unwrap();
        let mut tally = MappingTally::new(&memory);
        tally.push(&make_record(0, u64::MAX, 0), &catalog).unwrap();
        let error = tally.push(&make_record(1, 1, 0), &catalog).unwrap_err();
        assert!(matches!(
            error,
            TallyError::Overflow("search.seed_occurrences")
        ));

        let mut tally = MappingTally::new(&memory);
        tally.push(&make_record(0, 0, u64::MAX), &catalog).unwrap();
        let error = tally.push(&make_record(1, 0, 1), &catalog).unwrap_err();
        assert!(matches!(
            error,
            TallyError::Overflow("physical.same_physical_observations")
        ));
    }
}
