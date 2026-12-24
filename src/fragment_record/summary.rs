//! Run-level mapping summary, counts, and logical input identity tallying.

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use super::{
    EvidenceRole, FragmentRecord, KeyUnavailableReason, MappingState, MoleculeKeyDerivability,
    ObservationAnnotation, PhysicalResolution, RunSemanticCatalog, SourceCatalogEntry,
};
use crate::input::ReadRole;

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct MappingCounts {
    pub equal_best_distinct_identity: u64,
    pub physical: PhysicalCounts,
    pub search: SearchCounts,
    pub component_confidence: ComponentCounts,
    pub reads_by_role: ReadCounts,
    pub molecule_keys: MoleculeKeyCounts,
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

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct MappingSummary {
    pub fragments: u64,
    pub states: [u64; 2],
    pub counts: MappingCounts,
}

fn hash_bytes(add: &mut impl FnMut(&[u8]), bytes: &[u8]) {
    add(&(bytes.len() as u64).to_le_bytes());
    add(bytes);
}

/// Passes the bytes of the input digest to `add`, in order.
pub(crate) fn add_input_identity(record: &FragmentRecord, mut add: impl FnMut(&[u8])) {
    add(&record.fragment_id.source_id().to_le_bytes());
    add(&record.fragment_id.source_ordinal().to_le_bytes());
    hash_bytes(&mut add, &record.qname);
    for read in [Some(&record.r1), record.r2.as_ref()] {
        add(&[u8::from(read.is_some())]);
        if let Some(read) = read {
            hash_bytes(&mut add, &read.sequence);
            hash_bytes(&mut add, &read.quality);
        }
    }
}

fn covered_observations(
    annotations: &[ObservationAnnotation],
    role: ReadRole,
    read_len: u64,
) -> u64 {
    let mut first: Option<(u64, u64)> = None;
    let mut intervals: Vec<(u64, u64)> = Vec::new();
    for annotation in annotations {
        if annotation.role != role {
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
    *total = total.checked_add(value).ok_or(TallyError(field))?;
    Ok(())
}

#[derive(Debug)]
pub(crate) struct TallyError(&'static str);

impl std::fmt::Display for TallyError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "mapping summary counter overflow: {}", self.0)
    }
}

impl std::error::Error for TallyError {}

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
            counts.physical.technical_observations +=
                covered_observations(&record.annotations, role, read_len);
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
        counts.component_confidence.components += record.component_confidence.len() as u64;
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
    Ok(derivability)
}

impl MappingCounts {
    fn merge(&mut self, block: Self) -> Result<(), TallyError> {
        // Names every field, so that a new one cannot be forgotten.
        macro_rules! merge {
            ($($group:ident: $ty:ident { $($field:ident),* $(; $rest:ident)? })*) => {$(
                let $ty { $($field,)* $($rest)? } = block.$group;
                $(add_unbounded(
                    &mut self.$group.$field,
                    $field,
                    concat!(stringify!($group), ".", stringify!($field)),
                )?;)*
            )*};
        }
        self.equal_best_distinct_identity += block.equal_best_distinct_identity;
        merge! {
            physical: PhysicalCounts {
                paired_fragments, direct_overlap_resolved, adapter_resolved, reference_resolved,
                unresolved_pairs, short_insert, adapter_read_through, overlap_adapter_conflict,
                technical_observations, same_physical_observations
            }
            search: SearchCounts {
                seed_occurrences, retained_anchors, genomic_candidates, unlocated_occurrences,
                anchor_budget_reached; route_anchors
            }
            component_confidence: ComponentCounts { multi_source_fragments, components }
            reads_by_role: ReadCounts { r1, r2 }
            molecule_keys: MoleculeKeyCounts {
                complete, no_placement, equal_best, source_unresolved, assay_not_enabled,
                endpoint_unresolved
            }
        }
        let totals = &mut self.search.route_anchors;
        for (total, value) in totals.iter_mut().zip(route_anchors) {
            add_unbounded(total, value, "search.route_anchors")?;
        }
        Ok(())
    }
}

pub(crate) struct MappingTally {
    input_hash: Sha256,
    fragments: u64,
    states: [u64; 2],
    counts: MappingCounts,
}

impl MappingTally {
    pub(crate) fn new() -> Self {
        let mut input_hash = Sha256::new();
        input_hash.update(b"CITLALI-LOGICAL-INPUT\0");
        Self {
            input_hash,
            fragments: 0,
            states: [0; 2],
            counts: MappingCounts::default(),
        }
    }

    pub(crate) fn push(
        &mut self,
        record: &FragmentRecord,
        catalog: &RunSemanticCatalog,
    ) -> Result<MoleculeKeyDerivability, TallyError> {
        let derivability = self.count(record, catalog)?;
        add_input_identity(record, |bytes| self.input_hash.update(bytes));
        Ok(derivability)
    }

    /// Leaves out the input digest, which depends on the order of the records.
    pub(crate) fn count(
        &mut self,
        record: &FragmentRecord,
        catalog: &RunSemanticCatalog,
    ) -> Result<MoleculeKeyDerivability, TallyError> {
        let source = catalog
            .source(record.fragment_id.source_id())
            .expect("record source is present in run catalog");
        let derivability = count_record(&mut self.counts, record, source)?;
        count_state(&mut self.states, record.state);
        self.fragments += 1;
        Ok(derivability)
    }

    /// Adds the counts of the next block and the bytes of its input digest.
    pub(super) fn append(&mut self, block: Self, input: &[u8]) -> Result<(), TallyError> {
        self.counts.merge(block.counts)?;
        for (total, value) in self.states.iter_mut().zip(block.states) {
            *total += value;
        }
        self.input_hash.update(input);
        self.fragments += block.fragments;
        Ok(())
    }

    pub(crate) fn finish(self) -> ([u8; 32], MappingSummary) {
        (
            self.logical_input_identity(),
            MappingSummary {
                fragments: self.fragments,
                states: self.states,
                counts: self.counts,
            },
        )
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
            },
            ObservationAnnotation {
                role: ReadRole::R1,
                raw_start: 0,
                raw_end: 6,
            },
            ObservationAnnotation {
                role: ReadRole::R1,
                raw_start: 2,
                raw_end: 4,
            },
            ObservationAnnotation {
                role: ReadRole::R1,
                raw_start: 10,
                raw_end: 13,
            },
            ObservationAnnotation {
                role: ReadRole::R1,
                raw_start: 15,
                raw_end: 20,
            },
            ObservationAnnotation {
                role: ReadRole::R2,
                raw_start: 0,
                raw_end: 8,
            },
        ];
        for role in [ReadRole::R1, ReadRole::R2] {
            let read_len = 18_u64;
            let brute_technical = (0..read_len)
                .filter(|&offset| {
                    annotations
                        .iter()
                        .any(|a| a.role == role && a.raw_start <= offset && offset < a.raw_end)
                })
                .count() as u64;
            assert_eq!(
                covered_observations(&annotations, role, read_len),
                brute_technical
            );
        }
    }

    #[test]
    fn tally_rejects_overflowing_unbounded_wire_counters() {
        use crate::fragment_record::{
            AnalysisMode, FragmentEndIntervals, MoleculeGroupingPolicy, PhysicalFragmentFacts,
            RawInterval, RawTemplateRead, SearchDiagnostics,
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
                end_intervals: FragmentEndIntervals::default(),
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
                mapq_evidence: None,
                component_confidence: Vec::new(),
            };
        let mut tally = MappingTally::new();
        tally.push(&make_record(0, u64::MAX, 0), &catalog).unwrap();
        let error = tally.push(&make_record(1, 1, 0), &catalog).unwrap_err();
        assert!(matches!(error, TallyError("search.seed_occurrences")));

        let mut tally = MappingTally::new();
        tally.push(&make_record(0, 0, u64::MAX), &catalog).unwrap();
        let error = tally.push(&make_record(1, 0, 1), &catalog).unwrap_err();
        assert!(matches!(
            error,
            TallyError("physical.same_physical_observations")
        ));
    }
}
