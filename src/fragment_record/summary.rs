//! Run-level mapping summary and counts.

use serde::{Deserialize, Serialize};

use super::{
    FragmentRecord, KeyUnavailableReason, MappingState, MoleculeKeyDerivability,
    ObservationAnnotation, PhysicalResolution, RunSemanticCatalog,
};
use crate::input::ReadRole;

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct MappingCounts {
    pub equal_best_distinct_identity: u64,
    pub physical: PhysicalCounts,
    pub search_limited: u64,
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
    pub technical_observations: u64,
    pub same_physical_observations: u64,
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

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct MappingSummary {
    pub fragments: u64,
    pub states: [u64; 2],
    pub counts: MappingCounts,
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
    paired: bool,
) -> Result<(), TallyError> {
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
    } else if record.physical.fragment_length.is_some() {
        // An adapter is the only source of a single-end fragment length.
        counts.physical.adapter_resolved += 1;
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
    counts.search_limited += u64::from(record.search_limited);
    if record.component_confidence.len() > 1 {
        counts.component_confidence.multi_source_fragments += 1;
        counts.component_confidence.components += record.component_confidence.len() as u64;
    }
    counts.reads_by_role.r1 += 1;
    counts.reads_by_role.r2 += u64::from(paired);
    Ok(())
}

impl MoleculeKeyCounts {
    pub(crate) fn add_unavailable(&mut self, reason: KeyUnavailableReason) {
        match reason {
            KeyUnavailableReason::NoPlacement => self.no_placement += 1,
            KeyUnavailableReason::EqualBest => self.equal_best += 1,
            KeyUnavailableReason::SourceUnresolved => self.source_unresolved += 1,
            KeyUnavailableReason::AssayNotEnabled => self.assay_not_enabled += 1,
            KeyUnavailableReason::EndpointUnresolved => self.endpoint_unresolved += 1,
        }
    }
}

impl MappingCounts {
    /// Compare facts encoded by the records and their header, not conclusions
    /// derived by the producer's version of the molecule-key rules.
    fn same_encoded_facts(&self, other: &Self) -> bool {
        let Self {
            equal_best_distinct_identity,
            physical,
            search_limited,
            component_confidence,
            reads_by_role,
            molecule_keys: _,
        } = self;
        *equal_best_distinct_identity == other.equal_best_distinct_identity
            && *physical == other.physical
            && *search_limited == other.search_limited
            && *component_confidence == other.component_confidence
            && *reads_by_role == other.reads_by_role
    }

    fn merge(&mut self, block: Self) -> Result<(), TallyError> {
        // Names every field, so that a new one cannot be forgotten.
        macro_rules! merge {
            ($($group:ident: $ty:ident { $($field:ident),* })*) => {$(
                let $ty { $($field,)* } = block.$group;
                $(add_unbounded(
                    &mut self.$group.$field,
                    $field,
                    concat!(stringify!($group), ".", stringify!($field)),
                )?;)*
            )*};
        }
        self.equal_best_distinct_identity += block.equal_best_distinct_identity;
        self.search_limited += block.search_limited;
        merge! {
            physical: PhysicalCounts {
                paired_fragments, direct_overlap_resolved, adapter_resolved, reference_resolved,
                unresolved_pairs, short_insert,
                technical_observations, same_physical_observations
            }
            component_confidence: ComponentCounts { multi_source_fragments, components }
            reads_by_role: ReadCounts { r1, r2 }
            molecule_keys: MoleculeKeyCounts {
                complete, no_placement, equal_best, source_unresolved, assay_not_enabled,
                endpoint_unresolved
            }
        }
        Ok(())
    }
}

impl MappingSummary {
    pub(crate) fn push(
        &mut self,
        record: &FragmentRecord,
        catalog: &RunSemanticCatalog,
    ) -> Result<MoleculeKeyDerivability, TallyError> {
        let source = catalog.library();
        self.push_encoded_facts(record, source.paired)?;
        let key = record.molecule_key(source.molecule_grouping);
        match key {
            MoleculeKeyDerivability::Complete(_) => self.counts.molecule_keys.complete += 1,
            MoleculeKeyDerivability::Unavailable(reason) => {
                self.counts.molecule_keys.add_unavailable(reason);
            }
        }
        Ok(key)
    }

    pub(crate) fn push_encoded_facts(
        &mut self,
        record: &FragmentRecord,
        paired: bool,
    ) -> Result<(), TallyError> {
        count_record(&mut self.counts, record, paired)?;
        count_state(&mut self.states, record.state);
        self.fragments += 1;
        Ok(())
    }

    pub(crate) fn same_encoded_facts(&self, other: &Self) -> bool {
        self.fragments == other.fragments
            && self.states == other.states
            && self.counts.same_encoded_facts(&other.counts)
    }

    pub(crate) fn append(&mut self, block: Self) -> Result<(), TallyError> {
        self.counts.merge(block.counts)?;
        for (total, value) in self.states.iter_mut().zip(block.states) {
            *total += value;
        }
        self.fragments += block.fragments;
        Ok(())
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
            AnalysisMode, FragmentEndIntervals, LibraryMetadata, MoleculeGroupingPolicy,
            PhysicalFragmentFacts, RawInterval, RawTemplateRead,
        };

        let catalog = RunSemanticCatalog::new(
            "sha256:0000000000000000000000000000000000000000000000000000000000000000",
            AnalysisMode::Dna,
            LibraryMetadata {
                molecule_grouping: MoleculeGroupingPolicy::None,

                read_group: None,
                sample_label: None,
                library_label: None,
                paired: false,
                end_intervals: FragmentEndIntervals::default(),
                adapter_candidates: Vec::new(),
            },
        )
        .unwrap();
        let make_record = |ordinal: u64, same_physical: u64| FragmentRecord {
            ordinal,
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
            search_limited: false,
            representative: None,
            all_best: None,
            mapq_evidence: None,
            component_confidence: Vec::new(),
        };
        let mut tally = MappingSummary::default();
        tally.push(&make_record(0, u64::MAX), &catalog).unwrap();
        let error = tally.push(&make_record(1, 1), &catalog).unwrap_err();
        assert!(matches!(
            error,
            TallyError("physical.same_physical_observations")
        ));
    }
}
