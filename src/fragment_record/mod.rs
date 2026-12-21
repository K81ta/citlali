//! Owned mapping result passed to durable and downstream consumers.
//!
//! The durable record keeps raw FASTQ observations, selected representative alignment,
//! all-optimal raw/reference invariants, confidence and molecule-eligibility facts.

use std::ops::Range;

use crate::input::{FragmentId, ReadRole};

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AnalysisMode {
    Dna,
    Meth,
    MethDirectional,
    MethPbat,
}

#[derive(
    Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, serde::Serialize, serde::Deserialize,
)]
pub enum GenomicOrientation {
    Forward,
    Reverse,
}

impl GenomicOrientation {
    pub(crate) fn reverses(self, role: ReadRole) -> bool {
        (self == Self::Reverse) != (role == ReadRole::R2)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum SegmentTransitionKind {
    ObservedSplit,
    UnobservedTransition,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum MappingState {
    Mapped,
    Unmapped,
}

/// Semantic event emitted by final alignment.
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, serde::Serialize, serde::Deserialize,
)]
pub enum BaseEvent {
    Exact,
    ChemistryConsistent,
    OtherSubstitution,
    Insertion,
    Deletion,
    Unresolved,
}

#[derive(
    Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, serde::Serialize, serde::Deserialize,
)]
pub struct RawInterval {
    pub start: u64,
    pub end: u64,
}

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct RawTemplateRead {
    pub sequence: Vec<u8>,
    pub quality: Vec<u8>,
    pub template_intervals: Vec<RawInterval>,
}

#[derive(
    Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, serde::Serialize, serde::Deserialize,
)]
pub struct RawObservationKey {
    pub role: ReadRole,
    pub raw_offset: u64,
}

#[derive(
    Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, serde::Serialize, serde::Deserialize,
)]
pub struct RawAtom {
    pub first: RawObservationKey,
    pub second: Option<RawObservationKey>,
}

impl RawAtom {
    pub(crate) fn normalized(first: RawObservationKey, second: Option<RawObservationKey>) -> Self {
        match second {
            Some(second) if second < first => Self {
                first: second,
                second: Some(first),
            },
            second => Self { first, second },
        }
    }

    pub fn observations(self) -> impl Iterator<Item = RawObservationKey> {
        [Some(self.first), self.second].into_iter().flatten()
    }

    pub fn contains(self, raw: RawObservationKey) -> bool {
        self.first == raw || self.second == Some(raw)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct EditRun {
    pub event: BaseEvent,
    pub length: u64,
}

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct RepresentativeSegment {
    pub contig_id: u64,
    pub orientation: GenomicOrientation,
    pub reference_range: Range<u64>,
    pub columns: Vec<(Option<RawAtom>, Option<u64>)>,
    pub edit_runs: Vec<EditRun>,
}

#[derive(
    Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, serde::Serialize, serde::Deserialize,
)]
pub enum FragmentRelation {
    SingleEnd,
    Overlap { r2_start_r1_index: usize },
    Separated,
}

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct RepresentativeAlignment {
    pub relation: FragmentRelation,
    pub objective_score: i64,
    pub query_only_insertions: Vec<RawAtom>,
    pub segments: Vec<RepresentativeSegment>,
    pub transitions: Vec<SegmentTransitionKind>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum ChemistryComparison {
    Dna,
    C2T,
    G2A,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum SamePhysicalInvariant {
    Single,
    Paired(RawObservationKey),
    Unresolved,
}

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct RawReferenceInvariant {
    pub raw: RawObservationKey,
    pub contig_id: Option<u64>,
    pub reference_coordinate: Option<u64>,
    pub orientation: Option<GenomicOrientation>,
    pub chemistry: Option<ChemistryComparison>,
    pub same_physical: SamePhysicalInvariant,
    pub primer: bool,
    pub technical: bool,
}

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct BoundaryInvariant {
    pub atom: RawAtom,
    pub contig_id: Option<u64>,
    pub reference_before: Option<u64>,
    pub reference_after: Option<u64>,
    pub orientation: Option<GenomicOrientation>,
}

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct AllBestInvariant {
    pub segment_piece_counts: Option<Vec<usize>>,
    pub transitions: Option<Vec<SegmentTransitionKind>>,
    pub raw_reference: Vec<RawReferenceInvariant>,
    pub boundaries: Vec<BoundaryInvariant>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct ObservationAnnotation {
    pub role: ReadRole,
    pub raw_start: u64,
    pub raw_end: u64,
    pub primer: bool,
    pub technical: bool,
    pub terminal_technical: bool,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RawObservation {
    pub role: ReadRole,
    pub raw_offset: usize,
    pub base: u8,
    pub quality: u8,
    pub complement_to_fragment: bool,
    pub primer: bool,
    pub technical: bool,
    pub terminal_technical: bool,
}

/// Exact first/last aligned endpoints and assigned query evidence of a source.
/// Internal affine tracebacks do not change this assignment.
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct ComponentAssignmentPiece {
    pub reference_range: Range<u64>,
    /// Part of a weak assignment whose raw-to-reference mapping is
    /// preserved by every retained close competitor.
    pub shared_reference_range: Option<Range<u64>>,
    pub raw_intervals: Vec<ComponentRawInterval>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct ComponentRawInterval {
    pub role: ReadRole,
    pub interval: RawInterval,
}

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct ComponentAssignment {
    pub chemistry: ChemistryComparison,
    pub pieces: Vec<ComponentAssignmentPiece>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct ComponentMapqEvidence {
    /// Whole objective score bound for known or possibly changing assignments.
    /// Hidden graph ties supply a conservative competitor-count floor, not a
    /// confirmed source change. Absence censoring means no score was retained;
    /// it never establishes complete search/composition. Atom/alignment/seed
    /// counts describe only this source; the classified counts below describe
    /// retained representatives only.
    pub placement: MapqEvidence,
    pub preserved_competitors: u64,
    pub changed_alone_competitors: u64,
    pub changed_with_others_competitors: u64,
}

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct ComponentConfidence {
    pub assignment: ComponentAssignment,
    pub evidence: ComponentMapqEvidence,
    pub mapq_status: MapqStatus,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum PhysicalResolution {
    #[default]
    Unresolved,
    SingleEnd,
    DirectOverlap,
    AdapterSupported,
    ReferenceSupported,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct PhysicalFragmentFacts {
    pub resolution: PhysicalResolution,
    pub fragment_length: Option<u64>,
    pub adapter_read_through: bool,
    pub overlap_adapter_conflict: bool,
    pub same_physical_observations: u64,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FragmentRecord {
    pub fragment_id: FragmentId,
    pub global_ordinal: u64,
    pub qname: Vec<u8>,
    pub r1: RawTemplateRead,
    pub r2: Option<RawTemplateRead>,
    pub annotations: Vec<ObservationAnnotation>,
    pub physical: PhysicalFragmentFacts,
    pub state: MappingState,
    pub equal_best_distinct_identity: bool,
    pub search: SearchDiagnostics,
    pub representative: Option<RepresentativeAlignment>,
    pub all_best: Option<AllBestInvariant>,
    pub mapq_status: MapqStatus,
    pub mapq_evidence: Option<MapqEvidence>,
    pub component_confidence: Vec<ComponentConfidence>,
}

/// An owned record constructed by the mapper and not mutated in delivery.
pub(crate) struct CapturedFragmentRecord(FragmentRecord);

impl CapturedFragmentRecord {
    pub(crate) fn from_mapper(record: FragmentRecord) -> Self {
        debug_assert!(
            record.validate().is_ok(),
            "mapper produced invalid FragmentRecord: {:?}",
            record.validate().err()
        );
        Self(record)
    }

    pub(crate) fn as_record(&self) -> &FragmentRecord {
        &self.0
    }

    #[cfg(test)]
    pub(crate) fn into_record(self) -> FragmentRecord {
        self.0
    }
}

impl FragmentRecord {
    /// Heap capacity still owned once capture finishes.
    pub(crate) fn owned_heap_bytes(&self) -> usize {
        fn vec_bytes<T>(values: &Vec<T>) -> usize {
            values.capacity() * std::mem::size_of::<T>()
        }

        let read_bytes = |read: &RawTemplateRead| {
            vec_bytes(&read.sequence)
                + vec_bytes(&read.quality)
                + vec_bytes(&read.template_intervals)
        };
        let representative = self.representative.as_ref().map_or(0, |r| {
            vec_bytes(&r.query_only_insertions)
                + vec_bytes(&r.segments)
                + vec_bytes(&r.transitions)
                + r.segments
                    .iter()
                    .map(|s| vec_bytes(&s.columns) + vec_bytes(&s.edit_runs))
                    .sum::<usize>()
        });
        let common = self.all_best.as_ref().map_or(0, |a| {
            a.segment_piece_counts.as_ref().map_or(0, vec_bytes)
                + a.transitions.as_ref().map_or(0, vec_bytes)
                + vec_bytes(&a.raw_reference)
                + vec_bytes(&a.boundaries)
        });
        let confidence = vec_bytes(&self.component_confidence)
            + self
                .component_confidence
                .iter()
                .map(|c| {
                    vec_bytes(&c.assignment.pieces)
                        + c.assignment
                            .pieces
                            .iter()
                            .map(|p| vec_bytes(&p.raw_intervals))
                            .sum::<usize>()
                })
                .sum::<usize>();
        vec_bytes(&self.qname)
            + read_bytes(&self.r1)
            + self.r2.as_ref().map_or(0, read_bytes)
            + vec_bytes(&self.annotations)
            + representative
            + common
            + confidence
    }

    pub fn component_mapq_status(&self, index: usize) -> MapqStatus {
        if self
            .representative
            .as_ref()
            .is_some_and(|p| p.segments.len() == 1)
        {
            return self.mapq_status;
        }
        self.component_confidence
            .get(index)
            .map_or(MapqStatus::Uncalibrated, |c| c.mapq_status)
    }

    pub(crate) fn projected_mapq(&self, component: Option<usize>) -> Option<u8> {
        let (status, evidence) = if let Some(index) = component
            && self.component_confidence.len() > 1
        {
            let selected = self.component_confidence.get(index)?;
            (selected.mapq_status, Some(selected.evidence.placement))
        } else {
            (self.mapq_status, self.mapq_evidence)
        };
        status.projected(evidence, self.search, self.equal_best_distinct_identity)
    }

    fn covers_template_read(&self, assignment: &ComponentAssignment) -> bool {
        assignment.pieces.iter().any(|piece| {
            piece.raw_intervals.iter().any(|raw| {
                self.raw_read(raw.role)
                    .is_some_and(|read| read.template_intervals.as_slice() == [raw.interval])
            })
        })
    }

    pub(crate) fn confident_correspondence(&self, correspondence: &RawReferenceInvariant) -> bool {
        let Some(index) = self.correspondence_component(correspondence) else {
            return false;
        };
        let component = &self.component_confidence[index];
        let evidence = component.evidence.placement;
        if self.equal_best_distinct_identity {
            // BAM still reports a fragment tie. Here only competitors that
            // change this source's span, chemistry or raw assignment compete.
            let quality = component.mapq_status.projected(
                Some(evidence),
                self.search,
                evidence.equal_best_candidates > 1,
            );
            // With truncated search, a short piece alone may look fixed
            // because the other copies of its seed were never located.
            return quality.is_some_and(|q| q >= MIN_CORRESPONDENCE_QUALITY)
                && (!self.search.limited() || self.covers_template_read(&component.assignment));
        }
        if self
            .projected_mapq(Some(index))
            .is_some_and(|q| q >= MIN_CORRESPONDENCE_QUALITY)
        {
            return true;
        }
        self.component_mapq_status(index) == MapqStatus::Uncalibrated
            && !evidence.unresolved_competitor
            && evidence.aligned_atoms.min(evidence.seed_supported_atoms)
                >= u64::from(MIN_CORRESPONDENCE_QUALITY)
            && component.assignment.pieces.iter().any(|piece| {
                piece.shared_reference_range.as_ref().is_some_and(|shared| {
                    correspondence
                        .reference_coordinate
                        .is_some_and(|p| shared.contains(&p))
                })
            })
    }

    fn correspondence_component(&self, correspondence: &RawReferenceInvariant) -> Option<usize> {
        let segments = &self.representative.as_ref()?.segments;
        if segments.len() == 1 {
            return Some(0);
        }
        self.component_confidence
            .iter()
            .enumerate()
            .find_map(|(index, component)| {
                let assignment = &component.assignment;
                let segment = &segments[index];
                (correspondence.contig_id == Some(segment.contig_id)
                    && correspondence.orientation == Some(segment.orientation)
                    && correspondence.chemistry == Some(assignment.chemistry)
                    && assignment.pieces.iter().any(|piece| {
                        correspondence
                            .reference_coordinate
                            .is_some_and(|coordinate| piece.reference_range.contains(&coordinate))
                            && piece.raw_intervals.iter().any(|raw| {
                                raw.role == correspondence.raw.role
                                    && (raw.interval.start..raw.interval.end)
                                        .contains(&correspondence.raw.raw_offset)
                            })
                    }))
                .then_some(index)
            })
    }

    pub(super) fn raw_read(&self, role: ReadRole) -> Option<&RawTemplateRead> {
        match role {
            ReadRole::R1 => Some(&self.r1),
            ReadRole::R2 => self.r2.as_ref(),
        }
    }

    pub(crate) fn raw_template_end(&self, role: ReadRole) -> u64 {
        self.raw_read(role)
            .and_then(|read| read.template_intervals.last())
            .map_or(0, |interval| interval.end)
    }

    pub(crate) fn end_mask(
        &self,
        five: [u64; 2],
        three: [u64; 2],
    ) -> crate::fragment::FragmentEndMask {
        crate::fragment::FragmentEndMask::new(
            ReadRole::ALL.map(|role| self.raw_template_end(role)),
            self.physical.fragment_length,
            five,
            three,
        )
    }

    pub fn raw_observation(&self, key: RawObservationKey) -> Option<RawObservation> {
        let read = match key.role {
            ReadRole::R1 => &self.r1,
            ReadRole::R2 => self.r2.as_ref()?,
        };
        let offset = usize::try_from(key.raw_offset).ok()?;
        if !read
            .template_intervals
            .iter()
            .any(|range| range.start <= key.raw_offset && key.raw_offset < range.end)
        {
            return None;
        }
        let (&base, &quality) = read.sequence.get(offset).zip(read.quality.get(offset))?;
        let mut observation = RawObservation {
            role: key.role,
            raw_offset: offset,
            base,
            quality,
            complement_to_fragment: key.role == ReadRole::R2,
            primer: false,
            technical: false,
            terminal_technical: false,
        };
        for annotation in &self.annotations {
            if annotation.role == key.role
                && annotation.raw_start <= key.raw_offset
                && key.raw_offset < annotation.raw_end
            {
                observation.primer |= annotation.primer;
                observation.technical |= annotation.technical;
                observation.terminal_technical |= annotation.terminal_technical;
            }
        }
        Some(observation)
    }

    pub(crate) fn mapping_observation(&self, key: RawObservationKey) -> Option<RawObservation> {
        self.raw_observation(key).filter(|raw| !raw.technical)
    }

    /// Raw-observation count and total Phred quality for eligible Template evidence.
    pub(crate) fn mapping_quality_summary(&self) -> (u64, u64) {
        let mut count = 0;
        let mut quality = 0;
        for (role, read) in [
            (ReadRole::R1, Some(&self.r1)),
            (ReadRole::R2, self.r2.as_ref()),
        ] {
            let Some(read) = read else { continue };
            for raw_offset in read
                .template_intervals
                .iter()
                .flat_map(|interval| interval.start..interval.end)
            {
                if let Some(observation) =
                    self.mapping_observation(RawObservationKey { role, raw_offset })
                {
                    count += 1;
                    quality += u64::from(observation.quality - 33);
                }
            }
        }
        (count, quality)
    }
}

pub mod artifact;
pub mod catalog;
mod confidence;
mod molecule;
pub mod policy;
mod summary;
mod validate;

pub use catalog::{AdapterCandidateSummary, EvidenceRole, RunSemanticCatalog, SourceCatalogEntry};
pub(crate) use confidence::{margin_phred, MIN_CORRESPONDENCE_QUALITY};
pub use confidence::{MapqEvidence, MapqStatus, SearchDiagnostics};
pub(crate) use molecule::JunctionCut;
pub use molecule::{
    KeyUnavailableReason, MoleculeEndpoint, MoleculeGroupingPolicy, MoleculeKey,
    MoleculeKeyDerivability,
};
pub(crate) use policy::FragmentEndIntervals;
pub use policy::{CalibrationProvenance, EndLengths, MappingPolicyProvenance, PolicyIdentity};
pub(crate) use summary::MappingTally;
pub use summary::{
    ComponentCounts, MappingCounts, MappingMeasurements, MappingSummary, MapqStatusCounts,
    MoleculeKeyCounts, PhysicalCounts, ReadCounts, SearchCounts, SourceAdapterSummary,
};
