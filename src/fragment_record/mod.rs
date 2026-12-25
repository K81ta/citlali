//! Owned mapping result passed to durable and downstream consumers.
//!
//! The durable record keeps raw FASTQ observations, selected representative alignment,
//! all-optimal raw/reference invariants, confidence and molecule-eligibility facts.

use std::ops::Range;

use crate::input::ReadRole;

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
}

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct RepresentativeSegment {
    pub contig_id: u64,
    pub orientation: GenomicOrientation,
    pub reference_range: Range<u64>,
    pub columns: Vec<(Option<RawAtom>, Option<u64>)>,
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
pub struct AllBestInvariant {
    pub raw_reference: Vec<RawReferenceInvariant>,
    /// Genomic 5′ base-between coordinate of each mate's first nontechnical
    /// template observation, in R1/R2 order. An unresolved edge is absent.
    pub endpoint_boundaries: [Option<u64>; 2],
}

/// Technical bases past the physical end of the fragment (adapter read-through).
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct ObservationAnnotation {
    pub role: ReadRole,
    pub raw_start: u64,
    pub raw_end: u64,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RawObservation {
    pub role: ReadRole,
    pub raw_offset: usize,
    pub base: u8,
    pub quality: u8,
    pub complement_to_fragment: bool,
    pub technical: bool,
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
    /// The placement relies on retained cytosines. Keep its geometry,
    /// but do not count methylation observations from this source.
    pub methylation_withheld: bool,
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
    pub same_physical_observations: u64,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FragmentRecord {
    pub ordinal: u64,
    pub qname: Vec<u8>,
    pub r1: RawTemplateRead,
    pub r2: Option<RawTemplateRead>,
    pub annotations: Vec<ObservationAnnotation>,
    pub physical: PhysicalFragmentFacts,
    pub state: MappingState,
    pub equal_best_distinct_identity: bool,
    /// Whether discovery left a limit that applies to this fragment’s placement confidence.
    pub search_limited: bool,
    pub representative: Option<RepresentativeAlignment>,
    pub all_best: Option<AllBestInvariant>,
    pub mapq_evidence: Option<MapqEvidence>,
    pub component_confidence: Vec<ComponentConfidence>,
}

/// Positional confidence before assay-specific counting filters.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum CorrespondenceAcceptance {
    Mapq,
    /// Every close competitor keeps this raw base at the same coordinate.
    SharedRange,
    /// The fragment ties, but no competitor changes this source.
    TiedSingleSource,
}

enum SourceAcceptance {
    Single(Option<CorrespondenceAcceptance>),
    Multiple(Vec<Option<CorrespondenceAcceptance>>),
}

/// The source-wide confidence rules for one pass over a fragment.
pub(crate) struct CorrespondenceConfidence<'a> {
    record: &'a FragmentRecord,
    sources: SourceAcceptance,
}

impl CorrespondenceConfidence<'_> {
    pub(crate) fn acceptance(
        &self,
        correspondence: &RawReferenceInvariant,
    ) -> Option<CorrespondenceAcceptance> {
        self.accepted_source(correspondence).map(|(_, rule)| rule)
    }

    pub(crate) fn methylation_acceptance(
        &self,
        correspondence: &RawReferenceInvariant,
    ) -> Option<CorrespondenceAcceptance> {
        let (index, rule) = self.accepted_source(correspondence)?;
        (!self.record.component_confidence[index].methylation_withheld).then_some(rule)
    }

    fn accepted_source(
        &self,
        correspondence: &RawReferenceInvariant,
    ) -> Option<(usize, CorrespondenceAcceptance)> {
        let rules = match &self.sources {
            SourceAcceptance::Single(rule) => (0, *rule),
            SourceAcceptance::Multiple(rules) => {
                let index = self.record.correspondence_component(correspondence)?;
                (index, rules[index])
            }
        };
        self.record
            .apply_source_acceptance(rules.0, rules.1?, correspondence)
            .map(|rule| (rules.0, rule))
    }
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
                    .map(|s| vec_bytes(&s.columns))
                    .sum::<usize>()
        });
        let common = self
            .all_best
            .as_ref()
            .map_or(0, |a| vec_bytes(&a.raw_reference));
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

    pub(crate) fn projected_mapq(&self, component: Option<usize>) -> Option<u8> {
        let evidence = if let Some(index) = component
            && self.component_confidence.len() > 1
        {
            Some(self.component_confidence.get(index)?.evidence.placement)
        } else {
            self.mapq_evidence
        };
        evidence
            .map(|evidence| evidence.mapq(self.search_limited, self.equal_best_distinct_identity))
    }

    fn covers_template_read(&self, assignment: &ComponentAssignment) -> bool {
        assignment.pieces.iter().any(|piece| {
            piece.raw_intervals.iter().any(|raw| {
                self.raw_read(raw.role)
                    .is_some_and(|read| read.template_intervals.as_slice() == [raw.interval])
            })
        })
    }

    pub(crate) fn correspondence_confidence(&self) -> CorrespondenceConfidence<'_> {
        let sources = if self
            .representative
            .as_ref()
            .is_none_or(|p| p.segments.len() == 1)
        {
            SourceAcceptance::Single(
                self.representative
                    .as_ref()
                    .and_then(|_| self.source_acceptance(0)),
            )
        } else {
            SourceAcceptance::Multiple(
                (0..self.component_confidence.len())
                    .map(|index| self.source_acceptance(index))
                    .collect(),
            )
        };
        CorrespondenceConfidence {
            record: self,
            sources,
        }
    }

    fn source_acceptance(&self, index: usize) -> Option<CorrespondenceAcceptance> {
        let component = &self.component_confidence[index];
        let evidence = component.evidence.placement;
        if self.equal_best_distinct_identity {
            // BAM still reports a fragment tie. Here only competitors that
            // change this source's span, chemistry or raw assignment compete.
            let quality = evidence.mapq(self.search_limited, evidence.equal_best_candidates > 1);
            // With truncated search, a short piece alone may look fixed
            // because the other copies of its seed were never located.
            return (quality >= MIN_CORRESPONDENCE_QUALITY
                && (!self.search_limited || self.covers_template_read(&component.assignment)))
            .then_some(CorrespondenceAcceptance::TiedSingleSource);
        }
        if self
            .projected_mapq(Some(index))
            .is_some_and(|q| q >= MIN_CORRESPONDENCE_QUALITY)
        {
            return Some(CorrespondenceAcceptance::Mapq);
        }
        (!evidence.unresolved_competitor
            && evidence.aligned_atoms.min(evidence.seed_supported_atoms)
                >= u64::from(MIN_CORRESPONDENCE_QUALITY))
        .then_some(CorrespondenceAcceptance::SharedRange)
    }

    fn apply_source_acceptance(
        &self,
        index: usize,
        rule: CorrespondenceAcceptance,
        correspondence: &RawReferenceInvariant,
    ) -> Option<CorrespondenceAcceptance> {
        // Unlike MAPQ and the tie check, membership of the shared range
        // depends on this particular reference coordinate.
        if rule == CorrespondenceAcceptance::SharedRange {
            let coordinate = correspondence.reference_coordinate?;
            if !self.component_confidence[index]
                .assignment
                .pieces
                .iter()
                .any(|piece| {
                    piece
                        .shared_reference_range
                        .as_ref()
                        .is_some_and(|r| r.contains(&coordinate))
                })
            {
                return None;
            }
        }
        Some(rule)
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
        three: &[([u64; 2], End3p)],
    ) -> crate::fragment::FragmentEndMask {
        crate::fragment::FragmentEndMask::new(
            ReadRole::ALL.map(|role| self.raw_template_end(role)),
            [self.physical.fragment_length; 2],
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
        Some(RawObservation {
            role: key.role,
            raw_offset: offset,
            base,
            quality,
            complement_to_fragment: key.role == ReadRole::R2,
            technical: self.annotations.iter().any(|annotation| {
                annotation.role == key.role
                    && annotation.raw_start <= key.raw_offset
                    && key.raw_offset < annotation.raw_end
            }),
        })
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
            if self.annotations.is_empty() {
                let length = read.sequence.len().min(read.quality.len()) as u64;
                for interval in &read.template_intervals {
                    let end = interval.end.min(length);
                    let start = interval.start.min(end);
                    let qualities = &read.quality[start as usize..end as usize];
                    count += end - start;
                    quality += qualities.iter().map(|q| u64::from(q - 33)).sum::<u64>();
                }
                continue;
            }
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
mod ends;
mod molecule;
mod summary;
mod validate;

pub use crate::fragment::End3p;
pub use catalog::{AdapterCandidateSummary, EvidenceRole, LibraryMetadata, RunSemanticCatalog};
pub use confidence::MapqEvidence;
pub(crate) use confidence::{margin_phred, negligible, sufficient, MIN_CORRESPONDENCE_QUALITY};
pub use ends::{EndLengthArg, EndLengths, FragmentEndIntervals};
pub(crate) use molecule::JunctionCut;
pub use molecule::{
    KeyUnavailableReason, MoleculeEndpoint, MoleculeGroupingPolicy, MoleculeKey,
    MoleculeKeyDerivability,
};
pub use summary::{
    ComponentCounts, MappingCounts, MappingSummary, MoleculeKeyCounts, PhysicalCounts, ReadCounts,
};
