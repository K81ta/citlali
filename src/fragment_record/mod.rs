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

impl MappingState {
    pub(crate) fn tally(self, counts: &mut [u64; 2]) {
        counts[match self {
            Self::Mapped => 0,
            Self::Unmapped => 1,
        }] += 1;
    }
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
    /// The part in which every close competitor places each base at the same
    /// coordinate. Absent if there is no such part, if one of them may have
    /// been left out, or if the fragment has no close competitor at all.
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

/// The rule that admits a correspondence to quantification.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum CorrespondenceAcceptance {
    /// The fragment has no close competitor.
    Unrivaled,
    /// Every close competitor places this base at the same coordinate.
    Shared,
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
        let rules = match &self.sources {
            SourceAcceptance::Single(rule) => (0, *rule),
            SourceAcceptance::Multiple(rules) => {
                let index = self.record.correspondence_component(correspondence)?;
                (index, rules[index])
            }
        };
        self.record
            .apply_source_acceptance(rules.0, rules.1?, correspondence)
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

    /// The MAPQ of one genomic source. Competitors that keep at least half of
    /// the bases of each of its mates in place do not count, so a tie elsewhere
    /// in the fragment or a shifted junction does not lower it.
    pub(crate) fn source_mapq(&self, source: usize) -> u8 {
        let component = &self.component_confidence[source];
        let quality =
            (component.evidence.placement).mapq(self.search_limited, self.source_tied(source));
        if self.other_copies_may_be_unseen(&component.assignment) {
            return quality.min(MIN_CORRESPONDENCE_QUALITY - 1);
        }
        quality
    }

    /// Whether a genomic source reaches the MAPQ that methylation calls and
    /// common BAM filters require.
    pub(crate) fn has_confident_source(&self) -> bool {
        (0..self.component_confidence.len())
            .any(|source| self.source_mapq(source) >= MIN_CORRESPONDENCE_QUALITY)
    }

    /// With truncated search, a short piece of a tied fragment may only look
    /// fixed because the other copies of its seed were never located.
    fn other_copies_may_be_unseen(&self, assignment: &ComponentAssignment) -> bool {
        self.equal_best_distinct_identity
            && self.search_limited
            && !self.covers_template_read(assignment)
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

    /// Whether another placement of the fragment is too close to be excluded.
    fn has_close_competitor(&self) -> bool {
        self.equal_best_distinct_identity
            || self.mapq_evidence.is_some_and(|evidence| {
                evidence.best_competitor_score.is_some_and(|score| {
                    !sufficient(
                        margin_phred(evidence.best_score, score),
                        self.search_limited,
                    )
                })
            })
    }

    /// The rule for the bases of a source that has enough support. A high
    /// MAPQ is not enough: it admits competitors at the same locus that move
    /// some of the bases.
    fn source_acceptance(&self, index: usize) -> Option<CorrespondenceAcceptance> {
        let component = &self.component_confidence[index];
        let evidence = component.evidence.placement;
        if evidence.unresolved_competitor
            || evidence.aligned_atoms.min(evidence.seed_supported_atoms)
                < u64::from(MIN_CORRESPONDENCE_QUALITY)
            || self.other_copies_may_be_unseen(&component.assignment)
        {
            return None;
        }
        Some(if self.has_close_competitor() {
            CorrespondenceAcceptance::Shared
        } else {
            CorrespondenceAcceptance::Unrivaled
        })
    }

    fn apply_source_acceptance(
        &self,
        index: usize,
        rule: CorrespondenceAcceptance,
        correspondence: &RawReferenceInvariant,
    ) -> Option<CorrespondenceAcceptance> {
        if rule == CorrespondenceAcceptance::Shared {
            let coordinate = correspondence.reference_coordinate?;
            let pieces = &self.component_confidence[index].assignment.pieces;
            if !(pieces
                .iter()
                .filter_map(|p| p.shared_reference_range.as_ref()))
            .any(|shared| shared.contains(&coordinate))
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

    /// Total Phred quality of the template evidence in the mates with an
    /// aligned base. The bases of an unplaced mate support no call.
    pub(crate) fn placed_quality_total(&self) -> u64 {
        ReadRole::ALL
            .into_iter()
            .filter(|&role| self.mate_is_placed(role))
            .map(|role| self.mapping_quality_total(role))
            .sum()
    }

    fn mate_is_placed(&self, role: ReadRole) -> bool {
        let segments = self.representative.iter().flat_map(|r| &r.segments);
        segments
            .flat_map(|segment| &segment.columns)
            .any(|&(atom, coordinate)| {
                coordinate.is_some()
                    && atom.is_some_and(|atom| atom.observations().any(|raw| raw.role == role))
            })
    }

    fn mapping_quality_total(&self, role: ReadRole) -> u64 {
        let Some(read) = self.raw_read(role) else {
            return 0;
        };
        if self.annotations.is_empty() {
            let length = read.sequence.len().min(read.quality.len()) as u64;
            let total = |interval: &RawInterval| {
                let end = interval.end.min(length);
                let start = interval.start.min(end);
                let qualities = &read.quality[start as usize..end as usize];
                qualities.iter().map(|q| u64::from(q - 33)).sum::<u64>()
            };
            return read.template_intervals.iter().map(total).sum();
        }
        read.template_intervals
            .iter()
            .flat_map(|interval| interval.start..interval.end)
            .filter_map(|raw_offset| {
                self.mapping_observation(RawObservationKey { role, raw_offset })
            })
            .map(|raw| u64::from(raw.quality - 33))
            .sum()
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
pub use catalog::{
    AdapterCandidateSummary, EvidenceRole, LibraryMetadata, ReadGroupOverrides, RunSemanticCatalog,
    SamPlatform,
};
pub use confidence::MapqEvidence;
pub(crate) use confidence::{margin_phred, negligible, sufficient, MIN_CORRESPONDENCE_QUALITY};
pub use ends::{EndLengthArg, EndLengths, FragmentEndIntervals};
pub use molecule::{
    KeyUnavailableReason, MoleculeEndpoint, MoleculeGroupingPolicy, MoleculeKey,
    MoleculeKeyDerivability,
};
pub use summary::{
    ComponentCounts, MappingCounts, MappingSummary, MoleculeKeyCounts, PhysicalCounts, ReadCounts,
};
