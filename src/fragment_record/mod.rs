//! Owned mapping result passed to durable and downstream consumers.
//!
//! The durable record keeps the raw FASTQ observations and, for each source of
//! the selected placement, its aligned intervals and final confidence. Everything
//! per base is derived from the intervals.

use std::ops::Range;

use crate::input::ReadRole;
use crate::runtime::memory::vec_bytes;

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

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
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

/// The lowest MAPQ, and the lowest number of supporting bases, that methylation
/// calls and common BAM filters accept.
pub(crate) const MIN_CORRESPONDENCE_QUALITY: u8 = 20;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RawTemplateRead<B = Vec<u8>> {
    pub sequence: B,
    pub quality: B,
    /// The number of bases before the technical suffix, such as an adapter.
    pub template_end: u64,
}

#[derive(
    Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, serde::Serialize, serde::Deserialize,
)]
pub struct RawObservationKey {
    pub role: ReadRole,
    pub raw_offset: u64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum ChemistryComparison {
    Dna,
    C2T,
    G2A,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RawObservation {
    pub role: ReadRole,
    pub raw_offset: usize,
    pub base: u8,
    pub quality: u8,
    pub complement_to_fragment: bool,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum PhysicalResolution {
    #[default]
    Unresolved,
    SingleEnd,
    DirectOverlap,
    AdapterSupported,
    ReferenceSupported,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct PhysicalFragmentFacts {
    pub resolution: PhysicalResolution,
    pub fragment_length: Option<u64>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AlignedOp {
    /// `certain` tells whether the bases can only belong at these coordinates.
    /// DNA mode has no use for it and always sets it.
    Match {
        certain: bool,
    },
    Insertion,
    Deletion,
}

/// A run of alignment columns, along the ascending reference.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AlignedInterval {
    pub op: AlignedOp,
    pub length: u32,
    /// The raw offset of the first column in R1 and in R2. A column with both
    /// is one base of the fragment that both mates read. The offsets of a mate
    /// that is reversed on the reference descend. A deletion has neither.
    pub read_start: [Option<u32>; 2],
    /// The coordinate of the first column, or the next one for an insertion.
    pub reference_start: u64,
}

impl AlignedInterval {
    pub fn is_match(&self) -> bool {
        matches!(self.op, AlignedOp::Match { .. })
    }

    pub fn is_certain(&self) -> bool {
        self.op == AlignedOp::Match { certain: true }
    }

    /// The coordinate after the last column.
    pub fn reference_end(&self) -> u64 {
        match self.op {
            AlignedOp::Insertion => self.reference_start,
            _ => self.reference_start + u64::from(self.length),
        }
    }

    /// The raw bases of a mate, given its direction on the reference.
    pub(crate) fn read_range(&self, role: ReadRole, reversed: bool) -> Option<Range<u64>> {
        let start = u64::from(self.read_start[role.index()]?);
        let length = u64::from(self.length);
        Some(if reversed {
            start + 1 - length..start + 1
        } else {
            start..start + length
        })
    }
}

/// The rule that admits the certain bases of a source to quantification.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BaseAcceptance {
    /// The fragment has no close competitor.
    Unrivaled,
    /// Every close competitor places the bases in these reference ranges at
    /// the same coordinates.
    Shared(Vec<Range<u64>>),
}

/// The part of a fragment that one genomic locus explains.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AlignedSource {
    pub contig_id: u64,
    /// The direction of the fragment, which is that of R1.
    pub orientation: GenomicOrientation,
    pub chemistry: ChemistryComparison,
    pub mapq: u8,
    /// Whether a competitor of equal score changes this source.
    pub tied: bool,
    /// Withhold all methylation evidence from this source regardless of acceptance.
    pub state_dependent: bool,
    /// Whether the original close competitors share coordinates for grouping.
    pub has_shared_coordinates: bool,
    /// Coordinate support before the source-wide veto.
    pub acceptance: Option<BaseAcceptance>,
    /// Clipped bases are in no interval.
    pub intervals: Vec<AlignedInterval>,
}

impl AlignedSource {
    pub(crate) fn effective_acceptance(&self) -> Option<&BaseAcceptance> {
        if self.state_dependent {
            None
        } else {
            self.acceptance.as_ref()
        }
    }

    /// Whether the source is confident enough at this coordinate.
    pub(crate) fn accepts(&self, coordinate: u64) -> bool {
        match self.effective_acceptance() {
            None => false,
            Some(BaseAcceptance::Unrivaled) => true,
            Some(BaseAcceptance::Shared(ranges)) => ranges.iter().any(|r| r.contains(&coordinate)),
        }
    }

    /// The raw bases of a mate in each interval that holds some.
    pub(crate) fn read_ranges(
        &self,
        role: ReadRole,
    ) -> impl Iterator<Item = (&AlignedInterval, Range<u64>)> {
        let reversed = self.orientation.reverses(role);
        (self.intervals.iter())
            .filter_map(move |interval| Some((interval, interval.read_range(role, reversed)?)))
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FragmentRecord<B = Vec<u8>> {
    pub ordinal: u64,
    pub qname: B,
    pub r1: RawTemplateRead<B>,
    pub r2: Option<RawTemplateRead<B>>,
    pub physical: PhysicalFragmentFacts,
    /// Whether another placement has the same score as the selected one.
    pub equal_best_distinct_identity: bool,
    /// Whether discovery left a limit that applies to this fragment’s placement confidence.
    pub search_limited: bool,
    /// The confidence in the placement as a whole. BAM records have that of their source.
    pub mapq: u8,
    /// In fragment order. An unmapped fragment has none.
    pub sources: Vec<AlignedSource>,
}

/// The transient mapper view borrows its FASTQ bytes from the input batch.
/// Only a consumer that retains a record needs to materialize those bytes.
pub(crate) struct CapturedFragmentRecord<B = Vec<u8>> {
    record: FragmentRecord<B>,
    #[cfg(any(test, feature = "diagnostics"))]
    evidence: crate::mapper::finalizer::PlacementEvidence,
}

impl<B: std::ops::Deref<Target = [u8]>> CapturedFragmentRecord<B> {
    pub(crate) fn from_mapper(
        record: FragmentRecord<B>,
        #[cfg(any(test, feature = "diagnostics"))]
        evidence: crate::mapper::finalizer::PlacementEvidence,
    ) -> Self {
        debug_assert!(
            record.validate().and(record.validate_bases()).is_ok(),
            "mapper produced invalid FragmentRecord: {:?}",
            record.validate().and(record.validate_bases())
        );
        Self {
            record,
            #[cfg(any(test, feature = "diagnostics"))]
            evidence,
        }
    }

    pub(crate) fn as_record(&self) -> &FragmentRecord<B> {
        &self.record
    }

    /// What led to the saved confidence.
    #[cfg(any(test, feature = "diagnostics"))]
    pub(crate) fn evidence(&self) -> &crate::mapper::finalizer::PlacementEvidence {
        &self.evidence
    }

    pub(crate) fn into_record(self) -> FragmentRecord<B> {
        self.record
    }
}

impl<B: std::ops::Deref<Target = [u8]>> FragmentRecord<B> {
    pub fn state(&self) -> MappingState {
        if self.sources.is_empty() {
            MappingState::Unmapped
        } else {
            MappingState::Mapped
        }
    }

    pub(crate) fn map_bytes<T>(self, mut bytes: impl FnMut(B) -> T) -> FragmentRecord<T> {
        let qname = bytes(self.qname);
        let mut read = |r: RawTemplateRead<B>| RawTemplateRead {
            sequence: bytes(r.sequence),
            quality: bytes(r.quality),
            template_end: r.template_end,
        };
        FragmentRecord {
            ordinal: self.ordinal,
            qname,
            r1: read(self.r1),
            r2: self.r2.map(read),
            physical: self.physical,
            equal_best_distinct_identity: self.equal_best_distinct_identity,
            search_limited: self.search_limited,
            mapq: self.mapq,
            sources: self.sources,
        }
    }

    pub(crate) fn alignment_bytes(&self) -> usize {
        vec_bytes(&self.sources)
            + self
                .sources
                .iter()
                .map(|source| {
                    vec_bytes(&source.intervals)
                        + match &source.acceptance {
                            Some(BaseAcceptance::Shared(ranges)) => vec_bytes(ranges),
                            _ => 0,
                        }
                })
                .sum::<usize>()
    }
}

impl CapturedFragmentRecord<&[u8]> {
    pub(crate) fn into_owned(self) -> CapturedFragmentRecord {
        CapturedFragmentRecord {
            record: self.record.map_bytes(<[u8]>::to_vec),
            #[cfg(any(test, feature = "diagnostics"))]
            evidence: self.evidence,
        }
    }
}

impl CapturedFragmentRecord {
    /// The unrestricted solver owns its reads. Return its selected intervals
    /// with the original FASTQ slices so both solvers use the same projection.
    pub(crate) fn reborrow(
        self,
        raw: crate::input::FragmentView<'_>,
    ) -> CapturedFragmentRecord<&[u8]> {
        let mut bytes = std::iter::once(raw.r1().identity())
            .chain(raw.reads().flat_map(|r| [r.sequence(), r.quality()]));
        CapturedFragmentRecord {
            record: self.record.map_bytes(|owned| {
                let slice = bytes.next().unwrap();
                debug_assert_eq!(slice, owned);
                slice
            }),
            #[cfg(any(test, feature = "diagnostics"))]
            evidence: self.evidence,
        }
    }
}

impl FragmentRecord {
    /// Heap capacity still owned once capture finishes.
    pub(crate) fn owned_heap_bytes(&self) -> usize {
        let read_bytes =
            |read: &RawTemplateRead| read.sequence.capacity() + read.quality.capacity();
        self.qname.capacity()
            + read_bytes(&self.r1)
            + self.r2.as_ref().map_or(0, read_bytes)
            + self.alignment_bytes()
    }
}

impl<B: std::ops::Deref<Target = [u8]>> FragmentRecord<B> {
    pub(crate) fn read_storage_bytes(&self) -> usize {
        self.qname.len()
            + self.r1.sequence.len() * 2
            + self.r2.as_ref().map_or(0, |r| r.sequence.len() * 2)
    }

    /// Whether a genomic source reaches the MAPQ that methylation calls and
    /// common BAM filters require.
    pub(crate) fn has_confident_source(&self) -> bool {
        (self.sources.iter()).any(|source| source.mapq >= MIN_CORRESPONDENCE_QUALITY)
    }

    pub(crate) fn raw_read(&self, role: ReadRole) -> Option<&RawTemplateRead<B>> {
        match role {
            ReadRole::R1 => Some(&self.r1),
            ReadRole::R2 => self.r2.as_ref(),
        }
    }

    pub(crate) fn raw_template_end(&self, role: ReadRole) -> u64 {
        self.raw_read(role).map_or(0, |read| read.template_end)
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

    /// A base of the template.
    pub fn raw_observation(&self, key: RawObservationKey) -> Option<RawObservation> {
        let read = self.raw_read(key.role)?;
        if key.raw_offset >= read.template_end {
            return None;
        }
        let offset = usize::try_from(key.raw_offset).ok()?;
        let (&base, &quality) = read.sequence.get(offset).zip(read.quality.get(offset))?;
        Some(RawObservation {
            role: key.role,
            raw_offset: offset,
            base,
            quality,
            complement_to_fragment: key.role == ReadRole::R2,
        })
    }

    /// Total Phred quality of the template evidence in the mates with an
    /// aligned base. The bases of an unplaced mate support no call.
    pub(crate) fn placed_quality_total(&self) -> u64 {
        ReadRole::ALL
            .into_iter()
            .filter(|&role| self.mate_is_placed(role))
            .filter_map(|role| self.raw_read(role))
            .flat_map(|read| &read.quality[..read.template_end as usize])
            .map(|quality| u64::from(quality - 33))
            .sum()
    }

    fn mate_is_placed(&self, role: ReadRole) -> bool {
        (self.sources.iter().flat_map(|source| &source.intervals))
            .any(|interval| interval.is_match() && interval.read_start[role.index()].is_some())
    }
}

/// A base of R1, of R2 or of both, and its reference coordinate.
#[cfg(test)]
pub(crate) type AlignedColumn = ([Option<u64>; 2], Option<u64>);

#[cfg(test)]
impl AlignedSource {
    /// The columns of the intervals one by one, with whether they are certain.
    fn all_columns(&self) -> impl Iterator<Item = (AlignedColumn, bool)> {
        let steps = ReadRole::ALL.map(|role| {
            if self.orientation.reverses(role) {
                -1
            } else {
                1
            }
        });
        self.intervals.iter().flat_map(move |interval| {
            (0..interval.length).map(move |index| {
                let raw = [0, 1].map(|mate| {
                    let start = i64::from(interval.read_start[mate]?);
                    Some((start + steps[mate] * i64::from(index)) as u64)
                });
                let coordinate = (interval.op != AlignedOp::Insertion)
                    .then_some(interval.reference_start + u64::from(index));
                ((raw, coordinate), interval.is_certain())
            })
        })
    }

    pub(crate) fn columns(&self) -> Vec<AlignedColumn> {
        self.all_columns().map(|(column, _)| column).collect()
    }

    /// Replaces the intervals by one per base and per deletion, all certain.
    pub(crate) fn set_columns(&mut self, columns: &[AlignedColumn]) {
        self.intervals.clear();
        for (index, &(raw, coordinate)) in columns.iter().enumerate() {
            if let ([None, None], Some(last)) = (raw, self.intervals.last_mut())
                && last.op == AlignedOp::Deletion
            {
                last.length += 1;
                continue;
            }
            let next = columns[index..].iter().find_map(|column| column.1);
            self.intervals.push(AlignedInterval {
                op: match (raw, coordinate) {
                    ([None, None], _) => AlignedOp::Deletion,
                    (_, None) => AlignedOp::Insertion,
                    _ => AlignedOp::Match { certain: true },
                },
                length: 1,
                read_start: raw.map(|raw| raw.map(|raw| raw as u32)),
                reference_start: next.unwrap_or_else(|| {
                    columns.iter().filter_map(|column| column.1).max().unwrap() + 1
                }),
            });
        }
    }

    /// The first and the last coordinate of the source.
    pub(crate) fn reference_range(&self) -> Range<u64> {
        let coordinates = || self.all_columns().filter_map(|(column, _)| column.1);
        coordinates().min().unwrap()..coordinates().max().unwrap() + 1
    }
}

#[cfg(test)]
impl FragmentRecord {
    /// The coordinate of a raw base, if it is certain.
    pub(crate) fn certain_coordinate(&self, role: ReadRole, raw_offset: u64) -> Option<u64> {
        (self.sources.iter().flat_map(AlignedSource::all_columns))
            .find(|((raw, _), certain)| *certain && raw[role.index()] == Some(raw_offset))
            .and_then(|((_, coordinate), _)| coordinate)
    }
}

pub mod artifact;
pub mod catalog;
mod ends;
mod molecule;
mod summary;
mod validate;

pub use crate::fragment::End3p;
pub use catalog::{
    AdapterCandidateSummary, EvidenceRole, LibraryMetadata, ReadGroupOverrides, RunSemanticCatalog,
    SamPlatform,
};
pub use ends::{EndLengthArg, EndLengths, FragmentEndIntervals};
pub use molecule::{
    KeyUnavailableReason, MoleculeEndpoint, MoleculeGroupingPolicy, MoleculeKey,
    MoleculeKeyDerivability,
};
pub use summary::{
    ComponentCounts, MappingCounts, MappingSummary, MoleculeKeyCounts, PhysicalCounts,
};
