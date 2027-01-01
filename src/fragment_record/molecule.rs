//! Physical-template endpoints for duplicate grouping.

use serde::{Deserialize, Serialize};

use super::{
    AlignedInterval, AlignedOp, AlignedSource, ChemistryComparison, FragmentRecord,
    GenomicOrientation,
};
use crate::input::ReadRole;

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MoleculeGroupingPolicy {
    #[default]
    Coordinate,
    None,
}

/// The mapped ends that identify a molecule.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MoleculeKey {
    /// Both mates of a pair, in R1/R2 order for WGBS and by position for DNA.
    Pair([MoleculeEndpoint; 2]),
    /// The only placed mate of a pair.
    OneMate(MoleculeEndpoint),
    /// A resolved fragment length also fixes the other end.
    SingleEnd(MoleculeEndpoint, Option<u64>),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MoleculeEndpoint {
    /// Absent for DNA. PCR copies both strands of a duplex, and the copies of
    /// one strand have R1 where those of the other have R2.
    pub role: Option<ReadRole>,
    pub contig_id: u64,
    /// The fragment’s orientation for WGBS, and the read’s own strand for DNA.
    pub orientation: GenomicOrientation,
    /// Base-between coordinate of the first raw base, as if every base before
    /// the first aligned one were aligned too. It can lie outside the contig.
    pub unclipped_5p: i64,
    chemistry: ChemistryComparison,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum KeyUnavailableReason {
    NoPlacement,
    EqualBest,
    AssayNotEnabled,
    EndpointUnresolved,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum MoleculeKeyDerivability {
    Complete(MoleculeKey),
    Unavailable(KeyUnavailableReason),
}

impl AlignedInterval {
    /// Base-between coordinate at raw cycle zero. On reverse alignments the
    /// first reference base corresponds to the highest raw cycle of this run.
    pub(crate) fn unclipped_5p(&self, role: ReadRole, reverse: bool) -> Option<i64> {
        let offset = i64::from(self.read_start[role.index()]?);
        let pos = self.reference_start as i64;
        Some(if reverse {
            pos + offset + 1
        } else {
            pos - offset
        })
    }
}

impl AlignedSource {
    /// Contiguous runs on both the raw read and the reference, shared by BAM
    /// projection and fragment QC. Only internal deletions belong to a run.
    pub(crate) fn mate_alignments(
        &self,
        role: ReadRole,
    ) -> impl Iterator<Item = &[AlignedInterval]> {
        let reverse = self.orientation.reverses(role);
        let mut rest = self.intervals.as_slice();
        std::iter::from_fn(move || loop {
            let first = rest
                .iter()
                .position(|i| i.read_start[role.index()].is_some())?;
            rest = &rest[first..];
            let mut raw = rest[0].read_range(role, reverse)?;
            let mut end = rest[0].reference_end();
            let mut matched = rest[0].is_match();
            let mut len = 1;
            for (index, interval) in rest.iter().enumerate().skip(1) {
                if interval.reference_start != end {
                    break;
                }
                end = interval.reference_end();
                if interval.op == AlignedOp::Deletion {
                    continue;
                }
                let Some(next) = interval.read_range(role, reverse) else {
                    break;
                };
                let contiguous = if reverse {
                    next.end == raw.start
                } else {
                    next.start == raw.end
                };
                if !contiguous {
                    break;
                }
                matched |= interval.is_match();
                raw = next;
                len = index + 1;
            }
            let piece = &rest[..len];
            rest = &rest[len..];
            if matched {
                return Some(piece);
            }
        })
    }
}

impl<B: std::ops::Deref<Target = [u8]>> FragmentRecord<B> {
    pub fn molecule_key(&self, policy: MoleculeGroupingPolicy) -> MoleculeKeyDerivability {
        use KeyUnavailableReason as Reason;
        use MoleculeKeyDerivability::{Complete, Unavailable};
        if self.sources.is_empty() {
            return Unavailable(Reason::NoPlacement);
        }
        if self.is_unplaced_by_ties() {
            return Unavailable(Reason::EqualBest);
        }
        if policy == MoleculeGroupingPolicy::None {
            return Unavailable(Reason::AssayNotEnabled);
        }
        let ends = ReadRole::ALL.map(|role| self.molecule_endpoint(role));
        Complete(match (ends, &self.r2) {
            ([Some(first), Some(second)], Some(_)) => MoleculeKey::pair(first, second),
            ([Some(end), None] | [None, Some(end)], Some(_)) => MoleculeKey::OneMate(end),
            ([Some(end), None], None) => MoleculeKey::SingleEnd(end, self.physical.fragment_length),
            _ => return Unavailable(Reason::EndpointUnresolved),
        })
    }

    /// Whether nothing in the fragment has the same place in all of its best
    /// placements. One source without a tie is enough to identify a molecule,
    /// and so is a part that they share.
    pub(crate) fn is_unplaced_by_ties(&self) -> bool {
        self.equal_best_distinct_identity
            && (self.sources.iter()).all(|source| source.tied && !source.has_shared_coordinates)
    }

    /// The unclipped 5′ end of a mate in the representative alignment, or
    /// `None` if no base of the mate is aligned. Clipped bases move only the
    /// first aligned base, so copies clipped differently keep the same end.
    /// A tied source supplies the end only if the mate has no other: molecules
    /// that share a repeat would otherwise share the end.
    pub(crate) fn molecule_endpoint(&self, role: ReadRole) -> Option<MoleculeEndpoint> {
        let (_, source, first) = self
            .sources
            .iter()
            .flat_map(|source| {
                let reverse = source.orientation.reverses(role);
                source
                    .read_ranges(role)
                    .filter(|(i, _)| i.is_match())
                    .map(move |(i, raw)| {
                        let at = if reverse {
                            i.reference_end() - 1
                        } else {
                            i.reference_start
                        };
                        ((source.tied, raw.start, at), source, i)
                    })
            })
            .min_by_key(|&(key, ..)| key)?;
        let reverse = source.orientation.reverses(role);
        let unclipped_5p = first.unclipped_5p(role, reverse)?;
        let (role, orientation) = match source.chemistry {
            ChemistryComparison::Dna if reverse => (None, GenomicOrientation::Reverse),
            ChemistryComparison::Dna => (None, GenomicOrientation::Forward),
            _ => (Some(role), source.orientation),
        };
        Some(MoleculeEndpoint {
            role,
            contig_id: source.contig_id,
            orientation,
            unclipped_5p,
            chemistry: source.chemistry,
        })
    }
}

/// What follows the shared end in an encoded key, in sort order.
#[repr(u8)]
enum KeyKind {
    /// A pair, or a single-end fragment. The two never share a library.
    Complete,
    /// The other end of a pair, sorted elsewhere by its first end.
    PairEnd,
    OneMate,
}

impl MoleculeKey {
    /// The bytes that identify the shared end at the start of an encoded key.
    pub(crate) const END_BYTES: usize = 19;

    fn pair(first: MoleculeEndpoint, second: MoleculeEndpoint) -> Self {
        let mut ends = [first, second];
        // Stable, and WGBS ends differ in their role.
        ends.sort_by_key(|end| {
            let position = (end.contig_id, end.unclipped_5p, end.orientation);
            (end.role, end.role.is_none().then_some(position))
        });
        Self::Pair(ends)
    }

    pub(crate) const MARKER_BYTES: usize = Self::END_BYTES + 1;
    // A pair adds a second endpoint, a single read at most a tag and a u64.
    pub(crate) const MAX_BYTES: usize = Self::MARKER_BYTES + Self::END_BYTES;

    /// Keys with the same first end sort together, pairs before a fragment
    /// with only that mate placed. Only the used prefix enters the sort.
    pub(crate) fn encode(&self) -> ([u8; Self::MAX_BYTES], u8) {
        let mut bytes = [0; Self::MAX_BYTES];
        let (first, tail) = bytes.split_at_mut(Self::MARKER_BYTES);
        let len = match self {
            Self::Pair([first_end, second]) => {
                first_end.encode(KeyKind::Complete, first);
                second.encode_end(tail);
                Self::MAX_BYTES
            }
            Self::OneMate(end) => {
                end.encode(KeyKind::OneMate, first);
                Self::MARKER_BYTES
            }
            Self::SingleEnd(end, length) => {
                end.encode(KeyKind::Complete, first);
                // The tag keeps an unknown length apart from every known one.
                tail[0] = u8::from(length.is_some());
                tail[1..9].copy_from_slice(&length.unwrap_or(0).to_be_bytes());
                Self::MARKER_BYTES + 9
            }
        };
        (bytes, len as u8)
    }

    /// Marks the second end of a pair, which its own key does not start with.
    pub(crate) fn second_end_marker(&self) -> Option<[u8; Self::MARKER_BYTES]> {
        let Self::Pair([_, second]) = self else {
            return None;
        };
        let mut bytes = [0; Self::MARKER_BYTES];
        second.encode(KeyKind::PairEnd, &mut bytes);
        Some(bytes)
    }

    pub(crate) fn is_one_mate(encoded: &[u8]) -> bool {
        encoded[Self::END_BYTES] == KeyKind::OneMate as u8
    }
}

impl MoleculeEndpoint {
    fn encode(self, kind: KeyKind, bytes: &mut [u8]) {
        self.encode_end(&mut bytes[..MoleculeKey::END_BYTES]);
        bytes[MoleculeKey::END_BYTES] = kind as u8;
    }

    fn encode_end(self, bytes: &mut [u8]) {
        bytes[0] = self.role.map_or(0, |role| role as u8);
        bytes[1] = self.chemistry.code();
        bytes[2..10].copy_from_slice(&self.contig_id.to_be_bytes());
        bytes[10] = u8::from(self.orientation == GenomicOrientation::Reverse);
        // Flipping the sign bit makes the byte order the numeric order.
        bytes[11..].copy_from_slice(&(self.unclipped_5p ^ i64::MIN).to_be_bytes());
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment_record::{AlignedColumn, AlignedOp, BaseAcceptance, RawTemplateRead};

    /// A column of one mate.
    fn column(role: ReadRole, raw_offset: u64, coordinate: u64) -> AlignedColumn {
        let raw = ReadRole::ALL.map(|other| (other == role).then_some(raw_offset));
        (raw, Some(coordinate))
    }

    fn source(
        chemistry: ChemistryComparison,
        orientation: GenomicOrientation,
        columns: &[AlignedColumn],
    ) -> AlignedSource {
        let mut source = AlignedSource {
            contig_id: 7,
            orientation,
            chemistry,
            mapq: 60,
            tied: false,
            state_dependent: false,
            has_shared_coordinates: false,
            acceptance: Some(BaseAcceptance::Unrivaled),
            intervals: Vec::new(),
        };
        source.set_columns(columns);
        source
    }

    /// The bases of R1 at 10 and 11, and those of R2 at 20 and 21.
    fn record(
        chemistry: ChemistryComparison,
        orientation: GenomicOrientation,
        paired: bool,
    ) -> FragmentRecord {
        let read = || RawTemplateRead {
            sequence: b"CG".to_vec(),
            quality: b"II".to_vec(),
            template_end: 2,
        };
        let mut columns = [0, 1]
            .map(|raw| column(ReadRole::R1, raw, 10 + raw))
            .to_vec();
        if paired {
            columns.extend([0, 1].map(|raw| column(ReadRole::R2, raw, 20 + raw)));
        }
        FragmentRecord {
            ordinal: 0,
            qname: b"fragment".to_vec(),
            r1: read(),
            r2: paired.then(read),
            physical: Default::default(),
            equal_best_distinct_identity: false,
            search_limited: false,
            mapq: 60,
            sources: vec![source(chemistry, orientation, &columns)],
        }
    }

    #[test]
    fn template_five_prime_edges_follow_mate_and_orientation() {
        for (orientation, expected) in [
            (GenomicOrientation::Forward, [10, 21]),
            (GenomicOrientation::Reverse, [11, 20]),
        ] {
            let record = record(ChemistryComparison::C2T, orientation, true);
            assert_eq!(ends(&record), expected);
        }
    }

    fn key(record: &FragmentRecord) -> MoleculeKey {
        match record.molecule_key(MoleculeGroupingPolicy::Coordinate) {
            MoleculeKeyDerivability::Complete(key) => key,
            MoleculeKeyDerivability::Unavailable(reason) => panic!("no key: {reason:?}"),
        }
    }

    fn ends(record: &FragmentRecord) -> Vec<i64> {
        let ends = match key(record) {
            MoleculeKey::Pair(ends) => ends.to_vec(),
            MoleculeKey::OneMate(end) | MoleculeKey::SingleEnd(end, _) => vec![end],
        };
        ends.iter().map(|end| end.unclipped_5p).collect()
    }

    /// Clips every base of `role` before `raw_offset`.
    fn clip(record: &mut FragmentRecord, role: ReadRole, raw_offset: u64) {
        let mut columns = record.sources[0].columns();
        columns.retain(|(raw, _)| raw[role.index()].is_none_or(|raw| raw >= raw_offset));
        record.sources[0].set_columns(&columns);
    }

    #[test]
    fn clipped_and_masked_bases_keep_the_unclipped_five_prime_end() {
        for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
            let mut original = record(ChemistryComparison::C2T, orientation, true);
            // Lay both mates out from their 5′ ends toward the interior.
            let mut columns = original.sources[0].columns();
            for (raw, coordinate) in &mut columns {
                let (role, start) = match raw[0] {
                    Some(_) => (ReadRole::R1, 10),
                    None => (ReadRole::R2, 20),
                };
                let raw = raw[role.index()].unwrap();
                *coordinate = Some(if orientation.reverses(role) {
                    start + 1 - raw
                } else {
                    start + raw
                });
            }
            original.sources[0].set_columns(&columns);
            let expected = key(&original);
            for role in ReadRole::ALL {
                let mut clipped = original.clone();
                clip(&mut clipped, role, 1);
                assert_eq!(key(&clipped), expected, "{orientation:?} {role:?}");
            }
            // Withholding the CpG calls does not change the physical end.
            let mut masked = original;
            for interval in &mut masked.sources[0].intervals {
                interval.op = AlignedOp::Match { certain: false };
            }
            assert_eq!(key(&masked), expected);
        }
    }

    #[test]
    fn unclipped_ends_can_leave_the_contig_and_sort_numerically() {
        let mut keys = Vec::new();
        for (orientation, coordinate, expected) in [
            (GenomicOrientation::Forward, 0, -5),
            (GenomicOrientation::Forward, 4, -1),
            (GenomicOrientation::Forward, 5, 0),
            // The contig ends at 12.
            (GenomicOrientation::Reverse, 11, 17),
        ] {
            let mut record = record(ChemistryComparison::C2T, orientation, false);
            record.sources[0].set_columns(&[column(ReadRole::R1, 5, coordinate)]);
            assert_eq!(ends(&record), [expected]);
            keys.push(key(&record).encode());
        }
        assert!(keys.is_sorted());
        keys.dedup();
        assert_eq!(keys.len(), 4);
    }

    fn copied_primer_record() -> FragmentRecord {
        let mut record = record(ChemistryComparison::C2T, GenomicOrientation::Forward, true);
        record.sources[0].set_columns(&[
            ([Some(0), Some(1)], Some(10)),
            ([Some(1), Some(0)], Some(11)),
        ]);
        record.validate().unwrap();
        record
    }

    #[test]
    fn copied_primer_retains_the_physical_mate_endpoint() {
        let record = copied_primer_record();
        assert_eq!(ends(&record), [10, 12]);
    }

    #[test]
    fn quality_total_counts_the_template_of_the_placed_mates() {
        let mut record = record(ChemistryComparison::C2T, GenomicOrientation::Forward, true);
        record.r1.sequence = b"ACGTAC".to_vec();
        record.r1.quality = b"!#5I~~".to_vec();
        record.r1.template_end = 4;
        assert_eq!(record.placed_quality_total(), 2 + 20 + 40 + 2 * 40);
        clip(&mut record, ReadRole::R2, u64::MAX);
        assert_eq!(record.placed_quality_total(), 2 + 20 + 40);
        record.sources.clear();
        assert_eq!(record.placed_quality_total(), 0);
    }

    #[test]
    fn quality_total_includes_primer_and_its_copy() {
        let mut record = copied_primer_record();
        assert_eq!(record.placed_quality_total(), 160);
        // Both raw qualities contribute at the primer-derived physical nucleotide.
        record.r1.quality[1] = b'!';
        record.r2.as_mut().unwrap().quality[0] = b'~';
        assert_eq!(record.placed_quality_total(), 173);
    }

    #[test]
    fn identity_ignores_internal_alignment_confidence_and_topology_but_splits_source() {
        let original = record(ChemistryComparison::C2T, GenomicOrientation::Forward, true);
        let mut changed = original.clone();
        changed.mapq = 0;
        changed.sources[0].mapq = 0;
        changed.sources[0].acceptance = None;
        changed.sources[0].intervals[1].op = AlignedOp::Insertion;
        assert_eq!(key(&original), key(&changed));
        let opposite = record(ChemistryComparison::G2A, GenomicOrientation::Forward, true);
        assert_ne!(key(&original), key(&opposite));
    }

    /// A pair whose mates align at raw offset zero, as `(contig, base, strand)`.
    fn placed(source: ChemistryComparison, mates: [(u64, u64, char); 2]) -> FragmentRecord {
        let mut record = split_record();
        for (index, (contig_id, base, strand)) in mates.into_iter().enumerate() {
            let role = ReadRole::ALL[index];
            let forward = GenomicOrientation::Forward;
            let orientation = if forward.reverses(role) == (strand == '-') {
                forward
            } else {
                GenomicOrientation::Reverse
            };
            let columns = [column(role, 0, base)];
            record.sources[index] = AlignedSource {
                contig_id,
                ..self::source(source, orientation, &columns)
            };
        }
        record
    }

    #[test]
    fn dna_pairs_ignore_which_mate_read_which_end() {
        let dna = |mates| key(&placed(ChemistryComparison::Dna, mates));
        let swapped = |[a, b]: [_; 2]| [b, a];
        let pairs = [
            [(7, 10, '+'), (7, 40, '-')], // FR
            [(7, 10, '-'), (7, 40, '+')], // RF
            [(7, 10, '+'), (7, 40, '+')], // FF
            [(7, 10, '-'), (7, 40, '-')], // RR
            [(7, 40, '+'), (8, 10, '-')], // Chimeric
        ];
        let mut keys = Vec::new();
        for pair in pairs {
            assert_eq!(dna(pair), dna(swapped(pair)));
            let marker = dna(pair).second_end_marker().unwrap();
            assert_eq!(marker, dna(swapped(pair)).second_end_marker().unwrap());
            // The key starts with one end and the marker with the other.
            assert_ne!(
                dna(pair).encode().0[..MoleculeKey::END_BYTES],
                marker[..MoleculeKey::END_BYTES]
            );
            keys.push(dna(pair).encode());
        }
        keys.sort();
        keys.dedup();
        assert_eq!(keys.len(), pairs.len());
    }

    #[test]
    fn the_four_bisulfite_strands_keep_separate_keys() {
        use ChemistryComparison::{C2T, G2A};
        let pair = [(7, 10, '+'), (7, 40, '-')];
        let swapped = [pair[1], pair[0]];
        // OT, CTOB, CTOT and OB at the same outer coordinates.
        let mut keys = [(C2T, pair), (G2A, pair), (C2T, swapped), (G2A, swapped)]
            .map(|(source, mates)| key(&placed(source, mates)).encode())
            .to_vec();
        keys.sort();
        keys.dedup();
        assert_eq!(keys.len(), 4);
    }

    #[test]
    fn one_placed_dna_mate_shares_the_end_with_either_role() {
        let dna = |mates| placed(ChemistryComparison::Dna, mates);
        let (left, right) = ((7, 10, '+'), (7, 40, '-'));
        let only = |mut record: FragmentRecord, role: ReadRole| {
            // The first source holds R1 and the second one R2.
            record.sources.swap(0, role.index());
            record.sources.truncate(1);
            key(&record)
        };
        let end = only(dna([left, right]), ReadRole::R1);
        assert!(matches!(end, MoleculeKey::OneMate(_)));
        assert_eq!(end, only(dna([right, left]), ReadRole::R2));
        assert_ne!(end, only(dna([right, left]), ReadRole::R1));
    }

    #[test]
    fn one_placed_mate_sorts_after_every_pair_and_marker_at_its_end() {
        let pair = record(ChemistryComparison::C2T, GenomicOrientation::Forward, true);
        for role in ReadRole::ALL {
            let mut one = pair.clone();
            let other = if role == ReadRole::R1 {
                ReadRole::R2
            } else {
                ReadRole::R1
            };
            clip(&mut one, other, u64::MAX);
            let (one, len) = key(&one).encode();
            assert_eq!(len, 20);
            let one = &one[..usize::from(len)];
            let marker = key(&pair).second_end_marker().unwrap();
            let (bytes, len) = key(&pair).encode();
            assert_eq!(len, 39);
            assert_eq!(marker.len(), 20);
            let shared = match role {
                ReadRole::R1 => &bytes[..usize::from(len)],
                ReadRole::R2 => &marker[..],
            };
            assert_eq!(
                one[..MoleculeKey::END_BYTES],
                shared[..MoleculeKey::END_BYTES]
            );
            assert!(shared < one);
            assert!(MoleculeKey::is_one_mate(one) && !MoleculeKey::is_one_mate(shared));
        }
    }

    #[test]
    fn a_resolved_length_belongs_to_single_end_keys_only() {
        for paired in [false, true] {
            let with_length = |length| {
                let mut record = record(
                    ChemistryComparison::C2T,
                    GenomicOrientation::Forward,
                    paired,
                );
                record.physical.fragment_length = length;
                let encoded = key(&record).encode();
                assert_eq!(encoded.1, if paired { 39 } else { 29 });
                encoded
            };
            let mut keys: Vec<_> = [None, Some(0), Some(72), Some(88)]
                .map(with_length)
                .to_vec();
            assert_eq!(with_length(Some(72)), keys[2]);
            keys.dedup();
            assert_eq!(keys.len(), if paired { 1 } else { 4 });
        }
    }

    /// R1 and R2 as two genomic sources.
    fn split_record() -> FragmentRecord {
        let mut record = record(ChemistryComparison::C2T, GenomicOrientation::Forward, true);
        let mut right = record.sources[0].clone();
        right.intervals.drain(..2);
        record.sources[0].intervals.truncate(2);
        record.sources.push(right);
        record.validate().unwrap();
        record
    }

    #[test]
    fn chimeric_identity_uses_only_the_outer_endpoints_and_their_chemistry() {
        let original = split_record();
        // A further source and another junction inside the fragment.
        let mut inner = original.clone();
        let mut middle = inner.sources[0].clone();
        middle.contig_id = 8;
        middle.intervals.remove(0);
        inner.sources[0].intervals.truncate(1);
        inner.sources.insert(1, middle);
        inner.physical.fragment_length = Some(40);
        inner.validate().unwrap();
        assert_eq!(key(&original).encode(), key(&inner).encode());

        let mut mixed = original.clone();
        mixed.sources[1].chemistry = ChemistryComparison::G2A;
        assert_ne!(key(&original).encode(), key(&mixed).encode());
    }

    #[test]
    fn one_source_without_a_tie_completes_the_key() {
        let mut record = split_record();
        let expected = key(&record);
        record.equal_best_distinct_identity = true;
        for tied in [0, 1] {
            record.sources[tied].tied = true;
            record.sources[1 - tied].tied = false;
            assert_eq!(key(&record), expected);
        }
        record.sources[0].tied = true;
        assert_eq!(
            record.molecule_key(MoleculeGroupingPolicy::Coordinate),
            MoleculeKeyDerivability::Unavailable(KeyUnavailableReason::EqualBest)
        );
    }

    /// R1 starts in a tied repeat and continues in a unique source at `unique`.
    fn repeat_start(unique: u64, orientation: GenomicOrientation) -> FragmentRecord {
        let mut record = record(ChemistryComparison::C2T, orientation, false);
        let mut right = record.sources[0].clone();
        right.contig_id = 8;
        right.set_columns(&[column(ReadRole::R1, 1, unique)]);
        record.sources[0].intervals.truncate(1);
        record.sources[0].tied = true;
        record.sources.push(right);
        record.equal_best_distinct_identity = true;
        record
    }

    /// Adds an R2 that lies wholly in a tied repeat.
    fn with_tied_mate(mut record: FragmentRecord) -> FragmentRecord {
        record.r2 = Some(record.r1.clone());
        let mut mate = record.sources[0].clone();
        mate.contig_id = 9;
        mate.intervals[0].read_start.swap(0, 1);
        record.sources.push(mate);
        record
    }

    #[test]
    fn a_source_without_a_tie_supplies_the_end_before_a_tied_one() {
        let single = |record| record;
        let one_mate = |mut record: FragmentRecord| {
            record.r2 = Some(record.r1.clone());
            record
        };
        let shapes: [fn(FragmentRecord) -> FragmentRecord; 3] = [single, one_mate, with_tied_mate];
        for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
            for shape in shapes {
                let original = shape(repeat_start(100, orientation));
                // The base at raw offset 1 leads outward to the end.
                let expected = match orientation {
                    GenomicOrientation::Forward => 99,
                    GenomicOrientation::Reverse => 102,
                };
                assert_eq!(ends(&original)[0], expected);

                // Both the displayed copy of the repeat and a clip there are free.
                let mut copy = original.clone();
                copy.sources[0].contig_id = 6;
                copy.sources[0].intervals[0].reference_start = 500;
                assert_eq!(key(&copy), key(&original));
                copy.sources[0].intervals.clear();
                assert_eq!(key(&copy), key(&original));

                let other = shape(repeat_start(200, orientation));
                assert_ne!(key(&other), key(&original));
            }
        }
    }

    #[test]
    fn tied_ends_of_a_pair_take_the_unique_source_between_them() {
        let pair = |unique| {
            let mut record = with_tied_mate(repeat_start(unique, GenomicOrientation::Forward));
            // R2 reaches the unique source too.
            let mut columns = record.sources[1].columns();
            columns.push(column(ReadRole::R2, 1, unique + 10));
            record.sources[1].set_columns(&columns);
            record
        };
        assert_eq!(ends(&pair(100)), [99, 112]);
        assert_eq!(key(&pair(100)), key(&pair(100)));
        assert_ne!(key(&pair(100)), key(&pair(200)));
        // Without a tie, the first aligned base gives each end.
        let mut fixed = pair(100);
        fixed.equal_best_distinct_identity = false;
        for source in &mut fixed.sources {
            source.tied = false;
        }
        assert_eq!(ends(&fixed), [10, 11]);
    }

    #[test]
    fn a_shared_part_of_a_tied_source_completes_the_key() {
        for paired in [false, true] {
            let mut record = record(
                ChemistryComparison::C2T,
                GenomicOrientation::Forward,
                paired,
            );
            let expected = key(&record);
            record.equal_best_distinct_identity = true;
            record.sources[0].tied = true;
            assert_eq!(
                record.molecule_key(MoleculeGroupingPolicy::Coordinate),
                MoleculeKeyDerivability::Unavailable(KeyUnavailableReason::EqualBest)
            );
            record.sources[0].has_shared_coordinates = true;
            record.sources[0].state_dependent = true;
            record.sources[0].acceptance = None;
            assert_eq!(key(&record), expected);
        }
    }

    #[test]
    fn grouping_permission_and_ambiguity_semantics() {
        let mut record = record(ChemistryComparison::Dna, GenomicOrientation::Forward, false);
        assert_eq!(
            record.molecule_key(MoleculeGroupingPolicy::Coordinate),
            record.molecule_key(MoleculeGroupingPolicy::Coordinate)
        );
        assert_eq!(
            record.molecule_key(MoleculeGroupingPolicy::None),
            MoleculeKeyDerivability::Unavailable(KeyUnavailableReason::AssayNotEnabled)
        );
        assert!(matches!(
            record.molecule_key(MoleculeGroupingPolicy::Coordinate),
            MoleculeKeyDerivability::Complete(_)
        ));
        record.equal_best_distinct_identity = true;
        record.sources[0].tied = true;
        assert_eq!(
            record.molecule_key(MoleculeGroupingPolicy::Coordinate),
            MoleculeKeyDerivability::Unavailable(KeyUnavailableReason::EqualBest)
        );
        record.equal_best_distinct_identity = false;
        // R2 is present but not placed.
        record.r2 = Some(record.r1.clone());
        assert!(matches!(key(&record), MoleculeKey::OneMate(_)));
        for interval in &mut record.sources[0].intervals {
            interval.op = AlignedOp::Insertion;
        }
        assert_eq!(
            record.molecule_key(MoleculeGroupingPolicy::Coordinate),
            MoleculeKeyDerivability::Unavailable(KeyUnavailableReason::EndpointUnresolved)
        );
    }
}
