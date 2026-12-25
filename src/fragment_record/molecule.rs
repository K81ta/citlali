//! Physical-template endpoints for duplicate grouping.

use serde::{Deserialize, Serialize};

use super::{
    ChemistryComparison, FragmentRecord, GenomicOrientation, MappingState, RawAtom,
    RawObservationKey, RawTemplateRead, RepresentativeSegment,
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

impl RawTemplateRead {
    pub(crate) fn first_molecule_observation(
        &self,
        role: ReadRole,
        annotations: &[super::ObservationAnnotation],
    ) -> Option<RawObservationKey> {
        let limit = self.sequence.len().min(self.quality.len()) as u64;
        self.template_intervals
            .iter()
            .flat_map(|interval| interval.start..interval.end.min(limit))
            .find(|&offset| {
                !annotations.iter().any(|annotation| {
                    annotation.role == role
                        && annotation.raw_start <= offset
                        && offset < annotation.raw_end
                })
            })
            .map(|raw_offset| RawObservationKey { role, raw_offset })
    }
}

impl FragmentRecord {
    pub(super) fn molecule_observation(&self, role: ReadRole) -> Option<RawObservationKey> {
        self.raw_read(role)?
            .first_molecule_observation(role, &self.annotations)
    }

    pub fn molecule_key(&self, policy: MoleculeGroupingPolicy) -> MoleculeKeyDerivability {
        use KeyUnavailableReason as Reason;
        use MoleculeKeyDerivability::{Complete, Unavailable};
        if self.state == MappingState::Unmapped {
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

    /// Whether a competitor of equal score changes this genomic source.
    pub(super) fn source_tied(&self, source: usize) -> bool {
        let evidence = self.component_confidence[source].evidence.placement;
        self.equal_best_distinct_identity
            && (evidence.equal_best_candidates > 1
                || evidence.best_competitor_score == Some(evidence.best_score))
    }

    /// Whether nothing in the fragment has the same place in all of its best
    /// placements. One source without a tie is enough to identify a molecule,
    /// and so is a part that they share.
    fn is_unplaced_by_ties(&self) -> bool {
        self.equal_best_distinct_identity
            && self
                .component_confidence
                .iter()
                .enumerate()
                .all(|(source, component)| {
                    let pieces = &component.assignment.pieces;
                    self.source_tied(source)
                        && pieces.iter().all(|p| p.shared_reference_range.is_none())
                })
    }

    /// The unclipped 5′ end of a mate in the representative alignment, or
    /// `None` if no base of the mate is aligned. Clipped bases move only the
    /// first aligned base, so copies clipped differently keep the same end.
    /// A tied source supplies the end only if the mate has no other: molecules
    /// that share a repeat would otherwise share the end.
    fn molecule_endpoint(&self, role: ReadRole) -> Option<MoleculeEndpoint> {
        let segments = &self.representative.as_ref()?.segments;
        let (_, raw_offset, coordinate, source) = segments
            .iter()
            .enumerate()
            .flat_map(|(source, segment)| {
                let tied = self.source_tied(source);
                let aligned = move |&(atom, coordinate): &(Option<RawAtom>, Option<u64>)| {
                    let raw = atom?.observations().find(|raw| raw.role == role)?;
                    Some((tied, raw.raw_offset, coordinate?, source))
                };
                segment.columns.iter().filter_map(aligned)
            })
            .min()?;
        let RepresentativeSegment {
            contig_id,
            orientation,
            ..
        } = segments[source];
        let (strand, unclipped_5p) = if orientation.reverses(role) {
            let end = coordinate as i64 + 1 + raw_offset as i64;
            (GenomicOrientation::Reverse, end)
        } else {
            let end = coordinate as i64 - raw_offset as i64;
            (GenomicOrientation::Forward, end)
        };
        let chemistry = self.component_confidence[source].assignment.chemistry;
        let (role, orientation) = match chemistry {
            ChemistryComparison::Dna => (None, strand),
            ChemistryComparison::C2T | ChemistryComparison::G2A => (Some(role), orientation),
        };
        Some(MoleculeEndpoint {
            role,
            contig_id,
            orientation,
            unclipped_5p,
            chemistry,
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

    /// Keys with the same first end sort together, pairs before a fragment
    /// with only that mate placed.
    pub(crate) fn encode(&self) -> Vec<u8> {
        let mut bytes = Vec::with_capacity(1 + 2 * Self::END_BYTES);
        match self {
            Self::Pair([first, second]) => {
                first.encode(KeyKind::Complete, &mut bytes);
                second.encode_end(&mut bytes);
            }
            Self::OneMate(end) => end.encode(KeyKind::OneMate, &mut bytes),
            Self::SingleEnd(end, length) => {
                end.encode(KeyKind::Complete, &mut bytes);
                // The tag keeps an unknown length apart from every known one.
                bytes.push(u8::from(length.is_some()));
                bytes.extend_from_slice(&length.unwrap_or(0).to_be_bytes());
            }
        }
        bytes
    }

    /// Marks the second end of a pair, which its own key does not start with.
    pub(crate) fn second_end_marker(&self) -> Option<Vec<u8>> {
        let Self::Pair([_, second]) = self else {
            return None;
        };
        let mut bytes = Vec::with_capacity(1 + Self::END_BYTES);
        second.encode(KeyKind::PairEnd, &mut bytes);
        Some(bytes)
    }

    pub(crate) fn is_one_mate(encoded: &[u8]) -> bool {
        encoded[Self::END_BYTES] == KeyKind::OneMate as u8
    }
}

impl MoleculeEndpoint {
    fn encode(self, kind: KeyKind, bytes: &mut Vec<u8>) {
        self.encode_end(bytes);
        bytes.push(kind as u8);
    }

    fn encode_end(self, bytes: &mut Vec<u8>) {
        let start = bytes.len();
        let role = self.role.map_or(0, |role| role as u8);
        bytes.extend_from_slice(&[role, chemistry_byte(self.chemistry)]);
        bytes.extend_from_slice(&self.contig_id.to_be_bytes());
        bytes.push(u8::from(self.orientation == GenomicOrientation::Reverse));
        // Flipping the sign bit makes the byte order the numeric order.
        bytes.extend_from_slice(&(self.unclipped_5p ^ i64::MIN).to_be_bytes());
        debug_assert_eq!(bytes.len() - start, MoleculeKey::END_BYTES);
    }
}

fn chemistry_byte(chemistry: ChemistryComparison) -> u8 {
    match chemistry {
        ChemistryComparison::Dna => 0,
        ChemistryComparison::C2T => 1,
        ChemistryComparison::G2A => 2,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment_record::{
        AllBestInvariant, ComponentAssignment, ComponentAssignmentPiece, ComponentConfidence,
        ComponentMapqEvidence, ComponentRawInterval, FragmentRelation, MapqEvidence, RawAtom,
        RawInterval, RawReferenceInvariant, RawTemplateRead, RepresentativeAlignment,
        RepresentativeSegment, SamePhysicalInvariant, SegmentTransitionKind,
    };

    fn record(
        source: ChemistryComparison,
        orientation: GenomicOrientation,
        paired: bool,
    ) -> FragmentRecord {
        let read = || RawTemplateRead {
            sequence: b"CG".to_vec(),
            quality: b"II".to_vec(),
            template_intervals: vec![RawInterval { start: 0, end: 2 }],
        };
        let roles: &[_] = if paired {
            &[ReadRole::R1, ReadRole::R2]
        } else {
            &[ReadRole::R1]
        };
        let mut raw_reference = Vec::new();
        for &role in roles {
            for raw_offset in 0..2 {
                let raw = RawObservationKey { role, raw_offset };
                let coordinate = if role == ReadRole::R1 { 10 } else { 20 } + raw_offset;
                raw_reference.push(RawReferenceInvariant {
                    raw,
                    contig_id: Some(7),
                    reference_coordinate: Some(coordinate),
                    orientation: Some(orientation),
                    chemistry: Some(source),
                    same_physical: SamePhysicalInvariant::Single,
                    primer: false,
                    technical: false,
                });
            }
        }
        FragmentRecord {
            ordinal: 0,
            qname: b"fragment".to_vec(),
            r1: read(),
            r2: paired.then(read),
            annotations: Vec::new(),
            physical: Default::default(),
            state: MappingState::Mapped,
            equal_best_distinct_identity: false,
            search_limited: false,
            representative: Some(RepresentativeAlignment {
                relation: if paired {
                    FragmentRelation::Separated
                } else {
                    FragmentRelation::SingleEnd
                },
                objective_score: 0,
                query_only_insertions: Vec::new(),
                segments: vec![RepresentativeSegment {
                    contig_id: 7,
                    orientation,
                    reference_range: 10..if paired { 22 } else { 12 },
                    columns: raw_reference
                        .iter()
                        .map(|raw| {
                            (
                                Some(RawAtom {
                                    first: raw.raw,
                                    second: None,
                                }),
                                raw.reference_coordinate,
                            )
                        })
                        .collect(),
                }],
                transitions: Vec::new(),
            }),
            all_best: Some(AllBestInvariant {
                raw_reference,
                endpoint_boundaries: match orientation {
                    GenomicOrientation::Forward => [Some(10), paired.then_some(21)],
                    GenomicOrientation::Reverse => [Some(11), paired.then_some(20)],
                },
            }),
            mapq_evidence: None,
            component_confidence: vec![ComponentConfidence {
                assignment: ComponentAssignment {
                    chemistry: source,
                    pieces: roles
                        .iter()
                        .map(|&role| ComponentAssignmentPiece {
                            shared_reference_range: None,
                            reference_range: if role == ReadRole::R1 { 10..12 } else { 20..22 },
                            raw_intervals: vec![ComponentRawInterval {
                                role,
                                interval: RawInterval { start: 0, end: 2 },
                            }],
                        })
                        .collect(),
                },
                evidence: ComponentMapqEvidence {
                    placement: MapqEvidence::new(0, None),
                    preserved_competitors: 0,
                    changed_alone_competitors: 0,
                    changed_with_others_competitors: 0,
                },
            }],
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
        let segment = &mut record.representative.as_mut().unwrap().segments[0];
        segment.columns.retain(|(atom, _)| {
            let raw = atom.unwrap().first;
            raw.role != role || raw.raw_offset >= raw_offset
        });
        let common = record.all_best.as_mut().unwrap();
        common.endpoint_boundaries[role.index()] = None;
        common
            .raw_reference
            .retain(|raw| raw.raw.role != role || raw.raw.raw_offset >= raw_offset);
    }

    #[test]
    fn clipped_and_masked_bases_keep_the_unclipped_five_prime_end() {
        for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
            let mut original = record(ChemistryComparison::C2T, orientation, true);
            // Lay both mates out from their 5′ ends toward the interior.
            for (atom, coordinate) in
                &mut original.representative.as_mut().unwrap().segments[0].columns
            {
                let raw = atom.unwrap().first;
                let start = if raw.role == ReadRole::R1 { 10 } else { 20 };
                *coordinate = Some(if orientation.reverses(raw.role) {
                    start + 1 - raw.raw_offset
                } else {
                    start + raw.raw_offset
                });
            }
            let expected = key(&original);
            for role in ReadRole::ALL {
                let mut clipped = original.clone();
                clip(&mut clipped, role, 1);
                assert_eq!(key(&clipped), expected, "{orientation:?} {role:?}");
            }
            // Withholding the CpG calls does not change the physical end.
            let mut masked = original;
            let common = masked.all_best.as_mut().unwrap();
            common.endpoint_boundaries = [None; 2];
            for raw in &mut common.raw_reference {
                (raw.contig_id, raw.reference_coordinate) = (None, None);
                (raw.orientation, raw.chemistry) = (None, None);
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
            let segment = &mut record.representative.as_mut().unwrap().segments[0];
            segment.columns = vec![(
                Some(RawAtom {
                    first: RawObservationKey {
                        role: ReadRole::R1,
                        raw_offset: 5,
                    },
                    second: None,
                }),
                Some(coordinate),
            )];
            assert_eq!(ends(&record), [expected]);
            keys.push(key(&record).encode());
        }
        assert!(keys.is_sorted());
        keys.dedup();
        assert_eq!(keys.len(), 4);
    }

    fn copied_primer_record() -> FragmentRecord {
        let mut record = record(ChemistryComparison::C2T, GenomicOrientation::Forward, true);
        let paired_atom = |offset| {
            RawAtom::normalized(
                RawObservationKey {
                    role: ReadRole::R1,
                    raw_offset: offset,
                },
                Some(RawObservationKey {
                    role: ReadRole::R2,
                    raw_offset: 1 - offset,
                }),
            )
        };
        let common = record.all_best.as_mut().unwrap();
        for raw in &mut common.raw_reference {
            let physical = if raw.raw.role == ReadRole::R1 {
                raw.raw.raw_offset
            } else {
                1 - raw.raw.raw_offset
            };
            raw.reference_coordinate = Some(10 + physical);
            raw.same_physical = SamePhysicalInvariant::Paired(RawObservationKey {
                role: if raw.raw.role == ReadRole::R1 {
                    ReadRole::R2
                } else {
                    ReadRole::R1
                },
                raw_offset: 1 - raw.raw.raw_offset,
            });
            raw.primer = raw.raw.role == ReadRole::R1 && raw.raw.raw_offset == 1;
        }
        common.endpoint_boundaries = [Some(10), Some(12)];
        let representative = record.representative.as_mut().unwrap();
        representative.relation = FragmentRelation::Overlap {
            r2_start_r1_index: 0,
        };
        representative.segments[0].reference_range = 10..12;
        representative.segments[0].columns = (0..2)
            .map(|offset| (Some(paired_atom(offset)), Some(10 + offset)))
            .collect();
        record.component_confidence[0].assignment.pieces = vec![ComponentAssignmentPiece {
            shared_reference_range: None,
            reference_range: 10..12,
            raw_intervals: [ReadRole::R1, ReadRole::R2]
                .into_iter()
                .map(|role| ComponentRawInterval {
                    role,
                    interval: RawInterval { start: 0, end: 2 },
                })
                .collect(),
        }];
        record.validate().unwrap();
        record
    }

    #[test]
    fn copied_primer_retains_the_physical_mate_endpoint() {
        let record = copied_primer_record();
        assert_eq!(ends(&record), [10, 12]);
    }

    #[test]
    fn quality_total_matches_per_base_lookup_across_raw_intervals() {
        for paired in [false, true] {
            let mut record = record(
                ChemistryComparison::C2T,
                GenomicOrientation::Forward,
                paired,
            );
            record.r1.sequence = b"ACGTAC".to_vec();
            record.r1.quality = b"!#5I~".to_vec();
            record.r1.template_intervals = [(1, 3), (4, 4), (4, 7), (8, 9)]
                .map(|(start, end)| RawInterval { start, end })
                .to_vec();
            if let Some(read) = &mut record.r2 {
                read.quality = b"5I~".to_vec();
                read.template_intervals[0].end = 3;
            }
            for technical in [false, true] {
                if technical {
                    record
                        .annotations
                        .push(crate::fragment_record::ObservationAnnotation {
                            role: ReadRole::R1,
                            raw_start: 2,
                            raw_end: 3,
                        });
                }
                // Check each raw position independently of the interval-based traversal.
                let expected = ReadRole::ALL
                    .into_iter()
                    .flat_map(|role| {
                        (0..9).map(move |raw_offset| RawObservationKey { role, raw_offset })
                    })
                    .filter_map(|key| record.mapping_observation(key))
                    .map(|raw| u64::from(raw.quality - 33))
                    .sum::<u64>();
                assert_eq!(record.placed_quality_total(), expected);
            }
        }
    }

    #[test]
    fn mapping_quality_includes_primer_and_its_copy() {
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
        changed.mapq_evidence = Some(MapqEvidence::new(0, None));
        changed.representative.as_mut().unwrap().objective_score = 999;
        let common = changed.all_best.as_mut().unwrap();
        common.raw_reference[1].reference_coordinate = None;
        common.raw_reference[1].orientation = None;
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
            let segment = &mut record.representative.as_mut().unwrap().segments[index];
            (segment.contig_id, segment.orientation) = (contig_id, orientation);
            segment.reference_range = base..base + 1;
            segment.columns.truncate(1);
            segment.columns[0].1 = Some(base);
            record.component_confidence[index].assignment.chemistry = source;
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
                dna(pair).encode()[..MoleculeKey::END_BYTES],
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
        let only = |mut record: FragmentRecord, role| {
            for segment in &mut record.representative.as_mut().unwrap().segments {
                segment
                    .columns
                    .retain(|(atom, _)| atom.unwrap().first.role == role);
            }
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
            let one = key(&one).encode();
            let marker = key(&pair).second_end_marker().unwrap();
            let shared = match role {
                ReadRole::R1 => key(&pair).encode(),
                ReadRole::R2 => marker,
            };
            assert_eq!(
                one[..MoleculeKey::END_BYTES],
                shared[..MoleculeKey::END_BYTES]
            );
            assert!(shared < one);
            assert!(MoleculeKey::is_one_mate(&one) && !MoleculeKey::is_one_mate(&shared));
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
                key(&record).encode()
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
        let placement = record.representative.as_mut().unwrap();
        let mut right = placement.segments[0].clone();
        right.columns.drain(..2);
        right.reference_range = 20..22;
        placement.segments[0].columns.truncate(2);
        placement.segments[0].reference_range = 10..12;
        placement.segments.push(right);
        placement.transitions = vec![SegmentTransitionKind::UnobservedTransition];
        let mut right = record.component_confidence[0].clone();
        right.assignment.pieces.remove(0);
        record.component_confidence[0].assignment.pieces.truncate(1);
        record.component_confidence.push(right);
        record.validate().unwrap();
        record
    }

    #[test]
    fn chimeric_identity_uses_only_the_outer_endpoints_and_their_chemistry() {
        let original = split_record();
        // A further source and another junction inside the fragment.
        let mut inner = original.clone();
        let placement = inner.representative.as_mut().unwrap();
        let mut middle = placement.segments[0].clone();
        middle.contig_id = 8;
        middle.columns.remove(0);
        placement.segments[0].columns.truncate(1);
        placement.segments.insert(1, middle);
        placement
            .transitions
            .push(SegmentTransitionKind::ObservedSplit);
        let component = inner.component_confidence[0].clone();
        inner.component_confidence.insert(1, component);
        inner.physical.fragment_length = Some(40);
        inner.validate().unwrap();
        assert_eq!(key(&original).encode(), key(&inner).encode());

        let mut mixed = original.clone();
        mixed.component_confidence[1].assignment.chemistry = ChemistryComparison::G2A;
        assert_ne!(key(&original).encode(), key(&mixed).encode());
    }

    #[test]
    fn one_source_without_a_tie_completes_the_key() {
        let mut record = split_record();
        let expected = key(&record);
        record.equal_best_distinct_identity = true;
        let evidence = |record: &mut FragmentRecord, source: usize, tied| {
            let placement = &mut record.component_confidence[source].evidence.placement;
            placement.equal_best_candidates = if tied { 2 } else { 1 };
        };
        for tied in [0, 1] {
            evidence(&mut record, tied, true);
            evidence(&mut record, 1 - tied, false);
            assert_eq!(key(&record), expected);
        }
        evidence(&mut record, 0, true);
        // A tied score without a solved placement is also a tie.
        for solved in [true, false] {
            evidence(&mut record, 1, solved);
            record.component_confidence[1]
                .evidence
                .placement
                .best_competitor_score = Some(0);
            assert_eq!(
                record.molecule_key(MoleculeGroupingPolicy::Coordinate),
                MoleculeKeyDerivability::Unavailable(KeyUnavailableReason::EqualBest)
            );
        }
    }

    /// R1 starts in a tied repeat and continues in a unique source at `unique`.
    fn repeat_start(unique: u64, orientation: GenomicOrientation) -> FragmentRecord {
        let mut record = record(ChemistryComparison::C2T, orientation, false);
        let placement = record.representative.as_mut().unwrap();
        let mut right = placement.segments[0].clone();
        placement.segments[0].columns.truncate(1);
        right.contig_id = 8;
        right.columns.remove(0);
        right.columns[0].1 = Some(unique);
        placement.segments.push(right);
        record.equal_best_distinct_identity = true;
        let mut component = record.component_confidence[0].clone();
        component.evidence.placement.equal_best_candidates = 1;
        record.component_confidence.push(component);
        record.component_confidence[0]
            .evidence
            .placement
            .equal_best_candidates = 2;
        record
    }

    /// Adds an R2 that lies wholly in a tied repeat.
    fn with_tied_mate(mut record: FragmentRecord) -> FragmentRecord {
        record.r2 = Some(record.r1.clone());
        let placement = record.representative.as_mut().unwrap();
        placement.relation = FragmentRelation::Separated;
        let mut mate = placement.segments[0].clone();
        mate.contig_id = 9;
        mate.columns[0].0.as_mut().unwrap().first.role = ReadRole::R2;
        placement.segments.push(mate);
        let component = record.component_confidence[0].clone();
        record.component_confidence.push(component);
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
                let repeat = &mut copy.representative.as_mut().unwrap().segments[0];
                repeat.contig_id = 6;
                repeat.columns[0].1 = Some(500);
                assert_eq!(key(&copy), key(&original));
                let repeat = &mut copy.representative.as_mut().unwrap().segments[0];
                repeat.columns.clear();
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
            let segments = &mut record.representative.as_mut().unwrap().segments;
            let mut atom = segments[1].columns[0].0.unwrap();
            atom.first.role = ReadRole::R2;
            segments[1].columns.push((Some(atom), Some(unique + 10)));
            record
        };
        assert_eq!(ends(&pair(100)), [99, 112]);
        assert_eq!(key(&pair(100)), key(&pair(100)));
        assert_ne!(key(&pair(100)), key(&pair(200)));
        // Without a tie, the first aligned base gives each end.
        let mut fixed = pair(100);
        fixed.equal_best_distinct_identity = false;
        assert_eq!(ends(&fixed), [10, 11]);
    }

    #[test]
    fn close_competitors_admit_only_the_shared_bases_of_each_source() {
        use super::super::CorrespondenceAcceptance::{Shared, Unrivaled};

        let mut record = record(ChemistryComparison::C2T, GenomicOrientation::Forward, true);
        let segments = &mut record.representative.as_mut().unwrap().segments;
        let columns = segments[0].columns.split_off(2);
        segments[0].reference_range = 10..12;
        segments.push(RepresentativeSegment {
            reference_range: 20..22,
            columns,
            ..segments[0].clone()
        });
        let mut right = record.component_confidence[0].clone();
        right.assignment.pieces.remove(0);
        right.evidence.placement.aligned_atoms = 40;
        right.evidence.placement.seed_supported_atoms = 40;
        let left = &mut record.component_confidence[0];
        left.assignment.pieces.truncate(1);
        left.assignment.pieces[0].shared_reference_range = Some(10..11);
        left.evidence.placement = MapqEvidence {
            aligned_atoms: 40,
            seed_supported_atoms: 40,
            ..MapqEvidence::new(1_i64 << 32, Some(0))
        };
        record.component_confidence.push(right);

        // The right source keeps its MAPQ in all cases.
        let right_shares = |record: &mut FragmentRecord, shared| {
            let pieces = &mut record.component_confidence[1].assignment.pieces;
            pieces[0].shared_reference_range = shared;
        };
        let (kept, unrivaled) = (Some(Shared), Some(Unrivaled));
        for (competitor, tied, shared, expected) in [
            (None, false, None, [unrivaled; 4]),
            (Some(0), false, None, [kept, None, None, None]),
            (Some(0), false, Some(21..22), [kept, None, None, kept]),
            (Some(1 << 32), true, None, [kept, None, None, None]),
            (Some(1 << 32), true, Some(20..22), [kept, None, kept, kept]),
        ] {
            right_shares(&mut record, shared);
            record.mapq_evidence = Some(MapqEvidence::new(1 << 32, competitor));
            record.equal_best_distinct_identity = tied;
            assert!(record.source_mapq(1) >= 20);
            let confidence = record.correspondence_confidence();
            let raw = &record.all_best.as_ref().unwrap().raw_reference;
            assert_eq!(
                std::array::from_fn(|i| confidence.acceptance(&raw[i])),
                expected,
            );
            // The coordinate alone does not link the observation to a source.
            let wrong_mate = RawReferenceInvariant {
                raw: raw[0].raw,
                ..raw[2].clone()
            };
            assert_eq!(confidence.acceptance(&wrong_mate), None);
        }

        // Every base of a source is refused if the source itself is in doubt.
        record.search_limited = true;
        for piece in &mut record.component_confidence[1].assignment.pieces {
            piece.raw_intervals[0].interval.end = 1;
        }
        let refused = |record: &FragmentRecord| {
            let raw = &record.all_best.as_ref().unwrap().raw_reference;
            (record.correspondence_confidence().acceptance(&raw[2])).is_none()
        };
        assert!(refused(&record), "a short source of a tie, limited search");
        record.search_limited = false;
        assert!(!refused(&record));
        record.component_confidence[1]
            .evidence
            .placement
            .unresolved_competitor = true;
        assert!(refused(&record));
        let placement = &mut record.component_confidence[1].evidence.placement;
        placement.unresolved_competitor = false;
        placement.aligned_atoms = 19;
        assert!(refused(&record));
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
            let source = &mut record.component_confidence[0];
            source.evidence.placement.equal_best_candidates = 2;
            assert_eq!(
                record.molecule_key(MoleculeGroupingPolicy::Coordinate),
                MoleculeKeyDerivability::Unavailable(KeyUnavailableReason::EqualBest)
            );
            let pieces = &mut record.component_confidence[0].assignment.pieces;
            pieces[0].shared_reference_range = Some(10..12);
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
        record.component_confidence[0]
            .evidence
            .placement
            .equal_best_candidates = 2;
        assert_eq!(
            record.molecule_key(MoleculeGroupingPolicy::Coordinate),
            MoleculeKeyDerivability::Unavailable(KeyUnavailableReason::EqualBest)
        );
        record.equal_best_distinct_identity = false;
        // R2 is present but not placed.
        record.r2 = Some(record.r1.clone());
        assert!(matches!(key(&record), MoleculeKey::OneMate(_)));
        for (atom, _) in &mut record.representative.as_mut().unwrap().segments[0].columns {
            *atom = None;
        }
        assert_eq!(
            record.molecule_key(MoleculeGroupingPolicy::Coordinate),
            MoleculeKeyDerivability::Unavailable(KeyUnavailableReason::EndpointUnresolved)
        );
    }
}
