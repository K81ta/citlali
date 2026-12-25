//! Physical-template endpoints for duplicate grouping.

use serde::{Deserialize, Serialize};

use super::{
    AllBestInvariant, ChemistryComparison, FragmentRecord, FragmentRelation, GenomicOrientation,
    MappingState, RawAtom, RawObservationKey, RawTemplateRead, RepresentativeSegment,
};
use crate::input::ReadRole;

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MoleculeGroupingPolicy {
    #[default]
    Coordinate,
    None,
}

/// The mapped 5′ ends of a fragment’s mates, in R1/R2 order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MoleculeKey {
    pub endpoints: Vec<MoleculeEndpoint>,
    /// The resolved length of a single-end fragment, which fixes its other
    /// end. Always `None` for a pair, whose second mate gives that end.
    pub single_end_length: Option<u64>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MoleculeEndpoint {
    pub role: ReadRole,
    pub contig_id: u64,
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
    SourceUnresolved,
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
        if self.every_source_tied() {
            return Unavailable(Reason::EqualBest);
        }
        if policy == MoleculeGroupingPolicy::None {
            return Unavailable(Reason::AssayNotEnabled);
        }
        let mut endpoints = Vec::with_capacity(if self.r2.is_some() { 2 } else { 1 });
        for role in ReadRole::ALL {
            if self.raw_read(role).is_none() {
                continue;
            }
            let Some(endpoint) = self.molecule_endpoint(role) else {
                return Unavailable(Reason::EndpointUnresolved);
            };
            endpoints.push(endpoint);
        }
        Complete(MoleculeKey {
            endpoints,
            single_end_length: self.physical.fragment_length.filter(|_| self.r2.is_none()),
        })
    }

    /// Whether a competitor of equal score changes every genomic source. One
    /// source without such a competitor is enough to identify a molecule.
    fn every_source_tied(&self) -> bool {
        self.equal_best_distinct_identity
            && self.component_confidence.iter().all(|component| {
                let evidence = component.evidence.placement;
                evidence.equal_best_candidates > 1
                    || evidence.best_competitor_score == Some(evidence.best_score)
            })
    }

    /// A pair with only one placed mate still has one identifiable end.
    /// This is a collision key for counting, never a full duplicate key.
    pub(crate) fn partial_molecule_endpoint(&self) -> Option<MoleculeEndpoint> {
        let placement = self
            .representative
            .as_ref()
            .expect("mapped record has a placement");
        let mate = self.r2.as_ref()?;
        match placement.relation {
            // Placement can use only R1 when R2 has no template bases,
            // even if the saved R2 still contains adapter sequence.
            FragmentRelation::SingleEnd => {}
            // An adapter on the observed read can establish a fragment
            // length without shared bases when the other read is empty.
            FragmentRelation::Overlap { .. }
                if self.physical.fragment_length.is_some()
                    && (self.physical.same_physical_observations != 0
                        || self.r1.sequence.is_empty()
                        || mate.sequence.is_empty()) => {}
            FragmentRelation::Separated if self.physical.fragment_length.is_none() => {}
            _ => return None,
        }
        match ReadRole::ALL.map(|role| self.molecule_endpoint(role)) {
            [Some(endpoint), None] | [None, Some(endpoint)] => Some(endpoint),
            _ => None,
        }
    }

    /// Lower bound from disjoint genomic correspondences in a separated,
    /// single-source pair. The unresolved central sequence contributes no bound.
    pub(crate) fn separated_length_lower_bound(
        &self,
        common: &AllBestInvariant,
        confidence: &super::CorrespondenceConfidence<'_>,
    ) -> Option<u64> {
        if self.component_confidence.len() != 1 {
            return None;
        }
        // Common correspondences are ordered by read and raw offset.
        let mut runs = [0..0, 0..0];
        for invariant in &common.raw_reference {
            if invariant.reference_coordinate.is_none()
                || confidence.acceptance(invariant).is_none()
            {
                continue;
            }
            let run = &mut runs[usize::from(invariant.raw.role == ReadRole::R2)];
            let offset = invariant.raw.raw_offset;
            if run.end != offset {
                run.start = offset;
            }
            run.end = offset + 1;
        }
        let [left, right] = runs;
        if left.is_empty() || right.is_empty() {
            return None;
        }
        // A shared base has offsets summing to length - 1. If the shortest
        // possible template puts these disjoint alignments in overlap, every
        // length up to the first non-overlapping one is impossible.
        let observed = left.end.max(right.end);
        Some(if left.start + right.start < observed {
            left.end + right.end
        } else {
            observed
        })
    }

    /// The unclipped 5′ end of a mate in the representative alignment, or
    /// `None` if no base of the mate is aligned. Clipped bases move only the
    /// first aligned base, so copies clipped differently keep the same end.
    fn molecule_endpoint(&self, role: ReadRole) -> Option<MoleculeEndpoint> {
        let segments = &self.representative.as_ref()?.segments;
        let (raw_offset, coordinate, source) = segments
            .iter()
            .enumerate()
            .flat_map(|(source, segment)| {
                let aligned = move |&(atom, coordinate): &(Option<RawAtom>, Option<u64>)| {
                    let raw = atom?.observations().find(|raw| raw.role == role)?;
                    Some((raw.raw_offset, coordinate?, source))
                };
                segment.columns.iter().filter_map(aligned)
            })
            .min()?;
        let RepresentativeSegment {
            contig_id,
            orientation,
            ..
        } = segments[source];
        Some(MoleculeEndpoint {
            role,
            contig_id,
            orientation,
            unclipped_5p: if orientation.reverses(role) {
                coordinate as i64 + 1 + raw_offset as i64
            } else {
                coordinate as i64 - raw_offset as i64
            },
            chemistry: self.component_confidence[source].assignment.chemistry,
        })
    }
}

impl MoleculeKey {
    pub(crate) fn encode(&self) -> Vec<u8> {
        let mut bytes = Vec::with_capacity(1 + 2 * MoleculeEndpoint::BYTES);
        bytes.push(self.endpoints.len() as u8);
        for endpoint in &self.endpoints {
            endpoint.encode(&mut bytes);
        }
        if self.endpoints.len() == 1 {
            // The tag keeps an unknown length apart from every known one.
            bytes.push(u8::from(self.single_end_length.is_some()));
            bytes.extend_from_slice(&self.single_end_length.unwrap_or(0).to_be_bytes());
        }
        bytes
    }
}

impl MoleculeEndpoint {
    const BYTES: usize = 19;

    /// Endpoint comparisons follow complete keys in the downstream sort.
    pub(crate) fn collision_key(self) -> Vec<u8> {
        let mut bytes = Vec::with_capacity(1 + Self::BYTES);
        bytes.push(u8::MAX);
        self.encode(&mut bytes);
        bytes
    }

    fn encode(self, bytes: &mut Vec<u8>) {
        bytes.extend_from_slice(&[self.role as u8, chemistry_byte(self.chemistry)]);
        bytes.extend_from_slice(&self.contig_id.to_be_bytes());
        bytes.push(u8::from(self.orientation == GenomicOrientation::Reverse));
        // Flipping the sign bit makes the byte order the numeric order.
        bytes.extend_from_slice(&(self.unclipped_5p ^ i64::MIN).to_be_bytes());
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
            let record = record(ChemistryComparison::Dna, orientation, true);
            let MoleculeKeyDerivability::Complete(key) =
                record.molecule_key(MoleculeGroupingPolicy::Coordinate)
            else {
                panic!("fixed endpoints unavailable")
            };
            assert_eq!(
                key.endpoints
                    .iter()
                    .map(|end| end.unclipped_5p)
                    .collect::<Vec<_>>(),
                expected
            );
        }
    }

    fn key(record: &FragmentRecord) -> MoleculeKey {
        match record.molecule_key(MoleculeGroupingPolicy::Coordinate) {
            MoleculeKeyDerivability::Complete(key) => key,
            MoleculeKeyDerivability::Unavailable(reason) => panic!("no key: {reason:?}"),
        }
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
            let key = key(&record);
            assert_eq!(key.endpoints[0].unclipped_5p, expected);
            keys.push(key.encode());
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
        let MoleculeKeyDerivability::Complete(key) =
            record.molecule_key(MoleculeGroupingPolicy::Coordinate)
        else {
            panic!("eligible physical endpoints unavailable")
        };
        assert_eq!(
            key.endpoints
                .iter()
                .map(|end| end.unclipped_5p)
                .collect::<Vec<_>>(),
            vec![10, 12]
        );
    }

    #[test]
    fn quality_summary_matches_per_base_lookup_across_raw_intervals() {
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
                    .fold((0, 0), |(n, q), obs| {
                        (n + 1, q + u64::from(obs.quality - 33))
                    });
                assert_eq!(record.mapping_quality_summary(), expected);
            }
        }
    }

    #[test]
    fn mapping_quality_includes_primer_and_its_copy() {
        let mut record = copied_primer_record();
        assert_eq!(record.mapping_quality_summary(), (4, 160));
        // Both raw qualities contribute at the primer-derived physical nucleotide.
        record.r1.quality[1] = b'!';
        record.r2.as_mut().unwrap().quality[0] = b'~';
        assert_eq!(record.mapping_quality_summary(), (4, 173));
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

    #[test]
    fn cached_confidence_keeps_source_membership_and_the_shared_range_exception() {
        use super::super::CorrespondenceAcceptance::{Mapq, SharedRange, TiedSingleSource};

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

        for (tied, expected) in [
            (false, [Some(SharedRange), None, Some(Mapq), Some(Mapq)]),
            (
                true,
                [None, None, Some(TiedSingleSource), Some(TiedSingleSource)],
            ),
        ] {
            record.equal_best_distinct_identity = tied;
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
        // A mate without an aligned base has no end.
        record.r2 = Some(record.r1.clone());
        assert_eq!(
            record.molecule_key(MoleculeGroupingPolicy::Coordinate),
            MoleculeKeyDerivability::Unavailable(KeyUnavailableReason::EndpointUnresolved)
        );
    }
}
