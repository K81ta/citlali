//! Physical-template endpoints and ordered sources for duplicate grouping.

use serde::{Deserialize, Serialize};

use super::{
    AllBestInvariant, ChemistryComparison, ComponentAssignmentPiece, FragmentRecord,
    FragmentRelation, GenomicOrientation, MappingState, RawObservationKey, RawTemplateRead,
    SamePhysicalInvariant,
};
use crate::input::ReadRole;

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MoleculeGroupingPolicy {
    #[default]
    Coordinate,
    None,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MoleculeKey {
    pub endpoints: Vec<MoleculeEndpoint>,
    pub source: ChemistryComparison,
    // Ordered sources and their transitions are needed only for chimeras.
    origins: Vec<MoleculeOrigin>,
    junctions: Vec<MoleculeJunction>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct JunctionCut {
    pub low: u64,
    pub high: u64,
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct MoleculeOrigin {
    contig_id: u64,
    orientation: GenomicOrientation,
    chemistry: ChemistryComparison,
}

#[derive(Debug, Clone, PartialEq, Eq)]
enum MoleculeJunction {
    Observed {
        from_r2_end: bool,
        diagonals: [i128; 2],
        cut: JunctionCut,
    },
    Unobserved {
        reference_edges: [u64; 2],
    },
}

impl MoleculeJunction {
    fn between(
        left: &ComponentAssignmentPiece,
        right: &ComponentAssignmentPiece,
        orientations: [GenomicOrientation; 2],
        length: Option<u64>,
    ) -> Self {
        let [before, after] = orientations;
        let left_edge = match before {
            GenomicOrientation::Forward => left.reference_range.end,
            GenomicOrientation::Reverse => left.reference_range.start,
        };
        let right_edge = match after {
            GenomicOrientation::Forward => right.reference_range.start,
            GenomicOrientation::Reverse => right.reference_range.end,
        };
        // Assignment pieces have aligned endpoints. Compare the diagonal
        // at the junction, independently of edits elsewhere in either arm.
        let diagonal = |edge: u64, cut: u64, orientation| match orientation {
            GenomicOrientation::Forward => i128::from(edge) - i128::from(cut),
            GenomicOrientation::Reverse => i128::from(edge) + i128::from(cut),
        };
        for role in [ReadRole::R1, ReadRole::R2] {
            let interval = |piece: &ComponentAssignmentPiece| {
                piece
                    .raw_intervals
                    .iter()
                    .find(|r| r.role == role)
                    .map(|r| r.interval)
            };
            let Some((a, b)) = interval(left).zip(interval(right)) else {
                continue;
            };
            // Use fragment coordinates when the length is measured.
            // Otherwise keep R2 relative to its own end in physical order.
            let (low, high) = match role {
                ReadRole::R1 => (a.end, b.start),
                ReadRole::R2 => {
                    let end = length.unwrap_or(u64::MAX);
                    (end - a.start, end - b.end)
                }
            };
            return Self::Observed {
                from_r2_end: role == ReadRole::R2 && length.is_none(),
                diagonals: [
                    diagonal(left_edge, low, before),
                    diagonal(right_edge, high, after),
                ],
                cut: JunctionCut { low, high },
            };
        }
        Self::Unobserved {
            reference_edges: [left_edge, right_edge],
        }
    }
}

impl JunctionCut {
    pub(crate) fn intersection(self, other: Self) -> Self {
        Self {
            low: self.low.max(other.low),
            high: self.high.min(other.high),
        }
    }

    pub(crate) fn is_empty(self) -> bool {
        self.low > self.high
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MoleculeEndpoint {
    pub role: ReadRole,
    pub contig_id: u64,
    pub orientation: GenomicOrientation,
    pub base_between: u64,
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
        if self.equal_best_distinct_identity {
            return Unavailable(Reason::EqualBest);
        }
        if policy == MoleculeGroupingPolicy::None {
            return Unavailable(Reason::AssayNotEnabled);
        }
        let placement = self
            .representative
            .as_ref()
            .expect("mapped record has a placement");
        let chimeric = placement.segments.len() > 1;
        // Endpoint identity is determined by all-optimal facts, not a selected edit path.
        let common = self
            .all_best
            .as_ref()
            .expect("mapped record has all-best evidence");
        let mut endpoints = Vec::with_capacity(if self.r2.is_some() { 2 } else { 1 });
        let mut source = None;
        for role in ReadRole::ALL {
            if self.raw_read(role).is_none() {
                continue;
            }
            let endpoint =
                match self.molecule_endpoint(common, role, source.filter(|_| !chimeric), None) {
                    Ok(endpoint) => endpoint,
                    Err(reason) => return Unavailable(reason),
                };
            source.get_or_insert(endpoint.chemistry);
            endpoints.push(endpoint);
        }
        let source = source.expect("mapped fragment has R1 endpoint");
        if !chimeric && !Self::has_single_molecule_source(common, source) {
            return Unavailable(Reason::SourceUnresolved);
        }
        let mut origins = Vec::new();
        let mut junctions = Vec::new();
        if chimeric {
            for (segments, components) in placement
                .segments
                .windows(2)
                .zip(self.component_confidence.windows(2))
            {
                junctions.push(MoleculeJunction::between(
                    components[0].assignment.pieces.last().unwrap(),
                    &components[1].assignment.pieces[0],
                    [segments[0].orientation, segments[1].orientation],
                    self.physical.fragment_length,
                ));
            }
            for (segment, component) in placement.segments.iter().zip(&self.component_confidence) {
                origins.push(MoleculeOrigin {
                    contig_id: segment.contig_id,
                    orientation: segment.orientation,
                    chemistry: component.assignment.chemistry,
                });
            }
        }
        Complete(MoleculeKey {
            endpoints,
            source,
            origins,
            junctions,
        })
    }

    /// An unresolved fragment may still have exactly one identifiable end.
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
        let common = self
            .all_best
            .as_ref()
            .expect("mapped record has all-best evidence");
        let confidence = self
            .equal_best_distinct_identity
            .then(|| self.correspondence_confidence());
        let first = self.molecule_endpoint(common, ReadRole::R1, None, confidence.as_ref());
        let second = self.molecule_endpoint(common, ReadRole::R2, None, confidence.as_ref());
        match (first, second) {
            (Ok(endpoint), Err(KeyUnavailableReason::EndpointUnresolved))
            | (Err(KeyUnavailableReason::EndpointUnresolved), Ok(endpoint))
                if placement.segments.len() > 1
                    || Self::has_single_molecule_source(common, endpoint.chemistry) =>
            {
                Some(endpoint)
            }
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

    fn molecule_endpoint(
        &self,
        common: &AllBestInvariant,
        role: ReadRole,
        source: Option<ChemistryComparison>,
        confidence: Option<&super::CorrespondenceConfidence<'_>>,
    ) -> Result<MoleculeEndpoint, KeyUnavailableReason> {
        use KeyUnavailableReason::{EndpointUnresolved, SourceUnresolved};
        // Physical Template slots retain masked raw observations. Only an
        // eligible nucleotide can define the genomic Template endpoint.
        let target = self.molecule_observation(role).ok_or(EndpointUnresolved)?;
        let raw = common
            .raw_reference
            .iter()
            .find(|raw| raw.raw == target)
            .ok_or(EndpointUnresolved)?;
        if confidence.is_some_and(|confidence| confidence.acceptance(raw).is_none()) {
            return Err(EndpointUnresolved);
        }
        let orientation = raw.orientation.ok_or(EndpointUnresolved)?;
        let chemistry = raw.chemistry.ok_or(SourceUnresolved)?;
        if source.is_some_and(|source| source != chemistry) {
            return Err(SourceUnresolved);
        }
        if raw.same_physical == SamePhysicalInvariant::Unresolved {
            return Err(EndpointUnresolved);
        }
        Ok(MoleculeEndpoint {
            role,
            contig_id: raw.contig_id.ok_or(EndpointUnresolved)?,
            orientation,
            base_between: common.endpoint_boundaries[role.index()].ok_or(EndpointUnresolved)?,
            chemistry,
        })
    }

    fn has_single_molecule_source(
        common: &AllBestInvariant,
        chemistry: ChemistryComparison,
    ) -> bool {
        // Internal symbolic insertions have no source and do not redefine it.
        common
            .raw_reference
            .iter()
            .all(|raw| raw.chemistry.is_none_or(|source| source == chemistry))
    }
}

impl MoleculeKey {
    /// Encodes the source correspondence and returns the observed cut ranges.
    pub(crate) fn encode_for_grouping(&self) -> (Vec<u8>, Vec<JunctionCut>) {
        let mut bytes = vec![chemistry_byte(self.source), self.endpoints.len() as u8];
        for endpoint in &self.endpoints {
            endpoint.encode_position(&mut bytes);
        }
        if !self.origins.is_empty() {
            bytes.extend_from_slice(&(self.origins.len() as u64).to_be_bytes());
        }
        for origin in &self.origins {
            bytes.extend_from_slice(&origin.contig_id.to_be_bytes());
            bytes.push(u8::from(origin.orientation == GenomicOrientation::Reverse));
            bytes.push(chemistry_byte(origin.chemistry));
        }
        let mut cuts = Vec::new();
        for junction in &self.junctions {
            match junction {
                MoleculeJunction::Observed {
                    from_r2_end,
                    diagonals,
                    cut,
                } => {
                    bytes.push(1 + u8::from(*from_r2_end));
                    for diagonal in diagonals {
                        bytes.extend_from_slice(&diagonal.to_be_bytes());
                    }
                    cuts.push(*cut);
                }
                MoleculeJunction::Unobserved { reference_edges } => {
                    bytes.push(0);
                    for edge in reference_edges {
                        bytes.extend_from_slice(&edge.to_be_bytes());
                    }
                }
            }
        }
        (bytes, cuts)
    }
}

impl MoleculeEndpoint {
    /// Endpoint comparisons follow complete keys in the downstream sort.
    pub(crate) fn collision_key(self) -> Vec<u8> {
        let mut bytes = Vec::with_capacity(20);
        bytes.extend_from_slice(&[u8::MAX, chemistry_byte(self.chemistry)]);
        self.encode_position(&mut bytes);
        bytes
    }

    fn encode_position(self, bytes: &mut Vec<u8>) {
        bytes.push(self.role as u8);
        bytes.extend_from_slice(&self.contig_id.to_be_bytes());
        bytes.push(u8::from(self.orientation == GenomicOrientation::Reverse));
        bytes.extend_from_slice(&self.base_between.to_be_bytes());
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
        RepresentativeSegment, SegmentTransitionKind,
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
                methylation_withheld: false,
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
                    .map(|end| end.base_between)
                    .collect::<Vec<_>>(),
                expected
            );
        }
    }

    #[test]
    fn template_five_prime_edges_exclude_masked_physical_slots() {
        let mut record = record(ChemistryComparison::C2T, GenomicOrientation::Forward, true);
        record.annotations = vec![super::super::ObservationAnnotation {
            role: ReadRole::R2,
            raw_start: 0,
            raw_end: 1,
        }];
        for raw in &mut record.all_best.as_mut().unwrap().raw_reference {
            if raw.raw.raw_offset == 0 {
                raw.technical = raw.raw.role == ReadRole::R2;
            }
        }
        record.all_best.as_mut().unwrap().endpoint_boundaries[1] = Some(22);
        record.validate().unwrap();
        let MoleculeKeyDerivability::Complete(key) =
            record.molecule_key(MoleculeGroupingPolicy::Coordinate)
        else {
            panic!("eligible endpoints unavailable")
        };
        assert_eq!(
            key.endpoints
                .iter()
                .map(|endpoint| endpoint.base_between)
                .collect::<Vec<_>>(),
            vec![10, 22]
        );
        record.annotations[0].raw_end = 2;
        assert_eq!(
            record.molecule_key(MoleculeGroupingPolicy::Coordinate),
            MoleculeKeyDerivability::Unavailable(KeyUnavailableReason::EndpointUnresolved)
        );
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
                .map(|end| end.base_between)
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
        assert_eq!(
            original.molecule_key(MoleculeGroupingPolicy::Coordinate),
            changed.molecule_key(MoleculeGroupingPolicy::Coordinate)
        );
        let opposite = record(ChemistryComparison::G2A, GenomicOrientation::Forward, true);
        assert_ne!(
            original.molecule_key(MoleculeGroupingPolicy::Coordinate),
            opposite.molecule_key(MoleculeGroupingPolicy::Coordinate)
        );
        // Source does not become optional when an internal base correspondence
        // is unresolved across optimal paths.
        changed.all_best.as_mut().unwrap().raw_reference[1].chemistry =
            Some(ChemistryComparison::G2A);
        assert_eq!(
            changed.molecule_key(MoleculeGroupingPolicy::Coordinate),
            MoleculeKeyDerivability::Unavailable(KeyUnavailableReason::SourceUnresolved)
        );
    }

    #[test]
    fn chimeric_identity_keeps_ordered_origins_beyond_the_outer_endpoints() {
        let mut record = record(ChemistryComparison::C2T, GenomicOrientation::Forward, true);
        let placement = record.representative.as_mut().unwrap();
        let mut columns = std::mem::take(&mut placement.segments[0].columns);
        columns.swap(2, 3); // R2 runs toward the fragment's interior.
        let confidence = record.component_confidence.pop().unwrap();
        placement.segments = columns
            .into_iter()
            .enumerate()
            .map(|(i, column)| {
                let coordinate = column.1.unwrap();
                let raw = column.0.unwrap().first;
                let mut component = confidence.clone();
                let contig_id = if i == 2 { 8 } else { 7 };
                if i == 2 {
                    component.assignment.chemistry = ChemistryComparison::G2A;
                }
                component.assignment.pieces = vec![ComponentAssignmentPiece {
                    shared_reference_range: None,
                    reference_range: coordinate..coordinate + 1,
                    raw_intervals: vec![ComponentRawInterval {
                        role: raw.role,
                        interval: RawInterval {
                            start: raw.raw_offset,
                            end: raw.raw_offset + 1,
                        },
                    }],
                }];
                record.component_confidence.push(component);
                RepresentativeSegment {
                    contig_id,
                    orientation: GenomicOrientation::Forward,
                    reference_range: coordinate..coordinate + 1,
                    columns: vec![column],
                }
            })
            .collect();
        placement.transitions = vec![SegmentTransitionKind::ObservedSplit; 3];
        let mixed = record
            .all_best
            .as_mut()
            .unwrap()
            .raw_reference
            .iter_mut()
            .find(|value| value.raw.role == ReadRole::R2 && value.raw.raw_offset == 1)
            .unwrap();
        mixed.chemistry = Some(ChemistryComparison::G2A);
        record.validate().unwrap();
        let MoleculeKeyDerivability::Complete(original) =
            record.molecule_key(MoleculeGroupingPolicy::Coordinate)
        else {
            panic!("placed chimeric endpoints unavailable");
        };
        let mut swapped = record.clone();
        swapped.representative.as_mut().unwrap().segments.swap(1, 2);
        swapped.component_confidence.swap(1, 2);
        swapped.validate().unwrap();
        let MoleculeKeyDerivability::Complete(swapped) =
            swapped.molecule_key(MoleculeGroupingPolicy::Coordinate)
        else {
            panic!("placed chimeric endpoints unavailable");
        };
        assert_eq!(original.endpoints, swapped.endpoints);
        assert_ne!(
            original.encode_for_grouping().0,
            swapped.encode_for_grouping().0
        );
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
        right.methylation_withheld = true;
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
            assert_eq!(
                std::array::from_fn(|i| confidence.methylation_acceptance(&raw[i])),
                [expected[0], expected[1], None, None],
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
        assert_eq!(
            record.molecule_key(MoleculeGroupingPolicy::Coordinate),
            MoleculeKeyDerivability::Unavailable(KeyUnavailableReason::EqualBest)
        );
        record.equal_best_distinct_identity = false;
        record.all_best.as_mut().unwrap().endpoint_boundaries[0] = None;
        assert_eq!(
            record.molecule_key(MoleculeGroupingPolicy::Coordinate),
            MoleculeKeyDerivability::Unavailable(KeyUnavailableReason::EndpointUnresolved)
        );
        record.all_best.as_mut().unwrap().endpoint_boundaries[0] = Some(10);
        record.all_best.as_mut().unwrap().raw_reference[0].orientation = None;
        assert_eq!(
            record.molecule_key(MoleculeGroupingPolicy::Coordinate),
            MoleculeKeyDerivability::Unavailable(KeyUnavailableReason::EndpointUnresolved)
        );
    }
}
