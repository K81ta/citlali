use citlali::fragment_record::BaseEvent;
use citlali::fragment_record::MapqStatus;
use citlali::fragment_record::*;
use citlali::fragment_record::{GenomicOrientation, MappingState};
use citlali::input::ReadRole;

pub fn policy() -> MappingPolicyProvenance {
    let identity = || PolicyIdentity {
        name: "grouping-fixture".into(),
        parameters: [0; 32],
    };
    MappingPolicyProvenance {
        fragment_interpretation: identity(),
        annotation: identity(),
        search: identity(),
        alignment: identity(),
        decision: identity(),
        base_event_schema: identity(),
        validity_floor: identity(),
        mapq_policy: identity(),
        calibration: None,
    }
}

pub fn record(
    ordinal: u64,
    source: ChemistryComparison,
    raw_prefix: &[u8],
    tie: bool,
) -> FragmentRecord {
    let mut raw_reference = Vec::new();
    let mut boundaries = Vec::new();
    let mut columns = Vec::new();
    for coordinate in 0..12 {
        let raw = RawObservationKey {
            role: ReadRole::R1,
            raw_offset: coordinate + 2,
        };
        let atom = RawAtom {
            first: raw,
            second: None,
        };
        raw_reference.push(RawReferenceInvariant {
            raw,
            contig_id: Some(0),
            reference_coordinate: Some(coordinate),
            orientation: Some(GenomicOrientation::Forward),
            chemistry: Some(source),
            same_physical: SamePhysicalInvariant::Single,
            primer: false,
            technical: false,
        });
        boundaries.push(BoundaryInvariant {
            atom,
            contig_id: Some(0),
            reference_before: Some(coordinate),
            reference_after: Some(coordinate + 1),
            orientation: Some(GenomicOrientation::Forward),
        });
        columns.push((Some(atom), Some(coordinate)));
    }
    let segment = RepresentativeSegment {
        contig_id: 0,
        orientation: GenomicOrientation::Forward,
        reference_range: 0..12,
        columns,
        edit_runs: vec![EditRun {
            event: BaseEvent::Exact,
            length: 12,
        }],
    };
    let mapq_status = MapqStatus::Calibrated(if tie { 0 } else { 60 });
    let mut record = FragmentRecord {
        fragment_id: serde_json::from_value(
            serde_json::json!({"source_id": 1, "source_ordinal": ordinal}),
        )
        .unwrap(),
        global_ordinal: ordinal,
        qname: format!("fragment-{ordinal}").into_bytes(),
        r1: RawTemplateRead {
            sequence: [raw_prefix, b"CGCGCGCGCGCG"].concat(),
            quality: vec![b'I'; 14],
            template_intervals: vec![RawInterval { start: 2, end: 14 }],
        },
        r2: None,
        annotations: Vec::new(),
        physical: Default::default(),
        state: MappingState::Mapped,
        equal_best_distinct_identity: tie,
        search: Default::default(),
        representative: Some(RepresentativeAlignment {
            relation: FragmentRelation::SingleEnd,
            objective_score: 1,
            query_only_insertions: Vec::new(),
            segments: vec![segment],
            transitions: Vec::new(),
        }),
        all_best: Some(AllBestInvariant {
            segment_piece_counts: Some(vec![1]),
            transitions: Some(Vec::new()),
            raw_reference,
            boundaries,
        }),
        mapq_status,
        mapq_evidence: None,
        component_confidence: vec![ComponentConfidence {
            assignment: ComponentAssignment {
                chemistry: source,
                pieces: vec![ComponentAssignmentPiece {
                    shared_reference_range: None,
                    reference_range: 0..12,
                    raw_intervals: vec![ComponentRawInterval {
                        role: ReadRole::R1,
                        interval: RawInterval { start: 2, end: 14 },
                    }],
                }],
            },
            evidence: ComponentMapqEvidence {
                placement: citlali::fragment_record::MapqEvidence::new(1, None),
                preserved_competitors: 0,
                changed_alone_competitors: 0,
                changed_with_others_competitors: 0,
            },
            mapq_status,
        }],
    };
    if ordinal == 1 {
        // A different internal I/D representation has the same physical ends.
        let segment = &mut record.representative.as_mut().unwrap().segments[0];
        segment.columns[5].1 = None;
        segment.columns.insert(6, (None, Some(5)));
        segment.edit_runs = vec![
            EditRun {
                event: BaseEvent::Exact,
                length: 5,
            },
            EditRun {
                event: BaseEvent::Insertion,
                length: 1,
            },
            EditRun {
                event: BaseEvent::Deletion,
                length: 1,
            },
            EditRun {
                event: BaseEvent::Exact,
                length: 6,
            },
        ];
        let common = record.all_best.as_mut().unwrap();
        common.raw_reference[5].reference_coordinate = None;
        common.boundaries[5].reference_after = common.boundaries[5].reference_before;
    }
    record
}
