use std::fs;

use super::*;
use crate::fragment_record::{
    AllBestInvariant, BaseEvent, ComponentAssignmentPiece, ComponentConfidence,
    ComponentMapqEvidence, ComponentRawInterval, FragmentRelation, RawInterval, RawObservationKey,
    RawTemplateRead,
};
use crate::fragment_record::{MapqEvidence, SegmentTransitionKind};

const READ_LEN: u64 = 23;

fn paired_atom(offset: u64) -> RawAtom {
    RawAtom {
        first: RawObservationKey {
            role: ReadRole::R1,
            raw_offset: offset,
        },
        second: Some(RawObservationKey {
            role: ReadRole::R2,
            raw_offset: READ_LEN - 1 - offset,
        }),
    }
}

fn component(start: u64, end: u64, reference_range: std::ops::Range<u64>) -> ComponentConfidence {
    ComponentConfidence {
        assignment: ComponentAssignment {
            chemistry: ChemistryComparison::Dna,
            pieces: vec![ComponentAssignmentPiece {
                shared_reference_range: None,
                reference_range,
                raw_intervals: vec![
                    ComponentRawInterval {
                        role: ReadRole::R1,
                        interval: RawInterval { start, end },
                    },
                    ComponentRawInterval {
                        role: ReadRole::R2,
                        interval: RawInterval {
                            start: READ_LEN - end,
                            end: READ_LEN - start,
                        },
                    },
                ],
            }],
        },
        evidence: ComponentMapqEvidence {
            placement: MapqEvidence {
                aligned_atoms: 21,
                seed_supported_atoms: 21,
                ..MapqEvidence::new(12, None)
            },
            preserved_competitors: 0,
            changed_alone_competitors: 0,
            changed_with_others_competitors: 0,
        },
    }
}

#[test]
fn split_bam_clips_unassigned_bases_and_keeps_source_insertions() {
    let tmp = tempfile::tempdir().unwrap();
    let fasta = tmp.path().join("ref.fa");
    fs::write(&fasta, b">left\nAAAAAAAAAAAAAAAAAAAA\n>right\nAAAAAAAAAA\n").unwrap();
    let artifact = tmp.path().join("ref");
    crate::reference::prepare_reference(&fasta, &artifact).unwrap();
    let reference = CanonicalReference::open(&artifact).unwrap();

    let mut sequence = vec![b'A'; READ_LEN as usize];
    sequence[..7].fill(b'C');
    sequence[9] = b'G';
    sequence[12..14].fill(b'T');
    sequence[18] = b'C';
    sequence[22] = b'G';
    let read = |sequence, quality| RawTemplateRead {
        sequence,
        quality: vec![quality; READ_LEN as usize],
        template_intervals: vec![RawInterval {
            start: 0,
            end: READ_LEN,
        }],
    };
    let segment = |contig_id, reference_range, query_start, runs: &[(BaseEvent, u64)]| {
        let mut query = query_start;
        let mut reference_pos = reference_range;
        let columns: Vec<_> = runs
            .iter()
            .flat_map(|&(event, length)| (0..length).map(move |_| event))
            .map(|event| {
                let column = (
                    (event != BaseEvent::Deletion).then(|| paired_atom(query)),
                    (event != BaseEvent::Insertion).then_some(reference_pos),
                );
                query += u64::from(event != BaseEvent::Deletion);
                reference_pos += u64::from(event != BaseEvent::Insertion);
                column
            })
            .collect();
        RepresentativeSegment {
            contig_id,
            orientation: GenomicOrientation::Forward,
            reference_range: reference_range..reference_pos,
            columns,
        }
    };

    use BaseEvent::{Deletion, Exact, Insertion, OtherSubstitution};
    let mut record = FragmentRecord {
        ordinal: 0,
        qname: b"junction".to_vec(),
        r1: read(sequence.clone(), b'I'),
        r2: Some(read(oriented_sequence(&sequence, true).unwrap(), b'J')),
        annotations: Vec::new(),
        physical: Default::default(),
        state: MappingState::Mapped,
        equal_best_distinct_identity: false,
        search_limited: false,
        representative: Some(RepresentativeAlignment {
            relation: FragmentRelation::Overlap {
                r2_start_r1_index: 0,
            },
            objective_score: 12,
            query_only_insertions: Vec::new(),
            segments: vec![
                segment(
                    0,
                    2,
                    0,
                    // Neither mate owns the deletion next to the unassigned
                    // insertion. Both mates span the internal three-base deletion.
                    &[
                        (Insertion, 7),
                        (Deletion, 2),
                        (Exact, 2),
                        (Insertion, 1),
                        (Deletion, 3),
                        (Exact, 2),
                    ],
                ),
                segment(
                    1,
                    1,
                    12,
                    &[
                        (Insertion, 2),
                        (Exact, 4),
                        (OtherSubstitution, 1),
                        (Exact, 3),
                        (Insertion, 1),
                    ],
                ),
            ],
            transitions: vec![SegmentTransitionKind::ObservedSplit],
        }),
        all_best: Some(AllBestInvariant {
            raw_reference: Vec::new(),
            endpoint_boundaries: [None; 2],
        }),
        mapq_evidence: Some(MapqEvidence {
            aligned_atoms: 37,
            seed_supported_atoms: 37,
            ..MapqEvidence::new(1 << 40, Some(0))
        }),
        component_confidence: vec![component(7, 12, 2..11), component(14, 22, 1..9)],
    };
    let right = &mut record.component_confidence[1].evidence.placement;
    (right.aligned_atoms, right.seed_supported_atoms) = (33, 33);
    record.validate().unwrap();

    let standard = project_fragment(&record, &reference).unwrap();
    assert_eq!(standard.len(), 4);
    for (mate, [left, right]) in standard.as_chunks::<2>().0.iter().enumerate() {
        let strand = if mate == 0 { '+' } else { '-' };
        assert_eq!((left.pos, right.pos), (4, 1));
        assert_eq!(cigar_string(&left.cigar), "7S2M1I3D2M11S");
        assert_eq!(cigar_string(&right.cigar), "14S8M1S");
        assert_eq!((left.nm, right.nm), (Some(4), Some(1)));
        assert_eq!(
            (left.md.as_deref(), right.md.as_deref()),
            (Some("2^AAA2"), Some("4A3"))
        );
        assert_ne!(left.flag & Flags::SUPPLEMENTARY.bits(), 0);
        assert_eq!(right.flag & Flags::SUPPLEMENTARY.bits(), 0);
        assert_eq!(
            left.flag & Flags::REVERSE_COMPLEMENTED.bits() != 0,
            mate == 1
        );
        assert_eq!(
            right.flag & Flags::REVERSE_COMPLEMENTED.bits() != 0,
            mate == 1
        );
        assert_eq!(left.seq, sequence);
        assert_eq!(right.seq, sequence);
        assert_eq!(left.sa, Some(format!("right,2,{strand},14S8M1S,33,1;")));
        assert_eq!(
            right.sa,
            Some(format!("left,5,{strand},7S2M1I3D2M11S,21,4;"))
        );
    }

    // Every record has the MAPQ of its own source, and SA that of the other.
    // After a limited search, a source of a tied fragment must cover a read.
    for (tied, limited, covers_read, expected) in [
        (false, false, false, [21, 33]),
        (false, true, false, [21, 33]),
        (true, false, false, [0, 33]),
        (true, true, false, [0, 19]),
        (true, true, true, [0, 33]),
    ] {
        let mut record = record.clone();
        record.equal_best_distinct_identity = tied;
        record.search_limited = limited;
        let [left, right] = &mut record.component_confidence[..] else {
            panic!("two sources")
        };
        left.evidence.placement.equal_best_candidates = 1 + u64::from(tied);
        if covers_read {
            right.assignment.pieces[0].raw_intervals[0].interval = RawInterval {
                start: 0,
                end: READ_LEN,
            };
        }
        for row in project_fragment(&record, &reference).unwrap() {
            let source = usize::try_from(row.ref_id).unwrap();
            assert_eq!(row.mapq, expected[source]);
            let linked = format!(",{},", expected[1 - source]);
            assert!(row.sa.unwrap().contains(&linked));
        }
    }

    // An ambiguous raw base in an aligned column still consumes query and
    // reference. Tagging compares the raw/reference letters, not a score event.
    let mut ambiguous = record.clone();
    ambiguous.r1.sequence[8] = b'N';
    ambiguous.r2.as_mut().unwrap().sequence[READ_LEN as usize - 1 - 8] = b'N';
    let rows = project_fragment(&ambiguous, &reference).unwrap();
    let left = rows
        .iter()
        .filter(|row| row.ref_id == 0)
        .collect::<Vec<_>>();
    assert_eq!(left.len(), 2);
    for row in left {
        assert_eq!(cigar_string(&row.cigar), "7S2M1I3D2M11S");
        assert_eq!(row.nm, Some(5));
        assert_eq!(row.md.as_deref(), Some("1A0^AAA2"));
    }

    // Separate the mates' insertion observations. R1 still has consecutive
    // raw offsets across the deletion, but its immediate left flank is now
    // R2-only. Never skip that atom to assign the deletion to R1.
    let mut interrupted = record;
    let segment = &mut interrupted.representative.as_mut().unwrap().segments[0];
    let insert = segment
        .columns
        .iter()
        .position(|c| c.0 == Some(paired_atom(9)))
        .unwrap();
    let r2 = segment.columns[insert]
        .0
        .as_mut()
        .unwrap()
        .second
        .take()
        .unwrap();
    segment.columns.insert(
        insert + 1,
        (
            Some(RawAtom {
                first: r2,
                second: None,
            }),
            None,
        ),
    );
    interrupted.validate().unwrap();
    let standard = project_fragment(&interrupted, &reference).unwrap();
    let has_left_deletion = |mate: Flags| {
        standard.iter().any(|alignment| {
            alignment.ref_id == 0
                && alignment.flag & mate.bits() != 0
                && alignment.cigar.iter().any(|op| op.code == CigarCode::D)
        })
    };
    assert!(!has_left_deletion(Flags::FIRST_SEGMENT));
    assert!(has_left_deletion(Flags::LAST_SEGMENT));
}
