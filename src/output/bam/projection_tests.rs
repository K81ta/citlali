use std::fs;

use super::*;
use crate::fragment_record::{AlignedColumn, BaseAcceptance, RawTemplateRead};
#[derive(Clone, Copy, PartialEq, Eq)]
enum BaseEvent {
    Exact,
    OtherSubstitution,
    Insertion,
    Deletion,
}

const READ_LEN: u64 = 23;

fn both_mates(offset: u64) -> [Option<u64>; 2] {
    [Some(offset), Some(READ_LEN - 1 - offset)]
}

/// Runs of one operation of a source with both mates, from an offset of R1.
fn source(
    contig_id: u64,
    mapq: u8,
    mut query: u64,
    mut reference: u64,
    runs: &[(BaseEvent, u64)],
) -> AlignedSource {
    let columns: Vec<AlignedColumn> = (runs.iter())
        .flat_map(|&(event, length)| (0..length).map(move |_| event))
        .map(|event| {
            let raw = if event == BaseEvent::Deletion {
                [None; 2]
            } else {
                both_mates(query)
            };
            let column = (raw, (event != BaseEvent::Insertion).then_some(reference));
            query += u64::from(event != BaseEvent::Deletion);
            reference += u64::from(event != BaseEvent::Insertion);
            column
        })
        .collect();
    let mut source = AlignedSource {
        contig_id,
        orientation: GenomicOrientation::Forward,
        chemistry: ChemistryComparison::Dna,
        mapq,
        tied: false,
        state_dependent: false,
        has_shared_coordinates: false,
        acceptance: Some(BaseAcceptance::Unrivaled),
        intervals: Vec::new(),
    };
    source.set_columns(&columns);
    source
}

/// Certainty decides what counts for methylation, not how a read aligns.
#[test]
fn matches_merge_across_certainty_and_mate_boundaries() {
    let interval =
        |certain, length, r1: Option<u32>, r2: Option<u32>, reference_start| AlignedInterval {
            op: AlignedOp::Match { certain },
            length,
            read_start: [r1, r2],
            reference_start,
        };
    let cigars = |source: &AlignedSource, role| -> Vec<String> {
        let tmp = tempfile::tempdir().unwrap();
        let fasta = tmp.path().join("ref.fa");
        fs::write(&fasta, format!(">c\n{}\n", "A".repeat(400))).unwrap();
        let artifact = tmp.path().join("ref");
        crate::reference::prepare_reference(&fasta, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let read = BamRead {
            role,
            sequence: &[b'A'; 150],
            quality: &[b'I'; 150],
        };
        let mut geometry = MateGeometry::default();
        project_source_for_mate(0, source, &reference, read, &mut geometry)
            .unwrap()
            .iter()
            .map(|piece| cigar_string(&piece.cigar))
            .collect()
    };
    let mut source = source(0, 60, 0, 0, &[(BaseEvent::Exact, 1)]);
    for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
        source.orientation = orientation;
        // The mates overlap in 100 columns, and an uncertain part crosses the
        // border of the overlap.
        let [r1, r2]: [[Option<u32>; 4]; 2] = match orientation {
            GenomicOrientation::Forward => [
                [Some(0), Some(50), Some(80), None],
                [None, Some(149), Some(119), Some(49)],
            ],
            GenomicOrientation::Reverse => [
                [None, Some(149), Some(119), Some(49)],
                [Some(0), Some(50), Some(80), None],
            ],
        };
        source.intervals = [(false, 50), (false, 30), (true, 70), (true, 50)]
            .into_iter()
            .enumerate()
            .map(|(i, (certain, length))| {
                interval(certain, length, r1[i], r2[i], 100 + [0, 50, 80, 150][i])
            })
            .collect();
        for role in ReadRole::ALL {
            assert_eq!(cigars(&source, role), ["150M"], "{orientation:?} {role:?}");
        }
        // 80 bases before a boundary and 70 after it.
        source.intervals = vec![
            interval(
                true,
                80,
                Some(if orientation == GenomicOrientation::Forward {
                    0
                } else {
                    149
                }),
                None,
                10,
            ),
            interval(
                false,
                70,
                Some(if orientation == GenomicOrientation::Forward {
                    80
                } else {
                    69
                }),
                None,
                90,
            ),
        ];
        assert_eq!(cigars(&source, ReadRole::R1), ["150M"], "{orientation:?}");
        assert!(cigars(&source, ReadRole::R2).is_empty());
    }
}

#[test]
fn terminal_insertions_contribute_to_the_read_span_in_both_directions() {
    use BaseEvent::{Deletion, Exact, Insertion};
    let tmp = tempfile::tempdir().unwrap();
    let fasta = tmp.path().join("ref.fa");
    let root = tmp.path().join("ref");
    fs::write(&fasta, b">c\nAAAAAAAAAAAA\n").unwrap();
    crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let alignment = source(
        0,
        60,
        3,
        1,
        &[
            (Insertion, 2),
            (Exact, 4),
            (Deletion, 1),
            (Exact, 3),
            (Insertion, 1),
        ],
    );
    for (role, base) in [(ReadRole::R1, b'A'), (ReadRole::R2, b'T')] {
        let read = BamRead {
            role,
            sequence: &[base; READ_LEN as usize],
            quality: &[b'I'; READ_LEN as usize],
        };
        let pieces = project_source_for_mate(
            0,
            &alignment,
            &reference,
            read,
            &mut MateGeometry::default(),
        )
        .unwrap();
        assert_eq!(pieces.len(), 1);
        let piece = &pieces[0];
        assert_eq!(cigar_string(&piece.cigar), "3S2I4M1D3M1I10S");
        assert_eq!((piece.pos, piece.end, piece.nm), (1, 9, 4));
        assert_eq!(piece.md, "4^A3");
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
        template_end: READ_LEN,
    };
    use BaseEvent::{Deletion, Exact, Insertion, OtherSubstitution};
    let record = FragmentRecord {
        ordinal: 0,
        qname: b"junction".to_vec(),
        r1: read(sequence.clone(), b'I'),
        r2: Some(read(
            sequence
                .iter()
                .rev()
                .copied()
                .map(complement_base)
                .collect(),
            b'J',
        )),
        physical: Default::default(),
        equal_best_distinct_identity: false,
        search_limited: false,
        mapq: 60,
        sources: vec![
            source(
                0,
                21,
                7,
                2,
                // Neither mate owns the deletion next to the unassigned bases.
                // Both mates span the internal three-base deletion.
                &[
                    (Deletion, 2),
                    (Exact, 2),
                    (Insertion, 1),
                    (Deletion, 3),
                    (Exact, 2),
                ],
            ),
            source(
                1,
                33,
                14,
                1,
                &[(Exact, 4), (OtherSubstitution, 1), (Exact, 3)],
            ),
        ],
    };
    record.validate().unwrap();

    use noodles_sam::alignment::record::cigar::{op::Kind, Op};
    use noodles_sam::alignment::record_buf::data::field::Value;
    use Kind::{Deletion as D, Insertion as I, Match as M, SoftClip as S};
    let left_cigar =
        [(S, 7), (M, 2), (I, 1), (D, 3), (M, 2), (S, 11)].map(|(kind, len)| Op::new(kind, len));
    let right_cigar = [(S, 14), (M, 8), (S, 1)].map(|(kind, len)| Op::new(kind, len));
    let standard = project_fragment(&record, &reference);
    assert_eq!(standard.len(), 4);
    for (mate, [left, right]) in standard.as_chunks::<2>().0.iter().enumerate() {
        let strand = if mate == 0 { '+' } else { '-' };
        assert_eq!(left.alignment_start().map(usize::from), Some(5));
        assert_eq!(right.alignment_start().map(usize::from), Some(2));
        assert_eq!(left.cigar().as_ref(), left_cigar);
        assert_eq!(right.cigar().as_ref(), right_cigar);
        assert_eq!(left.data().get(b"NM"), Some(&Value::Int32(4)));
        assert_eq!(right.data().get(b"NM"), Some(&Value::Int32(1)));
        assert_eq!(left.data().get(b"MD"), Some(&Value::from("2^AAA2")));
        assert_eq!(right.data().get(b"MD"), Some(&Value::from("4A3")));
        assert!(left.flags().is_supplementary());
        assert!(!right.flags().is_supplementary());
        for (component, row) in [left, right].into_iter().enumerate() {
            assert_eq!(row.reference_sequence_id(), Some(component));
            assert_eq!(row.mapping_quality().unwrap().get(), [21, 33][component]);
            assert_eq!(row.flags().is_reverse_complemented(), mate == 1);
            assert_eq!(row.sequence().as_ref(), sequence);
            assert_eq!(
                row.data().get(b"ZK"),
                Some(&Value::from(format!("component={component}")))
            );
        }
        assert_eq!(
            left.data().get(b"SA"),
            Some(&Value::from(format!("right,2,{strand},14S8M1S,33,1;")))
        );
        assert_eq!(
            right.data().get(b"SA"),
            Some(&Value::from(format!("left,5,{strand},7S2M1I3D2M11S,21,4;")))
        );
    }

    // An ambiguous raw base in an aligned column still consumes query and
    // reference. Tagging compares the raw/reference letters, not a score event.
    let mut ambiguous = record.clone();
    ambiguous.r1.sequence[8] = b'N';
    ambiguous.r2.as_mut().unwrap().sequence[READ_LEN as usize - 1 - 8] = b'N';
    let rows = project_fragment(&ambiguous, &reference);
    let left = rows
        .iter()
        .filter(|row| row.reference_sequence_id() == Some(0))
        .collect::<Vec<_>>();
    assert_eq!(left.len(), 2);
    for row in left {
        assert_eq!(row.cigar().as_ref(), left_cigar);
        assert_eq!(row.data().get(b"NM"), Some(&Value::Int32(5)));
        assert_eq!(row.data().get(b"MD"), Some(&Value::from("1A0^AAA2")));
    }

    // Separate the mates' insertion observations. R1 still has consecutive
    // raw offsets across the deletion, but its immediate left flank is now
    // R2-only. Never skip that atom to assign the deletion to R1.
    let mut interrupted = record;
    let mut columns = interrupted.sources[0].columns();
    let insert = (columns.iter())
        .position(|column| column.0 == both_mates(9))
        .unwrap();
    let r2 = columns[insert].0[1].take();
    columns.insert(insert + 1, ([None, r2], None));
    interrupted.sources[0].set_columns(&columns);
    interrupted.validate().unwrap();
    let standard = project_fragment(&interrupted, &reference);
    let has_left_deletion = |mate: Flags| {
        standard.iter().any(|alignment| {
            alignment.reference_sequence_id() == Some(0)
                && alignment.flags().contains(mate)
                && alignment.cigar().as_ref().iter().any(|op| op.kind() == D)
        })
    };
    assert!(!has_left_deletion(Flags::FIRST_SEGMENT));
    assert!(has_left_deletion(Flags::LAST_SEGMENT));
}
