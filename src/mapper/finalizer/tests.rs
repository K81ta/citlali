use super::*;
use crate::fragment::{adapters::MateAdapter, FragmentInterpretation, FragmentInterpreter};
use crate::fragment_record::{
    AnalysisMode, MappingState, MoleculeGroupingPolicy, MoleculeKey, MoleculeKeyDerivability,
};
use crate::input::{FastqInput, InputReader, ReadRole};
use crate::mapper::evidence::RawObservationId;
use crate::mapper::mapq::{ComponentAssignment, ComponentAssignmentPiece};
use crate::mapper::placement::{Mapper, SegmentPlacement};
use crate::reference::prepare_reference;
use crate::search::SearchIndex;

fn policy() -> WholeFragmentScorePolicy {
    WholeFragmentScorePolicy {
        substitution_cost: 4 * (1_u64 << 32),
        gap_open_cost: 5 * (1_u64 << 32),
        gap_extend_cost: 1_u64 << 32,
        segment_open_cost: 100 * (1_u64 << 32),
    }
}

fn fastq(name: &[u8], sequence: &[u8]) -> Vec<u8> {
    fastq_with_quality(name, sequence, &vec![b'I'; sequence.len()])
}

fn fastq_with_quality(name: &[u8], sequence: &[u8], quality: &[u8]) -> Vec<u8> {
    let mut bytes = Vec::new();
    bytes.extend_from_slice(b"@");
    bytes.extend_from_slice(name);
    bytes.extend_from_slice(b"\n");
    bytes.extend_from_slice(sequence);
    bytes.extend_from_slice(b"\n+\n");
    bytes.extend_from_slice(quality);
    bytes.extend_from_slice(b"\n");
    bytes
}

fn fixture(
    reference_sequence: &[u8],
    r1_sequence: &[u8],
    r2_sequence: Option<&[u8]>,
) -> (
    tempfile::TempDir,
    CanonicalReference,
    crate::input::InputBatch,
) {
    let quality = vec![b'I'; r1_sequence.len()];
    fixture_with_quality(reference_sequence, r1_sequence, &quality, r2_sequence)
}

fn fixture_with_quality(
    reference_sequence: &[u8],
    r1_sequence: &[u8],
    r1_quality: &[u8],
    r2_sequence: Option<&[u8]>,
) -> (
    tempfile::TempDir,
    CanonicalReference,
    crate::input::InputBatch,
) {
    let temp = tempfile::tempdir().unwrap();
    let fasta = temp.path().join("tiny.fa");
    let artifact = temp.path().join("tiny.ref");
    let r1 = temp.path().join("r1.fq");
    std::fs::write(
        &fasta,
        [b">tiny\n".as_slice(), reference_sequence, b"\n".as_slice()].concat(),
    )
    .unwrap();
    std::fs::write(&r1, fastq_with_quality(b"frag/1", r1_sequence, r1_quality)).unwrap();
    let source = if let Some(r2_sequence) = r2_sequence {
        let r2 = temp.path().join("r2.fq");
        std::fs::write(&r2, fastq(b"frag/2", r2_sequence)).unwrap();
        FastqInput::paired(r1, r2)
    } else {
        FastqInput::single(r1)
    };
    prepare_reference(&fasta, &artifact).unwrap();
    let reference = CanonicalReference::open(&artifact).unwrap();
    let mut reader = InputReader::new(vec![source], 4096).unwrap();
    let batch = reader.next_batch().unwrap().unwrap();
    (temp, reference, batch)
}

fn interpretation(batch: &crate::input::InputBatch) -> FragmentInterpretation {
    FragmentInterpreter::new([MateAdapter::None; 2])
        .interpret(batch.fragment(0).unwrap())
        .unwrap()
}

#[test]
fn a_mate_made_of_adapter_does_not_shorten_its_partner() {
    let adapter = b"AGATCGGA";
    let (_, _, batch) = fixture(b"CCGGTTAA", adapter, Some(b"CCGGTTAA"));
    let raw = batch.fragment(0).unwrap();
    let input = FragmentInterpreter::new([MateAdapter::Sequence(adapter), MateAdapter::None])
        .interpret(raw)
        .unwrap();
    let evidence = FragmentEvidenceView::new(raw, &input);
    let record = build_record_shell(evidence);
    let facts = record.physical;
    assert_eq!(facts.resolution, PhysicalResolution::AdapterSupported);
    assert_eq!(facts.fragment_length, None);
    assert_eq!(record.r1.template_end, 0);
    assert_eq!(record.r2.unwrap().template_end, 8);
}

#[test]
fn reference_and_input_ends_produce_the_same_suffix_but_keep_their_source() {
    let adapter = b"AGATCGGA";
    let (_, _, batch) = fixture(b"CCGGTTAA", b"TTAAAGATCGGA", Some(b"TTAA"));
    let raw = batch.fragment(0).unwrap();
    for (profile, expected) in [
        (
            [MateAdapter::Sequence(adapter), MateAdapter::None],
            PhysicalResolution::AdapterSupported,
        ),
        (
            [MateAdapter::None; 2],
            PhysicalResolution::ReferenceSupported,
        ),
    ] {
        let input = FragmentInterpreter::new(profile).interpret(raw).unwrap();
        let evidence = FragmentEvidenceView::new(raw, &input);
        let chosen = evidence.resolved_interpretation(4);
        let selected = FragmentEvidenceView::new(raw, &chosen);
        let record = build_record_shell(selected);
        assert_eq!(record.physical.resolution, expected);
        assert_eq!(record.physical.fragment_length, Some(4));
        assert_eq!(record.r1.template_end, 4);
        assert_eq!(record.r2.unwrap().template_end, 4);
    }
}

fn complete_result(candidate: Placement) -> MappingResult {
    let component_confidence = candidate
        .segments
        .iter()
        .map(|segment| ComponentConfidence {
            assignment: ComponentAssignment {
                chemistry: chemistry_comparison(segment.comparison),
                pieces: segment
                    .pieces
                    .iter()
                    .filter_map(|piece| {
                        piece.span.map(|span| ComponentAssignmentPiece {
                            shared_reference_range: None,
                            reference_range: span.start..span.end,
                            raw_intervals: ReadRole::ALL.map(|role| {
                                let raw: Vec<_> = (piece.assigned_atoms.iter())
                                    .flat_map(|atom| atom.observations())
                                    .filter(|raw| raw.mate() == role)
                                    .map(|raw| raw.raw_offset())
                                    .collect();
                                raw.iter()
                                    .min()
                                    .zip(raw.iter().max())
                                    .map(|(a, b)| *a..b + 1)
                            }),
                        })
                    })
                    .collect(),
            },
            evidence: MapqEvidence::new(candidate.score, None, 60),
        })
        .collect();
    MappingResult {
        mapq_evidence: Some(MapqEvidence::new(candidate.score, None, 60)),
        component_confidence,
        paths: SelectedPaths::default(),
        state_dependent: vec![false; candidate.segments.len()],
        state_shared: Vec::new(),
        best: Some(candidate),
        equal_best_distinct_identity: false,
        search_limited: false,
        _memory: None,
    }
}

fn matched_piece_score(
    evidence: FragmentEvidenceView<'_, '_>,
    atoms: &[EvidenceAtom],
    aligned_ref_bases: &[u8],
    deletions: usize,
    comparison: ComparisonPolicy,
    orientation: GenomicOrientation,
) -> i64 {
    assert_eq!(atoms.len(), aligned_ref_bases.len());
    let policy = policy();
    let ordered: Vec<_> = match orientation {
        GenomicOrientation::Forward => atoms.to_vec(),
        GenomicOrientation::Reverse => atoms.iter().rev().copied().collect(),
    };
    let mut observations = Vec::new();
    let base_sum: i64 = ordered
        .into_iter()
        .zip(aligned_ref_bases)
        .map(|(atom, &base)| {
            let likelihoods = atom_likelihoods(evidence, atom, orientation, &mut observations);
            let likelihoods = genomic_likelihoods(likelihoods, comparison);
            prepare_reference_base(base).score(likelihoods, comparison, policy.substitution_cost)
        })
        .sum();
    base_sum - policy.gap_cost(deletions)
}

#[test]
fn gapped_overlap_is_certain_at_both_shared_outer_atoms_even_at_a_primer() {
    for (r1, r2, orientation, expected) in [
        (
            b"ACG",
            b"CGT",
            GenomicOrientation::Forward,
            [Some(0), Some(3)],
        ),
        (
            b"CGT",
            b"ACG",
            GenomicOrientation::Reverse,
            [Some(3), Some(0)],
        ),
    ] {
        let (_temp, reference, batch) = fixture(b"ACCG", r1, Some(r2));
        let raw = batch.fragment(0).unwrap();
        let interpreted = FragmentInterpreter::new([MateAdapter::None; 2])
            .with_primer_lengths([1, 0])
            .interpret(raw)
            .unwrap();
        let evidence = FragmentEvidenceView::new(raw, &interpreted);
        let resolved = evidence.resolved_interpretation(3);
        let resolved = FragmentEvidenceView::new(raw, &resolved);
        let atoms: Box<_> = (0..3)
            .map(|q| {
                let [Some(a), Some(b)] = crate::fragment::observation_offsets(q, 3, [3; 2]) else {
                    panic!("both mates cover the whole template")
                };
                EvidenceAtom::pair(
                    RawObservationId::new(ReadRole::R1, a),
                    RawObservationId::new(ReadRole::R2, b),
                )
            })
            .collect();
        let comparison = ComparisonPolicy::Meth(MethConversion::C2T);
        let score = matched_piece_score(resolved, &atoms, b"ACG", 1, comparison, orientation);
        let result = complete_result(Placement {
            score,
            physical_overlap_length: Some(3),
            relation: FragmentRelation::Overlap {
                r2_start_r1_index: 0,
            },
            segments: vec![SegmentPlacement {
                comparison,
                pieces: vec![PiecePlacement {
                    span: Some(CanonicalSpan {
                        contig: reference.contigs()[0].internal_id,
                        start: 0,
                        end: 4,
                        orientation,
                    }),
                    score,
                    assigned_atoms: atoms,
                }],
            }],
        });
        let record = finalize_fragment(
            evidence,
            result,
            &reference,
            policy(),
            &mut FinalizerScratch::new(),
        )
        .unwrap()
        .into_record();
        // Each mate starts at an outer atom, which the other one ends with.
        for (role, first, last) in [
            (ReadRole::R1, expected[0], expected[1]),
            (ReadRole::R2, expected[1], expected[0]),
        ] {
            assert_eq!(record.certain_coordinate(role, 0), first);
            assert_eq!(record.certain_coordinate(role, 1), None);
            assert_eq!(record.certain_coordinate(role, 2), last);
        }
        for (raw, _) in record.sources[0].columns() {
            assert_eq!(raw[0].map(|raw| 2 - raw), raw[1]);
        }
    }
}
#[test]
fn internal_deletion_tie_keeps_one_placement_and_marks_only_variable_atom_unresolved() {
    let (_temp, reference, batch) = fixture(b"ACCG", b"ACG", None);
    let interpretation = interpretation(&batch);
    let evidence = FragmentEvidenceView::new(batch.fragment(0).unwrap(), &interpretation);
    let atoms = (0..3)
        .map(|offset| EvidenceAtom::single(RawObservationId::new(ReadRole::R1, offset)))
        .collect::<Vec<_>>();
    let score = matched_piece_score(
        evidence,
        &atoms,
        b"ACG",
        1,
        ComparisonPolicy::Meth(MethConversion::C2T),
        GenomicOrientation::Forward,
    );
    let candidate = Placement {
        physical_overlap_length: None,
        score,
        relation: FragmentRelation::SingleEnd,
        segments: vec![SegmentPlacement {
            comparison: ComparisonPolicy::Meth(MethConversion::C2T),
            pieces: vec![PiecePlacement {
                span: Some(CanonicalSpan {
                    contig: reference.contigs()[0].internal_id,
                    start: 0,
                    end: 4,
                    orientation: GenomicOrientation::Forward,
                }),
                score,
                assigned_atoms: atoms.into(),
            }],
        }],
    };
    let result = complete_result(candidate);
    let captured = finalize_fragment(
        evidence,
        result,
        &reference,
        policy(),
        &mut FinalizerScratch::new(),
    )
    .unwrap();
    let evidence = captured.evidence();
    assert_eq!(evidence.sources.len(), 1);
    assert_eq!(evidence.sources[0].evidence.aligned_atoms, 3);
    let record = captured.into_record();
    let [source] = &record.sources[..] else {
        panic!("one source")
    };
    assert_eq!(source.reference_range(), 0..4);
    let deleted = |(raw, _): &&_| *raw == [None; 2];
    assert_eq!(source.columns().iter().filter(deleted).count(), 1);
    // The two equally optimal deletion positions remain one canonical source
    // assignment; only the internal cytosine correspondence is unresolved.
    assert_eq!(certain_coordinates(&record), [Some(0), None, Some(3)]);
    assert!(!record.equal_best_distinct_identity);
}

#[test]
fn exact_repeat_becomes_ambiguous_without_detail_changing_identity() {
    let (temp, reference, batch) = fixture(b"ACACACACACAC", b"ACACACAC", None);
    let artifact = temp.path().join("tiny.ref");
    let index = SearchIndex::open(&artifact, crate::search::SearchSpace::Dna, &reference).unwrap();
    let interpretation = interpretation(&batch);
    let evidence = FragmentEvidenceView::new(batch.fragment(0).unwrap(), &interpretation);
    let memory = MemoryBudget::new(128 << 20).unwrap();
    let hints = crate::mapper::placement::discover_candidate_windows(
        evidence,
        &reference,
        std::slice::from_ref(&index),
        AnalysisMode::Dna,
        &memory,
        0,
    )
    .unwrap();
    let mut proof = Mapper::new(hints, evidence, &reference, policy(), 0, &memory, 0).unwrap();
    let result = proof.map().unwrap();
    assert!(result.equal_best_distinct_identity);
    let captured = finalize_fragment(
        evidence,
        result,
        &reference,
        policy(),
        &mut FinalizerScratch::new(),
    )
    .unwrap();
    let record = captured.into_record();
    assert_eq!(record.state(), MappingState::Mapped);
    assert!(record.equal_best_distinct_identity);
    assert_eq!(record.mapq, 0);
}

#[test]
fn separated_pe_keeps_observed_pieces_separate() {
    let (temp, reference, batch) = fixture(b"AACCGGTTAATTCCGGTTAA", b"AACCGGTT", Some(b"TTAACCGG"));
    let artifact = temp.path().join("tiny.ref");
    let index = SearchIndex::open(&artifact, crate::search::SearchSpace::Dna, &reference).unwrap();
    let interpretation = interpretation(&batch);
    let evidence = FragmentEvidenceView::new(batch.fragment(0).unwrap(), &interpretation);
    let memory = MemoryBudget::new(128 << 20).unwrap();
    let hints = crate::mapper::placement::discover_candidate_windows(
        evidence,
        &reference,
        std::slice::from_ref(&index),
        AnalysisMode::Dna,
        &memory,
        0,
    )
    .unwrap();
    let mut proof = Mapper::new(hints, evidence, &reference, policy(), 0, &memory, 0).unwrap();
    let result = proof.map().unwrap();
    assert!(result.best.iter().any(|candidate| {
        candidate.relation == FragmentRelation::Separated
            && candidate.segments.len() == 1
            && candidate.segments[0].pieces.len() == 2
    }));
    assert_eq!(result.component_confidence.len(), 1);
    assert_eq!(result.component_confidence[0].assignment.pieces.len(), 2);
    assert_eq!(
        result.component_confidence[0].assignment.pieces[0].reference_range,
        0..8
    );
    assert_eq!(
        result.component_confidence[0].assignment.pieces[1].reference_range,
        12..20
    );
    let captured = finalize_fragment(
        evidence,
        result,
        &reference,
        policy(),
        &mut FinalizerScratch::new(),
    )
    .unwrap();
    let record = captured.into_record();
    let source = &record.sources[0];
    assert_eq!(source.intervals.len(), 2);
    let columns = source.columns();
    let coordinates: Vec<_> = columns.iter().map(|column| column.1.unwrap()).collect();
    assert_eq!(coordinates, (0..8).chain(12..20).collect::<Vec<_>>());
    assert_eq!(columns[0].0, [Some(0), None]);
    assert_eq!(columns[15].0, [None, Some(0)]);
}

#[test]
fn meth_chemistry_is_recomputed_from_raw_and_canonical_bases() {
    let (_temp, reference, batch) = fixture(b"CG", b"TA", None);
    let interpretation = interpretation(&batch);
    let evidence = FragmentEvidenceView::new(batch.fragment(0).unwrap(), &interpretation);
    for (raw_offset, reference_start, expected, ref_base) in [
        (0, 0, ComparisonPolicy::Meth(MethConversion::C2T), b"C"),
        (1, 1, ComparisonPolicy::Meth(MethConversion::G2A), b"G"),
    ] {
        let atom = EvidenceAtom::single(RawObservationId::new(ReadRole::R1, raw_offset));
        let score = matched_piece_score(
            evidence,
            &[atom],
            ref_base,
            0,
            expected,
            GenomicOrientation::Forward,
        );
        let candidate = Placement {
            physical_overlap_length: None,
            score,
            relation: FragmentRelation::SingleEnd,
            segments: vec![SegmentPlacement {
                comparison: expected,
                pieces: vec![PiecePlacement {
                    span: Some(CanonicalSpan {
                        contig: reference.contigs()[0].internal_id,
                        start: reference_start,
                        end: reference_start + 1,
                        orientation: GenomicOrientation::Forward,
                    }),
                    score,
                    assigned_atoms: vec![atom].into(),
                }],
            }],
        };
        let result = complete_result(candidate);
        let captured = finalize_fragment(
            evidence,
            result,
            &reference,
            policy(),
            &mut FinalizerScratch::new(),
        )
        .unwrap();
        let record = captured.into_record();
        assert_eq!(record.sources.len(), 1);
        assert_eq!(record.sources[0].columns().len(), 1);
        assert_eq!(record.sources[0].chemistry, chemistry_comparison(expected));
    }
}

#[test]
fn continuous_pe_preserves_same_physical_raw_relation() {
    let (_temp, reference, batch) = fixture(b"C", b"C", Some(b"G"));
    let interpretation = interpretation(&batch);
    let evidence = FragmentEvidenceView::new(batch.fragment(0).unwrap(), &interpretation);
    let r1 = RawObservationId::new(ReadRole::R1, 0);
    let r2 = RawObservationId::new(ReadRole::R2, 0);
    let paired = EvidenceAtom::pair(r1, r2);
    let score = matched_piece_score(
        evidence,
        &[paired],
        b"C",
        0,
        ComparisonPolicy::Dna,
        GenomicOrientation::Forward,
    );
    let candidate = Placement {
        physical_overlap_length: None,
        score,
        relation: FragmentRelation::Overlap {
            r2_start_r1_index: 0,
        },
        segments: vec![SegmentPlacement {
            comparison: ComparisonPolicy::Dna,
            pieces: vec![PiecePlacement {
                span: Some(CanonicalSpan {
                    contig: reference.contigs()[0].internal_id,
                    start: 0,
                    end: 1,
                    orientation: GenomicOrientation::Forward,
                }),
                score,
                assigned_atoms: vec![paired].into(),
            }],
        }],
    };
    let result = complete_result(candidate);
    let captured = finalize_fragment(
        evidence,
        result,
        &reference,
        policy(),
        &mut FinalizerScratch::new(),
    )
    .unwrap();
    let record = captured.into_record();
    assert_eq!(record.sources[0].columns(), [([Some(0); 2], Some(0))]);
}

#[test]
fn contained_overlap_five_prime_endpoint_excludes_adjacent_deletion() {
    for (reference_sequence, aligned_ref, orientation, expected) in [
        (
            b"NNNNNNNNNNACTGCAT".as_slice(),
            b"ACTGAT".as_slice(),
            GenomicOrientation::Forward,
            [10, 14],
        ),
        (
            b"NNNNNNNNNNATGCAGT".as_slice(),
            b"ATCAGT".as_slice(),
            GenomicOrientation::Reverse,
            // DNA ends are in genomic order, not mate order.
            [13, 17],
        ),
    ] {
        let (_temp, reference, batch) = fixture(reference_sequence, b"ACTGAT", Some(b"CAG"));
        let interpretation = interpretation(&batch);
        let evidence = FragmentEvidenceView::new(batch.fragment(0).unwrap(), &interpretation);
        let atoms: Vec<_> = (0..6)
            .map(|offset| {
                let r1 = RawObservationId::new(ReadRole::R1, offset);
                if (1..4).contains(&offset) {
                    EvidenceAtom::pair(r1, RawObservationId::new(ReadRole::R2, 3 - offset))
                } else {
                    EvidenceAtom::single(r1)
                }
            })
            .collect();
        let score = matched_piece_score(
            evidence,
            &atoms,
            aligned_ref,
            1,
            ComparisonPolicy::Dna,
            orientation,
        );
        let candidate = Placement {
            physical_overlap_length: None,
            score,
            relation: FragmentRelation::Overlap {
                r2_start_r1_index: 1,
            },
            segments: vec![SegmentPlacement {
                comparison: ComparisonPolicy::Dna,
                pieces: vec![PiecePlacement {
                    span: Some(CanonicalSpan {
                        contig: reference.contigs()[0].internal_id,
                        start: 10,
                        end: 17,
                        orientation,
                    }),
                    score,
                    assigned_atoms: atoms.into(),
                }],
            }],
        };
        let captured = finalize_fragment(
            evidence,
            complete_result(candidate),
            &reference,
            policy(),
            &mut FinalizerScratch::new(),
        )
        .unwrap();
        let record = captured.into_record();
        let MoleculeKeyDerivability::Complete(MoleculeKey::Pair(ends)) =
            record.molecule_key(MoleculeGroupingPolicy::Coordinate)
        else {
            panic!("fixed endpoints unavailable")
        };
        assert_eq!(ends.map(|end| end.unclipped_5p), expected);
        assert_eq!(
            (record.sources[0].columns().iter())
                .filter(|(_, coordinate)| coordinate.is_some())
                .count(),
            7
        );
    }
}

#[test]
fn chemistry_is_selected_once_for_all_pieces_in_one_segment() {
    let (_temp, reference, batch) = fixture(b"CG", b"TA", None);
    let interpretation = interpretation(&batch);
    let evidence = FragmentEvidenceView::new(batch.fragment(0).unwrap(), &interpretation);
    let left = EvidenceAtom::single(RawObservationId::new(ReadRole::R1, 0));
    let right = EvidenceAtom::single(RawObservationId::new(ReadRole::R1, 1));
    let c2t = ComparisonPolicy::Meth(MethConversion::C2T);
    let g2a = ComparisonPolicy::Meth(MethConversion::G2A);
    let left_c2t =
        matched_piece_score(evidence, &[left], b"C", 0, c2t, GenomicOrientation::Forward);
    let right_c2t = matched_piece_score(
        evidence,
        &[right],
        b"G",
        0,
        c2t,
        GenomicOrientation::Forward,
    );
    let left_g2a =
        matched_piece_score(evidence, &[left], b"C", 0, g2a, GenomicOrientation::Forward);
    let right_g2a = matched_piece_score(
        evidence,
        &[right],
        b"G",
        0,
        g2a,
        GenomicOrientation::Forward,
    );
    let c2t_total = left_c2t + right_c2t;
    let g2a_total = left_g2a + right_g2a;
    assert_eq!(c2t_total, g2a_total);

    let candidate = Placement {
        physical_overlap_length: None,
        score: c2t_total,
        relation: FragmentRelation::SingleEnd,
        segments: vec![SegmentPlacement {
            comparison: c2t,
            pieces: vec![
                PiecePlacement {
                    span: Some(CanonicalSpan {
                        contig: reference.contigs()[0].internal_id,
                        start: 0,
                        end: 1,
                        orientation: GenomicOrientation::Forward,
                    }),
                    score: left_c2t,
                    assigned_atoms: vec![left].into(),
                },
                PiecePlacement {
                    span: Some(CanonicalSpan {
                        contig: reference.contigs()[0].internal_id,
                        start: 1,
                        end: 2,
                        orientation: GenomicOrientation::Forward,
                    }),
                    score: right_c2t,
                    assigned_atoms: vec![right].into(),
                },
            ],
        }],
    };
    let result = complete_result(candidate);
    let captured = finalize_fragment(
        evidence,
        result,
        &reference,
        policy(),
        &mut FinalizerScratch::new(),
    )
    .unwrap();
    assert_eq!(captured.evidence().fragment.unwrap().best_score, c2t_total);
    let record = captured.into_record();
    assert_eq!(record.sources.len(), 1);
    assert_eq!(record.sources[0].chemistry, ChemistryComparison::C2T);
}

/// Map AATT to AA and TT of AATCTT. The first T can be placed at reference 2
/// or 4 at the same score.
fn finalize_ambiguous_junction(comparison: ComparisonPolicy) -> CapturedFragmentRecord {
    let (_temp, reference, batch) = fixture(b"AATCTT", b"AATT", None);
    let interpretation = interpretation(&batch);
    let evidence = FragmentEvidenceView::new(batch.fragment(0).unwrap(), &interpretation);
    let left_atoms = vec![
        EvidenceAtom::single(RawObservationId::new(ReadRole::R1, 0)),
        EvidenceAtom::single(RawObservationId::new(ReadRole::R1, 1)),
    ];
    let right_atoms = vec![
        EvidenceAtom::single(RawObservationId::new(ReadRole::R1, 2)),
        EvidenceAtom::single(RawObservationId::new(ReadRole::R1, 3)),
    ];
    let left_score = matched_piece_score(
        evidence,
        &left_atoms,
        b"AA",
        0,
        comparison,
        GenomicOrientation::Forward,
    );
    let right_score = matched_piece_score(
        evidence,
        &right_atoms,
        b"TT",
        0,
        comparison,
        GenomicOrientation::Forward,
    );
    let segment_cost = -(policy().segment_open_cost as i64);
    let score = left_score + right_score + segment_cost;
    let candidate = Placement {
        physical_overlap_length: None,
        score,
        relation: FragmentRelation::SingleEnd,
        segments: vec![
            SegmentPlacement {
                comparison,
                pieces: vec![PiecePlacement {
                    span: Some(CanonicalSpan {
                        contig: reference.contigs()[0].internal_id,
                        start: 0,
                        end: 2,
                        orientation: GenomicOrientation::Forward,
                    }),
                    score: left_score,
                    assigned_atoms: left_atoms.into(),
                }],
            },
            SegmentPlacement {
                comparison,
                pieces: vec![PiecePlacement {
                    span: Some(CanonicalSpan {
                        contig: reference.contigs()[0].internal_id,
                        start: 4,
                        end: 6,
                        orientation: GenomicOrientation::Forward,
                    }),
                    score: right_score,
                    assigned_atoms: right_atoms.into(),
                }],
            },
        ],
    };
    finalize_fragment(
        evidence,
        complete_result(candidate),
        &reference,
        policy(),
        &mut FinalizerScratch::new(),
    )
    .unwrap()
}

/// Of the bases of R1.
fn certain_coordinates(record: &FragmentRecord) -> Vec<Option<u64>> {
    (0..record.r1.template_end)
        .map(|raw| record.certain_coordinate(ReadRole::R1, raw))
        .collect()
}

#[test]
fn equal_junction_extension_retains_topology_but_not_its_ambiguous_atom() {
    for conversion in [MethConversion::C2T, MethConversion::G2A] {
        let captured = finalize_ambiguous_junction(ComparisonPolicy::Meth(conversion));
        assert_eq!(
            captured.evidence().transitions,
            [SegmentTransitionKind::ObservedSplit]
        );
        let record = captured.into_record();
        // The alignment shows 4 but the base must not count there.
        assert_eq!(record.sources[1].columns()[0].1, Some(4));
        assert_eq!(
            certain_coordinates(&record),
            [Some(0), Some(1), None, Some(5)]
        );
    }
}

#[test]
fn dna_mode_skips_certainty_without_changing_the_alignment_or_the_duplicate_key() {
    let finalize = |comparison| finalize_ambiguous_junction(comparison).into_record();
    let dna = finalize(ComparisonPolicy::Dna);
    let meth = finalize(ComparisonPolicy::Meth(MethConversion::C2T));
    assert_eq!(
        certain_coordinates(&dna),
        [Some(0), Some(1), Some(4), Some(5)]
    );
    let columns = |record: &FragmentRecord| -> Vec<_> {
        record
            .sources
            .iter()
            .map(|source| source.columns())
            .collect()
    };
    assert_eq!(columns(&dna), columns(&meth));

    // The certainty of a base has no influence on the key.
    let key = dna.molecule_key(MoleculeGroupingPolicy::Coordinate);
    assert!(matches!(key, MoleculeKeyDerivability::Complete(_)));
    let mut withheld = dna.clone();
    for interval in withheld.sources.iter_mut().flat_map(|s| &mut s.intervals) {
        interval.op = AlignedOp::Match { certain: false };
    }
    assert_eq!(
        withheld.molecule_key(MoleculeGroupingPolicy::Coordinate),
        key
    );
}

#[test]
fn state_withholding_preserves_the_mspi_end_and_bam_mapping_quality() {
    // MspI cuts C|CGG. The CpG at raw offset zero is the physical 5′ end.
    let genome = b"CCGGATCAGCAA";
    let sequence = &genome[1..];
    let (_temp, reference, batch) = fixture(genome, sequence, None);
    let interpretation = interpretation(&batch);
    let evidence = FragmentEvidenceView::new(batch.fragment(0).unwrap(), &interpretation);
    let atoms: Vec<_> = (0..sequence.len())
        .map(|offset| EvidenceAtom::single(RawObservationId::new(ReadRole::R1, offset)))
        .collect();
    let comparison = ComparisonPolicy::Meth(MethConversion::C2T);
    let orientation = GenomicOrientation::Forward;
    let score = matched_piece_score(evidence, &atoms, sequence, 0, comparison, orientation);
    let capture = |state_dependent, state_shared| {
        let mut result = complete_result(Placement {
            physical_overlap_length: None,
            score,
            relation: FragmentRelation::SingleEnd,
            segments: vec![SegmentPlacement {
                comparison,
                pieces: vec![PiecePlacement {
                    span: Some(CanonicalSpan {
                        contig: reference.contigs()[0].internal_id,
                        start: 1,
                        end: genome.len() as u64,
                        orientation,
                    }),
                    score,
                    assigned_atoms: atoms.clone().into(),
                }],
            }],
        });
        result.state_dependent = vec![state_dependent];
        result.state_shared = state_shared;
        let mut scratch = FinalizerScratch::new();
        finalize_fragment(evidence, result, &reference, policy(), &mut scratch)
            .unwrap()
            .into_record()
    };
    let before = capture(false, Vec::new());
    let key = before.molecule_key(MoleculeGroupingPolicy::Coordinate);
    assert!(matches!(key, MoleculeKeyDerivability::Complete(_)));
    assert_eq!(before.sources[0].mapq, 60);
    assert!(before.sources[0].accepts(1));
    let withheld = capture(true, Vec::new());
    assert!(withheld.sources[0].state_dependent);
    assert_eq!(withheld.sources[0].acceptance, None);
    let partial = capture(true, vec![vec![5..8, 9..12]]);
    let source = &partial.sources[0];
    assert!(!source.state_dependent);
    assert!(!source.accepts(1));
    assert!(source.accepts(6));
    assert!(source.accepts(9));
    assert!(!source.has_shared_coordinates);
    for record in [withheld, partial] {
        assert_eq!(record.certain_coordinate(ReadRole::R1, 0), Some(1));
        assert_eq!(record.sources[0].intervals, before.sources[0].intervals);
        assert_eq!(record.mapq, before.mapq);
        assert_eq!(record.sources[0].mapq, before.sources[0].mapq);
        assert_eq!(record.molecule_key(MoleculeGroupingPolicy::Coordinate), key);
    }
}

#[test]
fn rescoring_never_restores_an_originally_rejected_coordinate() {
    let original = Some(BaseAcceptance::Shared(vec![1..5, 8..12]));
    let shared = [0..3, 4..8, 10..14];
    assert_eq!(
        intersect_acceptance(original.clone(), &shared),
        Some(BaseAcceptance::Shared(vec![1..3, 4..5, 10..12]))
    );
    assert_eq!(intersect_acceptance(original, &[0..1, 5..8]), None);
    assert_eq!(intersect_acceptance(None, &shared), None);
}

#[test]
fn intervals_keep_the_columns_and_split_where_the_certainty_changes() {
    let column = |raw: Option<usize>, reference_coordinate, event| FinalizedColumn {
        atom: raw.map(|raw| {
            EvidenceAtom::pair(
                RawObservationId::new(ReadRole::R1, raw),
                RawObservationId::new(ReadRole::R2, 9 - raw),
            )
        }),
        reference_coordinate,
        event,
    };
    use BaseEvent::{Deletion, Exact, Insertion};
    let columns = vec![
        column(Some(2), Some(10), Exact),
        column(Some(3), Some(11), Exact),
        column(Some(4), Some(12), Exact),
        column(Some(5), None, Insertion),
        column(Some(6), None, Insertion),
        column(None, Some(13), Deletion),
        column(Some(7), Some(14), Exact),
    ];
    let correspondence = |column: &FinalizedColumn| {
        let coordinate = column.reference_coordinate.filter(|&c| c != 12);
        Some((column.atom?, coordinate))
    };
    let unplaced: Vec<_> = (0..2)
        .map(|raw| column(Some(raw), None, Insertion))
        .collect();
    let piece = |span, columns: Vec<FinalizedColumn>| DetailedPiece {
        span,
        score: 0,
        common_correspondence: columns.iter().filter_map(correspondence).collect(),
        columns,
        optimal_columns: None,
        chemistry: span.map(|_| ComparisonPolicy::Meth(MethConversion::C2T)),
    };
    let span = CanonicalSpan {
        contig: 1,
        start: 10,
        end: 15,
        orientation: GenomicOrientation::Forward,
    };
    let detailed = DetailedPlacement {
        relation: FragmentRelation::Overlap {
            r2_start_r1_index: 0,
        },
        segments: vec![vec![piece(None, unplaced), piece(Some(span), columns)]],
        transitions: Vec::new(),
    };
    let sequence = b"ACGTACGTAC";
    let mate = reverse_complement(sequence);
    let (_temp, _reference, batch) = fixture(sequence, sequence, Some(&mate));
    let interpretation = interpretation(&batch);
    let evidence = FragmentEvidenceView::new(batch.fragment(0).unwrap(), &interpretation);
    let certain = Certainty::new(evidence, &detailed);

    let interval = |op, length, raw: Option<u32>, reference_start| AlignedInterval {
        op,
        length,
        read_start: [raw, raw.map(|raw| 9 - raw)],
        reference_start,
    };
    let matched = |certain| AlignedOp::Match { certain };
    let gaps = [
        interval(AlignedOp::Insertion, 2, Some(5), 13),
        interval(AlignedOp::Deletion, 1, None, 13),
    ];
    assert_eq!(
        aligned_intervals(&detailed.segments[0], Some(&certain)),
        [
            interval(matched(true), 2, Some(2), 10),
            interval(matched(false), 1, Some(4), 12),
            gaps[0],
            gaps[1],
            interval(matched(true), 1, Some(7), 14),
        ]
    );
    assert_eq!(
        aligned_intervals(&detailed.segments[0], None),
        [
            interval(matched(true), 3, Some(2), 10),
            gaps[0],
            gaps[1],
            interval(matched(true), 1, Some(7), 14),
        ]
    );
}

/// Costs of the production policy, where seven matches do not pay for a gap.
const GAP_POLICY: WholeFragmentScorePolicy = WholeFragmentScorePolicy {
    substitution_cost: 5 << 32,
    gap_open_cost: 7 << 32,
    gap_extend_cost: 1 << 30,
    segment_open_cost: 100 << 32,
};

/// Unplaced bases next to a piece, in the direction of the read.
#[derive(Clone, Copy, Debug)]
enum Clip<'a> {
    None,
    Before(&'a [u8]),
    After(&'a [u8]),
    /// All of R2 in a separated pair.
    OtherMate(&'a [u8]),
    /// Bases after the piece, followed by another source that covers the first
    /// ten reference bases. It belongs to the same read or is all of R2.
    Between(&'a [u8], ReadRole),
}

fn reverse_complement(bases: &[u8]) -> Vec<u8> {
    let complement = |base: &u8| match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        &other => other,
    };
    bases.iter().rev().map(complement).collect()
}

/// Finalize one placed piece from the first to the last reference base. The
/// bases, qualities and optimal coordinates ascend along the reference.
/// Return the displayed columns as (atom, coordinate) and the certain
/// coordinate of each atom, both along the reference.
#[allow(clippy::type_complexity)]
fn finalize_gapped(
    reference_sequence: &[u8],
    bases: &[u8],
    quality: &[u8],
    optimal: &[Option<u64>],
    orientation: GenomicOrientation,
    comparison: ComparisonPolicy,
    clip: Clip<'_>,
) -> (Vec<(Option<usize>, Option<u64>)>, Vec<Option<u64>>) {
    let n = bases.len();
    let offset = |atom: usize| match orientation {
        GenomicOrientation::Forward => atom,
        GenomicOrientation::Reverse => n - 1 - atom,
    };
    let mut read = match orientation {
        GenomicOrientation::Forward => bases.to_vec(),
        GenomicOrientation::Reverse => reverse_complement(bases),
    };
    // The map between offsets and atoms is its own inverse.
    let mut qualities: Vec<_> = (0..n).map(|raw| quality[offset(raw)]).collect();
    let mut r2 = None;
    let mut skipped = 0;
    match clip {
        Clip::None => {}
        Clip::Before(bases) => {
            skipped = bases.len();
            read.splice(0..0, bases.iter().copied());
            qualities.splice(0..0, bases.iter().map(|_| b'I'));
        }
        Clip::After(bases) => {
            read.extend_from_slice(bases);
            qualities.resize(read.len(), b'I');
        }
        Clip::OtherMate(bases) => r2 = Some(bases.to_vec()),
        Clip::Between(bases, role) => {
            read.extend_from_slice(bases);
            let source = match orientation {
                GenomicOrientation::Forward => reference_sequence[..10].to_vec(),
                GenomicOrientation::Reverse => reverse_complement(&reference_sequence[..10]),
            };
            match role {
                ReadRole::R1 => read.extend(source),
                ReadRole::R2 => r2 = Some(reverse_complement(&source)),
            }
            qualities.resize(read.len(), b'I');
        }
    }
    let (_temp, reference, batch) =
        fixture_with_quality(reference_sequence, &read, &qualities, r2.as_deref());
    let interpretation = interpretation(&batch);
    let evidence = FragmentEvidenceView::new(batch.fragment(0).unwrap(), &interpretation);
    let atoms: Vec<_> = (0..n)
        .map(|raw| EvidenceAtom::single(RawObservationId::new(ReadRole::R1, skipped + raw)))
        .collect();

    let mut observations = Vec::new();
    let mut score = 0;
    let mut next = 0;
    let mut inserted = 0;
    for (atom, &coordinate) in optimal.iter().enumerate() {
        let Some(coordinate) = coordinate else {
            inserted += 1;
            continue;
        };
        score -= GAP_POLICY.gap_cost(inserted) + GAP_POLICY.gap_cost((coordinate - next) as usize);
        let likelihoods = atom_likelihoods(
            evidence,
            atoms[offset(atom)],
            orientation,
            &mut observations,
        );
        score += prepare_reference_base(reference_sequence[coordinate as usize]).score(
            genomic_likelihoods(likelihoods, comparison),
            comparison,
            GAP_POLICY.substitution_cost,
        );
        (next, inserted) = (coordinate + 1, 0);
    }

    let mut pieces = vec![PiecePlacement {
        span: Some(CanonicalSpan {
            contig: reference.contigs()[0].internal_id,
            start: 0,
            end: reference_sequence.len() as u64,
            orientation,
        }),
        score,
        assigned_atoms: atoms.into(),
    }];
    let unplaced = |role, offsets: std::ops::Range<usize>| PiecePlacement {
        span: None,
        score: 0,
        assigned_atoms: offsets
            .map(|raw| EvidenceAtom::single(RawObservationId::new(role, raw)))
            .collect(),
    };
    match clip {
        Clip::None => {}
        Clip::Before(_) => pieces.insert(0, unplaced(ReadRole::R1, 0..skipped)),
        Clip::After(_) => pieces.push(unplaced(ReadRole::R1, n..read.len())),
        Clip::OtherMate(bases) => pieces.push(unplaced(ReadRole::R2, 0..bases.len())),
        Clip::Between(bases, _) => pieces.push(unplaced(ReadRole::R1, n..n + bases.len())),
    }
    let mut segments = vec![SegmentPlacement { comparison, pieces }];
    if let Clip::Between(bases, role) = clip {
        let atoms: Vec<_> = (0..10)
            .map(|i| {
                let raw = match role {
                    ReadRole::R1 => n + bases.len() + i,
                    ReadRole::R2 => 9 - i,
                };
                EvidenceAtom::single(RawObservationId::new(role, raw))
            })
            .collect();
        let source = &reference_sequence[..10];
        segments.push(SegmentPlacement {
            comparison,
            pieces: vec![PiecePlacement {
                span: Some(CanonicalSpan {
                    contig: reference.contigs()[0].internal_id,
                    start: 0,
                    end: 10,
                    orientation,
                }),
                score: matched_piece_score(evidence, &atoms, source, 0, comparison, orientation),
                assigned_atoms: atoms.into(),
            }],
        });
    }
    let captured = finalize_fragment(
        evidence,
        complete_result(Placement {
            physical_overlap_length: None,
            score,
            relation: match r2 {
                Some(_) => FragmentRelation::Separated,
                None => FragmentRelation::SingleEnd,
            },
            segments,
        }),
        &reference,
        GAP_POLICY,
        &mut FinalizerScratch::new(),
    )
    .unwrap();
    let record = captured.into_record();
    let columns = (record.sources[0].columns().into_iter())
        .map(|(raw, coordinate)| (raw[0].map(|raw| offset(raw as usize - skipped)), coordinate))
        .collect();
    let certain = (0..n)
        .map(|atom| record.certain_coordinate(ReadRole::R1, (skipped + offset(atom)) as u64))
        .collect();
    (columns, certain)
}

const STRANDS: [GenomicOrientation; 2] = [GenomicOrientation::Forward, GenomicOrientation::Reverse];

/// Coordinates of `n` atoms with `length` of them inserted at `first`.
fn insertion_at(n: usize, first: usize, length: usize) -> Vec<Option<u64>> {
    (0..n)
        .map(|i| match i {
            _ if i < first => Some(i as u64),
            _ if i < first + length => None,
            _ => Some((i - length) as u64),
        })
        .collect()
}

fn displayed_atoms(columns: &[(Option<usize>, Option<u64>)]) -> Vec<Option<u64>> {
    columns
        .iter()
        .filter(|column| column.0.is_some())
        .map(|column| column.1)
        .collect()
}

#[test]
fn an_insertion_in_a_homopolymer_is_left_aligned_whichever_base_is_poorer() {
    for orientation in STRANDS {
        for poorer in 1..=5 {
            let mut quality = *b"???????";
            quality[poorer] = b':';
            let (columns, certain) = finalize_gapped(
                b"GAAAAT",
                b"GAAAAAT",
                &quality,
                &insertion_at(7, poorer, 1),
                orientation,
                ComparisonPolicy::Meth(MethConversion::C2T),
                Clip::None,
            );
            assert_eq!(displayed_atoms(&columns), insertion_at(7, 1, 1));
            assert_eq!(
                certain,
                [Some(0), None, None, None, None, None, Some(5)],
                "{orientation:?} {poorer}"
            );
        }
    }
}

#[test]
fn an_insertion_in_a_cg_repeat_withholds_its_cpgs() {
    for orientation in STRANDS {
        for conversion in [MethConversion::C2T, MethConversion::G2A] {
            // The insertion costs least where it takes the two poorer bases.
            let (columns, certain) = finalize_gapped(
                b"TCGCGCGA",
                b"TCGCGCGCGA",
                b"?????::???",
                &insertion_at(10, 5, 2),
                orientation,
                ComparisonPolicy::Meth(conversion),
                Clip::None,
            );
            assert_eq!(displayed_atoms(&columns), insertion_at(10, 1, 2));
            let mut expected = [None; 10];
            (expected[0], expected[9]) = (Some(0), Some(7));
            assert_eq!(certain, expected, "{orientation:?} {conversion:?}");
        }
    }
}

#[test]
fn the_end_matches_of_a_piece_stay_when_an_insertion_could_pass_them() {
    for orientation in STRANDS {
        for poorer in 0..5 {
            let mut quality = *b"?????";
            quality[poorer] = b':';
            let (columns, certain) = finalize_gapped(
                b"AAAA",
                b"AAAAA",
                &quality,
                &insertion_at(5, poorer.clamp(1, 3), 1),
                orientation,
                ComparisonPolicy::Meth(MethConversion::C2T),
                Clip::None,
            );
            assert_eq!(displayed_atoms(&columns), insertion_at(5, 1, 1));
            assert_eq!(certain, [Some(0), None, None, None, Some(3)]);
        }
    }
}

/// Coordinates of consecutive operations. Each `D` skips reference bases.
fn path(operations: &[(usize, char)]) -> Vec<Option<u64>> {
    let mut coordinates = Vec::new();
    let mut next = 0;
    for &(length, operation) in operations {
        for _ in 0..length {
            match operation {
                'M' => coordinates.push(Some(next)),
                'I' => coordinates.push(None),
                _ => {}
            }
            next += u64::from(operation != 'I');
        }
    }
    coordinates
}

fn cigar(columns: &[(Option<usize>, Option<u64>)]) -> String {
    let operation = |column: &(Option<usize>, Option<u64>)| match column {
        (Some(_), Some(_)) => 'M',
        (Some(_), None) => 'I',
        _ => 'D',
    };
    columns
        .chunk_by(|a, b| operation(a) == operation(b))
        .map(|run| format!("{}{}", run.len(), operation(&run[0])))
        .collect()
}

#[test]
fn an_uncertain_extension_is_withheld_across_a_gap() {
    use GenomicOrientation::Forward;
    let anchor = b"GATTACATCG";
    let clip = b"CCCCC";
    // The arm holds purines, which C-to-T conversion leaves at full weight.
    // The gap lies between unique bases or in a repeat. There it is displayed
    // at the left end of the repeat, which is the end next to the anchor or
    // the one next to the arm.
    for (repeat, deleted, inserted) in [
        (&b""[..], &b"A"[..], &b""[..]),
        (b"", b"AAA", b""),
        (b"", b"", b"C"),
        (b"", b"", b"CCC"),
        (b"AAAAAAAA", b"", b"A"),
        (b"AAAAAAAA", b"A", b""),
        (b"ACACACAC", b"", b"AC"),
        (b"ACACACAC", b"AC", b""),
    ] {
        for (arm, across) in [(7, true), (9, false)] {
            for arm_on_the_right in [true, false] {
                for orientation in STRANDS {
                    let arm_bases = &b"GAGAAGGAG"[..arm];
                    let (left, right) = if arm_on_the_right {
                        (&anchor[..], arm_bases)
                    } else {
                        (arm_bases, &anchor[..])
                    };
                    let reference = [left, deleted, repeat, right].concat();
                    let bases = [left, inserted, repeat, right].concat();
                    let optimal = path(&[
                        (left.len(), 'M'),
                        (deleted.len(), 'D'),
                        (inserted.len(), 'I'),
                        (repeat.len() + right.len(), 'M'),
                    ]);
                    let same_mate = if arm_on_the_right == (orientation == Forward) {
                        Clip::After(clip)
                    } else {
                        Clip::Before(clip)
                    };
                    for clip in [same_mate, Clip::OtherMate(clip)] {
                        let (columns, certain) = finalize_gapped(
                            &reference,
                            &bases,
                            &vec![b'I'; bases.len()],
                            &optimal,
                            orientation,
                            ComparisonPolicy::Meth(MethConversion::C2T),
                            clip,
                        );
                        // The displayed alignment keeps the arm.
                        assert_eq!(displayed_atoms(&columns), optimal);
                        // Two matches alone never reach 19:1. A clip of the
                        // other mate says nothing about this one.
                        let withheld = match clip {
                            Clip::OtherMate(_) => 0,
                            _ if across => arm,
                            _ => 2,
                        };
                        let n = bases.len();
                        let middle = left.len()..n - right.len();
                        let expected: Vec<_> = (0..n)
                            .map(|i| {
                                let from_clip = if arm_on_the_right { n - 1 - i } else { i };
                                optimal[i].filter(|_| from_clip >= withheld && !middle.contains(&i))
                            })
                            .collect();
                        assert_eq!(certain, expected, "{columns:?} {orientation:?} {clip:?}");
                    }
                }
            }
        }
    }
}

#[test]
fn an_uncertain_pair_of_gaps_keeps_the_bases_that_it_does_not_move() {
    // A deletion and an insertion four bases apart, or four mismatches.
    for (gaps, segment, bases, quality) in [
        ([(1, 'D'), (3, 'M'), (1, 'I')], b"ACGC", b"CGCA", b"III&"),
        ([(1, 'I'), (3, 'M'), (1, 'D')], b"CGCA", b"ACGC", b"&III"),
    ] {
        let (left, right) = (b"GATTACAGAG", b"GTGATCTGTCATGGATCAGG");
        let reference = [&left[..], segment, right].concat();
        let read = [&left[..], bases, right].concat();
        let qualities = [&[b'I'; 10][..], quality, &[b'I'; 20]].concat();
        let optimal = path(&[&[(10, 'M')], &gaps[..], &[(20, 'M')]].concat());
        for (orientation, clip) in STRANDS
            .into_iter()
            .zip([Clip::After(b"CCCCC"), Clip::Before(b"CCCCC")])
        {
            let (_, certain) = finalize_gapped(
                &reference,
                &read,
                &qualities,
                &optimal,
                orientation,
                ComparisonPolicy::Meth(MethConversion::C2T),
                clip,
            );
            assert!(certain[11..14].iter().all(Option::is_none), "{certain:?}");
            for atom in (0..9).chain(15..32) {
                assert_eq!(certain[atom], Some(atom as u64), "{orientation:?}");
            }
            assert_eq!(certain[32..], [None, None]);
        }
    }
}

#[test]
fn left_alignment_does_not_weaken_an_extension() {
    // The inserted Q5 base could replace either neighbor for 2.25 nats. The
    // eight bases beyond it support the extension by 3.7 nats on the optimal
    // path, but the displayed path would leave only 2.85.
    let (anchor, arm) = (b"GATTACAGAT", b"GAGAGGAG");
    let reference = [&anchor[..], arm].concat();
    let bases = [&anchor[..], b"A", arm].concat();
    let mut quality = vec![b'I'; bases.len()];
    (quality[10], quality[14]) = (b'&', b'&');
    for (orientation, clip) in STRANDS
        .into_iter()
        .zip([Clip::After(b"CCCCC"), Clip::Before(b"CCCCC")])
    {
        let optimal = insertion_at(19, 10, 1);
        let (columns, certain) = finalize_gapped(
            &reference,
            &bases,
            &quality,
            &optimal,
            orientation,
            ComparisonPolicy::Meth(MethConversion::C2T),
            clip,
        );
        assert_eq!(cigar(&columns), "9M1I9M");
        let expected: Vec<_> = (0..19)
            .map(|i| optimal[i].filter(|_| !(9..12).contains(&i) && i < 17))
            .collect();
        assert_eq!(certain, expected, "{orientation:?}");
    }
}

#[test]
fn an_insertion_slides_up_to_a_deletion() {
    // One of the two ends of the inserted G run is C, as is the base between
    // the gaps. The poorer C is the cheaper one to insert.
    let left = (b"GAAAAAAAAAACT", b"GCGGGGGGGGGCT", "1M10D10I2M");
    let right = (b"GCAAAAAAAAAAT", b"GCGGGGGGGGGCT", "1M10I1M10D1M");
    for (reference, bases, displayed) in [left, right] {
        for (better, poorer) in [(1, 11), (11, 1)] {
            let mut quality = [b'?'; 13];
            quality[poorer] = b':';
            let mut optimal = vec![None; 13];
            (optimal[0], optimal[12]) = (Some(0), Some(12));
            optimal[better] = Some(if reference[1] == b'C' { 1 } else { 11 });
            for orientation in STRANDS {
                let (columns, certain) = finalize_gapped(
                    reference,
                    bases,
                    &quality,
                    &optimal,
                    orientation,
                    ComparisonPolicy::Meth(MethConversion::C2T),
                    Clip::None,
                );
                assert_eq!(cigar(&columns), displayed, "{orientation:?} {better}");
                let mut expected = [None; 13];
                (expected[0], expected[12]) = (Some(0), Some(12));
                assert_eq!(certain, expected, "{orientation:?} {better}");
            }
        }
    }
}

#[test]
fn only_a_terminal_clip_counts_for_the_alignment_without_a_gap() {
    // Next to the deletion, nine matches and a clip of N. Without the gap,
    // three of the nine mismatch and N aligns, which saves the clip. The gap is
    // better by 3 * 5 - 7 = 8 nats, or by 1 nat with the clip.
    let (anchor, arm) = (b"GATTACAGTG", b"AAAGGGAAA");
    let reference = [&anchor[..], b"T", arm].concat();
    let bases = [&anchor[..], arm].concat();
    let optimal = path(&[(10, 'M'), (1, 'D'), (9, 'M')]);
    let finalize =
        |reference: &[u8], bases: &[u8], optimal: &[_], orientation, conversion, clip| {
            let quality = vec![b'I'; bases.len()];
            let comparison = ComparisonPolicy::Meth(conversion);
            let (columns, certain) = finalize_gapped(
                reference,
                bases,
                &quality,
                optimal,
                orientation,
                comparison,
                clip,
            );
            assert_eq!(displayed_atoms(&columns), optimal);
            certain
        };
    let withhold = |atoms: std::ops::Range<usize>| -> Vec<_> {
        (0..19)
            .map(|i| optimal[i].filter(|_| !atoms.contains(&i)))
            .collect()
    };
    use GenomicOrientation::{Forward, Reverse};
    for (orientation, clip, uncertain) in [
        (Forward, Clip::After(b"N"), 10..19),
        (Reverse, Clip::Before(b"N"), 10..19),
        // The other mate begins after the clip.
        (Forward, Clip::Between(b"N", ReadRole::R2), 10..19),
        // The same read goes on in another source, so N costs nothing.
        (Forward, Clip::Between(b"N", ReadRole::R1), 17..19),
        // The alignment without a gap would leave the contig.
        (Forward, Clip::After(b"NN"), 17..19),
    ] {
        assert_eq!(
            finalize(
                &reference,
                &bases,
                &optimal,
                orientation,
                MethConversion::C2T,
                clip
            ),
            withhold(uncertain),
            "{orientation:?} {clip:?}"
        );
    }

    // The same at the start of the contig, where the arm comes first.
    let reference = reverse_complement(&reference);
    let bases = reverse_complement(&bases);
    let optimal = path(&[(9, 'M'), (1, 'D'), (10, 'M')]);
    for (orientation, clip, uncertain) in [
        (Reverse, Clip::After(b"N"), 9),
        (Forward, Clip::Before(b"N"), 9),
        (Reverse, Clip::Between(b"N", ReadRole::R2), 9),
        (Reverse, Clip::Between(b"N", ReadRole::R1), 2),
        (Reverse, Clip::After(b"NN"), 2),
    ] {
        let expected: Vec<_> = (0..19)
            .map(|i| optimal[i].filter(|_| i >= uncertain))
            .collect();
        assert_eq!(
            finalize(
                &reference,
                &bases,
                &optimal,
                orientation,
                MethConversion::G2A,
                clip
            ),
            expected,
            "{orientation:?} {clip:?}"
        );
    }
}
