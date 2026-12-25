use super::*;
use crate::fragment::{adapters::MateAdapter, FragmentInterpretation, FragmentInterpreter};
use crate::fragment_record::{
    AnalysisMode, ComponentAssignment, ComponentAssignmentPiece, ComponentConfidence,
    ComponentMapqEvidence, ComponentRawInterval, MapqEvidence, MoleculeGroupingPolicy,
    MoleculeKeyDerivability, SamePhysicalInvariant,
};
use crate::input::{FastqInput, InputReader, ReadRole};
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
    let mut bytes = Vec::new();
    bytes.extend_from_slice(b"@");
    bytes.extend_from_slice(name);
    bytes.extend_from_slice(b"\n");
    bytes.extend_from_slice(sequence);
    bytes.extend_from_slice(b"\n+\n");
    bytes.extend(std::iter::repeat_n(b'I', sequence.len()));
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
    let temp = tempfile::tempdir().unwrap();
    let fasta = temp.path().join("tiny.fa");
    let artifact = temp.path().join("tiny.ref");
    let r1 = temp.path().join("r1.fq");
    std::fs::write(
        &fasta,
        [b">tiny\n".as_slice(), reference_sequence, b"\n".as_slice()].concat(),
    )
    .unwrap();
    std::fs::write(&r1, fastq(b"frag/1", r1_sequence)).unwrap();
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
    let (_, first, second, annotations, facts) = build_record_shell(evidence);
    assert_eq!(facts.resolution, PhysicalResolution::AdapterSupported);
    assert_eq!(facts.fragment_length, None);
    assert!(first.template_intervals.is_empty());
    assert_eq!(
        second.unwrap().template_intervals,
        [RawInterval { start: 0, end: 8 }]
    );
    assert_eq!(
        annotations,
        [ObservationAnnotation {
            role: ReadRole::R1,
            raw_start: 0,
            raw_end: 8
        }]
    );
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
        let (_, _, _, annotations, facts) = build_record_shell(selected);
        assert_eq!(facts.resolution, expected);
        assert_eq!(facts.fragment_length, Some(4));
        assert_eq!(
            annotations,
            [ObservationAnnotation {
                role: ReadRole::R1,
                raw_start: 4,
                raw_end: 12
            }]
        );
        assert_eq!(
            selected.input_technical(ReadRole::R1, 4),
            matches!(profile[0], MateAdapter::Sequence(_))
        );
    }
}

fn complete_result(candidate: Placement) -> MappingResult {
    let component_confidence = candidate
        .segments
        .iter()
        .map(|segment| ComponentConfidence {
            methylation_withheld: false,
            assignment: ComponentAssignment {
                chemistry: chemistry_comparison(segment.comparison),
                pieces: segment
                    .pieces
                    .iter()
                    .filter_map(|piece| {
                        piece.span.map(|span| ComponentAssignmentPiece {
                            shared_reference_range: None,
                            reference_range: span.start..span.end,
                            raw_intervals: piece
                                .assigned_atoms
                                .iter()
                                .flat_map(|atom| atom.observations())
                                .map(|raw| ComponentRawInterval {
                                    role: raw.mate(),
                                    interval: RawInterval {
                                        start: raw.raw_offset() as u64,
                                        end: raw.raw_offset() as u64 + 1,
                                    },
                                })
                                .collect(),
                        })
                    })
                    .collect(),
            },
            evidence: ComponentMapqEvidence {
                placement: MapqEvidence::new(candidate.score, None),
                preserved_competitors: 0,
                changed_alone_competitors: 0,
                changed_with_others_competitors: 0,
            },
        })
        .collect();
    MappingResult {
        mapq_evidence: Some(MapqEvidence::new(candidate.score, None)),
        component_confidence,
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
fn gapped_overlap_keeps_both_shared_outer_atoms_even_at_a_primer() {
    for (r1, r2, orientation, expected) in [
        (
            b"ACG",
            b"CGT",
            GenomicOrientation::Forward,
            [Some(0), Some(4)],
        ),
        (
            b"CGT",
            b"ACG",
            GenomicOrientation::Reverse,
            [Some(4), Some(0)],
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
        let comparison = ComparisonPolicy::Dna;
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
        .0
        .into_record();
        let common = record.all_best.unwrap();
        assert_eq!(common.endpoint_boundaries, expected);
        let raw = &common.raw_reference[0];
        assert!(raw.primer);
        assert_eq!(raw.raw.raw_offset, 0);
        assert_eq!(
            raw.same_physical,
            SamePhysicalInvariant::Paired(RawObservationKey {
                role: ReadRole::R2,
                raw_offset: 2,
            })
        );
        assert!(common.raw_reference[1].reference_coordinate.is_none());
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
        ComparisonPolicy::Dna,
        GenomicOrientation::Forward,
    );
    let candidate = Placement {
        physical_overlap_length: None,
        score,
        relation: FragmentRelation::SingleEnd,
        segments: vec![SegmentPlacement {
            comparison: ComparisonPolicy::Dna,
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
    let expected_assignment = result.component_confidence[0].assignment.clone();
    let (captured, _) = finalize_fragment(
        evidence,
        result,
        &reference,
        policy(),
        &mut FinalizerScratch::new(),
    )
    .unwrap();
    let record = captured.into_record();
    assert_eq!(record.state, MappingState::Mapped);
    let rep = record.representative.as_ref().unwrap();
    assert_eq!(rep.objective_score, score);
    assert_eq!(rep.segments[0].reference_range, 0..4);
    assert_eq!(
        rep.segments[0]
            .columns
            .iter()
            .filter(|(atom, position)| atom.is_none() && position.is_some())
            .count(),
        1
    );
    let common = record.all_best.as_ref().unwrap();
    assert_eq!(common.raw_reference[0].reference_coordinate, Some(0));
    assert_eq!(common.raw_reference[1].reference_coordinate, None);
    assert_eq!(common.raw_reference[2].reference_coordinate, Some(3));
    // The two equally optimal deletion positions remain one canonical source
    // assignment; only the internal cytosine correspondence is unresolved.
    assert!(!record.equal_best_distinct_identity);
    assert_eq!(record.component_confidence.len(), 1);
    assert_eq!(
        record.component_confidence[0].assignment.pieces[0].reference_range,
        0..4
    );
    assert_eq!(
        record.component_confidence[0].assignment,
        expected_assignment
    );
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
    let (captured, _) = finalize_fragment(
        evidence,
        result,
        &reference,
        policy(),
        &mut FinalizerScratch::new(),
    )
    .unwrap();
    let record = captured.into_record();
    assert_eq!(record.state, MappingState::Mapped);
    assert!(record.equal_best_distinct_identity);
    assert!(record.representative.is_some());
    assert!(record.all_best.is_some());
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
    let (captured, _) = finalize_fragment(
        evidence,
        result,
        &reference,
        policy(),
        &mut FinalizerScratch::new(),
    )
    .unwrap();
    let record = captured.into_record();
    let segment = &record.representative.as_ref().unwrap().segments[0];
    assert_eq!(segment.reference_range, 0..20);
    assert_eq!(segment.columns.len(), 16);
    assert_eq!(
        segment
            .columns
            .iter()
            .map(|column| column.1.unwrap())
            .collect::<Vec<_>>(),
        (0..8).chain(12..20).collect::<Vec<_>>()
    );
    assert_eq!(
        record.all_best.as_ref().unwrap().endpoint_boundaries,
        [Some(0), Some(20)]
    );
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
        let (captured, _) = finalize_fragment(
            evidence,
            result,
            &reference,
            policy(),
            &mut FinalizerScratch::new(),
        )
        .unwrap();
        let record = captured.into_record();
        let common = record.all_best.as_ref().unwrap();
        assert_eq!(common.raw_reference.len(), 1);
        assert_eq!(
            common.raw_reference[0].chemistry,
            Some(chemistry_comparison(expected))
        );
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
    let (captured, _) = finalize_fragment(
        evidence,
        result,
        &reference,
        policy(),
        &mut FinalizerScratch::new(),
    )
    .unwrap();
    let common = captured.into_record().all_best.unwrap();
    let r1_key = raw_key(r1);
    let r2_key = raw_key(r2);
    assert_eq!(
        common
            .raw_reference
            .iter()
            .find(|entry| entry.raw == r1_key)
            .unwrap()
            .same_physical,
        SamePhysicalInvariant::Paired(r2_key)
    );
    assert_eq!(
        common
            .raw_reference
            .iter()
            .find(|entry| entry.raw == r2_key)
            .unwrap()
            .same_physical,
        SamePhysicalInvariant::Paired(r1_key)
    );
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
            [17, 13],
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
        let (captured, _) = finalize_fragment(
            evidence,
            complete_result(candidate),
            &reference,
            policy(),
            &mut FinalizerScratch::new(),
        )
        .unwrap();
        let record = captured.into_record();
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
        assert_eq!(
            record.representative.as_ref().unwrap().segments[0]
                .columns
                .iter()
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
    let (captured, _) = finalize_fragment(
        evidence,
        result,
        &reference,
        policy(),
        &mut FinalizerScratch::new(),
    )
    .unwrap();
    let record = captured.into_record();
    assert_eq!(
        record.representative.as_ref().unwrap().objective_score,
        c2t_total
    );
    assert!(record
        .all_best
        .as_ref()
        .unwrap()
        .raw_reference
        .iter()
        .all(|raw| raw.chemistry == Some(ChemistryComparison::C2T)));
}

#[test]
fn equal_junction_extension_retains_topology_but_not_its_ambiguous_atom() {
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
        ComparisonPolicy::Dna,
        GenomicOrientation::Forward,
    );
    let right_score = matched_piece_score(
        evidence,
        &right_atoms,
        b"TT",
        0,
        ComparisonPolicy::Dna,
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
                comparison: ComparisonPolicy::Dna,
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
                comparison: ComparisonPolicy::Dna,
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
    let result = complete_result(candidate);
    let mut scratch = FinalizerScratch::new();
    let (captured, _) =
        finalize_fragment(evidence, result, &reference, policy(), &mut scratch).unwrap();
    let record = captured.into_record();
    // The first T can be placed at reference 2 or 4 at the same score.
    // The representative displays 4 but common evidence must not claim it.
    let right = &record.representative.as_ref().unwrap().segments[1];
    assert_eq!(right.columns[0].1, Some(4));
    let common = record.all_best.unwrap();
    assert_eq!(
        common
            .raw_reference
            .iter()
            .map(|r| r.reference_coordinate)
            .collect::<Vec<_>>(),
        vec![Some(0), Some(1), None, Some(5)],
    );
    assert_eq!(common.endpoint_boundaries, [Some(0), None]);
    assert_eq!(
        record.representative.unwrap().transitions,
        vec![SegmentTransitionKind::ObservedSplit]
    );
}

#[test]
fn methylation_withholding_preserves_the_five_prime_endpoint() {
    let sequence = b"CGATAAGTTTATACCCAGCGACAAATGTGCGTAGCGT";
    let (_temp, reference, batch) = fixture(sequence, sequence, None);
    let interpretation = interpretation(&batch);
    let evidence = FragmentEvidenceView::new(batch.fragment(0).unwrap(), &interpretation);
    let atoms: Vec<_> = (0..sequence.len())
        .map(|offset| EvidenceAtom::single(RawObservationId::new(ReadRole::R1, offset)))
        .collect();
    let comparison = ComparisonPolicy::Meth(MethConversion::C2T);
    let orientation = GenomicOrientation::Forward;
    let score = matched_piece_score(evidence, &atoms, sequence, 0, comparison, orientation);
    let capture = |state_dependent| {
        let mut result = complete_result(Placement {
            physical_overlap_length: None,
            score,
            relation: FragmentRelation::SingleEnd,
            segments: vec![SegmentPlacement {
                comparison,
                pieces: vec![PiecePlacement {
                    span: Some(CanonicalSpan {
                        contig: reference.contigs()[0].internal_id,
                        start: 0,
                        end: sequence.len() as u64,
                        orientation,
                    }),
                    score,
                    assigned_atoms: atoms.clone().into(),
                }],
            }],
        });
        result.component_confidence[0].methylation_withheld = state_dependent;
        result.mapq_evidence.as_mut().unwrap().seed_supported_atoms = sequence.len() as u64;
        finalize_fragment(
            evidence,
            result,
            &reference,
            policy(),
            &mut FinalizerScratch::new(),
        )
        .unwrap()
        .0
        .into_record()
    };
    let before = capture(false);
    assert_eq!(
        before.all_best.as_ref().unwrap().endpoint_boundaries,
        [Some(0), None]
    );
    assert!(matches!(
        before.molecule_key(MoleculeGroupingPolicy::Coordinate),
        MoleculeKeyDerivability::Complete(_)
    ));

    let after = capture(true);
    assert_eq!(before.all_best, after.all_best);
    assert_eq!(before.representative, after.representative);
    assert_eq!(
        before.molecule_key(MoleculeGroupingPolicy::Coordinate),
        after.molecule_key(MoleculeGroupingPolicy::Coordinate)
    );
    let confidence = after.correspondence_confidence();
    for raw in &after.all_best.as_ref().unwrap().raw_reference {
        assert!(confidence.acceptance(raw).is_some());
        assert!(confidence.methylation_acceptance(raw).is_none());
    }
}

#[test]
fn representative_retains_match_insertion_and_deletion_geometry() {
    let first = EvidenceAtom::single(RawObservationId::new(ReadRole::R1, 0));
    let inserted_a = EvidenceAtom::single(RawObservationId::new(ReadRole::R1, 1));
    let inserted_b = EvidenceAtom::single(RawObservationId::new(ReadRole::R1, 2));
    let detailed = DetailedPlacement {
        score: 7,
        relation: FragmentRelation::SingleEnd,
        query_only_insertions: Vec::new(),
        segments: vec![vec![DetailedPiece {
            span: Some(CanonicalSpan {
                contig: 1,
                start: 10,
                end: 12,
                orientation: GenomicOrientation::Forward,
            }),
            score: 7,
            columns: vec![
                FinalizedColumn {
                    atom: Some(first),
                    reference_coordinate: Some(10),
                    event: BaseEvent::Exact,
                },
                FinalizedColumn {
                    atom: Some(inserted_a),
                    reference_coordinate: None,
                    event: BaseEvent::Insertion,
                },
                FinalizedColumn {
                    atom: Some(inserted_b),
                    reference_coordinate: None,
                    event: BaseEvent::Insertion,
                },
                FinalizedColumn {
                    atom: None,
                    reference_coordinate: Some(11),
                    event: BaseEvent::Deletion,
                },
            ],
            common_correspondence: vec![(first, Some(10)), (inserted_a, None), (inserted_b, None)],
            chemistry: Some(ComparisonPolicy::Dna),
        }]],
        transitions: Vec::new(),
    };

    let (representative, aligned_atoms) = build_representative(detailed, &mut []);
    assert_eq!(aligned_atoms, 1);
    assert_eq!(
        representative.segments[0].columns,
        vec![
            (Some(raw_atom(first)), Some(10)),
            (Some(raw_atom(inserted_a)), None),
            (Some(raw_atom(inserted_b)), None),
            (None, Some(11)),
        ]
    );
}
