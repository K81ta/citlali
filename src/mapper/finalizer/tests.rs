use super::*;
use crate::fragment::{adapters::MateAdapter, FragmentInterpretation, FragmentInterpreter};
use crate::fragment_record::{
    AnalysisMode, ComponentAssignment, ComponentAssignmentPiece, ComponentConfidence,
    ComponentMapqEvidence, ComponentRawInterval, MapqEvidence, MoleculeGroupingPolicy, MoleculeKey,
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
        state_dependent: Vec::new(),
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
        let (captured, _) = finalize_fragment(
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

/// Map AATT to AA and TT of AATCTT. The first T can be placed at reference 2
/// or 4 at the same score.
fn finalize_ambiguous_junction(comparison: ComparisonPolicy) -> FragmentRecord {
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
    .0
    .into_record()
}

fn certain_coordinates(record: &FragmentRecord) -> Vec<Option<u64>> {
    let common = record.all_best.as_ref().unwrap();
    let raw_reference = common.raw_reference.iter();
    raw_reference.map(|raw| raw.reference_coordinate).collect()
}

#[test]
fn equal_junction_extension_retains_topology_but_not_its_ambiguous_atom() {
    for conversion in [MethConversion::C2T, MethConversion::G2A] {
        let record = finalize_ambiguous_junction(ComparisonPolicy::Meth(conversion));
        // The representative displays 4 but common evidence must not claim it.
        let representative = record.representative.as_ref().unwrap();
        assert_eq!(representative.segments[1].columns[0].1, Some(4));
        assert_eq!(
            certain_coordinates(&record),
            [Some(0), Some(1), None, Some(5)]
        );
        assert_eq!(
            record.all_best.as_ref().unwrap().endpoint_boundaries,
            [Some(0), None]
        );
        assert_eq!(
            representative.transitions,
            [SegmentTransitionKind::ObservedSplit]
        );
    }
}

#[test]
fn dna_mode_skips_the_masks_without_changing_the_alignment_or_the_duplicate_key() {
    let dna = finalize_ambiguous_junction(ComparisonPolicy::Dna);
    assert_eq!(
        certain_coordinates(&dna),
        [Some(0), Some(1), Some(4), Some(5)]
    );

    // BAM records are projected from the representative alignment.
    let meth = finalize_ambiguous_junction(ComparisonPolicy::Meth(MethConversion::C2T));
    let (shown, masked) = (dna.representative.as_ref(), meth.representative.as_ref());
    assert_eq!(shown.unwrap().segments, masked.unwrap().segments);
    assert_eq!(shown.unwrap().transitions, masked.unwrap().transitions);

    // Withholding the base, as the masks did, gives the same key.
    let key = dna.molecule_key(MoleculeGroupingPolicy::Coordinate);
    assert!(matches!(key, MoleculeKeyDerivability::Complete(_)));
    let mut withheld = dna.clone();
    let raw = &mut withheld.all_best.as_mut().unwrap().raw_reference[2];
    (raw.contig_id, raw.reference_coordinate) = (None, None);
    (raw.orientation, raw.chemistry) = (None, None);
    assert_eq!(
        withheld.molecule_key(MoleculeGroupingPolicy::Coordinate),
        key
    );
}

#[test]
fn masked_five_prime_endpoint_is_not_replaced_by_an_interior_base() {
    let sequence = b"CGATAA";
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
        result.state_dependent = vec![state_dependent];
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

    let after = capture(true);
    let common = after.all_best.as_ref().unwrap();
    assert_eq!(common.endpoint_boundaries, [None, None]);
    assert_eq!(common.raw_reference[0].reference_coordinate, None);
    assert_eq!(common.raw_reference[1].reference_coordinate, Some(1));
    assert_eq!(before.representative, after.representative);
    let key = before.molecule_key(MoleculeGroupingPolicy::Coordinate);
    assert!(matches!(key, MoleculeKeyDerivability::Complete(_)));
    assert_eq!(after.molecule_key(MoleculeGroupingPolicy::Coordinate), key);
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
            optimal_columns: None,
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
    let (captured, _) = finalize_fragment(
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
    let columns = record.representative.unwrap().segments[0]
        .columns
        .iter()
        .map(|(atom, coordinate)| {
            let atom = atom.map(|atom| {
                let raw = atom.observations().next().unwrap();
                let raw_offset = (raw.raw_offset as usize).checked_sub(skipped);
                raw_offset
                    .filter(|&raw_offset| raw.role == ReadRole::R1 && raw_offset < n)
                    .map(offset)
            });
            (atom, *coordinate)
        })
        // Leave out the clipped bases.
        .filter(|(atom, _)| *atom != Some(None))
        .map(|(atom, coordinate)| (atom.flatten(), coordinate))
        .collect();
    let common = record.all_best.unwrap().raw_reference;
    let certain = (0..n)
        .map(|atom| {
            let key = RawObservationKey {
                role: ReadRole::R1,
                raw_offset: (skipped + offset(atom)) as u64,
            };
            let i = common.binary_search_by_key(&key, |r| r.raw).unwrap();
            common[i].reference_coordinate
        })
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
                ComparisonPolicy::Dna,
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
                ComparisonPolicy::Dna,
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
                    ComparisonPolicy::Dna,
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
