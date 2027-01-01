use super::*;
use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
use crate::input::{FastqInput, InputReader};
use crate::search::{SearchIndex, SearchSpace};

const MATCH: AlignedOp = AlignedOp::Match { certain: true };

pub(super) fn pair(template: &[u8], length: usize, errors: &[usize]) -> crate::input::InputBatch {
    let mut mate: Vec<_> = template
        .iter()
        .rev()
        .take(length)
        .copied()
        .map(crate::output::complement_base)
        .collect();
    let mut quality = vec![b'I'; length];
    for &i in errors {
        mate[i] = crate::output::complement_base(mate[i]);
        quality[i] = b'!' + 18;
    }
    input_pair([
        (&template[..length], &vec![b'I'; length]),
        (&mate, &quality),
    ])
}

fn input_pair(reads: [(&[u8], &[u8]); 2]) -> crate::input::InputBatch {
    let dir = tempfile::tempdir().unwrap();
    let paths = ["r1", "r2"].map(|name| dir.path().join(name));
    for (i, (bases, q)) in reads.into_iter().enumerate() {
        std::fs::write(&paths[i], [b"@x\n", bases, b"\n+\n", q, b"\n"].concat()).unwrap();
    }
    InputReader::new(vec![FastqInput::paired(&paths[0], &paths[1])], 4096)
        .unwrap()
        .next_batch()
        .unwrap()
        .unwrap()
}

pub(super) const TEMPLATE: &[u8] = b"CGTTGAGCGACCATAAGATCCCACGAGTTAAAGTAATCGTCGGACTTTCGTGTGTGTCTACCTTGTACAGAAACTAAAGGCCAGGTATAGTTCAGCTAGGTAAGGGCTTAGCGATTCGCGGCTACATGTAGAAGTCACTACCGATCATATAGTTTGCAGA";

#[test]
fn masked_spans_follow_the_original_cycles_through_touching_and_separated_ends() {
    use crate::fragment::End3p;
    let batch = pair(TEMPLATE, 70, &[]);
    let raw = batch.fragment(0).unwrap();
    for primers in [[0, 0], [3, 7], [70, 0], [0, 70], [70, 70]] {
        let interpreter = FragmentInterpreter::new([MateAdapter::None; 2])
            .with_primer_lengths(primers)
            .with_trim_lengths_3p([4, 6], End3p::Read);
        for length in [85, 129, 130, 131, 160] {
            let mut interpretation = interpreter.interpret(raw);
            interpretation.take_provisional_dna();
            let interpretation = interpretation.with_reference_length(length);
            let evidence = FragmentEvidenceView::new(raw, &interpretation);
            let mask = evidence.mapping_mask();
            let expected: Vec<_> = evidence
                .observations_at(length)
                .filter_map(|(pos, offsets)| {
                    let raw = ReadRole::ALL.map(|role| {
                        offsets[role.index()]
                            .filter(|&x| mask.retains(role, x as u64))
                            .map(|x| x as u32)
                    });
                    (raw != [None, None]).then_some((pos, raw))
                })
                .collect();
            let job = Job::new(raw, interpretation);
            let runs: Vec<_> = expected.chunk_by(|a, b| a.0 + 1 == b.0).collect();
            assert_eq!(job.parts.len(), runs.len());
            for (part, run) in job.parts.iter().zip(&runs) {
                assert_eq!(part.joint.is_some(), runs.len() == 1);
                assert!(part.raw.iter().copied().eq(run.iter().map(|x| x.1)));
            }
        }
    }
}

#[test]
fn only_terminal_zero_quality_unknowns_leave_the_open_spans() {
    let batch = input_pair([(b"NNANCGNN", b"!!I!II!I"), (b"NNNGNNNN", b"!!!I!!!!")]);
    let raw = batch.fragment(0).unwrap();
    let job = Job::new(
        raw,
        FragmentInterpreter::new([MateAdapter::None; 2]).interpret(raw),
    );
    let [a, b] = job.parts.as_slice() else {
        panic!()
    };
    assert_eq!(a.bases, b"ANCGNN");
    assert_eq!(a.phred, [40, 0, 40, 40, 0, 40]);
    assert!(a.raw.iter().copied().eq((2..8).map(|i| [Some(i), None])));
    assert_eq!(b.bases, b"C");
    assert_eq!(b.raw, [[None, Some(3)]]);
}

#[test]
fn clipped_projections_across_a_contig_boundary_remain_distinct() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("idx");
    let fasta = dir.path().join("ref.fa");
    std::fs::write(&fasta, b">a\nACGTACGT\n>b\nACGTACGT\n").unwrap();
    crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    // Adjacent seeds can project to the same global start. The projected
    // prefix of the second hit is clipped before the start of contig b.
    let anchor = |contig| seeds::Anchor {
        start: reference.contigs()[1].base_offset as i64 - 4,
        contig,
        part: 0,
        arm: Arm {
            orientation: GenomicOrientation::Forward,
            chemistry: ChemistryComparison::Dna,
        },
        support: 1,
        #[cfg(feature = "diagnostics")]
        seed: trace::Support::Primary([0, 1]),
    };
    assert_ne!(
        anchor(0).location(&reference),
        anchor(1).location(&reference)
    );
}

fn with_dna<T>(genome: &[u8], run: impl FnOnce(MapperRunContext<'_>) -> T) -> T {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("idx");
    let fasta = dir.path().join("ref.fa");
    std::fs::write(&fasta, genome).unwrap();
    crate::reference::prepare_reference(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let index = SearchIndex::open(&root, SearchSpace::Dna, &reference).unwrap();
    let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
    let ctx = MapperRunContext {
        reference: &reference,
        index: &[index],
        mode: AnalysisMode::Dna,
        interpreter,
    };
    run(ctx)
}

fn template_winner(genome: &[u8]) -> emit::Hypothesis {
    with_dna(genome, |ctx| {
        let batch = pair(TEMPLATE, 75, &[]);
        let raw = batch.fragment(0).unwrap();
        let mut job = Job::new(raw, ctx.interpreter.interpret(raw));
        Pipeline::default()
            .search(std::slice::from_mut(&mut job), ctx)
            .unwrap();
        let result = Pipeline::default()
            .solve(&mut job, ctx, 50, &mut Events::default())
            .unwrap();
        result.hits.into_iter().next().unwrap()
    })
}

#[test]
fn a_terminal_no_call_cannot_break_a_tie_between_overlap_and_separation() {
    let shared = &TEMPLATE[..132];
    let right: Vec<_> = shared[62..]
        .iter()
        .rev()
        .copied()
        .map(crate::output::complement_base)
        .collect();
    let fasta = [
        b">overlap\n".as_slice(),
        shared,
        b"\n>apart\n",
        &shared[..70],
        b"TGACGCAGATTA",
        &shared[62..],
        b"\n",
    ]
    .concat();
    with_dna(&fasta, |ctx| {
        for (first, quality, expected) in
            [(shared[0], b'I', 280), (b'N', b'#', 278), (b'N', b'!', 278)]
        {
            let mut left = shared[..70].to_vec();
            left[0] = first;
            let mut q = [b'I'; 70];
            q[0] = quality;
            let batch = input_pair([(&left, &q), (&right, &[b'I'; 70])]);
            let raw = batch.fragment(0).unwrap();
            let mut jobs = [(); 2].map(|_| Job::new(raw, ctx.interpreter.interpret(raw)));
            let mut pipeline = Pipeline::default();
            pipeline.search(&mut jobs, ctx).unwrap();
            let [mut scoring, capture] = jobs;
            let choices = pipeline
                .solve(&mut scoring, ctx, 50, &mut Events::default())
                .unwrap();
            for contig in [0, 1] {
                let best = choices
                    .hits
                    .iter()
                    .filter(|h| h.sources.len() == 1 && h.sources[0].contig_id == contig)
                    .map(|h| h.score)
                    .max();
                assert_eq!(best, Some(expected));
            }
            let hit = pipeline
                .finish(capture, ctx, 50, &mut Events::default())
                .unwrap();
            assert_eq!(hit.as_record().mapq, 0);
            assert!(hit.as_record().sources.is_empty());
        }
    });
}

#[test]
fn weaker_legal_pairs_leave_room_for_support_in_either_contig_order() {
    let mut weak = TEMPLATE.to_vec();
    weak[5] = crate::output::complement_base(weak[5]);
    for first in [false, true] {
        let target = if first { 0 } else { 36 };
        let mut genome = Vec::new();
        for i in 0..=36 {
            genome.extend(format!(">copy{i}\n").bytes());
            genome.extend(if i == target { TEMPLATE } else { &weak });
            genome.push(b'\n');
        }
        let winner = template_winner(&genome);
        assert_eq!(winner.score, 300);
        assert_eq!(winner.sources[0].contig_id, target as u64);
    }
}

#[test]
fn strong_distant_spans_compete_before_dense_nearby_pairs_fill_the_budget() {
    let mut decoy = TEMPLATE.to_vec();
    // Both nearby spans have usable seeds but are weaker than the two
    // exact spans after paying the full cost of a change of source.
    for i in [5, 12, 42, 50, 64] {
        for j in [i, TEMPLATE.len() - 1 - i] {
            decoy[j] = crate::output::complement_base(decoy[j]);
        }
    }
    let mut genome = Vec::new();
    for i in 0..seeds::capacity() + 1 {
        genome.extend(format!(">decoy{i}\n").bytes());
        genome.extend(&decoy);
        genome.push(b'\n');
    }
    let origins = [
        b">left\n".as_slice(),
        &TEMPLATE[..75],
        b"\n>right\n",
        &TEMPLATE[TEMPLATE.len() - 75..],
        b"\n",
    ]
    .concat();
    for prefix in [true, false] {
        let reference = if prefix {
            [&origins[..], &genome].concat()
        } else {
            [&genome[..], &origins].concat()
        };
        let winner = template_winner(&reference);
        let first = if prefix {
            0
        } else {
            seeds::capacity() as u64 + 1
        };
        let sites = winner
            .sources
            .iter()
            .map(|s| s.contig_id)
            .collect::<Vec<_>>();
        assert_eq!(sites, [first, first + 1]);
    }
}

#[test]
fn a_change_of_source_preserves_conversion_in_fragment_order() {
    let (left, right) = TEMPLATE.split_at(80);
    let reversed = right
        .iter()
        .rev()
        .copied()
        .map(crate::output::complement_base)
        .collect::<Vec<_>>();
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("idx");
    let fasta = dir.path().join("ref.fa");
    std::fs::write(
        &fasta,
        [b">a\n".as_slice(), left, b"\n>b\n", &reversed, b"\n"].concat(),
    )
    .unwrap();
    crate::reference::prepare_reference(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let indexes = [SearchSpace::C2t, SearchSpace::G2a]
        .map(|s| SearchIndex::open(&root, s, &reference).unwrap());
    let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
    let ctx = MapperRunContext {
        reference: &reference,
        index: &indexes,
        mode: AnalysisMode::Meth,
        interpreter,
    };
    // A change of origin across an unobserved interval costs the common
    // minimum on this small reference, without a within-read junction.
    let perfect = 300 - 24;
    for mixed in [false, true] {
        let template = TEMPLATE
            .iter()
            .enumerate()
            .map(|(i, &base)| match (mixed && i >= left.len(), base) {
                (false, b'C') => b'T',
                (true, b'G') => b'A',
                _ => base,
            })
            .collect::<Vec<_>>();
        let batch = pair(&template, 75, &[]);
        let raw = batch.fragment(0).unwrap();
        let mut job = Job::new(raw, interpreter.interpret_meth(raw));
        let mut pipeline = Pipeline::default();
        pipeline
            .search(std::slice::from_mut(&mut job), ctx)
            .unwrap();
        let result = pipeline
            .solve(&mut job, ctx, 1000, &mut Events::default())
            .unwrap();
        let best = &result.hits[0];
        if mixed {
            assert!(best.score < perfect);
        } else {
            assert_eq!(best.score, perfect);
            assert_eq!(best.sources.len(), 2);
            assert_ne!(best.sources[0].chemistry, best.sources[1].chemistry);
        }
        let rivals = result.product.iter().flat_map(pairs::Product::rivals);
        for h in result.hits.into_iter().chain(rivals) {
            assert!(h
                .sources
                .windows(2)
                .all(|ab| source_arm(&ab[0]).original_conversion()
                    == source_arm(&ab[1]).original_conversion()));
        }
    }
}

#[test]
fn a_shared_deletion_competes_with_a_low_quality_substitution() {
    check_deletion_competition(false);
}

#[test]
fn reversing_w_and_d_preserves_both_single_and_shared_deletion_rivals() {
    check_deletion_competition(true);
}

fn check_deletion_competition(reversed: bool) {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("idx");
    let fasta = dir.path().join("ref.fa");
    let l = b"AGGA".repeat(5);
    let r = b"GGGA".repeat(5);
    let read = [l.as_slice(), b"T", &r].concat();
    let mate: Vec<_> = read
        .iter()
        .rev()
        .copied()
        .map(crate::output::complement_base)
        .collect();
    let w = [b">W\n".as_slice(), &l, b"G", &r, b"\n"].concat();
    let d = [b">D\n".as_slice(), &l, b"GT", &r, b"\n"].concat();
    let contigs = if reversed { [d, w] } else { [w, d] };
    std::fs::write(&fasta, contigs.concat()).unwrap();
    crate::reference::prepare_reference(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let indexes = [SearchSpace::C2t, SearchSpace::G2a]
        .map(|space| SearchIndex::open(&root, space, &reference).unwrap());
    for paired in [false, true] {
        let adapter = b"ACGTACGT";
        let interpreter = FragmentInterpreter::new(
            [if paired {
                MateAdapter::Sequence(adapter)
            } else {
                MateAdapter::None
            }; 2],
        );
        let ctx = MapperRunContext {
            reference: &reference,
            index: &indexes,
            mode: AnalysisMode::MethDirectional,
            interpreter,
        };
        let paths = ["r1", "r2"].map(|s| dir.path().join(s));
        for (path, seq) in paths.iter().zip([&read, &mate]) {
            let mut quality = vec![b'I'; 41];
            quality[20] = b'+'; // Q10
            let tail = if paired { adapter.as_slice() } else { &[] };
            quality.resize(41 + tail.len(), b'!');
            std::fs::write(
                path,
                [b"@x\n".as_slice(), seq, tail, b"\n+\n", &quality, b"\n"].concat(),
            )
            .unwrap();
        }
        let input = if paired {
            FastqInput::paired(&paths[0], &paths[1])
        } else {
            FastqInput::single(&paths[0])
        };
        let batch = InputReader::new(vec![input], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();
        let mut job = Job::new(raw, interpreter.interpret_meth(raw));
        let mut pipeline = Pipeline::default();
        pipeline
            .search(std::slice::from_mut(&mut job), ctx)
            .unwrap();
        let mut events = Events::default();
        let result = pipeline.solve(&mut job, ctx, 500, &mut events).unwrap();
        let scores = [0, 1].map(|id| {
            let id = if reversed { 1 - id } else { id };
            result
                .hits
                .iter()
                .filter(|h| h.sources[0].contig_id == id)
                .map(|h| h.score)
                .max()
        });
        assert_eq!(
            scores,
            if paired {
                [Some(156); 2]
            } else {
                [Some(78), Some(74)]
            }
        );
        let record = pipeline.finish(job, ctx, 500, &mut events).unwrap();
        // Both competitors were measured. Neither identifies a common
        // coordinate, including the single-read case with a small margin.
        let measured = record.evidence().fragment.unwrap();
        assert_eq!(measured.mapq(paired), if paired { 0 } else { 8 });
        assert!(record.as_record().sources.is_empty());
        assert_eq!(record.as_record().mapq, 0);
    }
}

#[test]
fn a_near_copy_cannot_hide_the_indel_on_one_side_of_a_fragment() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("idx");
    let fasta = dir.path().join("ref.fa");
    let mut state = 12345_u64;
    let target: Vec<_> = (0..400)
        .map(|_| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            b"ACGT"[(state >> 60) as usize & 3]
        })
        .collect();
    // The true copy needs one deletion. The other has the deletion
    // in the reference, but disagrees with one base on each end.
    let mut molecule = target.clone();
    molecule.remove(40);
    let mut decoy = molecule.clone();
    for i in [100, 300] {
        decoy[i] = match decoy[i] {
            b'A' | b'G' => b'C',
            b'C' => b'A',
            _ => b'G',
        };
    }
    // Price a change of origin above the competition window, without
    // adding any other matching keys to this two-copy reference.
    let mut genome = [
        b">target\n".as_slice(),
        &target,
        b"\n>decoy\n",
        &decoy,
        b"\n>pad\n",
    ]
    .concat();
    genome.extend(std::iter::repeat_n(b'N', 1_500_000));
    genome.push(b'\n');
    std::fs::write(&fasta, genome).unwrap();
    crate::reference::prepare_reference(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let index = SearchSpace::ALL.map(|s| SearchIndex::open(&root, s, &reference).unwrap());
    let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
    let ctx = MapperRunContext {
        reference: &reference,
        index: &index,
        mode: AnalysisMode::MethDirectional,
        interpreter,
    };
    let batch = pair(&molecule, 125, &[]);
    let raw = batch.fragment(0).unwrap();
    let mut job = Job::new(raw, interpreter.interpret_meth(raw));
    let mut pipeline = Pipeline::default();
    pipeline
        .search(std::slice::from_mut(&mut job), ctx)
        .unwrap();
    let result = pipeline
        .solve(&mut job, ctx, 1000, &mut Events::default())
        .unwrap();
    let best = &result.hits[0];
    assert_eq!(best.sources.len(), 1);
    assert_eq!(
        best.sources[0].contig_id, 0,
        "fragment score {}",
        best.score
    );
    let path = &best.sources[0].intervals;
    assert!(path
        .iter()
        .any(|i| i.op == AlignedOp::Deletion && i.length == 1));
    for mate in 0..2 {
        let observed = path.iter().filter(|i| i.read_start[mate].is_some());
        assert_eq!(observed.map(|i| i.length).sum::<u32>(), 125);
    }
}

#[test]
fn a_discovered_deletion_competes_with_an_isolated_substitution() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("idx");
    let fasta = dir.path().join("ref.fa");
    let query = [&TEMPLATE[..140], &[b'A'; 10], &[b'G'; 10]].concat();
    let target = [&query[..140], b"C", &query[140..]].concat();
    let mut decoy = query.clone();
    assert_eq!(decoy[40], b'C');
    decoy[40] = b'A';
    std::fs::write(
        &fasta,
        [
            b">target\n".as_slice(),
            &target,
            b"\n>decoy\n",
            &decoy,
            b"\n",
        ]
        .concat(),
    )
    .unwrap();
    crate::reference::prepare_reference(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let indexes =
        SearchSpace::ALL.map(|space| SearchIndex::open(&root, space, &reference).unwrap());
    let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
    let path = dir.path().join("single.fq");
    std::fs::write(
        &path,
        [
            b"@single\n".as_slice(),
            &query,
            b"\n+\n",
            &[b'I'; 160],
            b"\n",
        ]
        .concat(),
    )
    .unwrap();
    let batch = InputReader::new(vec![FastqInput::single(path)], 4096)
        .unwrap()
        .next_batch()
        .unwrap()
        .unwrap();
    for mode in [AnalysisMode::MethDirectional, AnalysisMode::Dna] {
        let ctx = MapperRunContext {
            reference: &reference,
            index: &indexes,
            mode,
            interpreter,
        };
        let raw = batch.fragment(0).unwrap();
        let mut job = Job::new(raw, interpreter.interpret(raw));
        let mut pipeline = Pipeline::default();
        pipeline
            .search(std::slice::from_mut(&mut job), ctx)
            .unwrap();
        let mut events = Events::default();
        let choices = pipeline.solve(&mut job, ctx, 500, &mut events).unwrap();

        for id in [0, 1] {
            assert!(choices
                .hits
                .iter()
                .any(|h| h.score == 312 && h.sources[0].contig_id == id));
        }
        let record = pipeline.finish(job, ctx, 500, &mut events).unwrap();
        let ev = record.evidence().fragment.unwrap();
        assert_eq!(ev.best_competitor_score, Some(ev.best_score));
        assert!(record.as_record().sources.is_empty());
        assert_eq!(record.as_record().mapq, 0);
        if mode == AnalysisMode::Dna {
            let paired = pair(&query, 115, &[48, 57, 65]);
            let raw = paired.fragment(0).unwrap();
            let mut job = Job::new(raw, interpreter.interpret(raw));
            assert!(job.open.is_some());
            assert_eq!(job.parts[0].bases, query);
            pipeline
                .search(std::slice::from_mut(&mut job), ctx)
                .unwrap();
            let result = pipeline.solve(&mut job, ctx, 500, &mut events).unwrap();
            assert!(events.alternative_geometry);
            assert_eq!(result.hits[0].score, result.hits[1].score);
        }
    }
}

#[test]
fn a_perfect_representative_cannot_discard_informative_raw_tails() {
    // Earlier cycles select opposite halves of the shared repeat.
    // The short mosaic exists exactly once, while each full mate
    // identifies a different end of the long concordant insert.
    let repeat = &TEMPLATE[..80];
    let mut left = repeat.to_vec();
    let mut right = repeat.to_vec();
    left[60] = crate::output::complement_base(left[60]);
    right[20] = crate::output::complement_base(right[20]);
    let long = [left.as_slice(), &TEMPLATE[50..], &right].concat();
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("idx");
    let fasta = dir.path().join("genome.fa");
    std::fs::write(
        &fasta,
        [b">short\n".as_slice(), repeat, b"\n>long\n", &long, b"\n"].concat(),
    )
    .unwrap();
    crate::reference::prepare_reference(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let indexes =
        SearchSpace::ALL.map(|space| SearchIndex::open(&root, space, &reference).unwrap());
    let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
    let batch = pair(&long, 115, &[]);
    let raw = batch.fragment(0).unwrap();
    for mode in [AnalysisMode::MethDirectional, AnalysisMode::Dna] {
        let ctx = MapperRunContext {
            reference: &reference,
            index: &indexes,
            mode,
            interpreter,
        };
        let mut job = Job::new(
            raw,
            if mode == AnalysisMode::Dna {
                interpreter.interpret(raw)
            } else {
                interpreter.interpret_meth(raw)
            },
        );
        assert_eq!(&job.parts[0].bases[35..115], repeat);
        let mut pipeline = Pipeline::default();
        pipeline
            .search(std::slice::from_mut(&mut job), ctx)
            .unwrap();
        let mut events = Events::default();

        let found = pipeline.solve(&mut job, ctx, 500, &mut events).unwrap();
        assert_eq!(found.hits[0].score, 4 * 115);
        assert!(found
            .hits
            .iter()
            .filter(|h| h.overlap_length() == Some(repeat.len()))
            .all(|h| h.score < found.hits[0].score));
        // Measure the short projection in isolation. It may already have
        // fallen outside the competition window of the complete pair.
        let anchors = job
            .anchors
            .iter()
            .copied()
            .filter(|a| a.part == 0 && a.contig == 0)
            .collect::<Vec<_>>();
        assert!(!anchors.is_empty());
        let [short, ..] = pipeline.align(&job, &anchors, ctx, 500, &mut Events::default());
        // A placement restricted to the short contig must still pay for
        // the two disagreements and both missing tails. Partial and split
        // placements on the long contig can now explain additional cycles,
        // but none may beat the complete separated pair.
        let restricted = short
            .hits
            .iter()
            .find(|h| h.sources.len() == 1 && h.sources[0].contig_id == 0)
            .unwrap();
        assert_eq!(restricted.score, 2 * 160 - 2 * 8 - 2 * residual::CLIP_OPEN);
        assert!(short.hits[0].score <= found.hits[0].score - crate::mapper::mapq::SATURATING_GAP);
        let record = pipeline.finish(job, ctx, 500, &mut events).unwrap();
        assert!(events.alternative_geometry);
        assert_eq!(
            record.evidence().fragment.as_ref().unwrap().best_score,
            crate::mapper::mapq::fixed_score(4 * 115)
        );
        let record = record.as_record();
        assert_eq!(record.physical.fragment_length, None);
        assert_eq!(record.sources[0].contig_id, 1);
        assert_eq!(record.sources[0].reference_range(), 0..long.len() as u64);
    }
}

#[test]
fn a_fully_trimmed_direct_overlap_has_no_search_or_retry() {
    let batch = pair(TEMPLATE, 115, &[]);
    let raw = batch.fragment(0).unwrap();
    let interpreter =
        FragmentInterpreter::new([MateAdapter::None; 2]).with_primer_lengths([115; 2]);
    let direct = interpreter.interpret_meth(raw);
    assert!(direct.without_direct_overlap().is_some());
    let job = Job::new(raw, direct);
    assert!(job.parts.is_empty() && job.open.is_none());
}

#[test]
fn long_queries_verify_every_tile_in_both_orientations() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("idx");
    let path = dir.path().join("ref.fa");
    let mut seed = 565_u64;
    let genome: Vec<_> = (0..1800)
        .map(|_| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(seed >> 32) as usize % 4]
        })
        .collect();
    std::fs::write(&path, [b">x\n".as_slice(), &genome, b"\n"].concat()).unwrap();
    crate::reference::prepare_reference(&path, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let indexes =
        SearchSpace::ALL.map(|space| SearchIndex::open(&root, space, &reference).unwrap());
    for mode in [
        AnalysisMode::Dna,
        AnalysisMode::MethDirectional,
        AnalysisMode::Meth,
    ] {
        let ctx = MapperRunContext {
            reference: &reference,
            index: &indexes,
            mode,
            interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
        };
        for n in [MAX_BASES + 1, 2 * MAX_BASES + 7, 1500] {
            for reverse in [false, true] {
                let mut bases = genome[55..55 + n].to_vec();
                if reverse {
                    bases.reverse();
                    for b in &mut bases {
                        *b = crate::output::complement_base(*b);
                    }
                }
                if mode != AnalysisMode::Dna {
                    for b in &mut bases {
                        if *b == b'C' {
                            *b = b'T';
                        }
                    }
                }
                bases[n - 1] = if matches!(bases[n - 1], b'A' | b'G') {
                    b'T'
                } else {
                    b'A'
                };
                let input = dir.path().join("long.fq");
                std::fs::write(
                    &input,
                    [
                        b"@read\n".as_slice(),
                        &bases,
                        b"\n+\n",
                        &vec![b'I'; n],
                        b"\n",
                    ]
                    .concat(),
                )
                .unwrap();
                let batch = InputReader::new(vec![FastqInput::single(input)], 4096)
                    .unwrap()
                    .next_batch()
                    .unwrap()
                    .unwrap();
                let raw = batch.fragment(0).unwrap();
                let mut job = Job::new(raw, ctx.interpreter.interpret(raw));
                let mut pipeline = Pipeline::default();
                pipeline
                    .search(std::slice::from_mut(&mut job), ctx)
                    .unwrap();
                let result = pipeline
                    .solve(&mut job, ctx, 1000, &mut Events::default())
                    .unwrap();
                let hit = &result.hits[0];
                assert_eq!(hit.sources[0].reference_range(), 55..55 + n as u64);
                assert_eq!(
                    hit.sources[0].orientation == GenomicOrientation::Reverse,
                    reverse
                );
                assert_eq!(hit.score, 2 * n as i32 - 8);
            }
        }
    }
}

#[test]
fn overlap_uses_conversion_aware_support_and_the_better_cycle_without_rewriting_reads() {
    let temp = tempfile::tempdir().unwrap();
    let bases = b"ACAGCTCCTAGGATGTACTAGGTAGCACCTGCAATGTACGGATCCGTG";
    let mut other = bases.to_vec();
    for i in [1, 4, 6, 7, 43] {
        other[i] = b'T';
    }
    let reverse: Vec<_> = other
        .iter()
        .rev()
        .copied()
        .map(crate::output::complement_base)
        .collect();
    let files = ["r1", "r2"].map(|name| temp.path().join(name));
    for (i, seq) in [bases.as_slice(), &reverse].into_iter().enumerate() {
        let mut quality = vec![b'I'; bases.len()];
        if i == 0 {
            quality[4] = b'5';
        }
        std::fs::write(
            &files[i],
            [b"@x\n", seq, b"\n+\n", &quality, b"\n"].concat(),
        )
        .unwrap();
    }
    let batch = InputReader::new(vec![FastqInput::paired(&files[0], &files[1])], 4096)
        .unwrap()
        .next_batch()
        .unwrap()
        .unwrap();
    let raw = batch.fragment(0).unwrap();
    let step = FragmentInterpreter::new([MateAdapter::None; 2]).interpret_meth(raw);
    assert_eq!(
        FragmentEvidenceView::new(raw, &step).physical_overlap(),
        Some(bases.len())
    );
    let job = Job::new(raw, step);
    assert_eq!(job.parts[0].bases[4], b'T');
    assert_eq!(job.parts[0].bases[1], b'C');
    assert_eq!(raw.r1().sequence(), bases);
}

#[test]
fn opposing_conversion_is_checked_even_if_cpg_conversion_breaks_its_keys() {
    let dir = tempfile::tempdir().unwrap();
    let reference_path = dir.path().join("idx");
    let fasta = dir.path().join("ref.fa");
    let seq = b"ATCGTATACGAATTCGTCTTCGATATACGAATTTACGATTTATCGATTACGATATTCGATATTCGATTTTACGAT";
    let seq: Vec<_> = seq
        .iter()
        .enumerate()
        .map(|(i, &b)| {
            if b == b'C' && seq.get(i + 1) != Some(&b'G') {
                b'T'
            } else {
                b
            }
        })
        .collect();
    std::fs::write(&fasta, [b">x\n", &seq[..], b"\n"].concat()).unwrap();
    crate::reference::prepare_reference(&fasta, &reference_path).unwrap();
    let reference = CanonicalReference::open(&reference_path).unwrap();
    let indexes = [SearchSpace::C2t, SearchSpace::G2a]
        .map(|space| SearchIndex::open(&reference_path, space, &reference).unwrap());
    let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
    let ctx = MapperRunContext {
        reference: &reference,
        index: &indexes,
        mode: AnalysisMode::Meth,
        interpreter,
    };
    let mut pipeline = Pipeline::default();
    for methylated in [true, false] {
        let read: Vec<_> = seq
            .iter()
            .map(|&b| if !methylated && b == b'C' { b'T' } else { b })
            .collect();
        let path = dir.path().join("r.fq");
        std::fs::write(
            &path,
            [
                b"@read\n",
                &read[..],
                b"\n+\n",
                &vec![b'I'; read.len()],
                b"\n",
            ]
            .concat(),
        )
        .unwrap();
        let batch = InputReader::new(vec![FastqInput::single(path)], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();
        let mut job = Job::new(raw, interpreter.interpret_meth(raw));
        pipeline
            .search(std::slice::from_mut(&mut job), ctx)
            .unwrap();
        let record = pipeline
            .finish(job, ctx, 1000, &mut Events::default())
            .unwrap();
        let r = record.as_record();
        let ev = record.evidence().fragment.unwrap();
        assert_eq!(ev.support_cap, 0);
        assert_eq!(r.mapq, 0);
        assert!(r.sources.is_empty());
    }
}

#[test]
fn opposite_conversion_cannot_change_the_sample_of_a_repetitive_run() {
    // Two exact copies amongst 16,383 near copies with the same prefix.
    // Converting only CpGs removes a long opposite-XR posting list.
    let prefix = b"CGCGGCCGGGTGCGGGCGCGCATGCGTTGCCGGTATCGAGCTCGAACGCG";
    let genome = [prefix.as_slice(), &[b'A'; 38], b"CC"].concat();
    let decoy = [prefix.as_slice(), &[b'A'; 32], &[b'T'; 8], &[b'N'; 32]].concat();
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("idx");
    let fasta = dir.path().join("ref.fa");
    std::fs::write(
        &fasta,
        [
            b">a\n".as_slice(),
            &genome,
            b"\n>e\n",
            &decoy,
            b"\n>b\n",
            &genome,
            b"\n>d\n",
            &decoy.repeat(16_382),
            b"\n",
        ]
        .concat(),
    )
    .unwrap();
    crate::reference::prepare_reference(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let indexes = [SearchSpace::C2t, SearchSpace::G2a]
        .map(|space| SearchIndex::open(&root, space, &reference).unwrap());
    let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
    let ctx = MapperRunContext {
        reference: &reference,
        index: &indexes,
        mode: AnalysisMode::Meth,
        interpreter,
    };
    let mut pipeline = Pipeline::default();
    let [m, u] = [false, true].map(|converted| {
        let mut read = genome.clone();
        read[88..].copy_from_slice(b"TT");
        if converted {
            for i in (0..49).step_by(6) {
                assert_eq!(&read[i..i + 2], b"CG");
                read[i] = b'T';
            }
        }
        let path = dir.path().join("read.fq");
        std::fs::write(
            &path,
            [b"@read\n".as_slice(), &read, b"\n+\n", &[b'I'; 90], b"\n"].concat(),
        )
        .unwrap();
        let batch = InputReader::new(vec![FastqInput::single(path)], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();
        let mut job = Job::new(raw, interpreter.interpret_meth(raw));
        pipeline
            .search(std::slice::from_mut(&mut job), ctx)
            .unwrap();
        let mut result = pipeline
            .solve(&mut job, ctx, 1000, &mut Events::default())
            .unwrap();
        let record = emit::capture(
            &reference,
            FragmentEvidenceView::new(raw, &job.interpretation),
            &mut result.hits,
            std::iter::empty(),
            result.limited,
            None,
        );
        let r = record.as_record();
        let ev = record.evidence().fragment.unwrap();
        assert_eq!(ev.best_competitor_score, Some(ev.best_score));
        assert!(r.search_limited && r.sources.is_empty());
        assert_eq!(r.mapq, 0);
        let starts = job
            .anchors
            .iter()
            .filter(|a| a.arm.original_conversion() == ChemistryComparison::C2T)
            .map(|a| a.start)
            .collect::<Vec<_>>();
        for i in [0, 2] {
            assert!(starts.contains(&(reference.contigs()[i].base_offset as i64)));
        }
        starts
    });
    assert_eq!(m, u);
}

#[test]
fn an_unplaced_run_within_r1_costs_the_same_with_and_without_mate_overlap() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("idx");
    let fasta = dir.path().join("ref.fa");
    let a = &TEMPLATE[..46];
    let repeated = &TEMPLATE[55..155];
    let b = [&TEMPLATE[10..55], repeated, repeated].concat();
    std::fs::write(
        &fasta,
        [b">a\n".as_slice(), a, b"\n>b\n", &b, b"\n"].concat(),
    )
    .unwrap();
    crate::reference::prepare_reference(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let index = SearchIndex::open(&root, SearchSpace::Dna, &reference).unwrap();
    let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
    let ctx = MapperRunContext {
        reference: &reference,
        index: &[index],
        mode: AnalysisMode::Dna,
        interpreter,
    };
    // R1 has two 46-base matches separated by 8 unassigned cycles.
    // R2 matches twice, once sharing the final observation of R1.
    let template = [a, b"TTTTTTTT", &b[..145]].concat();
    let batch = pair(&template, 100, &[]);
    let raw = batch.fragment(0).unwrap();
    let mut job = Job::new(raw, interpreter.interpret(raw));
    let mut p = Pipeline::default();
    p.search(std::slice::from_mut(&mut job), ctx).unwrap();
    let mut result = p.solve(&mut job, ctx, 150, &mut Events::default()).unwrap();
    assert!(!result.limited);
    let evidence = FragmentEvidenceView::new(raw, job.span_interpretation());
    let expected = 2 * (46 + 46 + 100) - residual::global_split(ctx.mode, reference.base_count());
    let mut lengths = Vec::new();
    for path in result
        .hits
        .iter()
        .cloned()
        .chain(result.product.iter().flat_map(pairs::Product::rivals))
    {
        if path.score == expected {
            assert_eq!(path.score, fragment::score(ctx, evidence, &path.sources));
            assert_eq!(path.sources.len(), 2);
            lengths.push(path.overlap_length());
        }
    }
    lengths.sort_unstable();
    assert_eq!(lengths, [None, Some(199)]);
    let record = emit::capture(
        &reference,
        evidence,
        &mut result.hits,
        result.product.iter().flat_map(pairs::Product::rivals),
        result.limited,
        None,
    );
    assert!(record.as_record().equal_best_distinct_identity);
    assert_eq!(record.as_record().mapq, 0);
    let ev = record.evidence().fragment.as_ref().unwrap();
    assert_eq!(ev.best_competitor_score, Some(ev.best_score));
}

#[test]
fn separated_mates_require_compatible_nonoverlapping_spans() {
    for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
        let arm = Arm {
            orientation,
            chemistry: ChemistryComparison::C2T,
        };
        let source = |start| {
            emit::source(
                0,
                arm,
                vec![AlignedInterval {
                    op: MATCH,
                    length: 30,
                    read_start: [Some(0), None],
                    reference_start: start,
                }],
            )
        };
        let left = source(100);
        let agrees = |right: &AlignedSource| {
            if orientation == GenomicOrientation::Forward {
                agreement(&left, right, 10)
            } else {
                agreement(right, &left, 10)
            }
        };
        for start in 99..=142 {
            assert_eq!(agrees(&source(start)), (130..=140).contains(&start));
        }
        let mut right = source(130);
        right.contig_id = 1;
        assert!(!agrees(&right));
        right = source(130);
        right.chemistry = ChemistryComparison::G2A;
        assert!(!agrees(&right));
        right = source(130);
        right.orientation = if orientation == GenomicOrientation::Forward {
            GenomicOrientation::Reverse
        } else {
            GenomicOrientation::Forward
        };
        assert!(!agrees(&right));
    }
}

#[test]
fn ungapped_runs_match_an_explicit_walk_over_every_column() {
    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("reference.fa");
    let root = dir.path().join("idx");
    std::fs::write(&fasta, b">x\nACGTACGTAC\n>y\nGTACGTACGTACG\n").unwrap();
    crate::reference::prepare_reference(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    // R1, both mates and R2 contribute in turn to the joint span.
    let raw = |i: u32| [(i < 8).then_some(i), (i >= 3).then(|| 10 - i)];
    let mut joint = Query::single(11);
    let mut observations = fragment::Joint::new();
    let mut single = Query::single(11);
    for i in 0..11 {
        joint.raw.push(raw(i));
        single.raw.push([Some(i), None]);
        observations.push(
            raw(i),
            (b'A', 30),
            (3..8).contains(&i).then_some((b'A', 30)),
        );
    }
    joint.joint = Some(observations);
    for q in [&joint, &single] {
        for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
            let arm = Arm {
                orientation,
                chemistry: ChemistryComparison::C2T,
            };
            for start in [0, 9, 10, 12, 14] {
                for (a, b) in (0..11).flat_map(|a| (a + 1..=11).map(move |b| (a, b))) {
                    for (c, d) in (a..b).flat_map(|c| (c + 1..=b).map(move |d| (c, d))) {
                        let ops: Vec<_> = (a..b)
                            .map(|i| AlignedOp::Match {
                                certain: (c..d).contains(&i),
                            })
                            .collect();
                        assert_eq!(
                            q.ungapped(&reference, arm, start, a..b, c..d),
                            q.source(&reference, arm, start, a..b, &ops)
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn overlap_projection_preserves_gaps_certainty_and_raw_offsets() {
    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("reference.fa");
    let root = dir.path().join("idx");
    std::fs::write(&fasta, b">x\nACGTACGTACGTACGTACGT\n").unwrap();
    crate::reference::prepare_reference(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let q = Query {
        raw: (0..10).map(|i| [Some(i), Some(9 - i)]).collect(),
        ..Default::default()
    };
    let arm = Arm {
        orientation: GenomicOrientation::Forward,
        chemistry: ChemistryComparison::Dna,
    };
    let project = |certain| {
        let ops = [
            MATCH,
            MATCH,
            AlignedOp::Match { certain },
            AlignedOp::Insertion,
            AlignedOp::Insertion,
            AlignedOp::Deletion,
            MATCH,
        ];
        q.source(&reference, arm, 10, 2..8, &ops).unwrap().intervals
    };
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
        project(false),
        [
            interval(matched(true), 2, Some(2), 10),
            interval(matched(false), 1, Some(4), 12),
            gaps[0],
            gaps[1],
            interval(matched(true), 1, Some(7), 14),
        ]
    );
    assert_eq!(
        project(true),
        [
            interval(matched(true), 3, Some(2), 10),
            gaps[0],
            gaps[1],
            interval(matched(true), 1, Some(7), 14),
        ]
    );
}

#[test]
fn two_measured_mate_clips_never_turn_into_a_self_rival() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("idx");
    let fasta = dir.path().join("ref.fa");
    std::fs::write(&fasta, [b">x\n".as_slice(), TEMPLATE, b"\n"].concat()).unwrap();
    crate::reference::prepare_reference(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let indexes = [SearchSpace::C2t, SearchSpace::G2a]
        .map(|s| SearchIndex::open(&root, s, &reference).unwrap());
    let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
    let ctx = MapperRunContext {
        reference: &reference,
        index: &indexes,
        mode: AnalysisMode::MethDirectional,
        interpreter,
    };
    let end = 113;
    let paths = ["r1", "r2"].map(|s| dir.path().join(s));
    let mut mate: Vec<_> = TEMPLATE[end - 24..end]
        .iter()
        .rev()
        .copied()
        .map(crate::output::complement_base)
        .collect();
    mate[22] = crate::output::complement_base(mate[22]);
    mate.resize(75, b'C');
    let mut qual = [b'I'; 75];
    qual[22] = b'+';
    for (p, b, q) in [
        (&paths[0], &TEMPLATE[..75], &[b'I'; 75]),
        (&paths[1], mate.as_slice(), &qual),
    ] {
        std::fs::write(p, [b"@x\n".as_slice(), b, b"\n+\n", q, b"\n"].concat()).unwrap();
    }
    let batch = InputReader::new(vec![FastqInput::paired(&paths[0], &paths[1])], 4096)
        .unwrap()
        .next_batch()
        .unwrap()
        .unwrap();
    let raw = batch.fragment(0).unwrap();
    let mut job = Job::new(raw, interpreter.interpret(raw));
    let mut p = Pipeline::default();
    p.search(std::slice::from_mut(&mut job), ctx).unwrap();
    let mut result = p.solve(&mut job, ctx, 100, &mut Events::default()).unwrap();
    let h = &result.hits[0];
    let rivals = result
        .product
        .iter()
        .flat_map(pairs::Product::rivals)
        .collect::<Vec<_>>();
    assert!(!rivals.is_empty());
    assert!(rivals.iter().all(|r| !emit::same_identity(h, r)));
    let ev = FragmentEvidenceView::new(raw, job.span_interpretation());
    let mut all = result.hits.clone();
    all.extend(rivals);
    let expected = emit::capture(
        &reference,
        ev,
        &mut all,
        std::iter::empty(),
        result.limited,
        None,
    );
    let actual = emit::capture(
        &reference,
        ev,
        &mut result.hits,
        result.product.iter().flat_map(pairs::Product::rivals),
        result.limited,
        None,
    );
    assert_eq!(expected.as_record(), actual.as_record());
    assert_eq!(expected.evidence().fragment, actual.evidence().fragment);
    assert_eq!(expected.evidence().sources, actual.evidence().sources);
}

#[test]
fn raw_cpg_exchange_preserves_each_conversions_fragment_candidates_and_tie_order() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("idx");
    let fasta = dir.path().join("ref.fa");
    // More tied copies than affine slots. An insertion on the first span
    // makes the selected traceback depend on which bands were admitted.
    let mut genome = Vec::new();
    for i in 0..=align::bands() {
        genome.extend(format!(">copy{i}\n").bytes());
        genome.extend(TEMPLATE);
        genome.push(b'\n');
    }
    std::fs::write(&fasta, genome).unwrap();
    crate::reference::prepare_reference(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let indexes = [SearchSpace::C2t, SearchSpace::G2a]
        .map(|space| SearchIndex::open(&root, space, &reference).unwrap());
    let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
    let ctx = MapperRunContext {
        reference: &reference,
        index: &indexes,
        mode: AnalysisMode::Meth,
        interpreter,
    };
    let mut pipeline = Pipeline::default();
    for xr in [ChemistryComparison::C2T, ChemistryComparison::G2A] {
        let [m, u] = [false, true].map(|converted| {
            let mut molecule = TEMPLATE.to_vec();
            if converted {
                for (i, pair) in TEMPLATE.windows(2).enumerate() {
                    if pair == b"CG" {
                        if xr == ChemistryComparison::C2T {
                            molecule[i] = b'T';
                        } else {
                            molecule[i + 1] = b'A';
                        }
                    }
                }
            }
            molecule.insert(32, b'A');
            let batch = pair(&molecule, 72, &[]);
            let raw = batch.fragment(0).unwrap();
            let mut job = Job::new(raw, interpreter.interpret_meth(raw));
            assert_eq!(job.separated().len(), 2);
            pipeline
                .search(std::slice::from_mut(&mut job), ctx)
                .unwrap();
            let mut events = Events::default();
            let result = pipeline.solve(&mut job, ctx, 100, &mut events).unwrap();
            let anchors = job
                .anchors
                .iter()
                .filter(|a| a.arm.original_conversion() == xr)
                .map(|a| (a.part, a.arm, a.start, a.support))
                .collect::<Vec<_>>();
            let candidates = |h: Hypothesis| {
                (source_arm(&h.sources[0]).original_conversion() == xr)
                    .then_some((h.score, h.sources))
            };
            let ranked = result
                .hits
                .into_iter()
                .filter_map(candidates)
                .collect::<Vec<_>>();
            let rivals = result
                .product
                .iter()
                .flat_map(pairs::Product::rivals)
                .filter_map(candidates)
                .collect::<Vec<_>>();
            assert!(anchors.len() > align::bands());
            assert!(ranked[0]
                .1
                .iter()
                .flat_map(|s| &s.intervals)
                .any(|i| i.op == AlignedOp::Insertion));
            assert!(rivals.iter().any(|r| r.0 == ranked[0].0));
            (anchors, ranked, rivals)
        });
        assert_eq!(m, u);
    }
}

#[test]
fn direction_support_uses_shared_columns_once_and_never_nominates_a_path() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("idx");
    let fasta = dir.path().join("ref.fa");
    let mut genome = [b'A'; 61];
    genome[10] = b'C';
    genome[40..42].copy_from_slice(b"CG");
    std::fs::write(&fasta, [b">x\n".as_slice(), &genome, b"\n"].concat()).unwrap();
    crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
    let ctx = MapperRunContext {
        reference: &reference,
        index: &[],
        mode: AnalysisMode::Meth,
        interpreter,
    };
    let mut sequence = genome.to_vec();
    sequence[40] = b'T'; // neutral CpG shared by both reads
    sequence.remove(30);
    let mut ops = vec![MATCH; 61];
    ops[30] = AlignedOp::Deletion;
    for (base, chemistry, margin) in [
        (b'C', ChemistryComparison::C2T, 0),
        (b'T', ChemistryComparison::C2T, 8),
        (b'T', ChemistryComparison::G2A, -8),
    ] {
        sequence[10] = base;
        let batch = pair(&sequence, 60, &[]);
        let raw = batch.fragment(0).unwrap();
        let interpretation = interpreter.interpret_meth(raw).with_reference_length(60);
        let job = Job::new(raw, interpretation);
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        let arm = Arm {
            orientation: GenomicOrientation::Forward,
            chemistry,
        };
        let source = job.parts[0]
            .source(&reference, arm, 0, 0..60, &ops)
            .unwrap();
        let sources = vec![source];
        let support = fragment::direction_margin(ctx, evidence, &sources);
        assert_eq!(support, margin);
        let mut hits = [Hypothesis::new(
            fragment::score(ctx, evidence, &sources),
            sources,
        )];
        let captured = emit::capture(
            &reference,
            evidence,
            &mut hits,
            std::iter::empty(),
            false,
            Some(ctx),
        );
        let record = captured.as_record();
        use crate::fragment_record::{
            KeyUnavailableReason, MoleculeGroupingPolicy, MoleculeKeyDerivability,
        };
        let key = record.molecule_key(MoleculeGroupingPolicy::Coordinate);
        assert_eq!(record.mapq, if margin > 0 { 17 } else { 0 });
        if margin < 0 {
            assert!(record.sources.is_empty());
            assert!(!record.equal_best_distinct_identity);
            assert_eq!(
                key,
                MoleculeKeyDerivability::Unavailable(KeyUnavailableReason::NoPlacement)
            );
            assert!(captured.evidence().fragment.is_none());
            continue;
        }
        let measured = captured.evidence().fragment.as_ref().unwrap();
        assert!(!record.equal_best_distinct_identity);
        if margin == 0 {
            assert_eq!(measured.support_cap, 0);
            assert!(record.sources.is_empty());
            assert_eq!(
                key,
                MoleculeKeyDerivability::Unavailable(KeyUnavailableReason::NoPlacement)
            );
        } else {
            assert!(matches!(key, MoleculeKeyDerivability::Complete(_)));
            assert_eq!(record.sources[0].chemistry, chemistry);
            assert_eq!(record.sources[0].mapq, record.mapq);
            assert!(!record.sources[0].tied);
            assert!(record.sources[0].acceptance.is_some());
        }
        assert_eq!(measured.observed_competitors, 0);
        assert_eq!(measured.best_competitor_score, None);
    }
}

#[test]
fn independent_conversions_compete_even_when_each_path_identifies_its_chemistry() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("idx");
    let fasta = dir.path().join("ref.fa");
    // The same observed fragment fits one copy under CT and the other
    // under GA. At either copy the other conversion has non-CpG losses.
    let mut ct = TEMPLATE.to_vec();
    let mut ga = TEMPLATE.to_vec();
    for (i, pair) in TEMPLATE.windows(2).enumerate() {
        if pair == b"TT" {
            ct[i] = b'C';
        }
        if pair == b"AA" {
            ga[i + 1] = b'G';
        }
    }
    std::fs::write(
        &fasta,
        [b">ct\n".as_slice(), &ct, b"\n>ga\n", &ga, b"\n"].concat(),
    )
    .unwrap();
    crate::reference::prepare_reference(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let indexes = [SearchSpace::C2t, SearchSpace::G2a]
        .map(|space| SearchIndex::open(&root, space, &reference).unwrap());
    let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
    let batch = pair(TEMPLATE, 72, &[]);
    let raw = batch.fragment(0).unwrap();
    let mut pipeline = Pipeline::default();
    for mode in [
        AnalysisMode::MethDirectional,
        AnalysisMode::MethPbat,
        AnalysisMode::Meth,
    ] {
        let ctx = MapperRunContext {
            reference: &reference,
            index: &indexes,
            mode,
            interpreter,
        };
        let interpretation = interpreter.interpret_meth(raw);
        let mut job = Job::new(raw, interpretation);
        pipeline
            .search(std::slice::from_mut(&mut job), ctx)
            .unwrap();
        let captured = pipeline
            .finish(job, ctx, 100, &mut Events::default())
            .unwrap();
        let record = captured.as_record();
        let ev = captured.evidence().fragment.as_ref().unwrap();
        assert_eq!(ev.best_score, crate::mapper::mapq::fixed_score(4 * 72));
        if mode == AnalysisMode::Meth {
            assert!(ev.support_cap > 0);
            assert_eq!(ev.best_competitor_score, Some(ev.best_score));
            assert_eq!(record.mapq, 0);
            assert!(record.sources.is_empty());
        } else {
            let evidence = FragmentEvidenceView::new(raw, &interpretation);
            assert!(
                fragment::direction_margin(
                    MapperRunContext {
                        mode: AnalysisMode::Meth,
                        ..ctx
                    },
                    evidence,
                    &record.sources
                ) > 0
            );
            let source = &record.sources[0];
            assert_eq!(source.contig_id, u64::from(mode == AnalysisMode::MethPbat));
            assert!(record.mapq > 0 && source.acceptance.is_some());
        }
    }
}

#[test]
fn movable_insertions_and_disputed_breakpoints_do_not_identify_conversion() {
    use crate::fragment_record::{
        KeyUnavailableReason, MoleculeGroupingPolicy, MoleculeKeyDerivability,
    };
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("idx");
    let fasta = dir.path().join("ref.fa");
    let mut genome = [b'A'; 60];
    genome[10] = b'C';
    std::fs::write(&fasta, [b">x\n".as_slice(), &genome, b"\n"].concat()).unwrap();
    crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
    let ctx = MapperRunContext {
        reference: &reference,
        index: &[],
        mode: AnalysisMode::Meth,
        interpreter,
    };
    let arm = Arm {
        orientation: GenomicOrientation::Forward,
        chemistry: ChemistryComparison::C2T,
    };
    // Either C or T can be the inserted base. Also test a fixed insertion
    // with discordant C/T observations, and duplicate nominations with
    // different breakpoint guards.
    for insertion in [Some(10), Some(11), Some(24), None] {
        let mut molecule = genome.to_vec();
        let mut ops = vec![MATCH; genome.len()];
        if insertion != Some(24) {
            molecule[10] = b'T';
        }
        if let Some(i) = insertion {
            molecule.insert(if i == 24 { i } else { 10 }, b'C');
            ops.insert(i, AlignedOp::Insertion);
        }
        let n = molecule.len();
        let batch = if insertion == Some(24) {
            let mut mate: Vec<_> = molecule
                .iter()
                .rev()
                .copied()
                .map(crate::output::complement_base)
                .collect();
            mate[n - 1 - 24] = b'A';
            super::super::regression::adapter_pair(&molecule, &mate)
        } else {
            pair(&molecule, n, &[])
        };
        let raw = batch.fragment(0).unwrap();
        let interpretation = interpreter.interpret_meth(raw).with_reference_length(n);
        let job = Job::new(raw, interpretation);
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        let path = |ops: &[AlignedOp]| {
            let source = job.parts[0].source(&reference, arm, 0, 0..n, ops).unwrap();
            Hypothesis::new(
                fragment::score(ctx, evidence, std::slice::from_ref(&source)),
                vec![source],
            )
        };
        let mut hits = vec![path(&ops)];
        if insertion.is_none() {
            ops[10] = AlignedOp::Match { certain: false };
            hits.push(path(&ops));
        }
        let captured = emit::capture(
            &reference,
            evidence,
            &mut hits,
            std::iter::empty(),
            false,
            Some(ctx),
        );
        let record = captured.as_record();
        assert!(record.sources.is_empty());
        assert_eq!(record.mapq, 0);
        assert_eq!(captured.evidence().fragment.unwrap().support_cap, 0);
        assert_eq!(
            record.molecule_key(MoleculeGroupingPolicy::Coordinate),
            MoleculeKeyDerivability::Unavailable(KeyUnavailableReason::NoPlacement)
        );
        assert_eq!(
            captured
                .evidence()
                .fragment
                .as_ref()
                .unwrap()
                .observed_competitors,
            0
        );
    }
}

#[test]
fn crossing_origins_preserve_the_same_observations_in_both_searches() {
    use crate::fragment::End3p;
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("idx");
    let fasta = dir.path().join("ref.fa");
    std::fs::write(&fasta, [b">ref\n".as_slice(), TEMPLATE].concat()).unwrap();
    crate::reference::prepare_reference(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let left = &TEMPLATE[17..120];
    let right: Vec<_> = TEMPLATE[10..115]
        .iter()
        .rev()
        .copied()
        .map(crate::output::complement_base)
        .collect();
    let batch = super::super::regression::adapter_pair(left, &right);
    let raw = batch.fragment(0).unwrap();
    let interpreter = FragmentInterpreter::new([MateAdapter::None; 2])
        .with_trim_lengths_3p([3, 2], End3p::Fragment);
    let ctx = MapperRunContext {
        reference: &reference,
        index: &[],
        mode: AnalysisMode::Dna,
        interpreter,
    };
    let job = Job::new(raw, interpreter.interpret(raw));
    let [joint, a, b] = job.parts.as_slice() else {
        panic!()
    };
    assert_eq!(joint.bases, &TEMPLATE[10..120]);
    assert_eq!(joint.raw[0], [None, Some(104)]);
    assert_eq!(joint.raw[109], [Some(102), None]);
    let arm = Arm {
        orientation: GenomicOrientation::Forward,
        chemistry: ChemistryComparison::Dna,
    };
    let place = |q: &Query, start| {
        Hypothesis::new(
            0,
            vec![q
                .ungapped(&reference, arm, start, 0..q.raw.len(), 0..q.raw.len())
                .unwrap()],
        )
    };
    let direct = place(joint, 10);
    let (resolved, merged) = job.merge(&place(a, 17), &place(b, 10)).unwrap();
    assert_eq!(direct.overlap_length(), Some(98));
    assert_eq!(resolved.length(), None);
    assert_eq!(direct.sources, merged);
    assert_eq!(
        fragment::score(
            ctx,
            FragmentEvidenceView::new(raw, &job.interpretation),
            &direct.sources
        ),
        416
    );
    assert_eq!(
        fragment::score(ctx, FragmentEvidenceView::new(raw, &resolved), &merged),
        416
    );
}

#[test]
fn a_shared_adapter_prefix_is_not_evidence_of_external_clipping() {
    let core = &TEMPLATE[..90];
    let reverse: Vec<_> = core
        .iter()
        .rev()
        .copied()
        .map(crate::output::complement_base)
        .collect();
    let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
    for tail in [b"A".as_slice(), b"AGATC", b"AGATCGGAAGAGC"] {
        let batch = super::super::regression::adapter_pair(
            &[core, tail, b"T"].concat(),
            &[reverse.as_slice(), tail, b"T"].concat(),
        );
        let raw = batch.fragment(0).unwrap();
        let job = Job::new(raw, interpreter.interpret(raw));
        assert_eq!(job.interpretation.length(), Some(90));
        assert_eq!(job.parts[0].bases, core);
    }
}

#[test]
fn conversion_state_in_either_overhang_cannot_change_spacing_or_template() {
    let core = &TEMPLATE[..90];
    let reverse: Vec<_> = core
        .iter()
        .rev()
        .copied()
        .map(crate::output::complement_base)
        .collect();
    let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
    for tail in [b"CGAAAA", b"TGAAAA", b"CAAAAA", b"TAAAAA"] {
        for (other, length) in [(b"TGAAAA", 90), (b"AGAAAA", 102)] {
            for [a, b] in [[tail, other], [other, tail]] {
                let batch = super::super::regression::adapter_pair(
                    &[core, a].concat(),
                    &[reverse.as_slice(), b].concat(),
                );
                let raw = batch.fragment(0).unwrap();
                let job = Job::new(raw, interpreter.interpret_meth(raw));
                assert_eq!(job.parts[0].bases.len(), length);
                assert_eq!(job.interpretation.length(), (length == 90).then_some(90));
            }
        }
    }
}

#[test]
fn an_overlapping_decoy_cannot_screen_out_a_shared_deletion() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("idx");
    let fasta = dir.path().join("ref.fa");
    let target = [&TEMPLATE[..34], b"AGGTCATA", &TEMPLATE[34..]].concat();
    let mut decoy = TEMPLATE.to_vec();
    for i in [20, 65, 106, 135] {
        decoy[i] = crate::output::complement_base(decoy[i]);
    }
    std::fs::write(
        &fasta,
        [
            b">target\n".as_slice(),
            &target,
            b"\n>decoy\n",
            &decoy,
            b"\n",
        ]
        .concat(),
    )
    .unwrap();
    crate::reference::prepare_reference(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let index = SearchSpace::ALL.map(|s| SearchIndex::open(&root, s, &reference).unwrap());
    let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
    let ctx = MapperRunContext {
        reference: &reference,
        index: &index,
        mode: AnalysisMode::MethDirectional,
        interpreter,
    };
    let batch = pair(TEMPLATE, 150, &[]);
    let raw = batch.fragment(0).unwrap();
    let mut job = Job::new(raw, interpreter.interpret_meth(raw));
    let mut pipeline = Pipeline::default();
    pipeline
        .search(std::slice::from_mut(&mut job), ctx)
        .unwrap();
    // Fix the nominations. Only the diagonals before the deletion have
    // seeds here, so the shift spoils both halves of each projection.
    let offset = job.parts.len() - 2;
    let anchor = |contig: usize, part: usize| seeds::Anchor {
        start: (reference.contigs()[contig].base_offset + (part * (TEMPLATE.len() - 150)) as u64)
            as i64,
        part: offset + part,
        contig,
        support: 1,
        arm: Arm {
            orientation: GenomicOrientation::Forward,
            chemistry: ChemistryComparison::C2T,
        },
        #[cfg(feature = "diagnostics")]
        seed: trace::Support::Primary([0, 1]),
    };
    let anchors = [anchor(0, 0), anchor(1, 0), anchor(0, 1), anchor(1, 1)];
    let (found, _) = pipeline.assemble(&job, &anchors, ctx, 500, &mut Events::default());
    let winner = &found.hits[0];
    assert_eq!(winner.sources[0].contig_id, 0);
    assert!(winner.sources[0]
        .intervals
        .iter()
        .any(|r| r.op == AlignedOp::Deletion && r.length == 8));
    assert!(found.hits.iter().any(|h| h.sources[0].contig_id == 1
        && h.score >= winner.score - crate::mapper::mapq::SATURATING_GAP));
}
