//! Differential checks against scored paths over randomly generated references.
use super::*;
use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
use crate::input::{FastqInput, InputReader};
#[test]
fn joint_key_limits_cover_enumerated_genomic_paths() {
    use ChemistryComparison::{Dna, C2T, G2A};
    use GenomicOrientation::{Forward, Reverse};
    let mut state = 0x739d9735_u64;
    let mut pick = |n: usize| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as usize % n
    };
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("idx");
    let fasta = dir.path().join("genome.fa");
    let genome: Vec<_> = (0..180).map(|_| b"ACGTACGTN"[pick(9)]).collect();
    std::fs::write(&fasta, [b">test\n".as_slice(), &genome, b"\n"].concat()).unwrap();
    crate::reference::prepare_reference(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
    let mut count = 0;
    for _ in 0..160 {
        let n = 24 + pick(15);
        let paths = ["a", "b"].map(|name| dir.path().join(name));
        for path in &paths {
            let bases: Vec<_> = (0..24).map(|_| b"ACGTACGTNR"[pick(10)]).collect();
            let quality: Vec<_> = (0..24).map(|_| 33 + pick(41) as u8).collect();
            std::fs::write(
                path,
                [b"@x\n".as_slice(), &bases, b"\n+\n", &quality, b"\n"].concat(),
            )
            .unwrap();
        }
        let batch = InputReader::new(vec![FastqInput::paired(&paths[0], &paths[1])], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = interpreter
            .interpret(raw)
            .without_direct_overlap()
            .unwrap_or_else(|| interpreter.interpret(raw))
            .with_reference_length(n);
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        let job = Job::new(raw, interpretation);
        let q = &job.parts[0];
        assert_eq!(q.raw.len(), n);
        for (mode, forward) in [
            (AnalysisMode::Dna, Dna),
            (AnalysisMode::MethDirectional, C2T),
            (AnalysisMode::MethPbat, G2A),
            (AnalysisMode::Meth, C2T),
            (AnalysisMode::Meth, G2A),
        ] {
            let ctx = MapperRunContext {
                reference: &reference,
                index: &[],
                mode,
                interpreter,
            };
            for orientation in [Forward, Reverse] {
                let chemistry = match (orientation, forward) {
                    (Reverse, C2T) => G2A,
                    (Reverse, G2A) => C2T,
                    _ => forward,
                };
                let arm = Arm {
                    orientation,
                    chemistry,
                };
                let prepared = q.prepare(arm);
                for start in [0, 53, 111] {
                    for (lo, hi) in [(0, n), (3, n), (0, n - 4), (2, n - 3)] {
                        for edit in [None, Some(AlignedOp::Insertion), Some(AlignedOp::Deletion)] {
                            let mut ops = vec![MATCH; hi - lo];
                            match edit {
                                Some(AlignedOp::Insertion) => ops[7] = AlignedOp::Insertion,
                                Some(AlignedOp::Deletion) => ops.insert(7, AlignedOp::Deletion),
                                _ => {}
                            }
                            // Verify each ungapped stretch independently, including
                            // the chemistry-specific CpG refund, then charge the
                            // affine edit and terminal clips on the consensus.
                            let mut consensus =
                                -residual::CLIP_OPEN * (i32::from(lo > 0) + i32::from(hi < n));
                            let mut read = lo;
                            let mut pos = start;
                            for run in ops.chunk_by(|a, b| a == b) {
                                if run[0] == MATCH {
                                    let end = read + run.len();
                                    let tile = prepare_query(
                                        Arm {
                                            orientation: Forward,
                                            chemistry,
                                        },
                                        &prepared.bases()[read..end],
                                        &prepared.quality()[read..end],
                                        &COSTS,
                                    );
                                    let Outcome::Complete(ev) =
                                        tile.verify(&reference, pos as i64, u32::MAX)
                                    else {
                                        panic!()
                                    };
                                    consensus += if mode == AnalysisMode::Meth {
                                        residual::neutral_score(&tile, pos as i64, &ev, &reference)
                                    } else {
                                        2 * run.len() as i32 - ev.cost as i32
                                    };
                                } else {
                                    consensus -= banded_sw::GAP_OPEN;
                                }
                                if run[0] != AlignedOp::Deletion {
                                    read += run.len();
                                }
                                if run[0] != AlignedOp::Insertion {
                                    pos += run.len() as u64;
                                }
                            }
                            let source = q.source(&reference, arm, start, lo..hi, &ops).unwrap();
                            let actual = fragment::score(ctx, evidence, &[source]);
                            let joint = q.joint.as_ref().unwrap();
                            let mut scratch = [fragment::Column::default(); MAX_BASES];
                            let profile = q.profile(
                                ctx,
                                &q.ordered_read(arm, ctx.mode == AnalysisMode::Meth),
                                &mut scratch,
                            );
                            // Every synthetic key used here contains a documented
                            // mismatch, omitted base or gap. The oracle below also
                            // checks actual matching and nonmatching index symbols.
                            let broken = |i: usize| {
                                if i < lo || i >= hi {
                                    return true;
                                }
                                if edit.is_some() && i == lo + 7 {
                                    return true;
                                }
                                let shifted = i > lo + 7;
                                let pos = start
                                    + (i - lo) as u64
                                    + u64::from(shifted && edit == Some(AlignedOp::Deletion))
                                    - u64::from(shifted && edit == Some(AlignedOp::Insertion));
                                let code =
                                    crate::reference::packed_base_at(reference.packed_bases(), pos);
                                let mask =
                                    super::super::verify::accepted(prepared.bases()[i], chemistry);
                                code & mask == 0 && mask != 0
                            };
                            let mut keys = Vec::new();
                            for x in (0..=n - 17).step_by(4) {
                                if (x + 1..x + 16).any(broken) {
                                    keys.push(Key::interval(x, x + 17, Status::ExaminedComplete));
                                }
                            }
                            let bound = joint.perfect() - profile.loss(arm, &keys);
                            assert!(actual<=bound,"{mode:?} {arm:?} {edit:?} {lo}..{hi}: {actual} > {bound}, consensus {consensus}");
                            count += 1;
                        }
                    }
                }
            }
        }
    }
    assert_eq!(count, 57_600);
}
#[test]
fn marginal_limits_cover_randomized_shared_paths_and_junctions() {
    use ChemistryComparison::{Dna, C2T, G2A};
    use GenomicOrientation::{Forward, Reverse};
    let mut state = 0xda75_b3c1_u64;
    let mut pick = |n: usize| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as usize % n
    };
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("idx");
    let fasta = dir.path().join("genome.fa");
    let genome: Vec<_> = (0..400).map(|_| b"ACGTACGTN"[pick(9)]).collect();
    std::fs::write(&fasta, [b">test\n".as_slice(), &genome, b"\n"].concat()).unwrap();
    crate::reference::prepare_reference(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
    let mut count = 0;
    for _ in 0..100 {
        let paths = ["a", "b"].map(|name| dir.path().join(name));
        for path in &paths {
            let bases: Vec<_> = (0..64).map(|_| b"ACGTACGTNR"[pick(10)]).collect();
            let quality: Vec<_> = (0..64).map(|_| 34 + pick(40) as u8).collect();
            std::fs::write(
                path,
                [b"@x\n".as_slice(), &bases, b"\n+\n", &quality, b"\n"].concat(),
            )
            .unwrap();
        }
        let batch = InputReader::new(vec![FastqInput::paired(&paths[0], &paths[1])], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();
        let geometry = interpreter.interpret(raw);
        let open = geometry.without_direct_overlap().unwrap_or(geometry);
        let evidence = FragmentEvidenceView::new(raw, &open);
        let queries = [0, 1].map(|m| {
            let mut q = Query::default();
            for i in 0..64 {
                let mut offsets = [None; 2];
                offsets[m] = Some(if m == 0 { i } else { 63 - i });
                q.push(evidence, offsets);
            }
            q
        });
        for (mode, forward) in [
            (AnalysisMode::Dna, Dna),
            (AnalysisMode::MethDirectional, C2T),
            (AnalysisMode::MethPbat, G2A),
            (AnalysisMode::Meth, C2T),
            (AnalysisMode::Meth, G2A),
        ] {
            let ctx = MapperRunContext {
                reference: &reference,
                index: &[],
                mode,
                interpreter,
            };
            let global = residual::global_split(mode, reference.base_count());
            for _ in 0..100 {
                let cut = 25 + pick(15);
                let lo = pick(4);
                let hi = 64 - pick(4);
                let mut paths = [Vec::new(), Vec::new()];
                for (start, range) in [(pick(100), lo..cut), (200 + pick(100), cut..hi)] {
                    let orientation = if pick(2) == 0 { Forward } else { Reverse };
                    let chemistry = if orientation == Reverse && forward != Dna {
                        opposite(forward)
                    } else {
                        forward
                    };
                    let arm = Arm {
                        orientation,
                        chemistry,
                    };
                    let range = if orientation == Reverse {
                        64 - range.end..64 - range.start
                    } else {
                        range
                    };
                    let mut ops = vec![MATCH; range.len()];
                    match pick(3) {
                        1 => ops[8] = AlignedOp::Insertion,
                        2 => ops.insert(8, AlignedOp::Deletion),
                        _ => {}
                    }
                    for (p, q) in paths.iter_mut().zip(&queries) {
                        p.push(
                            q.source(&reference, arm, start as u64, range.clone(), &ops)
                                .unwrap(),
                        );
                    }
                }
                let [left, right] = paths.map(|sources| Hypothesis {
                    discovery: Default::default(),
                    score: fragment::score(ctx, evidence, &sources),
                    sources,
                    unseen: None,
                    split_bounds: Vec::new(),
                });
                let (_, merged) = overlap::merge(&left, &right).unwrap();
                let actual = fragment::score(ctx, evidence, &merged);
                let u = left.score + pick(16) as i32;
                let d = (128 - left.score - global - pick(16) as i32).max(0);
                assert!(actual <= fragment::split_ceiling([128; 2], right.score, global, d));
                let left_score = left.score;
                let a = Choices {
                    hits: vec![left],
                    unseen: Some(u),
                    best_overlap: Some(left_score),
                    ..Choices::default()
                };
                let b = Choices {
                    hits: vec![right],
                    ..Choices::default()
                };
                for anchored in [false, true] {
                    let bound = geometry::bounds(
                        &queries,
                        [&a, &b],
                        [anchored, false],
                        [None; 2],
                        ctx,
                        -global,
                        actual,
                    )[0]
                    .unwrap();
                    assert!(actual <= bound);
                    assert!(
                        fragment::disjoint(left_score, b.hits[0].score, !anchored, -global)
                            <= bound
                    );
                }
                count += 1;
            }
        }
    }
    assert_eq!(count, 50_000);
}

#[test]
fn opposite_q30_alleles_never_inherit_a_representative_margin() {
    use crate::search::{SearchIndex, SearchSpace};
    let dir = tempfile::tempdir().unwrap();
    let path = |name| dir.path().join(name);
    let mut a = super::tests::TEMPLATE[..150].to_vec();
    let mut c = a.clone();
    let mut left = a.clone();
    let mut right = a.clone();
    let n = a.len();
    let mut loss = 0;
    // Every dependency hits a disagreement. The earlier cycle wins the
    // quality tie, so the representative is A on both halves.
    for i in (7..n).step_by(14) {
        a[i] = b'A';
        c[i] = b'C';
        (left[i], right[i]) = if i < n / 2 {
            (b'A', b'C')
        } else {
            (b'C', b'A')
        };
        loss += 8;
    }
    right.reverse();
    right
        .iter_mut()
        .for_each(|b| *b = crate::output::complement_base(*b));
    for (file, seq) in [("r1", left), ("r2", right)] {
        std::fs::write(
            path(file),
            [b"@x\n".as_slice(), &seq, b"\n+\n", &vec![b'?'; n], b"\n"].concat(),
        )
        .unwrap();
    }
    std::fs::write(
        path("ref"),
        [b">a\n".as_slice(), &a, b"\n>c\n", &c, b"\n"].concat(),
    )
    .unwrap();
    crate::reference::prepare_reference(&path("ref"), &path("idx")).unwrap();
    let reference = CanonicalReference::open(&path("idx")).unwrap();
    let index = SearchIndex::open(&path("idx"), SearchSpace::Dna, &reference).unwrap();
    let ctx = MapperRunContext {
        reference: &reference,
        index: std::slice::from_ref(&index),
        mode: AnalysisMode::Dna,
        interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
    };
    let batch = InputReader::new(vec![FastqInput::paired(path("r1"), path("r2"))], 4096)
        .unwrap()
        .next_batch()
        .unwrap()
        .unwrap();
    let raw = batch.fragment(0).unwrap();
    let mut extent = ctx.interpreter.interpret(raw);
    extent.take_provisional_dna();
    let extent = extent.with_reference_length(n);
    let mut job = Job::new(raw, extent);
    let q = &job.parts[0];
    assert_eq!(q.bases, a);
    let arm = Arm {
        orientation: GenomicOrientation::Forward,
        chemistry: ChemistryComparison::Dna,
    };
    let mut pipeline = Pipeline::default();
    pipeline
        .ring
        .run(
            &index,
            &reference,
            &[q.prepare(arm)],
            &[],
            search_config(ctx.mode),
            |_, candidates, decision, keys| {
                let keys = keys.items();
                assert!(decision.certificate.certified && !decision.capped);
                assert_eq!(candidates.len(), 1);
                assert!(keys.iter().any(|k| k.status == Status::Pending));
                assert_eq!(decision.exhausted_cost, 16);
            },
        )
        .unwrap();
    pipeline
        .search(std::slice::from_mut(&mut job), ctx)
        .unwrap();
    let q = &job.parts[0];
    let evidence = FragmentEvidenceView::new(raw, &extent);
    for contig in reference.contigs() {
        let src = q
            .source(&reference, arm, contig.base_offset, 0..n, &[])
            .unwrap();
        assert_eq!(fragment::score(ctx, evidence, &[src]), 4 * n as i32 - loss);
    }
    let mut result = pipeline.place(q, ctx, &mut Events::default()).unwrap();
    result.score_consensus(q, ctx, evidence);
    result.bound_consensus(q, ctx);
    assert!(!result.certified && !result.clear_lead());
    assert_eq!(result.hits[0].score, 4 * n as i32 - loss);
    let captured = pipeline
        .finish(job, ctx, 1000, &mut Events::default())
        .unwrap();
    assert!(captured.as_record().mapq < 20);
}

#[test]
fn local_junction_compares_every_outer_arm_in_both_nomination_orders() {
    use super::tests::{pair, TEMPLATE};
    use crate::search::{SearchIndex, SearchSpace};
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("idx");
    let fasta = dir.path().join("genome.fa");
    let reverse = TEMPLATE[..50]
        .iter()
        .rev()
        .copied()
        .map(crate::output::complement_base)
        .collect::<Vec<_>>();
    std::fs::write(
        &fasta,
        [
            b">anchor\n".as_slice(),
            TEMPLATE,
            b"\n>left\n",
            &TEMPLATE[..50],
            b"\n>right\n",
            &reverse,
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
    let ctx = MapperRunContext {
        reference: &reference,
        index: &indexes,
        mode: AnalysisMode::MethDirectional,
        interpreter,
    };
    let batch = pair(
        &[&TEMPLATE[..50], &TEMPLATE[75..105], &TEMPLATE[0..80]].concat(),
        80,
        &[],
    );
    let raw = batch.fragment(0).unwrap();
    let mut job = Job::new(raw, interpreter.interpret_meth(raw));
    let mut pipeline = Pipeline::default();
    pipeline
        .search(std::slice::from_mut(&mut job), ctx)
        .unwrap();
    let q = &job.parts[0];
    let forward = Arm {
        orientation: GenomicOrientation::Forward,
        chemistry: ChemistryComparison::C2T,
    };
    let reverse = Arm {
        orientation: GenomicOrientation::Reverse,
        chemistry: ChemistryComparison::G2A,
    };
    let anchor = job.parts[1]
        .source(&reference, forward, 120, 0..30, &[])
        .unwrap();
    for order in [[0, 1], [1, 0]] {
        let mut pool = Choices::default();
        for i in order {
            let (arm, range) = [(forward, 0..50), (reverse, 30..80)][i].clone();
            let position = reference.contigs()[1 + i].base_offset;
            pool.offer(
                94,
                vec![q.source(&reference, arm, position, range, &[]).unwrap()],
            );
        }
        assert!(pipeline.local_split(q, &mut pool, ctx, true, &anchor, 50));
        let mut paired = pool
            .hits
            .iter()
            .filter(|h| h.sources.len() == 2)
            .map(|h| (h.sources[0].contig_id, h.score))
            .collect::<Vec<_>>();
        paired.sort_unstable();
        assert_eq!(paired.len(), 2, "{paired:?}");
        assert_eq!(paired[0].1, paired[1].1);
        assert_eq!([paired[0].0, paired[1].0], [1, 2]);

        // Both outer arms imply the same insert when the other read
        // starts three bases into the shared arm (including the guard).
        let mut mate = Choices::default();
        mate.offer(
            60,
            vec![job.parts[1]
                .source(&reference, forward, 78, 0..30, &[])
                .unwrap()],
        );
        for split in pool.hits.iter().filter(|h| h.sources.len() == 2) {
            assert_eq!(overlap_length(split, &mate.hits[0]), Some(133));
        }
        mate.hits[0].sources[0].chemistry = ChemistryComparison::G2A;
        assert!(pool
            .hits
            .iter()
            .all(|h| overlap_length(h, &mate.hits[0]).is_none()));
    }
}

#[test]
fn neutral_single_read_refunds_survive_unresolved_postings() {
    use crate::search::{SearchIndex, SearchSpace};
    let bases =
        b"ACCTGATTCGCTAACGTTGCTGCTAACGTACTATGTCTACAATCTGATACTGGCAAATTGTGAAAAGCCATTCGTCTTGGAGATGT";
    let mut copy = *bases;
    for i in [11, 37] {
        assert_eq!(&copy[i..i + 2], b"TA");
        copy[i..i + 2].copy_from_slice(b"CG");
    }
    let dir = tempfile::tempdir().unwrap();
    let path = |name: &str| dir.path().join(name);
    let copies = [&copy[..], b"NNNN"].concat().repeat(arm_budget() + 1);
    std::fs::write(
        path("ref"),
        [b">repeats\n".as_slice(), &copies, b"\n"].concat(),
    )
    .unwrap();
    std::fs::write(
        path("fq"),
        [b"@r\n".as_slice(), bases, b"\n+\n", &[b'?'; 86], b"\n"].concat(),
    )
    .unwrap();
    crate::reference::prepare_reference(&path("ref"), &path("idx")).unwrap();
    let reference = CanonicalReference::open(&path("idx")).unwrap();
    let indexes = SearchSpace::ALL.map(|s| SearchIndex::open(&path("idx"), s, &reference).unwrap());
    let ctx = MapperRunContext {
        reference: &reference,
        index: &indexes,
        mode: AnalysisMode::Meth,
        interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
    };
    let batch = InputReader::new(vec![FastqInput::single(path("fq"))], 4096)
        .unwrap()
        .next_batch()
        .unwrap()
        .unwrap();
    let raw = batch.fragment(0).unwrap();
    let mut job = Job::new(raw, ctx.interpreter.interpret_meth(raw));
    let mut pipeline = Pipeline::default();
    pipeline
        .search(std::slice::from_mut(&mut job), ctx)
        .unwrap();
    let q = &mut job.parts[0];
    assert!(q.joint.is_none());
    let check = |q: &Query| {
        let mut seen = 0;
        for a in q
            .arms
            .iter()
            .filter(|a| a.read.arm.orientation == GenomicOrientation::Forward)
        {
            let Outcome::Complete(ev) = a.read.verify(&reference, 0, u32::MAX) else {
                panic!()
            };
            assert!(ev.cost > 0);
            assert_eq!(
                residual::neutral_score(&a.read, 0, &ev, &reference),
                q.perfect()
            );
            assert!(a.decision.capped && !a.decision.certificate.certified);
            assert_eq!(a.decision.exhausted_cost, 0);
            seen += 1;
        }
        assert_eq!(seen, 2);
    };
    check(q);
    q.extend_alone(ctx).unwrap();
    q.refine(
        ctx,
        [9, 18],
        18,
        false,
        &mut arm_budget(),
        &mut arm_budget(),
    )
    .unwrap();
    check(q);
    let mut choices = Choices::default();
    choices.refresh(q);
    assert_eq!(choices.unseen, Some(q.perfect()));
}
