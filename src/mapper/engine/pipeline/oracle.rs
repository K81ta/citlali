//! Differential checks against scored paths over randomly generated references.
use super::*;
use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
use crate::input::{FastqInput, InputReader};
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
        .search(std::slice::from_mut(&mut job), ctx)
        .unwrap();
    let q = &job.parts[0];
    let evidence = FragmentEvidenceView::new(raw, &extent);
    for contig in reference.contigs() {
        let src = q
            .ungapped(&reference, arm, contig.base_offset, 0..n, 0..n)
            .unwrap();
        assert_eq!(fragment::score(ctx, evidence, &[src]), 4 * n as i32 - loss);
    }
    let result = pipeline
        .solve(&mut job, ctx, 1000, &mut Events::default())
        .unwrap();
    assert_eq!(result.hits[0].score, 4 * n as i32 - loss);
    assert_eq!(result.hits[0].score, result.hits[1].score);
    let captured = pipeline
        .finish(job, ctx, 1000, &mut Events::default())
        .unwrap();
    assert_eq!(captured.as_record().mapq, 0);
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
        .ungapped(&reference, forward, 120, 0..30, 0..30)
        .unwrap();
    for order in [[0, 1], [1, 0]] {
        let mut pool = Choices::default();
        let mut outer = Vec::new();
        for i in order {
            let (arm, range) = [(forward, 0..50), (reverse, 30..80)][i].clone();
            let position = reference.contigs()[1 + i].base_offset;
            let read = q.arms.iter().find(|p| p.arm == arm).unwrap();
            let start = position as i64 - range.start as i64;
            outer.push(Diagonal {
                query: read,
                projected_start: start,
                evidence: read.partial(&reference, start, position..position + 50),
                local: false,
            });
            pool.offer(
                94,
                vec![q
                    .ungapped(&reference, arm, position, range.clone(), range)
                    .unwrap()],
            );
        }
        assert!(pipeline.local_split(q, &mut pool, ctx, (true, &outer), &anchor, 50));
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
                .ungapped(&reference, forward, 78, 0..30, 0..30)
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
fn disjoint_representatives_match_an_exhaustive_fragment_product() {
    use super::tests::{pair, TEMPLATE};
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("idx");
    let fasta = dir.path().join("ref.fa");
    let genome = [TEMPLATE, &[b'N'; 40]].concat().repeat(6);
    std::fs::write(&fasta, [b">x\n".as_slice(), &genome].concat()).unwrap();
    crate::reference::prepare_reference(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
    let ctx = MapperRunContext {
        reference: &reference,
        index: &[],
        mode: AnalysisMode::Dna,
        interpreter,
    };
    let batch = pair(TEMPLATE, 75, &[]);
    let raw = batch.fragment(0).unwrap();
    let job = Job::new(raw, interpreter.interpret(raw));
    let evidence = FragmentEvidenceView::new(raw, &job.interpretation);
    let gap = 10;
    let fee = residual::separated_cost(reference.base_count(), gap);
    for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
        let arm = Arm {
            orientation,
            chemistry: ChemistryComparison::Dna,
        };
        for delta in [0, 1, 5, 6, 7, 20, 40] {
            for shift in [0, 1, 3] {
                let [left, right] = [0, 1].map(|side| {
                    let mut span = Choices::default();
                    for i in 0..6 {
                        let forward = orientation == GenomicOrientation::Forward;
                        let start = 200 * i + if (side == 0) == forward { 0 } else { 85 };
                        let cost = if (side == 0 && i == 0) || (side == 1 && i == shift) {
                            0
                        } else {
                            delta
                        };
                        span.offer(
                            150 - cost,
                            vec![job.parts[side]
                                .ungapped(&reference, arm, start, 0..75, 0..75)
                                .unwrap()],
                        );
                    }
                    span.rank(&reference);
                    span
                });
                let mut all = Vec::new();
                for a in &left.hits {
                    for b in &right.hits {
                        let mut l = a.sources[0].clone();
                        let mut r = b.sources[0].clone();
                        if agreement(&l, &r, gap) {
                            if orientation == GenomicOrientation::Reverse {
                                std::mem::swap(&mut l, &mut r);
                            }
                            l.intervals.extend(r.intervals);
                            all.push(Hypothesis::new(a.score + b.score, vec![l]));
                        } else {
                            all.push(Hypothesis::new(a.score + b.score - fee, vec![l, r]));
                        }
                    }
                }
                all.extend(left.hits.iter().chain(&right.hits).cloned());
                let mut compact = job.combine(ctx, gap, [left, right]);
                let expected = emit::capture(
                    &reference,
                    evidence,
                    &mut all,
                    std::iter::empty(),
                    false,
                    None,
                );
                let actual = emit::capture(
                    &reference,
                    evidence,
                    &mut compact.hits,
                    compact.product.iter().flat_map(pairs::Product::rivals),
                    false,
                    None,
                );
                assert_eq!(
                    expected.as_record(),
                    actual.as_record(),
                    "{orientation:?} {delta} {shift}"
                );
                let scores = |placed: &CapturedFragmentRecord<&[u8]>| {
                    let e = placed.evidence();
                    e.fragment
                        .iter()
                        .chain(&e.sources)
                        .map(|ev| (ev.best_score, ev.best_competitor_score))
                        .collect::<Vec<_>>()
                };
                assert_eq!(scores(&expected), scores(&actual));
            }
        }
    }
}

#[test]
fn clipping_each_mate_preserves_the_measured_endpoints_and_order() {
    use super::tests::{pair, TEMPLATE};
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("idx");
    let fasta = dir.path().join("ref.fa");
    let mut genome = [b'A'; 160];
    genome[30] = b'G';
    std::fs::write(&fasta, [b">x\n".as_slice(), &genome, b"\n"].concat()).unwrap();
    crate::reference::prepare_reference(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
    let ctx = MapperRunContext {
        reference: &reference,
        index: &[],
        mode: AnalysisMode::MethDirectional,
        interpreter,
    };
    let mut seq = TEMPLATE[..160].to_vec();
    seq[..34].fill(b'A');
    seq[136..].fill(b'A');
    let batch = pair(&seq, 75, &[]);
    let raw = batch.fragment(0).unwrap();
    let job = Job::new(raw, interpreter.interpret(raw));
    let ev = FragmentEvidenceView::new(raw, job.span_interpretation());
    let arm = Arm {
        orientation: GenomicOrientation::Forward,
        chemistry: ChemistryComparison::C2T,
    };
    for x in [91, 92] {
        let [l, r] = [0, 1].map(|m| {
            let mut found = Choices::default();
            for (pos, range) in if m == 0 {
                [(0, 0..30), (0, 0..34)]
            } else {
                [(90, 51..75), (x, 53..75)]
            } {
                if x == 92 && m == 0 && range.end == 30 {
                    continue;
                }
                let s = job.separated()[m]
                    .ungapped(&reference, arm, pos, range.clone(), range)
                    .unwrap();
                found.offer(fragment::score(ctx, ev, std::slice::from_ref(&s)), vec![s]);
            }
            found.rank(&reference);
            found
        });
        let mut all = vec![];
        for a in &l.hits {
            for b in &r.hits {
                let mut i = a.sources[0].clone();
                let j = b.sources[0].clone();
                assert!(agreement(&i, &j, 100));
                i.intervals.extend(j.intervals);
                all.push(Hypothesis::new(
                    fragment::score(ctx, ev, std::slice::from_ref(&i)),
                    vec![i],
                ));
            }
        }
        all.extend(l.hits.iter().chain(&r.hits).cloned());
        let mut compact = job.combine(ctx, 100, [l, r]);
        let expected = emit::capture(&reference, ev, &mut all, std::iter::empty(), false, None);
        let actual = emit::capture(
            &reference,
            ev,
            &mut compact.hits,
            compact.product.iter().flat_map(pairs::Product::rivals),
            false,
            None,
        );
        assert_eq!(expected.as_record(), actual.as_record());
        let r = actual.as_record();
        assert_eq!(r.equal_best_distinct_identity, x == 91);
        let ends = &r.sources[0].intervals;
        if x == 91 {
            // A changed intercept leaves no aligned R2 cycle in common.
            assert_eq!(ends.len(), 1);
            assert_eq!(ends[0].length, 30);
        } else {
            assert_eq!(ends[0].length, 34);
            assert_eq!(ends[1].reference_start, 90);
            assert_eq!(ends[1].length, 24);
        }
        let score = |r: &CapturedFragmentRecord<&[u8]>| {
            let m = r.evidence().fragment.as_ref().unwrap();
            (m.best_score, m.best_competitor_score)
        };
        assert_eq!(score(&expected), score(&actual));
    }
}
