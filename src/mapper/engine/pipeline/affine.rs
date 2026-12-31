//! Price untraced diagonals in fragment units, keeping their coordinates.
use super::*;

#[derive(Clone, Copy)]
pub(super) struct AffineOrigin {
    pub(super) idx: usize,
    pub(super) start: i64,
    pub(super) diagonal: i32,
    pub(super) high: bool,
}

impl AffineOrigin {
    pub(super) fn same_diagonal(self, hit: &Hit) -> bool {
        !self.high
            && hit.reference.start as i64 - hit.read.start as i64 == self.start
            && hit
                .ops
                .iter()
                .all(|op| matches!(op, AlignedOp::Match { .. }))
    }
}

#[derive(Clone, Copy)]
pub(super) struct Deferred {
    start: i64,
    diagonal: i16,
    score: i16,
    idx: u8,
    high: bool,
}

impl AffineOrigin {
    pub(super) fn defer(self, upper: i32) -> Deferred {
        // Only short reads can enter these queues. MIN denotes an
        // unverified full diagonal, not a very low measured score.
        const _: () = assert!(16 * MAX_BASES < i16::MAX as usize);
        Deferred {
            start: self.start,
            idx: self.idx as u8,
            high: self.high,
            diagonal: if self.diagonal == i32::MIN {
                i16::MIN
            } else {
                i16::try_from(self.diagonal).expect("short diagonal score")
            },
            score: i16::try_from(upper).expect("short band bound"),
        }
    }
}

impl Deferred {
    fn origin(self) -> AffineOrigin {
        AffineOrigin {
            start: self.start,
            idx: usize::from(self.idx),
            high: self.high,
            diagonal: if self.diagonal == i16::MIN {
                i32::MIN
            } else {
                i32::from(self.diagonal)
            },
        }
    }

    fn upper(self) -> i32 {
        i32::from(self.score)
    }

    fn bound(
        self,
        q: &Query,
        mate: &Hypothesis,
        mate_perfect: i32,
        first: bool,
        ctx: MapperRunContext<'_>,
        gap: u64,
    ) -> Option<i32> {
        let arm = q.arms[usize::from(self.idx)].read.arm;
        let n = q.raw.len() as i64;
        let w = banded_sw::W as i64;
        let mut bound = None;
        for s in &mate.sources {
            if s.orientation != arm.orientation
                || (s.chemistry != arm.chemistry && ctx.mode != AnalysisMode::Meth)
            {
                continue;
            }
            let c = &ctx.reference.contigs()[s.contig_id as usize];
            let x = self.start - c.base_offset as i64;
            if x >= c.base_length as i64 || x + n <= 0 {
                continue;
            }
            let lo = s.intervals[0].reference_start as i64;
            let hi = s.intervals.last()?.reference_end() as i64;
            if x < hi + w && x + n > lo - w {
                return Some(fragment::shared_bound(
                    [q.perfect(), mate_perfect],
                    [self.upper(), mate.score],
                ));
            }
            let distance = if first == (arm.orientation == GenomicOrientation::Forward) {
                lo - (x + n)
            } else {
                x - hi
            };
            if distance >= -w && distance <= (gap as i64).saturating_add(w) {
                bound = Some(self.upper() + mate.score);
            }
        }
        bound
    }
}

impl Pipeline {
    // A new trace can change the independent leaders, the rescue scope
    // and the winning product. Reprice before committing any limits.
    pub(super) fn close_affine(
        &mut self,
        job: &Job<'_>,
        found: &mut [Choices; 2],
        ctx: MapperRunContext<'_>,
        gap: u64,
        pricing: Option<&pairs::Pricing>,
        consensus: Option<i32>,
    ) -> Option<[Option<i32>; 2]> {
        let mut bounds = [None; 2];
        let mut changed = false;
        // The shared product cannot recover more than the entire
        // other read. Apply this test to both lists before constructing
        // the nearby-mate index. Without a pair price, keep both lists.
        if pricing.is_some() {
            let floor = self.pairs[0].0 .0 - STABLE;
            for (i, c) in found.iter_mut().enumerate() {
                let mate = job.parts[1 - i].perfect();
                c.deferred.retain(|d| d.upper() + mate > floor);
            }
        }
        for i in 0..2 {
            let [a, b] = &mut *found;
            let (own, mate) = if i == 0 { (a, b) } else { (b, a) };
            if own.deferred.is_empty() && own.replay.is_empty() && own.pending.is_empty() {
                continue;
            }
            let q = &job.parts[i];
            let p = [q.perfect(), job.parts[1 - i].perfect()];
            let best = pricing.map_or_else(
                || own.hits.first().map_or(0, |h| h.score),
                |_| self.pairs[0].0 .0,
            );
            // An unmaterialized mate may support a trace even when the
            // shortlist has no nearby hit. Include pending traces as well.
            let other = &job.parts[1 - i];
            let rows = mate
                .projections
                .iter()
                .skip(witnesses())
                .map(|h| (h.arm.orientation, h.start, i32::from(h.score)))
                .chain(mate.deferred.iter().map(|d| {
                    (
                        other.arms[usize::from(d.idx)].read.arm.orientation,
                        d.start,
                        d.upper(),
                    )
                }));
            let mut light = Vec::with_capacity(rows.size_hint().0);
            light.extend(rows);
            light.sort_unstable();
            let reach = (q.raw.len() + other.raw.len() + 2 * banded_sw::W) as i64
                + gap.min(i32::MAX as u64) as i64;
            let profiles = [const { std::cell::OnceCell::new() }; 4];
            // Price the exact evicted trace against even a perfect mate,
            // including shared edits. Only replay a potentially relevant
            // path. The physical incumbent survives every later restart.
            let incumbent = best.max(consensus.unwrap_or(i32::MIN));
            // Preserve independent contenders even when consensus already
            // wins. They can still change which rescue windows are visited.
            let lead = own.hits.first().map(|h| h.score - MARGIN);
            // Replay alone comes from compact_traces in independent rank
            // order. Check that its witness prefix still dominates before
            // skipping further ties, or they could fill the entire arena.
            let replay_limit = lead.max(own.hits.get(witnesses() - 1).map(|h| h.score));
            let skip = |own: &mut Choices, score: i32, limit: Option<i32>| {
                let upper = score + p[1];
                if upper <= incumbent - MARGIN && Some(score) <= limit {
                    own.trace_bound = own.trace_bound.max(Some(upper));
                    return true;
                }
                false
            };
            let mut batch = Choices::default();
            let admit = |own: &mut Choices, batch: &mut Choices| {
                for hit in batch.hits.drain(..) {
                    if own.hits.len() < 2 * witnesses() || !skip(own, hit.score, lead) {
                        own.store(hit, mate_limit(), true);
                    }
                }
                own.blocked |= batch.blocked;
                batch.path_bytes = 0;
            };
            for (r, flipped) in std::mem::take(&mut own.pending) {
                let score = r.score.max(flipped.unwrap_or(i32::MIN));
                if skip(own, score, lead) {
                    continue;
                }
                Self::offer_resolution(q, ctx, None, r, flipped, &mut batch);
                admit(own, &mut batch);
                own.certified = false;
                changed = true;
            }
            for d in std::mem::take(&mut own.replay) {
                if skip(own, d.upper(), replay_limit) {
                    continue;
                }
                let read = &q.arms[usize::from(d.idx)].read;
                let profile =
                    profiles[usize::from(d.idx)].get_or_init(|| banded_sw::Profile::new(read));
                if let Some(hit) =
                    self.corridor
                        .align_above(ctx.reference, read, profile, d.start, 0)
                {
                    self.offer_affine(q, ctx, None, d.origin(), (profile, &hit), &mut batch);
                    admit(own, &mut batch);
                }
                own.certified = false;
                changed = true;
            }
            let mut deferred = std::mem::take(&mut own.deferred);
            deferred.retain(|&d| {
                let strand = q.arms[usize::from(d.idx)].read.arm.orientation;
                let lo = light.partition_point(|&(r, x, _)| (r, x) < (strand, d.start - reach));
                let nearby = light[lo..]
                    .iter()
                    .take_while(|&&(r, x, _)| r == strand && x <= d.start + reach)
                    .map(|&(_, _, s)| fragment::shared_bound(p, [d.upper(), s]))
                    .max();
                let known = mate
                    .hits
                    .iter()
                    .filter_map(|h| d.bound(q, h, p[1], i == 0, ctx, gap))
                    .max()
                    .max(nearby);
                if known.unwrap_or(d.upper()) > best - MARGIN
                    && (known.is_some() || pricing.is_none())
                {
                    let read = &q.arms[usize::from(d.idx)].read;
                    let profile =
                        profiles[usize::from(d.idx)].get_or_init(|| banded_sw::Profile::new(read));
                    let hit = self
                        .corridor
                        .align_above(ctx.reference, read, profile, d.start, 0);
                    if let Some(h) = &hit {
                        // A band rejected before scalar verification
                        // carries no full diagonal score. Recover it only
                        // if a same-start clip must compete with that path.
                        let mut origin = d.origin();
                        if ctx.mode != AnalysisMode::Meth
                            && origin.diagonal == i32::MIN
                            && origin.same_diagonal(h)
                            && let Outcome::Complete(ev) =
                                read.verify(ctx.reference, origin.start, u32::MAX)
                        {
                            origin.diagonal = q.perfect() - ev.cost as i32;
                        }
                        self.offer_affine(q, ctx, None, origin, (profile, h), &mut batch);
                        admit(own, &mut batch);
                    }
                    q.affine
                        .borrow_mut()
                        .record(d.origin(), hit.as_ref(), q.candidate_count());
                    own.certified = false;
                    changed = true;
                    return false;
                }
                let mut upper = d.upper().max(known.unwrap_or(i32::MIN));
                if let Some(price) = pricing {
                    upper = upper.max(d.upper() + mate.hits[0].score + price.discordant);
                }
                if let Some(u) = mate.unseen {
                    upper = upper.max(fragment::shared_bound(p, [d.upper(), u]));
                }
                if upper > best - STABLE {
                    bounds[i] = bounds[i].max(Some(upper));
                }
                true
            });
            own.deferred = deferred;
            if changed {
                own.hits.sort_by(|a, b| emit::compare(ctx.reference, a, b));
                own.refresh(q);
            }
        }
        // Deferred diagonals have a side-specific bound. An evicted
        // trace was priced with an unrestricted partner and covers both.
        let traces = found[0].trace_bound.max(found[1].trace_bound);
        (!changed).then(|| bounds.map(|b| b.max(traces)))
    }
}

#[cfg(test)]
mod tests {
    use super::super::tests::{pair, TEMPLATE};
    use super::*;
    use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
    use crate::mapper::engine::verify::{EditProfile, Evidence};
    use crate::mapper::mapq::MapqEvidence;
    use crate::search::{SearchIndex, SearchSpace};

    fn prepared(n: usize) -> Prepared {
        Prepared::new(
            Arm {
                orientation: GenomicOrientation::Forward,
                chemistry: ChemistryComparison::Dna,
            },
            &TEMPLATE[..n],
            &vec![40; n],
            &COSTS,
        )
    }

    #[test]
    fn affine_acceptance_and_display_have_distinct_integer_boundaries() {
        let p = 200;
        for deficit in [0, 2, 3, 10, 11] {
            assert_eq!(banded_sw::competitive(p, p - deficit), deficit >= 3);
        }
        let mut ev = Evidence::default();
        ev.mismatches[0] = 1 | (1 << 19);
        let read = prepared(20);
        let loss = EditProfile::new(&read, &[(4, 12)], false).loss(&ev);
        assert_eq!(loss.gap(), 16);
        for max in [7, 8, 15, 16, 17, 18] {
            let threshold = p - max - 1;
            assert_eq!(p - loss.gap() > threshold, max >= 16);
            assert_eq!(p - banded_sw::GAP_OPEN > threshold, max >= 8);
        }
        let phred = |loss| {
            MapqEvidence::new(
                emit::fixed_score(p, MARGIN),
                Some(emit::fixed_score(p - loss, MARGIN)),
                60,
            )
            .mapq(false)
        };
        assert_eq!(phred(loss.gap()), 53);
        assert_eq!(phred(banded_sw::GAP_OPEN + 2), 33);
    }

    #[test]
    fn clipping_includes_interior_costs_long_prefixes_and_both_openings() {
        let read = prepared(40);
        for (bits, expected) in [
            (1 << 17, 8),
            (0b11111 | 1 << 17, 24),
            (0b11111 | 0b111 << 37, 28),
        ] {
            let mut ev = Evidence::default();
            ev.mismatches[0] = bits;
            let loss = EditProfile::new(&read, &[], false).loss(&ev);
            assert_eq!(loss.clip, expected);
        }
    }

    #[test]
    fn enumerate_clips_and_seed_preserving_edits_on_small_references() {
        // Enumerate every binary reference against a fixed read, with
        // a one-base seed on the original diagonal. A single gap may
        // move only one side of that seed. Two openings can move both.
        let n = 8;
        let read = prepared(n);
        for bits in 0..1u64 << n {
            let mut ev = Evidence::default();
            ev.mismatches[0] = bits;
            let cost =
                |a: usize, b: usize| (a..b).filter(|&i| bits & (1 << i) != 0).count() as i32 * 8;
            let mut clipped = i32::MAX;
            for lo in 0..n {
                for hi in lo + 1..=n {
                    clipped = clipped.min(
                        cost(lo, hi)
                            + 2 * (lo + n - hi) as i32
                            + residual::CLIP_OPEN * (i32::from(lo > 0) + i32::from(hi < n)),
                    );
                }
            }
            for seed in 0..n {
                if bits & (1 << seed) != 0 {
                    continue;
                }
                let loss = EditProfile::new(&read, &[(seed, seed + 1)], false).loss(&ev);
                assert_eq!(loss.clip, clipped);
                let mut exact = i32::MAX;
                for left in 0..=seed {
                    for right in seed + 1..=n {
                        if left == 0 && right == n {
                            continue;
                        }
                        for insertion in [false, true] {
                            let fee = banded_sw::GAP_OPEN + 2 * i32::from(insertion);
                            let score = cost(left, right)
                                + fee * (i32::from(left > 0) + i32::from(right < n));
                            exact = exact.min(score);
                            assert!(loss.gap() <= score);
                        }
                    }
                }
                for max in 0..=24 {
                    assert!(exact > max || loss.gap() <= max);
                }
            }
        }
    }

    fn with_reference(bases: &[u8], test: impl FnOnce(MapperRunContext<'_>)) {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("idx");
        let fasta = dir.path().join("ref.fa");
        std::fs::write(&fasta, [b">truth\n".as_slice(), bases, b"\n"].concat()).unwrap();
        crate::reference::prepare_reference(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let indexes =
            SearchSpace::ALL.map(|space| SearchIndex::open(&root, space, &reference).unwrap());
        test(MapperRunContext {
            reference: &reference,
            index: &indexes,
            mode: AnalysisMode::MethDirectional,
            interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
        });
    }

    fn reads(first: &[u8], last: &[u8], errors: &[(usize, u8)]) -> crate::input::InputBatch {
        use crate::input::{FastqInput, InputReader};
        let dir = tempfile::tempdir().unwrap();
        let paths = ["r1", "r2"].map(|name| dir.path().join(name));
        let mut mate: Vec<_> = last
            .iter()
            .rev()
            .copied()
            .map(crate::output::complement_base)
            .collect();
        let mut quality = vec![b'I'; mate.len()];
        for &(i, q) in errors {
            mate[i] = crate::output::complement_base(mate[i]);
            quality[i] = b'!' + q;
        }
        for (path, (seq, qual)) in paths
            .iter()
            .zip([(first, vec![b'I'; first.len()]), (&mate, quality)])
        {
            std::fs::write(path, [b"@x\n", seq, b"\n+\n", &qual, b"\n"].concat()).unwrap();
        }
        InputReader::new(vec![FastqInput::paired(&paths[0], &paths[1])], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap()
    }

    #[test]
    fn closing_a_repeated_start_after_display_preserves_the_cached_miss() {
        let batch = reads(&TEMPLATE[..75], &TEMPLATE[85..], &[]);
        let raw = batch.fragment(0).unwrap();
        with_reference(TEMPLATE, |ctx| {
            let mut job = Job::new(raw, ctx.interpreter.interpret_meth(raw));
            let mut pipeline = Pipeline::default();
            pipeline
                .search(std::slice::from_mut(&mut job), ctx)
                .unwrap();
            let q = &job.parts[0];
            let idx = q
                .arms
                .iter()
                .position(|a| a.read.arm.orientation == GenomicOrientation::Forward)
                .unwrap();
            let origin = AffineOrigin {
                idx,
                start: 0,
                diagonal: i32::MIN,
                high: true,
            };
            q.affine.borrow_mut().record(origin, None, 4);
            let mut found = [Choices::default(), Choices::default()];
            for charged in 2..=6 {
                found[0].deferred.push(origin.defer(q.perfect()));
                assert!(pipeline
                    .close_affine(&job, &mut found, ctx, 1000, None, None)
                    .is_none());
                assert!(!found[0].hits.is_empty());
                assert_eq!(q.affine.borrow().len(), charged);
                assert_eq!(q.affine.borrow().lookup(idx, 0), Some(None));
            }
        });
    }

    // Keep the discovery set fixed. The reference copies and the FASTQ
    // observations, not the projection scores, supply the expected ranking.
    #[test]
    fn joint_rank_and_excluded_ties_follow_the_original_cycles() {
        let n = 90;
        let mut seq = TEMPLATE[..n].to_vec();
        seq[25] = b'A';
        seq[40..42].copy_from_slice(b"CG");
        for alternate in [false, true] {
            let mut fasta = seq.clone();
            for i in 0..witnesses() {
                let mut copy = seq.clone();
                copy[25] = if alternate && i == 0 { b'T' } else { b'G' };
                fasta.extend(format!("\n>copy{i}\n").bytes());
                fasta.extend(copy);
            }
            with_reference(&fasta, |ctx| {
                for converted in [false, true] {
                    let mut read = seq.clone();
                    if converted {
                        read[40] = b'T';
                    }
                    // A/T at the same cycle costs the weaker quality on A,
                    // eight on T and both penalties on G. The representative
                    // alone gives T and G identical scores.
                    for quality in [None, Some(0), Some(20), Some(40)] {
                        let errors = quality.map(|q| (n - 26, q)).into_iter().collect::<Vec<_>>();
                        let batch = reads(&read, &read, &errors);
                        let raw = batch.fragment(0).unwrap();
                        let extent = ctx.interpreter.interpret_meth(raw).with_reference_length(n);
                        let evidence = FragmentEvidenceView::new(raw, &extent);
                        let mut job = Job::new(raw, extent);
                        let mut pipeline = Pipeline::default();
                        let mut events = Events::default();
                        pipeline
                            .search(std::slice::from_mut(&mut job), ctx)
                            .unwrap();
                        let q = &mut job.parts[0];
                        let perfect = q.joint.as_ref().unwrap().perfect();
                        assert_eq!(perfect, 4 * n as i32);
                        q.arms
                            .retain(|a| a.read.arm.orientation == GenomicOrientation::Forward);
                        let a = &mut q.arms[0];
                        a.decision.capped = false;
                        a.decision.overflow = false;
                        a.decision.residual = false;
                        a.keys.clear();
                        let arm = a.read.arm;
                        a.candidates = ctx
                            .reference
                            .contigs()
                            .iter()
                            .map(|c| {
                                let start = c.base_offset as i64;
                                let Outcome::Complete(ev) =
                                    a.read.verify(ctx.reference, start, u32::MAX)
                                else {
                                    panic!()
                                };
                                Candidate {
                                    projected_start: start,
                                    arm,
                                    score: -(ev.cost as i32),
                                    state: State::Scored,
                                    trim: 0,
                                }
                            })
                            .collect();
                        assert!(a.candidates[1..].iter().all(|c| c.score == -8));
                        let mut expected = ctx
                            .reference
                            .contigs()
                            .iter()
                            .map(|c| {
                                let s = q
                                    .source(ctx.reference, arm, c.base_offset, 0..n, &[])
                                    .unwrap();
                                fragment::score(ctx, evidence, &[s])
                            })
                            .collect::<Vec<_>>();
                        expected.sort_unstable_by(|a, b| b.cmp(a));
                        let loss = quality.map_or(0, |x| i32::from(COSTS[x as usize]));
                        assert_eq!(expected[0], perfect - loss);
                        assert_eq!(expected[1], perfect - 8 - if alternate { 0 } else { loss });
                        assert_eq!(expected[witnesses()], perfect - 8 - loss);
                        let tied = expected[1] == expected[witnesses()];
                        let rest = q.arms[0].candidates.split_off(2);
                        let mut partial = pipeline
                            .place_with_evidence(q, ctx, &mut events, Some(evidence))
                            .unwrap();
                        q.arms[0].candidates.extend(rest);
                        let fresh = pipeline
                            .place_with_evidence(q, ctx, &mut events, Some(evidence))
                            .unwrap();
                        partial.augment(fresh, q, ctx.reference);
                        q.arms[0].candidates.reverse();
                        let direct = pipeline
                            .place_with_evidence(q, ctx, &mut events, Some(evidence))
                            .unwrap();
                        for mut c in [partial, direct] {
                            assert_eq!(c.omitted, Some(expected[witnesses()]));
                            for (h, score) in c.hits.iter().zip(&expected) {
                                assert_eq!(h.score, *score);
                                assert_eq!(h.score, fragment::score(ctx, evidence, &h.sources));
                            }
                            // Recompute the proof with an upper bound equal
                            // to the runner and then with a looser one.
                            for slack in [0, 1, 3] {
                                q.screened = Some(q.perfect() - (perfect - expected[1]) + slack);
                                c.bound_consensus(q, ctx, evidence);
                                assert_eq!(c.near_repeat(q), tied);
                                let mut upper =
                                    (expected[1] + slack).max(c.untraced.unwrap_or(i32::MIN));
                                if tied {
                                    upper = upper.max(expected[0] - MARGIN + 1);
                                }
                                assert_eq!(c.unseen, Some(upper));
                            }
                            q.screened = None;
                            c.bound_consensus(q, ctx, evidence);
                            let record = emit::capture(
                                ctx.reference,
                                evidence,
                                &mut c.hits,
                                c.unseen,
                                MARGIN,
                                false,
                                false,
                            );
                            let r = record.as_record();
                            assert_eq!(r.equal_best_distinct_identity, expected[0] == expected[1]);
                            if tied {
                                assert!(r.mapq < 20);
                            }
                            if alternate && quality == Some(40) {
                                assert_eq!(r.mapq, 0);
                            }
                        }
                    }
                }
            });
        }
    }

    #[test]
    fn only_discarded_paths_can_supply_an_observed_runner_tie() {
        let n = 75;
        let batch = reads(&TEMPLATE[..n], &TEMPLATE[85..], &[]);
        let raw = batch.fragment(0).unwrap();
        let mut fasta = TEMPLATE.to_vec();
        for i in 0..witnesses() {
            let mut copy = TEMPLATE.to_vec();
            copy[31] = crate::output::complement_base(copy[31]);
            fasta.extend(format!("\n>copy{i}\n").bytes());
            fasta.extend(copy);
        }
        with_reference(&fasta, |ctx| {
            let prepare = |raw, count| {
                let mut job = Job::new(raw, ctx.interpreter.interpret_meth(raw));
                Pipeline::default()
                    .search(std::slice::from_mut(&mut job), ctx)
                    .unwrap();
                assert_eq!(job.parts.len(), count);
                let mut q = job.parts.remove(0);
                q.arms
                    .retain(|a| a.read.arm.orientation == GenomicOrientation::Forward);
                add_decoys(&mut q, ctx);
                let a = &mut q.arms[0];
                a.decision.capped = false;
                a.decision.overflow = false;
                a.decision.residual = false;
                a.candidates
                    .retain(|c| c.projected_start % TEMPLATE.len() as i64 == 0);
                q
            };
            let mut pipeline = Pipeline::default();
            let mut events = Events::default();
            let q = &mut prepare(raw, 2);
            let best = q.perfect();
            let runner = best - 8;
            let mut end = pipeline.place(q, ctx, &mut events).unwrap();
            assert_eq!(end.projections.len(), witnesses() + 1);
            assert_eq!(end.omitted, None);
            q.screened = Some(runner);
            end.refresh(q);
            assert_eq!(end.unseen, Some(runner));
            assert!(!end.near_repeat(q));
            // An entirely uncalled mate leaves no pending join. The same
            // copy is now an actual discarded witness.
            let qualities = (0..n).map(|i| (i, 0)).collect::<Vec<_>>();
            let batch = reads(&TEMPLATE[..n], &vec![b'N'; n], &qualities);
            let raw = batch.fragment(0).unwrap();
            let q = &prepare(raw, 1);
            let mut single = pipeline.place(q, ctx, &mut events).unwrap();
            assert_eq!(single.omitted, Some(runner));
            for deficit in [8, 7, 6, 4] {
                single.untraced = Some(best - deficit);
                single.refresh(q);
                assert!(single.near_repeat(q));
                assert_eq!(single.unseen, Some(best - deficit.min(MARGIN - 1)));
            }
        });
    }

    #[test]
    fn unpaired_ranking_depends_on_surviving_paths_not_input_layout() {
        let mut best = TEMPLATE[..75].to_vec();
        best[31] = b'A';
        let mut rival = best.clone();
        rival[31] = b'G';
        let masked = reads(
            &best,
            &[b'N'; 75],
            &(0..75).map(|i| (i, 0)).collect::<Vec<_>>(),
        );
        let novel = reads(
            &best,
            &TEMPLATE[85..].iter().rev().copied().collect::<Vec<_>>(),
            &[],
        );
        for copies in [witnesses() - 1, witnesses()] {
            let mut fasta = best.clone();
            for i in 0..copies {
                fasta.extend(format!("\n>copy{i}\n").bytes());
                fasta.extend(&rival);
            }
            with_reference(&fasta, |ctx| {
                for (input, count) in [(&masked, 1), (&novel, 2)] {
                    let raw = input.fragment(0).unwrap();
                    let mut job = Job::new(raw, ctx.interpreter.interpret_meth(raw));
                    assert_eq!(job.parts.len(), count);
                    let mut pipe = Pipeline::default();
                    pipe.search(std::slice::from_mut(&mut job), ctx).unwrap();
                    let record = pipe.finish(job, ctx, 500, &mut Events::default()).unwrap();
                    let r = record.as_record();
                    assert_eq!(r.sources.len(), 1);
                    assert_eq!(r.mapq, if copies < witnesses() { 26 } else { 16 });
                }
            });
        }
    }

    #[test]
    fn joint_terminal_clips_follow_the_observations_across_search_lengths() {
        let mut seq = TEMPLATE.to_vec();
        seq[146..150].fill(b'A');
        with_reference(&seq, |ctx| {
            for n in [99, 100, 110] {
                for errors in [0, 2, 3, 4] {
                    let mut read = seq[150 - n..150].to_vec();
                    read[n - errors..].fill(b'G');
                    let batch = reads(&read, &read, &[]);
                    let raw = batch.fragment(0).unwrap();
                    let mut job = Job::new(raw, ctx.interpreter.interpret_meth(raw));
                    assert!(job.parts[0].joint.is_some());
                    let mut pipe = Pipeline::default();
                    pipe.search(std::slice::from_mut(&mut job), ctx).unwrap();
                    let record = pipe.finish(job, ctx, 500, &mut Events::default()).unwrap();
                    let r = record.as_record();
                    assert_eq!(r.sources.len(), 1);
                    // A shared mismatch costs eight. A clip loses four
                    // points per shared base and opens on both reads.
                    let source = &r.sources[0];
                    let clip = n - consumed_query_len(source);
                    let full_loss = errors * 8;
                    let clip_loss = 4 * errors + 2 * residual::CLIP_OPEN as usize;
                    assert!(clip == 0 || clip == errors);
                    assert_eq!(
                        if clip == 0 { full_loss } else { clip_loss },
                        full_loss.min(clip_loss),
                        "length {n}, errors {errors}"
                    );
                    if errors != 0 {
                        assert!(!source.accepts(149), "length {n}, errors {errors}");
                    }
                }
            }
        });
    }

    #[test]
    fn a_clip_must_improve_the_physical_path_on_its_own_diagonal() {
        let n = 90;
        let mut seq = TEMPLATE[..n].to_vec();
        seq[n - 4..].fill(b'A');
        with_reference(&seq, |ctx| {
            // Either clip improves the representative. The joint path
            // pays two clip openings and only one mutation per column.
            for removed in [2, 4] {
                let end = n - removed;
                let mut read = seq.clone();
                read[end..].fill(b'G');
                let batch = reads(&read, &read, &[]);
                let raw = batch.fragment(0).unwrap();
                let extent = ctx.interpreter.interpret_meth(raw).with_reference_length(n);
                let evidence = FragmentEvidenceView::new(raw, &extent);
                let mut job = Job::new(raw, extent);
                let mut pipeline = Pipeline::default();
                pipeline
                    .search(std::slice::from_mut(&mut job), ctx)
                    .unwrap();
                let q = &job.parts[0];
                let idx = q
                    .arms
                    .iter()
                    .position(|a| a.read.arm.orientation == GenomicOrientation::Forward)
                    .unwrap();
                let query = &q.arms[idx].read;
                let diagonal = (2 * n - 8 * removed) as i32;
                let hit = Hit {
                    score: 2 * end as i32,
                    read: 0..end,
                    reference: 0..end as u64,
                    ops: vec![MATCH; end],
                };
                assert!(hit_scores(ctx, query, &hit).0 > diagonal);
                let mut choices = Choices::default();
                pipeline.offer_affine(
                    q,
                    ctx,
                    Some(evidence),
                    AffineOrigin {
                        idx,
                        start: 0,
                        diagonal,
                        high: false,
                    },
                    (&banded_sw::Profile::new(query), &hit),
                    &mut choices,
                );
                let clipped = 4 * end as i32 - 2 * residual::CLIP_OPEN;
                let full = (4 * n - 8 * removed) as i32;
                assert_eq!(
                    choices.hits.first().map(|h| h.score),
                    (clipped > full).then_some(clipped)
                );
            }
        });
    }

    fn decoys(seq: &[u8]) -> Vec<u8> {
        let mut fasta = seq.to_vec();
        for i in 0..6 {
            fasta.extend_from_slice(format!("\n>far{i}\n").as_bytes());
            // A remote random suffix is now provably irrelevant.
            // Keep enough near copies to exercise display exhaustion.
            let mut copy = seq[..seq.len().min(100)].to_vec();
            copy.resize(100, b'A');
            for j in [43, 54, 63] {
                copy[j] = crate::output::complement_base(copy[j]);
            }
            fasta.extend(copy);
        }
        fasta
    }

    fn add_decoys(q: &mut Query, ctx: MapperRunContext<'_>) {
        let a = q
            .arms
            .iter_mut()
            .find(|a| a.read.arm.orientation == GenomicOrientation::Forward)
            .unwrap();
        for c in &ctx.reference.contigs()[1..] {
            let start = c.base_offset as i64;
            if a.candidates.iter().any(|c| c.projected_start == start) {
                continue;
            }
            let Outcome::Complete(ev) = a.read.verify(ctx.reference, start, u32::MAX) else {
                panic!()
            };
            a.candidates.push(Candidate {
                projected_start: start,
                arm: a.read.arm,
                score: -(ev.cost as i32),
                trim: 0,
                state: State::Scored,
            });
        }
    }

    #[test]
    fn unplaced_partner_preserves_trace_and_deferred_bounds_on_either_side() {
        with_reference(TEMPLATE, |ctx| {
            for side in 0..2 {
                let mut ends = [&TEMPLATE[..141], &TEMPLATE[145..]];
                ends.rotate_left(side);
                let batch = reads(ends[0], ends[1], &[]);
                let raw = batch.fragment(0).unwrap();
                let mut job = Job::new(raw, ctx.interpreter.interpret_meth(raw));
                let mut pipe = Pipeline::default();
                pipe.search(std::slice::from_mut(&mut job), ctx).unwrap();
                assert_eq!(job.parts[1 - side].perfect(), 30);
                let q = &job.parts[side];
                let arm = q.arms[0].read.arm;
                let origin = AffineOrigin {
                    idx: 0,
                    start: 0,
                    diagonal: 244,
                    high: true,
                };
                for (replay, expected) in [(true, 274), (false, 270)] {
                    let mut found = [Choices::default(), Choices::default()];
                    let c = &mut found[side];
                    c.offer(
                        280,
                        vec![q.source(ctx.reference, arm, 0, 0..141, &[]).unwrap()],
                    );
                    c.deferred.push(origin.defer(270));
                    if replay {
                        c.replay.push(origin.defer(244));
                    }
                    let bounds = pipe
                        .close_affine(&job, &mut found, ctx, 10, None, None)
                        .unwrap();
                    let result = Choices::unpaired(found, &job.parts, bounds, ctx);
                    assert_eq!(result.unseen, Some(expected));
                }
            }
        });
    }

    #[test]
    fn a_consensus_lead_cannot_suppress_an_independent_replay_tie() {
        let batch = pair(TEMPLATE, 75, &[]);
        let raw = batch.fragment(0).unwrap();
        let mut genome = TEMPLATE.to_vec();
        genome[30] = b'G';
        with_reference(&genome, |ctx| {
            let mut job = Job::new(raw, ctx.interpreter.interpret_meth(raw));
            let mut pipe = Pipeline::default();
            pipe.search(std::slice::from_mut(&mut job), ctx).unwrap();
            let q = &job.parts[0];
            let idx = q
                .arms
                .iter()
                .position(|a| a.read.arm.orientation == GenomicOrientation::Forward)
                .unwrap();
            let arm = q.arms[idx].read.arm;
            let mut found = [Choices::default(), Choices::default()];
            found[0].offer(
                142,
                vec![q.source(ctx.reference, arm, 85, 0..75, &[]).unwrap()],
            );
            let rival = AffineOrigin {
                idx,
                start: 0,
                diagonal: 142,
                high: true,
            }
            .defer(142);
            found[0].replay.push(rival);
            assert!(pipe
                .close_affine(&job, &mut found, ctx, 10, None, Some(300))
                .is_none());
            assert_eq!(found[0].runner_score(), Some(142));
            assert!(!found[0].clear_lead());

            // Once a full prefix already attests the tie, additional
            // equally weak copies cannot change either decision.
            for start in 1..=witnesses() {
                found[0].offer(
                    142,
                    vec![q
                        .source(ctx.reference, arm, start as u64, 0..75, &[])
                        .unwrap()],
                );
            }
            found[0]
                .hits
                .sort_by(|a, b| emit::compare(ctx.reference, a, b));
            found[0].replay.push(rival);
            assert_eq!(
                pipe.close_affine(&job, &mut found, ctx, 10, None, Some(300)),
                Some([Some(292); 2])
            );
            assert!(!found[0].blocked);
        });
    }

    #[test]
    fn trace_pressure_preserves_late_winners_and_replays_close_rivals() {
        let batch = pair(TEMPLATE, 75, &[]);
        let raw = batch.fragment(0).unwrap();
        with_reference(&TEMPLATE.repeat(2), |ctx| {
            let mut job = Job::new(raw, ctx.interpreter.interpret_meth(raw));
            let mut pipe = Pipeline::default();
            pipe.search(std::slice::from_mut(&mut job), ctx).unwrap();
            let q = &job.parts[0];
            let idx = q
                .arms
                .iter()
                .position(|a| a.read.arm.orientation == GenomicOrientation::Forward)
                .unwrap();
            let arm = q.arms[idx].read.arm;
            let mut c = Choices::default();
            let mut origins = Vec::new();
            let mut offer = |start: usize, score| {
                let s = q
                    .source(ctx.reference, arm, start as u64, 0..75, &[])
                    .unwrap();
                c.offer(score, vec![s]);
                origins.push(Some(AffineOrigin {
                    idx,
                    start: start as i64,
                    diagonal: score,
                    high: true,
                }));
                c.compact_traces(ctx.reference, &mut origins);
            };
            for x in 1..=2 * mate_limit() {
                offer(x, 40);
            }
            offer(0, 150);
            c.hits.sort_by(|a, b| emit::compare(ctx.reference, a, b));
            assert!(!c.blocked);
            assert_eq!(c.hits[0].score, 150);
            assert!(c.replay.len() > mate_limit());
            let mut found = [c, Choices::default()];
            let mut paths = Paths::default();
            let other = &job.parts[1];
            found[1].offer(
                150,
                vec![other.source(ctx.reference, arm, 85, 0..75, &[]).unwrap()],
            );
            let price = job.price_pairs(
                ctx,
                10,
                false,
                found.each_mut(),
                &mut paths,
                &mut pipe.pairs,
            );
            assert_eq!(pipe.pairs[0].0 .0, 300);
            assert!(pipe
                .close_affine(&job, &mut found, ctx, 10, Some(&price), None)
                .is_some());
            assert_eq!(found[0].trace_bound, Some(190));
            assert!(!found[0].blocked);
            // The split resolver can return more tied paths than the arena
            // holds. Check both chemistries before excluding each one.
            for start in 0..=mate_limit() {
                let hit = Hit {
                    score: 50,
                    read: 0..60,
                    reference: start as u64..start as u64 + 60,
                    ops: vec![MATCH; 60],
                };
                found[0].pending.push((
                    residual::Resolution {
                        score: 50,
                        class: residual::Class::Clip,
                        pieces: vec![(arm, hit)],
                    },
                    Some(55),
                ));
            }
            assert!(pipe
                .close_affine(&job, &mut found, ctx, 10, Some(&price), None)
                .is_some());
            assert_eq!(found[0].trace_bound, Some(205));
            assert!(!found[0].blocked);
            found[0].replay.push(
                AffineOrigin {
                    idx,
                    start: TEMPLATE.len() as i64,
                    diagonal: 150,
                    high: true,
                }
                .defer(150),
            );
            assert!(pipe
                .close_affine(&job, &mut found, ctx, 10, Some(&price), None)
                .is_none());
            assert!(found[0].hits.iter().any(|h| h.score == 150
                && h.sources[0].intervals[0].reference_start == TEMPLATE.len() as u64));
        });
    }

    #[test]
    fn distant_overlap_bounds_do_not_require_merging_every_copy() {
        let batch = pair(TEMPLATE, 75, &[]);
        let raw = batch.fragment(0).unwrap();
        with_reference(TEMPLATE, |ctx| {
            let job = Job::new(raw, ctx.interpreter.interpret_meth(raw));
            let arm = Arm {
                orientation: GenomicOrientation::Forward,
                chemistry: ChemistryComparison::C2T,
            };
            let mut found = [Choices::default(), Choices::default()];
            for (side, start, score) in [(0, 0, 150), (0, 50, 24), (1, 85, 150)] {
                let s = job.parts[side]
                    .source(ctx.reference, arm, start, 0..75, &[])
                    .unwrap();
                found[side].offer(score, vec![s]);
            }
            let mut paths = Paths::default();
            let mut pairs = Vec::new();
            let price = job.price_pairs(ctx, 10, false, found.each_mut(), &mut paths, &mut pairs);
            assert_eq!(pairs[0].0 .0, 300);
            assert_eq!(price.unresolved, Some(174));
            assert!(paths.shared_scores.is_empty());
        });
    }

    #[test]
    fn a_tied_or_unresolved_mate_requires_the_same_scan_in_either_order() {
        let batch = pair(TEMPLATE, 75, &[]);
        let raw = batch.fragment(0).unwrap();
        with_reference(&TEMPLATE.repeat(2), |ctx| {
            let job = Job::new(raw, ctx.interpreter.interpret_meth(raw));
            let q = &job.parts[0];
            let arm = Arm {
                orientation: GenomicOrientation::Forward,
                chemistry: ChemistryComparison::C2T,
            };
            let mut c = Choices::default();
            for start in [0, 160] {
                c.offer(
                    150,
                    vec![q.source(ctx.reference, arm, start, 0..75, &[]).unwrap()],
                );
            }
            for concordant in [true, false] {
                assert!(c.needs_rescue(q, concordant));
                c.hits.reverse();
            }
            c.hits.pop();
            assert!(!c.needs_rescue(q, true));
            c.unseen = Some(150 - STABLE);
            assert!(c.needs_rescue(q, true));
        });
    }

    #[test]
    fn provisional_overlap_accounts_for_both_open_mask_clip_fees() {
        let seq = &TEMPLATE[..98];
        let batch = reads(
            &[seq, b"AA"].concat(),
            &[b"AA".as_slice(), seq].concat(),
            &[],
        );
        let raw = batch.fragment(0).unwrap();
        with_reference(&decoys(seq), |ctx| {
            let open = ctx.interpreter.interpret_meth(raw);
            let open = open.without_direct_overlap().unwrap_or(open);
            let mut job = Job::new(raw, open.with_reference_length(98));
            let mut pipeline = Pipeline::default();
            pipeline
                .search(std::slice::from_mut(&mut job), ctx)
                .unwrap();
            let q = &mut job.parts[0];
            let evidence = FragmentEvidenceView::new(raw, &open);
            assert_eq!(
                q.joint.as_ref().unwrap().clip_fee(evidence.mapping_mask()),
                12
            );
            add_decoys(q, ctx);
            let mut result = pipeline
                .place_single(q, ctx, &mut Events::default(), evidence)
                .unwrap();
            assert_eq!(q.affine.borrow().len(), 4);
            let best = result.hits[0].score;
            assert_eq!(best, 380);
            assert!(result.untraced.is_some());
            assert!(result.unseen.unwrap() <= best - MARGIN);
            let record = emit::capture(
                ctx.reference,
                evidence,
                &mut result.hits,
                result.unseen,
                MARGIN,
                false,
                false,
            );
            assert!(record.as_record().sources[0]
                .effective_acceptance()
                .is_some());
        });
    }

    #[test]
    fn isolated_joint_disagreement_does_not_create_a_search_limit() {
        let seq = &TEMPLATE[..52];
        let batch = pair(seq, 52, &[25]);
        let raw = batch.fragment(0).unwrap();
        with_reference(seq, |ctx| {
            let mut job = Job::new(raw, ctx.interpreter.interpret_meth(raw));
            let mut pipeline = Pipeline::default();
            pipeline
                .search(std::slice::from_mut(&mut job), ctx)
                .unwrap();
            let q = &job.parts[0];
            let a = q
                .arms
                .iter()
                .find(|a| a.read.arm.orientation == GenomicOrientation::Forward)
                .unwrap();
            assert!(
                q.profile(ctx, &a.read, &mut [fragment::Column::default(); MAX_BASES])
                    .baseline
                    > 0
            );
            assert_eq!(a.decision.winner.unwrap().1.cost, 0);
            let record = pipeline
                .finish(job, ctx, 500, &mut Events::default())
                .unwrap();
            assert!(!record.as_record().search_limited);
        });
    }

    #[test]
    fn distant_untraced_decoys_cannot_explain_a_concordant_mate() {
        let right: Vec<_> = TEMPLATE[..100].iter().rev().copied().collect();
        let genome = [TEMPLATE, &right].concat();
        let batch = reads(&genome[..100], &right, &[(30, 20), (55, 20)]);
        let raw = batch.fragment(0).unwrap();
        with_reference(&decoys(&genome), |ctx| {
            let mut job = Job::new(raw, ctx.interpreter.interpret_meth(raw));
            let mut pipeline = Pipeline::default();
            pipeline
                .search(std::slice::from_mut(&mut job), ctx)
                .unwrap();
            assert_eq!(job.parts.len(), 2);
            add_decoys(&mut job.parts[0], ctx);
            assert_eq!(
                pipeline
                    .place(&job.parts[1], ctx, &mut Events::default())
                    .unwrap()
                    .hits[0]
                    .score,
                188
            );
            let mut events = Events::default();
            let first = pipeline.place(&job.parts[0], ctx, &mut events).unwrap();
            assert!(!first.deferred.is_empty());
            let record = pipeline.finish(job, ctx, 500, &mut events).unwrap();
            let r = record.as_record();
            assert_eq!(r.mapq, 60);
            assert!(r.sources.iter().all(|s| s.effective_acceptance().is_some()));
        });
    }

    #[test]
    fn same_diagonal_low_quality_clips_do_not_compete_with_the_full_read() {
        for shared in [true, false] {
            let right = if shared {
                TEMPLATE[60..].to_vec()
            } else {
                TEMPLATE[..100].iter().rev().copied().collect()
            };
            let genome = if shared {
                TEMPLATE.to_vec()
            } else {
                [TEMPLATE, &right].concat()
            };
            let batch = reads(&genome[..100], &right, &[(0, 10)]);
            let raw = batch.fragment(0).unwrap();
            with_reference(&genome, |ctx| {
                let initial = ctx.interpreter.interpret_meth(raw);
                let mut job = Job::new(raw, initial.without_direct_overlap().unwrap_or(initial));
                let mut pipeline = Pipeline::default();
                pipeline
                    .search(std::slice::from_mut(&mut job), ctx)
                    .unwrap();
                let q = &job.parts[1];
                let mut events = Events::default();
                let choices = pipeline.place(q, ctx, &mut events).unwrap();
                assert_eq!(choices.hits[0].score, 196);
                assert!(!choices
                    .hits
                    .iter()
                    .any(|h| matches!(consumed_query_len(&h.sources[0]), 98 | 99)));
                let record = pipeline.finish(job, ctx, 500, &mut events).unwrap();
                assert_eq!(record.as_record().mapq, 60);
                assert!(record
                    .as_record()
                    .sources
                    .iter()
                    .all(|s| s.effective_acceptance().is_some()));
            });
        }
    }

    #[test]
    fn improving_clips_shifted_hits_and_indels_survive_on_a_clean_arm() {
        let batch = reads(&TEMPLATE[..100], &TEMPLATE[60..], &[]);
        let raw = batch.fragment(0).unwrap();
        with_reference(TEMPLATE, |ctx| {
            let initial = ctx.interpreter.interpret_meth(raw);
            let mut job = Job::new(raw, initial.without_direct_overlap().unwrap_or(initial));
            let mut pipeline = Pipeline::default();
            pipeline
                .search(std::slice::from_mut(&mut job), ctx)
                .unwrap();
            let q = &job.parts[0];
            let idx = q
                .arms
                .iter()
                .position(|a| a.read.arm.orientation == GenomicOrientation::Forward)
                .unwrap();
            let profile = banded_sw::Profile::new(&q.arms[idx].read);
            for (diagonal, start, op, expected) in [
                (196, 1, MATCH, false),
                (192, 1, MATCH, false),
                (190, 1, MATCH, true),
                (196, 2, MATCH, true),
                (196, 1, AlignedOp::Insertion, true),
                (196, 1, AlignedOp::Deletion, true),
            ] {
                let mut hit = Hit {
                    score: 198,
                    read: 1..100,
                    reference: start..start + 99,
                    ops: vec![MATCH; 99],
                };
                match op {
                    AlignedOp::Insertion => {
                        hit.ops[45] = op;
                        hit.reference.end -= 1;
                        hit.score -= 10;
                    }
                    AlignedOp::Deletion => {
                        hit.ops.insert(45, op);
                        hit.reference.end += 1;
                        hit.score -= 8;
                    }
                    _ => {}
                }
                let mut choices = Choices::default();
                pipeline.offer_affine(
                    q,
                    ctx,
                    None,
                    AffineOrigin {
                        idx,
                        start: 0,
                        diagonal,
                        high: false,
                    },
                    (&profile, &hit),
                    &mut choices,
                );
                assert_eq!(!choices.hits.is_empty(), expected);
            }
        });
    }
}
