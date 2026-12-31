//! Close only margins that can still change a decision.
use super::*;

impl Choices {
    // The runner and the excluded path are both measured against the
    // same observations. Equality with a search ceiling proves no tie.
    pub(super) fn near_repeat(&self, q: &Query) -> bool {
        let tied = self.hits.get(1).is_some_and(|runner| {
            Some(runner.score) == self.omitted && self.hits[0].score - runner.score <= 8
        });
        // Separately, an unresolved repeat within one substitution
        // still prevents a certificate, even without a measured runner.
        tied || q
            .arms
            .iter()
            .any(|s| s.decision.capped && s.decision.exhausted_cost <= 8)
    }

    pub(super) fn set_bound(&mut self, q: &Query, mut bound: Option<i32>) {
        if let (Some(best), Some(upper)) = (self.hits.first(), bound.as_mut())
            && self.near_repeat(q)
        {
            *upper = (*upper).max(best.score - MARGIN + 1);
        }
        self.unseen = bound;
    }

    pub(super) fn refresh(&mut self, q: &Query) {
        debug_assert!(q.joint.is_none());
        let mut bound = self.omitted.max(self.untraced).max(q.screened);
        for a in &q.arms {
            let d = a.decision;
            if d.capped || d.overflow {
                bound = bound.max(Some(q.perfect() - d.exhausted_cost));
            }
        }
        if self.hits.first().is_some_and(|h| h.score < q.perfect()) && q.keyless_orientation() {
            bound = Some(q.perfect());
            self.certified = false;
        }
        self.set_bound(q, bound);
    }
}
impl Pipeline {
    pub(super) fn refine_pair(
        &mut self,
        job: &mut Job<'_>,
        placements: &mut [Choices; 2],
        ctx: MapperRunContext<'_>,
        events: &mut Events,
        paths: &Choices,
        [budget, quota]: [&mut usize; 2],
    ) -> SearchResult<bool> {
        // Compare physical products, including shared refunds and the
        // same global opening as final capture. Do not spend a proof
        // allowance once an explicit rival already blocks this margin.
        let best = self.pairs[0].0 .0;
        let prior = paths.hits.first().map(|h| h.score);
        let score = prior.map_or(best, |s| s.max(best));
        let capped = self.pairs.get(1).is_some_and(|p| score - p.0 .0 < MARGIN)
            || paths.hits.get(1).is_some_and(|h| score - h.score < MARGIN);
        let required = job.parts[0].perfect() + job.parts[1].perfect() - score + MARGIN;
        let anchors = placements.each_ref().map(|c| c.clear_lead());
        let deficits: [i32; 2] = std::array::from_fn(|m| {
            let c = &placements[m];
            job.parts[m].perfect() - c.hits[0].score.max(c.unseen.unwrap_or(i32::MIN))
        });
        for (m, (q, c)) in job.parts.iter_mut().zip(placements).enumerate() {
            if c.unseen.is_none_or(|u| u <= q.perfect() - required) {
                continue;
            }
            // A whole-read floor cannot rank a split prefix. Discover
            // the missing arm even when a rival already caps MAPQ.
            let flank = anchors[1 - m]
                && q.arms.iter().all(|a| a.continued == 0)
                && q.perfect() - c.hits[0].score >= residual::LOCAL_SPLIT
                && required >= residual::global_split(ctx.mode, ctx.reference.base_count())
                && (c.missing_flank(q)
                    || c.hits[0].sources.len() > 1
                    || c.hits[0].sources[0].intervals.iter().any(|i| !i.is_match()));
            if capped && !flank {
                continue;
            }
            let target = (required - deficits[1 - m]).max(9);
            match q.refine(ctx, [target; 2], required, flank, budget, quota)? {
                Refinement::Unchanged => continue,
                Refinement::BoundsChanged => c.refresh(q),
                Refinement::AddedCandidates => {
                    // close_affine drained the old replay and resolver queues.
                    // The new placement replaces all geometric descriptors.
                    debug_assert!(c.replay.is_empty() && c.pending.is_empty());
                    c.projections = Vec::new();
                    c.deferred = Vec::new();
                    c.augment(self.place(q, ctx, events)?, q, ctx.reference)
                }
            }
            return Ok(true);
        }
        Ok(false)
    }
}

impl Job<'_> {
    // Each candidate supplies the left or right window of a longer
    // insert. Construct the Open geometry only after a feasible window
    // appears. Carry the two verified starts into its search.
    pub(super) fn alternate(
        &self,
        open: FragmentInterpretation,
        choices: &Choices,
        ctx: MapperRunContext<'_>,
        gap: u64,
    ) -> Option<Self> {
        let [q] = self.parts.as_slice() else {
            return None;
        };
        let best = choices.hits.first()?;
        let [source] = best.sources.as_slice() else {
            return None;
        };
        if q.bases.len() > MAX_BASES || q.joint.is_none() {
            return None;
        }
        let arm = source_arm(source);
        let c = &ctx.reference.contigs()[source.contig_id as usize];
        let first = c.base_offset + source.intervals[0].reference_start;
        let end = c.base_offset + source.intervals.last()?.reference_end();
        let left = usize::from(arm.orientation == GenomicOrientation::Reverse);
        let evidence = FragmentEvidenceView::new(self.raw, &open);
        let lengths = ReadRole::ALL.map(|r| {
            let range = evidence.mapping_mask().range(r);
            range.end - range.start
        });
        let (a, b) = (lengths[left], lengths[1 - left]);
        let n = q.raw.len() as u64;
        if a.max(b) > n || a + b <= n || end - first < a.max(b) {
            return None;
        }
        let mut windows = q
            .arms
            .iter()
            .filter(|s| s.read.arm.orientation == arm.orientation)
            .flat_map(|s| &s.candidates)
            .filter_map(|h| {
                let p = u64::try_from(h.projected_start).ok()?;
                if p < c.base_offset || p + n > c.base_offset + c.base_length {
                    return None;
                }
                let (x, y) = if p + n < end {
                    (p, end - b)
                } else if p > first {
                    (first, p + n - b)
                } else {
                    return None;
                };
                (y >= x && (y - x).saturating_sub(a) <= gap).then_some([x, y])
            })
            .peekable();
        windows.peek()?;
        let mut job = Self::new(self.raw, open);
        if job.parts.len() != 2
            || job
                .parts
                .iter()
                .zip(lengths)
                .any(|(p, n)| p.raw.len() as u64 != n)
        {
            return None;
        }
        let reads = [job.parts[0].prepare(arm), job.parts[1].prepare(arm)];
        let threshold = 2 * (a + b) as i32 - best.score + MARGIN;
        'window: for [x, y] in windows {
            let starts = [[x, y][left], [y, x][left]];
            let mut loss = [0; 2];
            let mut proposed = [None; 2];
            for m in 0..2 {
                let start = starts[m] as i64;
                let neutral = ctx.mode == AnalysisMode::Meth;
                let Outcome::Complete(ev) = reads[m].verify(
                    ctx.reference,
                    start,
                    if neutral { u32::MAX } else { threshold as u32 },
                ) else {
                    continue 'window;
                };
                loss[m] = if neutral {
                    job.parts[m].perfect()
                        - residual::neutral_score(&reads[m], start, &ev, ctx.reference)
                } else {
                    ev.cost as i32
                };
                if loss[m] >= threshold {
                    continue 'window;
                }
                proposed[m] = Some(Candidate {
                    projected_start: start,
                    arm,
                    score: -(ev.cost as i32),
                    state: State::Scored,
                    trim: 0,
                });
            }
            if x + a <= y {
                if loss[0] + loss[1] >= threshold {
                    continue;
                }
            } else {
                let hit = |m: usize| {
                    let p = &job.parts[m];
                    let s = p.source(ctx.reference, arm, starts[m], 0..p.raw.len(), &[])?;
                    Some(Hypothesis::new(p.perfect() - loss[m], vec![s]))
                };
                let Some((_, path)) = hit(0).and_then(|l| job.merge(&l, &hit(1)?)) else {
                    continue;
                };
                if fragment::score(ctx, evidence, &path) <= best.score - MARGIN {
                    continue;
                }
            }
            for (part, nominee) in job.parts.iter_mut().zip(proposed) {
                part.alternate = nominee;
            }
            return Some(job);
        }
        None
    }
}
