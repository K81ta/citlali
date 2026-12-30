//! Close only margins that can still change a decision.
use super::*;

impl Query {
    pub(super) fn physical_bound(&self, ctx: MapperRunContext<'_>, a: &Search) -> (i32, i32) {
        if let Some(pair) = a.physical.get() {
            return pair;
        }
        let mut scratch = [fragment::Column::default(); MAX_BASES];
        let p = self.profile(ctx, a.arm, &mut scratch);
        let pair = (p.baseline, p.loss(a.arm, &a.keys));
        a.physical.set(Some(pair));
        pair
    }

    pub(super) fn refine(
        &mut self,
        ctx: MapperRunContext<'_>,
        targets: [i32; 2],
        required: i32,
        flanks: bool,
        budget: &mut usize,
        quota: &mut usize,
    ) -> SearchResult<bool> {
        let mut changed = false;
        let keyless = self.keyless_orientation();
        for i in 0..self.arms.len() {
            let a = &self.arms[i];
            if !a.decision.capped || a.decision.overflow {
                continue;
            }
            let mut scratch = [fragment::Column::default(); MAX_BASES];
            let joint = self.joint.is_some();
            let profile = if joint {
                Some(self.profile(ctx, a.arm, &mut scratch))
            } else if ctx.mode != AnalysisMode::Meth {
                Some(fragment::Profile::marginal(
                    &mut scratch,
                    self.phred.iter().map(|&q| COSTS[usize::from(q)]),
                    residual::global_split(ctx.mode, ctx.reference.base_count()),
                ))
            } else {
                None
            };
            let baseline = profile.as_ref().map_or(0, |p| p.baseline);
            let loss = if joint {
                a.physical
                    .get()
                    .map_or_else(|| profile.as_ref().unwrap().loss(a.arm, &a.keys), |x| x.1)
            } else {
                profile
                    .as_ref()
                    .map_or(a.decision.exhausted_cost, |p| p.loss(a.arm, &a.keys))
            };
            let a = &mut self.arms[i];
            if joint {
                a.physical.set(Some((baseline, loss)));
            } else {
                changed |= a.decision.exhausted_cost != loss;
                a.decision.exhausted_cost = loss;
            }
            // Both the incumbent deficit and the path loss already
            // include the unavoidable disagreement on shared columns.
            if loss >= required || *budget == 0 || a.decision.repeat_count > *budget {
                continue;
            }
            a.price(ctx, true);
            let mut plan = a.select(
                if keyless { None } else { profile.as_ref() },
                targets,
                *budget,
            );
            if flanks && plan.selected == 0 {
                plan = a.discover(i, required, *budget, joint);
            }
            if plan.selected == 0 {
                continue;
            }
            let query = prepare_query(a.arm, &self.bases, &self.phred, &COSTS);
            let floor = if flanks {
                24
            } else {
                // A full representative diagonal cannot lose more than
                // the physical path. A single-query target already
                // includes the complete reporting margin.
                let reserve = if joint { 0 } else { STABLE - MARGIN };
                (2 * self.bases.len() as i32 - required - reserve).max(24)
            };
            let spent = a.consume(ctx, &self.bases, &query, &plan, floor, quota)?;
            *budget -= spent;
            if floor > 24 && spent != 0 {
                self.screened = self.screened.max(Some(floor - 1));
            }
            if let Some(p) = profile
                && a.decision.capped
            {
                let updated = p.loss(a.arm, &a.keys);
                if joint {
                    a.physical.set(Some((baseline, updated)));
                } else {
                    a.decision.exhausted_cost = updated;
                }
            }
            changed = true;
        }
        Ok(changed)
    }
}
impl Choices {
    // No new finalist or flank. Only the discovery ceiling changed.
    pub(super) fn refresh(&mut self, q: &Query) {
        self.omitted = self.omitted.max(q.screened);
        self.unlocated = self.unlocated.max(q.screened);
        self.unseen = self.omitted;
        self.copies = 0;
        for a in &q.arms {
            let d = a.decision;
            if d.capped {
                self.copies = self.copies.saturating_add(d.repeat_count);
            }
            if d.capped || d.overflow {
                self.unseen = self.unseen.max(Some(q.perfect() - d.exhausted_cost));
            }
        }
        self.one_edit = false;
        if self.hits.first().is_some_and(|h| h.score < q.perfect()) && q.keyless_orientation() {
            self.unseen = Some(q.perfect());
            self.certified = false;
        }
        if let (Some(best), Some(bound)) = (self.hits.first(), self.unseen.as_mut()) {
            if (self.hits.get(1).is_some_and(|h| h.score == *bound) && best.score - *bound <= 8)
                || q.arms
                    .iter()
                    .any(|s| s.decision.capped && s.decision.exhausted_cost <= 8)
            {
                self.one_edit = true;
                *bound = (*bound).max(best.score - MARGIN + 1);
            }
        }
    }
}
impl Pipeline {
    pub(super) fn refine_pair(
        &mut self,
        job: &mut Job<'_>,
        placements: &mut [Choices; 2],
        ctx: MapperRunContext<'_>,
        events: &mut Events,
        previous: Option<(&Job<'_>, &Choices)>,
        budget: &mut usize,
    ) -> SearchResult<bool> {
        // Compare physical products, including shared refunds and the
        // actual copy-dependent discordance cost. Do not spend a proof
        // allowance once an explicit rival already blocks this margin.
        let best = self.pairs[0].0 .0;
        let prior = previous.and_then(|(_, p)| p.hits.first()).map(|h| h.score);
        let score = prior.map_or(best, |s| s.max(best));
        let capped = self.pairs.get(1).is_some_and(|p| score - p.0 .0 < MARGIN)
            || previous
                .is_some_and(|(_, p)| p.hits.get(1).is_some_and(|h| score - h.score < MARGIN));
        let required = job.parts[0].perfect() + job.parts[1].perfect() - score + MARGIN;
        let anchors = placements.each_ref().map(|c| c.clear_lead());
        let deficits: [i32; 2] = std::array::from_fn(|m| {
            let c = &placements[m];
            job.parts[m].perfect() - c.hits[0].score.max(c.unseen.unwrap_or(i32::MIN))
        });
        let mut quota = 2 * arm_budget();
        let mut changed = false;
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
            let before = quota;
            let target = (required - deficits[1 - m]).max(9);
            if q.refine(ctx, [target; 2], required, flank, budget, &mut quota)? {
                changed = true;
                if before == quota {
                    c.refresh(q);
                } else {
                    c.augment(self.place(q, ctx, events)?, Discovery::REFINEMENT, q);
                }
            }
        }
        Ok(changed)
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
        if q.bases.len() > MAX_BASES || q.single_role {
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
            .filter(|s| s.arm.orientation == arm.orientation)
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
                    Some(Hypothesis {
                        discovery: Discovery::PROJECTION,
                        score: p.perfect() - loss[m],
                        sources: vec![s],
                        unseen: None,
                        split_bounds: vec![],
                    })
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
