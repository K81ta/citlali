//! Incremental proof of a margin from the unvisited posting lists.
//! Retain the existing candidates and their verified scores across batches.
use super::*;
use crate::mapper::engine::verify::NeutralProfile;

impl Query {
    // Fast rejection is conditional on the full diagonal. Keep the
    // rejected key as a possible split seed, and the floor as a rank
    // bound. A new competitive start takes the normal discovery path.
    fn screen(
        &self,
        ctx: MapperRunContext<'_>,
        i: usize,
        query: &Prepared,
        plan: &RepeatPlan,
        floor: i32,
    ) -> SearchResult<bool> {
        let arm = &self.arms[i];
        let index = ctx
            .index
            .iter()
            .find(|s| s.space() == arm.arm.space())
            .unwrap();
        let mut neutral = (ctx.mode == AnalysisMode::Meth)
            .then(|| NeutralProfile::new(arm.arm, &self.bases, query.penalties(), ctx.reference));
        let costs = CostProfile::new(query);
        let limit = (self.perfect() - floor) as u32;
        let n = self.bases.len() as u64;
        let mut cursor = crate::search::ContigCursor::new(ctx.reference);
        for (k, range) in &plan.runs {
            let offset = arm.keys[*k].start();
            let check = |p| index.projected_at(p, offset);
            let mut positions = range.clone().map(check);
            let last_first = offset * 2 < self.bases.len();
            let prefetch = |x: i64| {
                let p = x.saturating_add(if last_first { n as i64 - 1 } else { 0 });
                if p >= 0 && (p as u64) < ctx.reference.base_count() {
                    ctx.reference.prefetch(p as u64);
                }
            };
            let mut ahead = [None; 16];
            for p in &mut ahead {
                *p = positions.next().transpose()?;
                if let Some(x) = p {
                    prefetch(*x);
                }
            }
            let mut slot = 0;
            while let Some(x) = ahead[slot] {
                ahead[slot] = positions.next().transpose()?;
                if let Some(p) = ahead[slot] {
                    prefetch(p);
                }
                slot = (slot + 1) % ahead.len();
                if x < 0
                    || !costs.can_reach(
                        ctx.reference,
                        x as u64,
                        limit,
                        neutral.is_some(),
                        last_first,
                    )
                {
                    continue;
                }
                let possible = if let Some(profile) = &mut neutral {
                    profile
                        .score(x, floor)
                        .is_none_or(|v| v[0].max(v[1]) >= floor)
                } else {
                    x >= 0
                        && cursor.locate(x as u64, n).is_some()
                        && matches!(
                            costs.verify_checked(ctx.reference, x as u64, limit),
                            Outcome::Complete(_)
                        )
                };
                if possible && !arm.candidates.iter().any(|c| c.projected_start == x) {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    // A whole posting list can be unaffordable even when the combinations
    // needed for this pair's margin are cheap. Simulate the interval proof
    // first. Remove every expensive key whose absence leaves it sufficient.
    pub(super) fn close_margin(
        &mut self,
        ctx: MapperRunContext<'_>,
        marginal: Option<&fragment::Profile>,
        target: i32,
        required: i32,
        budget: &mut usize,
    ) -> SearchResult<bool> {
        if *budget == 0 || self.keyless_orientation() {
            return Ok(false);
        }
        let mut changed = false;
        for i in 0..self.arms.len() {
            let s = &self.arms[i];
            let d = s.decision;
            let available = (*budget).min(2 * arm_budget());
            if !d.capped || d.overflow || d.repeat_count > available {
                continue;
            }
            let mut scratch = [fragment::Column::default(); MAX_BASES];
            let joint = marginal
                .is_none()
                .then(|| self.profile(ctx, s.arm, &mut scratch));
            let profile = marginal.or(joint.as_ref()).unwrap();
            let target = target + profile.baseline;
            let floor = self.perfect() - required - profile.baseline - STABLE;
            if floor <= 24 || target > profile.split || profile.loss(s.arm, &s.keys) >= target {
                continue;
            }
            let index = ctx
                .index
                .iter()
                .find(|x| x.space() == s.arm.space())
                .unwrap();
            let mut options = Vec::new();
            for (k, key) in s.keys.iter().enumerate() {
                if matches!(key.status, Status::Pending | Status::CappedRepeat) {
                    let word = key.permuted();
                    let r = index.isolate_tag_range(index.bucket_range(word), index.tag(word));
                    options.push((k, r));
                }
            }
            options.sort_unstable_by_key(|(k, r)| (r.len(), *k));
            let mut keys = s.keys.clone();
            let mut run = RepeatPlan {
                arm: i,
                cost: 0,
                selected: 0,
                runs: vec![],
            };
            for (k, r) in &options {
                if run.cost + r.len() > available {
                    break;
                }
                keys[*k].status = Status::ExaminedComplete;
                run.selected |= 1 << k;
                run.cost += r.len();
            }
            if run.selected == 0 || profile.loss(s.arm, &keys) < target {
                continue;
            }
            let mut remainder = usize::MAX;
            for (k, r) in options.into_iter().rev() {
                if run.selected & (1 << k) != 0 {
                    keys[k].status = s.keys[k].status;
                    if profile.loss(s.arm, &keys) < target {
                        keys[k].status = Status::ExaminedComplete;
                        run.runs.push((k, r));
                        continue;
                    }
                    run.cost -= r.len();
                    run.selected ^= 1 << k;
                }
                remainder = remainder.min(r.len());
            }
            if run.selected == 0 {
                continue;
            }
            *budget -= run.cost;
            if !self.screen(ctx, i, &self.prepare(s.arm), &run, floor)? {
                continue;
            }
            self.screened = self.screened.max(Some(floor - 1));
            let a = &mut self.arms[i];
            a.keys = keys;
            a.split_pruned |= run.selected;
            a.continued += run.cost;
            if marginal.is_some() {
                a.decision.exhausted_cost = profile.loss(a.arm, &a.keys);
            }
            a.decision.capped = remainder != usize::MAX;
            a.decision.repeat_count = if a.decision.capped { remainder } else { 0 };
            changed = true;
        }
        Ok(changed)
    }

    // Price the unvisited portion of an arm without replaying the ring.
    // Complete it only if the resulting certificate can change the margin.
    pub(super) fn finish_keys(
        &mut self,
        ctx: MapperRunContext<'_>,
        required: i32,
        budget: &mut usize,
    ) -> SearchResult<bool> {
        let mut changed = false;
        for i in 0..self.arms.len() {
            let s = &self.arms[i];
            let d = s.decision;
            if !d.capped || d.overflow || *budget == 0 {
                continue;
            }
            let mut scratch = [fragment::Column::default(); MAX_BASES];
            let joint = self
                .joint
                .as_ref()
                .map(|_| self.profile(ctx, s.arm, &mut scratch));
            let proved = joint.as_ref().map_or(d.exhausted_cost, |profile| {
                profile.loss(s.arm, &s.keys) - profile.baseline
            });
            if proved >= required {
                continue;
            }
            let fallback = (*budget).min(arm_budget().saturating_sub(s.continued));
            let available = *budget;
            if d.repeat_count > available {
                continue;
            }
            let index = ctx
                .index
                .iter()
                .find(|x| x.space() == s.arm.space())
                .unwrap();
            let mut run = RepeatPlan {
                arm: i,
                cost: 0,
                selected: 0,
                runs: vec![],
            };
            for (k, key) in s.keys.iter().enumerate() {
                if !matches!(key.status, Status::Pending | Status::CappedRepeat) {
                    continue;
                }
                let word = key.permuted();
                let r = index.isolate_tag_range(index.bucket_range(word), index.tag(word));
                run.cost += r.len();
                if run.cost > available {
                    break;
                }
                run.runs.push((k, r));
                run.selected |= 1 << k;
            }
            if run.cost > available || run.selected == 0 {
                continue;
            }
            let query = self.prepare(s.arm);
            let baseline = joint.as_ref().map_or(0, |p| p.baseline);
            let floor = (self.perfect() - required - baseline - STABLE).max(24);
            if (floor > 24 || run.cost > fallback) && self.screen(ctx, i, &query, &run, floor)? {
                *budget -= run.cost;
                self.screened = self.screened.max(Some(floor - 1));
                let arm = &mut self.arms[i];
                arm.continued += run.cost;
                arm.decision.capped = false;
                arm.decision.repeat_count = 0;
                arm.decision.rescue = Default::default();
                for (k, range) in run.runs {
                    arm.keys[k].status = if range.is_empty() {
                        Status::BrokenZeroHits
                    } else {
                        arm.split_pruned |= 1 << k;
                        Status::ExaminedComplete
                    };
                }
            } else {
                if run.cost > fallback {
                    continue;
                }
                *budget -= run.cost;
                let arm = &mut self.arms[i];
                for &(k, _) in &run.runs {
                    arm.keys[k].status = Status::CappedRepeat;
                }
                let profile = (ctx.mode != AnalysisMode::Meth).then_some(&query);
                arm.complete_repeats(query.penalties(), profile, ctx, run)?;
            }
            changed = true;
        }
        Ok(changed)
    }
}
impl Choices {
    // No new finalist or flank. Only the discovery ceiling changed.
    fn refresh(&mut self, q: &Query) {
        self.omitted = self.omitted.max(q.screened);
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
    #[allow(clippy::too_many_arguments)]
    pub(super) fn refine_pair(
        &mut self,
        job: &mut Job<'_>,
        placements: &mut [Choices; 2],
        ctx: MapperRunContext<'_>,
        events: &mut Events,
        gap: u64,
        previous: Option<(&Job<'_>, &Choices)>,
        budget: &mut usize,
    ) -> SearchResult<()> {
        if placements.iter().all(|x| !x.hits.is_empty()) {
            let left = &placements[0].hits[0];
            let right = &placements[1].hits[0];
            let overlap = overlap::possible(left, right);
            let incumbent = left.score + right.score
                - if overlap || adjacent(left, right, gap) {
                    0
                } else {
                    residual::global_split(ctx.mode, ctx.reference.base_count())
                };
            let score = previous
                .and_then(|(_, p)| p.hits.first())
                .map_or(incumbent, |h| h.score.max(incumbent));
            let required = job.parts[0].perfect() + job.parts[1].perfect() - score + MARGIN;
            let deficits: [i32; 2] = std::array::from_fn(|m| {
                let c = &placements[m];
                job.parts[m].perfect() - c.hits[0].score.max(c.unseen.unwrap_or(i32::MIN))
            });
            for (m, (q, c)) in job.parts.iter_mut().zip(placements).enumerate() {
                if c.unseen.is_none_or(|u| u <= q.perfect() - required) {
                    continue;
                }
                let before = q.arms.iter().map(|s| s.candidates.len()).sum::<usize>();
                let mut changed = q.finish_keys(ctx, required, budget)?;
                // Re-use all completed intervals, even overlapping ones.
                // The neutral alphabet has context-dependent free edits.
                if ctx.mode != AnalysisMode::Meth && q.arms.iter().any(|a| a.decision.capped) {
                    let global = residual::global_split(ctx.mode, ctx.reference.base_count());
                    let mut scratch = [fragment::Column::default(); MAX_BASES];
                    let profile = fragment::Profile::marginal(
                        &mut scratch,
                        q.phred.iter().map(|&q| COSTS[usize::from(q)]),
                        global,
                    );
                    for a in &mut q.arms {
                        if a.decision.capped && !a.decision.overflow {
                            let cost = profile.loss(a.arm, &a.keys);
                            changed |= cost != a.decision.exhausted_cost;
                            a.decision.exhausted_cost = cost;
                        }
                    }
                    let target = (required - deficits[1 - m]).max(9);
                    changed |= q.close_margin(ctx, Some(&profile), target, required, budget)?;
                }
                if changed {
                    if before == q.arms.iter().map(|s| s.candidates.len()).sum::<usize>() {
                        c.refresh(q);
                    } else {
                        *c = self.place(q, ctx, events)?;
                    }
                }
            }
        }
        Ok(())
    }
}

impl Job<'_> {
    // A placement certificate for a merged read only covers its insert.
    // A different nominated diagonal can put one end beside the other,
    // including the case where the merged placement contains an indel.
    // Check the two complete raw windows before reopening the full search.
    pub(super) fn alternate_insert(
        &self,
        open: FragmentInterpretation,
        choices: &Choices,
        ctx: MapperRunContext<'_>,
        gap: u64,
    ) -> bool {
        let [q] = self.parts.as_slice() else {
            return false;
        };
        let Some(best) = choices.hits.first() else {
            return false;
        };
        let [source] = best.sources.as_slice() else {
            return false;
        };
        if q.bases.len() > MAX_BASES || q.single_role {
            return false;
        }
        let arm = source_arm(source);
        let c = &ctx.reference.contigs()[source.contig_id as usize];
        let origin = c.base_offset;
        let first = origin + source.intervals[0].reference_start;
        let end = origin + source.intervals.last().unwrap().reference_end();
        let left = usize::from(arm.orientation == GenomicOrientation::Reverse);
        let mask = FragmentEvidenceView::new(self.raw, &open).mapping_mask();
        let lengths = ReadRole::ALL.map(|m| {
            let r = mask.range(m);
            r.end - r.start
        });
        let a = lengths[left];
        let b = lengths[1 - left];
        let n = q.bases.len() as u64;
        if a.max(b) > n || a + b <= n || end - first < a.max(b) {
            return false;
        }
        // A gapped path can shift all the projected starts of a flank.
        // If it costs as much as an independent origin, let both ends
        // nominate their own diagonals before settling the geometry.
        if source.intervals.iter().any(|i| !i.is_match())
            && 2 * (a + b) as i32 - best.score
                >= residual::global_split(ctx.mode, ctx.reference.base_count())
        {
            return true;
        }
        let probes = std::cell::OnceCell::new();
        let verify = |x: u64, y: u64| {
            let prepared = probes.get_or_init(|| {
                let other = Job::new(self.raw, open);
                let parts = &other.parts;
                if parts.len() != 2
                    || parts[left].bases.len() as u64 != a
                    || parts[1 - left].bases.len() as u64 != b
                {
                    return None;
                }
                let reads = [parts[left].prepare(arm), parts[1 - left].prepare(arm)];
                Some((other, reads))
            });
            let Some((other, reads)) = prepared else {
                return false;
            };
            let mut limit = (2 * (a + b) as i32 - best.score + MARGIN - 1).max(0);
            let shared = x + a > y;
            for (q, start) in reads.iter().zip([x, y]) {
                let neutral = ctx.mode == AnalysisMode::Meth;
                let Outcome::Complete(ev) = q.verify(
                    ctx.reference,
                    start as i64,
                    if neutral { u32::MAX } else { limit as u32 },
                ) else {
                    return false;
                };
                let cost = if neutral {
                    2 * q.bases().len() as i32
                        - residual::neutral_score(q, start as i64, &ev, ctx.reference)
                } else {
                    ev.cost as i32
                };
                // Disjoint losses add. For an overlap a shared edit may
                // refund either marginal cost. Keep both separate ceilings.
                if cost > limit {
                    return false;
                }
                if !shared {
                    limit -= cost;
                }
            }
            if !shared {
                return true;
            }
            let hit = |m: usize, pos| {
                let part = &other.parts[m];
                let source = part.source(ctx.reference, arm, pos, 0..part.raw.len(), &[])?;
                Some(Hypothesis {
                    score: 0,
                    sources: vec![source],
                    unseen: None,
                    split_bounds: vec![],
                })
            };
            let (Some(first), Some(second)) = (hit(0, [x, y][left]), hit(1, [y, x][left])) else {
                return false;
            };
            let Some((_, sources)) = overlap::merge(&first, &second) else {
                return false;
            };
            let evidence = FragmentEvidenceView::new(self.raw, &open);
            fragment::score(ctx, evidence, &sources) > best.score - MARGIN
        };
        for s in &q.arms {
            if s.arm.orientation != arm.orientation {
                continue;
            }
            for hit in &s.candidates {
                let Ok(p) = u64::try_from(hit.projected_start) else {
                    continue;
                };
                if p < origin || p + n > origin + c.base_length {
                    continue;
                }
                let y = p + n - b;
                if (p + n < end && (end - p).saturating_sub(a + b) <= gap && verify(p, end - b))
                    || (p > first
                        && (p + n - first).saturating_sub(a + b) <= gap
                        && verify(first, y))
                {
                    return true;
                }
            }
        }
        false
    }
}
