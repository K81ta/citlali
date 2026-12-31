//! Schedule and consume the unvisited suffixes of a query's posting
//! lists. Discovery and proof refinement own the same per-arm cursor.
use super::super::{ring, verify::NeutralProfile};
use super::*;

pub(super) const MAX_TARGET: usize = 32;

pub(super) fn continuation_budget() -> usize {
    scaled(4096, 16)
}

// A failed whole-read proof should leave room to explore both flanks
// of either mate. Non-directional arms have this allowance independently.
pub(super) fn arm_budget() -> usize {
    scaled(1024, 16)
}

// Each suffix pays only for postings that have not already been examined.
// Leave a base between keys so one insertion cannot underpay. Dependency
// ends are monotone, so one reverse cursor suffices for every DP row.
pub(super) fn disjoint_runs(
    keys: &[Key],
    costs: &[usize],
    target: usize,
    weighted: bool,
) -> (usize, u128) {
    debug_assert!(target <= MAX_TARGET && keys.len() <= MAX_KEYS);
    let mut dp = [[usize::MAX; MAX_TARGET + 1]; MAX_KEYS + 1];
    dp[keys.len()][0] = 0;
    let mut next = keys.len();
    let mut successors = [0; MAX_KEYS];
    let mut weights = [0; MAX_KEYS];
    for (i, key) in keys.iter().enumerate().rev() {
        while next > i + 1 && keys[next - 1].start() > key.dependency_end() {
            next -= 1;
        }
        successors[i] = next;
        let weight = if weighted {
            usize::from(key.min_quality)
        } else {
            usize::from(COSTS[usize::from(key.min_quality)])
        };
        weights[i] = weight;
        dp[i][0] = 0;
        for t in 1..=target {
            let take = costs[i].saturating_add(dp[next][t.saturating_sub(weight)]);
            dp[i][t] = dp[i + 1][t].min(take);
        }
    }
    let mut selected = 0;
    let mut remaining = target;
    let mut i = 0;
    while remaining != 0 && i < keys.len() {
        if dp[i][remaining] == dp[i + 1][remaining] {
            i += 1;
        } else {
            if keys[i].status == Status::CappedRepeat {
                selected |= 1 << i;
            }
            remaining = remaining.saturating_sub(weights[i]);
            i = successors[i];
        }
    }
    (dp[0][target], selected)
}

#[derive(Default)]
pub(super) struct RepeatPlan {
    pub(super) arm: usize,
    pub(super) selected: u128,
    pub(super) cost: usize,
}

impl RepeatPlan {
    // Every consumer starts from the same sorted, unvisited suffixes.
    fn affordable(runs: &[Run], budget: usize) -> Self {
        let mut plan = Self::default();
        for (i, r) in runs {
            if r.len() > budget - plan.cost {
                break;
            }
            plan.selected |= 1 << i;
            plan.cost += r.len();
        }
        plan
    }

    pub(super) fn fit(&mut self, runs: &[Run], budget: usize) {
        if self.cost > budget {
            *self = Self {
                arm: self.arm,
                ..Self::affordable(runs, budget.min(arm_budget()))
            };
            #[cfg(feature = "diagnostics")]
            if self.selected.count_ones() as usize != runs.len() {
                crate::diagnostics::anchor_budget_reached();
            }
        }
    }
}

#[derive(Default)]
pub(super) struct Continuation {
    // Two strands, up to two chemistries each.
    plans: [RepeatPlan; 4],
    pub(super) cost: usize,
    limited: bool,
}

impl Continuation {
    pub(super) fn priority(&self) -> (bool, usize) {
        (self.limited, self.cost)
    }
}

impl Search {
    pub(super) fn has_split_rivals(&self) -> bool {
        self.decision.capped || self.split_pruned != 0
    }

    fn needs_work(&self) -> bool {
        self.decision.capped && !self.decision.overflow && !self.decision.certificate.certified
    }

    pub(super) fn loss(&self) -> Option<i32> {
        self.candidates
            .iter()
            .filter(|c| c.state == State::Scored)
            .map(|c| -c.score)
            .min()
    }

    // The ring already resolved every capped tag. Only a genuinely
    // unvisited key can require another directory lookup.
    fn price(&mut self, ctx: MapperRunContext<'_>, pending: bool) {
        if pending {
            let index = search_index(ctx, self.read.arm);
            let pending = self.keys.iter().filter(|k| k.status == Status::Pending);
            self.runs.reserve_exact(pending.count());
            for (i, k) in self.keys.iter_mut().enumerate() {
                if k.status == Status::Pending {
                    let word = k.permuted();
                    let run = index.isolate_tag_range(index.bucket_range(word), index.tag(word));
                    self.runs.push((i, run));
                    k.status = Status::CappedRepeat;
                }
            }
        }
        self.runs.sort_unstable_by_key(|(i, r)| (r.len(), *i));
    }

    #[cfg(test)]
    pub(super) fn defer_fixture(&mut self, ctx: MapperRunContext<'_>) {
        self.runs.clear();
        for k in &mut self.keys {
            if k.status == Status::CappedRepeat {
                k.status = Status::Pending;
            }
        }
        self.price(ctx, true);
    }

    fn discover(&mut self, arm: usize, loss: i32, budget: usize, weighted: bool) -> RepeatPlan {
        let mut costs = [0; MAX_KEYS];
        for (i, k) in self.keys.iter().enumerate() {
            if k.status == Status::Pending {
                costs[i] = usize::MAX;
            }
        }
        for (i, run) in &self.runs {
            costs[*i] = run.len();
        }
        let target = (loss + MARGIN).max(9) as usize;
        let (cost, selected) = if target <= MAX_TARGET {
            disjoint_runs(&self.keys, &costs, target, weighted)
        } else {
            (usize::MAX, 0)
        };
        let mut plan = RepeatPlan {
            arm,
            selected,
            cost,
        };
        plan.fit(&self.runs, budget);
        plan
    }

    // Start with all affordable intervals, then withdraw expensive ones
    // while preserving the strongest attainable margin. A complete finite
    // search can also close an arm whose interval bound alone is too loose.
    fn select(
        &self,
        profile: Option<&fragment::Profile<'_>>,
        targets: [i32; 2],
        budget: usize,
    ) -> RepeatPlan {
        let mut plan = RepeatPlan::affordable(&self.runs, budget);
        let all = plan.selected.count_ones() as usize == self.runs.len();
        if plan.selected != 0
            && let Some(p) = profile
        {
            let mut prove = p.planner(self.read.arm, &self.keys);
            let possible = prove(plan.selected);
            for target in targets {
                if possible >= target {
                    for (i, r) in self.runs.iter().rev() {
                        let bit = 1 << i;
                        if plan.selected & bit != 0 && prove(plan.selected ^ bit) >= target {
                            plan.selected ^= bit;
                            plan.cost -= r.len();
                        }
                    }
                    return plan;
                }
                if all {
                    break;
                }
            }
        }
        if all {
            plan
        } else {
            RepeatPlan::default()
        }
    }

    // Both discovery and margin refinement advance these exact cursors.
    // Verify a surviving start on this pass, keep it for ranking, and
    // leave the suffix pending if candidate storage fills. Never credit a
    // key until its final posting was consumed.
    pub(super) fn consume(
        &mut self,
        ctx: MapperRunContext<'_>,
        plan: &RepeatPlan,
        floor: i32,
        quota: &mut usize,
    ) -> SearchResult<(usize, Refinement)> {
        let index = search_index(ctx, self.read.arm);
        let reference = ctx.reference;
        let query = &self.read;
        let neutral = ctx.mode == AnalysisMode::Meth;
        let strict = floor > 24;
        let mut both = (strict && neutral).then(|| NeutralProfile::new(query, reference));
        let n = query.bases().len() as u64;
        let limit = (2 * n as i32 - floor).max(0) as u32;
        let mut contigs = crate::search::ContigCursor::new(reference);
        let mut extra = Vec::new();
        let mut spent = 0;
        let cap = (*quota).min(plan.cost);
        let mut prior = Vec::new();
        let mut compact = |extra: &mut Vec<Candidate>| {
            if prior.is_empty() {
                prior.reserve_exact(self.candidates.len());
                prior.extend(
                    self.candidates
                        .iter()
                        .filter(|c| c.state != State::Pruned)
                        .map(|c| c.projected_start),
                );
                prior.sort_unstable();
            }
            extra.sort_unstable_by_key(|c| c.projected_start);
            extra.dedup_by_key(|c| c.projected_start);
            let mut rest = prior.as_slice();
            extra.retain(|c| {
                while let Some((&x, next)) = rest.split_first() {
                    if x >= c.projected_start {
                        return x != c.projected_start;
                    }
                    rest = next;
                }
                true
            });
        };
        'runs: for (k, range) in &mut self.runs {
            if plan.selected & (1 << *k) == 0 {
                continue;
            }
            let empty = range.start == range.end;
            let offset = self.keys[*k].start();
            let reverse = strict && offset * 2 < query.bases().len();
            // Pipeline independent reference reads across a block of
            // postings. Neutral candidates are fetched during ranking.
            const AHEAD: usize = 24;
            let mut starts = [0; AHEAD];
            let decode = |i: usize| {
                let x = index.projected_at(i, offset)?;
                if (strict || !neutral) && x >= 0 {
                    if strict {
                        let p = x as u64 + if reverse { n.saturating_sub(24) } else { 0 };
                        reference.prefetch(p);
                        reference.prefetch(p + 23);
                    } else {
                        ring::prefetch_window(reference, x, n as usize);
                    }
                }
                SearchResult::Ok(x)
            };
            for (slot, i) in starts.iter_mut().zip(range.clone()) {
                *slot = decode(i)?;
            }
            let mut slot = 0;
            while range.start < range.end {
                let x = starts[slot];
                if range.len() > AHEAD {
                    starts[slot] = decode(range.start + AHEAD)?;
                }
                slot = if slot + 1 == AHEAD { 0 } else { slot + 1 };
                let score = if x < 0 {
                    None
                } else if !neutral {
                    query
                        .mismatch_cost(reference, &mut contigs, x as u64, limit, reverse)
                        .map(|loss| (-(loss as i32), State::Scored))
                } else if (strict && !query.can_reach(reference, x as u64, limit, true, reverse))
                    || contigs.locate(x as u64, n).is_none()
                {
                    None
                } else {
                    // The ranker evaluates both chemistries and the raw
                    // flanks. Keep irregular windows for its scalar fallback.
                    (!both
                        .as_mut()
                        .and_then(|p| p.score(x, floor))
                        .is_some_and(|s| s[0].max(s[1]) < floor))
                    .then_some((0, State::Pending))
                };
                if let Some((score, state)) = score {
                    if extra.len() == cap {
                        compact(&mut extra);
                        if extra.len() == cap {
                            #[cfg(feature = "diagnostics")]
                            crate::diagnostics::anchor_budget_reached();
                            break 'runs;
                        }
                    }
                    if extra.is_empty() && extra.capacity() == 0 {
                        extra.reserve_exact(cap);
                    }
                    extra.push(Candidate {
                        projected_start: x,
                        arm: self.read.arm,
                        score,
                        state,
                        trim: 0,
                    });
                } else {
                    self.split_pruned |= 1 << *k;
                }
                spent += 1;
                range.start += 1;
            }
            self.keys[*k].status = if empty {
                Status::BrokenZeroHits
            } else {
                Status::ExaminedComplete
            };
        }
        let mut change = Refinement::BoundsChanged;
        if !extra.is_empty() {
            compact(&mut extra);
            if !extra.is_empty() {
                change = Refinement::AddedCandidates;
            }
            self.candidates.retain(|c| {
                c.state != State::Pruned
                    || extra
                        .binary_search_by_key(&c.projected_start, |e| e.projected_start)
                        .is_err()
            });
            if !neutral {
                extra.sort_unstable_by_key(|c| (Reverse(c.score), c.projected_start));
                if let Some(best) = extra.first()
                    && self.loss().is_none_or(|loss| best.score > -loss)
                {
                    self.decision.residual = best.score != 0;
                }
            }
            *quota -= extra.len();
            self.candidates.reserve_exact(extra.len());
            self.candidates.extend(extra);
        }
        self.runs
            .retain(|(i, _)| self.keys[*i].status == Status::CappedRepeat);
        self.continued += spent;
        self.physical = None;
        #[cfg(feature = "diagnostics")]
        {
            self.decision.words[2] += spent;
        }
        self.decision.capped = !self.runs.is_empty();
        self.decision.repeat_count = self
            .runs
            .iter()
            .map(|(_, run)| run.len())
            .min()
            .unwrap_or(0);
        if !self.decision.capped {
            self.decision.rescue = Default::default();
        }
        Ok((spent, change))
    }

    fn update_representative_loss(&mut self, ctx: MapperRunContext<'_>) {
        let query = &self.read;
        self.decision.exhausted_cost = fragment::Profile::single(
            &mut [fragment::Column::default(); MAX_BASES],
            query.bases(),
            query.penalties().iter().copied(),
            (ctx.mode == AnalysisMode::Meth).then_some(query.arm.chemistry),
            residual::global_split(ctx.mode, ctx.reference.base_count()),
        )
        .disruption(&self.keys, 0..query.bases().len(), 0);
    }
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum Refinement {
    Unchanged,
    BoundsChanged,
    AddedCandidates,
}

impl Query {
    pub(super) fn continuation(&mut self, ctx: MapperRunContext<'_>) -> Continuation {
        let mut plan = Continuation::default();
        if self.coordinated || !self.arms.iter().any(Search::needs_work) {
            return plan;
        }
        // Non-directional arms have separate budgets and incumbents.
        // In the other modes the cheapest arm spends shared credit first.
        let independent = ctx.mode == AnalysisMode::Meth;
        let incumbent = if independent {
            None
        } else {
            self.arms.iter().filter_map(Search::loss).min()
        };
        if ctx.mode == AnalysisMode::Dna
            && incumbent.is_some_and(|loss| loss > 8)
            && self.raw.len() >= 48
        {
            return plan;
        }
        let perfect = self.perfect();
        let budget = if independent {
            arm_budget()
        } else {
            continuation_budget()
        };
        for (i, s) in self.arms.iter_mut().enumerate() {
            if !s.needs_work() {
                continue;
            }
            let loss = if independent { s.loss() } else { incumbent }.unwrap_or(perfect);
            if s.decision.exhausted_cost < (loss + MARGIN).max(9) {
                s.price(ctx, false);
                let arm = s.discover(i, loss, budget, independent || self.joint.is_some());
                plan.limited |= !independent && arm.selected == 0;
                plan.cost += arm.cost;
                plan.plans[i] = arm;
            }
        }
        if !independent {
            plan.limited |= plan.cost > budget;
            plan.plans[..self.arms.len()].sort_unstable_by_key(|a| (a.cost, a.arm));
        }
        plan
    }

    pub(super) fn extend_alone(&mut self, ctx: MapperRunContext<'_>) -> SearchResult<bool> {
        let plan = self.continuation(ctx);
        self.extend(ctx, plan, &mut continuation_budget())
    }

    pub(super) fn extend(
        &mut self,
        ctx: MapperRunContext<'_>,
        plan: Continuation,
        budget: &mut usize,
    ) -> SearchResult<bool> {
        #[cfg(feature = "diagnostics")]
        if plan.limited || plan.cost > *budget {
            crate::diagnostics::anchor_budget_reached();
        }
        let mut changed = false;
        for mut arm in plan.plans.into_iter().filter(|arm| arm.selected != 0) {
            let s = &mut self.arms[arm.arm];
            arm.fit(&s.runs, *budget);
            if arm.selected != 0 {
                let mut quota = arm.cost;
                *budget -= s.consume(ctx, &arm, 24, &mut quota)?.0;
                if s.decision.capped {
                    s.update_representative_loss(ctx);
                }
                changed = true;
            }
        }
        Ok(changed)
    }

    // Use original qualities throughout refinement. DNA verification
    // lowers the penalty for N on the prepared representative.
    fn single_profile<'a>(
        &self,
        scratch: &'a mut [fragment::Column; MAX_BASES],
        arm: Arm,
        neutral: bool,
        split: i32,
    ) -> fragment::Profile<'a> {
        fragment::Profile::single(
            scratch,
            &self.bases,
            self.phred.iter().map(|&q| COSTS[usize::from(q)]),
            neutral.then(|| fragment::physical(arm)),
            split,
        )
    }

    pub(super) fn refine(
        &mut self,
        ctx: MapperRunContext<'_>,
        targets: [i32; 2],
        required: i32,
        flanks: bool,
        budget: &mut usize,
        quota: &mut usize,
    ) -> SearchResult<Refinement> {
        let mut change = Refinement::Unchanged;
        let keyless = self.keyless_orientation();
        // In non-directional mode discovery spends the private arm
        // credits. Proof refinement has a separate fragment allowance.
        // Window probes never advanced the unvisited suffixes.
        if self.coordinated && ctx.mode != AnalysisMode::Meth {
            return Ok(change);
        }
        for i in 0..self.arms.len() {
            let a = &self.arms[i];
            if !a.decision.capped || a.decision.overflow {
                continue;
            }
            let mut scratch = [fragment::Column::default(); MAX_BASES];
            let joint = self.joint.is_some();
            let profile = if joint {
                self.profile(ctx, &a.read, &mut scratch)
            } else {
                self.single_profile(
                    &mut scratch,
                    a.read.arm,
                    ctx.mode == AnalysisMode::Meth,
                    residual::global_split(ctx.mode, ctx.reference.base_count()),
                )
            };
            let loss = profile.loss(a.read.arm, &a.keys);
            let a = &mut self.arms[i];
            if joint {
                a.physical = Some(loss);
            } else {
                if a.decision.exhausted_cost != loss {
                    change = change.max(Refinement::BoundsChanged);
                }
                a.decision.exhausted_cost = loss;
            }
            // Both the incumbent deficit and the path loss already
            // include the unavoidable disagreement on shared columns.
            if loss >= required || *budget == 0 || a.decision.repeat_count > *budget {
                continue;
            }
            a.price(ctx, true);
            let mut plan = a.select((!keyless).then_some(&profile), targets, *budget);
            if flanks && plan.selected == 0 {
                plan = a.discover(
                    i,
                    required,
                    *budget,
                    joint || ctx.mode == AnalysisMode::Meth,
                );
            }
            // An unanchored prefix intersection may have missed a better
            // independent copy. A complete affordable run can expose it
            // even when one key alone cannot certify the entire margin.
            if plan.selected == 0 && self.coordinated && a.decision.intersected && required > MARGIN
            {
                plan = RepeatPlan::affordable(&a.runs, *budget);
            }
            if plan.selected == 0 {
                continue;
            }
            let floor = if flanks {
                24
            } else {
                // A full representative diagonal cannot lose more than
                // the physical path. A single-query target already
                // includes the complete reporting margin.
                let reserve = if joint { 0 } else { STABLE - MARGIN };
                (2 * self.bases.len() as i32 - required - reserve).max(24)
            };
            let (spent, update) = a.consume(ctx, &plan, floor, quota)?;
            *budget -= spent;
            if floor > 24 && spent != 0 {
                self.screened = self.screened.max(Some(floor - 1));
            }
            if a.decision.capped {
                let updated = profile.loss(a.read.arm, &a.keys);
                if joint {
                    a.update_representative_loss(ctx);
                    a.physical = Some(updated);
                } else {
                    a.decision.exhausted_cost = updated;
                }
            }
            change = change.max(update);
        }
        Ok(change)
    }
}

#[cfg(test)]
#[test]
fn dna_refinement_keeps_raw_quality_for_unknown_bases() {
    let mut q = Query {
        bases: vec![b'A'; 51],
        phred: vec![40; 51],
        ..Query::default()
    };
    q.bases[25] = b'N';
    // A synthetic dependency spanning N makes the penalty difference observable.
    let keys = [Key::interval(17, 34, Status::ExaminedComplete)];
    for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
        let arm = Arm {
            orientation,
            chemistry: ChemistryComparison::Dna,
        };
        assert_eq!(q.prepare(arm).penalties()[25], 2);
        let mut scratch = [fragment::Column::default(); MAX_BASES];
        assert_eq!(
            q.single_profile(&mut scratch, arm, false, 32)
                .loss(arm, &keys),
            8
        );
    }
}

mod windows;
pub(super) use windows::coordinate;
