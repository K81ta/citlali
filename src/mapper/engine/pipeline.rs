//! Search by chemistry, then resolve in input order. Ring scores are
//! relative to a perfect query so different lengths share a pass.
use super::banded_sw;
use super::candidates::{Candidate, State};
use super::certificate::{Model, MAX_KEYS};
use super::corridor::{CopyScope, Corridor, Hit};
use super::emit::{self, Discovery, Hypothesis};
use super::keys::{Key, Status};
use super::residual::{self, Diagonal};
use super::ring::{Config, Decision, Ring, DNA_PAIR_SLACK};
use super::stats::Events;
use super::verify::{CostProfile, Outcome, Prepared};
use super::{fragment, overlap};
use super::{Arm, GenomicOrientation, Penalties, MAX_BASES};
use crate::fragment::{FragmentEvidenceView, FragmentInterpretation};
use crate::fragment_record::{
    AlignedInterval, AlignedOp, AlignedSource, AnalysisMode, CapturedFragmentRecord,
    ChemistryComparison,
};
use crate::input::{FragmentView, ReadRole};
use crate::mapper::policy::scaled;
use crate::mapper::runtime::MapperRunContext;
use crate::reference::CanonicalReference;
use crate::search::Result as SearchResult;
use std::cmp::Reverse;
use std::ops::Range;

mod geometry;
#[cfg(test)]
mod oracle;
mod pairs;
mod refine;

const MARGIN: i32 = 6;
// Three acceptance margins span the reported confidence scale.
const STABLE: i32 = 3 * MARGIN;
const MATCH: AlignedOp = AlignedOp::Match { certain: true };
fn config() -> Config {
    Config {
        model: Model {
            perfect_score: 0,
            max_mate_bonus: 0,
            min_open_cost: banded_sw::GAP_OPEN as u32,
            threshold: MARGIN as u32,
        },
        repeat_cap: scaled(64, 4),
        probe_budget: scaled(512, 16),
        candidate_cap: scaled(128, 4),
        high_q: 20,
        neutral: false,
        isolated_errors: 2,
    }
}
fn search_config(mode: AnalysisMode) -> Config {
    let mut limits = config();
    limits.neutral = mode == AnalysisMode::Meth;
    if mode == AnalysisMode::Dna {
        // Leave room for four independent DNA runs, including on long tiles.
        limits.repeat_cap = limits.candidate_cap / 4;
    }
    limits
}
fn mate_limit() -> usize {
    6 * witnesses() + 4
}
fn fragment_limit() -> usize {
    2 * mate_limit() + 4 * witnesses()
}
fn witnesses() -> usize {
    scaled(16, 4)
}
pub(super) const COSTS: Penalties = {
    let mut out = [8; 256];
    let mut q = 0;
    while q < 30 {
        out[q] = 2 + q as u8 / 5;
        q += 1;
    }
    out
};

fn prepare_query(arm: Arm, bases: &[u8], phred: &[u8], costs: &Penalties) -> Prepared {
    if arm.chemistry == ChemistryComparison::Dna && bases.contains(&b'N') {
        // An unknown base contributes zero evidence relative to +2 for a
        // definite match. Use the same penalty in verification and SW.
        let mut adjusted = [0; MAX_BASES];
        for ((dst, &b), &q) in adjusted.iter_mut().zip(bases).zip(phred) {
            *dst = if b == b'N' { 0 } else { q };
        }
        Prepared::new(arm, bases, &adjusted[..bases.len()], costs)
    } else {
        Prepared::new(arm, bases, phred, costs)
    }
}

type Pair = (Reverse<i32>, usize, usize, bool);

struct Discarded {
    best: i32,
    mates: [usize; 2],
    alternatives: [Option<i32>; 2],
}

impl Discarded {
    fn excluding(&self, i: usize, j: usize) -> [Option<i32>; 2] {
        let retained = [i, j];
        std::array::from_fn(|m| {
            if retained[m] == self.mates[m] {
                self.alternatives[m]
            } else {
                Some(self.best)
            }
        })
    }
}

fn retain_pairs(pairs: &mut Vec<Pair>, keep: usize) -> Option<Discarded> {
    if pairs.len() <= keep {
        pairs.sort_unstable();
        return None;
    }
    let (retained, pivot, rest) = pairs.select_nth_unstable(keep);
    let (Reverse(best), x, y, _) = *pivot;
    retained.sort_unstable();
    // The best discarded pair bounds every retained mate except its own.
    // Each of those two exceptions needs just one alternative maximum.
    let mut alternatives = [None; 2];
    for &(Reverse(score), i, j, _) in rest.iter() {
        if i != x {
            alternatives[0] = alternatives[0].max(Some(score));
        }
        if j != y {
            alternatives[1] = alternatives[1].max(Some(score));
        }
    }
    pairs.truncate(keep);
    Some(Discarded {
        best,
        mates: [x, y],
        alternatives,
    })
}

// Two bounded scores fit in the space of the former single i32. The
// correction can charge at most two observations per column.
#[derive(Clone, Copy)]
struct Projection {
    start: i64,
    arm: Arm,
    score: i16,
    rank: i16,
    trim: i8,
}

impl Projection {
    fn new(score: i32, arm: Arm, start: i64, trim: i8) -> Self {
        const _: () = assert!(16 * MAX_BASES < i16::MAX as usize);
        let score = i16::try_from(score).expect("short-read projection score");
        Self {
            start,
            arm,
            score,
            rank: score,
            trim,
        }
    }
}

type Raw = [Option<u32>; 2];
#[derive(Default)]
struct Query {
    bases: Vec<u8>,
    phred: Vec<u8>,
    raw: Vec<Raw>,
    arms: Vec<Search>,
    single_role: bool,
    joint: Option<fragment::Joint>,
    screened: Option<i32>,
    #[cfg(feature = "diagnostics")]
    injected: Vec<TruthAnchor>,
}
struct Search {
    arm: Arm,
    decision: Decision,
    candidates: Vec<Candidate>,
    keys: Vec<Key>,
    runs: Vec<Run>,
    physical: std::cell::Cell<Option<(i32, i32)>>,
    // Whole-query pruning can discard a competitive partial alignment.
    split_pruned: u128,
    continued: usize,
}

const MAX_TARGET: usize = 32;

fn continuation_budget() -> usize {
    scaled(4096, 16)
}

// A failed whole-read proof should leave room to explore both flanks
// of either mate. Non-directional arms have this allowance independently.
fn arm_budget() -> usize {
    scaled(1024, 16)
}

// Each suffix pays only for postings that have not already been examined.
// The successor of a selected key is the first disjoint start. Dependency
// ends are monotone, so one reverse cursor suffices for every DP row.
fn disjoint_runs(keys: &[Key], costs: &[usize], target: usize, joint: bool) -> (usize, u128) {
    debug_assert!(target <= MAX_TARGET && keys.len() <= MAX_KEYS);
    let mut dp = [[usize::MAX; MAX_TARGET + 1]; MAX_KEYS + 1];
    dp[keys.len()][0] = 0;
    let mut next = keys.len();
    let mut successors = [0; MAX_KEYS];
    let mut weights = [0; MAX_KEYS];
    for (i, key) in keys.iter().enumerate().rev() {
        while next > i + 1 && keys[next - 1].start() >= key.dependency_end() {
            next -= 1;
        }
        successors[i] = next;
        let weight = if joint {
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

type Run = (usize, Range<usize>);

#[derive(Default)]
struct RepeatPlan {
    arm: usize,
    selected: u128,
    cost: usize,
}

impl RepeatPlan {
    fn fit(&mut self, runs: &[Run], budget: usize) {
        if self.cost <= budget {
            return;
        }
        let limit = budget.min(arm_budget());
        self.cost = 0;
        self.selected = 0;
        for (i, run) in runs {
            if run.len() > limit - self.cost {
                #[cfg(feature = "diagnostics")]
                crate::diagnostics::anchor_budget_reached();
                break;
            }
            self.cost += run.len();
            self.selected |= 1 << i;
        }
    }
}

#[derive(Default)]
struct Continuation {
    plans: Vec<RepeatPlan>,
    cost: usize,
    limited: bool,
}

impl Continuation {
    fn priority(&self) -> (bool, usize) {
        (self.limited, self.cost)
    }
}

impl Search {
    fn has_split_rivals(&self) -> bool {
        self.decision.capped || self.split_pruned != 0
    }

    fn needs_work(&self) -> bool {
        self.decision.capped && !self.decision.overflow && !self.decision.certificate.certified
    }

    fn loss(&self) -> Option<i32> {
        self.candidates
            .iter()
            .filter(|c| c.state == State::Scored)
            .map(|c| -c.score)
            .min()
    }

    // The ring already resolved every capped tag. Only a genuinely
    // unvisited key can require another directory lookup.
    fn price(&mut self, ctx: MapperRunContext<'_>, pending: bool) {
        if pending && self.keys.iter().any(|k| k.status == Status::Pending) {
            let index = ctx
                .index
                .iter()
                .find(|s| s.space() == self.arm.space())
                .unwrap();
            self.runs.reserve_exact(
                self.keys
                    .iter()
                    .filter(|k| k.status == Status::Pending)
                    .count(),
            );
            for (i, k) in self
                .keys
                .iter_mut()
                .enumerate()
                .filter(|(_, k)| k.status == Status::Pending)
            {
                let word = k.permuted();
                let run = index.isolate_tag_range(index.bucket_range(word), index.tag(word));
                self.runs.push((i, run));
                k.status = Status::CappedRepeat;
            }
        }
        self.runs.sort_unstable_by_key(|(i, r)| (r.len(), *i));
    }

    #[cfg(test)]
    fn defer_fixture(&mut self, ctx: MapperRunContext<'_>) {
        self.runs.clear();
        for k in &mut self.keys {
            if k.status == Status::CappedRepeat {
                k.status = Status::Pending;
            }
        }
        self.price(ctx, true);
    }

    fn discover(&mut self, arm: usize, loss: i32, budget: usize, joint: bool) -> RepeatPlan {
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
            disjoint_runs(&self.keys, &costs, target, joint)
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
        let mut plan = RepeatPlan::default();
        for (i, r) in &self.runs {
            if r.len() > budget - plan.cost {
                break;
            }
            plan.selected |= 1 << i;
            plan.cost += r.len();
        }
        let all = plan.selected.count_ones() as usize == self.runs.len();
        if plan.selected != 0
            && let Some(p) = profile
        {
            let mut prove = p.planner(self.arm, &self.keys);
            let possible = prove(plan.selected) - p.baseline;
            for target in targets {
                if possible >= target {
                    for (i, r) in self.runs.iter().rev() {
                        let bit = 1 << i;
                        if plan.selected & bit != 0
                            && prove(plan.selected ^ bit) - p.baseline >= target
                        {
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
    fn consume(
        &mut self,
        ctx: MapperRunContext<'_>,
        bases: &[u8],
        query: &Prepared,
        plan: &RepeatPlan,
        floor: i32,
        quota: &mut usize,
    ) -> SearchResult<usize> {
        let index = ctx
            .index
            .iter()
            .find(|s| s.space() == self.arm.space())
            .unwrap();
        let costs = CostProfile::new(query);
        let neutral = ctx.mode == AnalysisMode::Meth;
        let strict = floor > 24;
        let mut both = (strict && neutral).then(|| {
            super::verify::NeutralProfile::new(self.arm, bases, query.penalties(), ctx.reference)
        });
        let n = bases.len() as u64;
        let limit = (2 * n as i32 - floor).max(0) as u32;
        let mut contigs = crate::search::ContigCursor::new(ctx.reference);
        let mut extra = Vec::new();
        let mut spent = 0;
        let cap = (*quota).min(plan.cost);
        let mut prior = Vec::new();
        let mut compact = |extra: &mut Vec<Candidate>| {
            if prior.is_empty() {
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
            extra.retain(|c| prior.binary_search(&c.projected_start).is_err());
        };
        'runs: for (k, range) in &mut self.runs {
            if plan.selected & (1 << *k) == 0 {
                continue;
            }
            let empty = range.start == range.end;
            let offset = self.keys[*k].start();
            let reverse = offset * 2 < bases.len();
            let mut positions = range.clone().map(|p| index.projected_at(p, offset));
            let mut fetch = || {
                let x = positions.next().transpose()?;
                if let Some(x) = x {
                    let p = x.saturating_add(if reverse { n as i64 - 1 } else { 0 });
                    if p >= 0 && (p as u64) < ctx.reference.base_count() {
                        ctx.reference.prefetch(p as u64);
                    }
                }
                SearchResult::Ok(x)
            };
            let mut ahead = [None; 16];
            for slot in &mut ahead {
                *slot = fetch()?;
            }
            let mut slot = 0;
            while let Some(x) = ahead[slot] {
                ahead[slot] = fetch()?;
                slot = (slot + 1) % ahead.len();
                let score = if x < 0
                    || (strict
                        && !costs.can_reach(ctx.reference, x as u64, limit, neutral, reverse))
                    || contigs.locate(x as u64, n).is_none()
                {
                    None
                } else if neutral {
                    // The ranker evaluates both chemistries and the raw
                    // flanks. Keep irregular windows for its scalar fallback.
                    (!both
                        .as_mut()
                        .and_then(|p| p.score(x, floor))
                        .is_some_and(|s| s[0].max(s[1]) < floor))
                    .then_some((0, State::Pending))
                } else if let Outcome::Complete(loss) =
                    costs.verify_checked(ctx.reference, x as u64, limit)
                {
                    Some((-(loss as i32), State::Scored))
                } else {
                    None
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
                        arm: self.arm,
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
        if !extra.is_empty() {
            compact(&mut extra);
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
        self.physical.set(None);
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
        if self.decision.capped {
            self.decision.exhausted_cost =
                super::certificate::disruption_cost(&self.keys, 0..bases.len(), query.penalties());
        } else {
            self.decision.rescue = Default::default();
        }
        Ok(spent)
    }
}

impl Query {
    fn continue_independently(&mut self, ctx: MapperRunContext<'_>) -> SearchResult<()> {
        let perfect = self.perfect();
        for (i, s) in self.arms.iter_mut().enumerate() {
            let loss = s.loss().unwrap_or(perfect);
            if !s.needs_work() || s.decision.exhausted_cost >= (loss + MARGIN).max(9) {
                continue;
            }
            s.price(ctx, false);
            let plan = s.discover(i, loss, arm_budget(), self.joint.is_some());
            if plan.selected != 0 {
                let query = prepare_query(s.arm, &self.bases, &self.phred, &COSTS);
                s.consume(ctx, &self.bases, &query, &plan, 24, &mut arm_budget())?;
            }
        }
        Ok(())
    }

    fn continuation(&mut self, ctx: MapperRunContext<'_>) -> Continuation {
        debug_assert_ne!(ctx.mode, AnalysisMode::Meth);
        let mut plan = Continuation::default();
        if !self.arms.iter().any(Search::needs_work) {
            return plan;
        }
        let incumbent = self.arms.iter().filter_map(Search::loss).min();
        if ctx.mode == AnalysisMode::Dna
            && incumbent.is_some_and(|loss| loss > 8)
            && self.raw.len() >= 48
        {
            return plan;
        }
        let loss = incumbent.unwrap_or(self.perfect());
        let budget = continuation_budget();
        for (i, s) in self.arms.iter_mut().enumerate() {
            if s.needs_work() && s.decision.exhausted_cost < (loss + MARGIN).max(9) {
                s.price(ctx, false);
                let arm = s.discover(i, loss, budget, self.joint.is_some());
                if arm.selected == 0 {
                    plan.limited = true;
                } else {
                    plan.cost += arm.cost;
                    plan.plans.push(arm);
                }
            }
        }
        plan.limited |= plan.cost > budget;
        plan.plans.sort_unstable_by_key(|a| (a.cost, a.arm));
        plan
    }

    fn extend(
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
        for mut arm in plan.plans {
            let s = &mut self.arms[arm.arm];
            arm.fit(&s.runs, *budget);
            if arm.selected != 0 {
                let query = prepare_query(s.arm, &self.bases, &self.phred, &COSTS);
                let mut quota = arm.cost;
                *budget -= s.consume(ctx, &self.bases, &query, &arm, 24, &mut quota)?;
                changed = true;
            }
        }
        Ok(changed)
    }

    fn with_capacity(n: usize) -> Self {
        Self {
            bases: Vec::with_capacity(n),
            phred: Vec::with_capacity(n),
            raw: Vec::with_capacity(n),
            ..Self::default()
        }
    }

    /// A split rival can move its distant arm without forfeiting mate
    /// concordance. Only keys contained in that arm can seed this move.
    /// Query coordinates are physical, key coordinates reference-facing.
    fn split_bound(
        &self,
        ctx: MapperRunContext<'_>,
        source: &AlignedSource,
        role: ReadRole,
        ceiling: i32,
    ) -> Option<i32> {
        let m = role.index();
        // A rival can shift a microhomologous junction. Only keys inside
        // the fixed part of the arm can force an edit there.
        let covered = |raw: &Raw, fixed: bool| {
            raw[m].is_some_and(|x| {
                source
                    .read_ranges(role)
                    .any(|(i, r)| (!fixed || i.op == MATCH) && r.contains(&u64::from(x)))
            })
        };
        let span = |fixed| {
            let lo = self.raw.iter().position(|r| covered(r, fixed))?;
            let hi = self.raw.iter().rposition(|r| covered(r, fixed))? + 1;
            Some(lo..hi)
        };
        let full = span(false)?;
        let fixed = span(true).unwrap_or(0..0);
        self.arms
            .iter()
            .filter(|a| a.has_split_rivals())
            .filter_map(|a| {
                let orient = |r: &Range<usize>| {
                    if a.arm.orientation == GenomicOrientation::Reverse {
                        self.raw.len() - r.end..self.raw.len() - r.start
                    } else {
                        r.clone()
                    }
                };
                let span = orient(&full);
                if !a.keys.iter().enumerate().any(|(i, k)| {
                    (k.status == Status::CappedRepeat || a.split_pruned & (1 << i) != 0)
                        && k.start() >= span.start
                        && k.dependency_end() <= span.end
                }) {
                    return None;
                }
                let mut costs = self.penalties(a.arm);
                if self.joint.is_some() {
                    let mut scratch = [fragment::Column::default(); MAX_BASES];
                    let profile = self.profile(ctx, a.arm, &mut scratch);
                    for (i, col) in profile.columns.iter().enumerate() {
                        let j = if a.arm.orientation == GenomicOrientation::Reverse {
                            self.raw.len() - 1 - i
                        } else {
                            i
                        };
                        costs[j] = if col.context == 0 { col.extra } else { 0 };
                    }
                }
                let loss = super::certificate::disruption_cost_excluding(
                    &a.keys,
                    orient(&fixed),
                    &costs,
                    a.split_pruned,
                );
                Some(ceiling - loss)
            })
            .max()
    }

    fn push(&mut self, evidence: FragmentEvidenceView<'_, '_>, raw: Raw) {
        let mut best = None;
        let mut other = None;
        for role in ReadRole::ALL {
            let Some(offset) = raw[role.index()] else {
                continue;
            };
            let read = evidence.read(role).unwrap();
            let i = offset as usize;
            let q = read.quality()[i] - 33;
            let b = read.sequence()[i].to_ascii_uppercase();
            let b = if role == ReadRole::R2 {
                crate::output::complement_base(b)
            } else {
                b
            };
            // On a quality tie prefer the earlier cycle, including R2's 5' end.
            let rank = (
                matches!(b, b'A' | b'C' | b'G' | b'T'),
                q,
                std::cmp::Reverse(i),
            );
            if best.is_none_or(|(old, _)| rank > old) {
                other = best.replace((rank, b)).map(|((_, q, _), b)| (b, q));
            } else {
                other = Some((b, q));
            }
        }
        let ((_, q, _), b) = best.unwrap();
        if !self.single_role {
            self.joint
                .get_or_insert_with(fragment::Joint::new)
                .push(raw, (b, q), other);
        }
        self.raw.push(raw);
        self.bases.push(b);
        self.phred.push(q);
    }
    fn penalties(&self, arm: Arm) -> [u8; MAX_BASES] {
        let mut out = [0; MAX_BASES];
        for (i, (&b, &q)) in self.bases.iter().zip(&self.phred).enumerate() {
            let j = if arm.orientation == GenomicOrientation::Forward {
                i
            } else {
                self.bases.len() - 1 - i
            };
            let quality = if arm.chemistry == ChemistryComparison::Dna && b == b'N' {
                0
            } else {
                q
            };
            out[j] = COSTS[usize::from(quality)];
        }
        out
    }

    fn weights(&self, arm: Arm, neutral: bool) -> [u8; MAX_BASES] {
        let mut costs = [0; MAX_BASES];
        for (extra, &q) in costs.iter_mut().zip(&self.phred) {
            *extra = COSTS[usize::from(q)];
        }
        self.joint
            .as_ref()
            .unwrap()
            .adjust(&self.bases, arm, neutral, &mut costs);
        costs
    }

    fn profile<'a>(
        &self,
        ctx: MapperRunContext<'_>,
        arm: Arm,
        scratch: &'a mut [fragment::Column; MAX_BASES],
    ) -> fragment::Profile<'a> {
        let neutral = ctx.mode == AnalysisMode::Meth;
        let extra = self.weights(arm, neutral);
        let columns = &mut scratch[..self.raw.len()];
        for (i, (col, r)) in columns.iter_mut().zip(&self.raw).enumerate() {
            *col = fragment::Column {
                reads: u8::from(r[0].is_some()) | (u8::from(r[1].is_some()) << 1),
                extra: extra[i],
                context: if neutral {
                    fragment::Column::context(&self.bases, i, fragment::physical(arm))
                } else {
                    0
                },
                unavoidable: 0,
            };
        }
        self.joint.as_ref().unwrap().fill(arm, columns);
        fragment::Profile::new(
            columns,
            residual::global_split(ctx.mode, ctx.reference.base_count()),
        )
    }

    fn prepare(&self, arm: Arm) -> Prepared {
        prepare_query(arm, &self.bases, &self.phred, &COSTS)
    }
    fn perfect(&self) -> i32 {
        2 * self.bases.len() as i32
    }

    fn keyless_orientation(&self) -> bool {
        // Non-directional search rescores each discovered diagonal under
        // both chemistries. Either alphabet can seed that orientation.
        self.arms.iter().any(|search| {
            search.decision.keyless
                && !self.arms.iter().any(|other| {
                    other.arm.orientation == search.arm.orientation && !other.decision.keyless
                })
        })
    }
    fn source(
        &self,
        reference: &CanonicalReference,
        arm: Arm,
        start: u64,
        range: Range<usize>,
        ops: &[AlignedOp],
    ) -> Option<AlignedSource> {
        let c = reference
            .contigs()
            .partition_point(|c| c.base_offset <= start)
            .checked_sub(1)?;
        let contig = &reference.contigs()[c];
        let mut at = start - contig.base_offset;
        let mut intervals: Vec<AlignedInterval> = Vec::with_capacity(3);
        let mut q = range.start;
        let reverse = arm.orientation == GenomicOrientation::Reverse;
        // Precomputed observation boundaries avoid walking the same
        // interval for every projected copy of a consensus.
        if ops.is_empty() && !range.is_empty() && (self.single_role || self.joint.is_some()) {
            if at + range.len() as u64 > contig.base_length {
                return None;
            }
            let [lo, hi] = self
                .joint
                .as_ref()
                .map_or([0; 2], |joint| joint.cuts(reverse));
            for cut in [lo, hi, range.end] {
                let end = cut.min(range.end);
                if end <= q {
                    continue;
                }
                let pos = if reverse { self.raw.len() - 1 - q } else { q };
                intervals.push(AlignedInterval {
                    op: MATCH,
                    length: (end - q) as u32,
                    read_start: self.raw[pos],
                    reference_start: at,
                });
                at += (end - q) as u64;
                q = end;
            }
            return Some(emit::source(contig.internal_id, arm, intervals));
        }
        let mut prev: Raw = [None; 2];
        for i in 0..if ops.is_empty() {
            range.len()
        } else {
            ops.len()
        } {
            let op = ops.get(i).copied().unwrap_or(MATCH);
            let raw = if op == AlignedOp::Deletion {
                [None; 2]
            } else {
                let pos = if reverse { self.raw.len() - 1 - q } else { q };
                q += 1;
                self.raw[pos]
            };
            if let Some(last) = intervals.last_mut()
                && last.op == op
                && ReadRole::ALL.into_iter().all(|role| {
                    let m = role.index();
                    match (prev[m], raw[m]) {
                        (Some(a), Some(b)) if arm.orientation.reverses(role) => a == b + 1,
                        (Some(a), Some(b)) => b == a + 1,
                        (None, None) => true,
                        _ => false,
                    }
                })
            {
                last.length += 1;
            } else {
                intervals.push(AlignedInterval {
                    op,
                    length: 1,
                    read_start: raw,
                    reference_start: at,
                });
            }
            at += u64::from(op != AlignedOp::Insertion);
            prev = raw;
        }
        debug_assert_eq!(q, range.end);
        (at <= contig.base_length && intervals.iter().any(AlignedInterval::is_match))
            .then(|| emit::source(contig.internal_id, arm, intervals))
    }
}

pub(crate) struct Job<'a> {
    raw: FragmentView<'a>,
    interpretation: FragmentInterpretation,
    provisional: bool,
    parts: Vec<Query>,
}

impl<'a> Job<'a> {
    #[cfg(feature = "diagnostics")]
    pub(crate) fn ordinal(&self) -> u64 {
        self.raw.ordinal()
    }

    pub(crate) fn new(raw: FragmentView<'a>, mut interpretation: FragmentInterpretation) -> Self {
        let provisional = interpretation.take_provisional_dna();
        if let Some(length) = provisional {
            interpretation = interpretation.with_reference_length(length);
        }
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        let mut parts = Vec::with_capacity(raw.reads().len());

        let mask = evidence.mapping_mask();
        if let Some(length) = evidence.physical_overlap() {
            let mut merged = Query::with_capacity(length);
            let mut previous = None;
            for (pos, a, b) in evidence.physical_observations() {
                let raw = ReadRole::ALL.map(|role| {
                    [a, b][role.index()]
                        .filter(|&n| mask.retains(role, n as u64))
                        .map(|n| n as u32)
                });
                if raw == [None, None] {
                    continue;
                }
                if previous.is_some_and(|p| p + 1 != pos) {
                    // Reapply the separate read masks when trimming leaves a
                    // hole in a direct consensus.
                    if let Some(open) = interpretation.without_direct_overlap() {
                        return Self::new(evidence.raw(), open);
                    }
                    merged = Query::default();
                    break;
                }
                previous = Some(pos);
                merged.push(evidence, raw);
            }
            if !merged.raw.is_empty() {
                parts.push(merged);
            }
        } else {
            for role in ReadRole::ALL {
                let range = mask.range(role);
                if range.is_empty() {
                    continue;
                }
                let mut part = Query {
                    single_role: true,
                    ..Query::with_capacity((range.end - range.start) as usize)
                };
                for i in 0..range.end - range.start {
                    let offset = if role == ReadRole::R1 {
                        range.start + i
                    } else {
                        range.end - 1 - i
                    };
                    let mut raw = [None; 2];
                    raw[role.index()] = Some(offset as u32);
                    part.push(evidence, raw);
                }
                // Uncalled terminal cycles do not constrain the insert.
                // Keep their original offsets for reference-based overlap.
                let informative = |i: usize| part.bases[i] != b'N' || part.phred[i] > 0;
                if let (Some(lo), Some(hi)) = (
                    (0..part.raw.len()).find(|&i| informative(i)),
                    (0..part.raw.len()).rfind(|&i| informative(i)),
                ) {
                    part.raw.truncate(hi + 1);
                    part.bases.truncate(hi + 1);
                    part.phred.truncate(hi + 1);
                    part.raw.drain(..lo);
                    part.bases.drain(..lo);
                    part.phred.drain(..lo);
                    parts.push(part);
                }
            }
        }
        Self {
            raw,
            interpretation,
            provisional: provisional.is_some(),
            parts,
        }
    }
}

#[derive(Default)]
pub(crate) struct Pipeline {
    ring: Ring,
    corridor: Corridor,
    seeds: Vec<(usize, i64, i32, usize)>,
    projections: Vec<Projection>,
    pairs: Vec<Pair>,
}

impl Pipeline {
    pub(crate) fn retained_bytes(&self) -> usize {
        use crate::runtime::memory::vec_bytes;
        size_of::<Self>()
            + self.ring.heap_bytes()
            + self.corridor.heap_bytes()
            + vec_bytes(&self.seeds)
            + vec_bytes(&self.projections)
            + vec_bytes(&self.pairs)
    }

    /// Live job storage and the workspace shared by successive finish calls.
    /// A retry and its re-merged consensus may coexist with the initial job.
    pub(crate) fn workspace_bytes(
        mode: AnalysisMode,
        bases: usize,
        mates: usize,
        gap: u64,
    ) -> (usize, usize) {
        let arms = if mode == AnalysisMode::Meth { 4 } else { 2 };
        let limits = config();
        let candidates = limits.candidate_cap;
        let search = size_of::<Search>()
            + candidates * size_of::<Candidate>()
            + (MAX_BASES / 4) * size_of::<Key>();
        let observations = bases.saturating_mul(size_of::<Raw>() + 2);
        let profiles = if mates == 2 {
            fragment::Joint::workspace_bytes(bases)
        } else {
            0
        };
        let slot = observations.saturating_add(profiles).saturating_add(
            size_of::<Job>()
                + mates
                    * (size_of::<Query>()
                        + arms * search
                        + size_of::<Prepared>()
                        + size_of::<(usize, usize)>()
                        + size_of::<Option<i32>>()),
        );
        // Three generations can retain candidates. Only one arm at a
        // time needs projected starts and a growing vector of survivors.
        let independent = mode == AnalysisMode::Meth;
        let per_query = if independent {
            arms * arm_budget()
        } else {
            continuation_budget()
        };
        let per_job = if independent {
            mates * per_query
        } else {
            per_query
        };
        let scratch = if independent { arm_budget() } else { per_query };
        // Score-directed refinement can retain one additional allowance
        // per generation, shared across the two mates.
        let extra = if independent { 0 } else { arm_budget() };
        let continuation = 3 * (per_job + extra) * size_of::<Candidate>()
            + scratch * (2 * size_of::<Candidate>() + size_of::<(i64, usize)>())
            + (candidates + scratch) * size_of::<i64>()
            + arms * mates * MAX_KEYS * size_of::<(usize, Range<usize>)>();
        // Seeds, the two chemistry projections, flank costs and rank scratch.
        let ranking = (arms * candidates + per_query + extra)
            * (size_of::<(usize, i64, i32, usize)>()
                + 2 * size_of::<Projection>()
                + size_of::<([u32; 2], usize)>());
        // Long reads use bounded tiles and ungapped intervals. Only a
        // short query can need per-column residual traceback and CIGARs.
        let residual = bases.min(MAX_BASES)
            * witnesses()
            * (2 * size_of::<AlignedInterval>() + 2 * size_of::<AlignedOp>());
        let retry = if mates == 2 {
            slot.saturating_mul(2)
                .saturating_add(geometry::workspace_bytes(bases))
        } else {
            0
        };
        let distant = if mates == 2 && gap > crate::mapper::policy::MAX_LOCAL_GAP {
            Corridor::distant_bytes(bases.min(MAX_BASES))
        } else {
            0
        };
        (
            slot,
            retry
                .saturating_add(continuation)
                .saturating_add(ranking)
                .saturating_add(residual)
                .saturating_add(distant),
        )
    }

    pub(crate) fn search(
        &mut self,
        jobs: &mut [Job<'_>],
        ctx: MapperRunContext<'_>,
    ) -> SearchResult<()> {
        let count = jobs.iter().map(|j| j.parts.len()).sum();
        let mut reads = Vec::with_capacity(count);
        let mut ids = Vec::with_capacity(count);
        let mut incumbents = Vec::with_capacity(count);
        for &comparison in ctx.mode.comparisons() {
            let chemistry = crate::mapper::record::chemistry_comparison(comparison);
            for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
                if !ctx.mode.allows(comparison, orientation) {
                    continue;
                }
                let arm = Arm {
                    orientation,
                    chemistry,
                };
                let index = ctx.index.iter().find(|s| s.space() == arm.space()).unwrap();
                reads.clear();
                ids.clear();
                incumbents.clear();
                for (i, job) in jobs.iter().enumerate() {
                    for (m, q) in job.parts.iter().enumerate() {
                        if q.bases.len() > MAX_BASES {
                            continue;
                        }
                        // A previous chemistry must not certify an independent
                        // arm before its own repeat keys have been examined.
                        if ctx.mode != AnalysisMode::Meth {
                            incumbents.push(
                                q.arms
                                    .iter()
                                    .filter_map(Search::loss)
                                    .min()
                                    .map(|loss| -loss),
                            );
                        }
                        ids.push((i, m));
                        let mut read = q.prepare(arm);
                        if q.joint.is_some() {
                            let mut costs = q.weights(arm, ctx.mode == AnalysisMode::Meth);
                            if orientation == GenomicOrientation::Reverse {
                                costs[..q.bases.len()].reverse();
                            }
                            read.priority = Some(costs);
                        }
                        reads.push(read);
                    }
                }
                let config = search_config(ctx.mode);
                self.ring.run(
                    index,
                    ctx.reference,
                    &reads,
                    &incumbents,
                    config,
                    |k, table, decision, keys| {
                        let (i, m) = ids[k];
                        let part = &mut jobs[i].parts[m];
                        let mut candidates = Vec::with_capacity(table.len());
                        candidates.extend(table.iter().copied());
                        part.arms.push(Search {
                            runs: keys.deferred.clone(),
                            physical: Default::default(),
                            arm,
                            decision,
                            candidates,
                            split_pruned: 0,
                            continued: 0,
                            keys: if decision.capped || part.joint.is_some() {
                                keys.items().to_vec()
                            } else {
                                Vec::new()
                            },
                        });
                    },
                )?;
            }
        }
        #[cfg(feature = "diagnostics")]
        for job in jobs {
            if let Some(truth) = crate::diagnostics::TrueFragment::find(job.raw.r1().identity()) {
                for part in &mut job.parts {
                    part.inject(&truth, ctx);
                }
            }
        }
        Ok(())
    }
}

// The upper bound here applies to the finite continuation of an arm after
// all keys have been visited. It is independent of the early-exit proof.
#[derive(Default)]
struct Choices {
    hits: Vec<Hypothesis>,
    unseen: Option<i32>,
    // A discarded verified alignment need not disrupt the seed keys.
    omitted: Option<i32>,
    // Only full, verified projections have a reusable coordinate.
    unlocated: Option<i32>,
    one_edit: bool,
    best_overlap: Option<i32>,
    certified: bool,
    copies: usize,
    uncertain_tail: bool,
    blocked: bool,
    reference_length: Option<usize>,
}

impl Choices {
    // Four global shortlists (initial, continuation, refinement and
    // retry) plus two independent local searches can coexist. If an
    // exceptional number of tied traces fills the pool, fail closed.
    fn union(&mut self, mut h: Hypothesis, route: Discovery, limit: usize) {
        h.discovery = h.discovery.union(route);
        if let Some(same) = self.hits.iter_mut().find(|p| emit::same_identity(p, &h)) {
            same.absorb(h);
        } else if self.hits.len() < limit {
            self.hits.push(h);
        } else {
            self.blocked = true;
            self.omitted = self.omitted.max(Some(h.score));
            self.unlocated = self.unlocated.max(Some(h.score));
        }
    }

    // A refreshed search may close seed bounds, never retract a trace.
    // Previous rank omissions still matter for split and affine joins.
    fn augment(&mut self, newer: Self, route: Discovery, q: &Query) {
        self.blocked |= newer.blocked;
        self.uncertain_tail |= newer.uncertain_tail;
        self.omitted = self.omitted.max(newer.omitted);
        self.unlocated = self.unlocated.max(newer.unlocated);
        self.best_overlap = self.best_overlap.max(newer.best_overlap);
        for h in newer.hits {
            self.union(h, route, mate_limit());
        }
        self.hits.sort_by(emit::compare);
        self.refresh(q);
        self.certified = newer.certified && self.clear_lead() && !self.blocked;
    }

    fn score_consensus(
        &mut self,
        q: &Query,
        ctx: MapperRunContext<'_>,
        evidence: FragmentEvidenceView<'_, '_>,
    ) {
        let joint = q.joint.as_ref().unwrap();
        let mut bound = self
            .omitted
            .map(|s| joint.perfect() - (q.perfect() - s).max(0));
        if q.keyless_orientation() || q.arms.is_empty() {
            bound = bound.max(self.unseen.map(|_| joint.perfect()));
        }
        for h in &mut self.hits {
            h.score = joint.score(ctx, evidence, h);
            h.discovery = h.discovery.union(Discovery::CONSENSUS);
        }
        self.hits.sort_by(emit::compare);
        for search in &q.arms {
            let d = search.decision;
            if d.overflow {
                bound = Some(joint.perfect());
            } else {
                // A representative key can break for no extra physical
                // cost. Check against the joint winner, even on a clean
                // early exit without any repeat list.
                let (baseline, loss) = q.physical_bound(ctx, search);
                let pending = search.keys.iter().any(|k| k.status == Status::Pending);
                // Exhausting an arm leaves no more starts to nominate.
                // A free disagreement across all keys can nevertheless
                // hide a second copy even in that finite search.
                let alias =
                    baseline > 0 && loss <= baseline && joint.aliases(search.arm, &search.keys);
                if d.capped || pending || alias {
                    bound = bound.max(Some(joint.perfect() - loss));
                }
                self.certified &= self
                    .hits
                    .first()
                    .is_some_and(|h| h.score >= joint.perfect() - loss + MARGIN);
            }
        }
        if self.one_edit
            && let Some(first) = self.hits.first()
        {
            bound = bound.max(Some(first.score - MARGIN + 1));
        }
        self.unseen = bound;
        for h in &mut self.hits {
            if h.unseen.is_some() {
                h.unseen = Some([bound; 2]);
                for limit in h.split_bounds.iter().flatten().flatten() {
                    self.unseen = self.unseen.max(Some(*limit));
                }
            }
        }
        self.certified &= self.clear_lead();
    }

    /// Preserve the winning geometry for projection, including the same
    /// deterministic tie break as capture. Keep the other geometry's
    /// witnesses and bounds even when its leader was discovered twice.
    fn compete(&mut self, mut other: Self) -> bool {
        let wins = other.hits.first().is_some_and(|h| {
            self.hits
                .first()
                .is_none_or(|first| emit::compare(h, first).is_lt())
        });
        if wins {
            std::mem::swap(self, &mut other);
        }
        if let Some(best) = self.hits.first_mut()
            && other.unseen.is_some()
        {
            // A second search can project exactly the same molecule. In
            // that case its per-mate and per-source exclusions still hold.
            // Keep unscoped uncertainty if it did not see that path.
            let same = other.hits.iter().find(|h| emit::same_identity(best, h));
            let scoped = best.unseen.get_or_insert([self.unseen; 2]);
            if let Some(h) = same.filter(|h| h.unseen.is_some()) {
                best.split_bounds.resize(best.sources.len(), [None; 2]);
                for (i, (s, local)) in best.sources.iter().zip(&mut best.split_bounds).enumerate() {
                    let limits = h.bounds(i, s, other.unseen);
                    for m in 0..2 {
                        local[m] = local[m].max(limits[m]);
                    }
                }
            } else {
                for bound in scoped {
                    *bound = (*bound).max(other.unseen);
                }
            }
        }
        self.unseen = self.unseen.max(other.unseen);
        self.blocked |= other.blocked;
        for rival in other.hits {
            self.union(rival, Discovery::default(), fragment_limit());
        }
        self.hits.sort_by(emit::compare);
        wins
    }

    /// Finalize a query after all rescues, before it can leave the solver
    /// without passing through the paired combination loop.
    fn bound_split_pieces(&mut self, q: &Query, ctx: MapperRunContext<'_>) {
        if ctx.mode == AnalysisMode::Dna || !q.arms.iter().any(Search::has_split_rivals) {
            return;
        }
        let whole = self.unseen;
        let ceiling = q.joint.as_ref().map_or_else(
            || q.perfect() - residual::global_split(ctx.mode, ctx.reference.base_count()),
            |joint| joint.split_limit(ctx),
        );
        let Some(best) = self.hits.first().map(|h| h.score) else {
            return;
        };
        for hit in self
            .hits
            .iter_mut()
            .take_while(|h| h.score == best)
            .filter(|h| h.sources.len() > 1)
        {
            hit.unseen = Some([whole; 2]);
            for source in &hit.sources {
                let local = ReadRole::ALL.map(|role| q.split_bound(ctx, source, role, ceiling));
                self.unseen = self.unseen.max(local.into_iter().flatten().max());
                hit.split_bounds.push(local);
            }
        }
    }

    fn offer(&mut self, score: i32, sources: Vec<AlignedSource>) {
        if score < 24 || sources.is_empty() {
            return;
        }
        let route = if sources.len() > 1 {
            Discovery::SPLIT
        } else if sources[0].intervals.iter().any(|i| !i.is_match()) {
            Discovery::AFFINE
        } else {
            Discovery::PROJECTION
        };
        let h = Hypothesis {
            discovery: route,
            score,
            sources,
            unseen: None,
            split_bounds: Vec::new(),
        };
        self.union(h, Discovery::default(), mate_limit());
    }
    fn offer_rescue(&mut self, score: i32, source: AlignedSource, first: bool) -> bool {
        let old = self.hits.len();
        self.union(
            Hypothesis {
                discovery: Discovery::CORRIDOR,
                score,
                sources: vec![source],
                unseen: None,
                split_bounds: vec![],
            },
            Discovery::default(),
            mate_limit(),
        );
        let added = self.hits.len() > old;
        #[cfg(feature = "diagnostics")]
        if added {
            crate::diagnostics::rescued(
                &self.hits[old].sources[0],
                if first { ReadRole::R1 } else { ReadRole::R2 },
            );
        }
        #[cfg(not(feature = "diagnostics"))]
        let _ = first;
        added
    }

    fn rank(&mut self) {
        self.hits.sort_by_key(|h| std::cmp::Reverse(h.score));
        if self.hits.len() > witnesses() {
            self.unlocated = self.unlocated.max(Some(self.hits[witnesses()].score));
            self.omitted = self.omitted.max(self.unlocated);
            self.unseen = self.unseen.max(self.omitted);
            self.hits.truncate(witnesses());
        }
    }
    fn clear_lead(&self) -> bool {
        self.hits.first().is_some_and(|first| {
            self.hits
                .get(1)
                .map(|h| h.score)
                .max(self.unseen)
                .is_none_or(|s| first.score - s >= MARGIN)
        })
    }
}

/// Every bisulfite alignment earns at most +2 per usable observation.
/// Mismatch refunds restore at most the mismatch loss. Noncanonical bases
/// cannot match and cost at least 2 (count U conservatively as its complement
/// is A). Clips, affine gaps, unassigned runs, splits and discordance only
/// subtract. Rescue obeys the same scoring and concordance adds no bonus.
/// A re-merge can only remove observations from the Open trim masks, even
/// when it changes the fragment end. Thus a retry cannot strictly improve
/// on a score already at the ceiling. Count both mates and
/// retain definite low-quality bases, including Q0, which can still match.
fn reopen_ceiling(raw: FragmentView<'_>, open: &FragmentInterpretation, dna: bool) -> i64 {
    let evidence = FragmentEvidenceView::new(raw, open);
    let mask = evidence.mapping_mask();
    ReadRole::ALL
        .into_iter()
        .map(|role| {
            let range = mask.range(role);
            let read = evidence.read(role).unwrap();
            // DNA can also match ambiguous IUPAC symbols.
            if dna {
                return 2 * (range.end - range.start) as i64;
            }
            2 * read.sequence()[range.start as usize..range.end as usize]
                .iter()
                .filter(|b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T' | b'U'))
                .count() as i64
        })
        .sum()
}

fn opposite(chemistry: ChemistryComparison) -> ChemistryComparison {
    match chemistry {
        ChemistryComparison::Dna => unreachable!(),
        ChemistryComparison::C2T => ChemistryComparison::G2A,
        ChemistryComparison::G2A => ChemistryComparison::C2T,
    }
}

fn hit_scores(ctx: MapperRunContext<'_>, query: &Prepared, hit: &Hit) -> (i32, i32) {
    let (raw, delta) = if ctx.mode == AnalysisMode::Meth {
        residual::hit_scores(query, hit, ctx.reference)
    } else {
        (hit.score, 0)
    };
    (raw - residual::clip_cost(hit, query.bases().len()), delta)
}

fn source_arm(s: &AlignedSource) -> Arm {
    Arm {
        orientation: s.orientation,
        chemistry: s.chemistry,
    }
}

fn agreement(left: &AlignedSource, right: &AlignedSource, gap: u64) -> bool {
    if left.contig_id != right.contig_id
        || left.orientation != right.orientation
        || left.chemistry != right.chemistry
    {
        return false;
    }
    let (a, b) = if left.orientation == GenomicOrientation::Forward {
        (left, right)
    } else {
        (right, left)
    };
    let end = a.intervals.last().unwrap().reference_end();
    let start = b.intervals[0].reference_start;
    start >= end && start - end <= gap
}

fn inner_clip(p: &Hypothesis, q: &Query, role: ReadRole) -> bool {
    if p.sources.len() != 1 || p.sources[0].intervals.len() != 1 {
        return false;
    }
    let s = &p.sources[0];
    let Some((i, range)) = s.read_ranges(role).next() else {
        return false;
    };
    i.is_match()
        && i.length >= 24
        && q.raw
            .iter()
            .filter(|r| r[role.index()].is_some_and(|x| u64::from(x) >= range.end))
            .count()
            >= 3
}

fn guard_inner(s: &mut AlignedSource, role: ReadRole) {
    let i = &mut s.intervals[0];
    if s.orientation.reverses(role) {
        i.reference_start += 2;
        *i.read_start[role.index()].as_mut().unwrap() -= 2;
    }
    i.length -= 2;
}

fn overlap_length(a: &Hypothesis, b: &Hypothesis) -> Option<usize> {
    if a.sources.len() != 1 || b.sources.len() != 1 {
        return None;
    }
    let (l, r) = (&a.sources[0], &b.sources[0]);
    if l.contig_id != r.contig_id
        || source_arm(l) != source_arm(r)
        || l.intervals.len() != 1
        || r.intervals.len() != 1
    {
        return None;
    }
    let (x, y) = (&l.intervals[0], &r.intervals[0]);
    if x.reference_start >= y.reference_end() || y.reference_start >= x.reference_end() {
        return None;
    }
    let forward = l.orientation == GenomicOrientation::Forward;
    let length = if forward {
        i128::from(y.reference_start) - i128::from(x.reference_start)
    } else {
        i128::from(x.reference_start) - i128::from(y.reference_start)
    } + i128::from(x.read_start[0]?)
        + i128::from(y.read_start[1]?)
        + 1;
    usize::try_from(length).ok().filter(|&n| n >= 20)
}

fn adjacent(a: &Hypothesis, b: &Hypothesis, gap: u64) -> bool {
    agreement(a.sources.last().unwrap(), &b.sources[0], gap)
}

impl Pipeline {
    // A long query uses bounded read profiles. Lift starts from each tile
    // to the same full-length diagonal, then score every tile there. A
    // tile can nominate a placement even if its neighbours have no keys.
    fn place_long(
        &mut self,
        q: &Query,
        ctx: MapperRunContext<'_>,
        events: &mut Events,
    ) -> SearchResult<Choices> {
        let n = q.bases.len();
        let width = n.div_ceil(n.div_ceil(MAX_BASES));
        let mut seeded = [false; 2];
        let mut result = Choices::default();
        for &comparison in ctx.mode.comparisons() {
            for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
                if !ctx.mode.allows(comparison, orientation) {
                    continue;
                }
                let arm = Arm {
                    orientation,
                    chemistry: crate::mapper::record::chemistry_comparison(comparison),
                };
                let index = ctx.index.iter().find(|s| s.space() == arm.space()).unwrap();
                let mut starts = std::collections::BTreeSet::new();
                #[cfg(feature = "diagnostics")]
                starts.extend(
                    q.injected
                        .iter()
                        .filter(|a| a.arm == arm && a.start >= 0)
                        .map(|a| a.start),
                );
                let mut loss = 0;
                let mut limited = false;
                let mut dropped = false;
                let tiles = || {
                    (0..n).step_by(width).map(|begin| {
                        let end = (begin + width).min(n);
                        let offset = if orientation == GenomicOrientation::Forward {
                            begin
                        } else {
                            n - end
                        };
                        (
                            offset,
                            prepare_query(arm, &q.bases[begin..end], &q.phred[begin..end], &COSTS),
                        )
                    })
                };
                for (offset, tile) in tiles() {
                    let config = search_config(ctx.mode);
                    self.ring.run(
                        index,
                        ctx.reference,
                        &[tile],
                        &[],
                        config,
                        |_, table, d, _| {
                            seeded[orientation as usize] |= !d.keyless;
                            loss += d.exhausted_cost;
                            limited |= d.overflow || d.capped;
                            events.exhausted |= d.overflow || d.rescue.exhausted;
                            events.intersection |= d.intersected;
                            for c in table.iter() {
                                let start = c.projected_start - offset as i64;
                                if start >= 0 {
                                    if starts.len() < config.candidate_cap {
                                        starts.insert(start);
                                    } else if !starts.contains(&start) {
                                        limited = true;
                                        dropped = true;
                                    }
                                }
                            }
                        },
                    )?;
                }
                if limited {
                    result.unseen = result
                        .unseen
                        .max(Some(q.perfect() - if dropped { 0 } else { loss }));
                }
                for start in starts {
                    let mut total = 0;
                    let mut opposing = 0;
                    let mut other_arm = arm;
                    if ctx.mode == AnalysisMode::Meth {
                        other_arm.chemistry = if arm.chemistry == ChemistryComparison::C2T {
                            ChemistryComparison::G2A
                        } else {
                            ChemistryComparison::C2T
                        };
                    }
                    for (offset, tile) in tiles() {
                        let pos = start + offset as i64;
                        let Outcome::Complete(ev) = tile.verify(ctx.reference, pos, u32::MAX)
                        else {
                            total = 0;
                            opposing = 0;
                            break;
                        };
                        total += if ctx.mode == AnalysisMode::Meth {
                            let begin = if orientation == GenomicOrientation::Forward {
                                offset
                            } else {
                                n - offset - tile.bases().len()
                            };
                            let range = begin..begin + tile.bases().len();
                            let other = prepare_query(
                                other_arm,
                                &q.bases[range.clone()],
                                &q.phred[range],
                                &COSTS,
                            );
                            if let Outcome::Complete(e) = other.verify(ctx.reference, pos, u32::MAX)
                            {
                                opposing += residual::neutral_score(&other, pos, &e, ctx.reference);
                            }
                            residual::neutral_score(&tile, pos, &ev, ctx.reference)
                        } else {
                            2 * tile.bases().len() as i32 - ev.cost as i32
                        };
                    }
                    if opposing >= 24
                        && let Some(s) = q.source(ctx.reference, other_arm, start as u64, 0..n, &[])
                    {
                        result.offer(opposing, vec![s]);
                    }
                    if total >= 24
                        && let Some(source) = q.source(ctx.reference, arm, start as u64, 0..n, &[])
                    {
                        result.offer(total, vec![source]);
                    }
                }
                result.rank();
            }
        }
        if seeded.contains(&false) && result.hits.first().is_some_and(|h| h.score < q.perfect()) {
            result.unseen = result.unseen.max(Some(q.perfect()));
        }
        Ok(result)
    }

    /// A short read, or one with errors in every syncmer, can lack even
    /// one global projection. On small references check every position
    /// directly. Do not turn this into an unbounded genome scan.
    fn unseeded(q: &Query, reference: &CanonicalReference) -> Choices {
        let mut out = Choices::default();
        let n = q.raw.len();
        if n < 8
            || reference.base_count() > 1 << 21
            || q.phred
                .iter()
                .filter(|&&qual| qual >= config().high_q)
                .count()
                < 8
        {
            return out;
        }
        let floor = if n < 12 && reference.base_count() <= 4096 {
            q.perfect()
        } else {
            24.max(n as i32)
        };
        if floor > q.perfect() {
            return out;
        }
        for search in &q.arms {
            let query = q.prepare(search.arm);
            let mut limit = (q.perfect() - floor) as u32;
            for start in 0..reference.base_count() {
                if let Outcome::Complete(ev) = query.verify(reference, start as i64, limit)
                    && let Some(source) = q.source(reference, search.arm, start, 0..n, &[])
                {
                    let score = q.perfect() - ev.cost as i32;
                    out.hits.push(Hypothesis {
                        discovery: Default::default(),
                        score,
                        sources: vec![source],
                        unseen: None,
                        split_bounds: vec![],
                    });
                    if out.hits.len() > witnesses() {
                        out.rank();
                        limit = (q.perfect() - out.hits[witnesses() - 1].score) as u32;
                        if limit == 0 {
                            // The unvisited suffix can contain further exact copies.
                            out.unseen = Some(q.perfect());
                            return out;
                        }
                    }
                }
            }
        }
        // Two exact pieces can both be shorter than an index key. On
        // small references enumerate the legal breakpoints directly.
        if out.hits.is_empty() && (24..=34).contains(&n) && reference.base_count() <= 4096 {
            let penalty = residual::global_split(AnalysisMode::Dna, reference.base_count());
            for cut in 12..=n - 12 {
                let exact = |range: Range<usize>| {
                    let mut found = vec![];
                    for search in &q.arms {
                        let arm = search.arm;
                        let tile = prepare_query(
                            arm,
                            &q.bases[range.clone()],
                            &q.phred[range.clone()],
                            &COSTS,
                        );
                        let span = if arm.orientation == GenomicOrientation::Forward {
                            range.clone()
                        } else {
                            n - range.end..n - range.start
                        };
                        for pos in 0..reference.base_count() {
                            if let Outcome::Complete(_) = tile.verify(reference, pos as i64, 0)
                                && let Some(source) =
                                    q.source(reference, arm, pos, span.clone(), &[])
                            {
                                found.push(source);
                                if found.len() == 2 {
                                    return found;
                                }
                            }
                        }
                    }
                    found
                };
                let left = exact(0..cut);
                if !left.is_empty() {
                    for r in exact(cut..n) {
                        for l in &left {
                            out.offer(q.perfect() - penalty, vec![l.clone(), r.clone()]);
                        }
                    }
                }
            }
        }
        out.rank();
        out
    }

    fn place(
        &mut self,
        q: &Query,
        ctx: MapperRunContext<'_>,
        events: &mut Events,
    ) -> SearchResult<Choices> {
        if q.bases.len() > MAX_BASES {
            return self.place_long(q, ctx, events);
        }
        let mut result = self.place_query(q, ctx, events);
        if result.hits.first().is_some_and(|h| h.score < q.perfect()) && q.keyless_orientation() {
            // A route without extractable keys cannot rule out a better
            // placement. Probed keys with zero hits still supply evidence.
            result.unseen = result.unseen.max(Some(q.perfect()));
            result.certified = false;
        }
        Ok(result)
    }

    fn place_query(
        &mut self,
        q: &Query,
        ctx: MapperRunContext<'_>,
        events: &mut Events,
    ) -> Choices {
        let mut result = Choices {
            unseen: q.screened,
            omitted: q.screened,
            unlocated: q.screened,
            ..Choices::default()
        };
        let reference = ctx.reference;
        let n = q.bases.len();
        let count: usize = q.arms.iter().map(|s| s.candidates.len()).sum();
        let seeds = &mut self.seeds;
        let projections = &mut self.projections;
        seeds.clear();
        projections.clear();
        seeds.reserve(count);
        if ctx.mode == AnalysisMode::Meth {
            projections.reserve(2 * count);
        } else {
            projections.reserve(count);
        }
        // At most two orientations per conversion alphabet. Share the
        // scalar fallback with flank ranking and traceback.
        let prepared = [const { std::cell::OnceCell::new() }; 4];
        let prepare = |idx: usize| prepared[idx].get_or_init(|| q.prepare(q.arms[idx].arm));
        let mut strongest = None;
        let mut any_proof = false;
        let mut min_loss = i32::MAX;
        let mut cursor = crate::search::ContigCursor::new(reference);
        let mut leaders = [i32::MIN; 8];
        for (index, search) in q.arms.iter().enumerate() {
            let d = search.decision;
            events.intersection |= d.intersected;
            events.exhausted |= d.rescue.exhausted || d.overflow;
            if d.certificate.certified || d.capped || d.overflow {
                min_loss = min_loss.min(d.exhausted_cost);
            }
            if d.capped {
                result.copies = result.copies.saturating_add(d.repeat_count);
            }
            if d.overflow || d.capped {
                result.unseen = result.unseen.max(Some(q.perfect() - d.exhausted_cost));
            }
            let neutral = ctx.mode == AnalysisMode::Meth;
            let mut profile = (neutral && search.candidates.len() > 1).then(|| {
                super::verify::NeutralProfile::new(
                    search.arm,
                    &q.bases,
                    &q.penalties(search.arm),
                    reference,
                )
            });
            for (i, c) in search.candidates.iter().enumerate() {
                let mut rescored = false;
                if neutral && let Some(next) = search.candidates.get(i + 8) {
                    super::ring::prefetch_window(reference, next.projected_start, n);
                }
                let mut score = i32::MIN;
                if c.state == State::Scored {
                    score = q.perfect() + c.score;
                }
                if neutral && c.state != State::OutsideContig {
                    // A converted CpG may destroy every key of the other
                    // chemistry. Rank both at the observed diagonal.
                    let other_arm = Arm {
                        orientation: search.arm.orientation,
                        chemistry: opposite(search.arm.chemistry),
                    };
                    let ranked = profile
                        .as_mut()
                        .and_then(|profile| {
                            // A pruned start must miss both the projection floor
                            // and the eight whole-read finalists. Flank ties
                            // recover its exact score in the second pass.
                            let floor = leaders[0]
                                .min(24)
                                .min(strongest.map_or(i32::MIN, |(s, _)| s));
                            profile.score(c.projected_start, floor)
                        })
                        .or_else(|| {
                            let p = prepare(index);
                            let Outcome::Complete(e) = p.verify_with_cursor(
                                reference,
                                c.projected_start,
                                u32::MAX,
                                &mut cursor,
                            ) else {
                                return None;
                            };
                            let other =
                                prepare(q.arms.iter().position(|a| a.arm == other_arm).unwrap());
                            let Outcome::Complete(o) = other.verify_with_cursor(
                                reference,
                                c.projected_start,
                                u32::MAX,
                                &mut cursor,
                            ) else {
                                return None;
                            };
                            Some([
                                residual::neutral_score(p, c.projected_start, &e, reference),
                                residual::neutral_score(other, c.projected_start, &o, reference),
                            ])
                        });
                    if let Some([current, competing]) = ranked {
                        score = current;
                        rescored = true;
                        if current > leaders[0] {
                            leaders[0] = current;
                            leaders.sort_unstable();
                        }
                        if competing >= 24 {
                            projections.push(Projection::new(
                                competing,
                                other_arm,
                                c.projected_start,
                                0,
                            ));
                        }
                    }
                }
                if score >= 24 {
                    projections.push(Projection::new(
                        score,
                        search.arm,
                        c.projected_start,
                        c.trim,
                    ));
                }
                if (c.state == State::Scored || (c.state == State::Pending && rescored))
                    && strongest.is_none_or(|(prior, _)| score > prior)
                {
                    strongest = Some((score, d.residual || c.state == State::Pending));
                    any_proof = d.certificate.certified;
                }
                seeds.push((index, c.projected_start, score, seeds.len()));
            }
        }
        // The first omitted distinct coordinate determines the rank
        // bound. Avoid constructing intervals for the remaining copies.
        // A diagonal can be nominated under both alphabets, so deduplicate
        // through offer() before counting it against the shortlist.
        if projections.len() > witnesses() {
            if let Some(joint) = &q.joint {
                for p in projections.iter_mut().filter(|p| p.trim == 0) {
                    let loss = joint.projection_loss(
                        ctx,
                        p.arm,
                        p.start as u64,
                        q.perfect() - i32::from(p.score),
                    );
                    p.rank = i16::try_from(q.perfect() - loss).expect("short-read physical score");
                }
            }
            projections.sort_by_key(|p| Reverse((p.rank, p.score)));
        }
        let mut best_projection = None;
        for &Projection {
            score,
            arm,
            start,
            trim,
            rank,
        } in projections.iter()
        {
            let score = i32::from(score);
            if let Some(source) = q.source(
                reference,
                arm,
                start as u64 + u64::from(trim.max(0) as u8),
                usize::from(trim.max(0) as u8)..n - usize::from((-trim).max(0) as u8),
                &[],
            ) {
                if best_projection.is_none_or(|(s, _)| score > s) {
                    best_projection = Some((score, start));
                }
                result.offer(score, vec![source]);
                if result.hits.len() > witnesses() {
                    result.hits.pop();
                    result.omitted = result.omitted.max(Some(i32::from(rank)));
                    result.unseen = result.unseen.max(result.omitted);
                    break;
                }
            }
        }
        result.rank();
        // One distinguishing high-quality base can break many overlapping
        // keys. Require evidence beyond a single edit before trusting an
        // incomplete search, even if the observed winner itself has errors.
        if let (Some(best), Some(bound)) = (result.hits.first(), result.unseen.as_mut())
            && ((result.hits.get(1).is_some_and(|h| h.score == *bound) && best.score - *bound <= 8)
                || q.arms
                    .iter()
                    .any(|s| s.decision.capped && s.decision.exhausted_cost <= 8))
        {
            result.one_edit = true;
            *bound = (*bound).max(best.score - MARGIN + 1);
        }
        let high = strongest.is_none_or(|(_, high)| high);
        // Both chemistries were rescored at each discovered diagonal.
        let neutral_complete = ctx.mode == AnalysisMode::Meth
            && !high
            && q.arms
                .iter()
                .all(|a| !a.decision.overflow && !a.decision.capped)
            && strongest.is_some_and(|(score, _)| score == q.perfect());
        result.certified = (any_proof || neutral_complete)
            && result.clear_lead()
            && strongest.is_some_and(|(score, _)| score >= q.perfect() - min_loss + MARGIN);
        if seeds.is_empty() && ctx.mode == AnalysisMode::Dna {
            return Self::unseeded(q, reference);
        }
        let best = result.hits.first().map_or(24, |h| h.score);
        // Tied copies compete symmetrically. Skipping the first one
        // would let an indel improve only the other copy.
        let best_start = best_projection
            .filter(|_| result.hits.get(1).is_none_or(|h| h.score < best))
            .map(|(_, start)| start);
        let affine = seeds.len() > 1 && banded_sw::competitive(q.perfect(), best);
        if seeds.is_empty() || (!high && !affine) || best == q.perfect() {
            return result;
        }
        result.certified = false;
        // Keep a bounded whole-read shortlist and add flank candidates
        // for the linear split solver. Discovery order breaks score ties.
        // Non-directional reads can nominate a start under both
        // chemistries. Allow the same four entries per alphabet.
        let affine_limit = if ctx.mode == AnalysisMode::Meth { 8 } else { 4 };
        let top = seeds.len().min(if high { 8 } else { affine_limit });
        if seeds.len() > top {
            seeds.select_nth_unstable_by_key(top, |s| (Reverse(s.2), s.3));
        }
        seeds[..top].sort_unstable_by_key(|s| (Reverse(s.2), s.3));
        let mut finalists = Vec::new();
        // Up to eight whole-read candidates and four per flank.
        let mut selected: [usize; 16] = std::array::from_fn(|i| i);
        let mut selected_len = top;
        if high && seeds.len() > 8 {
            // A breakpoint can leave the correct short diagonal far down
            // the whole-read ranking. Compare flanks in physical order.
            let mut halves = Vec::with_capacity(seeds.len());
            let profiles = [const { std::cell::OnceCell::new() }; 4];
            let mut fourth = [[u32::MAX; 4]; 2];
            for i in 0..seeds.len() {
                if let Some(next) = seeds.get(i + 8) {
                    super::ring::prefetch_window(reference, next.1, n);
                }
                let (idx, start, score, _) = seeds[i];
                let query = prepare(idx);
                let profile = profiles[idx].get_or_init(|| super::verify::FlankProfile::new(query));
                let reverse = query.arm.orientation == GenomicOrientation::Reverse;
                let mut limits = [fourth[0][3], fourth[1][3]];
                if reverse {
                    limits.swap(0, 1)
                }
                if let Some(mut costs) = profile.score(reference, &mut cursor, start, limits) {
                    if reverse {
                        costs.swap(0, 1)
                    }
                    for (best, cost) in fourth.iter_mut().zip(costs) {
                        if cost < best[3] {
                            best[3] = cost;
                            best.sort_unstable();
                        }
                    }
                    if ctx.mode == AnalysisMode::Meth && score == i32::MIN {
                        let Outcome::Complete(ev) =
                            query.verify_with_cursor(reference, start, u32::MAX, &mut cursor)
                        else {
                            continue;
                        };
                        seeds[i].2 = residual::neutral_score(query, start, &ev, reference);
                    }
                    halves.push((costs, i));
                }
            }
            for side in 0..2 {
                let key =
                    |&(cost, i): &([u32; 2], usize)| (cost[side], Reverse(seeds[i].2), seeds[i].3);
                if halves.len() > 4 {
                    halves.select_nth_unstable_by_key(4, key);
                }
                let count = halves.len().min(4);
                halves[..count].sort_unstable_by_key(key);
                for &(_, i) in halves.iter().take(4) {
                    if !selected[..selected_len].contains(&i) {
                        selected[selected_len] = i;
                        selected_len += 1;
                    }
                }
            }
        }
        let profiles = [const { std::cell::OnceCell::new() }; 4];
        let mut floor = best.saturating_sub(MARGIN).max(24);
        for &i in &selected[..selected_len] {
            let (idx, start, score, _) = seeds[i];
            let split = high && (best <= q.perfect() - 16 || score >= best - 24);
            let compete = affine && i < affine_limit && Some(start) != best_start;
            if !compete && !split {
                continue;
            }
            let query = prepare(idx);
            let search = &q.arms[idx];
            let evidence = if split {
                match search.decision.winner {
                    Some((x, ev)) if x == start => Some(ev),
                    _ => match query.verify(reference, start, u32::MAX) {
                        Outcome::Complete(ev) => Some(ev),
                        _ => None,
                    },
                }
            } else {
                None
            };
            let profile = || profiles[idx].get_or_init(|| banded_sw::Profile::new(query));
            // A damaged leading diagonal still needs local extension for
            // terminal gaps, even if no competing start was discovered.
            let repair =
                split && i == 0 && !compete && (best <= q.perfect() - 16 || evidence.is_none());
            let hit = if repair {
                self.corridor.align(reference, query, profile(), start)
            } else if compete {
                self.corridor
                    .align_above(reference, query, profile(), start, floor)
            } else {
                None
            };
            if let Some(h) = &hit
                && let Some(s) = q.source(
                    reference,
                    query.arm,
                    h.reference.start,
                    h.read.clone(),
                    &h.ops,
                )
            {
                let (score, delta) = hit_scores(ctx, query, h);
                if ctx.mode == AnalysisMode::Meth {
                    let other = score + delta;
                    if other >= 24 {
                        let mut flipped = s.clone();
                        flipped.chemistry = opposite(flipped.chemistry);
                        result.offer(other, vec![flipped]);
                    }
                }
                floor = floor.max(score - MARGIN);
                result.offer(score, vec![s]);
                if result.hits.len() > 2 * witnesses() {
                    result.rank();
                }
                if let Some(other) = banded_sw::alternate_start(
                    reference,
                    query,
                    h,
                    profile(),
                    &mut self.corridor.scratch,
                ) && let Some(s) = q.source(
                    reference,
                    query.arm,
                    other.reference.start,
                    other.read.clone(),
                    &other.ops,
                ) {
                    result.offer(hit_scores(ctx, query, &other).0, vec![s]);
                }
            }
            if !split {
                continue;
            }
            if let Some(ev) = evidence {
                finalists.push((idx, start, ev, hit));
            } else {
                let contigs = reference.contigs();
                let first =
                    contigs.partition_point(|c| (c.base_offset + c.base_length) as i64 <= start);
                for c in contigs[first..]
                    .iter()
                    .take_while(|c| (c.base_offset as i64) < start + n as i64)
                {
                    let span = c.base_offset..c.base_offset + c.base_length;
                    let overlap =
                        (span.end as i64).min(start + n as i64) - (span.start as i64).max(start);
                    if overlap >= 12 {
                        finalists.push((idx, start, query.partial(reference, start, span), None));
                    }
                }
            }
        }
        let diags: Vec<_> = finalists
            .iter()
            .map(|(idx, start, ev, hit)| Diagonal {
                query: prepare(*idx),
                projected_start: *start,
                evidence: *ev,
                local: false,
                aligned: hit.as_ref(),
            })
            .collect();
        Self::resolve_into(q, ctx, &diags, false, &mut result);
        result.rank();
        if let Some(best) = result.hits.first().filter(|h| h.sources.len() == 1) {
            let placed: usize = best.sources[0]
                .intervals
                .iter()
                .filter(|i| i.op != AlignedOp::Deletion)
                .map(|i| i.length as usize)
                .sum();
            // An unassigned high-quality tail can clear the reporting
            // threshold on its own. Even a rejected secondary origin leaves
            // uncertainty about this tail, independent of the main source.
            if placed + 20 <= n {
                let source = &best.sources[0];
                let observed = |role: ReadRole, x: u32| {
                    source
                        .read_ranges(role)
                        .any(|(_, r)| r.contains(&u64::from(x)))
                };
                result.uncertain_tail = q
                    .raw
                    .iter()
                    .zip(&q.phred)
                    .filter(|(raw, qual)| {
                        **qual >= config().high_q
                            && !ReadRole::ALL
                                .into_iter()
                                .any(|role| raw[role.index()].is_some_and(|x| observed(role, x)))
                    })
                    .count()
                    >= 20;
            }
        }
        result
    }

    fn resolve_into(
        q: &Query,
        ctx: MapperRunContext<'_>,
        diags: &[Diagonal<'_>],
        discordant: bool,
        result: &mut Choices,
    ) {
        let reference = ctx.reference;
        for r in residual::resolve(reference, ctx.mode, diags, discordant) {
            debug_assert_eq!(r.class == residual::Class::Split, r.pieces.len() >= 2);
            let sources: Option<Vec<_>> = r
                .pieces
                .iter()
                .map(|(arm, h)| {
                    q.source(reference, *arm, h.reference.start, h.read.clone(), &h.ops)
                })
                .collect();
            if let Some(sources) = sources {
                if ctx.mode == AnalysisMode::Meth && !discordant {
                    // Both arms must switch together to preserve XR.
                    let mut score = r.score;
                    for (arm, h) in &r.pieces {
                        let d = diags.iter().find(|d| d.query.arm == *arm).unwrap();
                        score += residual::opposite_delta(d.query, h, reference);
                    }
                    if score >= 24 {
                        let mut flipped = sources.clone();
                        for s in &mut flipped {
                            s.chemistry = opposite(s.chemistry);
                        }
                        result.offer(score, flipped);
                    }
                }
                result.offer(r.score, sources);
            }
        }
    }

    /// An inner clip can be too short to own a syncmer. Vote with just
    /// that clip, then rescore its projection against the original query.
    fn local_split(
        &mut self,
        q: &Query,
        found: &mut Choices,
        ctx: MapperRunContext<'_>,
        first: bool,
        anchor: &AlignedSource,
        gap: u64,
    ) -> bool {
        let Some(leader) = found.hits.first() else {
            return false;
        };
        // The outer source remains the anchor when a genome-wide split
        // was found first. A nearer inner source can still win.
        let main = if first {
            &leader.sources[0]
        } else {
            leader.sources.last().unwrap()
        };
        let role = if first { ReadRole::R1 } else { ReadRole::R2 };
        let Some(last) = main.read_ranges(role).map(|(_, r)| r.end).max() else {
            return false;
        };
        let n = q.raw.len();
        let extra = q
            .raw
            .iter()
            .filter(|raw| raw[role.index()].is_some_and(|i| u64::from(i) >= last))
            .count();
        if extra < residual::MIN_LOCAL_ARM || extra + residual::MIN_LOCAL_ARM > n {
            return false;
        }
        let r = if first { n - extra..n } else { 0..extra };
        let arm = source_arm(anchor);
        // The candidate here is only the clipped tail. Its projected
        // start at the gap limit differs from that of the whole read.
        let contig = &ctx.reference.contigs()[anchor.contig_id as usize];
        let pos = contig.base_offset
            + if first == (arm.orientation == GenomicOrientation::Forward) {
                anchor.intervals[0]
                    .reference_start
                    .saturating_sub(extra as u64)
            } else {
                anchor
                    .intervals
                    .last()
                    .unwrap()
                    .reference_end()
                    .min(contig.base_length - 1)
            };
        let sub = prepare_query(arm, &q.bases[r.clone()], &q.phred[r.clone()], &COSTS);
        let index = ctx.index.iter().find(|s| s.space() == arm.space()).unwrap();
        let hits = self.corridor.rescue(ctx.reference, index, &sub, pos, gap);
        if hits.is_empty() {
            return false;
        }
        let query = q.prepare(arm);
        let mut diags = Vec::new();
        let offset = if arm.orientation == GenomicOrientation::Forward {
            r.start
        } else {
            n - r.end
        };
        for h in hits {
            let start = h.reference.start as i64 - h.read.start as i64 - offset as i64;
            if h.score >= 24
                && let Outcome::Complete(ev) = query.verify(ctx.reference, start, u32::MAX)
            {
                diags.push(Diagonal {
                    query: &query,
                    projected_start: start,
                    evidence: ev,
                    local: true,
                    aligned: None,
                });
            }
        }
        if diags.is_empty() {
            return false;
        }
        let primary = if source_arm(main) == arm {
            &query
        } else {
            &q.prepare(source_arm(main))
        };
        // Re-use the same local arm for every competing outer copy.
        // Discounting the junction for the leader alone would manufacture
        // a margin equal to the difference in opening costs.
        for other in &found.hits {
            let outer = if first {
                &other.sources[0]
            } else {
                other.sources.last().unwrap()
            };
            if source_arm(outer) != primary.arm {
                continue;
            }
            let Some((run, _)) = outer.read_ranges(role).find(|(i, _)| i.is_match()) else {
                continue;
            };
            let Some(offset) = q
                .raw
                .iter()
                .position(|r| r[role.index()] == run.read_start[role.index()])
            else {
                continue;
            };
            let offset = if outer.orientation == GenomicOrientation::Forward {
                offset
            } else {
                n - 1 - offset
            };
            let c = &ctx.reference.contigs()[outer.contig_id as usize];
            let start = (c.base_offset + run.reference_start) as i64 - offset as i64;
            if diags.iter().any(|d| !d.local && d.projected_start == start) {
                continue;
            }
            diags.push(Diagonal {
                query: primary,
                projected_start: start,
                evidence: primary.partial(
                    ctx.reference,
                    start,
                    c.base_offset..c.base_offset + c.base_length,
                ),
                local: false,
                aligned: None,
            });
        }
        let mut local = Choices::default();
        Self::resolve_into(q, ctx, &diags, true, &mut local);
        let mut rescued = false;
        for h in local.hits {
            if h.sources.len() == 2
                && if first {
                    agreement(&h.sources[1], anchor, gap)
                } else {
                    agreement(anchor, &h.sources[0], gap)
                }
            {
                found.union(h, Discovery::CORRIDOR, mate_limit());
                rescued = true;
            }
        }
        rescued
    }

    fn rescue(
        &mut self,
        q: &Query,
        found: &mut Choices,
        mate: &Choices,
        first: bool,
        ctx: MapperRunContext<'_>,
        gap: u64,
    ) -> bool {
        if q.raw.len() > MAX_BASES {
            return false;
        }
        let Some(anchor) = mate.hits.first().map(|p| {
            if first {
                &p.sources[0]
            } else {
                p.sources.last().unwrap()
            }
        }) else {
            return false;
        };
        let before = first == (anchor.orientation == GenomicOrientation::Forward);
        let c = &ctx.reference.contigs()[anchor.contig_id as usize];
        let start = if before {
            anchor.intervals[0]
                .reference_start
                .saturating_sub(q.raw.len() as u64)
        } else {
            anchor
                .intervals
                .last()
                .unwrap()
                .reference_end()
                .min(c.base_length - 1)
        };
        let mut rescued = self.local_split(q, found, ctx, first, anchor, gap);
        let mut local = vec![];
        for a in &q.arms {
            let arm = a.arm;
            if arm != source_arm(anchor) {
                continue;
            }
            let query = q.prepare(arm);
            let index = ctx.index.iter().find(|s| s.space() == arm.space()).unwrap();
            if found.unseen.is_some() {
                let floor = found
                    .hits
                    .iter()
                    .filter(|h| {
                        h.sources.len() == 1
                            && if first {
                                agreement(&h.sources[0], anchor, gap)
                            } else {
                                agreement(anchor, &h.sources[0], gap)
                            }
                    })
                    .map(|h| h.score - 18)
                    .max()
                    .unwrap_or(24)
                    .max(24);
                let retained = found
                    .hits
                    .iter()
                    .filter_map(|h| {
                        let [s] = h.sources.as_slice() else {
                            return None;
                        };
                        let [r] = s.intervals.as_slice() else {
                            return None;
                        };
                        (s.contig_id == anchor.contig_id
                            && source_arm(s) == arm
                            && r.is_match()
                            && r.length as usize == q.raw.len())
                        .then_some(c.base_offset + r.reference_start)
                    })
                    .collect::<Vec<_>>();
                let (copies, overlap) = Corridor::local_copies(
                    ctx.reference,
                    &query,
                    c.base_offset + start,
                    gap,
                    ctx.mode == AnalysisMode::Meth,
                    before,
                    CopyScope {
                        floor,
                        retained: &retained,
                    },
                );
                found.best_overlap = overlap;
                for (score, pos) in copies {
                    if let Some(source) = q.source(ctx.reference, arm, pos, 0..q.raw.len(), &[])
                        && if first {
                            agreement(&source, anchor, gap)
                        } else {
                            agreement(anchor, &source, gap)
                        }
                    {
                        local.push((score, source));
                    }
                }
                if local.iter().any(|(s, _)| *s == q.perfect()) {
                    // A gap or clip cannot come within the acceptance margin.
                    break;
                }
            }
            let hits = self.corridor.rescue_side(
                ctx.reference,
                index,
                &query,
                c.base_offset + start,
                gap,
                Some(before),
            );
            for h in hits {
                let score = hit_scores(ctx, &query, h).0;
                if score < 24 {
                    continue;
                }
                if let Some(source) = q.source(
                    ctx.reference,
                    arm,
                    h.reference.start,
                    h.read.clone(),
                    &h.ops,
                ) && if first {
                    agreement(&source, anchor, gap)
                } else {
                    agreement(anchor, &source, gap)
                } {
                    rescued |= found.offer_rescue(score, source, first);
                }
            }
        }
        // Local copies remain eligible even below the global rank cutoff.
        for (score, source) in local {
            rescued |= found.offer_rescue(score, source, first);
        }
        found.hits.sort_by(emit::compare);
        rescued
    }

    /// Intersect near-best DNA projections before either shortlist is
    /// truncated. Look up the legal interval in reference order, including
    /// the full inner gap on both strands.
    fn repeated_pair(
        q1: &Query,
        q2: &Query,
        reference: &CanonicalReference,
        gap: u64,
    ) -> Option<Choices> {
        let many =
            |q: &Query| q.arms.iter().map(|s| s.candidates.len()).sum::<usize>() > witnesses();
        if (!many(q1) && !many(q2)) || q1.keyless_orientation() || q2.keyless_orientation() {
            return None;
        }
        let top = |q: &Query| {
            let all = q
                .arms
                .iter()
                .flat_map(|s| &s.candidates)
                .filter(|c| c.state == State::Scored);
            let best = all.clone().map(|c| c.score).max()?;
            let mut scored: Vec<_> = all
                .filter(|c| c.score >= best - DNA_PAIR_SLACK)
                .copied()
                .collect();
            scored.sort_unstable_by_key(|c| c.projected_start);
            Some((best, scored))
        };
        let (lscore, left) = top(q1)?;
        let (rscore, right) = top(q2)?;
        let ceiling = q1.perfect() + q2.perfect();
        let independent = ceiling + lscore + rscore;
        // With one unambiguous anchor, use the local search instead. Also
        // fall through once the pair loses enough points to admit a deletion.
        if left.len() <= 1 || right.len() <= 1 || independent <= ceiling - banded_sw::GAP_OPEN {
            return None;
        }
        let mut result = Choices::default();
        let gap = i64::try_from(gap).unwrap_or(i64::MAX);
        for l in left {
            let forward = l.arm.orientation == GenomicOrientation::Forward;
            let (lo, hi) = if forward {
                let end = l.projected_start + q1.raw.len() as i64;
                (end, end.saturating_add(gap))
            } else {
                let start = l.projected_start - q2.raw.len() as i64;
                (start.saturating_sub(gap), start)
            };
            let begin = right.partition_point(|c| c.projected_start < lo);
            for r in right[begin..]
                .iter()
                .take_while(|c| c.projected_start <= hi)
            {
                let score = ceiling + l.score + r.score;
                if l.arm != r.arm || score < independent - DNA_PAIR_SLACK {
                    continue;
                }
                let mut a = q1.source(
                    reference,
                    l.arm,
                    l.projected_start as u64,
                    0..q1.raw.len(),
                    &[],
                )?;
                let mut b = q2.source(
                    reference,
                    r.arm,
                    r.projected_start as u64,
                    0..q2.raw.len(),
                    &[],
                )?;
                if a.contig_id != b.contig_id {
                    continue;
                }
                if !forward {
                    std::mem::swap(&mut a, &mut b);
                }
                a.intervals.extend(b.intervals);
                result.offer(score, vec![a]);
                if result.hits.len() > witnesses() {
                    #[cfg(feature = "diagnostics")]
                    crate::diagnostics::anchor_budget_reached();
                    result.rank();
                    if result.unseen == Some(independent) {
                        return Some(result);
                    }
                }
            }
        }
        result.rank();
        let winner = result.hits.first()?;
        if winner.score <= ceiling - banded_sw::GAP_OPEN {
            return None;
        }
        for (q, other) in [(q1, rscore), (q2, lscore)] {
            for search in &q.arms {
                let d = search.decision;
                if d.capped || d.overflow {
                    result.unseen = result.unseen.max(Some(ceiling + other - d.exhausted_cost));
                }
            }
        }
        for h in &mut result.hits {
            h.discovery = Discovery::RANGE;
        }
        Some(result)
    }

    fn place_single(
        &mut self,
        q: &mut Query,
        ctx: MapperRunContext<'_>,
        events: &mut Events,
        evidence: FragmentEvidenceView<'_, '_>,
    ) -> SearchResult<Choices> {
        if ctx.mode == AnalysisMode::Meth {
            q.continue_independently(ctx)?;
        } else {
            let plan = q.continuation(ctx);
            q.extend(ctx, plan, &mut continuation_budget())?;
        }
        let mut choices = self.place(q, ctx, events)?;
        if let Some(joint) = &q.joint
            && q.arms.iter().any(|s| s.decision.capped)
        {
            let mut best = i32::MIN;
            let mut runner = i32::MIN;
            for h in &choices.hits {
                let score = joint.score(ctx, evidence, h);
                runner = runner.max(score.min(best));
                best = best.max(score);
            }
            if runner == i32::MIN || best - runner >= MARGIN {
                let loss = if best == i32::MIN {
                    q.perfect()
                } else {
                    joint.perfect() - best
                };
                let spent = q.arms.iter().map(|s| s.continued).sum::<usize>();
                let mut allowance = (4 * continuation_budget()).saturating_sub(spent);
                let mut quota = 2 * arm_budget();
                if q.refine(
                    ctx,
                    [loss + STABLE, loss + MARGIN],
                    loss + STABLE,
                    &mut allowance,
                    &mut quota,
                )? {
                    if quota == 2 * arm_budget() {
                        choices.refresh(q);
                    } else {
                        choices.augment(self.place(q, ctx, events)?, Discovery::REFINEMENT, q);
                    }
                }
            }
        }
        Ok(choices)
    }

    fn continue_pair(
        &mut self,
        parts: &mut [Query],
        choices: &mut [Choices; 2],
        ctx: MapperRunContext<'_>,
        events: &mut Events,
        budget: &mut usize,
    ) -> SearchResult<()> {
        if choices.iter().any(Choices::clear_lead) {
            return Ok(());
        }
        let mut plans = [parts[0].continuation(ctx), parts[1].continuation(ctx)];
        let first = usize::from(plans[1].priority() < plans[0].priority());
        for i in [first, 1 - first] {
            if parts[i].extend(ctx, std::mem::take(&mut plans[i]), budget)? {
                choices[i].augment(
                    self.place(&parts[i], ctx, events)?,
                    Discovery::CONTINUATION,
                    &parts[i],
                );
                // A local search beside a clear anchor can recover a copy
                // without replaying the other mate's global posting lists.
                if choices[i].clear_lead() {
                    break;
                }
            }
        }
        Ok(())
    }

    fn try_consensus(
        &mut self,
        job: &Job<'_>,
        a: &Choices,
        b: &Choices,
        ctx: MapperRunContext<'_>,
        events: &mut Events,
        previous: Option<(&Job<'_>, &Choices)>,
    ) -> SearchResult<Option<Choices>> {
        if let Some((left, right)) = a.hits.first().zip(b.hits.first())
            && let Some(length) = if ctx.mode == AnalysisMode::Dna {
                // One clear mate suffices to nominate a length. Re-apply
                // all masks before comparing the merged copies.
                a.hits
                    .iter()
                    .take_while(|h| h.score == left.score)
                    .flat_map(|l| {
                        b.hits
                            .iter()
                            .take_while(|h| h.score == right.score)
                            .filter_map(move |r| overlap_length(l, r))
                    })
                    .next()
            } else if a.clear_lead() && b.clear_lead() {
                overlap_length(left, right)
            } else {
                None
            }
        {
            // A short overlap may have lacked enough raw positions to
            // establish a lead. Reapply fragment-relative masks at its
            // reference-supported length, then place the consensus once.
            // A retry has identical raw reads and trim settings. At the
            // original length the mask, qualities and observations are
            // identical by construction. Even a different length can yield
            // the same retained observations when ends are masked. place()
            // then reproduces a pool already retained by finish().
            if previous.is_some_and(|(old, prior)| {
                !prior.hits.is_empty() && old.interpretation.length() == Some(length)
            }) {
                return Ok(Some(Choices::default()));
            }
            let mut merged = Job::new(job.raw, job.interpretation.with_reference_length(length));
            if merged.parts.len() == 1 {
                if let Some((_, prior)) =
                    previous.filter(|(old, _)| old.parts[0].raw == merged.parts[0].raw)
                {
                    if !prior.hits.is_empty() {
                        return Ok(Some(Choices::default()));
                    }
                    // An empty consensus search previously fell through to
                    // mate rescue. Skip only its redundant search.
                } else {
                    self.search(std::slice::from_mut(&mut merged), ctx)?;
                    let mut joint = self.place_single(
                        &mut merged.parts[0],
                        ctx,
                        events,
                        FragmentEvidenceView::new(job.raw, &job.interpretation),
                    )?;
                    if !joint.hits.is_empty() {
                        joint.bound_split_pieces(&merged.parts[0], ctx);
                        joint.score_consensus(
                            &merged.parts[0],
                            ctx,
                            FragmentEvidenceView::new(job.raw, &job.interpretation),
                        );
                        joint.reference_length = Some(length);
                        joint.certified = false;
                        return Ok(Some(joint));
                    }
                }
            }
        }
        Ok(None)
    }

    fn solve(
        &mut self,
        job: &mut Job<'_>,
        ctx: MapperRunContext<'_>,
        gap: u64,
        events: &mut Events,
        previous: Option<(&Job<'_>, &Choices)>,
    ) -> SearchResult<Choices> {
        let Some((q1, rest)) = job.parts.split_first_mut() else {
            return Ok(Choices::default());
        };
        let Some(q2) = rest.first_mut() else {
            let open = job
                .interpretation
                .without_direct_overlap()
                .unwrap_or(job.interpretation);
            let mut a =
                self.place_single(q1, ctx, events, FragmentEvidenceView::new(job.raw, &open))?;
            // A high-quality, independently placed single-read tail has no
            // adapter explanation. Charge an additional clip opening when a
            // supported split survived the resolver's close-rival filter.
            if job.raw.reads().len() == 1
                && a.uncertain_tail
                && a.hits.iter().any(|h| h.sources.len() > 1)
            {
                for h in &mut a.hits {
                    if h.sources.len() == 1 {
                        h.score -= residual::CLIP_OPEN;
                    }
                }
                a.rank();
            }
            a.bound_split_pieces(q1, ctx);
            return Ok(a);
        };
        // When both reads span the entire insert, pairing different copies
        // cannot explain a conflicting base as two independent observations.
        // Keep such pairs as discordant alternatives to the shared path.
        let coextensive = ctx.mode == AnalysisMode::Dna
            && previous
                .filter(|(_, p)| !p.hits.is_empty())
                .and_then(|(old, _)| old.interpretation.length())
                .or(job.interpretation.length())
                .is_some_and(|length| {
                    let mask =
                        FragmentEvidenceView::new(job.raw, &job.interpretation).mapping_mask();
                    ReadRole::ALL
                        .into_iter()
                        .all(|role| mask.range(role).end == length as u64)
                });
        let repeated = if ctx.mode == AnalysisMode::Dna && !coextensive {
            Self::repeated_pair(q1, q2, ctx.reference, gap)
        } else {
            None
        };
        let mut budget = continuation_budget();
        if ctx.mode == AnalysisMode::Meth {
            q1.continue_independently(ctx)?;
            q2.continue_independently(ctx)?;
        }
        let mut placements = [self.place(q1, ctx, events)?, self.place(q2, ctx, events)?];
        if ctx.mode != AnalysisMode::Meth {
            self.continue_pair(&mut job.parts, &mut placements, ctx, events, &mut budget)?;
        }
        let can_refine = placements.iter().all(|p| !p.hits.is_empty())
            && placements.iter().zip(&job.parts).any(|(p, q)| {
                p.unseen.is_some()
                    && q.arms
                        .iter()
                        .any(|s| s.decision.capped && !s.decision.overflow)
            });
        let mut priced = can_refine.then(|| {
            job.price_pairs(
                ctx,
                gap,
                coextensive,
                [&placements[0], &placements[1]],
                &mut self.pairs,
            )
        });
        if priced.is_some()
            && self.refine_pair(job, &mut placements, ctx, events, previous, &mut budget)?
        {
            priced = None;
        }
        let [mut a, mut b] = placements;
        let mut retried = false;
        let mut scanned = [None; 2];
        let mut consensus = None;
        let (concordant, anchored_a, anchored_b) = loop {
            let (q1, q2) = (&job.parts[0], &job.parts[1]);
            if consensus.is_none() {
                consensus = self.try_consensus(job, &a, &b, ctx, events, previous)?;
            }
            let concordant = a
                .hits
                .first()
                .zip(b.hits.first())
                .is_some_and(|(l, r)| adjacent(l, r, gap));
            let clipped = |choices: &Choices, q: &Query| {
                choices.hits.first().is_some_and(|p| {
                    p.sources.len() == 1
                        && p.sources[0]
                            .intervals
                            .iter()
                            .filter(|i| i.op != AlignedOp::Deletion)
                            .map(|i| i.length as usize)
                            .sum::<usize>()
                            + residual::MIN_LOCAL_ARM
                            <= q.bases.len()
                })
            };
            let needs_rescue = |hits: &Choices, q: &Query| {
                !concordant
                    || !hits.clear_lead()
                    || clipped(hits, q)
                    || hits
                        .unseen
                        .is_some_and(|u| hits.hits[0].score - u <= STABLE)
            };
            let try_a = needs_rescue(&a, q1);
            let try_b = needs_rescue(&b, q2);
            // Coverage belongs to this exact side, chemistry, contig
            // and inner endpoint. A retry cannot invalidate old hits.
            let scope = |mate: &Choices, first: bool| {
                let h = mate.hits.first()?;
                let anchor = if first {
                    &h.sources[0]
                } else {
                    h.sources.last()?
                };
                let before = first == (anchor.orientation == GenomicOrientation::Forward);
                let edge = if before {
                    anchor.intervals[0].reference_start
                } else {
                    anchor.intervals.last()?.reference_end()
                };
                Some((anchor.contig_id, source_arm(anchor), edge))
            };
            let anchor_b = scope(&b, true);
            let anchored_a = try_a && b.clear_lead() && q1.raw.len() <= MAX_BASES;
            if anchored_a && anchor_b != scanned[0] {
                scanned[0] = anchor_b;
                priced = None;
                a.best_overlap = None;
                events.corridor |= self.rescue(q1, &mut a, &b, true, ctx, gap);
            }
            let anchor_a = scope(&a, false);
            let anchored_b = try_b && a.clear_lead() && q2.raw.len() <= MAX_BASES;
            if anchored_b && anchor_a != scanned[1] {
                scanned[1] = anchor_a;
                priced = None;
                b.best_overlap = None;
                events.corridor |= self.rescue(q2, &mut b, &a, false, ctx, gap);
            }
            // A corridor covers one contiguous source. A split, substantial
            // clip or discordant leaders can still need distant postings.
            // Spend only the remaining pair budget, then reconsider overlap
            // and rebuild any corridors conditional on the old anchors.
            if !retried
                && ctx.mode != AnalysisMode::Meth
                && (anchored_a || anchored_b)
                && !a.hits.first().zip(b.hits.first()).is_some_and(|(l, r)| {
                    l.sources.len() == 1
                        && r.sources.len() == 1
                        && adjacent(l, r, gap)
                        && !clipped(&a, q1)
                        && !clipped(&b, q2)
                })
            {
                let mut changed = [false; 2];
                for (m, (q, anchored)) in job
                    .parts
                    .iter_mut()
                    .zip([anchored_a, anchored_b])
                    .enumerate()
                {
                    if anchored {
                        let plan = q.continuation(ctx);
                        changed[m] = q.extend(ctx, plan, &mut budget)?;
                    }
                }
                if changed[0] || changed[1] {
                    if changed[0] {
                        a.augment(
                            self.place(&job.parts[0], ctx, events)?,
                            Discovery::RETRY,
                            &job.parts[0],
                        );
                    }
                    if changed[1] {
                        b.augment(
                            self.place(&job.parts[1], ctx, events)?,
                            Discovery::RETRY,
                            &job.parts[1],
                        );
                    }
                    priced = None;
                    retried = true;
                    continue;
                }
            }
            break (
                concordant,
                anchored_a && anchor_b == scope(&b, true),
                anchored_b,
            );
        };
        let (q1, q2) = (&job.parts[0], &job.parts[1]);
        if a.hits.is_empty() {
            b.bound_split_pieces(q2, ctx);
            b.certified = false;
            if let Some(pair) = repeated {
                b.compete(pair);
            }
            return Ok(b);
        }
        if b.hits.is_empty() {
            a.bound_split_pieces(q1, ctx);
            a.certified = false;
            if let Some(pair) = repeated {
                a.compete(pair);
            }
            return Ok(a);
        }
        let pairs = &mut self.pairs;
        let pairs::Pricing {
            ends_a,
            ends_b,
            discordant,
            discarded,
        } = priced.unwrap_or_else(|| job.price_pairs(ctx, gap, coextensive, [&a, &b], pairs));
        let evidence = FragmentEvidenceView::new(job.raw, &job.interpretation);
        let global = residual::global_split(ctx.mode, ctx.reference.base_count());
        let mut result = Choices::default();
        let (std::cmp::Reverse(best), li, ri, joined) = pairs[0];
        // Intersect the two searches only for an identical insert and
        // effective observation masks. A clipped shared edge remains an
        // independent alternative even at this exact insert length.
        let covered = |length: usize, pool: &Choices| {
            let inferred = job.interpretation.with_reference_length(length);
            let mask = FragmentEvidenceView::new(job.raw, &inferred).mapping_mask();
            ReadRole::ALL
                .into_iter()
                .all(|r| {
                    let range = mask.range(r);
                    let q = &job.parts[r.index()];
                    range.end - range.start == q.raw.len() as u64
                        && q.raw[if r == ReadRole::R1 {
                            0
                        } else {
                            q.raw.len() - 1
                        }][r.index()]
                        .map(u64::from)
                            == Some(range.start)
                })
                .then_some(geometry::Covered {
                    length,
                    bound: pool.unseen,
                })
        };
        let common = [
            consensus
                .as_ref()
                .and_then(|c| covered(c.reference_length?, c)),
            previous.and_then(|(j, p)| {
                (!p.hits.is_empty()).then_some(())?;
                covered(j.interpretation.length()?, p)
            }),
        ];
        let local = gap <= crate::mapper::policy::MAX_LOCAL_GAP;
        let mut bounds = geometry::bounds(
            &job.parts,
            [&a, &b],
            [anchored_a && local, anchored_b && local],
            common,
            ctx,
            discordant,
            consensus
                .iter()
                .chain(previous.map(|(_, choices)| choices))
                .chain([&a, &b])
                .filter_map(|c| c.hits.first().map(|h| h.score))
                .fold(best, i32::max),
        );
        // A local repeat can win solely by avoiding the discordance
        // penalty. The corridor is conditional on an anchor. It cannot
        // independently refute a better alignment outside that corridor.
        if joined && ctx.mode != AnalysisMode::Dna {
            for (bound, (choices, index)) in bounds.iter_mut().zip([(&a, li), (&b, ri)]) {
                // A fully observed shared junction pays the global opening
                // and carries evidence from both ends on the same path.
                // It never receives the local corridor discount.
                if choices.hits[index].score < choices.hits[0].score
                    && !(choices.hits[index].sources.len() > 1
                        && job.merge(&a.hits[li], &b.hits[ri]).is_some())
                {
                    *bound = Some(best);
                }
            }
        }
        result.unseen = bounds[0].max(bounds[1]);
        if let Some(tail) = &discarded {
            #[cfg(feature = "diagnostics")]
            crate::diagnostics::anchor_budget_reached();
            result.unseen = result.unseen.max(Some(tail.best));
        }
        for &(Reverse(score), i, j, join) in pairs.iter() {
            let mut scoped = bounds;
            if let Some(tail) = &discarded {
                for (bound, limit) in scoped.iter_mut().zip(tail.excluding(i, j)) {
                    *bound = (*bound).max(limit);
                }
            }
            let (left, right) = (&a.hits[i], &b.hits[j]);
            let merged = (join && overlap::possible(left, right))
                .then(|| job.merge(left, right))
                .flatten();
            let shared = merged.is_some();
            let sources = if let Some((_, path)) = merged {
                // Reconstruct only retained paths instead of holding a
                // quadratic number of CIGARs in the pair workspace.
                path
            } else {
                let mut sources = left.sources.clone();
                if let Some(guarded) = &ends_a[i] {
                    sources[0].clone_from(guarded);
                }
                let mut tail = right.sources.clone();
                if let Some(guarded) = &ends_b[j] {
                    tail[0].clone_from(guarded);
                }
                let mut tail = tail.into_iter();
                if join {
                    let last = sources.last_mut().unwrap();
                    let next = tail.next().unwrap();
                    if last.orientation == GenomicOrientation::Forward {
                        last.intervals.extend(next.intervals);
                    } else {
                        last.intervals.splice(0..0, next.intervals);
                    }
                }
                sources.extend(tail);
                sources
            };
            let mut split_bounds = Vec::new();
            if score == best && ctx.mode != AnalysisMode::Dna && sources.len() > 1 {
                for (q, role, h, mate) in [
                    (q1, ReadRole::R1, &a.hits[i], &b.hits[j]),
                    (q2, ReadRole::R2, &b.hits[j], &a.hits[i]),
                ] {
                    if h.sources.len() < 2 || !q.arms.iter().any(Search::has_split_rivals) {
                        continue;
                    }
                    // For an unsplit rival the whole-query bound above
                    // remains in force. A local split pays a different
                    // opening cost, but only on the mate that splits.
                    let open = if join {
                        residual::LOCAL_SPLIT
                    } else {
                        global - discordant
                    };
                    let ceiling = q.perfect() + mate.score - open;
                    let fixed = shared.then(|| fragment::score(ctx, evidence, &mate.sources));
                    split_bounds.resize(sources.len(), [None; 2]);
                    for (s, limit) in sources.iter().zip(&mut split_bounds) {
                        let limit = &mut limit[role.index()];
                        *limit = q.split_bound(ctx, s, role, 0).map(|negative_loss| {
                            let separate = ceiling + negative_loss;
                            let Some(fixed) = fixed else { return separate };
                            let other = if role == ReadRole::R1 { q2 } else { q1 };
                            let common = fragment::split_ceiling(
                                [q.perfect(), other.perfect()],
                                fixed,
                                global,
                                -negative_loss,
                            );
                            // Moving a private wing leaves the other arm
                            // overlapping its mate. A disjoint local split
                            // can compete only if this arm can also move.
                            let private = s.read_ranges(role).next().is_some()
                                && s.intervals
                                    .iter()
                                    .all(|r| r.read_start[1 - role.index()].is_none());
                            if private {
                                common
                            } else {
                                separate.max(common)
                            }
                        });
                        result.unseen = result.unseen.max(*limit);
                    }
                }
            }
            result.hits.push(Hypothesis {
                discovery: left.discovery.union(right.discovery),
                score,
                sources,
                // Keep these per mate even if a split source spans both.
                unseen: Some(scoped),
                split_bounds,
            });
        }
        // A single mate has no second origin or clip opening for its
        // missing partner. Keep its other witnesses if it can win.
        result.blocked = a.blocked || b.blocked;
        let certified = concordant && a.certified && b.certified;
        let singles = geometry::single_limits(
            &job.parts,
            [&a, &b],
            [anchored_a && local, anchored_b && local],
            bounds,
            discarded.as_ref(),
            best,
        );
        for (m, (mut single, q)) in [(a, q1), (b, q2)].into_iter().enumerate() {
            if single.hits[0].score >= best {
                single.bound_split_pieces(q, ctx);
                let mut limits = [result.unseen.max(single.unseen); 2];
                limits[m] = singles[m];
                single.hits[0].unseen = Some(limits);
            } else {
                single.hits.truncate(1);
            }
            result.unseen = result.unseen.max(single.unseen);
            result.hits.append(&mut single.hits);
        }
        result.hits.sort_by(emit::compare);
        if let Some(pair) = repeated {
            result.compete(pair);
        }
        if let Some(mut joint) = consensus {
            joint.compete(result);
            result = joint;
        }
        if let Some(best) = result.hits.first() {
            for run in best.sources.iter().flat_map(|s| &s.intervals) {
                if let [Some(x), Some(y)] = run.read_start {
                    result.reference_length = Some(x as usize + y as usize + 1);
                    break;
                }
            }
        }
        result.certified = certified && result.clear_lead();
        Ok(result)
    }

    fn initial_placement(
        &mut self,
        job: &mut Job<'_>,
        ctx: MapperRunContext<'_>,
        gap: u64,
        events: &mut Events,
    ) -> SearchResult<Choices> {
        if std::mem::take(&mut job.provisional) {
            // The ring verifies the entire DNA diagonal without terminal
            // clipping. Require the winning arm's clean certificate as well
            // as the cross-arm margin. Never promote a rescued, affine or
            // split interpretation, even when it would score better.
            if ctx.mode == AnalysisMode::Dna
                && let [q] = job.parts.as_slice()
                && q.arms
                    .iter()
                    .all(|s| !s.decision.rescue.uncertain && !s.decision.overflow)
                && q.arms.iter().any(|s| {
                    s.decision.certificate.certified
                        && s.decision.winner.is_some()
                        && !s.decision.residual
                })
            {
                let dp = self.corridor.dp_calls();
                let probe = self.place(q, ctx, events)?;
                if probe.certified
                    && self.corridor.dp_calls() == dp
                    && let Some(best) = probe.hits.first()
                    && !(banded_sw::competitive(q.perfect(), best.score)
                        && q.arms.iter().any(|s| s.candidates.len() > 1))
                    && let [source] = best.sources.as_slice()
                    && source.intervals.iter().all(|i| i.op == MATCH)
                    && source
                        .intervals
                        .iter()
                        .map(|i| i.length as usize)
                        .sum::<usize>()
                        == q.raw.len()
                {
                    return Ok(probe);
                }
            }
            // Restore the original Open masks and run the ordinary solver,
            // including any independent reference-supported re-merge.
            *job = Job::new(job.raw, job.interpretation.without_provisional_length());
            self.search(std::slice::from_mut(job), ctx)?;
        }
        self.solve(job, ctx, gap, events, None)
    }

    pub(crate) fn finish<'a>(
        &mut self,
        job: Job<'a>,
        ctx: MapperRunContext<'_>,
        gap: u64,
        events: &mut Events,
    ) -> SearchResult<CapturedFragmentRecord<&'a [u8]>> {
        let dna = ctx.mode == AnalysisMode::Dna;
        let dp = self.corridor.dp_calls();
        let mut job = job;
        let mut result = self.initial_placement(&mut job, ctx, gap, events)?;
        let mut interpretation = job.interpretation;
        if let [q] = job.parts.as_mut_slice()
            && !q.single_role
        {
            let open = interpretation
                .without_direct_overlap()
                .unwrap_or(interpretation);
            result.score_consensus(q, ctx, FragmentEvidenceView::new(job.raw, &open));
        }
        #[cfg(feature = "diagnostics")]
        let mut chosen = &job;
        let mut retry;
        let limited_overlap = if let Some(open) = job.interpretation.without_direct_overlap() {
            let aligned_overlap = dna
                && result.clear_lead()
                && result.hits.first().is_some_and(|best| {
                    best.sources.len() == 1
                        && best.sources[0]
                            .intervals
                            .iter()
                            .filter(|i| i.op != AlignedOp::Deletion)
                            .map(|i| i.length as usize)
                            .sum::<usize>()
                            + residual::MIN_LOCAL_ARM
                            > job.parts[0].raw.len()
                });
            let needs_reopen = !aligned_overlap
                && !result.certified
                && (!result.clear_lead()
                    || result.hits.first().is_none_or(|best| {
                        best.sources.len() != 1
                            || best.sources[0].intervals.iter().any(|i| !i.is_match())
                            || best.sources[0]
                                .intervals
                                .iter()
                                .map(|i| i.length as usize)
                                .sum::<usize>()
                                + residual::MIN_LOCAL_ARM
                                <= job.parts[0].raw.len()
                    }));
            // A retained unknown may be masked by the other observation in
            // a consensus. Compare the separated searches in that case and
            // report skipped overlap alternatives independently of MAPQ.
            let limited_overlap = aligned_overlap && !result.certified;
            let needs_reopen = needs_reopen
                || (limited_overlap
                    && job
                        .raw
                        .reads()
                        .any(|r| r.sequence().iter().any(|b| b.eq_ignore_ascii_case(&b'N'))));
            let merged = result.hits.first().map(|h| i64::from(h.score));
            // A certificate is conditional on the selected insert length.
            // Compare Open before using it to dismiss a longer geometry.
            let shortened = job
                .parts
                .first()
                .is_none_or(|q| job.raw.reads().any(|r| r.sequence().len() > q.raw.len()));
            let can_improve = (shortened || needs_reopen)
                && merged.is_none_or(|score| score < reopen_ceiling(job.raw, &open, dna));
            if (needs_reopen && (dna || can_improve))
                || (shortened && can_improve)
                || job.alternate_insert(open, &result, ctx, gap)
            {
                events.reopen = true;
                #[cfg(feature = "diagnostics")]
                crate::diagnostics::separated_fallback();
                retry = Job::new(job.raw, open);
                self.search(std::slice::from_mut(&mut retry), ctx)?;
                let previous = (job.parts.len() == 1).then_some((&job, &result));
                let separated = self.solve(&mut retry, ctx, gap, events, previous)?;
                if result.compete(separated) {
                    interpretation = open;
                    #[cfg(feature = "diagnostics")]
                    {
                        chosen = &retry;
                    }
                }
            }
            limited_overlap && !events.reopen
        } else {
            false
        };
        if result.blocked
            && let Some(h) = result.hits.first_mut()
        {
            result.unseen = Some(h.score);
            h.unseen = Some([result.unseen; 2]);
            result.certified = false;
            events.exhausted = true;
        }
        events.dp = self.corridor.dp_calls() != dp;
        events.certified = result.certified && !events.dp && !events.reopen;
        if let Some(length) = result.reference_length {
            interpretation = interpretation.with_reference_length(length);
        }
        let evidence = FragmentEvidenceView::new(job.raw, &interpretation);
        #[cfg(feature = "diagnostics")]
        trace(chosen, &result, ctx.reference, evidence.physical_overlap());
        let record = emit::capture(
            ctx.reference,
            evidence,
            &mut result.hits,
            result.unseen,
            MARGIN,
            result.uncertain_tail,
            limited_overlap,
        );
        events.split = record.as_record().sources.len() > 1;
        Ok(record)
    }
}

#[cfg(feature = "diagnostics")]
struct TruthAnchor {
    arm: Arm,
    start: i64,
    contig: u64,
    position: u64,
    query: Range<usize>,
}

#[cfg(feature = "diagnostics")]
impl Query {
    // A truth block nominates a missing diagonal, never a score. Require the
    // same eight contiguous compatible bases as the diagnostic seed contract.
    fn inject(&mut self, truth: &crate::diagnostics::TrueFragment, ctx: MapperRunContext<'_>) {
        let n = self.raw.len();
        for &policy in ctx.mode.comparisons() {
            for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
                if !ctx.mode.allows(policy, orientation) {
                    continue;
                }
                let arm = Arm {
                    orientation,
                    chemistry: crate::mapper::record::chemistry_comparison(policy),
                };
                let mut previous = None;
                let mut run = 0;
                for i in 0..n {
                    let reverse = orientation == GenomicOrientation::Reverse;
                    let j = if reverse { n - 1 - i } else { i };
                    let [r1, r2] = self.raw[j];
                    let physical = r1
                        .map(|x| x as usize)
                        .or_else(|| truth.length.checked_sub(r2? as usize + 1));
                    let here = physical.and_then(|x| truth.locate(x, orientation, policy));
                    let Some((id, pos)) = here else {
                        run = 0;
                        continue;
                    };
                    let base = if reverse {
                        crate::output::complement_base(self.bases[j])
                    } else {
                        self.bases[j]
                    };
                    let digit = arm.space().digit(base);
                    if digit.is_none()
                        || ctx
                            .reference
                            .base_by_internal_id(id, pos)
                            .ok()
                            .and_then(|b| arm.space().digit(b))
                            != digit
                    {
                        run = 0;
                        continue;
                    }
                    if previous != Some((id, pos)) {
                        run = 0;
                    }
                    previous = Some((id, pos + 1));
                    run += 1;
                    if run != 8 {
                        continue;
                    }
                    let start =
                        (ctx.reference.contigs()[id as usize].base_offset + pos) as i64 - i as i64;
                    if self
                        .injected
                        .iter()
                        .any(|a| a.arm == arm && a.start == start)
                    {
                        continue;
                    }
                    if n <= MAX_BASES {
                        let query = self.prepare(arm);
                        let search = self.arms.iter_mut().find(|s| s.arm == arm).unwrap();
                        if search.candidates.iter().any(|c| c.projected_start == start) {
                            continue;
                        }
                        let (state, score) = match query.verify(ctx.reference, start, u32::MAX) {
                            Outcome::Complete(ev) => (State::Scored, -(ev.cost as i32)),
                            _ => (State::OutsideContig, 0),
                        };
                        search.candidates.push(Candidate {
                            projected_start: start,
                            arm,
                            state,
                            score,
                            trim: 0,
                        });
                        // The new diagonal was outside the original residual check.
                        search.decision.certificate.certified = false;
                        search.decision.residual = true;
                    }
                    self.injected.push(TruthAnchor {
                        arm,
                        start,
                        contig: id,
                        position: pos - 7,
                        query: i - 7..i + 1,
                    });
                }
            }
        }
    }
}

#[cfg(feature = "diagnostics")]
fn trace(job: &Job<'_>, result: &Choices, reference: &CanonicalReference, overlap: Option<usize>) {
    use crate::diagnostics::{
        self as diag, AnchorOrigin, AnchorTrace, ComponentTrace, PlacementTrace, SpanTrace,
        WitnessReadTrace, WitnessTrace,
    };
    let mut anchors = vec![];
    for part in &job.parts {
        for search in &part.arms {
            diag::words(search.decision.words, search.decision.overflow);
            for c in &search.candidates {
                if part
                    .injected
                    .iter()
                    .any(|a| a.arm == search.arm && a.start == c.projected_start)
                {
                    continue;
                }
                let start = c.projected_start.max(0) as u64;
                let id = reference
                    .contigs()
                    .partition_point(|c| c.base_offset <= start)
                    - 1;
                let contig = &reference.contigs()[id];
                let from = start - contig.base_offset;
                let to = (from + part.raw.len() as u64).min(contig.base_length);
                anchors.push(AnchorTrace {
                    origin: AnchorOrigin::Primary,
                    contig: diag::contig_name(id as u64),
                    support_reference_start: from,
                    support_reference_end: to,
                    physical_start: 0,
                    physical_end: part.raw.len(),
                    mate: if part.raw[0][0].is_some() { 1 } else { 2 },
                    orientation: diag::strand(c.arm.orientation),
                    comparison: diag::chemistry_name(c.arm.chemistry),
                    subsampled: search.decision.rescue.uncertain,
                });
            }
        }
    }
    for part in &job.parts {
        for a in &part.injected {
            anchors.push(AnchorTrace {
                origin: AnchorOrigin::Injected,
                contig: diag::contig_name(a.contig),
                support_reference_start: a.position,
                support_reference_end: a.position + a.query.len() as u64,
                physical_start: a.query.start,
                physical_end: a.query.end,
                mate: if part.raw[0][0].is_some() { 1 } else { 2 },
                orientation: diag::strand(a.arm.orientation),
                comparison: diag::chemistry_name(a.arm.chemistry),
                subsampled: false,
            });
        }
    }
    let count = anchors.len();
    diag::anchors(anchors);
    let relation = if let Some(n) = overlap {
        format!("overlap:{n}")
    } else if job.raw.reads().len() == 1 {
        "single_end".into()
    } else {
        "separated".into()
    };
    diag::searched([count, if overlap.is_some() { count } else { 0 }, 1]);
    // capture consumes the winner's sources. Apply its stable tie order
    // and identity test here while every source is still available.
    let winner = result.hits.iter().min_by(|a, b| emit::compare(a, b));
    diag::placement(|| PlacementTrace {
        selected_relation: Some(relation.clone()),
        witnesses: winner
            .into_iter()
            .chain(
                result
                    .hits
                    .iter()
                    .filter(|h| winner.is_some_and(|best| !emit::same_identity(best, h))),
            )
            .map(|h| WitnessTrace {
                score: emit::fixed_score(h.score, MARGIN),
                relation: relation.clone(),
                components: h
                    .sources
                    .iter()
                    .map(|s| {
                        let reads = ReadRole::ALL.map(|role| {
                            let start = s.read_ranges(role).map(|(_, r)| r.start).min()? as usize;
                            let end = s.read_ranges(role).map(|(_, r)| r.end).max()? as usize;
                            Some(WitnessReadTrace {
                                start,
                                end,
                                component_offset: 0,
                            })
                        });
                        let length = s
                            .intervals
                            .iter()
                            .filter(|i| i.op != AlignedOp::Deletion)
                            .map(|i| i.length as usize)
                            .sum();
                        SpanTrace::new(s, length, [super::banded_sw::W; 2], reads)
                    })
                    .collect(),
            })
            .collect(),
        ..Default::default()
    });
    if let Some(best) = winner {
        diag::components(
            best.sources
                .iter()
                .enumerate()
                .map(|(i, s)| {
                    let limited = best
                        .bounds(i, s, result.unseen)
                        .into_iter()
                        .flatten()
                        .any(|u| best.score - u < MARGIN);
                    let periodic = emit::periodic_competitor(s, reference, |role| {
                        job.raw.read(role).map(|r| r.sequence())
                    });
                    let mut reasons = vec![];
                    let sampled = job
                        .parts
                        .iter()
                        .flat_map(|q| &q.arms)
                        .any(|a| a.arm == source_arm(s) && a.decision.rescue.uncertain);
                    if limited || sampled {
                        reasons.push("word_occurrences_unexamined");
                        if (sampled || result.unseen == Some(best.score))
                            && result.hits.iter().skip(1).any(|h| h.score == best.score)
                        {
                            reasons.push("equally_good_word_hits_dropped");
                        }
                    }
                    ComponentTrace {
                        unresolved_competitor: limited || periodic,
                        periodic_competitor: periodic,
                        unmarked_anchor_support: job.parts.iter().flat_map(|q| &q.arms).any(|a| {
                            a.arm.orientation == s.orientation
                                && !a.decision.rescue.uncertain
                                && !a.candidates.is_empty()
                        }),
                        marked_anchor_reasons: reasons,
                    }
                })
                .collect(),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
    use crate::input::{FastqInput, InputReader};
    use crate::search::{SearchIndex, SearchSpace};

    #[test]
    fn dna_tiles_use_the_same_four_run_allowance_as_short_reads() {
        let limits = search_config(AnalysisMode::Dna);
        assert_eq!(limits.repeat_cap * 4, limits.candidate_cap);
        assert_eq!(
            search_config(AnalysisMode::MethPbat).repeat_cap,
            config().repeat_cap
        );
    }

    #[test]
    fn shrinking_budget_keeps_affordable_whole_runs() {
        let mut arm = RepeatPlan {
            arm: 0,

            selected: 1,
            cost: 2275,
        };
        let runs = [(2, 4000..4172), (1, 3000..3180), (0, 0..2275)];
        arm.fit(&runs, 1931);
        assert_eq!((arm.cost, arm.selected), (352, 0b110));
        arm.fit(&runs, 175);
        assert_eq!((arm.cost, arm.selected), (172, 0b100));
    }

    #[test]
    fn missing_dna_incumbent_can_recover_a_perfect_repeat_without_residual() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("idx");
        let fasta = dir.path().join("genome.fa");
        let bases = &TEMPLATE[..75];
        let mut mutated = bases.to_vec();
        mutated[74] = crate::output::complement_base(mutated[74]);
        std::fs::write(
            &fasta,
            [
                b">perfect\n".as_slice(),
                bases,
                b"\n>near\n",
                &mutated,
                b"\n",
            ]
            .concat(),
        )
        .unwrap();
        crate::reference::prepare_reference(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let indexes = [SearchIndex::open(&root, SearchSpace::Dna, &reference).unwrap()];
        let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
        let ctx = MapperRunContext {
            reference: &reference,
            index: &indexes,
            mode: AnalysisMode::Dna,
            interpreter,
        };
        let batch = pair(TEMPLATE, 75, &[]);
        let raw = batch.fragment(0).unwrap();
        let mut job = Job::new(raw, interpreter.interpret(raw));
        Pipeline::default()
            .search(std::slice::from_mut(&mut job), ctx)
            .unwrap();
        let q = &mut job.parts[0];
        q.arms
            .retain(|s| s.arm.orientation == GenomicOrientation::Forward);
        let s = &mut q.arms[0];
        let mut keys = super::super::keys::Keys::default();
        keys.prepare(s.arm, &q.bases, &q.phred);
        s.keys = vec![keys.items()[0]];
        s.keys[0].status = Status::CappedRepeat;
        s.defer_fixture(ctx);
        s.decision.capped = true;
        s.decision.certificate.certified = false;
        s.decision.exhausted_cost = 0;
        s.decision.winner = None;
        s.decision.residual = false;
        s.candidates.clear();
        let plan = q.continuation(ctx);
        assert_eq!(plan.cost, 2);
        assert!(q.extend(ctx, plan, &mut continuation_budget()).unwrap());
        let s = &q.arms[0];
        assert_eq!(
            s.candidates.iter().map(|c| c.score).collect::<Vec<_>>(),
            [0, -8]
        );
        assert!(!s.decision.residual);

        // Simulate a stricter previous cutoff. The first pass can store
        // only one competitor. Do not credit or rescan the other posting.
        let query = q.prepare(s.arm);
        let s = &mut q.arms[0];
        s.keys[0].status = Status::CappedRepeat;
        s.defer_fixture(ctx);
        s.decision.capped = true;
        s.candidates.truncate(1);
        s.candidates[0].state = State::Pruned;
        let mut plan = RepeatPlan {
            arm: 0,
            selected: 1,
            cost: 2,
        };
        for remaining in [1, 0] {
            let mut quota = 1;
            assert_eq!(
                s.consume(ctx, &q.bases, &query, &plan, 100, &mut quota)
                    .unwrap(),
                1
            );
            assert_eq!(quota, 0);
            assert_eq!(s.decision.capped, remaining != 0);
            assert_eq!(s.runs.iter().map(|r| r.1.len()).sum::<usize>(), remaining);
            assert_eq!(s.candidates.len(), 2 - remaining);
            assert!(s.candidates.iter().all(|c| c.state == State::Scored));
            plan.cost -= 1;
        }
        assert_eq!(s.keys[0].status, Status::ExaminedComplete);
    }

    #[test]
    fn disjoint_plan_matches_exhaustive_subsets() {
        use Status::*;
        let mut keys = [
            Key::interval(0, 18, CappedRepeat),
            Key::interval(4, 22, CappedRepeat),
            Key::interval(18, 36, CappedRepeat),
            Key::interval(25, 44, CappedRepeat),
            Key::interval(36, 54, CappedRepeat),
            Key::interval(44, 62, CappedRepeat),
        ];
        let mut penalties = [15; 62];
        penalties[1] = 6;
        penalties[24] = 3;
        penalties[54] = 5;
        for key in &mut keys {
            let cost = *penalties[key.start()..key.dependency_end()]
                .iter()
                .min()
                .unwrap();
            key.min_quality = (cost.min(8) - 2) * 5;
        }
        for free in [false, true] {
            let mut costs = [12, 3, 4, 15, 2, 8];
            if free {
                keys[1].status = BrokenZeroHits;
                keys[3].status = ExaminedComplete;
                costs[1] = 0;
                costs[3] = 0;
            }
            for target in 1..=MAX_TARGET {
                let mut best = usize::MAX;
                for subset in 0..1 << keys.len() {
                    let (mut end, mut weight, mut cost) = (0, 0, 0);
                    for (i, k) in keys.iter().enumerate() {
                        if subset & (1 << i) == 0 {
                            continue;
                        }
                        if k.start() < end {
                            weight = 0;
                            break;
                        }
                        end = k.dependency_end();
                        weight +=
                            usize::from(*penalties[k.start()..end].iter().min().unwrap()).min(8);
                        cost += costs[i];
                    }
                    if weight >= target {
                        best = best.min(cost);
                    }
                }
                let (cost, selected) = disjoint_runs(&keys, &costs, target, false);
                assert_eq!(cost, best);
                if cost == usize::MAX {
                    assert_eq!(selected, 0);
                    continue;
                }
                let mut completed = keys;
                let mut paid = 0;
                for (i, k) in completed.iter_mut().enumerate() {
                    if selected & (1 << i) != 0 {
                        assert_eq!(k.status, CappedRepeat);
                        k.status = ExaminedComplete;
                        paid += costs[i];
                    }
                }
                assert_eq!(cost, paid);
                assert!(
                    super::super::certificate::disruption_cost(&completed, 0..62, &penalties)
                        >= target as i32
                );
            }
        }
    }

    #[test]
    fn cheaper_mate_anchors_both_converted_states_without_probing_the_partner() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("idx");
        let fasta = dir.path().join("genome.fa");
        let mut genome = [b">target\n".as_slice(), TEMPLATE, b"\n"].concat();
        let arm = Arm {
            chemistry: ChemistryComparison::C2T,
            orientation: GenomicOrientation::Forward,
        };
        let mut runs = Vec::new();
        for (m, start) in [0, 85].into_iter().enumerate() {
            let bases = &TEMPLATE[start..start + 75];
            let mut keys = super::super::keys::Keys::default();
            keys.prepare(arm, bases, &[40; 75]);
            let mut k = keys.items()[0];
            k.status = Status::CappedRepeat;
            runs.push(k);
            // Each repeated key is on a contig too short to fit the read.
            for i in 0..[110, 70][m] {
                genome.extend(format!(">copy{m}_{i}\n").bytes());
                genome.extend(&bases[k.start()..k.dependency_end()]);
                genome.push(b'\n');
            }
        }
        std::fs::write(&fasta, genome).unwrap();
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
        for converted in [false, true] {
            let mut template = TEMPLATE.to_vec();
            if converted {
                for b in &mut template {
                    if *b == b'C' {
                        *b = b'T';
                    }
                }
            }
            let batch = pair(&template, 75, &[]);
            let raw = batch.fragment(0).unwrap();
            let mut job = Job::new(raw, interpreter.interpret_meth(raw));
            let mut pipeline = Pipeline::default();
            pipeline
                .search(std::slice::from_mut(&mut job), ctx)
                .unwrap();
            assert_eq!(job.parts.len(), 2);
            let mut choices = [Choices::default(), Choices::default()];
            let mut events = Events::default();
            for (i, q) in job.parts.iter_mut().enumerate() {
                q.arms.retain(|s| s.arm == arm);
                let s = &mut q.arms[0];
                s.keys = vec![runs[i]];
                s.defer_fixture(ctx);
                s.decision.capped = true;
                s.decision.certificate.certified = false;
                s.decision.exhausted_cost = 8;
                s.decision.repeat_count = [111, 71][i];
                s.candidates = vec![Candidate {
                    projected_start: [0, 85][i],
                    arm,
                    score: 0,
                    state: State::Scored,
                    trim: 0,
                }];
                choices[i] = pipeline.place(q, ctx, &mut events).unwrap();
                assert!(!choices[i].clear_lead());
                assert_eq!(q.continuation(ctx).cost, [111, 71][i]);
            }
            let original: Vec<_> = job.parts.iter().map(|q| q.raw.clone()).collect();
            let mut budget = continuation_budget();
            for _ in 0..2 {
                pipeline
                    .continue_pair(&mut job.parts, &mut choices, ctx, &mut events, &mut budget)
                    .unwrap();
                assert!(job.parts[0].arms[0].decision.capped);
                assert!(!job.parts[1].arms[0].decision.capped);
                assert!(choices[1].clear_lead());
                assert_eq!(budget, continuation_budget() - 71);
                assert!(job
                    .parts
                    .iter()
                    .zip(&original)
                    .all(|(q, raw)| &q.raw == raw));
            }
        }
    }

    #[test]
    fn nondirectional_repeats_do_not_compete_across_arms_or_mates() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("idx");
        let fasta = dir.path().join("genome.fa");
        // Each key fits on its own, but two such runs exceed one allowance.
        let copies = arm_budget() / 2 + 1;
        let genome = [b">target\n".as_slice(), &TEMPLATE.repeat(copies), b"\n"].concat();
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
        let batch = pair(TEMPLATE, 75, &[]);
        let raw = batch.fragment(0).unwrap();
        let mut pipeline = Pipeline::default();
        let mut expected = None;
        // Give either mate a perfect opposite-chemistry incumbent and a
        // repeat. Neither may change the other chemistry's high-loss plan.
        for rival in [None, Some(0), Some(1)] {
            let mut job = Job::new(raw, interpreter.interpret_meth(raw));
            pipeline
                .search(std::slice::from_mut(&mut job), ctx)
                .unwrap();
            assert_eq!(job.parts.len(), 2);
            for (m, q) in job.parts.iter_mut().enumerate() {
                q.arms
                    .retain(|s| s.arm.orientation == GenomicOrientation::Forward);
                for s in &mut q.arms {
                    let opposite = s.arm.chemistry == ChemistryComparison::G2A;
                    s.candidates.clear();
                    s.decision.capped = !opposite || rival == Some(m);
                    if !s.decision.capped {
                        continue;
                    }
                    let mut keys = super::super::keys::Keys::default();
                    keys.prepare(s.arm, &q.bases, &q.phred);
                    s.keys = vec![keys.items()[0]];
                    s.keys[0].status = Status::CappedRepeat;
                    s.defer_fixture(ctx);
                    s.decision.overflow = false;
                    s.decision.certificate.certified = false;
                    s.decision.exhausted_cost = if opposite { 8 } else { MAX_TARGET as i32 };
                    s.candidates.push(Candidate {
                        projected_start: [0, 85][m],
                        arm: s.arm,
                        score: if opposite { 0 } else { -40 },
                        state: State::Scored,
                        trim: 0,
                    });
                }
            }
            pipeline
                .solve(&mut job, ctx, 500, &mut Events::default(), None)
                .unwrap();
            let mut actual = Vec::new();
            for (m, q) in job.parts.iter().enumerate() {
                for s in &q.arms {
                    assert!(!s.decision.capped);
                    if s.arm.chemistry == ChemistryComparison::C2T {
                        assert_eq!(s.loss(), Some(40));
                        assert!(s.candidates.len() >= copies);
                        actual.push(s.candidates.clone());
                    } else if rival == Some(m) {
                        assert!(s.candidates.len() >= copies);
                    }
                }
            }
            assert_eq!(actual.len(), 2);
            assert_eq!(expected.get_or_insert_with(|| actual.clone()), &actual);
        }
    }

    #[test]
    fn continued_mate_can_establish_a_previously_uncertain_overlap() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("idx");
        let fasta = dir.path().join("genome.fa");
        std::fs::write(&fasta, [b">target\n".as_slice(), TEMPLATE, b"\n"].concat()).unwrap();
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
        let batch = pair(TEMPLATE, 85, &[]);
        let raw = batch.fragment(0).unwrap();
        let initial = interpreter.interpret_meth(raw);
        let mut job = Job::new(raw, initial.without_direct_overlap().unwrap_or(initial));
        let mut pipeline = Pipeline::default();
        pipeline
            .search(std::slice::from_mut(&mut job), ctx)
            .unwrap();
        let q = &mut job.parts[1];
        let search = q
            .arms
            .iter_mut()
            .find(|s| s.arm.orientation == GenomicOrientation::Forward)
            .unwrap();
        // Defer a real run to simulate a mate held at the single-edit clamp.
        let mut keys = super::super::keys::Keys::default();
        keys.prepare(search.arm, &q.bases, &q.phred);
        let mut key = keys.items()[0];
        key.status = Status::CappedRepeat;
        search.keys = vec![key];
        search.defer_fixture(ctx);
        search.decision.capped = true;
        search.decision.certificate.certified = false;
        search.decision.exhausted_cost = 8;
        search.decision.repeat_count = 1;
        let mut events = Events::default();
        assert!(!pipeline.place(q, ctx, &mut events).unwrap().clear_lead());
        assert!(pipeline
            .place(&job.parts[0], ctx, &mut events)
            .unwrap()
            .clear_lead());
        let result = pipeline
            .solve(&mut job, ctx, 500, &mut events, None)
            .unwrap();
        assert_eq!(result.reference_length, Some(TEMPLATE.len()));
        assert_eq!(result.hits[0].score, 2 * 2 * 85);
    }

    #[test]
    fn retained_pairs_and_mate_limits_match_full_ranking() {
        for (rows, cols) in [(1, 11), (13, 1), (3, 4), (16, 16)] {
            let mut pairs = Vec::new();
            for i in 0..rows {
                for j in 0..cols {
                    pairs.push((Reverse(((i + 3 * j) % 5) as i32 - 3), i, j, i == j));
                }
            }
            let mut sorted = pairs.clone();
            sorted.sort_unstable();
            for keep in [1, 3, 8, 32, pairs.len() - 1, pairs.len(), pairs.len() + 1] {
                let mut actual = pairs.clone();
                let tail = retain_pairs(&mut actual, keep);
                assert_eq!(actual, sorted[..keep.min(sorted.len())]);
                assert_eq!(
                    tail.as_ref().map(|d| d.best),
                    sorted.get(keep).map(|p| p.0 .0)
                );
                for &(_, i, j, _) in &actual {
                    let mut expected = [None; 2];
                    for &(Reverse(score), x, y, _) in sorted.iter().skip(keep) {
                        if x != i {
                            expected[0] = expected[0].max(Some(score));
                        }
                        if y != j {
                            expected[1] = expected[1].max(Some(score));
                        }
                    }
                    assert_eq!(
                        tail.as_ref().map_or([None; 2], |t| t.excluding(i, j)),
                        expected
                    );
                }
            }
        }
    }

    fn pair(template: &[u8], length: usize, errors: &[usize]) -> crate::input::InputBatch {
        let dir = tempfile::tempdir().unwrap();
        let paths = ["r1", "r2"].map(|name| dir.path().join(name));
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
        for (i, (bases, q)) in [
            (&template[..length], vec![b'I'; length]),
            (&mate[..], quality),
        ]
        .into_iter()
        .enumerate()
        {
            std::fs::write(&paths[i], [b"@x\n", bases, b"\n+\n", &q, b"\n"].concat()).unwrap();
        }
        InputReader::new(vec![FastqInput::paired(&paths[0], &paths[1])], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap()
    }

    pub(super) const TEMPLATE: &[u8] = b"CGTTGAGCGACCATAAGATCCCACGAGTTAAAGTAATCGTCGGACTTTCGTGTGTGTCTACCTTGTACAGAAACTAAAGGCCAGGTATAGTTCAGCTAGGTAAGGGCTTAGCGATTCGCGGCTACATGTAGAAGTCACTACCGATCATATAGTTTGCAGA";

    #[test]
    fn keyless_orientation_withholds_only_imperfect_winners() {
        let query = &TEMPLATE[38..71];
        let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
        for perfect in [false, true] {
            let mut target = query.to_vec();
            if !perfect {
                target[2] = b'A';
            }
            let dir = tempfile::tempdir().unwrap();
            let root = dir.path().join("idx");
            let fasta = dir.path().join("ref.fa");
            std::fs::write(&fasta, [b">x\n".as_slice(), &target, b"\n"].concat()).unwrap();
            crate::reference::prepare_reference(&fasta, &root).unwrap();
            let reference = CanonicalReference::open(&root).unwrap();
            let indexes = [SearchSpace::C2t, SearchSpace::G2a]
                .map(|space| SearchIndex::open(&root, space, &reference).unwrap());
            let ctx = MapperRunContext {
                reference: &reference,
                index: &indexes,
                mode: AnalysisMode::MethDirectional,
                interpreter,
            };
            let batch = pair(query, query.len(), &[]);
            let raw = batch.fragment(0).unwrap();
            let mut job = Job::new(raw, interpreter.interpret_meth(raw));
            let mut pipeline = Pipeline::default();
            pipeline
                .search(std::slice::from_mut(&mut job), ctx)
                .unwrap();
            let q = &job.parts[0];
            assert!(!q.arms[0].decision.keyless);
            assert!(q.arms[1].decision.keyless);
            let result = pipeline.place(q, ctx, &mut Events::default()).unwrap();
            assert_eq!(result.hits[0].score == q.perfect(), perfect);
            assert_eq!(result.unseen, (!perfect).then_some(q.perfect()));
            let record = pipeline
                .finish(job, ctx, 500, &mut Events::default())
                .unwrap();
            let record = record.as_record();
            assert_eq!(record.mapq >= 20, perfect);
            assert_eq!(record.sources[0].mapq >= 20, perfect);
            assert_eq!(record.sources[0].acceptance.is_some(), perfect);

            let mut both = Job::new(raw, interpreter.interpret_meth(raw));
            let ctx = MapperRunContext {
                mode: AnalysisMode::Meth,
                ..ctx
            };
            pipeline
                .search(std::slice::from_mut(&mut both), ctx)
                .unwrap();
            let q = &both.parts[0];
            assert!(q.arms.iter().any(|s| s.decision.keyless));
            assert!(!q.keyless_orientation());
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
            let prepared = job.parts[0].prepare(
                job.parts[0]
                    .arms
                    .iter()
                    .find(|a| a.arm.orientation == GenomicOrientation::Forward)
                    .unwrap()
                    .arm,
            );
            assert!(
                matches!(prepared.verify(&reference,0,u32::MAX),Outcome::Complete(ev) if ev.cost == 16)
            );
            let scores: Vec<_> = job.parts[0]
                .arms
                .iter()
                .flat_map(|a| &a.candidates)
                .filter(|c| c.state == State::Scored)
                .map(|c| 320 + c.score)
                .collect();
            assert!(scores.contains(&312), "{mode:?} {scores:?}");
            let mut events = Events::default();
            let choices = pipeline
                .solve(&mut job, ctx, 500, &mut events, None)
                .unwrap();
            assert!(!choices.certified);
            for id in [0, 1] {
                assert!(choices
                    .hits
                    .iter()
                    .any(|h| h.score == 312 && h.sources[0].contig_id == id));
            }
            let record = pipeline.finish(job, ctx, 500, &mut events).unwrap();
            assert!(record.as_record().equal_best_distinct_identity);
            assert_eq!(record.as_record().mapq, 0);
            if mode == AnalysisMode::Dna {
                let paired = pair(&query, 115, &[48, 57, 65]);
                let raw = paired.fragment(0).unwrap();
                let mut job = Job::new(raw, interpreter.interpret(raw));
                assert!(job.provisional);
                assert_eq!(job.parts[0].bases, query);
                pipeline
                    .search(std::slice::from_mut(&mut job), ctx)
                    .unwrap();
                let result = pipeline
                    .initial_placement(&mut job, ctx, 500, &mut events)
                    .unwrap();
                assert_eq!(job.parts.len(), 2);
                assert!(!result.certified);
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
            assert_eq!(job.parts[0].bases, repeat);
            let mut pipeline = Pipeline::default();
            pipeline
                .search(std::slice::from_mut(&mut job), ctx)
                .unwrap();
            let mut events = Events::default();
            let short = pipeline
                .solve(&mut job, ctx, 500, &mut events, None)
                .unwrap();
            assert_eq!(short.hits[0].score, 160);
            // A unique exact representative does not resolve the
            // disagreement between the two observations.
            assert!(short.clear_lead());
            assert_eq!(short.hits[0].sources[0].contig_id, 0);
            let record = pipeline.finish(job, ctx, 500, &mut events).unwrap();
            assert!(events.reopen);
            let record = record.as_record();
            assert_eq!(record.physical.fragment_length, None);
            assert_eq!(record.sources[0].contig_id, 1);
            assert_eq!(record.sources[0].reference_range(), 0..long.len() as u64);
        }
    }

    #[test]
    fn completing_whole_diagonals_preserves_pruned_split_rivals() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("idx");
        let fasta = dir.path().join("genome.fa");
        let mut genome = [b">left\n".as_slice(), &TEMPLATE[..100], b"\n"].concat();
        for i in 0..70 {
            genome.extend(format!(">copy{i}\n").bytes());
            genome.extend([b'N'; 100]);
            genome.extend(&TEMPLATE[100..]);
            genome.push(b'\n');
        }
        std::fs::write(&fasta, genome).unwrap();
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
        let batch = pair(&[TEMPLATE, &[b'N'; 160]].concat(), 160, &[]);
        let raw = batch.fragment(0).unwrap();
        let mut job = Job::new(raw, interpreter.interpret_meth(raw));
        Pipeline::default()
            .search(std::slice::from_mut(&mut job), ctx)
            .unwrap();
        let q = &mut job.parts[0];
        let mut arms = std::mem::take(&mut q.arms);
        let search = arms
            .iter_mut()
            .find(|s| s.arm.orientation == GenomicOrientation::Forward)
            .unwrap();
        // Isolate two keys nominating the same set of rival diagonals.
        let mut keys = super::super::keys::Keys::default();
        keys.prepare(search.arm, &q.bases, &q.phred);
        search.keys = keys
            .items()
            .iter()
            .copied()
            .filter(|k| k.start() >= 100)
            .take(2)
            .collect();
        assert_eq!(search.keys.len(), 2);
        for key in &mut search.keys {
            key.status = Status::CappedRepeat;
        }
        search.split_pruned = 0;
        search.defer_fixture(ctx);
        search.decision.capped = true;
        search.candidates.clear();
        search.decision.exhausted_cost = MAX_TARGET as i32;
        search.decision.certificate.certified = false;
        search.decision.overflow = false;
        let capacity = search.candidates.capacity();
        q.arms = arms;
        let plan = q.continuation(ctx);
        assert!(q.extend(ctx, plan, &mut continuation_budget()).unwrap());
        let search = q
            .arms
            .iter()
            .find(|s| s.arm.orientation == GenomicOrientation::Forward)
            .unwrap();
        assert_eq!(search.candidates.capacity(), capacity);
        assert!(search.candidates.is_empty());
        assert!(!search.decision.capped);
        assert_eq!(search.split_pruned, 3);
        assert!(search
            .keys
            .iter()
            .all(|k| k.status == Status::ExaminedComplete));
        let left = q.source(&reference, search.arm, 0, 0..100, &[]).unwrap();
        let right = q
            .source(&reference, search.arm, 200, 100..160, &[])
            .unwrap();
        let ceiling = q.perfect() - residual::global_split(ctx.mode, reference.base_count());
        let mut result = Choices::default();
        result.offer(ceiling, vec![left, right]);
        result.bound_split_pieces(q, ctx);
        assert_eq!(result.hits[0].split_bounds[1][0], Some(ceiling));
        assert!(!result.clear_lead());
    }

    #[test]
    fn orphaned_split_keeps_the_capped_short_arm_bound() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("idx");
        let fasta = dir.path().join("genome.fa");
        let mut genome = [
            b">left\n".as_slice(),
            &TEMPLATE[..100],
            b"\n>right\n",
            &TEMPLATE[88..],
            b"\n",
        ]
        .concat();
        for i in 0..1000 {
            genome.extend(format!(">copy{i}\n").bytes());
            genome.extend(&TEMPLATE[100..]);
            genome.push(b'\n');
        }
        std::fs::write(&fasta, genome).unwrap();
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
        let template = [TEMPLATE, &[b'N'; 160]].concat();
        let batch = pair(&template, 160, &[]);
        let raw = batch.fragment(0).unwrap();
        let mut job = Job::new(raw, interpreter.interpret_meth(raw));
        let mut pipeline = Pipeline::default();
        pipeline
            .search(std::slice::from_mut(&mut job), ctx)
            .unwrap();
        assert_eq!(job.parts.len(), 2);
        let result = pipeline
            .solve(&mut job, ctx, 500, &mut Events::default(), None)
            .unwrap();
        let hit = &result.hits[0];
        assert_eq!(hit.sources.len(), 2);
        assert_eq!(hit.split_bounds.len(), 2);
        // The ambiguous junction can move with the short arm. A key
        // crossing that junction cannot charge a mismatch to the rival.
        assert!(hit.split_bounds[1][0].is_some_and(|s| s >= hit.score));
    }

    #[test]
    fn provisional_dna_accepts_clean_diagonals_and_restores_open_on_failure() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("idx");
        let fasta = dir.path().join("ref.fa");
        std::fs::write(&fasta, [b">x\n".as_slice(), TEMPLATE, b"\n"].concat()).unwrap();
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
        let mut pipeline = Pipeline::default();
        for clean in [true, false] {
            let mut template = TEMPLATE.to_vec();
            if !clean {
                // Both observations agree but the reference contradicts them.
                for b in &mut template[70..80] {
                    *b = crate::output::complement_base(*b);
                }
            }
            let batch = pair(&template, 115, &[48, 57, 65]);
            let raw = batch.fragment(0).unwrap();
            let mut job = Job::new(raw, interpreter.interpret(raw));
            assert!(job.provisional);
            let open = job.interpretation.without_provisional_length();
            assert_eq!(job.parts.len(), 1);
            pipeline
                .search(std::slice::from_mut(&mut job), ctx)
                .unwrap();
            let mut events = Events::default();
            let result = pipeline
                .initial_placement(&mut job, ctx, 500, &mut events)
                .unwrap();
            if clean {
                assert!(result.certified);
                assert_eq!(job.parts.len(), 1);
                assert_eq!(result.hits[0].score, 2 * TEMPLATE.len() as i32);
                assert_eq!(pipeline.corridor.dp_calls(), 0);
            } else {
                assert_eq!(job.parts.len(), 2);
                let mut plain = Job::new(raw, open);
                pipeline
                    .search(std::slice::from_mut(&mut plain), ctx)
                    .unwrap();
                let expected = pipeline
                    .solve(&mut plain, ctx, 500, &mut Events::default(), None)
                    .unwrap();
                assert_eq!(result.reference_length, expected.reference_length);
                assert_eq!(result.hits.len(), expected.hits.len());
                for (a, b) in result.hits.iter().zip(&expected.hits) {
                    assert_eq!((a.score, &a.sources), (b.score, &b.sources));
                }
            }
        }
    }

    #[test]
    fn reopen_counts_only_open_mask_observations() {
        use crate::fragment::End3p;
        let mut template = TEMPLATE.to_vec();
        template[30] = b'N'; // R1 only
        template[69] = b'R'; // both mates
        let batch = pair(&template, 115, &[]);
        let raw = batch.fragment(0).unwrap();
        for (end, count) in [
            (End3p::Read, 230 - 9 - 11 - 3),
            (End3p::Fragment, 230 - 9 - 3),
        ] {
            let interpreter = FragmentInterpreter::new([MateAdapter::None; 2])
                .with_primer_lengths([4, 5])
                .with_trim_lengths_3p([5, 6], end);
            let open = interpreter
                .interpret_meth(raw)
                .without_direct_overlap()
                .unwrap();
            assert_eq!(reopen_ceiling(raw, &open, false), 2 * count);
        }
    }

    #[test]
    fn unchanged_remerge_cannot_beat_the_original_bisulfite_consensus() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("idx");
        let fasta = dir.path().join("ref.fa");
        std::fs::write(&fasta, [b">x\n".as_slice(), TEMPLATE, b"\n"].concat()).unwrap();
        crate::reference::prepare_reference(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let indexes = [SearchSpace::C2t, SearchSpace::G2a]
            .map(|space| SearchIndex::open(&root, space, &reference).unwrap());
        let interpreter =
            FragmentInterpreter::new([MateAdapter::None; 2]).with_primer_lengths([4, 5]);
        let ctx = MapperRunContext {
            reference: &reference,
            index: &indexes,
            mode: AnalysisMode::MethDirectional,
            interpreter,
        };
        let mut pipeline = Pipeline::default();
        let mut template = TEMPLATE.to_vec();
        template[69] = crate::output::complement_base(template[69]);
        let batch = pair(&template, 115, &[]);
        let raw = batch.fragment(0).unwrap();
        let mut job = Job::new(raw, interpreter.interpret_meth(raw));
        let mut open = Job::new(raw, job.interpretation.without_direct_overlap().unwrap());
        let mut events = Events::default();
        pipeline
            .search(std::slice::from_mut(&mut job), ctx)
            .unwrap();
        pipeline
            .search(std::slice::from_mut(&mut open), ctx)
            .unwrap();
        let mut prior = pipeline
            .solve(&mut job, ctx, 500, &mut events, None)
            .unwrap();
        prior.score_consensus(
            &job.parts[0],
            ctx,
            FragmentEvidenceView::new(raw, &open.interpretation),
        );
        let remapped = pipeline
            .solve(&mut open, ctx, 500, &mut events, None)
            .unwrap();
        assert_eq!(remapped.reference_length, Some(TEMPLATE.len()));
        assert_eq!(prior.hits[0].score, remapped.hits[0].score);
        assert_eq!(prior.hits[0].sources, remapped.hits[0].sources);
        assert!(i64::from(prior.hits[0].score) < reopen_ceiling(raw, &open.interpretation, false));
        let reused = pipeline
            .solve(&mut open, ctx, 500, &mut events, Some((&job, &prior)))
            .unwrap();
        assert!(!reused.hits.is_empty());
        assert!(!prior.compete(reused));
        assert_eq!(prior.hits.len(), remapped.hits.len());
    }

    #[test]
    fn perfect_bisulfite_repeat_skips_reopen_at_equality() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("idx");
        let fasta = dir.path().join("ref.fa");
        std::fs::write(
            &fasta,
            [b">x\n".as_slice(), TEMPLATE, b"\n>y\n", TEMPLATE, b"\n"].concat(),
        )
        .unwrap();
        crate::reference::prepare_reference(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let indexes = [SearchSpace::C2t, SearchSpace::G2a]
            .map(|space| SearchIndex::open(&root, space, &reference).unwrap());
        let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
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
            for exact in [true, false] {
                let mut template = TEMPLATE.to_vec();
                if !exact {
                    template[69] = crate::output::complement_base(template[69]);
                }
                let batch = pair(&template, 115, &[]);
                let raw = batch.fragment(0).unwrap();
                let mut job = Job::new(raw, interpreter.interpret_meth(raw));
                let open = job.interpretation.without_direct_overlap().unwrap();
                pipeline
                    .search(std::slice::from_mut(&mut job), ctx)
                    .unwrap();
                let mut merged = pipeline
                    .solve(&mut job, ctx, 500, &mut Events::default(), None)
                    .unwrap();
                merged.score_consensus(&job.parts[0], ctx, FragmentEvidenceView::new(raw, &open));
                assert!(!merged.clear_lead());
                let score = i64::from(merged.hits[0].score);
                assert_eq!(score == reopen_ceiling(raw, &open, false), exact);
                let mut events = Events::default();
                pipeline.finish(job, ctx, 500, &mut events).unwrap();
                assert_eq!(events.reopen, !exact);
            }
        }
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
                    let q = Query {
                        bases,
                        phred: vec![40; n],
                        raw: (0..n).map(|i| [Some(i as u32), None]).collect(),
                        single_role: true,
                        ..Query::default()
                    };
                    let result = Pipeline::default()
                        .place(&q, ctx, &mut Events::default())
                        .unwrap();
                    let hit = &result.hits[0];
                    assert_eq!(hit.sources[0].reference_range(), 55..55 + n as u64);
                    assert_eq!(
                        hit.sources[0].orientation == GenomicOrientation::Reverse,
                        reverse
                    );
                    assert_eq!(hit.score, q.perfect() - 8);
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
            assert!(r.equal_best_distinct_identity);
            assert_eq!(r.mapq, 0);
            assert!(r.sources[0].acceptance.is_none());
        }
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
}
