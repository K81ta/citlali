//! Search by chemistry, then resolve in input order. Ring scores are
//! relative to a perfect query so different lengths share a pass.
use super::banded_sw;
use super::candidates::{Candidate, State};
use super::certificate::{Model, MAX_KEYS};
use super::corridor::{CopyScope, Corridor, Hit};
use super::emit::{self, Hypothesis};
use super::keys::{Key, Status};
use super::residual::{self, Diagonal};
use super::ring::{Config, Decision, Ring};
use super::stats::Events;
use super::verify::{Outcome, Prepared};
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

mod affine;
use affine::{AffineOrigin, Deferred};
mod blocks;
mod cache;
mod capacity;
mod geometry;
#[cfg(test)]
mod oracle;
mod pairs;
mod postings;
use postings::{arm_budget, continuation_budget, Refinement};
#[cfg(test)]
use postings::{disjoint_runs, RepeatPlan, MAX_TARGET};
mod refine;

const MARGIN: i32 = 6;
// Three acceptance margins span the reported confidence scale.
const STABLE: i32 = 3 * MARGIN;
const MATCH: AlignedOp = AlignedOp::Match { certain: true };
fn config() -> Config {
    Config {
        model: Model {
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

fn search_index(ctx: MapperRunContext<'_>, arm: Arm) -> &crate::search::SearchIndex {
    ctx.index.iter().find(|s| s.space() == arm.space()).unwrap()
}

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

// Each index pair is unique, so its kind cannot affect score or index ties.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum PairKind {
    Discordant,
    Adjacent,
    Shared,
}
type Pair = (Reverse<i32>, usize, usize, PairKind);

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

// The search score is replaced by the physical score before retention.
#[derive(Clone, Copy)]
struct Projection {
    start: i64,
    arm: Arm,
    score: i16,
    trim: i8,
}

fn projection_order(
    reference: &CanonicalReference,
    start: i64,
    arm: Arm,
) -> ([u8; 16], i64, u8, u8, &str, u64) {
    let contigs = reference.contigs();
    let id = contigs
        .partition_point(|c| c.base_offset as i64 <= start)
        .saturating_sub(1);
    let c = &contigs[id];
    (
        c.m5,
        start - c.base_offset as i64,
        arm.orientation as u8,
        arm.chemistry as u8,
        &c.name,
        c.base_length,
    )
}

impl Projection {
    fn source(self, q: &Query, reference: &CanonicalReference) -> Option<AlignedSource> {
        let left = self.trim.max(0) as usize;
        let right = (-self.trim).max(0) as usize;
        q.source(
            reference,
            self.arm,
            self.start as u64 + left as u64,
            left..q.raw.len() - right,
            &[],
        )
    }

    fn new(score: i32, arm: Arm, start: i64, trim: i8) -> Self {
        const _: () = assert!(16 * MAX_BASES < i16::MAX as usize);
        let score = i16::try_from(score).expect("short-read projection score");
        Self {
            start,
            arm,
            score,
            trim,
        }
    }
}

type Raw = [Option<u32>; 2];
type Plan = (i32, Reverse<i32>, usize, i64, bool, i32, i32);
type Finalist = (usize, i64, super::verify::Evidence, Option<Hit>);
type Scan = ((u64, Arm, u64), Option<i32>);
#[derive(Default)]
struct Query {
    bases: Vec<u8>,
    phred: Vec<u8>,
    raw: Vec<Raw>,
    arms: Vec<Search>,
    joint: Option<fragment::Joint>,
    screened: Option<i32>,
    alternate: Option<Candidate>,
    separated: bool,
    // Spend the display allowance once per query, even after continuation.
    affine: std::cell::RefCell<cache::Cache>,
    #[cfg(feature = "diagnostics")]
    injected: Vec<TruthAnchor>,
}
struct Search {
    read: Prepared,
    decision: Decision,
    candidates: Vec<Candidate>,
    keys: Vec<Key>,
    runs: Vec<Run>,
    physical: Option<i32>,
    // Whole-query pruning can discard a competitive partial alignment.
    split_pruned: u128,
    continued: usize,
}

type Run = (usize, Range<usize>);

impl Query {
    fn candidate_count(&self) -> usize {
        self.arms.iter().map(|s| s.candidates.len()).sum()
    }

    fn single(n: usize) -> Self {
        Self {
            bases: Vec::with_capacity(n),
            phred: Vec::with_capacity(n),
            raw: Vec::with_capacity(n),
            ..Self::default()
        }
    }

    fn joint(n: usize) -> Self {
        Self {
            joint: Some(fragment::Joint::new()),
            ..Self::single(n)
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
                    if a.read.arm.orientation == GenomicOrientation::Reverse {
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
                let read = &a.read;
                let costs = read
                    .joint_priority
                    .as_ref()
                    .map_or(read.penalties(), |p| &p[..self.bases.len()]);
                let loss = fragment::Profile::single(
                    &mut [fragment::Column::default(); MAX_BASES],
                    read.bases(),
                    costs.iter().copied(),
                    (ctx.mode == AnalysisMode::Meth).then_some(read.arm.chemistry),
                    i32::MAX,
                )
                .disruption(&a.keys, orient(&fixed), a.split_pruned);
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
        if let Some(joint) = &mut self.joint {
            joint.push(raw, (b, q), other);
        }
        self.raw.push(raw);
        self.bases.push(b);
        self.phred.push(q);
    }
    fn ordered_read(&self, arm: Arm, neutral: bool) -> Prepared {
        let mut read = self.prepare(arm);
        read.defer_repeats = self.separated;
        if let Some(joint) = &self.joint {
            let mut costs = [0; MAX_BASES];
            for (extra, &q) in costs.iter_mut().zip(&self.phred) {
                *extra = COSTS[usize::from(q)];
            }
            joint.adjust(&self.bases, arm, neutral, &mut costs);
            if arm.orientation == GenomicOrientation::Reverse {
                costs[..self.bases.len()].reverse();
            }
            read.joint_priority = Some(costs);
        }
        read
    }

    fn profile<'a>(
        &self,
        ctx: MapperRunContext<'_>,
        read: &Prepared,
        scratch: &'a mut [fragment::Column; MAX_BASES],
    ) -> fragment::Profile<'a> {
        let neutral = ctx.mode == AnalysisMode::Meth;
        let arm = read.arm;
        let extra = read.joint_priority.as_ref().unwrap();
        let columns = &mut scratch[..self.raw.len()];
        for (i, (col, r)) in columns.iter_mut().zip(&self.raw).enumerate() {
            *col = fragment::Column {
                reads: u8::from(r[0].is_some()) | (u8::from(r[1].is_some()) << 1),
                extra: extra[if arm.orientation == GenomicOrientation::Forward {
                    i
                } else {
                    self.raw.len() - 1 - i
                }],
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
                    other.read.arm.orientation == search.read.arm.orientation
                        && !other.decision.keyless
                })
        })
    }
    fn hit_source(
        &self,
        reference: &CanonicalReference,
        arm: Arm,
        hit: &Hit,
    ) -> Option<AlignedSource> {
        self.source(
            reference,
            arm,
            hit.reference.start,
            hit.read.clone(),
            &hit.ops,
        )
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
        if ops.is_empty() {
            if range.is_empty() || at + range.len() as u64 > contig.base_length {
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
        for &op in ops {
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
    open: Option<FragmentInterpretation>,
    parts: Vec<Query>,
}

impl<'a> Job<'a> {
    #[cfg(feature = "diagnostics")]
    pub(crate) fn ordinal(&self) -> u64 {
        self.raw.ordinal()
    }

    fn retire_traces(&mut self) {
        for part in &mut self.parts {
            *part.affine.get_mut() = cache::Cache::default();
        }
    }

    pub(crate) fn new(raw: FragmentView<'a>, mut interpretation: FragmentInterpretation) -> Self {
        let provisional = interpretation.take_provisional_dna();
        let open = provisional
            .map(|_| interpretation)
            .or_else(|| interpretation.without_direct_overlap());
        if let Some(length) = provisional {
            interpretation = interpretation.with_reference_length(length);
        }
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        let mut parts = Vec::with_capacity(raw.reads().len());

        let mask = evidence.mapping_mask();
        if let Some(length) = evidence.physical_overlap() {
            let mut merged = Query::joint(length);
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
                    merged = Query::default();
                    break;
                }
                previous = Some(pos);
                merged.push(evidence, raw);
            }
            if !merged.raw.is_empty() {
                parts.push(merged);
            } else if let Some(open) = open {
                // Trimming can remove the entire overlap or leave a hole.
                // Both cases need the independent read masks from Open.
                return Self::new(raw, open);
            }
        } else {
            for role in ReadRole::ALL {
                let range = mask.range(role);
                if range.is_empty() {
                    continue;
                }
                let mut part = Query::single((range.end - range.start) as usize);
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
            // Only a real join can price the projections and deferred
            // bands outside the independent shortlist.
            if let [left, right] = parts.as_mut_slice() {
                left.separated = true;
                right.separated = true;
            }
        }
        Self {
            raw,
            interpretation,
            open,
            parts,
        }
    }
}

#[derive(Default)]
pub(crate) struct Pipeline {
    ring: Ring,
    corridor: Corridor,
    pairs: Vec<Pair>,
}

impl Pipeline {
    pub(crate) fn retained_bytes(&self) -> usize {
        use crate::runtime::memory::vec_bytes;
        size_of::<Self>()
            + self.ring.heap_bytes()
            + self.corridor.heap_bytes()
            + vec_bytes(&self.pairs)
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
                let index = search_index(ctx, arm);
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
                        let mut prepared = q.ordered_read(arm, ctx.mode == AnalysisMode::Meth);
                        if q.separated {
                            prepared.pair_slack =
                                Some(residual::global_split(ctx.mode, ctx.reference.base_count())
                                    as u32);
                        }
                        reads.push(prepared);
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
                        let alternate = part.alternate.filter(|c| c.arm == arm);
                        let mut candidates =
                            Vec::with_capacity(table.len() + usize::from(alternate.is_some()));
                        candidates.extend(table.iter().copied());
                        let mut decision = decision;
                        if let Some(c) = alternate
                            && !candidates.iter().any(|old| {
                                old.projected_start == c.projected_start
                                    && old.trim == 0
                                    && old.state == State::Scored
                            })
                        {
                            candidates.push(c);
                            decision.certificate.certified = false;
                        }
                        if part.arms.is_empty() {
                            part.arms.reserve_exact(if config.neutral { 4 } else { 2 });
                        }
                        part.arms.push(Search {
                            read: reads[k].clone(),
                            runs: keys.deferred.clone(),
                            physical: Default::default(),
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
    // The materialized witnesses are a cache. Every scored paired
    // projection remains available to the geometric join.
    projections: Vec<Projection>,
    hits: Vec<Hypothesis>,
    path_bytes: usize,
    unseen: Option<i32>,
    // Exact score of the best excluded path, independent of any bound
    // on untraced bands or unvisited postings.
    omitted: Option<i32>,
    // Upper limit on unexamined bands or an unscanned reference suffix.
    untraced: Option<i32>,
    // Coordinates whose affine display allowance ran out. They can
    // still compete with a mate or another pending path.
    deferred: Vec<Deferred>,
    // Reconstruct evicted affine paths if their score with a perfect
    // partner can still affect the fragment.
    replay: Vec<Deferred>,
    // Keep excess resolver output in its original compact representation
    // until the first pair price is available.
    pending: Vec<(residual::Resolution, Option<i32>)>,
    trace_bound: Option<i32>,
    best_overlap: Option<i32>,
    certified: bool,
    uncertain_tail: bool,
    blocked: bool,
    reference_length: Option<usize>,
}

// Only the original observations and the physical paths survive rediscovery.
// Coverage belongs to an exact insert and both effective mate masks.
#[derive(PartialEq, Eq)]
struct Insert {
    length: usize,
    masks: [Range<u64>; 2],
}

impl Insert {
    fn new(raw: FragmentView<'_>, interpretation: &FragmentInterpretation) -> Option<Self> {
        let mask = FragmentEvidenceView::new(raw, interpretation).mapping_mask();
        Some(Self {
            length: interpretation.length()?,
            masks: ReadRole::ALL.map(|r| mask.range(r)),
        })
    }

    fn covers(&self, parts: &[Query]) -> bool {
        ReadRole::ALL.into_iter().all(|role| {
            let m = role.index();
            let range = &self.masks[m];
            let q = &parts[m];
            range.end - range.start == q.raw.len() as u64
                && q.raw[if m == 0 { 0 } else { q.raw.len() - 1 }][m].map(u64::from)
                    == Some(range.start)
        })
    }
}

#[derive(Default)]
struct Paths {
    found: Choices,
    visited: Vec<Insert>,
    shared_scores: Vec<Hypothesis>,
    score_bytes: usize,
    covered: [Option<geometry::Covered>; 2],
}

impl Paths {
    // A Paths instance belongs to one fragment, mode and Open observation
    // mask. An exact match includes the raw cycles and hence the insert.
    // Certainty and per-mate exclusions are never part of the cached score.
    fn shared_score(
        &mut self,
        ctx: MapperRunContext<'_>,
        evidence: FragmentEvidenceView<'_, '_>,
        sources: Vec<AlignedSource>,
    ) -> i32 {
        let mut path = Hypothesis::new(0, sources);
        if let Some(hit) = self
            .found
            .hits
            .iter()
            .chain(&self.shared_scores)
            .find(|h| emit::same_identity(h, &path))
        {
            return hit.score;
        }
        let score = fragment::score(ctx, evidence, &path.sources);
        let bytes = path.path_bytes();
        if self.shared_scores.len() < mate_limit()
            && self.score_bytes + bytes <= Choices::path_limit(mate_limit())
        {
            path.score = score;
            self.shared_scores.push(path);
            self.score_bytes += bytes;
        }
        score
    }

    fn visit(&mut self, insert: Insert) -> bool {
        if self.visited.contains(&insert) {
            return false;
        }
        self.visited.reserve_exact(1);
        self.visited.push(insert);
        true
    }

    fn record(&mut self, mut incoming: Choices, parts: &[Query], reference: &CanonicalReference) {
        let insert = self.visited.last().unwrap();
        if !incoming.hits.is_empty() && insert.covers(parts) {
            // Omitting an older proof only weakens the bound.
            self.covered.rotate_right(1);
            self.covered[0] = Some(geometry::Covered {
                length: insert.length,
                bound: incoming.unseen,
            });
        }
        incoming.reference_length = Some(insert.length);
        incoming.certified = false;
        self.found.compete(incoming, reference);
    }

    fn finish(mut self, presented: Choices, reference: &CanonicalReference) -> Choices {
        if self.visited.is_empty() {
            return presented;
        }
        self.found.compete(presented, reference);
        self.found.certified &= self.found.clear_lead() && !self.found.blocked;
        self.found
    }
}

impl Choices {
    // Also bound the variable-size tracebacks inside a shortlist. A
    // single complex path may borrow space from simpler neighbours.
    fn path_limit(n: usize) -> usize {
        n * 16 * size_of::<AlignedInterval>()
    }

    fn store(&mut self, h: Hypothesis, limit: usize, dedup: bool) {
        let bytes = h.path_bytes();
        let same = if dedup {
            self.hits.iter_mut().find(|p| emit::same_identity(p, &h))
        } else {
            None
        };
        if self.path_bytes + bytes <= Self::path_limit(limit) {
            if let Some(old) = same {
                // Merging certainty can introduce at most the incoming
                // partition's boundaries. The old vector remains live until
                // the new partition is complete.
                self.path_bytes -= old.path_bytes();
                old.absorb(h);
                self.path_bytes += old.path_bytes();
                debug_assert!(self.path_bytes <= Self::path_limit(limit));
                return;
            } else if self.hits.len() < limit {
                self.path_bytes += bytes;
                self.hits.push(h);
                return;
            }
        }
        self.blocked = true;
        self.omitted = self.omitted.max(Some(h.score));
    }

    // A refreshed search may close seed bounds, never retract a trace.
    // Previous rank omissions still matter for split and affine joins.
    fn augment(&mut self, newer: Self, q: &Query, reference: &CanonicalReference) {
        self.projections = newer.projections;
        self.deferred = newer.deferred;
        // Reuse the incoming queues after closure. Preserve any older
        // recipes if a caller augments before the next pair price.
        fn append<T>(old: &mut Vec<T>, new: Vec<T>) {
            if old.is_empty() {
                *old = new;
            } else {
                old.extend(new);
            }
        }
        append(&mut self.replay, newer.replay);
        append(&mut self.pending, newer.pending);
        self.trace_bound = self.trace_bound.max(newer.trace_bound);
        self.blocked |= newer.blocked;
        self.uncertain_tail |= newer.uncertain_tail;
        self.omitted = self.omitted.max(newer.omitted);
        self.untraced = self.untraced.max(newer.untraced);
        self.best_overlap = self.best_overlap.max(newer.best_overlap);
        for h in newer.hits {
            self.store(h, mate_limit(), true);
        }
        self.hits.sort_by(|a, b| emit::compare(reference, a, b));
        self.certified = newer.certified && !self.blocked;
        if q.joint.is_none() {
            self.refresh(q);
            self.certified &= self.clear_lead();
        }
    }

    fn bound_consensus(
        &mut self,
        q: &Query,
        ctx: MapperRunContext<'_>,
        evidence: FragmentEvidenceView<'_, '_>,
    ) {
        let joint = q.joint.as_ref().unwrap();
        // Only the posting screen still uses a representative floor.
        let screened = q.screened.map(|s| {
            joint.perfect() - joint.clip_fee(evidence.mapping_mask()) - (q.perfect() - s).max(0)
        });
        let mut bound = self.omitted.max(self.untraced).max(screened);
        if (q.arms.is_empty() && self.unseen.is_some())
            || (q.keyless_orientation()
                && self.hits.first().is_some_and(|h| h.score < joint.perfect()))
        {
            bound = Some(joint.perfect());
            self.certified = false;
        }
        for search in &q.arms {
            let d = search.decision;
            if d.overflow {
                bound = Some(joint.perfect());
            } else {
                // A representative key can break for no extra physical
                // cost. Check against the joint winner, even on a clean
                // early exit without any repeat list.
                // Even after the last run, free disagreements can
                // admit another representative across every key.
                let unresolved = d.capped
                    || search.keys.iter().any(|k| k.status == Status::Pending)
                    || joint.aliases(search.read.arm, &search.keys);
                if !unresolved && !self.certified {
                    continue;
                }
                let loss = search.physical.unwrap_or_else(|| {
                    let mut scratch = [fragment::Column::default(); MAX_BASES];
                    q.profile(ctx, &search.read, &mut scratch)
                        .loss(search.read.arm, &search.keys)
                });
                if unresolved {
                    bound = bound.max(Some(joint.perfect() - loss));
                }
                self.certified &= self
                    .hits
                    .first()
                    .is_some_and(|h| h.score >= joint.perfect() - loss + MARGIN);
            }
        }
        self.set_bound(q, bound);
        self.certified &= self.clear_lead();
    }

    /// Preserve the winning geometry for projection, including the same
    /// deterministic tie break as capture. Keep the other geometry's
    /// witnesses and bounds even when its leader was discovered twice.
    fn compete(&mut self, mut other: Self, reference: &CanonicalReference) -> bool {
        let wins = other.hits.first().is_some_and(|h| {
            self.hits
                .first()
                .is_none_or(|first| emit::compare(reference, h, first).is_lt())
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
            self.store(rival, fragment_limit(), true);
        }
        self.hits.sort_by(|a, b| emit::compare(reference, a, b));
        wins
    }

    fn retire(&mut self) {
        debug_assert!(self.replay.is_empty() && self.pending.is_empty());
        self.projections = Vec::new();
        self.deferred = Vec::new();
    }

    fn unpaired(
        [a, b]: [Self; 2],
        parts: &[Query],
        affine_bounds: [Option<i32>; 2],
        ctx: MapperRunContext<'_>,
    ) -> Self {
        let (mut single, q) = if a.hits.is_empty() {
            (b, &parts[1])
        } else {
            (a, &parts[0])
        };
        // No join consumed the projections outside the materialized
        // prefix. Rank the surviving end as a standalone query, keeping
        // measured exclusions separate from either side's trace bounds.
        single.limit_single();
        let bound = single.unseen.max(affine_bounds[0]).max(affine_bounds[1]);
        single.set_bound(q, bound);
        single.bound_split_pieces(q, ctx);
        single.certified = false;
        single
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
            .filter(|h| h.score == best && h.sources.len() > 1)
        {
            hit.unseen = Some([whole; 2]);
            for source in &hit.sources {
                let local = ReadRole::ALL.map(|role| q.split_bound(ctx, source, role, ceiling));
                self.unseen = self.unseen.max(local.into_iter().flatten().max());
                hit.split_bounds.push(local);
            }
        }
    }

    // Affine, clipped and split paths have no fixed correction. Score
    // against both reads before deduplication or any rank truncation.
    fn offer_path(
        &mut self,
        ctx: MapperRunContext<'_>,
        evidence: Option<FragmentEvidenceView<'_, '_>>,
        score: i32,
        sources: Vec<AlignedSource>,
    ) {
        if score >= 24 {
            let actual = evidence.map_or(score, |e| fragment::score(ctx, e, &sources));
            self.offer(actual, sources);
        }
    }

    fn offer(&mut self, score: i32, sources: Vec<AlignedSource>) {
        self.store(Hypothesis::new(score, sources), mate_limit(), true);
    }
    fn offer_rescue(&mut self, score: i32, source: AlignedSource, first: bool) -> bool {
        let old = self.hits.len();
        self.store(Hypothesis::new(score, vec![source]), mate_limit(), true);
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

    fn rank(&mut self, reference: &CanonicalReference) {
        self.hits.sort_by(|a, b| emit::compare(reference, a, b));
        self.limit_single();
    }

    // The two sorted lists share the materialized projection prefix.
    // Beyond it, the best discarded path can come from either list.
    fn limit_single(&mut self) {
        if let Some(p) = self.projections.get(witnesses()) {
            self.omitted = self.omitted.max(Some(i32::from(p.score)));
        }
        if self.hits.len() > witnesses() {
            self.omitted = self.omitted.max(Some(self.hits[witnesses()].score));
            self.hits.truncate(witnesses());
            self.path_bytes = self.hits.iter().map(Hypothesis::path_bytes).sum();
        }
        self.unseen = self.unseen.max(self.omitted);
    }
    fn compact_traces(
        &mut self,
        reference: &CanonicalReference,
        origins: &mut Vec<Option<AffineOrigin>>,
    ) {
        // Keep the materialized projection prefix used by close_affine.
        // Evicted tracebacks need a recipe, never just a rank cutoff.
        if self.hits.len() <= 2 * witnesses() {
            return;
        }
        let mut rows = self
            .hits
            .drain(..)
            .zip(origins.drain(..))
            .collect::<Vec<_>>();
        rows.sort_unstable_by(|a, b| emit::compare(reference, &a.0, &b.0));
        for (h, origin) in rows {
            if origin.is_none() || self.hits.len() < witnesses() {
                self.hits.push(h);
                origins.push(origin);
            } else if let Some(origin) = origin {
                self.replay.push(origin.defer(h.score));
            }
        }
        self.path_bytes = self.hits.iter().map(Hypothesis::path_bytes).sum();
    }
    // A displayed concordant copy does not certify its neighborhood.
    // In particular an independent tie must not make the scan depend
    // on which member happened to face the other mate.
    fn needs_rescue(&self, q: &Query, concordant: bool) -> bool {
        !self.clear_lead()
            || self
                .unseen
                .is_some_and(|u| self.hits[0].score - u <= STABLE)
            || self.missing_flank(q)
            || (!concordant
                && (q.keyless_orientation()
                    || q.arms
                        .iter()
                        .any(|a| a.keys.iter().any(|k| k.status == Status::BrokenZeroHits))
                    || self.hits[0].score < q.perfect()))
    }

    fn missing_flank(&self, q: &Query) -> bool {
        self.hits.first().is_some_and(|h| {
            h.sources.len() == 1
                && consumed_query_len(&h.sources[0]) + residual::MIN_LOCAL_ARM <= q.bases.len()
        })
    }

    // Pricing appends projections in pair order. The independent winner
    // stays first, but later indices are shared with guards and exclusions.
    fn runner_score(&self) -> Option<i32> {
        self.hits.iter().skip(1).map(|h| h.score).max()
    }

    fn clear_lead(&self) -> bool {
        self.hits.first().is_some_and(|first| {
            self.runner_score()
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

fn consumed_query_len(source: &AlignedSource) -> usize {
    source
        .intervals
        .iter()
        .filter(|i| i.op != AlignedOp::Deletion)
        .map(|i| i.length as usize)
        .sum()
}

fn source_arm(s: &AlignedSource) -> Arm {
    Arm {
        orientation: s.orientation,
        chemistry: s.chemistry,
    }
}

fn inward_edge(anchor: &AlignedSource, first: bool) -> (bool, u64) {
    let before = first == (anchor.orientation == GenomicOrientation::Forward);
    let edge = if before {
        anchor.intervals[0].reference_start
    } else {
        anchor.intervals.last().unwrap().reference_end()
    };
    (before, edge)
}

// Only the projected start is clamped. The copy scan and the scope key
// need the actual inner edge, even when it is the exclusive contig end.
fn corridor_start((before, edge): (bool, u64), len: usize, contig_len: u64) -> u64 {
    if before {
        edge.saturating_sub(len as u64)
    } else {
        edge.min(contig_len - 1)
    }
}

fn agreement(left: &AlignedSource, right: &AlignedSource, gap: u64) -> bool {
    guarded_agreement(left, right, gap, [false; 2])
}

const INNER_GUARD: u32 = 2;

fn guarded_agreement(
    left: &AlignedSource,
    right: &AlignedSource,
    gap: u64,
    [l, r]: [bool; 2],
) -> bool {
    if left.contig_id != right.contig_id
        || left.orientation != right.orientation
        || left.chemistry != right.chemistry
    {
        return false;
    }
    let (a, b, trim_end, trim_start) = if left.orientation == GenomicOrientation::Forward {
        (left, right, l, r)
    } else {
        (right, left, r, l)
    };
    let trim = |guard| if guard { u64::from(INNER_GUARD) } else { 0 };
    let end = a.intervals.last().unwrap().reference_end() - trim(trim_end);
    let start = b.intervals[0].reference_start + trim(trim_start);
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
        i.reference_start += u64::from(INNER_GUARD);
        *i.read_start[role.index()].as_mut().unwrap() -= INNER_GUARD;
    }
    i.length -= INNER_GUARD;
}

// A different tied anchor can guard two cycles even when the display
// path keeps them. Preserve its coordinates and withhold only their votes.
fn withhold_inner(sources: &mut [AlignedSource], role: ReadRole) {
    let Some(end) = sources
        .iter()
        .flat_map(|s| s.read_ranges(role))
        .map(|(_, r)| r.end)
        .max()
    else {
        return;
    };
    let cut = end.saturating_sub(u64::from(INNER_GUARD));
    for s in sources {
        let mut intervals = Vec::new();
        for i in &s.intervals {
            let rev = s.orientation.reverses(role);
            if !i.is_match() || i.read_range(role, rev).is_none_or(|r| r.end <= cut) {
                intervals.push(*i);
                continue;
            }
            let r = i.read_range(role, rev).unwrap();
            let k = (r.end - cut.max(r.start)) as u32;
            let at = if rev { k } else { i.length - k };
            for (lo, hi, mask) in [(0, at, rev), (at, i.length, !rev)] {
                if lo == hi {
                    continue;
                }
                let mut part = *i;
                part.read_start = emit::raw_at(s, i, lo);
                part.reference_start += u64::from(lo);
                part.length = hi - lo;
                if mask {
                    part.op = AlignedOp::Match { certain: false };
                }
                intervals.push(part);
            }
        }
        s.intervals = intervals;
    }
}

fn overlap_length(a: &Hypothesis, b: &Hypothesis) -> Option<usize> {
    // Matching inward arms can nominate an insert even when only one
    // read spans the junction. Search both observations independently
    // of this nomination. Agreement here cannot certify a breakpoint.
    let (l, r) = (a.sources.last()?, b.sources.first()?);
    if l.contig_id != r.contig_id
        || source_arm(l) != source_arm(r)
        || !l
            .intervals
            .iter()
            .chain(&r.intervals)
            .all(|run| run.is_match())
    {
        return None;
    }
    let (x, y) = (&l.intervals[0], &r.intervals[0]);
    if x.reference_start >= r.intervals.last()?.reference_end()
        || y.reference_start >= l.intervals.last()?.reference_end()
    {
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
        evidence: Option<FragmentEvidenceView<'_, '_>>,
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
                let index = search_index(ctx, arm);
                let mut starts = Vec::with_capacity(config().candidate_cap);
                #[cfg(feature = "diagnostics")]
                {
                    starts.reserve_exact(q.injected.len());
                    starts.extend(
                        q.injected
                            .iter()
                            .filter(|a| a.arm == arm && a.start >= 0)
                            .map(|a| a.start),
                    );
                    starts.sort_unstable();
                    starts.dedup();
                }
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
                                if start >= 0
                                    && let Err(at) = starts.binary_search(&start)
                                {
                                    if starts.len() < config.candidate_cap {
                                        starts.insert(at, start);
                                    } else {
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
                        other_arm.chemistry = opposite(arm.chemistry);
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
                        result.offer_path(ctx, evidence, opposing, vec![s]);
                    }
                    if total >= 24
                        && let Some(source) = q.source(ctx.reference, arm, start as u64, 0..n, &[])
                    {
                        result.offer_path(ctx, evidence, total, vec![source]);
                    }
                }
                result.rank(ctx.reference);
            }
        }
        let perfect = q
            .joint
            .as_ref()
            .map_or(q.perfect(), fragment::Joint::perfect);
        if seeded.contains(&false) && result.hits.first().is_some_and(|h| h.score < perfect) {
            result.unseen = result.unseen.max(Some(perfect));
        }
        Ok(result)
    }

    /// A short read, or one with errors in every syncmer, can lack even
    /// one global projection. On small references check every position
    /// directly. Do not turn this into an unbounded genome scan.
    fn unseeded(
        q: &Query,
        ctx: MapperRunContext<'_>,
        evidence: Option<FragmentEvidenceView<'_, '_>>,
    ) -> Choices {
        let reference = ctx.reference;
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
            let query = &search.read;
            let mut limit = (q.perfect() - floor) as u32;
            for start in 0..reference.base_count() {
                if let Outcome::Complete(ev) = query.verify(reference, start as i64, limit)
                    && let Some(source) = q.source(reference, search.read.arm, start, 0..n, &[])
                {
                    let score = q.perfect() - ev.cost as i32;
                    let actual = evidence.map_or(score, |e| {
                        fragment::score(ctx, e, std::slice::from_ref(&source))
                    });
                    out.store(Hypothesis::new(actual, vec![source]), mate_limit(), false);
                    if out.hits.len() > witnesses() {
                        out.rank(reference);
                        let perfect = q
                            .joint
                            .as_ref()
                            .map_or(q.perfect(), fragment::Joint::perfect);
                        limit = limit.min((perfect - out.hits[witnesses() - 1].score) as u32);
                        if limit == 0 {
                            // The unvisited suffix can contain further exact copies.
                            out.untraced = Some(perfect);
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
                        let arm = search.read.arm;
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
                            out.offer_path(
                                ctx,
                                evidence,
                                q.perfect() - penalty,
                                vec![l.clone(), r.clone()],
                            );
                        }
                    }
                }
            }
        }
        out.rank(reference);
        out
    }

    fn place(
        &mut self,
        q: &Query,
        ctx: MapperRunContext<'_>,
        events: &mut Events,
    ) -> SearchResult<Choices> {
        self.place_with_evidence(q, ctx, events, None)
    }

    fn place_with_evidence(
        &mut self,
        q: &Query,
        ctx: MapperRunContext<'_>,
        events: &mut Events,
        evidence: Option<FragmentEvidenceView<'_, '_>>,
    ) -> SearchResult<Choices> {
        debug_assert_eq!(q.joint.is_some(), evidence.is_some());
        if q.bases.len() > MAX_BASES {
            return self.place_long(q, ctx, events, evidence);
        }
        let mut result = self.place_query(q, ctx, events, evidence);
        if q.joint.is_none() {
            result.refresh(q);
            result.certified &= result.clear_lead();
        }
        Ok(result)
    }

    fn place_query(
        &mut self,
        q: &Query,
        ctx: MapperRunContext<'_>,
        events: &mut Events,
        evidence: Option<FragmentEvidenceView<'_, '_>>,
    ) -> Choices {
        let mut result = Choices::default();
        let reference = ctx.reference;
        let n = q.bases.len();
        let count = q.candidate_count();
        // Whole and flank ties use physical order, including for the
        // affine display allowance. Keep the input only as an index.
        // Only the best eight of each can enter the affine shortlist.
        fn insert<T: Copy + Ord>(list: &mut [T; 8], key: T) {
            if key < list[7] {
                let at = list[..7].partition_point(|k| *k < key);
                list.copy_within(at..7, at + 1);
                list[at] = key;
            }
        }
        let empty = (
            Reverse(i32::MIN),
            ([u8::MAX; 16], i64::MAX, u8::MAX, u8::MAX, "", u64::MAX),
            usize::MAX,
        );
        let mut whole = [empty; 8];
        let mut flanks = [[(u32::MAX, empty); 8]; 2];
        let mut order = 0;
        let neutral = ctx.mode == AnalysisMode::Meth;
        let compare_flanks = count > 8
            && (neutral
                || q.arms
                    .iter()
                    .filter_map(|a| a.loss().map(|l| (l, a.decision.residual)))
                    .min_by_key(|t| t.0)
                    .is_none_or(|(l, high)| l > 0 && high));
        let mut projections = Vec::with_capacity(if neutral { 2 * count } else { count });
        // At most two orientations per conversion alphabet. Share the
        // scalar fallback with flank ranking and traceback.
        let prepare = |idx: usize| &q.arms[idx].read;
        let mut strongest = None;
        let mut any_proof = false;
        let mut min_loss = i32::MAX;
        let mut cursor = crate::search::ContigCursor::new(reference);
        for (index, search) in q.arms.iter().enumerate() {
            let d = search.decision;
            events.intersection |= d.intersected;
            events.exhausted |= d.rescue.exhausted || d.overflow;
            if d.certificate.certified || d.capped || d.overflow {
                min_loss = min_loss.min(d.exhausted_cost);
            }
            let flank = (!neutral && compare_flanks)
                .then(|| super::verify::FlankProfile::new(prepare(index)));
            let mut profile = (neutral && search.candidates.len() > 1)
                .then(|| super::verify::NeutralProfile::new(&search.read, reference));
            for (i, c) in search.candidates.iter().enumerate() {
                let mut rescored = false;
                let mut raw = None;
                if (neutral || compare_flanks)
                    && let Some(next) = search.candidates.get(i + 8)
                {
                    super::ring::prefetch_window(reference, next.projected_start, n);
                }
                let mut score = i32::MIN;
                let mut trim = c.trim;
                if q.separated && !neutral && c.state == State::Pruned {
                    // Verification already retained the bound. Close the
                    // diagonal before the two geometric streams are joined.
                    if let Outcome::Complete(ev) =
                        search.read.verify(reference, c.projected_start, u32::MAX)
                    {
                        let (gain, clip) =
                            if search_config(ctx.mode).early_clip(&search.read) && ev.cost > 8 {
                                super::ring::terminal_clip(&search.read, &ev)
                            } else {
                                (0, 0)
                            };
                        score = q.perfect() - ev.cost as i32 + gain;
                        trim = clip;
                    }
                }
                if c.state == State::Scored {
                    score = q.perfect() + c.score;
                }
                if neutral && c.state != State::OutsideContig {
                    // A converted CpG may destroy every key of the other
                    // chemistry. Rank both at the observed diagonal.
                    let other_arm = Arm {
                        orientation: search.read.arm.orientation,
                        chemistry: opposite(search.read.arm.chemistry),
                    };
                    let ranked = profile
                        .as_mut()
                        .and_then(|profile| {
                            profile
                                .rank::<true>(c.projected_start, i32::MIN)
                                .map(|(scores, f)| {
                                    raw = Some(f);
                                    scores
                                })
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
                            let other = prepare(
                                q.arms.iter().position(|a| a.read.arm == other_arm).unwrap(),
                            );
                            let Outcome::Complete(o) = other.verify_with_cursor(
                                reference,
                                c.projected_start,
                                u32::MAX,
                                &mut cursor,
                            ) else {
                                return None;
                            };
                            let left = e.prefix_cost(p, n / 2);
                            raw = Some([left, e.cost - left]);
                            Some([
                                residual::neutral_score(p, c.projected_start, &e, reference),
                                residual::neutral_score(other, c.projected_start, &o, reference),
                            ])
                        });
                    if let Some([current, competing]) = ranked {
                        score = current;
                        rescored = true;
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
                        search.read.arm,
                        c.projected_start,
                        trim,
                    ));
                }
                if (c.state == State::Scored || (c.state == State::Pending && rescored))
                    && strongest.is_none_or(|(prior, _)| score > prior)
                {
                    strongest = Some((score, d.residual || c.state == State::Pending));
                    any_proof = d.certificate.certified;
                }
                // A partial projection has no whole-read score. Prefer the
                // longest available flank before breaking physical ties.
                let flank_score = if c.state == State::OutsideContig {
                    let start = c.projected_start;
                    let end = start + n as i64;
                    let contigs = reference.contigs();
                    let first = contigs
                        .partition_point(|c| (c.base_offset + c.base_length) as i64 <= start);
                    let span = contigs[first..]
                        .iter()
                        .take_while(|c| (c.base_offset as i64) < end)
                        .map(|c| {
                            end.min((c.base_offset + c.base_length) as i64)
                                - start.max(c.base_offset as i64)
                        })
                        .max()
                        .unwrap_or(0);
                    i32::MIN + span as i32
                } else {
                    score
                };
                let reverse =
                    usize::from(search.read.arm.orientation == GenomicOrientation::Reverse);
                let costs = if compare_flanks {
                    raw.or_else(|| {
                        flank.as_ref()?.score(
                            reference,
                            &mut cursor,
                            c.projected_start,
                            [flanks[reverse][7].0, flanks[1 - reverse][7].0],
                        )
                    })
                } else {
                    None
                };
                let ordinal = order;
                order += 1;
                if flank_score < whole[7].0 .0
                    && costs.is_none_or(|f| {
                        f[reverse] > flanks[0][7].0 && f[1 - reverse] > flanks[1][7].0
                    })
                {
                    continue;
                }
                let key = (
                    Reverse(flank_score),
                    projection_order(reference, c.projected_start, c.arm),
                    ordinal,
                );
                insert(&mut whole, key);
                if let Some(costs) = costs {
                    insert(&mut flanks[0], (costs[reverse], key));
                    insert(&mut flanks[1], (costs[1 - reverse], key));
                }
            }
        }
        // Only nomination of split diagonals still uses the search score.
        let best = projections
            .iter()
            .map(|p| i32::from(p.score))
            .max()
            .unwrap_or(24);
        let perfect = q.perfect();
        let mut ceiling = perfect;
        let mut prepaid = 0;
        if let (Some(joint), Some(e)) = (&q.joint, evidence) {
            prepaid = joint.clip_fee(e.mapping_mask());
            ceiling = joint.perfect() - prepaid;
            projections.retain_mut(|p| {
                debug_assert_eq!(p.trim, 0, "joint clips compete after full projection");
                let score = if prepaid == 0 && joint.canonical() {
                    ceiling
                        - joint.projection_loss(
                            ctx,
                            p.arm,
                            p.start as u64,
                            perfect - i32::from(p.score),
                        )
                } else {
                    let Some(source) = p.source(q, reference) else {
                        return false;
                    };
                    fragment::score(ctx, e, &[source])
                };
                p.score = i16::try_from(score).expect("short-read physical score");
                true
            });
        }
        projections.sort_by_key(|p| {
            (
                Reverse(p.score),
                projection_order(reference, p.start, p.arm),
                p.trim,
            )
        });
        projections.dedup_by_key(|p| (p.start, p.arm, p.trim));
        for &p in &projections {
            if let Some(source) = p.source(q, reference) {
                let score = i32::from(p.score);
                if let Some(e) = evidence {
                    debug_assert_eq!(
                        score,
                        fragment::score(ctx, e, std::slice::from_ref(&source))
                    );
                }
                if result.hits.len() == witnesses() {
                    if !q.separated {
                        result.omitted = Some(score);
                    }
                    break;
                }
                result.offer(score, vec![source]);
            }
        }
        if q.separated {
            result.projections = projections;
            result.deferred.reserve_exact(count);
        } else {
            drop(projections);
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
            && strongest.is_some_and(|(score, _)| score >= q.perfect() - min_loss + MARGIN);
        if count == 0 && ctx.mode == AnalysisMode::Dna {
            return Self::unseeded(q, ctx, evidence);
        }
        if count == 0 {
            return result;
        }
        // Translate physical deficits to the representative scale only
        // for scheduling the band proof. Masks may already pay an opening.
        let schedule = |h: &Hypothesis| perfect - (ceiling - h.score);
        let lead = result.hits.first().map_or(0, schedule).max(0);
        // An independent runner need not form a pair.
        let runner = if q.separated {
            i32::MIN
        } else {
            result.hits.get(1).map_or(i32::MIN, schedule)
        };

        let affine_limit = if neutral { 8 } else { 4 };
        let top = count.min(if high { 8 } else { affine_limit });
        let mut finalists: Vec<Finalist> = Vec::new();
        let mut selected = [empty; 16];
        selected[..top].copy_from_slice(&whole[..top]);
        let mut selected_len = top;
        if high && count > 8 {
            // Whole-read duplicates leave room for extra tied arms in a
            // damaged consensus, within the same sixteen positions.
            let keep = if q.joint.is_some() && best + residual::LOCAL_SPLIT <= q.perfect() {
                8
            } else {
                4
            };
            for range in [0..4, 4..keep] {
                for side in &flanks {
                    for &(cost, key) in &side[range.clone()] {
                        if cost <= side[3].0
                            && cost != u32::MAX
                            && selected_len < selected.len()
                            && !selected[..selected_len].iter().any(|k| k.2 == key.2)
                        {
                            selected[selected_len] = key;
                            selected_len += 1;
                        }
                    }
                }
            }
        }
        // Only these ordinals need the split resolver. Walk a sorted
        // prefix instead of probing the shortlist for each posting.
        let mut split_at = [usize::MAX; 16];
        let mut len = 0;
        if high {
            for key in &selected[..selected_len] {
                if best <= perfect - 16 || key.0 .0 >= best - 24 {
                    split_at[len] = key.2;
                    len += 1;
                }
            }
            split_at[..len].sort_unstable();
        }
        let profiles = [const { std::cell::OnceCell::new() }; 4];
        let mut omitted = None;
        let mut origins = Vec::new();
        let mut cache = q.affine.borrow_mut();
        // On a broken read, the full-length projection may have no
        // positive score at all. Solve the nominated flanks first. Only
        // materialized paths may raise the incumbent in the second pass.
        let early = len != 0 && perfect - lead >= STABLE;
        let mut incumbent = lead;
        for first in [true, false] {
            if first && !early {
                continue;
            }
            let accept = incumbent - MARGIN;
            let display = runner.max(incumbent - STABLE);
            let threshold = perfect - display.min(accept);
            // For a separated read, try to cover a second comparable
            // deficit now. This is only a stopping target for the proof.
            // close_affine still checks the actual paired price.
            let target = threshold
                + prepaid
                + if q.separated {
                    threshold.max(STABLE)
                } else {
                    0
                };
            let mut plan: Vec<Plan> = Vec::with_capacity(if first { len } else { count });
            let mut ordinal = 0;
            let mut splits = split_at[..len].iter().copied().peekable();
            for (idx, search) in q.arms.iter().enumerate() {
                let query = prepare(idx);
                if search.candidates.is_empty() {
                    continue;
                }
                let blocks = (!first).then(|| blocks::Blocks::new(query));
                let spans = super::keys::matched_spans(query);
                let edits = super::verify::EditProfile::new(query, &spans, neutral);
                let baseline = if q.joint.is_some() && !neutral {
                    q.profile(ctx, query, &mut [fragment::Column::default(); MAX_BASES])
                        .baseline
                } else {
                    0
                };
                for c in &search.candidates {
                    let start = c.projected_start;
                    let split = splits.next_if_eq(&ordinal).is_some();
                    ordinal += 1;
                    if early && first != split {
                        continue;
                    }
                    // Keep every selected flank, even if it cannot
                    // explain the entire query as a single path.
                    let block_loss = if split {
                        0
                    } else {
                        (blocks.as_ref().unwrap().loss(reference, start, target) - prepaid).max(0)
                    };
                    // An independent loss cannot exclude an overlapping
                    // pair. Keep the coordinate until the physical product
                    // has a price, even outside the independent window.
                    if !split && block_loss >= threshold {
                        if q.separated {
                            result.deferred.push(
                                AffineOrigin {
                                    idx,
                                    start,
                                    diagonal: i32::MIN,
                                    high,
                                }
                                .defer(perfect - block_loss),
                            );
                        }
                        continue;
                    }
                    let ev = match search.decision.winner {
                        Some((x, ev)) if x == start => Some(ev),
                        _ => match query.verify(reference, start, u32::MAX) {
                            Outcome::Complete(ev) => Some(ev),
                            _ => None,
                        },
                    };

                    if ev.is_none() {
                        let contigs = reference.contigs();
                        let first = contigs
                            .partition_point(|c| (c.base_offset + c.base_length) as i64 <= start);
                        if contigs
                            .get(first)
                            .is_none_or(|c| c.base_offset as i64 >= start + n as i64)
                        {
                            continue;
                        }
                    }
                    let loss = ev.as_ref().map_or(
                        super::verify::EditLoss {
                            one: banded_sw::GAP_OPEN,
                            clip: residual::CLIP_OPEN + 2,
                        },
                        |ev| edits.loss(ev),
                    );
                    let score = ev.as_ref().map_or(i32::MIN, |e| perfect - e.cost as i32);
                    plan.push((
                        (loss.gap() + baseline).max(block_loss),
                        Reverse(score),
                        idx,
                        start,
                        split,
                        loss.clip,
                        block_loss,
                    ));
                }
            }
            plan.sort_unstable_by_key(|&(loss, score, idx, start, split, clip, block)| {
                (
                    loss,
                    score,
                    projection_order(reference, start, prepare(idx).arm),
                    idx,
                    start,
                    split,
                    clip,
                    block,
                )
            });

            for (_, Reverse(diagonal), idx, start, split, clip_loss, block_loss) in plan {
                let query = prepare(idx);
                let upper = perfect - block_loss;
                // Seed-specific losses order the work. They do not
                // certify a shifted traceback that leaves the seed.
                let required = diagonal != perfect
                    && (upper > accept || (upper > display && perfect - clip_loss > accept));
                let origin = AffineOrigin {
                    idx,
                    start,
                    diagonal,
                    high,
                };
                let profile = || profiles[idx].get_or_init(|| banded_sw::Profile::new(query));

                // The verified full diagonal already attains the SW optimum.
                let hit = if diagonal == perfect {
                    None
                } else if let Some(h) = cache.lookup(idx, start) {
                    h
                } else if required || (upper > display && cache.len() < affine_limit) {
                    // Local SW reports an inclusive floor. Refunds and joint
                    // observations lack a fixed correction, so disable it there.
                    let floor = if neutral || q.joint.is_some() || q.separated || split {
                        0
                    } else {
                        accept.min(display) + 1
                    };
                    let h = self
                        .corridor
                        .align_above(reference, query, profile(), start, floor);
                    if cache.len() < affine_limit {
                        cache.record(origin, h.as_ref(), affine_limit);
                    }
                    h
                } else {
                    if upper > display {
                        debug_assert!(cache.len() >= affine_limit);
                        if q.separated {
                            result.deferred.push(origin.defer(upper));
                        } else {
                            omitted = omitted.max(Some(upper));
                        }
                    }
                    None
                };
                if required || split {
                    result.certified = false;
                }
                if let Some(h) = &hit {
                    let before = result.hits.len();
                    self.offer_affine(q, ctx, evidence, origin, (profile(), h), &mut result);
                    if q.separated && result.hits.len() > before {
                        if origins.capacity() == 0 {
                            origins.reserve_exact(mate_limit());
                        }
                        origins.resize(before, None);
                        origins.resize(result.hits.len(), Some(origin));
                        if result.hits.len() > 2 * witnesses() && result.replay.capacity() == 0 {
                            // Two chemistries or two DNA starts, never both.
                            result.replay.reserve_exact(2 * count);
                        }
                        result.compact_traces(reference, &mut origins);
                    }
                }
                if !split {
                    continue;
                }
                let evidence = match query.verify(reference, start, u32::MAX) {
                    Outcome::Complete(ev) => Some(ev),
                    _ => None,
                };
                if let Some(ev) = evidence {
                    finalists.push((idx, start, ev, hit));
                } else {
                    let contigs = reference.contigs();
                    let first = contigs
                        .partition_point(|c| (c.base_offset + c.base_length) as i64 <= start);
                    for c in contigs[first..]
                        .iter()
                        .take_while(|c| (c.base_offset as i64) < start + n as i64)
                    {
                        let span = c.base_offset..c.base_offset + c.base_length;
                        let overlap = (span.end as i64).min(start + n as i64)
                            - (span.start as i64).max(start);
                        if overlap >= 12 {
                            if finalists.len() >= mate_limit() {
                                result.blocked = true;
                                break;
                            }
                            finalists.push((
                                idx,
                                start,
                                query.partial(reference, start, span),
                                None,
                            ));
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
            if !diags.is_empty() {
                Self::resolve_into(q, ctx, evidence, &diags, false, &mut result);
            }
            if first {
                for h in &result.hits {
                    incumbent = incumbent.max(schedule(h));
                }
                finalists.clear();
            }
        }
        result.untraced = omitted.map(|upper| ceiling - (perfect - upper));
        if q.separated {
            // Gapped paths cannot be reconstructed from a projection. Keep
            // these in the bounded path arena until their mate is priced.
            result.hits.sort_by(|a, b| emit::compare(reference, a, b));
        } else {
            result.rank(ctx.reference);
        }
        if let Some(best) = result.hits.first().filter(|h| h.sources.len() == 1) {
            let placed = consumed_query_len(&best.sources[0]);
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

    fn offer_affine(
        &mut self,
        q: &Query,
        ctx: MapperRunContext<'_>,
        evidence: Option<FragmentEvidenceView<'_, '_>>,
        origin: AffineOrigin,
        (profile, h): (&banded_sw::Profile, &Hit),
        result: &mut Choices,
    ) {
        let reference = ctx.reference;
        let query = &q.arms[origin.idx].read;
        let mut offer = |hit: &Hit| {
            // Full neutral diagonals in both chemistries already belong to
            // the geometric join, even outside the materialized shortlist.
            if q.separated
                && ctx.mode == AnalysisMode::Meth
                && hit.read == (0..q.raw.len())
                && hit.reference.start as i64 == origin.start
                && hit.ops.iter().all(|op| *op == MATCH)
            {
                return;
            }
            let (score, delta) = hit_scores(ctx, query, hit);
            let same = origin.same_diagonal(hit);
            // A clip and the full path must compete in the same chemistry
            // and on the same observations. Search points only gate entry.
            let mut submit = |arm, search_score| {
                if search_score < 24 {
                    return;
                }
                let Some(source) = q.hit_source(reference, arm, hit) else {
                    return;
                };
                let sources = vec![source];
                let actual = evidence.map_or(search_score, |e| fragment::score(ctx, e, &sources));
                if same {
                    let diagonal = if ctx.mode == AnalysisMode::Meth {
                        let read = &q.arms.iter().find(|a| a.read.arm == arm).unwrap().read;
                        match read.verify(reference, origin.start, u32::MAX) {
                            Outcome::Complete(ev) => {
                                residual::neutral_score(read, origin.start, &ev, reference)
                            }
                            _ => i32::MIN,
                        }
                    } else {
                        origin.diagonal
                    };
                    if diagonal >= 24 {
                        let full = evidence.map_or(diagonal, |e| {
                            let s = q
                                .source(reference, arm, origin.start as u64, 0..q.raw.len(), &[])
                                .unwrap();
                            fragment::score(ctx, e, &[s])
                        });
                        if actual <= full {
                            return;
                        }
                    }
                }
                result.offer(actual, sources);
            };
            if ctx.mode == AnalysisMode::Meth {
                submit(
                    Arm {
                        chemistry: opposite(query.arm.chemistry),
                        ..query.arm
                    },
                    score + delta,
                );
            }
            submit(query.arm, score);
            if !q.separated && result.hits.len() > 2 * witnesses() {
                result.rank(ctx.reference);
            }
        };
        offer(h);
        if let Some(other) =
            banded_sw::alternate_start(reference, query, h, profile, &mut self.corridor.scratch)
        {
            offer(&other);
        }
    }

    fn resolve_into(
        q: &Query,
        ctx: MapperRunContext<'_>,
        evidence: Option<FragmentEvidenceView<'_, '_>>,
        diags: &[Diagonal<'_>],
        discordant: bool,
        result: &mut Choices,
    ) {
        let reference = ctx.reference;
        let resolved =
            residual::resolve(reference, ctx.mode, diags, discordant, &mut result.blocked);
        for r in resolved {
            debug_assert_eq!(r.class == residual::Class::Split, r.pieces.len() >= 2);
            let flipped = (ctx.mode == AnalysisMode::Meth && !discordant).then(|| {
                // Both arms must switch together to preserve XR.
                r.pieces.iter().fold(r.score, |score, (arm, h)| {
                    let d = diags.iter().find(|d| d.query.arm == *arm).unwrap();
                    score + residual::opposite_delta(d.query, h, reference)
                })
            });
            if q.separated && !discordant && result.hits.len() >= 2 * witnesses() {
                if result.pending.is_empty() {
                    result.pending.reserve_exact(residual::limit());
                }
                result.pending.push((r, flipped));
            } else {
                Self::offer_resolution(q, ctx, evidence, r, flipped, result);
            }
        }
    }

    fn offer_resolution(
        q: &Query,
        ctx: MapperRunContext<'_>,
        evidence: Option<FragmentEvidenceView<'_, '_>>,
        r: residual::Resolution,
        flipped: Option<i32>,
        result: &mut Choices,
    ) {
        let sources: Option<Vec<_>> = r
            .pieces
            .iter()
            .map(|(arm, h)| q.hit_source(ctx.reference, *arm, h))
            .collect();
        if let Some(sources) = sources {
            if let Some(score) = flipped.filter(|&s| s >= 24) {
                let mut other = sources.clone();
                for s in &mut other {
                    s.chemistry = opposite(s.chemistry);
                }
                result.offer_path(ctx, evidence, score, other);
            }
            result.offer_path(ctx, evidence, r.score, sources);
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
        let role = if first { ReadRole::R1 } else { ReadRole::R2 };
        let n = q.raw.len();
        // A retained affine leader may span the entire read. A second
        // outer flank can still pair with a locally verified inner arm.
        let end = q.raw[if first { n - 1 } else { 0 }][role.index()].unwrap() as u64 + 1;
        let Some(extra) = found.hits.iter().find_map(|h| {
            let main = if first {
                h.sources.first()?
            } else {
                h.sources.last()?
            };
            let last = main.read_ranges(role).map(|(_, r)| r.end).max()?;
            let extra = end.saturating_sub(last) as usize;
            (extra >= residual::MIN_LOCAL_ARM && extra + residual::MIN_LOCAL_ARM <= n)
                .then_some(extra)
        }) else {
            return false;
        };
        let r = if first { n - extra..n } else { 0..extra };
        let arm = source_arm(anchor);
        // The candidate here is only the clipped tail. Its projected
        // start at the gap limit differs from that of the whole read.
        let contig = &ctx.reference.contigs()[anchor.contig_id as usize];
        let pos = contig.base_offset
            + corridor_start(inward_edge(anchor, first), extra, contig.base_length);
        let sub = prepare_query(arm, &q.bases[r.clone()], &q.phred[r.clone()], &COSTS);
        let index = search_index(ctx, arm);
        let hits = self
            .corridor
            .rescue(ctx.reference, index, &sub, pos, gap, None);
        if hits.is_empty() {
            return false;
        }
        let prepare = |arm| q.arms.iter().find(|a| a.read.arm == arm).map(|a| &a.read);
        let Some(query) = prepare(arm) else {
            return false;
        };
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
                    query,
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
        // Re-use the same local arm for every competing outer copy.
        // Discounting the junction for the leader alone would manufacture
        // a margin equal to the difference in opening costs.
        for other in &found.hits {
            let outer = if first {
                &other.sources[0]
            } else {
                other.sources.last().unwrap()
            };
            let Some(primary) = prepare(source_arm(outer)) else {
                continue;
            };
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
            if diags
                .iter()
                .any(|d| !d.local && d.projected_start == start && d.query.arm == primary.arm)
            {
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
        Self::resolve_into(q, ctx, None, &diags, true, &mut local);
        let mut rescued = false;
        found.blocked |= local.blocked;
        for h in local.hits {
            if h.sources.len() == 2
                && if first {
                    agreement(&h.sources[1], anchor, gap)
                } else {
                    agreement(anchor, &h.sources[0], gap)
                }
            {
                found.store(h, mate_limit(), true);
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
        let Some(anchor) = mate.hits.first().map(|p| {
            if first {
                &p.sources[0]
            } else {
                p.sources.last().unwrap()
            }
        }) else {
            return false;
        };
        let (before, edge) = inward_edge(anchor, first);
        let c = &ctx.reference.contigs()[anchor.contig_id as usize];
        let start = corridor_start((before, edge), q.raw.len(), c.base_length);
        let mut rescued = self.local_split(q, found, ctx, first, anchor, gap);
        let mut local = vec![];
        for a in &q.arms {
            let arm = a.read.arm;
            if arm != source_arm(anchor) {
                continue;
            }
            let query = &a.read;
            let index = search_index(ctx, arm);
            if found.unseen.is_some() || a.continued > 0 {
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
                    query,
                    c.base_offset + edge,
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
            let hits = self.corridor.rescue(
                ctx.reference,
                index,
                query,
                c.base_offset + start,
                gap,
                Some(before),
            );
            for h in hits {
                let score = hit_scores(ctx, query, h).0;
                if score < 24 {
                    continue;
                }
                if let Some(source) = q.hit_source(ctx.reference, arm, h)
                    && if first {
                        agreement(&source, anchor, gap)
                    } else {
                        agreement(anchor, &source, gap)
                    }
                {
                    rescued |= found.offer_rescue(score, source, first);
                }
            }
        }
        // Local copies remain eligible even below the global rank cutoff.
        for (score, source) in local {
            rescued |= found.offer_rescue(score, source, first);
        }
        found
            .hits
            .sort_by(|a, b| emit::compare(ctx.reference, a, b));
        rescued
    }

    fn place_single(
        &mut self,
        q: &mut Query,
        ctx: MapperRunContext<'_>,
        events: &mut Events,
        evidence: FragmentEvidenceView<'_, '_>,
    ) -> SearchResult<Choices> {
        q.extend_alone(ctx)?;
        let Some(joint) = &q.joint else {
            return self.place(q, ctx, events);
        };
        let mut choices = self.place_with_evidence(q, ctx, events, Some(evidence))?;
        let best = choices.hits.first().map(|h| h.score);
        if q.arms.iter().any(|a| a.decision.capped)
            && choices
                .hits
                .get(1)
                .is_none_or(|h| best.unwrap() - h.score >= MARGIN)
        {
            let loss = best.map_or(q.perfect(), |s| joint.perfect() - s);
            let spent = q.arms.iter().map(|s| s.continued).sum::<usize>();
            let mut allowance = (4 * continuation_budget()).saturating_sub(spent);
            let mut quota = 2 * arm_budget();
            if q.refine(
                ctx,
                [loss + STABLE, loss + MARGIN],
                loss + STABLE,
                false,
                &mut allowance,
                &mut quota,
            )? == Refinement::AddedCandidates
            {
                let fresh = self.place_with_evidence(q, ctx, events, Some(evidence))?;
                choices.augment(fresh, q, ctx.reference);
            }
        }
        choices.bound_consensus(q, ctx, evidence);
        choices.bound_split_pieces(q, ctx);
        Ok(choices)
    }

    fn consensus(
        &mut self,
        job: &Job<'_>,
        [a, b]: [&Choices; 2],
        ctx: MapperRunContext<'_>,
        events: &mut Events,
        paths: &mut Paths,
    ) -> SearchResult<()> {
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
            // Raw qualities and the enabled arm set are fixed by this
            // job. Even at equal lengths a changed trim mask needs a
            // separate search. The earlier result remains in competition.
            let inferred = job.interpretation.with_reference_length(length);
            if !paths.visit(Insert::new(job.raw, &inferred).unwrap()) {
                return Ok(());
            }
            let mut merged = Job::new(job.raw, inferred);
            if merged.parts.len() == 1 && merged.parts[0].joint.is_some() {
                self.search(std::slice::from_mut(&mut merged), ctx)?;
                let joint = self.place_single(
                    &mut merged.parts[0],
                    ctx,
                    events,
                    FragmentEvidenceView::new(job.raw, &job.interpretation),
                )?;
                paths.record(joint, &job.parts, ctx.reference);
            }
        }
        Ok(())
    }

    fn solve(
        &mut self,
        job: &mut Job<'_>,
        ctx: MapperRunContext<'_>,
        gap: u64,
        events: &mut Events,
        paths: Option<Paths>,
    ) -> SearchResult<Choices> {
        let mut paths = paths.unwrap_or_default();
        let Some((q1, rest)) = job.parts.split_first_mut() else {
            return Ok(paths.finish(Choices::default(), ctx.reference));
        };
        let Some(q2) = rest.first_mut() else {
            let open = job.open.unwrap_or(job.interpretation);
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
                a.rank(ctx.reference);
            }
            if q1.joint.is_none() {
                a.bound_split_pieces(q1, ctx);
            }
            return Ok(paths.finish(a, ctx.reference));
        };
        let mut budget = postings::coordinate([q1, q2], ctx, gap)?;
        // When both reads span the entire insert, pairing different copies
        // cannot explain a conflicting base as two independent observations.
        // Keep such pairs as discordant alternatives to the shared path.
        let coextensive = ctx.mode == AnalysisMode::Dna
            && paths
                .found
                .reference_length
                .or(job.interpretation.length())
                .is_some_and(|length| {
                    let mask =
                        FragmentEvidenceView::new(job.raw, &job.interpretation).mapping_mask();
                    ReadRole::ALL
                        .into_iter()
                        .all(|role| mask.range(role).end == length as u64)
                });
        // coordinate consumes the affordable runs for both mates, including
        // pending keys. Only refinement may spend the remaining credit.
        let mut placements = [self.place(q1, ctx, events)?, self.place(q2, ctx, events)?];
        let mut scanned: [Vec<Scan>; 2] = [Vec::new(), Vec::new()];
        let mut quota = 2 * arm_budget();
        // Each restart closes a trace, visits a new window, changes a
        // key proof or consumes a posting suffix. Always reprice.
        let (concordant, anchored_a, anchored_b, pricing, affine_bounds) = loop {
            // Merging only updates paths. The independent leaders cannot
            // change until a trace, posting, or rescue adds a candidate.
            self.consensus(job, placements.each_ref(), ctx, events, &mut paths)?;
            let pricing = placements.iter().all(|c| !c.hits.is_empty()).then(|| {
                job.price_pairs(
                    ctx,
                    gap,
                    coextensive,
                    placements.each_mut(),
                    &mut paths,
                    &mut self.pairs,
                )
            });
            let Some(affine_bounds) = self.close_affine(
                job,
                &mut placements,
                ctx,
                gap,
                pricing.as_ref(),
                paths.found.hits.first().map(|h| h.score),
            ) else {
                continue;
            };
            if pricing.is_some()
                && quota != 0
                && placements.iter().zip(&job.parts).any(|(p, q)| {
                    p.unseen.is_some()
                        && q.arms
                            .iter()
                            .any(|s| s.decision.capped && !s.decision.overflow)
                })
                && self.refine_pair(
                    job,
                    &mut placements,
                    ctx,
                    events,
                    &paths.found,
                    [&mut budget, &mut quota],
                )?
            {
                continue;
            }
            let [a, b] = &mut placements;
            let (q1, q2) = (&job.parts[0], &job.parts[1]);
            let concordant = a
                .hits
                .first()
                .zip(b.hits.first())
                .is_some_and(|(l, r)| adjacent(l, r, gap));
            let try_a = a.needs_rescue(q1, concordant);
            let try_b = b.needs_rescue(q2, concordant);
            // Coverage belongs to this exact side, chemistry, contig
            // and inner endpoint. A retry cannot invalidate old hits.
            let scope = |mate: &Choices, first: bool| {
                let h = mate.hits.first()?;
                let anchor = if first {
                    &h.sources[0]
                } else {
                    h.sources.last()?
                };
                let (_, edge) = inward_edge(anchor, first);
                Some((anchor.contig_id, source_arm(anchor), edge))
            };
            let anchored_a = try_a && b.clear_lead() && q1.raw.len() <= MAX_BASES;
            let anchored_b = try_b && a.clear_lead() && q2.raw.len() <= MAX_BASES;
            // The job fixes gap, lengths and mapping masks. The two lists
            // distinguish mate and direction. Restore only this window's proof.
            let mut restarted = false;
            for (i, anchored) in [anchored_a, anchored_b].into_iter().enumerate() {
                let (target, mate) = if i == 0 {
                    (&mut *a, &*b)
                } else {
                    (&mut *b, &*a)
                };
                target.best_overlap = None;
                if !anchored {
                    continue;
                }
                let key = scope(mate, i == 0).unwrap();
                if let Some((_, overlap)) = scanned[i].iter().find(|(k, _)| *k == key) {
                    target.best_overlap = *overlap;
                    continue;
                }
                events.corridor |= self.rescue(&job.parts[i], target, mate, i == 0, ctx, gap);
                scanned[i].push((key, target.best_overlap));
                target.refresh(&job.parts[i]);
                target.certified = false;
                restarted = true;
                break;
            }
            if restarted {
                continue;
            }
            break (concordant, anchored_a, anchored_b, pricing, affine_bounds);
        };
        let Some(pricing) = pricing else {
            let mut single = Choices::unpaired(placements, &job.parts, affine_bounds, ctx);
            single.retire();
            job.retire_traces();
            return Ok(paths.finish(single, ctx.reference));
        };
        job.retire_traces();
        for choices in &mut placements {
            choices.retire();
        }
        let [mut a, mut b] = placements;
        let (q1, q2) = (&job.parts[0], &job.parts[1]);
        let pairs = &mut self.pairs;
        let pairs::Pricing {
            extra,
            guards_a,
            guards_b,
            discordant,
            discarded,
            unresolved,
            withhold,
        } = pricing;
        for (c, hits) in [&mut a, &mut b].into_iter().zip(extra) {
            c.hits.reserve_exact(hits.len());
            c.hits.extend(hits);
        }
        let evidence = FragmentEvidenceView::new(job.raw, &job.interpretation);
        let global = residual::global_split(ctx.mode, ctx.reference.base_count());
        let mut result = Choices::default();
        let (Reverse(best), li, ri, winner) = pairs[0];
        let local = gap <= crate::mapper::policy::MAX_LOCAL_GAP;
        let mut bounds = geometry::bounds(
            &job.parts,
            [&a, &b],
            [anchored_a && local, anchored_b && local],
            paths.covered,
            ctx,
            discordant,
            [&paths.found, &a, &b]
                .into_iter()
                .filter_map(|c| c.hits.first().map(|h| h.score))
                .fold(best, i32::max),
        );
        for (bound, pending) in bounds.iter_mut().zip(affine_bounds) {
            *bound = (*bound).max(pending).max(unresolved);
        }
        // A local repeat can win solely by avoiding the discordance
        // penalty. The corridor is conditional on an anchor. It cannot
        // independently refute a better alignment outside that corridor.
        if winner != PairKind::Discordant && ctx.mode != AnalysisMode::Dna {
            for (bound, (choices, index)) in bounds.iter_mut().zip([(&a, li), (&b, ri)]) {
                // A fully observed shared junction pays the global opening
                // and carries evidence from both ends on the same path.
                // It never receives the local corridor discount.
                if choices.hits[index].score < choices.hits[0].score
                    && !(choices.hits[index].sources.len() > 1 && winner == PairKind::Shared)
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
        for &(Reverse(score), i, j, kind) in pairs.iter() {
            let mut scoped = bounds;
            if let Some(tail) = &discarded {
                for (bound, limit) in scoped.iter_mut().zip(tail.excluding(i, j)) {
                    *bound = (*bound).max(limit);
                }
            }
            let (left, right) = (&a.hits[i], &b.hits[j]);
            let shared = kind == PairKind::Shared;
            let mut sources = if shared {
                // Reconstruct only retained shared paths, on the unguarded mates.
                job.merge(left, right).expect("priced shared path").1
            } else {
                let mut sources = left.sources.clone();
                if guards_a[i] {
                    guard_inner(&mut sources[0], ReadRole::R1);
                }
                let mut tail = right.sources.clone();
                if guards_b[j] {
                    guard_inner(&mut tail[0], ReadRole::R2);
                }
                let mut tail = tail.into_iter();
                if kind == PairKind::Adjacent {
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
            for (m, role, k, guarded) in [
                (0, ReadRole::R1, i, guards_a[i]),
                (1, ReadRole::R2, j, guards_b[j]),
            ] {
                if withhold[m][k] && (shared || !guarded) {
                    withhold_inner(&mut sources, role);
                }
            }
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
                    let open = if kind != PairKind::Discordant {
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
            result.store(
                Hypothesis {
                    score,
                    sources,
                    // Keep these per mate even if a split source spans both.
                    unseen: Some(scoped),
                    split_bounds,
                },
                fragment_limit(),
                false,
            );
        }
        // A single mate has no second origin or clip opening for its
        // missing partner. Keep its other witnesses if it can win.
        result.blocked |= a.blocked || b.blocked;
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
            for h in single.hits {
                result.store(h, fragment_limit(), false);
            }
        }
        result
            .hits
            .sort_by(|a, b| emit::compare(ctx.reference, a, b));
        result.certified = certified && result.clear_lead();
        let mut result = paths.finish(result, ctx.reference);
        if let Some(best) = result.hits.first() {
            result.reference_length = best.overlap_length().or(result.reference_length);
        }
        result.certified &= result.clear_lead() && !result.blocked;
        Ok(result)
    }

    // Direct and provisional overlaps compete with separated reads on
    // the same Open observations. Adapter-confirmed ends are immutable.
    fn resolve_fragment(
        &mut self,
        job: &mut Job<'_>,
        ctx: MapperRunContext<'_>,
        gap: u64,
        events: &mut Events,
    ) -> SearchResult<(Choices, bool)> {
        let result = self.solve(job, ctx, gap, events, None)?;
        let Some(open) = job.open else {
            return Ok((result, false));
        };
        let dna = ctx.mode == AnalysisMode::Dna;
        let q = &job.parts[0];
        let best = result.hits.first();
        let clear = result.clear_lead();
        let aligned = best.is_some_and(|h| {
            let [s] = h.sources.as_slice() else {
                return false;
            };
            consumed_query_len(s) + residual::MIN_LOCAL_ARM > q.raw.len()
        });
        let limited = dna && aligned && clear && !result.certified;
        let shortened = job.raw.reads().any(|r| r.sequence().len() > q.raw.len());
        let uncertain = !result.certified && (!clear || !aligned);
        // A gap can explain a false overlap without excluding a clean
        // separated insert. Keep the raw-score ceiling for both assays.
        let gapped = !result.certified
            && best.is_some_and(|h| {
                h.sources
                    .iter()
                    .flat_map(|s| &s.intervals)
                    .any(|r| !r.is_match())
            });
        let costly = best.is_some_and(|h| {
            q.joint.as_ref().is_some_and(|j| {
                j.perfect() - h.score
                    >= residual::global_split(ctx.mode, ctx.reference.base_count())
            })
        });
        let masked = limited
            && job
                .raw
                .reads()
                .any(|r| r.sequence().iter().any(|b| b.eq_ignore_ascii_case(&b'N')));
        let can_improve =
            || best.is_none_or(|h| i64::from(h.score) < reopen_ceiling(job.raw, &open, dna));
        let reopen = masked
            || (uncertain && dna)
            || ((uncertain || gapped || shortened || costly) && can_improve());
        // Both plans have exactly the same Open masks. Submit their union
        // once, retaining verified alternate starts even on a full reopen.
        let alternate = job.alternate(open, &result, ctx, gap);
        let Some(mut retry) = alternate.or_else(|| reopen.then(|| Job::new(job.raw, open))) else {
            return Ok((result, limited));
        };
        events.reopen = true;
        #[cfg(feature = "diagnostics")]
        crate::diagnostics::separated_fallback();
        // Keep the original nominations for reporting if the overlap wins.
        // Its traceback cache cannot be queried again.
        job.retire_traces();
        self.search(std::slice::from_mut(&mut retry), ctx)?;
        let mut paths = Paths::default();
        let insert = Insert::new(job.raw, &job.interpretation).unwrap();
        let initial = insert.length;
        paths.visit(insert);
        if retry.parts.len() == 2 {
            paths.record(result, &retry.parts, ctx.reference);
        } else {
            paths.found = result;
            paths.found.reference_length = Some(initial);
            paths.found.certified = false;
        }
        let result = self.solve(&mut retry, ctx, gap, events, Some(paths))?;
        if result.reference_length != Some(initial) {
            *job = retry;
        }
        Ok((result, false))
    }

    pub(crate) fn finish<'a>(
        &mut self,
        job: Job<'a>,
        ctx: MapperRunContext<'_>,
        gap: u64,
        events: &mut Events,
    ) -> SearchResult<CapturedFragmentRecord<&'a [u8]>> {
        let dp = self.corridor.dp_calls();
        let mut job = job;
        let (mut result, limited_overlap) = self.resolve_fragment(&mut job, ctx, gap, events)?;
        let mut interpretation = job.interpretation;
        if result.blocked
            && let Some(h) = result.hits.first_mut()
        {
            result.unseen = Some(h.score);
            h.unseen = Some([result.unseen; 2]);
            h.split_bounds.clear();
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
        trace(&job, &result, ctx.reference, evidence.physical_overlap());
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
                        let search = self.arms.iter_mut().find(|s| s.read.arm == arm).unwrap();
                        if search.candidates.iter().any(|c| c.projected_start == start) {
                            continue;
                        }
                        let (state, score) = match query.verify(ctx.reference, start, u32::MAX) {
                            Outcome::Complete(ev) => (State::Scored, -(ev.cost as i32)),
                            _ => (State::OutsideContig, 0),
                        };
                        search.candidates.reserve_exact(1);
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
    if !diag::active() {
        return;
    }
    let mut anchors = Vec::with_capacity(
        job.parts
            .iter()
            .map(|part| {
                part.injected.len() + part.arms.iter().map(|s| s.candidates.len()).sum::<usize>()
            })
            .sum(),
    );
    for part in &job.parts {
        for search in &part.arms {
            diag::words(search.decision.words, search.decision.overflow);
            for c in &search.candidates {
                if part
                    .injected
                    .iter()
                    .any(|a| a.arm == search.read.arm && a.start == c.projected_start)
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
    let relation = |length| {
        if let Some(n) = length {
            format!("overlap:{n}")
        } else if job.raw.reads().len() == 1 {
            "single_end".into()
        } else {
            "separated".into()
        }
    };
    diag::searched([count, if overlap.is_some() { count } else { 0 }, 1]);
    // capture consumes the winner's sources. Apply its stable tie order
    // and identity test here while every source is still available.
    let winner = result
        .hits
        .iter()
        .min_by(|a, b| emit::compare(reference, a, b));
    diag::placement(|| PlacementTrace {
        selected_relation: Some(relation(overlap)),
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
                relation: relation(h.overlap_length()),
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
                        let length = consumed_query_len(s);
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
                        .any(|a| a.read.arm == source_arm(s) && a.decision.rescue.uncertain);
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
                            a.read.arm.orientation == s.orientation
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
            .retain(|s| s.read.arm.orientation == GenomicOrientation::Forward);
        let s = &mut q.arms[0];
        let mut keys = super::super::keys::Keys::default();
        keys.prepare(s.read.arm, &q.bases, &q.phred);
        s.keys = vec![keys.items()[0]];
        s.keys[0].status = Status::CappedRepeat;
        s.defer_fixture(ctx);
        s.decision.capped = true;
        s.decision.certificate.certified = false;
        s.decision.exhausted_cost = 0;
        s.decision.winner = None;
        s.decision.residual = false;
        s.candidates.clear();
        q.extend_alone(ctx).unwrap();
        assert_eq!(q.arms[0].continued, 2);
        let s = &q.arms[0];
        assert_eq!(
            s.candidates.iter().map(|c| c.score).collect::<Vec<_>>(),
            [0, -8]
        );
        assert!(!s.decision.residual);

        // Simulate a stricter previous cutoff. The first pass can store
        // only one competitor. Do not credit or rescan the other posting.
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
            assert_eq!(s.consume(ctx, &plan, 100, &mut quota).unwrap().0, 1);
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
    fn weaker_legal_pairs_leave_room_for_support_in_either_contig_order() {
        let mut weak = TEMPLATE.to_vec();
        weak[5] = crate::output::complement_base(weak[5]);
        for first in [false, true] {
            let dir = tempfile::tempdir().unwrap();
            let root = dir.path().join("idx");
            let fasta = dir.path().join("ref.fa");
            let target = if first { 0 } else { witnesses() };
            let mut genome = Vec::new();
            for i in 0..=witnesses() {
                genome.extend(format!(">copy{i}\n").bytes());
                genome.extend(if i == target { TEMPLATE } else { &weak });
                genome.push(b'\n');
            }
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
            let batch = pair(TEMPLATE, 75, &[]);
            let raw = batch.fragment(0).unwrap();
            let mut job = Job::new(raw, interpreter.interpret(raw));
            Pipeline::default()
                .search(std::slice::from_mut(&mut job), ctx)
                .unwrap();
            let result = Pipeline::default()
                .solve(&mut job, ctx, 50, &mut Events::default(), None)
                .unwrap();
            assert_eq!(result.hits[0].score, 300);
            assert_eq!(result.hits[0].sources[0].contig_id, target as u64);
        }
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
                        end = k.dependency_end() + 1;
                        weight += usize::from(
                            *penalties[k.start()..k.dependency_end()]
                                .iter()
                                .min()
                                .unwrap(),
                        )
                        .min(8);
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
    fn paired_discovery_charges_both_runs_once_in_either_conversion_state() {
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
                q.arms.retain(|s| s.read.arm == arm);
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
            }
            let [left, right] = job.parts.as_mut_slice() else {
                panic!()
            };
            let budget = postings::coordinate([left, right], ctx, 500).unwrap();
            assert_eq!(budget, continuation_budget() - 111 - 71);
            for (q, spent) in job.parts.iter_mut().zip([111, 71]) {
                assert!(pipeline.place(q, ctx, &mut events).unwrap().clear_lead());
                assert_eq!(q.arms[0].continued, spent);
                assert!(q.arms[0].runs.is_empty());
                assert!(!q.arms[0].decision.capped);
                let mut credit = budget;
                assert!(
                    q.refine(ctx, [9; 2], 9, true, &mut credit, &mut arm_budget())
                        .unwrap()
                        == Refinement::Unchanged
                );
                assert_eq!(credit, budget);
                assert_eq!(q.arms[0].continued, spent);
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
                    .retain(|s| s.read.arm.orientation == GenomicOrientation::Forward);
                for s in &mut q.arms {
                    let opposite = s.read.arm.chemistry == ChemistryComparison::G2A;
                    s.candidates.clear();
                    s.decision.capped = !opposite || rival == Some(m);
                    if !s.decision.capped {
                        continue;
                    }
                    let mut keys = super::super::keys::Keys::default();
                    keys.prepare(s.read.arm, &q.bases, &q.phred);
                    s.keys = vec![keys.items()[0]];
                    s.keys[0].status = Status::CappedRepeat;
                    s.defer_fixture(ctx);
                    s.decision.overflow = false;
                    s.decision.certificate.certified = false;
                    s.decision.exhausted_cost = if opposite { 8 } else { MAX_TARGET as i32 };
                    s.candidates.push(Candidate {
                        projected_start: [0, 85][m],
                        arm: s.read.arm,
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
                    if s.read.arm.chemistry == ChemistryComparison::C2T {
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
    fn discordant_rank_is_independent_of_retrieval_multiplicity() {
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
        let batch = pair(TEMPLATE, 75, &[]);
        let raw = batch.fragment(0).unwrap();
        let mut job = Job::new(raw, interpreter.interpret_meth(raw));
        let mut pipeline = Pipeline::default();
        pipeline
            .search(std::slice::from_mut(&mut job), ctx)
            .unwrap();
        let mut expected = None;
        for (capped, count) in [(false, 0), (true, 1), (true, usize::MAX)] {
            let mut events = Events::default();
            let mut ends = [Choices::default(), Choices::default()];
            for (q, end) in job.parts.iter_mut().zip(&mut ends) {
                for arm in &mut q.arms {
                    arm.decision.capped = capped;
                    arm.decision.repeat_count = count;
                }
                *end = pipeline.place(q, ctx, &mut events).unwrap();
            }
            let mut pairs = Vec::new();
            let pricing = job.price_pairs(
                ctx,
                0,
                false,
                ends.each_mut(),
                &mut Paths::default(),
                &mut pairs,
            );
            assert_eq!(
                pricing.discordant,
                -residual::global_split(ctx.mode, reference.base_count())
            );
            assert_eq!(pairs[0].3, PairKind::Discordant);
            assert_eq!(&pairs, expected.get_or_insert_with(|| pairs.clone()));
        }
    }

    #[test]
    fn an_open_retry_includes_verified_alternate_starts() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("idx");
        let fasta = dir.path().join("genome.fa");
        std::fs::write(
            &fasta,
            [b">target\n".as_slice(), &TEMPLATE.repeat(2), b"\n"].concat(),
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
        let batch = pair(TEMPLATE, 115, &[]);
        let raw = batch.fragment(0).unwrap();
        let mut job = Job::new(raw, interpreter.interpret(raw));
        let mut pipeline = Pipeline::default();
        pipeline
            .search(std::slice::from_mut(&mut job), ctx)
            .unwrap();
        let mut events = Events::default();
        let direct = pipeline
            .solve(&mut job, ctx, 500, &mut events, None)
            .unwrap();
        assert!(!direct.clear_lead());
        let alternate = job.alternate(job.open.unwrap(), &direct, ctx, 500).unwrap();
        assert!(alternate.parts.iter().all(|p| p.alternate.is_some()));
        let (result, _) = pipeline
            .resolve_fragment(&mut job, ctx, 500, &mut events)
            .unwrap();
        assert!(events.reopen);
        assert!(result
            .hits
            .iter()
            .any(|h| h.overlap_length().is_none() && h.score == 460));
        assert!(result
            .hits
            .iter()
            .any(|h| h.overlap_length() == Some(TEMPLATE.len()) && h.score == 460));
        assert!(!result.clear_lead());
    }

    #[test]
    fn nondirectional_consensus_rechecks_rescued_leaders_and_distinct_masks() {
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
            mode: AnalysisMode::Meth,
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
        let mut events = Events::default();
        let arm = Arm {
            orientation: GenomicOrientation::Forward,
            chemistry: ChemistryComparison::C2T,
        };
        let mut ends = [Choices::default(), Choices::default()];
        let mut paths = Paths::default();
        for m in 0..2 {
            pipeline
                .consensus(&job, ends.each_ref(), ctx, &mut events, &mut paths)
                .unwrap();
            assert!(paths.visited.is_empty());
            let source = job.parts[m]
                .source(&reference, arm, [0, 75][m], 0..85, &[])
                .unwrap();
            assert!(ends[m].offer_rescue(170, source, m == 0));
        }
        for _ in 0..2 {
            pipeline
                .consensus(&job, ends.each_ref(), ctx, &mut events, &mut paths)
                .unwrap();
            assert_eq!(paths.visited.len(), 1);
        }
        let length = TEMPLATE.len();
        assert_eq!(paths.found.reference_length, Some(length));
        assert!(paths.visit(Insert {
            length,
            masks: [1..85, 0..85]
        }));
        assert!(!paths.visit(Insert {
            length,
            masks: [1..85, 0..85]
        }));
        let evidence = FragmentEvidenceView::new(raw, &job.interpretation);
        let (_, mut sources) = job.merge(&ends[0].hits[0], &ends[1].hits[0]).unwrap();
        let expected = fragment::score(ctx, evidence, &sources);
        assert_eq!(paths.shared_score(ctx, evidence, sources.clone()), expected);
        sources[0].intervals[0].op = AlignedOp::Match { certain: false };
        assert_eq!(paths.shared_score(ctx, evidence, sources), expected);
        assert!(paths.shared_scores.is_empty());
        for h in &paths.found.hits {
            assert_eq!(h.score, fragment::score(ctx, evidence, &h.sources));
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
            .find(|s| s.read.arm.orientation == GenomicOrientation::Forward)
            .unwrap();
        // Defer a real run to simulate a mate held at the single-edit clamp.
        let mut keys = super::super::keys::Keys::default();
        keys.prepare(search.read.arm, &q.bases, &q.phred);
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
                    let kind = if i == j {
                        PairKind::Shared
                    } else {
                        PairKind::Discordant
                    };
                    pairs.push((Reverse(((i + 3 * j) % 5) as i32 - 3), i, j, kind));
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

    pub(super) fn pair(
        template: &[u8],
        length: usize,
        errors: &[usize],
    ) -> crate::input::InputBatch {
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
            let q = &mut job.parts[0];
            assert!(!q.arms[0].decision.keyless);
            assert!(q.arms[1].decision.keyless);
            let ceiling = q.joint.as_ref().unwrap().perfect();
            let evidence = FragmentEvidenceView::new(raw, &job.interpretation);
            let result = pipeline
                .place_single(q, ctx, &mut Events::default(), evidence)
                .unwrap();
            assert_eq!(result.hits[0].score == ceiling, perfect);
            assert_eq!(result.unseen, (!perfect).then_some(ceiling));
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
            let result = pipeline
                .solve(&mut job, ctx, 500, &mut events, None)
                .unwrap();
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
            assert_eq!(record.as_record().mapq, if paired { 0 } else { 13 });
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
                    .find(|a| a.read.arm.orientation == GenomicOrientation::Forward)
                    .unwrap()
                    .read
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
                assert!(job.open.is_some());
                assert_eq!(job.parts[0].bases, query);
                pipeline
                    .search(std::slice::from_mut(&mut job), ctx)
                    .unwrap();
                let (result, _) = pipeline
                    .resolve_fragment(&mut job, ctx, 500, &mut events)
                    .unwrap();
                assert!(events.reopen);
                assert!(!result.clear_lead());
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
            assert!(job.parts[0].arms.iter().any(|s| s.loss() == Some(0)));
            let short = pipeline
                .solve(&mut job, ctx, 500, &mut events, None)
                .unwrap();
            assert_eq!(
                short.hits[0].score,
                2 * 160 - 2 * 8 - 2 * residual::CLIP_OPEN
            );
            // A unique exact representative does not resolve the
            // disagreement between the two observations.
            assert!(!short.clear_lead());
            // The observed tails make the two physical placements tie.
            // Select the same digest even if FASTA order is reversed.
            let tied: Vec<_> = short
                .hits
                .iter()
                .take_while(|h| h.score == short.hits[0].score)
                .map(|h| h.sources[0].contig_id)
                .collect();
            assert!(tied.contains(&0) && tied.contains(&1));
            assert_eq!(
                tied[0],
                reference
                    .contigs()
                    .iter()
                    .min_by_key(|c| c.m5)
                    .unwrap()
                    .internal_id
            );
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
            .find(|s| s.read.arm.orientation == GenomicOrientation::Forward)
            .unwrap();
        // Isolate two keys nominating the same set of rival diagonals.
        let mut keys = super::super::keys::Keys::default();
        keys.prepare(search.read.arm, &q.bases, &q.phred);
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
        q.extend_alone(ctx).unwrap();
        let search = q
            .arms
            .iter()
            .find(|s| s.read.arm.orientation == GenomicOrientation::Forward)
            .unwrap();
        assert_eq!(search.candidates.capacity(), capacity);
        assert!(search.candidates.is_empty());
        assert!(!search.decision.capped);
        assert_eq!(search.split_pruned, 3);
        assert!(search
            .keys
            .iter()
            .all(|k| k.status == Status::ExaminedComplete));
        let left = q
            .source(&reference, search.read.arm, 0, 0..100, &[])
            .unwrap();
        let right = q
            .source(&reference, search.read.arm, 200, 100..160, &[])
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
            assert!(job.open.is_some());
            let open = job.open.unwrap();
            assert_eq!(job.parts.len(), 1);
            pipeline
                .search(std::slice::from_mut(&mut job), ctx)
                .unwrap();
            let mut events = Events::default();
            let (result, _) = pipeline
                .resolve_fragment(&mut job, ctx, 500, &mut events)
                .unwrap();
            if clean {
                assert!(!events.reopen);
                assert!(result.clear_lead());
                assert_eq!(job.parts.len(), 1);
                assert_eq!(result.hits[0].score, 2 * 230 - 3 * i32::from(COSTS[18]));
                assert_eq!(pipeline.corridor.dp_calls(), 0);
            } else {
                assert!(events.reopen);
                let mut plain = Job::new(raw, open);
                pipeline
                    .search(std::slice::from_mut(&mut plain), ctx)
                    .unwrap();
                let expected = pipeline
                    .solve(&mut plain, ctx, 500, &mut Events::default(), None)
                    .unwrap();
                assert!(expected.hits.iter().all(|old| result
                    .hits
                    .iter()
                    .any(|h| emit::same_identity(h, old) && h.score >= old.score)));
            }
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
        let prior = pipeline
            .solve(&mut job, ctx, 500, &mut events, None)
            .unwrap();
        let remapped = pipeline
            .solve(&mut open, ctx, 500, &mut events, None)
            .unwrap();
        assert_eq!(remapped.reference_length, Some(TEMPLATE.len()));
        assert_eq!(prior.hits[0].score, remapped.hits[0].score);
        assert_eq!(prior.hits[0].sources, remapped.hits[0].sources);
        assert!(i64::from(prior.hits[0].score) < reopen_ceiling(raw, &open.interpretation, false));
        let mut paths = Paths::default();
        paths.visit(Insert::new(job.raw, &job.interpretation).unwrap());
        paths.record(prior, &open.parts, ctx.reference);
        let prior = pipeline
            .solve(&mut open, ctx, 500, &mut events, Some(paths))
            .unwrap();
        assert_eq!(prior.hits[0].score, remapped.hits[0].score);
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
                let merged = pipeline
                    .solve(&mut job, ctx, 500, &mut Events::default(), None)
                    .unwrap();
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
    fn pricing_guards_match_the_emitted_endpoints() {
        for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
            let arm = Arm {
                orientation,
                chemistry: ChemistryComparison::Dna,
            };
            let source = |start, role: ReadRole| {
                let mut raw = [None; 2];
                raw[role.index()] = Some(if orientation.reverses(role) { 29 } else { 0 });
                emit::source(
                    0,
                    arm,
                    vec![AlignedInterval {
                        op: MATCH,
                        length: 30,
                        read_start: raw,
                        reference_start: start,
                    }],
                )
            };
            for start in 120..=145 {
                let [a, b] = if orientation == GenomicOrientation::Forward {
                    [100, start]
                } else {
                    [start, 100]
                };
                let left = source(a, ReadRole::R1);
                let right = source(b, ReadRole::R2);
                for guards in [[false, false], [true, false], [false, true], [true, true]] {
                    let (mut l, mut r) = (left.clone(), right.clone());
                    if guards[0] {
                        guard_inner(&mut l, ReadRole::R1);
                    }
                    if guards[1] {
                        guard_inner(&mut r, ReadRole::R2);
                    }
                    for gap in [0, 1, 10] {
                        assert_eq!(
                            guarded_agreement(&left, &right, gap, guards),
                            agreement(&l, &r, gap)
                        );
                    }
                }
            }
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
