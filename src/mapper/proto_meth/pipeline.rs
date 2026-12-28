//! Search by chemistry, then resolve in input order. Ring scores are
//! relative to a perfect query so different lengths share a pass.
use super::candidates::{Candidate, State};
use super::certificate::Model;
use super::corridor::{Corridor, Hit};
use super::emit::{self, Hypothesis};
use super::residual::{self, Diagonal};
use super::ring::{Config, Decision, Ring};
use super::stats::Events;
use super::verify::{Outcome, Prepared};
use super::{Arm, GenomicOrientation, Penalties, MAX_BASES};
use crate::fragment::{FragmentEvidenceView, FragmentInterpretation};
use crate::fragment_record::{
    AlignedInterval, AlignedOp, AlignedSource, AnalysisMode, CapturedFragmentRecord,
    ChemistryComparison,
};
use crate::input::{FragmentView, ReadRole};
#[cfg(feature = "diagnostics")]
use crate::mapper::align::{ComparisonPolicy, MethConversion};
use crate::mapper::runtime::MapperRunContext;
use crate::reference::CanonicalReference;
use std::ops::Range;

const MARGIN: i32 = 6;
const MATCH: AlignedOp = AlignedOp::Match { certain: true };
const CONFIG: Config = Config {
    model: Model {
        perfect_score: 0,
        max_mate_bonus: 0,
        min_open_cost: 8,
        threshold: MARGIN as u32,
    },
    repeat_cap: 64,
    probe_budget: 512,
    candidate_cap: 128,
    high_q: 20,
    neutral: false,
    isolated_errors: 2,
};
const COSTS: Penalties = {
    let mut out = [8; 256];
    let mut q = 0;
    while q < 30 {
        out[q] = 2 + q as u8 / 5;
        q += 1;
    }
    out
};

type Raw = [Option<u32>; 2];
#[derive(Default)]
struct Query {
    bases: Vec<u8>,
    phred: Vec<u8>,
    raw: Vec<Raw>,
    arms: Vec<Search>,
}
struct Search {
    arm: Arm,
    decision: Decision,
    candidates: Vec<Candidate>,
}

impl Search {
    // A capped run occasionally suppresses a well-supported placement even
    // when its entire continuation fits in a modest scratch buffer. Finish
    // it only if we can examine *every* posting. Keep the ordinary cap for
    // single reads, where there is no independent physical evidence.
    fn complete_repeats(&mut self, query: &Prepared, ctx: MapperRunContext<'_>) {
        let index = ctx
            .index
            .iter()
            .find(|s| s.space() == self.arm.space())
            .unwrap()
            .meth()
            .unwrap();
        let mut keys = super::keys::Keys::default();
        keys.prepare(self.arm, query.bases(), query.quality());
        let mut starts = Vec::new();
        for key in keys.items() {
            let run = index.isolate_tag_range(
                index.bucket_range(key.permuted()),
                index.tag(key.permuted()),
            );
            if run.len() + starts.len() > 1024 {
                return;
            }
            starts.extend(
                index
                    .iter_coords(run)
                    .map(|x| x as i64 - key.start() as i64),
            );
        }
        starts.sort_unstable();
        starts.dedup();
        let mut extra = Vec::new();
        let max_loss = 2 * query.bases().len() as u32 - 24;
        for start in starts {
            if self.candidates.iter().any(|c| c.projected_start == start) {
                continue;
            }
            if let Outcome::Complete(ev) = query.verify(ctx.reference, start, max_loss, false) {
                extra.push(Candidate {
                    projected_start: start,
                    arm: self.arm,
                    score: -(ev.cost as i32),
                    state: State::Scored,
                    trim: 0,
                });
            }
        }
        extra.sort_unstable_by_key(|c| (std::cmp::Reverse(c.score), c.projected_start));
        // Include the first discarded rival in Choices::rank.
        self.candidates.extend(extra.into_iter().take(17));
        self.decision.capped = false;
        self.decision.overflow = false;
        self.decision.rescue = Default::default();
    }
}

impl Query {
    fn push(&mut self, evidence: FragmentEvidenceView<'_, '_>, raw: Raw) {
        let mut best = None;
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
                best = Some((rank, b));
            }
        }
        let ((_, q, _), b) = best.unwrap();
        self.raw.push(raw);
        self.bases.push(b);
        self.phred.push(q);
    }
    fn prepare(&self, arm: Arm) -> Prepared {
        Prepared::new(arm, &self.bases, &self.phred, &COSTS)
    }
    fn perfect(&self) -> i32 {
        2 * self.bases.len() as i32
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
    parts: Vec<Query>,
    unsupported: bool,
}

impl<'a> Job<'a> {
    pub(crate) fn new(raw: FragmentView<'a>, interpretation: FragmentInterpretation) -> Self {
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        let mut parts = Vec::new();
        let mut unsupported = false;
        let mask = evidence.trim_mask(evidence.physical_overlap());
        if evidence.physical_overlap().is_some() {
            let mut merged = Query::default();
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
                if previous.is_some_and(|p| p + 1 != pos) || merged.raw.len() == MAX_BASES {
                    unsupported = true;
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
                if range.end - range.start > MAX_BASES as u64 {
                    unsupported = true;
                    break;
                }
                let mut part = Query::default();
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
                parts.push(part);
            }
        }
        Self {
            raw,
            interpretation,
            parts,
            unsupported,
        }
    }
}

#[derive(Default)]
pub(crate) struct Pipeline {
    ring: Ring,
    corridor: Corridor,
}

impl Pipeline {
    pub(crate) fn search(&mut self, jobs: &mut [Job<'_>], ctx: MapperRunContext<'_>) {
        let mut reads = Vec::with_capacity(jobs.len() * 2);
        let mut ids = Vec::with_capacity(jobs.len() * 2);
        for &comparison in ctx.mode.comparisons() {
            let chemistry = crate::mapper::finalizer::chemistry_comparison(comparison);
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
                for (i, job) in jobs.iter().enumerate().filter(|(_, j)| !j.unsupported) {
                    for (m, q) in job.parts.iter().enumerate() {
                        ids.push((i, m));
                        reads.push(q.prepare(arm));
                    }
                }
                let mut config = CONFIG;
                config.neutral = ctx.mode == AnalysisMode::Meth;
                if ctx.mode == AnalysisMode::Dna {
                    config.repeat_cap = config.candidate_cap;
                }
                self.ring.run(
                    index,
                    ctx.reference,
                    &reads,
                    config,
                    |k, table, decision| {
                        let (i, m) = ids[k];
                        jobs[i].parts[m].arms.push(Search {
                            arm,
                            decision,
                            candidates: table.iter().copied().collect(),
                        });
                    },
                );
            }
        }
        if ctx.mode != AnalysisMode::Meth {
            for job in jobs
                .iter_mut()
                .filter(|j| j.raw.reads().len() == 2 && !j.unsupported)
            {
                for q in &mut job.parts {
                    let loss = q
                        .arms
                        .iter()
                        .flat_map(|s| s.candidates.iter())
                        .filter(|c| c.state == State::Scored)
                        .map(|c| -c.score)
                        .min()
                        .unwrap_or(q.perfect());
                    for search in &mut q.arms {
                        let d = search.decision;
                        if d.capped
                            && !d.overflow
                            && loss <= 8
                            && !d.certificate.certified
                            && d.exhausted_cost <= loss + 8
                        {
                            let query = Prepared::new(search.arm, &q.bases, &q.phred, &COSTS);
                            search.complete_repeats(&query, ctx);
                        }
                    }
                }
            }
        }
    }
}

// The upper bound here applies to the finite continuation of an arm after
// all keys have been visited. It is independent of the early-exit proof.
#[derive(Default)]
struct Choices {
    hits: Vec<Hypothesis>,
    unseen: Option<i32>,
    certified: bool,
    copies: usize,
    uncertain_tail: bool,
    reference_length: Option<usize>,
}

impl Choices {
    fn offer(&mut self, score: i32, sources: Vec<AlignedSource>) {
        if score < 24 || sources.is_empty() {
            return;
        }
        if let Some(same) = self.hits.iter_mut().find(|p| p.sources == sources) {
            same.score = same.score.max(score);
        } else {
            self.hits.push(Hypothesis {
                score,
                sources,
                unseen: vec![],
            });
        }
    }
    fn rank(&mut self) {
        self.hits.sort_by_key(|h| std::cmp::Reverse(h.score));
        if self.hits.len() > 16 {
            self.unseen = self.unseen.max(Some(self.hits[16].score));
            self.hits.truncate(16);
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

fn hit_score(ctx: MapperRunContext<'_>, query: &Prepared, hit: &Hit) -> i32 {
    let score = if ctx.mode == AnalysisMode::Meth {
        residual::neutral_hit(query, hit, ctx.reference)
    } else {
        hit.score
    };
    score - residual::clip_cost(hit, query.bases().len())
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

fn guard_inner(p: &mut Hypothesis, role: ReadRole) {
    let s = &mut p.sources[0];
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
        y.reference_start as i64 - x.reference_start as i64
    } else {
        x.reference_start as i64 - y.reference_start as i64
    } + i64::from(x.read_start[0]?)
        + i64::from(y.read_start[1]?)
        + 1;
    (length >= 20 && length <= MAX_BASES as i64).then_some(length as usize)
}

fn adjacent(a: &Hypothesis, b: &Hypothesis, gap: u64) -> bool {
    agreement(a.sources.last().unwrap(), &b.sources[0], gap)
}

impl Pipeline {
    fn place(&mut self, q: &Query, ctx: MapperRunContext<'_>, events: &mut Events) -> Choices {
        let mut result = Choices::default();
        let reference = ctx.reference;
        let n = q.bases.len();
        let mut seeds = Vec::new();
        let mut strongest = None;
        let mut any_proof = false;
        let mut min_loss = i32::MAX;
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
            let prepared = (ctx.mode == AnalysisMode::Meth && !search.candidates.is_empty())
                .then(|| q.prepare(search.arm));
            // A converted CpG can destroy every seed of the other
            // chemistry. Score that arm at the observed diagonal too.
            let other = prepared.as_ref().map(|_| {
                q.prepare(Arm {
                    orientation: search.arm.orientation,
                    chemistry: match search.arm.chemistry {
                        ChemistryComparison::Dna => unreachable!(),
                        ChemistryComparison::C2T => ChemistryComparison::G2A,
                        ChemistryComparison::G2A => ChemistryComparison::C2T,
                    },
                })
            });
            for c in &search.candidates {
                let mut score = i32::MIN;
                if c.state == State::Scored {
                    score = q.perfect() + c.score;
                }
                if let Some(p) = &prepared
                    && c.state != State::OutsideContig
                    && let Outcome::Complete(e) =
                        p.verify(reference, c.projected_start, u32::MAX, true)
                {
                    score = residual::neutral_score(p, c.projected_start, &e, reference);
                    if let Some(other) = &other
                        && let Outcome::Complete(other_ev) =
                            other.verify(reference, c.projected_start, u32::MAX, true)
                    {
                        let competing =
                            residual::neutral_score(other, c.projected_start, &other_ev, reference);
                        if competing >= 24
                            && let Some(source) =
                                q.source(reference, other.arm, c.projected_start as u64, 0..n, &[])
                        {
                            result.offer(competing, vec![source]);
                        }
                    }
                }
                if score >= 24
                    && let Some(source) = q.source(
                        reference,
                        search.arm,
                        c.projected_start as u64 + u64::from(c.trim.max(0) as u8),
                        usize::from(c.trim.max(0) as u8)..n - usize::from((-c.trim).max(0) as u8),
                        &[],
                    )
                {
                    result.offer(score, vec![source]);
                }
                if c.state == State::Scored && strongest.is_none_or(|(prior, _)| score > prior) {
                    strongest = Some((score, d.residual));
                    any_proof = d.certificate.certified;
                }
                seeds.push((index, c.projected_start, score));
            }
        }
        result.rank();
        // One distinguishing high-quality base can break many overlapping
        // keys. Require evidence beyond a single edit before trusting an
        // incomplete search, even if the observed winner itself has errors.
        if let (Some(best), Some(bound)) = (result.hits.first(), result.unseen.as_mut())
            && best.score - *bound <= 8
        {
            *bound = (*bound).max(best.score - MARGIN + 1);
        }
        let high = strongest.is_none_or(|(_, high)| high);
        // With no pending or capped runs, both chemistries have been
        // rescored at every discovered diagonal. A clean neutral winner
        // can now bypass the residual solver even if its own arm needed
        // every probe to rule out CpG refunds.
        let neutral_complete = ctx.mode == AnalysisMode::Meth
            && !high
            && q.arms
                .iter()
                .all(|a| !a.decision.overflow && !a.decision.capped)
            && strongest.is_some_and(|(score, _)| score == q.perfect());
        result.certified = (any_proof || neutral_complete)
            && result.clear_lead()
            && strongest.is_some_and(|(score, _)| score >= q.perfect() - min_loss + MARGIN);
        if !high || seeds.is_empty() {
            return result;
        }
        // An isolated substitution cannot pay for a gap plus a lost match.
        // Keep both flanks when a long high-quality residual can hide a split.
        let best = strongest.map_or(i32::MIN, |x| x.0);
        if best == q.perfect() {
            return result;
        }
        seeds.sort_by_key(|s| std::cmp::Reverse(s.2));
        let prepared: Vec<_> = q.arms.iter().map(|s| q.prepare(s.arm)).collect();
        let mut finalists = Vec::new();
        for &(idx, start, score) in seeds.iter().take(12) {
            let query = &prepared[idx];
            let search = &q.arms[idx];
            let evidence = match search.decision.winner {
                Some((x, ev)) if x == start => Some(ev),
                _ => match query.verify(reference, start, u32::MAX, true) {
                    Outcome::Complete(ev) => Some(ev),
                    _ => None,
                },
            };
            if best > q.perfect() - 16 && score < best - 24 {
                continue;
            }
            let hit = if best <= q.perfect() - 16 || evidence.is_none() {
                self.corridor.align(reference, query, start)
            } else {
                None
            };
            if let Some(h) = &hit
                && (h.read.len() == n || residual::valid_hit(query, h, reference))
                && let Some(s) = q.source(
                    reference,
                    query.arm,
                    h.reference.start,
                    h.read.clone(),
                    &h.ops,
                )
            {
                result.offer(hit_score(ctx, query, h), vec![s]);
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
                query: &prepared[*idx],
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
            // threshold on its own. Even a vetoed secondary origin leaves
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
                        **qual >= CONFIG.high_q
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
        if let Some(mut resolved) = residual::resolve(reference, ctx.mode, diags, None, discordant)
        {
            let other = std::mem::take(&mut resolved.alternatives);
            for r in std::iter::once(resolved).chain(other) {
                debug_assert_eq!(r.class == residual::Class::Split, r.pieces.len() == 2);
                let sources: Option<Vec<_>> = r
                    .pieces
                    .iter()
                    .map(|(arm, h)| {
                        q.source(reference, *arm, h.reference.start, h.read.clone(), &h.ops)
                    })
                    .collect();
                if let Some(sources) = sources {
                    result.offer(r.score, sources);
                }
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
        let sub = Prepared::new(arm, &q.bases[r.clone()], &q.phred[r.clone()], &COSTS);
        let index = ctx.index.iter().find(|s| s.space() == arm.space()).unwrap();
        let hits = self.corridor.rescue(ctx.reference, index, &sub, pos, gap);
        let primary = q.prepare(source_arm(main));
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
                && let Outcome::Complete(ev) = query.verify(ctx.reference, start, u32::MAX, true)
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
        // Reconstruct the selected diagonal directly. It need not be
        // among the first candidates visited on a repetitive arm.
        let Some((run, _)) = main.read_ranges(role).find(|(i, _)| i.is_match()) else {
            return false;
        };
        let Some(offset) = q
            .raw
            .iter()
            .position(|r| r[role.index()] == run.read_start[role.index()])
        else {
            return false;
        };
        let offset = if main.orientation == GenomicOrientation::Forward {
            offset
        } else {
            n - 1 - offset
        };
        let c = &ctx.reference.contigs()[main.contig_id as usize];
        let start = (c.base_offset + run.reference_start) as i64 - offset as i64;
        let ev = primary.partial(
            ctx.reference,
            start,
            c.base_offset..c.base_offset + c.base_length,
        );
        diags.push(Diagonal {
            query: &primary,
            projected_start: start,
            evidence: ev,
            local: false,
            aligned: None,
        });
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
                found.offer(h.score, h.sources);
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
        for a in &q.arms {
            let arm = a.arm;
            if arm != source_arm(anchor) {
                continue;
            }
            let query = q.prepare(arm);
            let index = ctx.index.iter().find(|s| s.space() == arm.space()).unwrap();
            let hits =
                self.corridor
                    .rescue(ctx.reference, index, &query, c.base_offset + start, gap);
            for h in hits {
                let score = hit_score(ctx, &query, h);
                if score < 24
                    || (h.read.len() < q.raw.len()
                        && !residual::valid_hit(&query, h, ctx.reference))
                {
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
                    let old = found.hits.len();
                    found.offer(score, vec![source]);
                    rescued |= old < found.hits.len();
                }
            }
        }
        found.rank();
        rescued
    }

    /// Resolve repeated exact ends jointly before truncating either list.
    /// The ring bounds both lists. Avoid storing a Cartesian table.
    fn repeated_pair(
        q1: &Query,
        q2: &Query,
        reference: &CanonicalReference,
        gap: u64,
    ) -> Option<Choices> {
        let exact = |q: &Query| {
            q.arms
                .iter()
                .flat_map(|s| &s.candidates)
                .filter(|c| c.state == State::Scored && c.score == 0)
                .filter_map(|c| {
                    q.source(
                        reference,
                        c.arm,
                        c.projected_start as u64,
                        0..q.raw.len(),
                        &[],
                    )
                })
                .collect::<Vec<_>>()
        };
        if ![q1, q2]
            .iter()
            .any(|q| q.arms.iter().any(|s| s.candidates.len() > 16))
            || [q1, q2].iter().any(|q| {
                q.arms
                    .iter()
                    .any(|s| s.decision.capped || s.decision.overflow)
            })
        {
            return None;
        }
        let (left, right) = (exact(q1), exact(q2));
        let mut result = Choices::default();
        let score = q1.perfect() + q2.perfect();
        for l in &left {
            for r in &right {
                if !agreement(l, r, gap) {
                    continue;
                }
                let (a, b) = if l.orientation == GenomicOrientation::Forward {
                    (l, r)
                } else {
                    (r, l)
                };
                let mut joined = a.clone();
                joined.intervals.extend_from_slice(&b.intervals);
                result.offer(score, vec![joined]);
                if result.hits.len() == 16 {
                    #[cfg(feature = "diagnostics")]
                    crate::diagnostics::anchor_budget_reached();
                    result.unseen = Some(score);
                    return Some(result);
                }
            }
        }
        (!result.hits.is_empty()).then_some(result)
    }

    fn solve(
        &mut self,
        job: &Job<'_>,
        ctx: MapperRunContext<'_>,
        gap: u64,
        events: &mut Events,
    ) -> Choices {
        let mut parts = job.parts.iter();
        let Some(q1) = parts.next() else {
            return Choices::default();
        };
        if ctx.mode == AnalysisMode::Dna
            && let Some(q2) = job.parts.get(1)
            && let Some(pair) = Self::repeated_pair(q1, q2, ctx.reference, gap)
        {
            return pair;
        }
        let mut a = self.place(q1, ctx, events);
        let Some(q2) = parts.next() else {
            return a;
        };
        let mut b = self.place(q2, ctx, events);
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
            let evidence = FragmentEvidenceView::new(job.raw, &job.interpretation);
            let mut merged = Job::new(job.raw, evidence.resolved_interpretation(length));
            if !merged.unsupported && merged.parts.len() == 1 {
                self.search(std::slice::from_mut(&mut merged), ctx);
                let mut joint = self.place(&merged.parts[0], ctx, events);
                if !joint.hits.is_empty() {
                    joint.reference_length = Some(length);
                    joint.certified = false;
                    return joint;
                }
            }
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
        let try_a = !concordant || !a.clear_lead() || clipped(&a, q1);
        let try_b = !concordant || !b.clear_lead() || clipped(&b, q2);
        let anchored_a = try_a && b.clear_lead();
        if anchored_a {
            events.corridor |= self.rescue(q1, &mut a, &b, true, ctx, gap);
        }
        let anchored_b = try_b && a.clear_lead();
        if anchored_b {
            events.corridor |= self.rescue(q2, &mut b, &a, false, ctx, gap);
        }
        if a.hits.is_empty() {
            b.certified = false;
            return b;
        }
        if b.hits.is_empty() {
            a.certified = false;
            return a;
        }
        // An inward disruption beside a discordant mate may end with
        // chance matches to the next origin, even if that mate is intact.
        let discordant_clip =
            ctx.mode != AnalysisMode::Dna && !adjacent(&a.hits[0], &b.hits[0], gap);
        let guard_a = discordant_clip || inner_clip(&b.hits[0], q2, ReadRole::R2);
        let guard_b = discordant_clip || inner_clip(&a.hits[0], q1, ReadRole::R1);
        if guard_a {
            for l in &mut a.hits {
                if inner_clip(l, q1, ReadRole::R1) {
                    guard_inner(l, ReadRole::R1);
                }
            }
        }
        if guard_b {
            for r in &mut b.hits {
                if inner_clip(r, q2, ReadRole::R2) {
                    guard_inner(r, ReadRole::R2);
                }
            }
        }
        let mut result = Choices::default();
        let global = residual::global_split(ctx.mode, ctx.reference.base_count());
        let copies = a.copies.saturating_add(b.copies);
        let (_, discordant) = residual::mate_score(0, 0, copies, global);
        let mut pairs = Vec::new();
        for (i, left) in a.hits.iter().enumerate() {
            for (j, right) in b.hits.iter().enumerate() {
                let compatible = adjacent(left, right, gap);
                let total = left.score + right.score;
                let score = if compatible {
                    total
                } else {
                    total + discordant
                };
                pairs.push((std::cmp::Reverse(score), i, j, compatible));
            }
        }
        pairs.sort_unstable();
        let (std::cmp::Reverse(best), _, _, joined) = pairs[0];
        // A disjoint origin must explain enough of its mate to justify
        // adding a second source, even when no concordant pair was found.
        if !joined && best < a.hits[0].score.max(b.hits[0].score) {
            let mut single = if a.hits[0].score >= b.hits[0].score {
                a
            } else {
                b
            };
            single.certified = false;
            single.unseen = single.unseen.max(Some(best));
            return single;
        }
        // The finite corridor search already scored concordant placements
        // beside its anchor. A remaining distant alternative beside the
        // same mate pays the same extra-origin cost as a discordant winner.
        // Other mate placements have not had their corridors searched.
        // This is a conditional MAPQ estimate, never an early-exit proof.
        let mate_bound = |mate: &Choices, searched: bool| {
            let top = mate.hits[0].score;
            if !joined
                && ctx.mode != AnalysisMode::Dna
                && searched
                && mate.clear_lead()
                && gap <= crate::mapper::policy::SearchPolicy::MAX_LOCAL_GAP
            {
                (top + discordant).max(mate.hits.get(1).map_or(i32::MIN, |h| h.score))
            } else {
                top
            }
        };
        let bounds = [
            a.unseen.map(|u| u + mate_bound(&b, anchored_a)),
            b.unseen.map(|u| u + mate_bound(&a, anchored_b)),
        ];
        result.unseen = bounds[0].max(bounds[1]);
        if let Some((std::cmp::Reverse(limit), ..)) = pairs.get(32) {
            #[cfg(feature = "diagnostics")]
            crate::diagnostics::anchor_budget_reached();
            result.unseen = result.unseen.max(Some(*limit));
        }
        for (std::cmp::Reverse(score), i, j, join) in pairs.into_iter().take(32) {
            let mut sources = a.hits[i].sources.clone();
            let mut right = b.hits[j].sources.iter();
            if join {
                let last = sources.last_mut().unwrap();
                let next = right.next().unwrap();
                if last.orientation == GenomicOrientation::Forward {
                    last.intervals.extend_from_slice(&next.intervals);
                } else {
                    last.intervals.splice(0..0, next.intervals.iter().copied());
                }
            }
            sources.extend(right.cloned());
            result.hits.push(Hypothesis {
                score,
                sources,
                // Keep these per mate even if a split source spans both.
                unseen: bounds.to_vec(),
            });
        }
        result.certified = concordant && a.certified && b.certified && result.clear_lead();
        result
    }

    pub(crate) fn finish(
        &mut self,
        job: Job<'_>,
        ctx: MapperRunContext<'_>,
        gap: u64,
        events: &mut Events,
    ) -> Option<CapturedFragmentRecord> {
        if job.unsupported {
            return None;
        }
        let dna = ctx.mode == AnalysisMode::Dna;
        // Partial IUPAC observations require the full likelihood model.
        // A bounded shortlist cannot decide which pair of repeated mates
        // joins if both ends lost copies before joint ranking.
        if dna
            && (job
                .parts
                .iter()
                .any(|q| q.bases.iter().any(|b| !b"ACGTN".contains(b)))
                || (job.parts.len() == 2
                    && job.parts.iter().all(|q| {
                        q.arms
                            .iter()
                            .any(|a| a.decision.capped || a.decision.overflow)
                    })))
        {
            return None;
        }
        let dp = self.corridor.dp_calls();
        let mut result = self.solve(&job, ctx, gap, events);
        let mut interpretation = job.interpretation;
        #[cfg(feature = "diagnostics")]
        let mut chosen = &job;
        let mut retry;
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
        if let Some(open) = job
            .interpretation
            .without_direct_overlap()
            .filter(|_| needs_reopen)
        {
            events.reopen = true;
            #[cfg(feature = "diagnostics")]
            crate::diagnostics::separated_fallback();
            retry = Job::new(job.raw, open);
            if retry.unsupported {
                return None;
            }
            self.search(std::slice::from_mut(&mut retry), ctx);
            let separated = self.solve(&retry, ctx, gap, events);
            // Compare explained observations. A merged read scored a shared
            // column only once. Restore the second observation for this test.
            let merged = result.hits.first().map(|h| {
                h.score
                    + 2 * h
                        .sources
                        .iter()
                        .flat_map(|s| &s.intervals)
                        .filter(|i| i.is_match() && i.read_start.iter().all(Option::is_some))
                        .map(|i| i.length as i32)
                        .sum::<i32>()
            });
            if separated
                .hits
                .first()
                .is_some_and(|h| merged.is_none_or(|s| h.score > s))
            {
                interpretation = open;
                result = separated;
                #[cfg(feature = "diagnostics")]
                {
                    chosen = &retry;
                }
            }
        }
        events.dp = self.corridor.dp_calls() != dp;
        events.certified = result.certified && !events.dp && !events.reopen;
        if result.hits.is_empty() && !job.parts.is_empty() {
            return None;
        }
        if let Some(best) = result.hits.first() {
            let paired = job.raw.reads().len() == 2;
            let ambiguous = job
                .raw
                .reads()
                .any(|r| r.sequence().iter().any(|b| b.eq_ignore_ascii_case(&b'N')));
            let gapped = best
                .sources
                .iter()
                .flat_map(|s| &s.intervals)
                .any(|i| !i.is_match());
            // An unassigned high-quality end may require more than one
            // breakpoint. Ambiguity at a gap can hide co-optimal starts.
            if (!paired && result.uncertain_tail) || (dna && ambiguous && gapped) {
                return None;
            }
            if dna
                && paired
                && !ambiguous
                && !gapped
                && best.sources.len() == 1
                && result.reference_length.is_none()
            {
                // Preserve the paired DNA confidence ceiling for a finite
                // search with two independent probes (33 Phred).
                result.unseen = result.unseen.max(Some(best.score - 10));
            }
        }
        if let Some(length) = result.reference_length {
            interpretation =
                FragmentEvidenceView::new(job.raw, &interpretation).resolved_interpretation(length);
        }
        let evidence = FragmentEvidenceView::new(job.raw, &interpretation);
        #[cfg(feature = "diagnostics")]
        trace(chosen, &result, ctx.reference);
        let record = emit::capture(
            evidence,
            &mut result.hits,
            result.unseen,
            MARGIN,
            result.uncertain_tail,
        );
        events.split = record.as_record().sources.len() > 1;
        Some(record)
    }
}

#[cfg(feature = "diagnostics")]
fn trace(job: &Job<'_>, result: &Choices, reference: &CanonicalReference) {
    use crate::diagnostics::{
        self as diag, AnchorOrigin, AnchorTrace, ComponentTrace, PlacementTrace, SpanTrace,
        WitnessReadTrace, WitnessTrace,
    };
    use crate::mapper::placement::CanonicalSpan;
    let comparison = |chemistry| match chemistry {
        ChemistryComparison::C2T => ComparisonPolicy::Meth(MethConversion::C2T),
        ChemistryComparison::G2A => ComparisonPolicy::Meth(MethConversion::G2A),
        ChemistryComparison::Dna => ComparisonPolicy::Dna,
    };
    let mut anchors = vec![];
    for part in &job.parts {
        for search in &part.arms {
            let [words, postings, examined] = search.decision.words;
            for i in 0..words {
                let n = if i == 0 { postings } else { 0 };
                diag::WordTally::default().finish(n, n, if i == 0 { examined } else { 0 });
            }
            for c in &search.candidates {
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
                    comparison: diag::comparison_name(comparison(c.arm.chemistry)),
                    subsampled: search.decision.rescue.uncertain,
                });
            }
        }
    }
    let count = anchors.len();
    diag::anchors(anchors, 0, count);
    let overlap = FragmentEvidenceView::new(job.raw, &job.interpretation).physical_overlap();
    let relation = if let Some(n) = overlap {
        format!("overlap:{n}")
    } else if job.raw.reads().len() == 1 {
        "single_end".into()
    } else {
        "separated".into()
    };
    diag::searched([count, if overlap.is_some() { count } else { 0 }, 1]);
    diag::placement(|| PlacementTrace {
        selected_relation: Some(relation.clone()),
        witnesses: result
            .hits
            .iter()
            .map(|h| WitnessTrace {
                score: i64::from(h.score),
                relation: relation.clone(),
                components: h
                    .sources
                    .iter()
                    .map(|s| {
                        let span = CanonicalSpan {
                            contig: s.contig_id,
                            start: s.intervals[0].reference_start,
                            end: s.intervals.last().unwrap().reference_end(),
                            orientation: s.orientation,
                        };
                        let comparison = comparison(s.chemistry);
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
                        SpanTrace::new(span, comparison, length, [super::banded_sw::W; 2], reads)
                    })
                    .collect(),
            })
            .collect(),
        ..Default::default()
    });
    if let Some(best) = result.hits.first() {
        diag::components(
            best.sources
                .iter()
                .enumerate()
                .map(|(i, s)| {
                    let limited = best
                        .unseen
                        .get(i)
                        .copied()
                        .unwrap_or(result.unseen)
                        .is_some_and(|u| best.score - u < MARGIN);
                    ComponentTrace {
                        unresolved_competitor: limited,
                        periodic_competitor: false,
                        unmarked_anchor_support: job.parts.iter().flat_map(|q| &q.arms).any(|a| {
                            a.arm.orientation == s.orientation
                                && !a.decision.rescue.uncertain
                                && !a.candidates.is_empty()
                        }),
                        marked_anchor_reasons: if limited {
                            vec!["word_occurrences_unexamined"]
                        } else {
                            vec![]
                        },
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
            pipeline.search(std::slice::from_mut(&mut job), ctx);
            let record = pipeline
                .finish(job, ctx, 1000, &mut Events::default())
                .unwrap();
            let r = record.as_record();
            assert!(r.equal_best_distinct_identity);
            assert_eq!(r.mapq, 0);
            assert!(r.sources[0].acceptance.is_none());
        }
    }
}
