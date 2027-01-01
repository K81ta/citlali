//! Discovery, alignment scheduling and competition belong to one molecule.
//! A Query is a contiguous observed span in fragment order. Nothing is
//! allocated, matched or penalized between separated spans.
use super::banded_sw;
use super::corridor::{Corridor, Hit};
use super::emit::{self, Hypothesis};
use super::residual::{self, Diagonal};
use super::stats::Events;
use super::verify::Prepared;
use super::{fragment, overlap};
use super::{Arm, GenomicOrientation, Penalties, MAX_BASES, MIN_PLACEMENT_SCORE};
use crate::fragment::{FragmentEvidenceView, FragmentInterpretation};
use crate::fragment_record::{
    AlignedInterval, AlignedOp, AlignedSource, AnalysisMode, CapturedFragmentRecord,
    ChemistryComparison,
};
use crate::input::{FragmentView, ReadRole};
use crate::mapper::policy::scaled;
use crate::mapper::runtime::MapperRunContext;
use crate::reference::{CanonicalReference, ContigRecord};
use crate::search::Result as SearchResult;
use std::cmp::Reverse;
use std::ops::Range;

mod align;
mod blocks;
mod capacity;
mod join;
#[cfg(test)]
mod oracle;
mod pairs;
mod seeds;
#[cfg(test)]
mod tests;
#[cfg(feature = "diagnostics")]
pub(super) mod trace;

pub(crate) const BATCH_SLOTS: usize = 64;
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

fn locate(reference: &CanonicalReference, start: u64) -> Option<(&ContigRecord, u64)> {
    let contigs = reference.contigs();
    let c = contigs
        .partition_point(|c| c.base_offset <= start)
        .checked_sub(1)?;
    Some((&contigs[c], start - contigs[c].base_offset))
}

type Raw = [Option<u32>; 2];
#[derive(Default)]
struct Query {
    bases: Vec<u8>,
    phred: Vec<u8>,
    raw: Vec<Raw>,
    arms: Vec<Prepared>,
    alternates: Vec<Prepared>,
    joint: Option<fragment::Joint>,
    #[cfg(feature = "diagnostics")]
    injected: Vec<trace::TruthAnchor>,
}
impl Query {
    fn single(n: usize) -> Self {
        Self {
            bases: Vec::with_capacity(n),
            phred: Vec::with_capacity(n),
            raw: Vec::with_capacity(n),
            ..Self::default()
        }
    }

    fn push(&mut self, raw: Raw, (base, quality): (u8, u8)) {
        self.raw.push(raw);
        self.bases.push(base);
        self.phred.push(quality);
    }

    fn observation(read: crate::input::ReadView<'_>, role: ReadRole, i: usize) -> (u8, u8) {
        let base = read.sequence()[i].to_ascii_uppercase();
        let base = if role == ReadRole::R2 {
            crate::output::complement_base(base)
        } else {
            base
        };
        (base, read.quality()[i] - 33)
    }

    fn joint(evidence: FragmentEvidenceView<'_, '_>, spacing: usize) -> Option<Self> {
        // Reflect R2 into fragment order. Touching masks form one span,
        // but a gap between observations must never become an edit.
        let mask = evidence.mapping_mask();
        let [a, b] = ReadRole::ALL.map(|role| mask.range(role));
        let n = spacing as i64;
        let a = a.start as i64..a.end as i64;
        let b = n - b.end as i64..n - b.start as i64;
        let span = match (a.is_empty(), b.is_empty()) {
            (true, true) => return None,
            (false, true) => a.clone(),
            (true, false) => b.clone(),
            (false, false) if a.end < b.start || b.end < a.start => return None,
            _ => a.start.min(b.start)..a.end.max(b.end),
        };
        let mut query = Self::single((span.end - span.start) as usize);
        let mut joint = fragment::Joint::new();
        for x in span {
            let raw = [
                a.contains(&x).then_some(x as u32),
                b.contains(&x).then_some((n - 1 - x) as u32),
            ];
            let mut best = None;
            let mut other = None;
            for role in ReadRole::ALL {
                let Some(i) = raw[role.index()] else { continue };
                let obs = Self::observation(evidence.read(role).unwrap(), role, i as usize);
                // Prefer a definite base, higher quality, then the earlier
                // cycle. R1 wins an exact tie.
                let rank = (
                    matches!(obs.0, b'A' | b'C' | b'G' | b'T'),
                    obs.1,
                    Reverse(i),
                );
                if best.is_none_or(|(old, _)| rank > old) {
                    other = best.replace((rank, obs)).map(|(_, old)| old);
                } else {
                    other = Some(obs);
                }
            }
            let (_, best) = best.unwrap();
            joint.push(raw, best, other);
            query.push(raw, best);
        }
        query.joint = Some(joint);
        Some(query)
    }

    fn prepare(&self, arm: Arm) -> Prepared {
        prepare_query(arm, &self.bases, &self.phred, &COSTS)
    }
    fn perfect(&self) -> i32 {
        2 * self.bases.len() as i32
    }

    fn tiles(&self, arm: Arm) -> impl Iterator<Item = (usize, Prepared)> + '_ {
        let n = self.raw.len();
        let width = n.div_ceil(n.div_ceil(MAX_BASES));
        (0..n).step_by(width).map(move |begin| {
            let end = (begin + width).min(n);
            let offset = if arm.orientation == GenomicOrientation::Forward {
                begin
            } else {
                n - end
            };
            (
                offset,
                prepare_query(
                    arm,
                    &self.bases[begin..end],
                    &self.phred[begin..end],
                    &COSTS,
                ),
            )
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

    /// Observation and guard boundaries are the only places where a run
    /// can change, so no projection has to be walked column by column.
    fn ungapped(
        &self,
        reference: &CanonicalReference,
        arm: Arm,
        start: u64,
        range: Range<usize>,
        certain: Range<usize>,
    ) -> Option<AlignedSource> {
        let (contig, at) = locate(reference, start)?;
        if range.is_empty() || at + range.len() as u64 > contig.base_length {
            return None;
        }
        Some(self.ungapped_at(contig, arm, at, range, certain))
    }

    fn ungapped_at(
        &self,
        contig: &ContigRecord,
        arm: Arm,
        mut at: u64,
        range: Range<usize>,
        certain: Range<usize>,
    ) -> AlignedSource {
        let reverse = arm.orientation == GenomicOrientation::Reverse;
        let [lo, hi] = self
            .joint
            .as_ref()
            .map_or([0; 2], |joint| joint.cuts(reverse));
        let mut cuts = [lo, hi, certain.start, certain.end, range.end];
        cuts.sort_unstable();
        let mut intervals = Vec::with_capacity(if self.joint.is_none() && range == certain {
            1
        } else {
            3
        });
        let mut q = range.start;
        for cut in cuts {
            let end = cut.min(range.end);
            if end <= q {
                continue;
            }
            let pos = if reverse { self.raw.len() - 1 - q } else { q };
            intervals.push(AlignedInterval {
                op: AlignedOp::Match {
                    certain: certain.contains(&q),
                },
                length: (end - q) as u32,
                read_start: self.raw[pos],
                reference_start: at,
            });
            at += (end - q) as u64;
            q = end;
        }
        emit::source(contig.internal_id, arm, intervals)
    }

    fn source(
        &self,
        reference: &CanonicalReference,
        arm: Arm,
        start: u64,
        range: Range<usize>,
        ops: &[AlignedOp],
    ) -> Option<AlignedSource> {
        let (contig, mut at) = locate(reference, start)?;
        let mut intervals: Vec<AlignedInterval> = Vec::with_capacity(3);
        let mut q = range.start;
        let reverse = arm.orientation == GenomicOrientation::Reverse;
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

    seeds: Vec<seeds::Seed>,
    anchors: Vec<seeds::Anchor>,
    limited: bool,
}

impl<'a> Job<'a> {
    #[cfg(feature = "diagnostics")]
    pub(crate) fn ordinal(&self) -> u64 {
        self.raw.ordinal()
    }

    pub(crate) fn new(raw: FragmentView<'a>, mut interpretation: FragmentInterpretation) -> Self {
        let provisional = interpretation.take_provisional_dna();
        let mut open = provisional
            .map(|_| interpretation)
            .or_else(|| interpretation.without_direct_overlap());
        if let Some(length) = provisional {
            interpretation = interpretation.with_reference_length(length);
        }
        let spacing = interpretation.length().filter(|_| raw.reads().len() == 2);
        interpretation = interpretation.resolve_ends(raw);
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        let mut parts = Vec::with_capacity(raw.reads().len() + usize::from(open.is_some()));

        if let Some(merged) = spacing.and_then(|n| Query::joint(evidence, n)) {
            parts.push(merged);
        }
        // A physical length remains informative after trimming removes
        // all shared columns. Keep both surviving runs and their masks.
        if parts.is_empty() {
            Self::append_separated(&mut parts, evidence);
        }
        if parts.is_empty()
            && let Some(other) = open
        {
            interpretation = other;
            Self::append_separated(&mut parts, FragmentEvidenceView::new(raw, &interpretation));
        }
        // Register reversible overlap and open geometry together. Both
        // use the same posting, nomination and affine budgets. A known
        // insert split into two masked runs already has both observations.
        if parts.first().is_some_and(|p| p.joint.is_some()) {
            if let Some(other) = open {
                Self::append_separated(&mut parts, FragmentEvidenceView::new(raw, &other));
            }
        } else {
            open = None;
        }
        Self {
            raw,
            interpretation,
            open,
            parts,
            seeds: Vec::new(),
            anchors: Vec::new(),
            limited: false,
        }
    }
    fn append_separated(parts: &mut Vec<Query>, evidence: FragmentEvidenceView<'_, '_>) {
        let mask = evidence.mapping_mask();
        for role in ReadRole::ALL {
            let range = mask.range(role);
            if range.is_empty() {
                continue;
            }
            // Trim uncalled terminal cycles before allocating the span.
            // Complementation preserves N, and offsets remain raw cycles.
            let read = evidence.read(role).unwrap();
            let bases = read.sequence();
            let quality = read.quality();
            let informative =
                |&i: &usize| !bases[i].eq_ignore_ascii_case(&b'N') || quality[i] > b'!';
            let mut offsets = range.start as usize..range.end as usize;
            let Some(lo) = offsets.find(informative) else {
                continue;
            };
            let hi = offsets.rfind(informative).unwrap_or(lo);
            let mut part = Query::single(hi + 1 - lo);
            for i in lo..=hi {
                let offset = if role == ReadRole::R1 {
                    i
                } else {
                    hi - (i - lo)
                };
                let mut raw = [None; 2];
                raw[role.index()] = Some(offset as u32);
                part.push(raw, Query::observation(read, role, offset));
            }
            parts.push(part);
        }
    }

    fn separated(&self) -> &[Query] {
        let first = usize::from(self.parts.first().is_some_and(|p| p.joint.is_some()));
        &self.parts[first..]
    }

    fn span_interpretation(&self) -> &FragmentInterpretation {
        self.open.as_ref().unwrap_or(&self.interpretation)
    }
}

#[derive(Default)]
pub(crate) struct Pipeline {
    corridor: Corridor,
}

#[derive(Default)]
struct Choices {
    hits: Vec<Hypothesis>,
    product: Vec<pairs::Product>,
    limited: bool,
    // Strict lower cutoff in the score units of this observation span.
    floor: i32,
}

impl Choices {
    /// Record a path whose construction already makes its identity unique.
    /// Comparing it with every earlier path would cost their product.
    fn add(&mut self, score: i32, sources: Vec<AlignedSource>) {
        if score <= self.floor {
            return;
        }
        let h = Hypothesis::new(score, sources);
        debug_assert!(!self.hits.iter().any(|p| emit::same_identity(p, &h)));
        self.hits.push(h);
    }

    fn offer(&mut self, score: i32, sources: Vec<AlignedSource>) {
        if score <= self.floor {
            return;
        }
        let h = Hypothesis::new(score, sources);
        if let Some(same) = self.hits.iter_mut().find(|p| emit::same_identity(p, &h)) {
            same.absorb(h);
        } else {
            self.hits.push(h);
        }
    }

    fn rank(&mut self, reference: &CanonicalReference) {
        self.hits
            .sort_unstable_by(|a, b| emit::compare(reference, a, b));
    }
}
fn hit_score(query: &Prepared, hit: &Hit) -> i32 {
    hit.score - residual::clip_cost(hit, query.bases().len())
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

// Clamp only the projected start. Keep the actual inner edge for pricing.
fn corridor_start((before, edge): (bool, u64), len: usize, contig_len: u64) -> u64 {
    if before {
        edge.saturating_sub(len as u64)
    } else {
        edge.min(contig_len - 1)
    }
}

fn agreement(left: &AlignedSource, right: &AlignedSource, gap: u64) -> bool {
    if left.contig_id != right.contig_id || source_arm(left) != source_arm(right) {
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

#[cfg(test)]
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

impl Pipeline {
    pub(crate) fn retained_bytes(&self) -> usize {
        size_of::<Self>() + self.corridor.heap_bytes()
    }

    fn solve(
        &mut self,
        job: &mut Job<'_>,
        ctx: MapperRunContext<'_>,
        gap: u64,
        events: &mut Events,
    ) -> SearchResult<Choices> {
        job.nominate(ctx, gap, events)?;
        #[cfg(feature = "diagnostics")]
        trace::anchors(job, ctx.reference);
        // Nomination already spends a separate budget per original conversion.
        // Keep both orientations and every geometry together until assembly.
        let mut groups = job
            .anchors
            .chunk_by(|a, b| a.arm.original_conversion() == b.arm.original_conversion());
        let (mut result, mut interpretation) =
            self.assemble(job, groups.next().unwrap_or_default(), ctx, gap, events);
        for anchors in groups {
            let (mut other, geometry) = self.assemble(job, anchors, ctx, gap, events);
            if other.hits.first().is_some_and(|b| {
                result
                    .hits
                    .first()
                    .is_none_or(|a| emit::compare(ctx.reference, b, a).is_lt())
            }) {
                interpretation = geometry;
            }
            result.limited |= other.limited;
            result.product.append(&mut other.product);
            result.hits.append(&mut other.hits);
            result.rank(ctx.reference);
        }
        job.interpretation = interpretation;
        Ok(result)
    }

    fn assemble(
        &mut self,
        job: &Job<'_>,
        anchors: &[seeds::Anchor],
        ctx: MapperRunContext<'_>,
        gap: u64,
        events: &mut Events,
    ) -> (Choices, FragmentInterpretation) {
        let mut interpretation = job.interpretation;
        let [mut single, second, third] = self.align(job, anchors, ctx, gap, events);
        if job.open.is_none() {
            if job.parts.len() == 2 {
                return (job.combine(ctx, gap, [single, second]), interpretation);
            }
            single.limited |= job.limited;
            return (single, interpretation);
        }
        events.alternative_geometry = true;
        let mut other = if job.separated().len() == 2 {
            job.combine(ctx, gap, [second, third])
        } else {
            second
        };
        if single.hits.first().is_none_or(|a| {
            other
                .hits
                .first()
                .is_some_and(|b| emit::compare(ctx.reference, b, a).is_lt())
        }) {
            if other.hits.first().and_then(Hypothesis::overlap_length)
                != job.interpretation.length()
            {
                interpretation = job.open.unwrap();
            }
        }
        single.limited |= job.limited || other.limited;
        single.product = other.product;
        single.hits.append(&mut other.hits);
        single.rank(ctx.reference);
        (single, interpretation)
    }

    pub(crate) fn finish<'a>(
        &mut self,
        mut job: Job<'a>,
        ctx: MapperRunContext<'_>,
        gap: u64,
        events: &mut Events,
    ) -> SearchResult<CapturedFragmentRecord<&'a [u8]>> {
        let dp = self.corridor.dp_calls();
        let mut result = self.solve(&mut job, ctx, gap, events)?;
        events.dp = self.corridor.dp_calls() != dp;
        events.search_limited = result.limited;
        let mut interpretation = job.interpretation;
        if let Some(spacing) = result.hits.first().and_then(Hypothesis::overlap_length) {
            interpretation = interpretation
                .with_reference_length(spacing)
                .resolve_ends(job.raw);
        }
        let evidence = FragmentEvidenceView::new(job.raw, &interpretation);
        let captured = emit::capture(
            ctx.reference,
            evidence,
            &mut result.hits,
            result.product.iter().flat_map(pairs::Product::rivals),
            result.limited,
            (ctx.mode == AnalysisMode::Meth).then_some(ctx),
        );
        events.split = captured.as_record().sources.len() > 1;
        Ok(captured)
    }
}
