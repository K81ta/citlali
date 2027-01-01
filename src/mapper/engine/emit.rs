//! Project the selected placement onto the original FASTQ observations.
//! Reference offsets here are local to the contig. The search uses global offsets.
use super::Arm;
use crate::fragment::FragmentEvidenceView;
use crate::fragment_record::{
    AlignedInterval, AlignedOp, AlignedSource, BaseAcceptance, CapturedFragmentRecord,
    ChemistryComparison, FragmentRecord,
};
use crate::input::ReadRole;
use crate::mapper::mapq::{fixed_score, margin_phred, MapqEvidence, MAX_MAPQ};
use crate::mapper::record::build_record_shell;
#[cfg(any(test, feature = "diagnostics"))]
use crate::mapper::{model::SegmentTransitionKind, record::PlacementEvidence};
use crate::reference::CanonicalReference;
use std::cmp::Ordering;
use std::ops::Range;

// Withhold disputed columns when an alternative is within three nats.
// This threshold applies to the measured fragment score, independently of MAPQ.
const AGREEMENT_MARGIN: i32 = 6;
const MIN_ALIGNED_COLUMNS: u64 = 20;

#[derive(Clone)]
pub(crate) struct Hypothesis {
    pub(crate) score: i32,
    pub(crate) sources: Vec<AlignedSource>,
}

impl Hypothesis {
    pub(super) fn new(score: i32, sources: Vec<AlignedSource>) -> Self {
        Self { score, sources }
    }

    pub(super) fn overlap_length(&self) -> Option<usize> {
        self.sources
            .iter()
            .flat_map(|s| &s.intervals)
            .find_map(|run| {
                let [Some(x), Some(y)] = run.read_start else {
                    return None;
                };
                Some(x as usize + y as usize + 1)
            })
    }

    pub(super) fn path_bytes(&self) -> usize {
        use crate::runtime::memory::vec_bytes;
        vec_bytes(&self.sources)
            + self
                .sources
                .iter()
                .map(|s| vec_bytes(&s.intervals))
                .sum::<usize>()
    }

    // The interval partition can depend on a breakpoint guard. Walk both
    // partitions together so a less cautious nomination never restores a
    // column withheld by another one.
    pub(super) fn absorb(&mut self, other: Self) {
        debug_assert!(same_identity(self, &other));
        self.score = self.score.max(other.score);
        for (a, b) in self.sources.iter_mut().zip(&other.sources) {
            if b.intervals.iter().all(|r| !r.is_match() || r.is_certain()) {
                continue;
            }
            if a.intervals.len() == b.intervals.len()
                && a.intervals
                    .iter()
                    .zip(&b.intervals)
                    .all(|(x, y)| x.length == y.length)
            {
                for (x, y) in a.intervals.iter_mut().zip(&b.intervals) {
                    if x.is_match() && !y.is_certain() {
                        x.op = y.op;
                    }
                }
                continue;
            }
            let mut merged = Vec::with_capacity(a.intervals.len() + b.intervals.len());
            let (mut i, mut at) = (0, 0);
            for r in &b.intervals {
                let mut left = r.length;
                while left > 0 {
                    let x = a.intervals[i];
                    let length = left.min(x.length - at);
                    let mut part = x;
                    part.length = length;
                    part.read_start = raw_at(a, &x, at);
                    if x.op != AlignedOp::Insertion {
                        part.reference_start += u64::from(at);
                    }
                    if x.is_match() && !r.is_certain() {
                        part.op = r.op;
                    }
                    merged.push(part);
                    at += length;
                    left -= length;
                    if at == x.length {
                        i += 1;
                        at = 0;
                    }
                }
            }
            a.intervals = merged;
        }
    }
}

pub(crate) fn source(contig_id: u64, arm: Arm, intervals: Vec<AlignedInterval>) -> AlignedSource {
    AlignedSource {
        contig_id,
        orientation: arm.orientation,
        chemistry: arm.chemistry,
        intervals,
        mapq: 0,
        tied: false,
        state_dependent: false,
        has_shared_coordinates: false,
        acceptance: None,
    }
}

// Both callers compare orientation first. Equal columns then advance in
// lockstep until either interval ends, even across different guard partitions.
fn column_order(a: &AlignedSource, b: &AlignedSource) -> Ordering {
    debug_assert_eq!(a.orientation, b.orientation);
    let column = |run: &AlignedInterval, offset: u32| {
        let op = match run.op {
            AlignedOp::Match { .. } => 0,
            AlignedOp::Insertion => 1,
            AlignedOp::Deletion => 2,
        };
        let pos = run.reference_start + if op == 1 { 0 } else { u64::from(offset) };
        (pos, raw_at(a, run, offset), op)
    };
    let mut left = a.intervals.iter().filter(|r| r.length != 0);
    let mut right = b.intervals.iter().filter(|r| r.length != 0);
    let (mut x, mut y) = (left.next(), right.next());
    let (mut i, mut j) = (0, 0);
    while let (Some(u), Some(v)) = (x, y) {
        let order = column(u, i).cmp(&column(v, j));
        if !order.is_eq() {
            return order;
        }
        let n = (u.length - i).min(v.length - j);
        i += n;
        j += n;
        if i == u.length {
            x = left.next();
            i = 0;
        }
        if j == v.length {
            y = right.next();
            j = 0;
        }
    }
    x.is_some().cmp(&y.is_some())
}

// Breakpoint guards can partition the same physical run differently.
// Certainty is evidence about a placement, not part of its identity.
fn path_order(a: &AlignedSource, b: &AlignedSource) -> Ordering {
    let key = |s: &AlignedSource| {
        (
            s.contig_id,
            s.orientation,
            s.chemistry as u8,
            s.intervals[0].reference_start,
        )
    };
    key(a).cmp(&key(b)).then_with(|| column_order(a, b))
}

fn identity_order(a: &Hypothesis, b: &Hypothesis) -> Ordering {
    a.sources.len().cmp(&b.sources.len()).then_with(|| {
        a.sources
            .iter()
            .zip(&b.sources)
            .map(|(x, y)| path_order(x, y))
            .find(|c| !c.is_eq())
            .unwrap_or(Ordering::Equal)
    })
}

pub(super) fn same_identity(a: &Hypothesis, b: &Hypothesis) -> bool {
    identity_order(a, b).is_eq()
}

fn deduplicate(hypotheses: &mut [Hypothesis]) -> &mut [Hypothesis] {
    // Sorting by path keeps repeat nominations adjacent even when their scores
    // differ. Intersect their breakpoint guards before comparing origins.
    hypotheses.sort_unstable_by(identity_order);
    let mut distinct = 0;
    for k in 0..hypotheses.len() {
        if distinct > 0 && same_identity(&hypotheses[distinct - 1], &hypotheses[k]) {
            let other = std::mem::replace(&mut hypotheses[k], Hypothesis::new(0, Vec::new()));
            hypotheses[distinct - 1].absorb(other);
        } else {
            hypotheses.swap(k, distinct);
            distinct += 1;
        }
    }
    &mut hypotheses[..distinct]
}

fn canonical_source(
    reference: &CanonicalReference,
    a: &AlignedSource,
    b: &AlignedSource,
) -> Ordering {
    let contigs = reference.contigs();
    let key = |s: &AlignedSource| {
        let c = &contigs[s.contig_id as usize];
        (
            c.m5,
            s.intervals[0].reference_start,
            s.orientation,
            s.chemistry as u8,
            &c.name,
            c.base_length,
        )
    };
    key(a).cmp(&key(b)).then_with(|| column_order(a, b))
}

pub(super) fn compare(reference: &CanonicalReference, a: &Hypothesis, b: &Hypothesis) -> Ordering {
    b.score.cmp(&a.score).then_with(|| {
        a.sources
            .iter()
            .zip(&b.sources)
            .map(|(x, y)| canonical_source(reference, x, y))
            .find(|c| !c.is_eq())
            .unwrap_or_else(|| a.sources.len().cmp(&b.sources.len()))
    })
}

pub(super) fn raw_at(
    source: &AlignedSource,
    run: &AlignedInterval,
    offset: u32,
) -> [Option<u32>; 2] {
    ReadRole::ALL.map(|role| {
        let start = run.read_start[role.index()]?;
        Some(if source.orientation.reverses(role) {
            start - offset
        } else {
            start + offset
        })
    })
}

/// A shifted junction may shorten or extend an aligned diagonal. Require
/// a majority of each mate's observations in both directions. A terminal
/// overlap by itself is not evidence for the rest of an alignment.
fn same_origin(a: &AlignedSource, b: &AlignedSource) -> bool {
    if a.contig_id != b.contig_id || a.orientation != b.orientation || a.chemistry != b.chemistry {
        return false;
    }
    if a.intervals
        .iter()
        .chain(&b.intervals)
        .any(|i| !i.is_match())
    {
        return path_order(a, b).is_eq();
    }
    let mut shared = [0u64; 2];
    for x in &a.intervals {
        for y in &b.intervals {
            let pos = x.reference_start.max(y.reference_start);
            let end = x.reference_end().min(y.reference_end());
            if pos >= end {
                continue;
            }
            let left = raw_at(a, x, (pos - x.reference_start) as u32);
            let right = raw_at(b, y, (pos - y.reference_start) as u32);
            for m in 0..2 {
                if left[m].is_some() && left[m] == right[m] {
                    shared[m] += end - pos;
                }
            }
        }
    }
    ReadRole::ALL.into_iter().all(|role| {
        let observed = |s: &AlignedSource| {
            s.intervals
                .iter()
                .filter(|r| r.read_start[role.index()].is_some())
                .map(|r| u64::from(r.length))
                .sum::<u64>()
        };
        let n = observed(a);
        n == 0 || 2 * shared[role.index()] > n.max(observed(b))
    })
}

/// Retaining one diagonal cannot excuse moving a whole split arm onto
/// another one. Small changes at a breakpoint remain subject to column agreement.
fn retains_source(selected: &AlignedSource, rival: &Hypothesis) -> bool {
    let Some(kept) = rival.sources.iter().position(|s| same_origin(selected, s)) else {
        return false;
    };
    rival.sources.iter().enumerate().all(|(i, s)| {
        i == kept
            || ReadRole::ALL.into_iter().all(|role| {
                let mut reassigned = 0;
                for (_, x) in selected.read_ranges(role) {
                    for (_, y) in s.read_ranges(role) {
                        reassigned += x.end.min(y.end).saturating_sub(x.start.max(y.start));
                    }
                }
                reassigned < super::residual::MIN_ARM as u64
            })
    })
}

#[cfg(feature = "diagnostics")]
fn conversion_violations(
    record: &FragmentRecord<&[u8]>,
    reference: &CanonicalReference,
    sources: &[AlignedSource],
) -> u64 {
    let mut violations = 0;
    for source in sources {
        let base = reference.contigs()[source.contig_id as usize].base_offset;
        for run in source.intervals.iter().filter(|i| i.is_match()) {
            for role in ReadRole::ALL {
                let Some(start) = run.read_start[role.index()] else {
                    continue;
                };
                let read = &record.raw_read(role).unwrap().sequence;
                let reverse = source.orientation.reverses(role);
                for offset in 0..run.length {
                    let observed = if reverse {
                        crate::output::complement_base(read[(start - offset) as usize])
                    } else {
                        read[(start + offset) as usize]
                    }
                    .to_ascii_uppercase();
                    let pos = base + run.reference_start + u64::from(offset);
                    // A genomic T cannot produce a retained C (and A
                    // cannot produce G on the other strand). A converted
                    // T, however, agrees with either C or T.
                    let forbidden = match (source.chemistry, observed) {
                        (ChemistryComparison::C2T, b'C') => b'T',
                        (ChemistryComparison::G2A, b'G') => b'A',
                        _ => continue,
                    };
                    violations += u64::from(reference.base_at(pos).ok() == Some(forbidden));
                }
            }
        }
    }
    violations
}

/// Count physical columns withheld solely because retention cannot break
/// a three-letter tie. Exact repeats still compete in both interpretations.
/// Diagnostics-only: production records always keep the deterministic
/// tie-break representative selected by `compare()`.
#[cfg(feature = "diagnostics")]
fn record_state_dependent_mask(
    record: &FragmentRecord<&[u8]>,
    reference: &CanonicalReference,
    best: &Hypothesis,
    close: &[&Hypothesis],
) {
    let sources = &best.sources;
    let same_layout = |a: &AlignedSource, b: &AlignedSource| {
        a.intervals.len() == b.intervals.len()
            && a.intervals.iter().enumerate().all(|(i, x)| {
                let y = if a.orientation == b.orientation {
                    &b.intervals[i]
                } else {
                    &b.intervals[b.intervals.len() - 1 - i]
                };
                x.op == y.op
                    && x.length == y.length
                    && ReadRole::ALL.into_iter().all(|role| {
                        x.read_range(role, a.orientation.reverses(role))
                            == y.read_range(role, b.orientation.reverses(role))
                    })
            })
    };
    let same_copy_layout = |r: &Hypothesis| {
        r.score == best.score
            && r.sources.len() == sources.len()
            && r.sources
                .iter()
                .zip(sources)
                .all(|(a, b)| same_layout(a, b))
    };
    let Some((other, violations)) = close
        .iter()
        .copied()
        .filter(|r| same_copy_layout(r))
        .map(|r| (r, conversion_violations(record, reference, &r.sources)))
        .min_by(|(a, x), (b, y)| x.cmp(y).then_with(|| compare(reference, a, b)))
    else {
        return;
    };
    crate::diagnostics::state_dependent_mask(|| {
        // Count physical columns withheld solely because retention cannot
        // break a three-letter tie. Exact repeats still compete in both
        // interpretations. No comparison here changes the selected record.
        let selected = conversion_violations(record, reference, sources);
        let shown = if violations < selected { other } else { best };
        let fewest = selected.min(violations);
        let (mut incompatible, mut others): (Vec<_>, Vec<_>) =
            close.iter().copied().partition(|r| {
                same_copy_layout(r) && conversion_violations(record, reference, &r.sources) > fewest
            });
        if selected > fewest {
            incompatible.push(best);
        } else {
            others.push(best);
        }
        if incompatible.is_empty() {
            return 0;
        }
        let mut withheld = 0;
        for source in &shown.sources {
            if aligned(source) < MIN_ALIGNED_COLUMNS {
                continue;
            }
            let mut source = source.clone();
            mask_insertions(record, &mut source);
            for run in source.intervals.iter().filter(|run| run.is_certain()) {
                let mut pos = run.reference_start;
                while pos < run.reference_end() {
                    // Every inspected comparison stays constant through
                    // the earliest boundary, including a short-circuit.
                    let mut end = run.reference_end();
                    let mut agrees = |r: &&Hypothesis| {
                        let (same, until) = agreement_span(&source, run, pos, r);
                        end = end.min(until);
                        same
                    };
                    if others.iter().all(&mut agrees) && !incompatible.iter().all(agrees) {
                        withheld += end - pos;
                    }
                    pos = end;
                }
            }
        }
        withheld
    });
}

// Within two certain runs of the same orientation, both raw cycles
// advance in lockstep. Compare once at the first common position. A
// split rival can cover disjoint parts of the run in any source order.
fn agreement_span(
    source: &AlignedSource,
    run: &AlignedInterval,
    pos: u64,
    rival: &Hypothesis,
) -> (bool, u64) {
    let mut next = run.reference_end();
    for other in &rival.sources {
        if source.contig_id != other.contig_id
            || source.orientation != other.orientation
            || source.chemistry != other.chemistry
        {
            continue;
        }
        for i in other.intervals.iter().filter(|i| i.is_certain()) {
            let start = pos.max(i.reference_start);
            let end = run.reference_end().min(i.reference_end());
            if start >= end || start >= next {
                continue;
            }
            if raw_at(source, run, (start - run.reference_start) as u32)
                == raw_at(other, i, (start - i.reference_start) as u32)
            {
                if start == pos {
                    return (true, end);
                }
                next = start;
            }
        }
    }
    (false, next)
}

#[derive(Default)]
struct SourceEvidence {
    runner: Option<i32>,
    #[cfg(any(test, feature = "diagnostics"))]
    count: u64,
    // Indexed by observed columns, never by the span between the mates.
    // Intersect in place. Only the final record needs genomic ranges.
    shared: Option<Vec<bool>>,
}

fn certain_columns(s: &AlignedSource) -> impl Iterator<Item = (&AlignedInterval, u32)> {
    s.intervals
        .iter()
        .filter(|r| r.is_certain())
        .flat_map(|r| (0..r.length).map(move |i| (r, i)))
}

fn shared_ranges(s: &AlignedSource, mask: &[bool]) -> Vec<Range<u64>> {
    // A range can start at a run boundary or a change from false to true.
    let starts = mask.windows(2).filter(|w| !w[0] && w[1]).count();
    let mut ranges = Vec::<Range<u64>>::with_capacity(mask.len().min(s.intervals.len() + starts));
    for (&keep, (run, offset)) in mask.iter().zip(certain_columns(s)) {
        if keep {
            let pos = run.reference_start + u64::from(offset);
            if let Some(last) = ranges.last_mut().filter(|r| r.end == pos) {
                last.end += 1;
            } else {
                ranges.push(pos..pos + 1);
            }
        }
    }
    ranges
}

/// When placements compete, only show the span bracketed by observations
/// that have the same position, orientation and conversion in every path.
/// A shared end can survive even when its mate maps to different copies.
/// Keep gaps and uncertain internal columns on the selected path. Eligibility
/// for methylation is stricter and is checked at each reference position.
fn supported_span(source: &mut AlignedSource, shared: Option<&[Range<u64>]>, split: bool) -> bool {
    let runs = &source.intervals;
    let (lo, hi) = match shared {
        Some([]) => return false,
        Some(ranges) => (ranges[0].start, ranges.last().unwrap().end),
        // A shiftable insertion within a single alignment changes individual
        // raw correspondences, not the placement of the surrounding span.
        None if !split => return true,
        None => {
            let Some(first) = runs.iter().find(|i| i.is_certain()) else {
                return false;
            };
            let last = runs.iter().rfind(|i| i.is_certain()).unwrap();
            (first.reference_start, last.reference_end())
        }
    };
    if runs[0].is_match()
        && runs[0].reference_start == lo
        && runs
            .last()
            .is_some_and(|r| r.is_match() && r.reference_end() == hi)
    {
        return true;
    }
    // Both limits come from matched columns. Clip in reference order,
    // advancing each raw cycle in the direction of its own observation.
    let first = runs.partition_point(|r| r.reference_end() <= lo);
    let end = runs.partition_point(|r| r.reference_start < hi);
    let head = runs[first];
    let skip = (lo - head.reference_start) as u32;
    let start = raw_at(source, &head, skip);
    let runs = &mut source.intervals;
    runs.truncate(end);
    runs.drain(..first);
    runs[0].read_start = start;
    runs[0].reference_start = lo;
    runs[0].length -= skip;
    let tail = runs.last_mut().unwrap();
    tail.length = (hi - tail.reference_start) as u32;
    true
}

impl SourceEvidence {
    fn observe(&mut self, selected: &AlignedSource, rival: &Hypothesis, close: bool) {
        if !retains_source(selected, rival) {
            self.runner = self.runner.max(Some(rival.score));
            #[cfg(any(test, feature = "diagnostics"))]
            {
                self.count += 1;
            }
        }
        if !close || self.shared.as_ref().is_some_and(Vec::is_empty) {
            return;
        }
        let runs = selected.intervals.iter().filter(|r| r.is_certain());
        let mask = self
            .shared
            .get_or_insert_with(|| vec![true; runs.clone().map(|r| r.length as usize).sum()]);
        let mut any = false;
        let mut remaining = mask.as_mut_slice();
        for run in runs {
            let (columns, rest) = remaining.split_at_mut(run.length as usize);
            remaining = rest;
            let mut offset = 0;
            while offset < columns.len() {
                if !columns[offset] {
                    offset += 1;
                    continue;
                }
                let pos = run.reference_start + offset as u64;
                let (agrees, end) = agreement_span(selected, run, pos, rival);
                let until = (end - run.reference_start) as usize;
                if agrees {
                    any = true;
                } else {
                    columns[offset..until].fill(false);
                }
                offset = until;
            }
        }
        if !any {
            mask.clear();
        }
    }
}

fn confidence(best: i32, runner: Option<i32>, atoms: u64, cap: u8) -> MapqEvidence {
    MapqEvidence {
        #[cfg(any(test, feature = "diagnostics"))]
        physical_atoms: atoms,
        #[cfg(any(test, feature = "diagnostics"))]
        aligned_atoms: atoms,
        ..MapqEvidence::new(
            fixed_score(best),
            runner.map(fixed_score),
            atoms.min(u64::from(cap)) as u8,
        )
    }
}

fn aligned(source: &AlignedSource) -> u64 {
    source
        .intervals
        .iter()
        .filter(|i| i.is_match())
        .map(|i| u64::from(i.length))
        .sum()
}

/// Insertion shifts preserve the three-letter score as long as the incoming
/// and departing query bases are identical in that alphabet. Mark the full
/// range movable in either direction without altering the displayed CIGAR.
fn mask_insertions(record: &FragmentRecord<&[u8]>, source: &mut AlignedSource) {
    if !source
        .intervals
        .iter()
        .any(|i| i.op == AlignedOp::Insertion)
    {
        return;
    }
    let count = source.intervals.iter().map(|i| i.length as usize).sum();
    let mut columns = Vec::with_capacity(count);
    for run in &source.intervals {
        for offset in 0..run.length {
            columns.push(AlignedInterval {
                read_start: raw_at(source, run, offset),
                length: 1,
                reference_start: run.reference_start
                    + if run.op == AlignedOp::Insertion {
                        0
                    } else {
                        u64::from(offset)
                    },
                op: run.op,
            });
        }
    }
    // A shift must preserve the observation of every contributor.
    let bases = |column: &AlignedInterval| {
        ReadRole::ALL.map(|role| {
            let offset = column.read_start[role.index()]?;
            let mut b = record.raw_read(role)?.sequence[offset as usize].to_ascii_uppercase();
            if source.orientation.reverses(role) {
                b = crate::output::complement_base(b);
            }
            Some(match (source.chemistry, b) {
                (ChemistryComparison::C2T, b'C') => b'T',
                (ChemistryComparison::G2A, b'G') => b'A',
                _ => b,
            })
        })
    };
    let mut i = 0;
    while i < columns.len() {
        if columns[i].op != AlignedOp::Insertion {
            i += 1;
            continue;
        }
        let start = i;
        while i < columns.len() && columns[i].op == AlignedOp::Insertion {
            i += 1;
        }
        let len = i - start;
        for j in (0..start).rev() {
            if !columns[j].is_match()
                || columns[j].reference_end() != columns[j + 1].reference_start
                || bases(&columns[j]) != bases(&columns[j + len])
            {
                break;
            }
            columns[j].op = AlignedOp::Match { certain: false };
        }
        for j in i..columns.len() {
            if !columns[j].is_match()
                || columns[j - 1].reference_end() != columns[j].reference_start
                || bases(&columns[j]) != bases(&columns[j - len])
            {
                break;
            }
            columns[j].op = AlignedOp::Match { certain: false };
        }
    }
    source.intervals.clear();
    for col in columns {
        if let Some(last) = source.intervals.last_mut()
            && last.op == col.op
            && last.reference_end() == col.reference_start
            && ReadRole::ALL.into_iter().all(|r| {
                let step = if source.orientation.reverses(r) {
                    -1
                } else {
                    1
                };
                last.read_start[r.index()].map(|x| i64::from(x) + step * i64::from(last.length))
                    == col.read_start[r.index()].map(i64::from)
            })
        {
            last.length += 1;
        } else {
            source.intervals.push(col);
        }
    }
}

// Within one capture the assay, raw reads and permissible masks are
// fixed. The signed intercept also determines the unclipped 5' endpoint
// (intercept + 1 on a reversed mate). Do not use a duplicate-grouping
// key here: it can exchange roles and omits the reference union.
#[derive(PartialEq)]
struct Origin {
    contig: u64,
    arm: Arm,
    insert: u64,
    intercepts: [i64; 2],
    union: Range<u64>,
}

impl Origin {
    fn of(
        h: &Hypothesis,
        evidence: FragmentEvidenceView<'_, '_>,
    ) -> Option<(Self, [Range<u64>; 2])> {
        let [s] = h.sources.as_slice() else {
            return None;
        };
        let start = s.intervals.first()?.reference_start;
        let mut end = start;
        let mut insert = None;
        let mut intercepts = [None; 2];
        let mut spans = [0..0, 0..0];
        let mut counts = [0; 2];
        for r in &s.intervals {
            if !r.is_certain() || r.reference_start != end || r.read_start == [None; 2] {
                return None;
            }
            end = r.reference_end();
            if let [Some(a), Some(b)] = r.read_start {
                let length = u64::from(a) + u64::from(b) + 1;
                if insert.replace(length).is_some_and(|old| old != length) {
                    return None;
                }
            }
            for role in ReadRole::ALL {
                let m = role.index();
                let Some(x) = r.read_start[m] else {
                    continue;
                };
                let reverse = s.orientation.reverses(role);
                let intercept = i64::try_from(r.reference_start)
                    .ok()?
                    .checked_add(if reverse { i64::from(x) } else { -i64::from(x) })?;
                if intercepts[m]
                    .replace(intercept)
                    .is_some_and(|old| old != intercept)
                {
                    return None;
                }
                let cycles = r.read_range(role, reverse)?;
                spans[m].start = if counts[m] == 0 {
                    cycles.start
                } else {
                    spans[m].start.min(cycles.start)
                };
                spans[m].end = spans[m].end.max(cycles.end);
                counts[m] += u64::from(r.length);
            }
        }
        let insert = insert?;
        if evidence
            .physical_overlap()
            .is_some_and(|n| n as u64 != insert)
        {
            return None;
        }
        for role in ReadRole::ALL {
            let m = role.index();
            let allowed = evidence.mapping_mask().range(role);
            let span = &spans[m];
            if span.start < allowed.start
                || span.end > allowed.end
                || span.end - span.start != counts[m]
            {
                return None;
            }
        }
        Some((
            Self {
                contig: s.contig_id,
                arm: Arm {
                    orientation: s.orientation,
                    chemistry: s.chemistry,
                },
                insert,
                intercepts: [intercepts[0]?, intercepts[1]?],
                union: start..end,
            },
            spans,
        ))
    }
}

// Only the winning class can affect the runner. Use its full intersection,
// never a transitive chain of pairwise overlaps. Equal unions and fixed
// intercepts mean every clipped terminal column is covered by the other
// mate and no cycle can have been reassigned.
fn retention_class(
    best: &Hypothesis,
    rivals: &[Hypothesis],
    evidence: FragmentEvidenceView<'_, '_>,
) -> Option<Origin> {
    let (key, mut common) = Origin::of(best, evidence)?;
    let mut longest = common.each_ref().map(|s| s.end - s.start);
    let mut found = false;
    for h in rivals {
        let Some((other, ranges)) = Origin::of(h, evidence) else {
            continue;
        };
        if other != key {
            continue;
        }
        found = true;
        for (m, r) in ranges.iter().enumerate() {
            longest[m] = longest[m].max(r.end - r.start);
            common[m].start = common[m].start.max(r.start);
            common[m].end = common[m].end.min(r.end);
            if 2 * common[m].end.saturating_sub(common[m].start) <= longest[m] {
                return None;
            }
        }
    }
    found.then_some(key)
}

pub(crate) fn capture<'a>(
    reference: &CanonicalReference,
    evidence: FragmentEvidenceView<'a, '_>,
    hypotheses: &mut [Hypothesis],
    extra: impl Iterator<Item = Hypothesis>,
    search_limited: bool,
    unknown_direction: Option<crate::mapper::runtime::MapperRunContext<'_>>,
) -> CapturedFragmentRecord<&'a [u8]> {
    let mut record = build_record_shell(evidence);
    record.search_limited = search_limited;
    #[cfg(any(test, feature = "diagnostics"))]
    let mut diagnostics = PlacementEvidence {
        fragment: None,
        sources: Vec::new(),
        transitions: Vec::new(),
    };
    if let Some((best, rivals)) = deduplicate(hypotheses).split_first_mut() {
        if let Some((k, _)) = rivals
            .iter()
            .enumerate()
            .min_by(|(_, a), (_, b)| compare(reference, a, b))
            && compare(reference, &rivals[k], best).is_lt()
        {
            std::mem::swap(best, &mut rivals[k]);
        }
        // Identity reduction intersects breakpoint guards. Mask movable
        // insertions before testing the selected conversion on fixed columns.
        let direction = unknown_direction.map(|ctx| {
            for selected in &mut best.sources {
                mask_insertions(&record, selected);
            }
            super::fragment::direction_margin(ctx, evidence, &best.sources)
        });
        if direction.is_some_and(|margin| margin < 0) {
            // The observed columns contradict this conversion. No other
            // placement has won, so emit the usual unplaced record.
            return CapturedFragmentRecord::from_mapper(
                record,
                #[cfg(any(test, feature = "diagnostics"))]
                diagnostics,
            );
        }
        let origin = if rivals.is_empty() {
            None
        } else {
            retention_class(best, rivals, evidence)
        };
        // Paths that differ only in retention still compete for individual
        // columns, but they are not distinct origins for fragment MAPQ.
        let competes = |other: &Hypothesis| {
            !origin.as_ref().is_some_and(|key| {
                Origin::of(other, evidence).is_some_and(|(other, _)| other == *key)
            })
        };
        // Diagnostics can borrow the streamed pairs to describe them, but
        // must not feed them back through ranking or identity reduction.
        #[cfg(feature = "diagnostics")]
        let extra = {
            let mut extra = extra;
            let mut traced = Vec::new();
            if crate::diagnostics::active() {
                traced.extend(&mut extra);
                let all = rivals.iter().chain(&traced);
                super::pipeline::trace::placement(
                    evidence,
                    best,
                    all.clone().filter(|h| competes(h)),
                );
                if all.clone().any(|h| h.score == best.score)
                    && best
                        .sources
                        .iter()
                        .any(|s| s.chemistry != ChemistryComparison::Dna)
                {
                    let close = all
                        .filter(|h| best.score.saturating_sub(h.score) < AGREEMENT_MARGIN)
                        .collect::<Vec<_>>();
                    record_state_dependent_mask(&record, reference, best, &close);
                }
            }
            traced.into_iter().chain(extra)
        };
        let mut runner = None;
        #[cfg(any(test, feature = "diagnostics"))]
        let mut count = 0;
        let mut sources = std::mem::take(&mut best.sources);
        if direction.is_none() {
            for selected in &mut sources {
                mask_insertions(&record, selected);
            }
        }
        // A conversion tie withholds every source. Keep the original
        // support and fragment rivals for diagnostics, but no source mask.
        let atoms = sources.iter().map(aligned).sum();
        let direction_tie = direction == Some(0);
        if direction_tie {
            sources.clear();
        }
        let mut measured: Vec<SourceEvidence> = (0..sources.len())
            .map(|_| SourceEvidence::default())
            .collect();
        let mut observe = |h: &Hypothesis| {
            if competes(h) {
                #[cfg(any(test, feature = "diagnostics"))]
                {
                    count += 1;
                }
                runner = runner.max(Some(h.score));
            }
            let close = best.score.saturating_sub(h.score) < AGREEMENT_MARGIN;
            for (s, ev) in sources.iter().zip(&mut measured) {
                ev.observe(s, h, close);
            }
        };
        for h in rivals {
            observe(h);
        }
        for h in extra {
            observe(&h);
        }
        // A missing seed is no evidence for a conversion. Bound confidence
        // by its measured support without inventing a competing placement.
        let cap = direction.map_or(MAX_MAPQ, |margin| {
            margin_phred(fixed_score(margin), 0).clamp(0, i128::from(MAX_MAPQ)) as u8
        });
        let confidence = |runner, atoms| confidence(best.score, runner, atoms, cap);
        record.equal_best_distinct_identity = direction_tie || runner == Some(best.score);
        let ev = confidence(runner, atoms);
        record.mapq = ev.mapq(record.equal_best_distinct_identity);
        #[cfg(any(test, feature = "diagnostics"))]
        {
            diagnostics.fragment = Some(MapqEvidence {
                observed_competitors: count,
                ..ev
            });
        }
        let split = sources.len() > 1;
        let mut measured = measured.into_iter();
        sources.retain_mut(|selected| {
            let ev = measured.next().unwrap();
            let shared = ev.shared.as_ref().map(|mask| shared_ranges(selected, mask));
            if !supported_span(selected, shared.as_deref(), split) {
                return false;
            }
            // The original evidence decides which placement wins. Withheld
            // columns cannot qualify the reported span for calling or supply
            // a duplicate endpoint on the strength of a single common base.
            let atoms = aligned(selected);
            if shared.is_some() && 2 * atoms < super::MIN_PLACEMENT_SCORE as u64 {
                return false;
            }
            let support = confidence(ev.runner, atoms);
            selected.tied = ev.runner == Some(best.score);
            selected.has_shared_coordinates = shared.is_some();
            selected.mapq = support.mapq(selected.tied);
            if atoms >= MIN_ALIGNED_COLUMNS
                && direction.is_none_or(|margin| margin >= AGREEMENT_MARGIN)
            {
                selected.acceptance =
                    Some(shared.map_or(BaseAcceptance::Unrivaled, BaseAcceptance::Shared));
            }
            #[cfg(any(test, feature = "diagnostics"))]
            diagnostics.sources.push(MapqEvidence {
                observed_competitors: ev.count,
                ..support
            });
            true
        });
        // An unplaced fragment has no selected position in the archive.
        // The observed competition remains available in the diagnostic trace.
        if sources.is_empty() {
            record.equal_best_distinct_identity = false;
            record.mapq = 0;
        }
        record.sources = sources;
        #[cfg(any(test, feature = "diagnostics"))]
        for pair in record.sources.windows(2) {
            let same_mate = ReadRole::ALL.into_iter().any(|role| {
                pair.iter().all(|s| {
                    s.intervals
                        .iter()
                        .any(|r| r.read_start[role.index()].is_some())
                })
            });
            diagnostics.transitions.push(if same_mate {
                SegmentTransitionKind::ObservedSplit
            } else {
                SegmentTransitionKind::UnobservedTransition
            });
        }
    }
    CapturedFragmentRecord::from_mapper(
        record,
        #[cfg(any(test, feature = "diagnostics"))]
        diagnostics,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
    use crate::fragment_record::{
        GenomicOrientation, MoleculeGroupingPolicy, MoleculeKey, MoleculeKeyDerivability,
    };
    use crate::input::{FastqInput, InputReader};

    const ARM: Arm = Arm {
        orientation: GenomicOrientation::Forward,
        chemistry: ChemistryComparison::C2T,
    };

    fn run(queries: Vec<Hypothesis>, search_limited: bool) -> CapturedFragmentRecord {
        run_with_reads(
            queries,
            search_limited,
            [b"CTCT".repeat(20), b"CGGA".repeat(20)],
        )
    }

    fn run_with_reads(
        mut queries: Vec<Hypothesis>,
        search_limited: bool,
        reads: [Vec<u8>; 2],
    ) -> CapturedFragmentRecord {
        let dir = tempfile::tempdir().unwrap();
        let paths = ["r1", "r2"].map(|name| dir.path().join(name));
        for (path, seq) in paths.iter().zip(reads) {
            std::fs::write(
                path,
                [b"@pair\n".as_slice(), &seq, b"\n+\n", &[b'I'; 80], b"\n"].concat(),
            )
            .unwrap();
        }
        let batch = InputReader::new(vec![FastqInput::paired(&paths[0], &paths[1])], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
            .with_primer_lengths([3, 3])
            .interpret(raw);
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        let fasta = dir.path().join("reference.fa");
        let root = dir.path().join("ref");
        let mut sequence = [b'T'; 1024];
        sequence[600..677].copy_from_slice(&b"CTCT".repeat(20)[3..]);
        std::fs::write(&fasta, [b">ref\n", sequence.as_slice(), b"\n"].concat()).unwrap();
        crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        capture(
            &reference,
            evidence,
            &mut queries,
            std::iter::empty(),
            search_limited,
            None,
        )
        .into_owned()
    }

    fn interval(position: u64, a: Option<u32>, b: Option<u32>, length: u32) -> AlignedInterval {
        AlignedInterval {
            op: AlignedOp::Match { certain: true },
            length,
            read_start: [a, b],
            reference_start: position,
        }
    }

    fn columns(s: &AlignedSource) -> impl Iterator<Item = (u64, [Option<u32>; 2], u8)> + '_ {
        s.intervals.iter().flat_map(move |i| {
            (0..i.length).map(move |k| {
                let op = match i.op {
                    AlignedOp::Match { .. } => 0,
                    AlignedOp::Insertion => 1,
                    AlignedOp::Deletion => 2,
                };
                (
                    i.reference_start + if op == 1 { 0 } else { u64::from(k) },
                    raw_at(s, i, k),
                    op,
                )
            })
        })
    }

    #[test]
    fn interval_order_matches_expanded_columns() {
        for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
            let arm = Arm { orientation, ..ARM };
            let mut paths = Vec::new();
            for op in [
                AlignedOp::Match { certain: true },
                AlignedOp::Insertion,
                AlignedOp::Deletion,
            ] {
                for reads in [[Some(20), None], [None, Some(20)], [Some(20); 2], [None; 2]] {
                    let run = AlignedInterval {
                        op,
                        length: 6,
                        read_start: reads,
                        reference_start: 100,
                    };
                    let whole = source(0, arm, vec![run]);
                    for split in 0..=run.length {
                        let first = AlignedInterval {
                            length: split,
                            ..run
                        };
                        let mut last = AlignedInterval {
                            length: run.length - split,
                            reference_start: first.reference_end(),
                            read_start: raw_at(&whole, &run, split),
                            ..run
                        };
                        if last.is_match() {
                            last.op = AlignedOp::Match { certain: false };
                        }
                        paths.push(source(0, arm, vec![first]));
                        paths.push(source(0, arm, vec![first, last]));
                        last.reference_start += 1;
                        paths.push(source(0, arm, vec![first, last]));
                    }
                }
            }
            for a in &paths {
                for b in &paths {
                    assert_eq!(
                        path_order(a, b),
                        columns(a).cmp(columns(b)),
                        "{a:?} vs {b:?}"
                    );
                }
            }
        }
    }

    fn pair(x: u64, y: u64) -> Hypothesis {
        Hypothesis::new(
            300,
            vec![source(
                0,
                ARM,
                vec![
                    interval(x, Some(3), None, 77),
                    interval(y, None, Some(79), 77),
                ],
            )],
        )
    }

    fn retained(a: Range<u32>) -> Hypothesis {
        let mut h = pair(103, 200);
        let runs = &mut h.sources[0].intervals;
        runs.clear();
        if a.start > 3 {
            runs.push(interval(103, None, Some(79), a.start - 3));
        }
        runs.push(interval(
            100 + u64::from(a.start),
            Some(a.start),
            Some(82 - a.start),
            a.end - a.start,
        ));
        if a.end < 80 {
            runs.push(interval(
                100 + u64::from(a.end),
                None,
                Some(82 - a.end),
                80 - a.end,
            ));
        }
        h
    }

    #[test]
    fn a_common_span_must_supply_its_own_support() {
        for n in [1, 11, 12, 19, 20] {
            let r = run(vec![retained(3..43), retained(43 - n..80)], false);
            let ev = r.evidence().fragment.unwrap();
            assert_eq!(ev.best_competitor_score, Some(ev.best_score));
            let r = r.as_record();
            r.validate().unwrap();
            if n < 12 {
                assert!(r.sources.is_empty());
                assert!(ReadRole::ALL
                    .iter()
                    .all(|&role| r.molecule_endpoint(role).is_none()));
            } else {
                assert_eq!(r.sources[0].reference_range(), 143 - u64::from(n)..143);
                assert_eq!(r.sources[0].accepts(142), n >= 20);
            }
        }
    }

    #[test]
    fn retention_changes_do_not_move_endpoints_or_restore_disputed_columns() {
        let one = run(vec![retained(3..80)], false).into_record();
        let key = one.molecule_key(MoleculeGroupingPolicy::Coordinate);
        let mut expected = None;
        for order in [
            [0, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ] {
            let hits = order.map(|i| retained([3..80, 4..80, 3..79].into_iter().nth(i).unwrap()));
            let record = run(hits.into(), false).into_record();
            assert_eq!(record.validate(), Ok(()));
            assert_eq!(record.molecule_key(MoleculeGroupingPolicy::Coordinate), key);
            assert!(!record.equal_best_distinct_identity);
            assert_eq!(record.mapq, 60);
            assert!(!record.sources[0].accepts(103));
            assert_eq!(record.certain_coordinate(ReadRole::R2, 78), Some(104));
            assert!(!record.sources[0].accepts(179));
            assert_eq!(
                record.sources[0].acceptance,
                Some(BaseAcceptance::Shared(std::iter::once(104..179).collect()))
            );
            if let Some(earlier) = &expected {
                assert_eq!(earlier, &record.sources);
            }
            expected = Some(record.sources);
        }
    }

    #[test]
    fn retention_requires_a_common_majority_across_the_entire_class() {
        for ranges in [
            [3..45, 17..59, 31..73],
            [17..59, 31..73, 3..45],
            [31..73, 3..45, 17..59],
        ] {
            let record = run(ranges.map(retained).into(), false).into_record();
            assert!(record.equal_best_distinct_identity);
            assert_eq!(record.mapq, 0);
            record.validate().unwrap();
        }
        for ranges in [[3..45, 17..59], [17..59, 31..73]] {
            assert_eq!(run(ranges.map(retained).into(), false).as_record().mapq, 60);
        }
    }

    #[test]
    fn a_common_start_cannot_hide_another_insert_mask_indel_or_chemistry() {
        for k in 0..6 {
            let mut b = retained(4..80);
            let s = &mut b.sources[0];
            match k {
                0 => s.intervals[1].read_start[0] = Some(3),
                1 => s.intervals[0].op = AlignedOp::Insertion,
                2 => s.chemistry = ChemistryComparison::G2A,
                3 => s.intervals[1].op = AlignedOp::Match { certain: false },
                4 => s.intervals[1].length -= 1,
                _ => s.intervals[1].read_start[0] = Some(2),
            }
            let captured = run(vec![retained(3..80), b], false);
            let ev = captured.evidence().fragment.unwrap();
            assert_eq!(ev.best_competitor_score, Some(ev.best_score), "case {k}");
            let record = captured.into_record();
            assert_eq!(record.mapq, 0);
            assert_eq!(
                record.equal_best_distinct_identity,
                !record.sources.is_empty()
            );
            record.validate().unwrap();
        }
        let limited = run(vec![retained(3..80), retained(3..79)], true);
        assert_eq!(limited.as_record().mapq, 60);
        assert!(!limited.as_record().sources[0].accepts(179));
    }

    #[test]
    fn duplicate_nominations_intersect_certainty_across_partitions() {
        let a = pair(103, 200);
        let mut b = pair(103, 200);
        let runs = &mut b.sources[0].intervals;
        runs[0].length = 48;
        let mut end = interval(151, Some(51), None, 29);
        end.op = AlignedOp::Match { certain: false };
        runs.insert(1, end);
        let c = run(vec![a, b], false);
        assert_eq!(c.evidence().fragment.unwrap().observed_competitors, 0);
        assert_eq!(c.evidence().sources[0].observed_competitors, 0);
        assert_eq!(c.as_record().mapq, 60);
        assert_eq!(
            c.as_record().certain_coordinate(ReadRole::R1, 50),
            Some(150)
        );
        assert_eq!(c.as_record().certain_coordinate(ReadRole::R1, 51), None);
    }

    #[test]
    fn raw_and_physical_ends_survive_trim_and_capture() {
        let captured = run(vec![pair(103, 200)], false);
        let record = captured.as_record();
        assert_eq!(record.validate(), Ok(()));
        assert_eq!(record.validate_bases(), Ok(()));
        assert_eq!(record.r1.sequence, b"CTCT".repeat(20));
        assert_eq!(record.r2.as_ref().unwrap().sequence, b"CGGA".repeat(20));
        assert_eq!(record.r1.quality, [b'I'; 80]);
        assert_eq!(record.r2.as_ref().unwrap().quality, [b'I'; 80]);
        assert_eq!(record.certain_coordinate(ReadRole::R1, 2), None);
        assert_eq!(record.certain_coordinate(ReadRole::R1, 3), Some(103));
        assert_eq!(record.certain_coordinate(ReadRole::R2, 3), Some(276));
        let MoleculeKeyDerivability::Complete(MoleculeKey::Pair([left, right])) =
            record.molecule_key(MoleculeGroupingPolicy::Coordinate)
        else {
            panic!("missing pair key")
        };
        assert_eq!((left.unclipped_5p, right.unclipped_5p), (100, 280));
        assert_eq!((record.mapq, record.sources[0].mapq), (60, 60));
        assert_eq!(captured.evidence().sources[0].aligned_atoms, 154);
    }

    #[test]
    fn all_close_placements_must_agree_on_raw_coordinate_and_chemistry() {
        let a = run(vec![pair(100, 800), pair(100, 300)], false).into_record();
        let b = run(vec![pair(100, 300), pair(100, 800)], false).into_record();
        assert_eq!(a, b);
        assert!(a.equal_best_distinct_identity && a.sources[0].tied);
        assert_eq!(a.mapq, 0);
        assert!(a.sources[0].accepts(100));
        assert!(!a.sources[0].accepts(300));
        for change in 0..3 {
            let mut third = pair(100, 900);
            third.score -= 5;
            match change {
                0 => third.sources[0].chemistry = ChemistryComparison::G2A,
                1 => third.sources[0].orientation = GenomicOrientation::Reverse,
                _ => third.sources[0].intervals[0].reference_start += 1,
            }
            let a = run(vec![pair(100, 300), pair(100, 800), third], false).into_record();
            assert!(a.sources.is_empty());
            assert_eq!(a.mapq, 0);
            assert!(!a.equal_best_distinct_identity);
        }
    }

    #[test]
    fn conversion_state_does_not_break_a_tie_or_change_shared_columns() {
        let capture_state = |first, second| {
            let mut reads = [b"CTCT".repeat(20), b"CGGA".repeat(20)];
            reads[0][10] = first;
            reads[1][21] = second;
            run_with_reads(vec![pair(100, 880), pair(600, 880)], true, reads).into_record()
        };
        let retained = capture_state(b'C', b'G');
        let converted = capture_state(b'T', b'A');
        assert_eq!(retained.mapq, 0);
        assert_eq!(converted.mapq, retained.mapq);
        assert_eq!(converted.sources, retained.sources);
        assert!(!converted.sources[0].accepts(107));
        assert!(converted.sources[0].accepts(938));
    }

    #[test]
    fn shifted_junction_keeps_origin_confidence_but_withholds_boundary_bases() {
        let split = |shift: u32| {
            Hypothesis::new(
                120,
                vec![
                    source(0, ARM, vec![interval(100, Some(3), None, 40 + shift)]),
                    source(
                        0,
                        ARM,
                        vec![interval(
                            500 + u64::from(shift),
                            Some(43 + shift),
                            None,
                            37 - shift,
                        )],
                    ),
                ],
            )
        };
        let a = run(vec![split(3), split(0)], false).into_record();
        assert!(a.equal_best_distinct_identity);
        assert_eq!(a.mapq, 0);
        assert!(a.sources.iter().all(|s| !s.tied && s.mapq >= 20));
        assert!(a.sources[0].accepts(139));
        assert!(!a.sources[1].accepts(502));
        assert!(a.sources[1].accepts(503));
    }

    #[test]
    fn close_paths_intersect_raw_observations_without_filling_the_insert() {
        let far = 1u64 << 34;
        let selected = source(
            0,
            ARM,
            vec![
                interval(100, Some(3), None, 6),
                interval(106, Some(9), None, 4),
                interval(far, None, Some(20), 10),
            ],
        );
        let rival = |runs| Hypothesis::new(30, vec![source(0, ARM, runs)]);
        let left = rival(vec![
            interval(101, Some(4), None, 8),
            interval(far, None, Some(20), 5),
        ]);
        let right = rival(vec![
            interval(100, Some(3), None, 3),
            interval(105, Some(8), None, 5),
            interval(far + 3, None, Some(17), 7),
        ]);
        for paths in [[&left, &right], [&right, &left]] {
            let mut evidence = SourceEvidence::default();
            for path in paths {
                evidence.observe(&selected, path, true);
            }
            let ranges = shared_ranges(&selected, evidence.shared.as_ref().unwrap());
            assert_eq!(ranges, [101..103, 105..109, far + 3..far + 5]);
        }
    }

    #[test]
    fn split_rivals_agree_only_on_the_same_raw_pairs_in_either_orientation() {
        for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
            let arm = Arm { orientation, ..ARM };
            let run = interval(100, Some(40), Some(40), 32);
            let selected = source(0, arm, vec![run]);
            let part = |offset, length| AlignedInterval {
                reference_start: 100 + u64::from(offset),
                read_start: raw_at(&selected, &run, offset),
                length,
                ..run
            };
            let mut wrong = part(8, 9);
            wrong.read_start[1] = None;
            let mut guarded = part(21, 3);
            guarded.op = AlignedOp::Match { certain: false };
            let mut rival = Hypothesis::new(
                50,
                vec![
                    source(0, arm, vec![part(17, 4), guarded, part(24, 8)]),
                    source(0, arm, vec![part(2, 6), wrong]),
                ],
            );
            for _ in 0..2 {
                let mut evidence = SourceEvidence::default();
                evidence.observe(&selected, &rival, true);
                let ranges = shared_ranges(&selected, evidence.shared.as_ref().unwrap());
                assert_eq!(ranges, [102..108, 117..121, 124..132]);
                rival.sources.reverse();
            }
        }
    }

    #[test]
    fn a_shared_diagonal_requires_a_common_reference_and_raw_column() {
        let reverse = |pos, raw| source(0, ARM, vec![interval(pos, None, Some(raw), 24)]);
        let a = reverse(100, 70);
        assert!(same_origin(&a, &reverse(103, 67)));
        assert!(!same_origin(&a, &reverse(123, 47)));
        assert!(!same_origin(&a, &reverse(124, 46)));
        assert!(!same_origin(&a, &reverse(123, 48)));
        assert!(!same_origin(
            &a,
            &source(0, ARM, vec![interval(123, Some(47), None, 24)])
        ));
        let mut changed = reverse(100, 70);
        changed.chemistry = ChemistryComparison::G2A;
        assert!(!same_origin(&a, &changed));
    }

    #[test]
    fn a_split_rival_reassigning_an_arm_competes_with_an_overextended_clip() {
        let mut long = pair(100, 300);
        long.sources[0].intervals.truncate(1);
        let mut split = pair(100, 300);
        split.sources[0].intervals.truncate(1);
        split.sources[0].intervals[0].length = 52;
        split
            .sources
            .push(source(0, ARM, vec![interval(500, Some(55), None, 25)]));
        assert!(!retains_source(&long.sources[0], &split));
        let mut gapped = long.sources[0].clone();
        gapped.intervals[0].length = 52;
        gapped.intervals.push(AlignedInterval {
            op: AlignedOp::Insertion,
            ..interval(152, Some(55), None, 1)
        });
        gapped.intervals.push(interval(152, Some(56), None, 24));
        assert!(!same_origin(&long.sources[0], &gapped));
        assert!(same_origin(&gapped, &gapped));
    }

    #[test]
    fn only_moved_split_pieces_compete_for_source_confidence() {
        let split = |x, y, score| {
            let mut h = pair(x, 300);
            h.score = score;
            h.sources[0].intervals[0].length = 40;
            h.sources
                .push(source(0, ARM, vec![interval(y, Some(43), None, 37)]));
            h
        };
        for move_first in [false, true] {
            let mut hits = vec![split(100, 500, 300), split(100, 700, 300)];
            if move_first {
                hits.push(split(200, 500, 299));
            }
            let captured = run(hits, true);
            let r = captured.as_record();
            assert_eq!(r.mapq, 0);
            assert_eq!(r.sources[0].accepts(110), !move_first);
            assert_eq!(r.sources[0].mapq, if move_first { 2 } else { 60 });
            assert!(r.sources[0].accepts(310));
            assert_eq!(r.sources.len(), 1);
            assert_eq!(r.certain_coordinate(ReadRole::R1, 43), None);
            assert_eq!(r.certain_coordinate(ReadRole::R2, 79), Some(300));
            let ev = captured.evidence();
            assert_eq!(ev.sources[0].observed_competitors, u64::from(move_first));
            assert_eq!(ev.sources.len(), 1);
            assert_eq!(
                ev.fragment.unwrap().observed_competitors,
                1 + u64::from(move_first)
            );
        }
    }

    #[test]
    fn a_shared_mate_preserves_three_letter_coordinates_and_endpoint_key() {
        let a = run(vec![pair(100, 880), pair(600, 880)], false).into_record();
        let b = run(vec![pair(600, 880), pair(100, 880)], false).into_record();
        assert_eq!(a, b);
        assert_eq!(a.sources[0].reference_range(), 880..957);
        let MoleculeKeyDerivability::Complete(MoleculeKey::OneMate(end)) =
            a.molecule_key(MoleculeGroupingPolicy::Coordinate)
        else {
            panic!("a disputed coordinate cannot be a duplicate endpoint")
        };
        assert_eq!(end.unclipped_5p, 960);
        assert_eq!(a.molecule_endpoint(ReadRole::R1), None);
        assert_eq!((a.mapq, a.sources[0].mapq), (0, 0));
        assert!(a.sources[0].tied && a.equal_best_distinct_identity);
        assert!(!a.sources[0].accepts(100));
        assert!(a.sources[0].accepts(880));
        let mut lower = pair(600, 880);
        lower.score -= 1;
        let c = run(vec![lower, pair(100, 880)], false).into_record();
        assert_eq!(c.sources[0].reference_range(), 880..957);
        assert_eq!(
            a.molecule_key(MoleculeGroupingPolicy::Coordinate),
            c.molecule_key(MoleculeGroupingPolicy::Coordinate)
        );
        assert!(!c.equal_best_distinct_identity);
    }

    #[test]
    fn measured_margin_controls_only_the_disputed_mate() {
        for (score, mapq, accepted) in [
            (290, 21, true),
            (294, 13, true),
            (295, 10, false),
            (300, 0, false),
        ] {
            let mut rival = pair(100, 500);
            rival.score = score;
            let a = run(vec![pair(100, 300), rival], false).into_record();
            assert!(a.sources[0].accepts(100));
            assert_eq!(a.sources[0].accepts(300), accepted);
            assert_eq!((a.mapq, a.sources[0].mapq), (mapq, mapq));
            assert_eq!(a.equal_best_distinct_identity, score == 300);
        }
    }

    #[test]
    fn search_limit_and_periodicity_do_not_change_confidence_or_acceptance() {
        let periodic = || {
            let mut h = pair(100, 300);
            h.sources[0].chemistry = ChemistryComparison::Dna;
            h.sources[0].intervals.truncate(1);
            h
        };
        let mut limited = run(vec![periodic()], true).into_record();
        assert!(limited.search_limited);
        assert_eq!((limited.mapq, limited.sources[0].mapq), (60, 60));
        assert!(limited.sources[0].accepts(100));
        limited.search_limited = false;
        assert_eq!(limited, run(vec![periodic()], false).into_record());
    }

    #[test]
    fn discordant_pair_competes_with_its_own_anchor() {
        let mut single = pair(100, 300);
        let mate = single.sources[0].intervals.pop().unwrap();
        let mut discordant = pair(100, 300);
        discordant.score = 302;
        discordant.sources = vec![single.sources[0].clone(), source(1, ARM, vec![mate])];
        let record = run(vec![single, discordant], false).into_record();
        assert_eq!(record.mapq, 4);
        assert_eq!(record.sources[0].mapq, 60);
        assert_eq!(record.sources.len(), 1);
        assert_eq!(record.molecule_endpoint(ReadRole::R2), None);
    }

    #[test]
    fn joined_mates_share_support_but_discordant_sources_have_independent_competitors() {
        let mut short = pair(100, 300);
        short.sources[0].intervals[1].length = 17;
        let a = run(vec![short], false).into_record();
        assert!(a.sources[0].accepts(310));
        let mut q = pair(100, 300);
        let mate = q.sources[0].intervals.pop().unwrap();
        q.sources.push(source(1, ARM, vec![mate]));
        let mut rival = pair(100, 500);
        let mate = rival.sources[0].intervals.pop().unwrap();
        rival.sources.push(source(1, ARM, vec![mate]));
        rival.score -= 1;
        let a = run(vec![q, rival], false).into_record();
        assert!(a.sources[0].accepts(100));
        assert_eq!(a.sources.len(), 1);
        assert_eq!(a.sources[0].mapq, 60);
        assert_eq!(a.molecule_endpoint(ReadRole::R2), None);
        assert_eq!(a.mapq, 2);
    }

    #[test]
    fn split_source_preserves_independent_support_for_the_joined_mate() {
        let mut q = pair(100, 300);
        q.sources = vec![
            source(0, ARM, vec![interval(100, Some(3), None, 40)]),
            source(
                1,
                ARM,
                vec![
                    interval(500, Some(43), None, 37),
                    interval(600, None, Some(79), 77),
                ],
            ),
        ];
        let mut rival = Hypothesis::new(299, q.sources.clone());
        rival.sources[0].intervals[0].reference_start += 10;
        rival.sources[1].intervals[0].reference_start += 10;
        let a = run(vec![q, rival], false).into_record();
        assert_eq!(a.sources.len(), 1);
        assert_eq!(a.sources[0].reference_range(), 600..677);
        assert!(a.sources[0].accepts(610));
        assert_eq!(a.molecule_endpoint(ReadRole::R1), None);
        assert_eq!(a.validate(), Ok(()));
    }

    #[test]
    fn diagnostics_count_rivals_outside_the_winning_origin() {
        let result = run(
            vec![
                pair(100, 300),
                pair(100, 300),
                pair(200, 400),
                pair(200, 400),
                pair(300, 500),
            ],
            false,
        );
        let evidence = result.evidence();
        assert_eq!(evidence.fragment.unwrap().observed_competitors, 2);
        assert!(evidence.sources.is_empty());
        assert!(result.as_record().sources.is_empty());
        let partial = run(
            vec![
                pair(100, 300),
                pair(100, 300),
                pair(100, 400),
                pair(100, 500),
            ],
            false,
        );
        assert_eq!(partial.evidence().sources[0].observed_competitors, 2);
        assert_eq!(partial.as_record().sources[0].reference_range(), 100..177);
    }

    #[test]
    fn repeated_discovery_of_same_assignment_is_not_a_competitor() {
        let mut q = pair(100, 300);
        q.score -= 1;
        let a = run(vec![q, pair(100, 300), pair(100, 300)], false).into_record();
        assert!(!a.equal_best_distinct_identity);
        assert_eq!(a.mapq, 60);
        assert_eq!(a.sources[0].acceptance, Some(BaseAcceptance::Unrivaled));
    }

    #[test]
    fn discordant_mates_and_split_pieces_keep_distinct_transition_kinds() {
        let mut q = pair(100, 300);
        q.sources = vec![
            source(0, ARM, vec![interval(100, Some(3), None, 40)]),
            source(1, ARM, vec![interval(500, Some(43), None, 37)]),
            source(2, ARM, vec![interval(300, None, Some(79), 77)]),
        ];
        let result = run(vec![q], false);
        assert_eq!(
            result.evidence().transitions,
            [
                SegmentTransitionKind::ObservedSplit,
                SegmentTransitionKind::UnobservedTransition
            ]
        );
        let count = |role| {
            result
                .as_record()
                .sources
                .iter()
                .map(|s| s.mate_alignments(role).count())
                .sum::<usize>()
        };
        assert_eq!((count(ReadRole::R1), count(ReadRole::R2)), (2, 1));
    }

    #[test]
    fn shared_insertions_compare_both_contributors_in_either_order() {
        // In reference order the inserted column is (A,C) or (C,A)
        // and its neighbouring match is (C,C).
        for (left, right) in [(b"AC", b"GG"), (b"CC", b"GT"), (b"CC", b"GG")] {
            let batch = super::super::regression::adapter_pair(left, right);
            let raw = batch.fragment(0).unwrap();
            let interpretation = FragmentInterpreter::new([MateAdapter::None; 2]).interpret(raw);
            let record = build_record_shell(FragmentEvidenceView::new(raw, &interpretation));
            let mut ins = interval(100, Some(0), Some(1), 1);
            ins.op = AlignedOp::Insertion;
            let mut s = source(0, ARM, vec![ins, interval(100, Some(1), Some(0), 1)]);
            mask_insertions(&record, &mut s);
            assert_eq!(s.intervals[1].is_certain(), left != b"CC" || right != b"GG");
        }
    }

    #[test]
    fn ambiguous_insertions_keep_display_geometry_but_lose_call_support() {
        let mut q = pair(100, 300);
        let mut ins = interval(140, Some(43), None, 1);
        ins.op = AlignedOp::Insertion;
        q.sources[0].intervals = vec![
            interval(100, Some(3), None, 40),
            ins,
            interval(140, Some(44), None, 36),
        ];
        let a = run(vec![q], false).into_record();
        assert!(a.sources[0].intervals.iter().all(|i| !i.is_certain()));
        assert_eq!(a.sources[0].intervals[1], ins);
        assert_eq!(a.sources[0].mate_alignments(ReadRole::R1).count(), 1);
    }
}
