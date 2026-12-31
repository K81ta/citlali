//! Project the selected placement onto the original FASTQ observations.
//! Reference offsets here are local to the contig. The search uses global offsets.
use super::Arm;
use crate::fragment::FragmentEvidenceView;
use crate::fragment_record::{
    AlignedInterval, AlignedOp, AlignedSource, BaseAcceptance, CapturedFragmentRecord,
    ChemistryComparison, FragmentRecord, MIN_CORRESPONDENCE_QUALITY,
};
use crate::input::ReadRole;
use crate::mapper::mapq::MapqEvidence;
use crate::mapper::record::build_record_shell;
#[cfg(any(test, feature = "diagnostics"))]
use crate::mapper::{model::SegmentTransitionKind, record::PlacementEvidence};
use crate::reference::CanonicalReference;
use std::cmp::Ordering;
use std::ops::Range;

pub(crate) struct Hypothesis {
    pub(crate) score: i32,
    pub(crate) sources: Vec<AlignedSource>,
    /// Upper bounds on the whole score of unseen competitors that could
    /// move R1 and R2, respectively. A missing pair inherits the fragment
    /// bound. Splitting or joining sources never changes the mate order.
    pub(crate) unseen: Option<[Option<i32>; 2]>,
    /// Additional competitors preserving the split, indexed by source.
    /// A whole-read rival still applies to every piece of its mate.
    pub(crate) split_bounds: Vec<[Option<i32>; 2]>,
}

impl Hypothesis {
    pub(super) fn new(score: i32, sources: Vec<AlignedSource>) -> Self {
        Self {
            score,
            sources,
            unseen: None,
            split_bounds: Vec::new(),
        }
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

    /// Dropped pair combinations and unscoped fragment limits cannot be
    /// discarded when a single arm has its own repeat bound.
    pub(super) fn bounds(
        &self,
        index: usize,
        source: &AlignedSource,
        fragment: Option<i32>,
    ) -> [Option<i32>; 2] {
        let Some(unseen) = self.unseen else {
            return [fragment; 2];
        };
        if fragment > unseen[0].max(unseen[1])
            && self
                .split_bounds
                .iter()
                .flatten()
                .all(|&limit| fragment > limit)
        {
            return [fragment; 2];
        }
        ReadRole::ALL.map(|role| {
            let m = role.index();
            let split = self.split_bounds.get(index).and_then(|v| v[m]);
            source.read_ranges(role).next().and(unseen[m].max(split))
        })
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

fn identity(a: &AlignedSource, b: &AlignedSource) -> Ordering {
    let key = |i: &AlignedInterval| {
        let op = match i.op {
            AlignedOp::Match { .. } => 0,
            AlignedOp::Insertion => 1,
            AlignedOp::Deletion => 2,
        };
        (i.reference_start, i.read_start, op, i.length)
    };
    (a.contig_id, a.orientation, a.chemistry as u8)
        .cmp(&(b.contig_id, b.orientation, b.chemistry as u8))
        .then_with(|| a.intervals.iter().map(key).cmp(b.intervals.iter().map(key)))
}

// Breakpoint guards can partition the same physical run differently.
// Certainty is evidence about a placement, not part of its identity.
fn same_path(a: &AlignedSource, b: &AlignedSource) -> bool {
    if identity(a, b).is_eq() {
        return true;
    }
    if a.contig_id != b.contig_id
        || a.orientation != b.orientation
        || a.chemistry != b.chemistry
        || a.intervals[0].reference_start != b.intervals[0].reference_start
    {
        return false;
    }
    fn columns(s: &AlignedSource) -> impl Iterator<Item = (u64, [Option<u32>; 2], bool)> + '_ {
        s.intervals.iter().flat_map(move |i| {
            (0..i.length).map(move |k| {
                let insertion = i.op == AlignedOp::Insertion;
                let pos = i.reference_start + if insertion { 0 } else { u64::from(k) };
                (pos, raw_at(s, i, k), insertion)
            })
        })
    }
    columns(a).eq(columns(b))
}

pub(super) fn same_identity(a: &Hypothesis, b: &Hypothesis) -> bool {
    a.sources.len() == b.sources.len()
        && a.sources
            .iter()
            .zip(&b.sources)
            .all(|(x, y)| same_path(x, y))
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
    key(a).cmp(&key(b)).then_with(|| {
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
        columns(a).cmp(columns(b))
    })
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
        return identity(a, b).is_eq();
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
            s.read_ranges(role)
                .map(|(_, r)| r.end - r.start)
                .sum::<u64>()
        };
        let n = observed(a);
        n == 0 || 2 * shared[role.index()] > n.max(observed(b))
    })
}

/// Retaining one diagonal cannot excuse moving a whole split arm onto
/// another one. Small changes at a breakpoint remain subject to agrees().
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
                reassigned < super::residual::MIN_LOCAL_ARM as u64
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
    close: &[Hypothesis],
    unseen_bound: Option<i32>,
    margin: i32,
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
        .filter(|r| same_copy_layout(r))
        .map(|r| (r, conversion_violations(record, reference, &r.sources)))
        .min_by(|(a, x), (b, y)| x.cmp(y).then_with(|| compare(reference, a, b)))
    else {
        return;
    };
    let display = (violations < conversion_violations(record, reference, sources)).then_some(other);
    crate::diagnostics::state_dependent_mask(|| {
        // Count physical columns withheld solely because retention cannot
        // break a three-letter tie. Exact repeats still compete in both
        // interpretations. No comparison here changes the selected record.
        let shown = display.unwrap_or(best);
        let fewest = conversion_violations(record, reference, &shown.sources);
        let (incompatible, others): (Vec<_>, Vec<_>) =
            std::iter::once(best).chain(close).partition(|r| {
                same_copy_layout(r) && conversion_violations(record, reference, &r.sources) > fewest
            });
        if incompatible.is_empty() {
            return 0;
        }
        let mut withheld = 0;
        for (index, source) in shown.sources.iter().enumerate() {
            if aligned(source) < u64::from(MIN_CORRESPONDENCE_QUALITY) {
                continue;
            }
            let blocked = best
                .bounds(index, source, unseen_bound)
                .map(|b| b.is_some_and(|s| best.score.saturating_sub(s) < margin));
            let mut source = source.clone();
            mask_insertions(record, &mut source);
            for run in certain_runs(&source, blocked) {
                for offset in 0..run.length {
                    if others.iter().all(|r| agrees(&source, run, offset, r))
                        && incompatible
                            .iter()
                            .any(|r| !agrees(&source, run, offset, r))
                    {
                        withheld += 1;
                    }
                }
            }
        }
        withheld
    });
}

/// Require the same raw observations, even when a competitor puts another
/// observation of the same nucleotide at this reference coordinate.
fn agrees(source: &AlignedSource, run: &AlignedInterval, offset: u32, rival: &Hypothesis) -> bool {
    let pos = run.reference_start + u64::from(offset);
    let raw = raw_at(source, run, offset);
    rival.sources.iter().any(|other| {
        source.contig_id == other.contig_id
            && source.orientation == other.orientation
            && source.chemistry == other.chemistry
            && other.intervals.iter().any(|i| {
                i.is_certain()
                    && (i.reference_start..i.reference_end()).contains(&pos)
                    && raw_at(other, i, (pos - i.reference_start) as u32) == raw
            })
    })
}

fn certain_runs(
    source: &AlignedSource,
    blocked: [bool; 2],
) -> impl Iterator<Item = &AlignedInterval> {
    source.intervals.iter().filter(move |run| {
        run.is_certain() && !(0..2).any(|m| blocked[m] && run.read_start[m].is_some())
    })
}

fn shared_ranges(
    source: &AlignedSource,
    close: &[Hypothesis],
    blocked: [bool; 2],
) -> Vec<Range<u64>> {
    let mut shared = Vec::<Range<u64>>::new();
    for run in certain_runs(source, blocked) {
        for offset in 0..run.length {
            if close.iter().all(|r| agrees(source, run, offset, r)) {
                let pos = run.reference_start + u64::from(offset);
                if let Some(last) = shared.last_mut().filter(|r| r.end == pos) {
                    last.end += 1;
                } else {
                    shared.push(pos..pos + 1);
                }
            }
        }
    }
    shared
}

// The engine uses six score units per twenty Phred. Keep the fixed-point
// diagnostic evidence and the MAPQ presented in BAM in the same units.
pub(super) fn fixed_score(n: i32, margin: i32) -> i64 {
    let unit = ((20_u64 << 32) * 1000).div_ceil(4343 * margin as u64) as i64;
    i64::from(n) * unit
}

fn confidence(
    best: i32,
    runner: Option<i32>,
    bound: Option<i32>,
    atoms: u64,
    margin: i32,
) -> MapqEvidence {
    let score = |n| fixed_score(n, margin);
    let mut evidence = MapqEvidence::new(
        score(best),
        runner.max(bound).map(score),
        atoms.min(60) as u8,
    );
    evidence.unresolved_competitor = bound.is_some_and(|n| best.saturating_sub(n) < margin);
    #[cfg(any(test, feature = "diagnostics"))]
    {
        evidence.physical_atoms = atoms;
        evidence.aligned_atoms = atoms;
    }
    evidence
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

/// An exact short repeat is an alternative to a genomic origin when the
/// literal motif plus its gamma-coded period is cheaper than the address.
/// Require every observed mate to be periodic, so a unique flank suffices.
pub(super) fn periodic_competitor<'a>(
    source: &AlignedSource,
    reference: &CanonicalReference,
    mut sequence: impl FnMut(ReadRole) -> Option<&'a [u8]>,
) -> bool {
    if source.chemistry != ChemistryComparison::Dna {
        return false;
    }
    let bits = reference.base_count().max(1).ilog2() as usize + 1;
    ReadRole::ALL.into_iter().all(|role| {
        if source.read_ranges(role).next().is_none() {
            return true;
        }
        let Some(read) = sequence(role) else {
            return false;
        };
        (1..=bits.min(read.len()) / 2)
            .any(|k| 2 * k + 2 * (k.ilog2() as usize) < bits && read[k..] == read[..read.len() - k])
    })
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
    unseen_bound: Option<i32>,
    margin: i32,
    uncertain_tail: bool,
    limited_overlap: bool,
) -> CapturedFragmentRecord<&'a [u8]> {
    let mut record = build_record_shell(evidence);
    record.search_limited = limited_overlap || unseen_bound.is_some();
    #[cfg(any(test, feature = "diagnostics"))]
    let mut diagnostics = PlacementEvidence {
        fragment: None,
        sources: Vec::new(),
        transitions: Vec::new(),
    };
    if let Some((best, rivals)) = hypotheses.split_first_mut() {
        // Only the winner needs a stable order. Leave competing placements
        // unsorted except for moving close ones to the front.
        if let Some((k, _)) = rivals
            .iter()
            .enumerate()
            .min_by(|(_, a), (_, b)| compare(reference, a, b))
            && compare(reference, &rivals[k], best).is_lt()
        {
            std::mem::swap(best, &mut rivals[k]);
        }
        let origin = if uncertain_tail || rivals.is_empty() {
            None
        } else {
            retention_class(best, rivals, evidence)
        };
        let mut close = 0;
        let mut runner = None;
        #[cfg(any(test, feature = "diagnostics"))]
        let mut count = 0;
        for k in 0..rivals.len() {
            let other = &rivals[k];
            let identical = same_identity(best, other);
            // The retention class already requires one continuous source,
            // equal intercepts and majority overlap on both mates.
            let same_origin = identical
                || origin.as_ref().is_some_and(|key| {
                    Origin::of(other, evidence).is_some_and(|(other, _)| other == *key)
                });
            if !same_origin {
                #[cfg(any(test, feature = "diagnostics"))]
                {
                    count += 1;
                }
                runner = runner.max(Some(other.score));
            }
            // Every close retention variant is still evidence about the
            // complete raw tuple, including transitions from two reads to one.
            if (!identical || best.sources != other.sources)
                && best.score.saturating_sub(other.score) < margin
            {
                rivals.swap(k, close);
                close += 1;
            }
        }
        record.equal_best_distinct_identity = runner == Some(best.score);
        let ev = confidence(
            best.score,
            runner,
            // An unresolved clipped origin can change the fragment without
            // moving any base in the retained source.
            unseen_bound.max(uncertain_tail.then_some(best.score - 1)),
            best.sources.iter().map(aligned).sum(),
            margin,
        );
        record.mapq = ev.mapq(record.equal_best_distinct_identity);
        #[cfg(any(test, feature = "diagnostics"))]
        {
            diagnostics.fragment = Some(MapqEvidence {
                observed_competitors: count,
                ..ev
            });
        }
        #[cfg(feature = "diagnostics")]
        if rivals[..close].iter().any(|h| h.score == best.score)
            && best
                .sources
                .iter()
                .any(|s| s.chemistry != ChemistryComparison::Dna)
        {
            record_state_dependent_mask(
                &record,
                reference,
                best,
                &rivals[..close],
                unseen_bound,
                margin,
            );
        }
        let mut sources = std::mem::take(&mut best.sources);
        for (index, selected) in sources.iter_mut().enumerate() {
            let bounds = best.bounds(index, selected, unseen_bound);
            let competitor = rivals
                .iter()
                .filter(|r| !retains_source(selected, r))
                .map(|r| r.score)
                .max();
            let bound = bounds[0].max(bounds[1]);
            record.search_limited |= bound.is_some();
            let mut support = confidence(best.score, competitor, bound, aligned(selected), margin);
            support.unresolved_competitor |= periodic_competitor(selected, reference, |role| {
                record.raw_read(role).map(|r| r.sequence)
            });
            selected.tied = competitor == Some(best.score);
            selected.mapq = support.mapq(selected.tied);
            mask_insertions(&record, selected);
            let blocked = bounds.map(|b| b.is_some_and(|s| best.score.saturating_sub(s) < margin));
            if blocked != [true, true] && support.support_cap >= MIN_CORRESPONDENCE_QUALITY {
                selected.acceptance = if close == 0 && blocked == [false, false] {
                    Some(BaseAcceptance::Unrivaled)
                } else {
                    let shared = shared_ranges(selected, &rivals[..close], blocked);
                    selected.has_shared_coordinates = !shared.is_empty();
                    (!shared.is_empty()).then_some(BaseAcceptance::Shared(shared))
                };
            }
            #[cfg(any(test, feature = "diagnostics"))]
            diagnostics.sources.push(MapqEvidence {
                observed_competitors: count,
                ..support
            });
        }
        record.sources = sources;
        #[cfg(any(test, feature = "diagnostics"))]
        for pair in record.sources.windows(2) {
            let same_mate = ReadRole::ALL
                .into_iter()
                .any(|role| pair.iter().all(|s| s.read_ranges(role).next().is_some()));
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

    fn run(mut queries: Vec<Hypothesis>, unseen: Option<i32>) -> CapturedFragmentRecord {
        let dir = tempfile::tempdir().unwrap();
        let paths = ["r1", "r2"].map(|name| dir.path().join(name));
        for (path, seq) in paths.iter().zip([b"CTCT".repeat(20), b"CGGA".repeat(20)]) {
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
        capture(&reference, evidence, &mut queries, unseen, 6, false, false).into_owned()
    }

    fn interval(position: u64, a: Option<u32>, b: Option<u32>, length: u32) -> AlignedInterval {
        AlignedInterval {
            op: AlignedOp::Match { certain: true },
            length,
            read_start: [a, b],
            reference_start: position,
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
    fn retention_changes_do_not_move_endpoints_or_restore_disputed_columns() {
        let one = run(vec![retained(3..80)], None).into_record();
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
            let record = run(hits.into(), None).into_record();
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
            let record = run(ranges.map(retained).into(), None).into_record();
            assert!(record.equal_best_distinct_identity);
            assert_eq!(record.mapq, 0);
            record.validate().unwrap();
        }
        for ranges in [[3..45, 17..59], [17..59, 31..73]] {
            assert_eq!(run(ranges.map(retained).into(), None).as_record().mapq, 60);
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
            let record = run(vec![retained(3..80), b], None).into_record();
            assert!(record.equal_best_distinct_identity, "case {k}");
            record.validate().unwrap();
        }
        let bounded = run(vec![retained(3..80), retained(3..79)], Some(300));
        assert!(bounded.as_record().mapq < 20);
    }

    #[test]
    fn duplicate_nominations_intersect_certainty_across_partitions() {
        let mut a = pair(103, 200);
        let mut b = pair(103, 200);
        let runs = &mut b.sources[0].intervals;
        runs[0].length = 48;
        let mut end = interval(151, Some(51), None, 29);
        end.op = AlignedOp::Match { certain: false };
        runs.insert(1, end);
        a.absorb(b);
        let c = run(vec![a], None);
        assert_eq!(
            c.as_record().certain_coordinate(ReadRole::R1, 50),
            Some(150)
        );
        assert_eq!(c.as_record().certain_coordinate(ReadRole::R1, 51), None);
    }

    #[test]
    fn raw_and_physical_ends_survive_trim_and_capture() {
        let captured = run(vec![pair(103, 200)], None);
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
        let a = run(vec![pair(100, 800), pair(100, 300)], None).into_record();
        let b = run(vec![pair(100, 300), pair(100, 800)], None).into_record();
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
            let a = run(vec![pair(100, 300), pair(100, 800), third], None).into_record();
            assert!(!a.sources[0].accepts(112));
        }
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
        let a = run(vec![split(3), split(0)], None).into_record();
        assert!(a.equal_best_distinct_identity);
        assert_eq!(a.mapq, 0);
        assert!(a.sources.iter().all(|s| !s.tied && s.mapq >= 20));
        assert!(a.sources[0].accepts(139));
        assert!(!a.sources[1].accepts(502));
        assert!(a.sources[1].accepts(503));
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
    fn split_limits_do_not_mask_a_clean_piece_but_whole_read_limits_do() {
        for (whole, clean) in [(None, true), (Some(299), false)] {
            let mut h = pair(100, 300);
            h.sources[0].intervals[0].length = 40;
            h.sources
                .push(source(0, ARM, vec![interval(500, Some(43), None, 37)]));
            h.unseen = Some([whole, None]);
            h.split_bounds = vec![[None, None], [Some(300), None]];
            let r = run(vec![h], Some(300)).into_record();
            assert_eq!(r.sources[0].accepts(110), clean);
            assert_eq!(r.sources[0].mapq >= 20, clean);
            assert!(r.sources[0].accepts(310));
            assert!(!r.sources[1].accepts(510));
            assert!(r.sources[1].mapq < 20);
        }
    }

    #[test]
    fn a_shared_mate_preserves_three_letter_coordinates_and_endpoint_key() {
        let a = run(vec![pair(100, 880), pair(600, 880)], None).into_record();
        let b = run(vec![pair(600, 880), pair(100, 880)], None).into_record();
        assert_eq!(a, b);
        assert_eq!(a.sources[0].intervals[0].reference_start, 100);
        let MoleculeKeyDerivability::Complete(MoleculeKey::Pair([first, _])) =
            a.molecule_key(MoleculeGroupingPolicy::Coordinate)
        else {
            panic!("missing pair key")
        };
        assert_eq!(first.unclipped_5p, 97);
        assert_eq!((a.mapq, a.sources[0].mapq), (0, 0));
        assert!(a.sources[0].tied && a.equal_best_distinct_identity);
        assert!(!a.sources[0].accepts(100));
        assert!(a.sources[0].accepts(880));
        let mut lower = pair(600, 880);
        lower.score -= 1;
        let c = run(vec![lower, pair(100, 880)], None).into_record();
        assert_eq!(c.sources[0].intervals[0].reference_start, 100);
        assert!(!c.equal_best_distinct_identity);
    }

    #[test]
    fn unseen_bound_at_margin_and_mate_specific_withholding() {
        for (bound, accepted) in [(294, true), (295, false), (300, false), (301, false)] {
            let a = run(vec![pair(100, 300)], Some(bound)).into_record();
            assert_eq!(a.sources[0].accepts(100), accepted);
            assert_eq!(a.sources[0].mapq >= 20, accepted);
            assert!(!a.equal_best_distinct_identity);
        }
        let mut q = pair(100, 300);
        q.unseen = Some([None, Some(300)]);
        let a = run(vec![q], Some(300)).into_record();
        assert!(a.sources[0].accepts(100));
        assert!(!a.sources[0].accepts(300));
    }

    #[test]
    fn unassigned_pair_bound_applies_even_with_explicit_mate_bounds() {
        let mut q = pair(100, 300);
        q.unseen = Some([Some(270), Some(290)]);
        let a = run(vec![q], Some(299)).into_record();
        assert!(a.sources[0].acceptance.is_none());
    }

    #[test]
    fn discordant_pair_competes_with_its_own_anchor() {
        let mut single = pair(100, 300);
        let mate = single.sources[0].intervals.pop().unwrap();
        let mut discordant = pair(100, 300);
        discordant.score = 302;
        discordant.sources = vec![single.sources[0].clone(), source(1, ARM, vec![mate])];
        let record = run(vec![single, discordant], None).into_record();
        assert_eq!(record.mapq, 6);
        assert_eq!(record.sources[0].mapq, 60);
        assert_eq!(record.sources[1].mapq, 6);
    }

    #[test]
    fn joined_mates_share_support_but_discordant_sources_have_independent_bounds() {
        let mut short = pair(100, 300);
        short.sources[0].intervals[1].length = 17;
        let a = run(vec![short], None).into_record();
        assert!(a.sources[0].accepts(310));
        let mut q = pair(100, 300);
        let mate = q.sources[0].intervals.pop().unwrap();
        q.sources.push(source(1, ARM, vec![mate]));
        q.unseen = Some([None, Some(300)]);
        let a = run(vec![q], Some(300)).into_record();
        assert!(a.sources[0].accepts(100));
        assert!(!a.sources[1].accepts(300));
        assert_eq!(a.sources[0].mapq, 60);
        assert!(a.sources[1].mapq < 20);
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
        q.unseen = Some([Some(300), None]);
        let a = run(vec![q], Some(300)).into_record();
        assert!(!a.sources[0].accepts(110));
        assert!(!a.sources[1].accepts(510));
        assert!(a.sources[1].accepts(610));
        assert_eq!(a.validate(), Ok(()));
    }

    #[test]
    fn diagnostics_count_rivals_outside_the_winning_origin() {
        let result = run(
            vec![
                pair(100, 300),
                pair(100, 300),
                pair(200, 400),
                pair(300, 500),
            ],
            None,
        );
        let evidence = result.evidence();
        assert_eq!(evidence.fragment.unwrap().observed_competitors, 2);
        assert_eq!(evidence.sources[0].observed_competitors, 2);
    }

    #[test]
    fn repeated_discovery_of_same_assignment_is_not_a_competitor() {
        let mut q = pair(100, 300);
        q.score -= 1;
        let a = run(vec![q, pair(100, 300), pair(100, 300)], None).into_record();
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
        let result = run(vec![q], None);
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
        let a = run(vec![q], None).into_record();
        assert!(a.sources[0].intervals.iter().all(|i| !i.is_certain()));
        assert_eq!(a.sources[0].intervals[1], ins);
        assert_eq!(a.sources[0].mate_alignments(ReadRole::R1).count(), 1);
    }
}
