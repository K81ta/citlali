//! Spend additional seed work only on the portions left unexplained by
//! long primary anchors. These ranks never enter the alignment objective.
use super::packed::{PackedQuery, Scan, MISMATCH};
use super::{CandidateWindow, CanonicalReference, SearchIndex, SearchRoute, PREFETCH_LEAD};
use crate::search::Result;
use std::cmp::Reverse;
use std::ops::Range;

/// A primary anchor can stop at an error within a continuous match. Extend
/// it once on its own strand before deciding which regions merit new seeds.
/// The extra bases never become anchor support for scoring or confidence.
/// A short anchor explains nothing unless it accounts for its whole query.
pub(super) fn explained(
    reference: &CanonicalReference,
    query: &SearchRoute,
    packed: &PackedQuery<'_>,
    seed: CandidateWindow,
    k: usize,
) -> Result<Option<(usize, Range<usize>)>> {
    let (span, _) = extend(reference, packed, seed)?;
    let trusted = seed.query_end - seed.query_start >= 2 * k || span == (0..query.bases.len());
    Ok(trusted.then(|| (query.owner(), query.observed_range(span.start, span.end))))
}

/// Sampling periods and matched bits that an unexplained part beside an anchor
/// needs for a search of its own.
const GAP_PERIODS: usize = 6;
const GAP_BITS: i32 = 45;
/// Least probability that a searched word has at most one error.
const MIN_REACHABLE: f64 = 0.8;

/// The probability that at most one base of these qualities is wrong.
fn at_most_one_error(quality: &[u8]) -> f64 {
    let (mut none, mut odds) = (1.0, 0.0);
    for &q in quality {
        let error = 10_f64.powf(-f64::from(q.max(2)) / 10.0);
        none *= 1.0 - error;
        odds += error / (1.0 - error);
    }
    none * (1.0 + odds)
}

/// Coverage belongs to a physical block or to its original mate, regardless
/// of which strand or conversion found the anchor. Probe one sampling period
/// at each end and in the middle. An insert or errors near both ends can
/// leave the only usable word in the interior.
pub(super) fn targets(
    query: &SearchRoute,
    packed: &PackedQuery<'_>,
    index: &SearchIndex,
    explained: &[(usize, Range<usize>)],
) -> Vec<bool> {
    let n = query.bases.len();
    let k = index.key_len();
    let stride = index.stride();
    let mut covered = vec![false; n];
    for (owner, span) in explained {
        if *owner != query.owner() {
            continue;
        }
        let first = span.start.saturating_sub(query.offset()).min(n);
        let end = span.end.saturating_sub(query.offset()).min(n);
        let range = if query.reverse() {
            n - end..n - first
        } else {
            first..end
        };
        covered[range].fill(true);
    }
    let mut starts = vec![false; n];
    let mut first = 0;
    for (end, covered) in covered.into_iter().chain([true]).enumerate() {
        if !covered {
            continue;
        }
        // An unexplained mate or physical block needs a single sampling
        // period. Beside an existing anchor, reserve the more expensive
        // extra-source search for a gap that could identify another source.
        let whole = first == 0 && end == n;
        let periods = if whole { 1 } else { GAP_PERIODS };
        if first + k + periods * stride - 1 <= end
            && (whole || packed.perfect(first..end) >= GAP_BITS)
        {
            // Keep a full period, moving in from both inferred cuts if possible.
            let margin = usize::from(first + k + stride < end);
            let left = first + margin;
            let right = end + 1 - k - stride - margin;
            for start in [left, left.midpoint(right), right] {
                starts[start..start + stride].fill(true);
            }
        }
        first = end + 1;
    }
    // One substitution must be likely to reach the true word.
    for (start, wanted) in starts.iter_mut().enumerate().filter(|(_, wanted)| **wanted) {
        *wanted = at_most_one_error(&query.quality[start..start + k]) >= MIN_REACHABLE;
    }
    starts
}

fn same_diagonal(a: CandidateWindow, b: CandidateWindow) -> bool {
    (a.query, a.contig_id) == (b.query, b.contig_id) && a.diagonal() == b.diagonal()
}

pub(super) struct Rescue<'a> {
    reference: &'a CanonicalReference,
    primary: &'a [CandidateWindow],
    limit: usize,
    /// Seeds whose reference bases are on their way to the caches.
    pending: Vec<CandidateWindow>,
    pub(super) ranked: Vec<(i32, CandidateWindow)>,
    pub(super) truncated: bool,
}

impl<'a> Rescue<'a> {
    pub(super) fn new(
        reference: &'a CanonicalReference,
        primary: &'a [CandidateWindow],
        limit: usize,
    ) -> Self {
        Self {
            reference,
            primary,
            limit,
            pending: Vec::with_capacity(PREFETCH_LEAD),
            ranked: Vec::with_capacity(limit),
            truncated: false,
        }
    }

    /// Take a seed of a query. Seeds are compared in this order, a few at a
    /// time, and all of them after `finish` at the end of the query.
    pub(super) fn offer(
        &mut self,
        seed: CandidateWindow,
        query: &PackedQuery<'_>,
        k: usize,
    ) -> Result<()> {
        let contig = &self.reference.contigs()[seed.contig_id as usize];
        self.reference
            .prefetch(contig.base_offset + seed.support_reference_start);
        self.pending.push(seed);
        if self.pending.len() == PREFETCH_LEAD {
            self.finish(query, k)?;
        }
        Ok(())
    }

    pub(super) fn finish(&mut self, query: &PackedQuery<'_>, k: usize) -> Result<()> {
        for i in 0..self.pending.len() {
            self.compare(self.pending[i], query, k)?;
        }
        self.pending.clear();
        Ok(())
    }

    fn compare(&mut self, seed: CandidateWindow, query: &PackedQuery<'_>, k: usize) -> Result<()> {
        let score = extend(self.reference, query, seed)?.1
            + matched(
                self.reference,
                query,
                seed,
                seed.query_start..seed.query_end,
            )?;
        // Few seeds score enough to be compared with all primary anchors.
        if score < 2 * k as i32 || self.primary.iter().any(|&a| same_diagonal(a, seed)) {
            return Ok(());
        }
        if let Some(i) = self
            .ranked
            .iter()
            .position(|&(_, a)| same_diagonal(a, seed))
        {
            let (prev, a) = &mut self.ranked[i];
            if *prev >= score {
                if *prev == score {
                    a.subsampled &= seed.subsampled;
                }
                return Ok(());
            }
            self.ranked.remove(i);
        }
        let rank = |score, s: CandidateWindow| {
            (
                Reverse(score),
                s.query,
                s.contig_id,
                s.support_reference_end,
                s.query_end,
            )
        };
        let i = self
            .ranked
            .partition_point(|&(other, a)| rank(other, a) < rank(score, seed));
        if self.ranked.len() == self.limit {
            self.truncated = true;
            if i == self.limit {
                return Ok(());
            }
            self.ranked.pop();
        }
        self.ranked.insert(i, (score, seed));
        Ok(())
    }
}

/// Matched information of query bases on the diagonal of a seed.
fn matched(
    reference: &CanonicalReference,
    query: &PackedQuery<'_>,
    seed: CandidateWindow,
    span: Range<usize>,
) -> Result<i32> {
    let contig = &reference.contigs()[seed.contig_id as usize];
    let origin = i128::from(contig.base_offset) + seed.diagonal();
    let first = (origin + span.start as i128) as u64;
    query.matched(reference.packed_bases(), span, first)
}

/// Lost bits that end the continuation of a chain, about four substitutions.
const ASSESSED_DROP: i32 = 24;

/// Matched information of a whole chain, with the bases between its seeds
/// and an ungapped continuation at both ends. Seeds alone cannot tell copies
/// of a repeat apart that differ at a base no seed covers.
pub(super) fn assess(
    reference: &CanonicalReference,
    query: &PackedQuery<'_>,
    seeds: &[CandidateWindow],
    parent: impl Fn(usize) -> usize,
    mut i: usize,
) -> Result<i32> {
    let whole = query.bases().len();
    let mut score = grow(reference, query, seeds[i], false, whole, ASSESSED_DROP)?.1;
    loop {
        let seed = seeds[i];
        let j = parent(i);
        if j == i {
            return Ok(score
                + matched(reference, query, seed, seed.query_start..seed.query_end)?
                + grow(reference, query, seed, true, whole, ASSESSED_DROP)?.1);
        }
        let before = seeds[j];
        let gap = (seed.diagonal() - before.diagonal()).unsigned_abs() as i32;
        let first = if gap == 0 {
            before.query_end
        } else {
            // About the cost of the shortest gap in the fragment score.
            score -= 10 + gap;
            before.query_end.max(seed.query_start)
        };
        score += matched(reference, query, seed, first..seed.query_end)?;
        i = j;
    }
}

/// Stop after a local score drop. The fragment DP rechecks the retained
/// diagonals with both raw qualities.
fn extend(
    reference: &CanonicalReference,
    query: &PackedQuery<'_>,
    seed: CandidateWindow,
) -> Result<(Range<usize>, i32)> {
    let (left, before) = grow(reference, query, seed, true, 24, 9)?;
    let (right, after) = grow(reference, query, seed, false, 24, 9)?;
    Ok((
        seed.query_start - left..seed.query_end + right,
        before + after,
    ))
}

/// Bases gained beyond one end of a seed, and their score.
fn grow(
    reference: &CanonicalReference,
    query: &PackedQuery<'_>,
    seed: CandidateWindow,
    reverse: bool,
    limit: usize,
    drop: i32,
) -> Result<(usize, i32)> {
    let contig = &reference.contigs()[seed.contig_id as usize];
    let room = if reverse {
        seed.query_start.min(seed.support_reference_start as usize)
    } else {
        (query.bases().len() - seed.query_end)
            .min((contig.base_length - seed.support_reference_end) as usize)
    };
    let from = if reverse {
        (
            seed.query_start,
            contig.base_offset + seed.support_reference_start,
        )
    } else {
        (
            seed.query_end,
            contig.base_offset + seed.support_reference_end,
        )
    };
    let mut growth = Growth {
        drop,
        gain: 0,
        best: 0,
        length: 0,
    };
    let bases = reference.packed_bases();
    query.scan(bases, from, room.min(limit), reverse, &mut growth)?;
    Ok((growth.length, growth.best))
}

struct Growth {
    drop: i32,
    gain: i32,
    best: i32,
    length: usize,
}

impl Scan for Growth {
    #[inline]
    fn matches(&mut self, at: usize, count: usize, bits: i32) {
        self.gain += bits;
        if self.gain > self.best {
            self.best = self.gain;
            self.length = at + count;
        }
    }

    #[inline]
    fn mismatch(&mut self, _: usize) -> bool {
        self.gain -= MISMATCH;
        self.best - self.gain >= self.drop
    }
}
