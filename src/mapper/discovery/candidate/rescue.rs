//! Spend additional seed work only on the portions left unexplained by
//! long primary anchors. These ranks never enter the alignment objective.
use super::{CandidateWindow, CanonicalReference, SearchIndex, SearchRoute, SearchSpace};
use crate::search::{Result, SearchError};
use std::cmp::Reverse;
use std::ops::Range;

/// A primary anchor can stop at an error within a continuous match. Extend
/// it once on its own strand before deciding which regions merit new seeds.
/// The extra bases never become anchor support for scoring or confidence.
pub(super) fn explained(
    reference: &CanonicalReference,
    query: &SearchRoute,
    seed: CandidateWindow,
) -> Result<(usize, Range<usize>)> {
    let (span, _) = extend(reference, query, seed)?;
    Ok((query.owner(), query.observed_range(span.start, span.end)))
}

/// Coverage belongs to a physical block or to its original mate, regardless
/// of which strand or conversion found the anchor. Probe one sampling period
/// at each end and in the middle. An insert or errors near both ends can
/// leave the only usable word in the interior.
pub(super) fn targets(
    query: &SearchRoute,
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
        // extra-source search for a gap with two periods of possible starts.
        let periods = if first == 0 && end == n { 1 } else { 2 };
        if first + k + periods * stride - 1 <= end {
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
    starts
}

fn same_diagonal(a: CandidateWindow, b: CandidateWindow) -> bool {
    (a.query, a.contig_id) == (b.query, b.contig_id) && a.diagonal() == b.diagonal()
}

pub(super) struct Rescue<'a> {
    reference: &'a CanonicalReference,
    primary: &'a [CandidateWindow],
    limit: usize,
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
            ranked: Vec::with_capacity(limit),
            truncated: false,
        }
    }

    pub(super) fn offer(
        &mut self,
        seed: CandidateWindow,
        query: &SearchRoute,
        k: usize,
    ) -> Result<()> {
        if self.primary.iter().any(|&a| same_diagonal(a, seed)) {
            return Ok(());
        }
        let (_, mut score) = extend(self.reference, query, seed)?;
        let contig = &self.reference.contigs()[seed.contig_id as usize];
        let first = contig.base_offset + seed.support_reference_start;
        let bases = &query.bases[seed.query_start..seed.query_end];
        for (offset, &base) in bases.iter().enumerate() {
            score += base_score(self.reference, query.space(), base, first + offset as u64)?;
        }
        if score < 2 * k as i32 {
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

/// Two bits for a match, one for either state of a convertible base.
fn base_score(
    reference: &CanonicalReference,
    space: SearchSpace,
    x: u8,
    position: u64,
) -> Result<i32> {
    let y = reference
        .base_at(position)
        .map_err(|e| SearchError::Invalid(e.to_string()))?;
    Ok(match (space, x, y) {
        (SearchSpace::C2t, b'T', b'C' | b'T')
        | (SearchSpace::C2t, b'C', b'C')
        | (SearchSpace::G2a, b'A', b'G' | b'A')
        | (SearchSpace::G2a, b'G', b'G') => 1,
        (_, b'N', _) | (_, _, b'N') => 0,
        _ if x == y => 2,
        _ => -5,
    })
}

/// Stop after a local score drop. The fragment DP rechecks the retained
/// diagonals with both raw qualities.
fn extend(
    reference: &CanonicalReference,
    query: &SearchRoute,
    seed: CandidateWindow,
) -> Result<(Range<usize>, i32)> {
    let contig = &reference.contigs()[seed.contig_id as usize];
    let mut span = seed.query_start..seed.query_end;
    let mut score = 0;
    let left = seed.query_start.min(seed.support_reference_start as usize);
    let right = (query.bases.len() - seed.query_end)
        .min((contig.base_length - seed.support_reference_end) as usize);
    let first = contig.base_offset + seed.support_reference_start;
    let after = contig.base_offset + seed.support_reference_end;
    for (reverse, room) in [(true, left), (false, right)] {
        let (mut gain, mut best) = (0, 0);
        for d in 0..room.min(24) {
            let (i, position) = if reverse {
                (seed.query_start - 1 - d, first - 1 - d as u64)
            } else {
                (seed.query_end + d, after + d as u64)
            };
            gain += base_score(reference, query.space(), query.bases[i], position)?;
            if gain > best {
                best = gain;
                if reverse {
                    span.start = i;
                } else {
                    span.end = i + 1;
                }
            }
            if best - gain >= 9 {
                break;
            }
        }
        score += best;
    }
    Ok((span, score))
}
