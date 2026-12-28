//! Compare a whole chain with the reference. The result only decides which
//! chains are kept. It never enters the alignment objective.
use super::packed::{PackedQuery, Scan, MISMATCH};
use super::{CandidateWindow, CanonicalReference};
use crate::search::Result;
use std::ops::Range;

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
pub(in crate::mapper::discovery) fn assess(
    reference: &CanonicalReference,
    query: &PackedQuery<'_>,
    seeds: &[CandidateWindow],
    parent: impl Fn(usize) -> usize,
    mut i: usize,
) -> Result<i32> {
    let mut score = grow(reference, query, seeds[i], false)?;
    loop {
        let seed = seeds[i];
        let j = parent(i);
        if j == i {
            return Ok(score
                + matched(reference, query, seed, seed.query_start..seed.query_end)?
                + grow(reference, query, seed, true)?);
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

/// Best score of an ungapped continuation beyond one end of a seed.
fn grow(
    reference: &CanonicalReference,
    query: &PackedQuery<'_>,
    seed: CandidateWindow,
    reverse: bool,
) -> Result<i32> {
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
    let mut growth = Growth { gain: 0, best: 0 };
    let bases = reference.packed_bases();
    query.scan(bases, from, room, reverse, &mut growth)?;
    Ok(growth.best)
}

struct Growth {
    gain: i32,
    best: i32,
}

impl Scan for Growth {
    #[inline]
    fn matches(&mut self, _: usize, _: usize, bits: i32) {
        self.gain += bits;
        self.best = self.best.max(self.gain);
    }

    #[inline]
    fn mismatches(&mut self, _: usize, count: usize) -> bool {
        self.gain -= MISMATCH * count as i32;
        self.best - self.gain >= ASSESSED_DROP
    }
}
