//! Look for a mate that has no anchor beside the other mate that has one.
//! The corridor is short, so far less sequence identifies a position in it
//! than in the genome.
use super::rescue::base_score;
use super::{outer, CandidateWindow, Ranking, SearchPolicy, SearchRoute, SearchSpace};
use crate::input::ReadRole;
use crate::mapper::error::MapperError;
use std::cmp::Reverse;

/// The bits and the shift of a diagonal, in the order of preference.
type Diagonal = (Reverse<i32>, isize);

/// Words of this length select the diagonals to compare.
const WORD: usize = 8;
/// Matched information, in bits, that an ungapped segment needs to identify
/// one of the 2^17 pairs of a read base and a corridor position by chance
/// less than once in a hundred searches.
const MIN_BITS: i32 = 24;

/// A locus this much worse, about one substitution, can still be the origin.
const COMPETITIVE_BITS: i32 = 7;

/// Reference bases searched at most for one mate.
fn corridor(template_bases: usize, max_mate_gap: u64) -> usize {
    template_bases
        + max_mate_gap.min(SearchPolicy::MAX_LOCAL_GAP) as usize
        + 2 * SearchPolicy::CORRIDOR_SLACK
}

pub(super) fn workspace_bytes(symbols: usize, max_mate_gap: u64) -> usize {
    let width = corridor(symbols, max_mate_gap);
    // Decoded bases, one mark and one score per diagonal, the words of the
    // mate, and the anchors before and after the limit.
    let per_diagonal = 1 + std::mem::size_of::<Diagonal>();
    width
        .saturating_add((width + symbols).saturating_mul(per_diagonal))
        .saturating_add(symbols.saturating_mul(std::mem::size_of::<(u32, usize)>()))
        .saturating_add(2 * SearchPolicy::local_anchors() * std::mem::size_of::<Found>())
        .saturating_add(4 * SearchPolicy::local_loci() * std::mem::size_of::<(usize, i32)>())
}

/// The best ungapped segment on a diagonal and its longest exact run.
struct Segment {
    bits: i32,
    run: std::ops::Range<usize>,
}

fn best_segment(space: SearchSpace, query: &[u8], reference: &[u8], shift: isize) -> Segment {
    let mut best = Segment { bits: 0, run: 0..0 };
    let (mut bits, mut run, mut longest) = (0, 0..0, 0..0);
    for (q, &x) in query.iter().enumerate() {
        let r = q as isize + shift;
        let gain = usize::try_from(r)
            .ok()
            .and_then(|r| reference.get(r))
            .map_or(-5, |&y| base_score(space, x, y));
        if gain > 0 {
            if run.end != q || run.is_empty() {
                run = q..q;
            }
            run.end = q + 1;
        }
        bits += gain;
        if bits <= 0 {
            bits = 0;
            run = q + 1..q + 1;
            longest = run.clone();
            continue;
        }
        if run.len() > longest.len() {
            longest = run.clone();
        }
        if bits > best.bits {
            best = Segment {
                bits,
                run: longest.clone(),
            };
        }
    }
    best
}

/// Rolling codes of the words without an ambiguous base, by end position.
fn words(space: SearchSpace, bases: &[u8], mut visit: impl FnMut(usize, u32)) {
    let radix = space.radix();
    let modulus = radix.pow(WORD as u32);
    let (mut code, mut run) = (0, 0);
    for (i, &base) in bases.iter().enumerate() {
        let Some(digit) = space.digit(base) else {
            run = 0;
            continue;
        };
        code = (code * radix + u32::from(digit)) % modulus;
        run += 1;
        if run >= WORD {
            visit(i + 1 - WORD, code);
        }
    }
}

/// Matched bits of a query without a mismatch.
fn perfect(query: &SearchRoute) -> i32 {
    let space = query.space();
    query.bases.iter().map(|&b| base_score(space, b, b)).sum()
}

/// One diagonal of a mate in a corridor.
struct Placement {
    bits: i32,
    shift: isize,
    run: std::ops::Range<usize>,
}

/// Distinct placements of a mate in a corridor that compete with the best
/// one, best first, and whether there are more than the limit.
fn locate(
    space: SearchSpace,
    mate: &[u8],
    corridor: &[u8],
    limit: usize,
) -> (Vec<Placement>, bool) {
    let mut table = Vec::with_capacity(mate.len());
    words(space, mate, |q, code| table.push((code, q)));
    table.sort_unstable();
    let diagonals = corridor.len() + mate.len();
    let mut seen = vec![false; diagonals];
    let mut segments = Vec::<Diagonal>::with_capacity(diagonals);
    words(space, corridor, |r, code| {
        let first = table.partition_point(|&(other, _)| other < code);
        for &(_, q) in table[first..].iter().take_while(|&&(c, _)| c == code) {
            let shift = r as isize - q as isize;
            let mark = &mut seen[(shift + mate.len() as isize) as usize];
            if std::mem::replace(mark, true) {
                continue;
            }
            let bits = best_segment(space, mate, corridor, shift).bits;
            if bits >= MIN_BITS {
                segments.push((Reverse(bits), shift));
            }
        }
    });
    segments.sort_unstable();
    let mut placements = Vec::<Placement>::with_capacity(limit);
    for (Reverse(bits), shift) in segments {
        if placements
            .first()
            .is_some_and(|best| bits + COMPETITIVE_BITS < best.bits)
        {
            break;
        }
        // Neighbouring diagonals share a placement window.
        if placements
            .iter()
            .any(|p| p.shift.abs_diff(shift) <= SearchPolicy::CORRIDOR_SLACK)
        {
            continue;
        }
        if placements.len() == limit {
            return (placements, true);
        }
        let run = best_segment(space, mate, corridor, shift).run;
        placements.push(Placement { bits, shift, run });
    }
    (placements, false)
}

/// An anchor beside the locus of the other mate.
struct Found {
    owner: ReadRole,
    /// Matched bits of the locus, and of both mates.
    locus: i32,
    pair: i32,
    anchor: CandidateWindow,
}

/// Anchors for mates that the ranked loci leave without one, best first.
pub(super) fn rescue(
    ranking: &mut Ranking<'_>,
    max_mate_gap: u64,
    limit: usize,
) -> Result<Vec<CandidateWindow>, MapperError> {
    let (reference, queries) = (ranking.reference, ranking.queries);
    let per_mate = SearchPolicy::local_loci();
    let mut found = Vec::<Found>::with_capacity(SearchPolicy::local_anchors());
    let Some(&first) = ranking.order.first() else {
        return Ok(Vec::new());
    };
    let leader = ranking.paired_bits(first)?;
    let seeded = ranking.chains[first].paired_score(&ranking.chains);
    // The best loci of each mate, of which only the first half is searched.
    let mut loci = [const { Vec::<(usize, i32)>::new() }; 2];
    for n in 0..ranking.order.len() {
        let i = ranking.order[n];
        let seed = &ranking.seeds[i];
        let query = &queries[seed.query];
        let (Some(owner), None) = (query.role(), ranking.chains[i].partner) else {
            continue;
        };
        let loci = &mut loci[owner.index()];
        let near = |&(j, _): &(usize, i32)| {
            let other = &ranking.seeds[j];
            (other.query, other.contig_id) == (seed.query, seed.contig_id)
                && (other.diagonal() - seed.diagonal()).unsigned_abs()
                    <= SearchPolicy::CORRIDOR_SLACK as u128
        };
        if loci.len() == 2 * per_mate || loci.iter().any(near) {
            continue;
        }
        let same_route = |other: &SearchRoute| {
            other.role().is_some_and(|role| role != owner)
                && other.orientation == query.orientation
                && other.comparison == query.comparison
        };
        let Some(partner) = queries.iter().position(same_route) else {
            continue;
        };
        let mate = &queries[partner];
        // Seeded bases rule out most chance chains without a comparison.
        let reach = ranking.chains[i].score + mate.bases.len() as i64;
        if reach < seeded {
            continue;
        }
        let bits = ranking.bits(i)?;
        if bits + perfect(mate) + COMPETITIVE_BITS < leader {
            continue;
        }
        loci.push((i, bits));
        if loci.len() > per_mate {
            continue;
        }
        let template = [query, mate]
            .map(|q| q.offset() + q.bases.len())
            .iter()
            .sum::<usize>();
        let here = outer(seed, query);
        let width = (corridor(template, max_mate_gap) - SearchPolicy::CORRIDOR_SLACK) as i128;
        let slack = SearchPolicy::CORRIDOR_SLACK as i128;
        let (start, end) = if query.reverse() {
            (here - width, here + slack)
        } else {
            (here - slack, here + width)
        };
        let length = i128::from(reference.contigs()[seed.contig_id as usize].base_length);
        let (start, end) = (start.clamp(0, length), end.clamp(0, length));
        let bases = reference.sequence_by_internal_id(
            seed.contig_id,
            start as u64,
            (end - start) as u64,
        )?;
        let (placements, dropped) = locate(
            query.space(),
            &mate.bases,
            &bases,
            SearchPolicy::LOCAL_COPIES,
        );
        for Placement {
            bits: gain,
            shift,
            run,
        } in placements
        {
            let first = (start + (run.start as isize + shift) as i128) as u64;
            found.push(Found {
                owner,
                locus: bits,
                pair: bits + gain,
                anchor: CandidateWindow {
                    query: partner,
                    contig_id: seed.contig_id,
                    query_start: run.start,
                    query_end: run.end,
                    support_reference_start: first,
                    support_reference_end: first + run.len() as u64,
                    // Unseen copies of the locus have a mate of their own.
                    subsampled: dropped || seed.subsampled,
                    max_word_conflicts: 0,
                },
            });
        }
    }
    found.sort_by_key(|f| Reverse(f.pair));
    let omitted = found.split_off(limit.min(found.len()));
    // Another copy that was not kept can hold the mate just as well.
    Ok(found
        .into_iter()
        .map(|mut f| {
            f.anchor.subsampled |= loci[f.owner.index()]
                .iter()
                .skip(per_mate)
                .any(|&(_, other)| other + COMPETITIVE_BITS >= f.locus)
                || omitted
                    .iter()
                    .any(|o| o.owner == f.owner && o.pair + COMPETITIVE_BITS >= f.pair);
            f.anchor
        })
        .collect())
}
