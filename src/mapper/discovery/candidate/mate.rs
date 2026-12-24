//! Look for a mate that has no anchor beside the other mate that has one.
//! The corridor is short, so far less sequence identifies a position in it
//! than in the genome.
use super::packed::{base_score, PackedQuery, Scan, MISMATCH};
use super::{outer, CandidateWindow, Ranking, Sampling, SearchPolicy, SearchRoute, SearchSpace};
use crate::input::ReadRole;
use crate::mapper::error::MapperError;
use std::cmp::Reverse;

/// The bits and the shift of a diagonal, in the order of preference, and the
/// longest exact run of its best segment.
pub(super) type Diagonal = (Reverse<i32>, i32, Run);

/// Start and end of consecutive query bases.
type Run = (u32, u32);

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
#[derive(Default)]
struct Segment {
    bits: i32,
    run: Run,
}

/// The state of a local alignment without gaps along a diagonal.
#[derive(Default)]
struct Local {
    bits: i32,
    run: Run,
    longest: Run,
    best: Segment,
}

impl Scan for Local {
    #[inline]
    fn matches(&mut self, at: usize, count: usize, bits: i32) {
        if self.run.1 != at as u32 {
            self.run.0 = at as u32;
        }
        self.run.1 = (at + count) as u32;
        self.bits += bits;
        if self.run.1 - self.run.0 > self.longest.1 - self.longest.0 {
            self.longest = self.run;
        }
        if self.bits > self.best.bits {
            self.best = Segment {
                bits: self.bits,
                run: self.longest,
            };
        }
    }

    #[inline]
    fn mismatch(&mut self, at: usize) -> bool {
        self.bits -= MISMATCH;
        if self.bits <= 0 {
            self.bits = 0;
            self.run = (at as u32 + 1, at as u32 + 1);
            self.longest = self.run;
        }
        false
    }
}

/// Reference bases of a contig near one mate, packed and decoded.
struct Corridor<'a> {
    packed: &'a [u8],
    /// Where the corridor starts in the packed reference.
    origin: u64,
    bases: &'a [u8],
}

fn best_segment(
    query: &PackedQuery<'_>,
    corridor: &Corridor<'_>,
    shift: isize,
) -> crate::search::Result<Segment> {
    // A base outside of the corridor is a mismatch. Before the first match
    // and after the last one it changes nothing.
    let first = (-shift).max(0) as usize;
    let end = query
        .bases()
        .len()
        .min((corridor.bases.len() as isize - shift).max(0) as usize);
    let mut local = Local::default();
    if first < end {
        let start = corridor.origin + (first as isize + shift) as u64;
        query.scan(
            corridor.packed,
            (first, start),
            end - first,
            false,
            &mut local,
        )?;
    }
    let Segment { bits, run } = local.best;
    let run = if bits > 0 {
        (run.0 + first as u32, run.1 + first as u32)
    } else {
        run
    };
    Ok(Segment { bits, run })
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
    mate: &PackedQuery<'_>,
    corridor: &Corridor<'_>,
    limit: usize,
) -> crate::search::Result<(Vec<Placement>, bool)> {
    let (space, bases) = (mate.space(), mate.bases());
    let mut table = Vec::with_capacity(bases.len());
    // Most words of the corridor are not in the mate. A few bits of the code
    // show that for the larger part of them.
    let mut present = [0_u64; 64];
    let slot = |code: u32| ((code / 64 % 64) as usize, 1 << (code % 64));
    words(space, bases, |q, code| {
        table.push((code, q));
        let (cell, bit) = slot(code);
        present[cell] |= bit;
    });
    table.sort_unstable();
    let diagonals = corridor.bases.len() + bases.len();
    let mut seen = vec![false; diagonals];
    let mut segments = Vec::<Diagonal>::with_capacity(diagonals);
    let mut result = Ok(());
    words(space, corridor.bases, |r, code| {
        let (cell, bit) = slot(code);
        if present[cell] & bit == 0 {
            return;
        }
        let first = table.partition_point(|&(other, _)| other < code);
        for &(_, q) in table[first..].iter().take_while(|&&(c, _)| c == code) {
            let shift = r as isize - q as isize;
            let mark = &mut seen[(shift + bases.len() as isize) as usize];
            if std::mem::replace(mark, true) {
                continue;
            }
            match best_segment(mate, corridor, shift) {
                Ok(Segment { bits, run }) if bits >= MIN_BITS => {
                    segments.push((Reverse(bits), shift as i32, run));
                }
                Ok(_) => {}
                Err(error) => result = Err(error),
            }
        }
    });
    result?;
    segments.sort_unstable();
    let mut placements = Vec::<Placement>::with_capacity(limit);
    for (Reverse(bits), shift, run) in segments {
        let shift = shift as isize;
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
            return Ok((placements, true));
        }
        placements.push(Placement {
            bits,
            shift,
            run: run.0 as usize..run.1 as usize,
        });
    }
    Ok((placements, false))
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
            &ranking.packed[partner],
            &Corridor {
                packed: reference.packed_bases(),
                origin: reference.contigs()[seed.contig_id as usize].base_offset + start as u64,
                bases: &bases,
            },
            SearchPolicy::LOCAL_COPIES,
        )
        .map_err(MapperError::Search)?;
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
                    sampling: Sampling::MATE_CORRIDOR.when(dropped || seed.sampling.marked()),
                    mismatches: super::Mismatches::default(),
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
            let omitted_competitor = loci[f.owner.index()]
                .iter()
                .skip(per_mate)
                .any(|&(_, other)| other + COMPETITIVE_BITS >= f.locus)
                || omitted
                    .iter()
                    .any(|o| o.owner == f.owner && o.pair + COMPETITIVE_BITS >= f.pair);
            f.anchor.sampling = f
                .anchor
                .sampling
                .union(Sampling::MATE_COMPETITORS.when(omitted_competitor));
            f.anchor
        })
        .collect())
}
