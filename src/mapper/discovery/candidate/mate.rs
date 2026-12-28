//! Look for a mate that has no anchor beside the other mate that has one.
//! The corridor is short, so far less sequence identifies a position in it
//! than in the genome.
use super::packed::{PackedQuery, Scan, MISMATCH};
use super::{outer, CandidateWindow, Ranking, Sampling, SearchPolicy, SearchRoute, SearchSpace};
use crate::mapper::error::MapperError;
use crate::reference::{base_code, decode_base, packed_base_at};
use std::cmp::Reverse;

/// Primary and ordinary scores, shift, and longest exact run. DNA uses only the primary score.
pub(super) type Diagonal = (Reverse<i32>, Reverse<i32>, i32, Run);

/// Start and end of consecutive query bases.
type Run = (u32, u32);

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

pub(in crate::mapper::discovery) fn workspace_bytes(symbols: usize, max_mate_gap: u64) -> usize {
    let width = corridor(symbols, max_mate_gap);
    // An exact word filter, one mark and one score per diagonal, the words of the
    // mate, and the rescued anchors.
    let per_diagonal = 1 + std::mem::size_of::<Diagonal>();
    std::mem::size_of::<[u64; FILTER_WORDS]>()
        .saturating_add((width + symbols).saturating_mul(per_diagonal))
        .saturating_add(symbols.saturating_mul(std::mem::size_of::<(u32, usize)>()))
        .saturating_add(SearchPolicy::local_anchors() * std::mem::size_of::<CandidateWindow>())
        .saturating_add(4 * SearchPolicy::local_loci() * std::mem::size_of::<(usize, usize, i32)>())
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
    length: usize,
    floor: i32,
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
    fn mismatches(&mut self, at: usize, count: usize) -> bool {
        let end = at + count;
        self.bits -= MISMATCH * count as i32;
        if self.bits <= 0 {
            self.bits = 0;
            self.run = (end as u32, end as u32);
            self.longest = self.run;
        }
        // Even a perfect suffix can add at most two bits per base.
        self.best.bits < self.floor && self.bits + 2 * ((self.length - end) as i32) < self.floor
    }
}

/// Reference bases of a contig near one mate, in the packed reference.
struct Corridor<'a> {
    packed: &'a [u8],
    /// Where the corridor starts in the packed reference.
    origin: u64,
    len: usize,
}

fn best_segment(
    query: &PackedQuery<'_>,
    corridor: &Corridor<'_>,
    shift: isize,
    floor: i32,
) -> crate::search::Result<Segment> {
    // A base outside of the corridor is a mismatch. Before the first match
    // and after the last one it changes nothing.
    let first = (-shift).max(0) as usize;
    let end = query
        .bases()
        .len()
        .min((corridor.len as isize - shift).max(0) as usize);
    let mut local = Local {
        length: end.saturating_sub(first),
        floor,
        ..Local::default()
    };
    if local.length >= (floor as usize).div_ceil(2) {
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

// Both alphabets fit in 16 bits (4^8 and 3^10).
const FILTER_WORDS: usize = 1024;

#[derive(Default)]
struct Scratch {
    partner: Option<usize>,
    table: Vec<(u32, usize)>,
    present: Vec<u64>,
    seen: Vec<bool>,
    segments: Vec<Diagonal>,
}

fn slot(code: u32) -> (usize, u64) {
    ((code / 64) as usize, 1 << (code % 64))
}

/// Rolling codes of words without an ambiguous base.
fn words(
    space: SearchSpace,
    digits: impl Iterator<Item = Option<u8>>,
    mut visit: impl FnMut(usize, u32),
) {
    let (mut code, mut run) = (0, 0);
    let length = if space == SearchSpace::Dna { 8 } else { 10 };
    for (i, digit) in digits.enumerate() {
        let Some(digit) = digit else {
            run = 0;
            continue;
        };
        code = if length == 8 {
            (code * 4 + u32::from(digit)) & 65535
        } else {
            (code * 3 + u32::from(digit)) % 59049
        };
        run += 1;
        if run >= length {
            visit(i + 1 - length, code);
        }
    }
}

/// One diagonal of a mate in a corridor.
struct Placement {
    bits: i32,
    shift: isize,
    run: std::ops::Range<usize>,
}

/// Distinct placements of a mate in a corridor that compete with the best
/// one, best first, and whether there are more than the limit.
fn locate_with_mode(
    scratch: &mut Scratch,
    partner: usize,
    ordinary: &PackedQuery<'_>,
    symmetric: Option<&PackedQuery<'_>>,
    corridor: &Corridor<'_>,
    limit: usize,
) -> Result<(Vec<Placement>, bool), MapperError> {
    let mate = symmetric.unwrap_or(ordinary);
    let (space, bases) = (mate.space(), mate.bases());
    let Scratch {
        partner: cached,
        table,
        present,
        seen,
        segments,
    } = scratch;
    if *cached != Some(partner) {
        *cached = Some(partner);
        table.clear();
        table.reserve(bases.len());
        present.clear();
        present.resize(FILTER_WORDS, 0);
        words(space, bases.iter().map(|&b| space.digit(b)), |q, code| {
            table.push((code, q));
            let (cell, bit) = slot(code);
            present[cell] |= bit;
        });
        table.sort_unstable();
    }
    let diagonals = corridor.len + bases.len();
    seen.clear();
    seen.resize(diagonals, false);
    segments.clear();
    segments.reserve(diagonals);
    let mut sym_floor = MIN_BITS;
    let mut ord_floor = MIN_BITS;
    let mut result = Ok(());
    let mut digits = [None; 16];
    for &b in b"ACGT" {
        digits[base_code(b).unwrap() as usize] = space.digit(b);
    }
    let mut reserved = false;
    let reference = (0..corridor.len).map(|i| {
        let code = packed_base_at(corridor.packed, corridor.origin + i as u64);
        reserved |= code == 0;
        digits[code as usize]
    });
    let mut score = |shift: isize| -> crate::search::Result<()> {
        if let Some(sym_mate) = symmetric {
            let mut sym = best_segment(sym_mate, corridor, shift, sym_floor)?;
            let sym_pass = sym.bits >= sym_floor;
            // Both scores must be exact for ranking any surviving diagonal.
            let ord_min = if sym_pass { 0 } else { ord_floor };
            let ord = best_segment(ordinary, corridor, shift, ord_min)?;
            let ord_pass = ord.bits >= ord_floor;
            if !sym_pass && !ord_pass {
                return Ok(());
            }
            let run = if sym_pass {
                sym_floor = sym_floor.max(sym.bits - COMPETITIVE_BITS);
                sym.run
            } else {
                sym = best_segment(sym_mate, corridor, shift, 0)?;
                ord.run
            };
            if ord_pass {
                ord_floor = ord_floor.max(ord.bits - COMPETITIVE_BITS);
            }
            segments.push((Reverse(sym.bits), Reverse(ord.bits), shift as i32, run));
        } else {
            let seg = best_segment(ordinary, corridor, shift, ord_floor)?;
            if seg.bits >= ord_floor {
                ord_floor = ord_floor.max(seg.bits - COMPETITIVE_BITS);
                segments.push((Reverse(seg.bits), Reverse(0), shift as i32, seg.run));
            }
        }
        Ok(())
    };
    words(space, reference, |r, code| {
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
            if let Err(error) = score(shift) {
                result = Err(error);
            }
        }
    });
    if reserved {
        decode_base(0)?;
    }
    result.map_err(MapperError::Search)?;
    let mut placements = Vec::<Placement>::with_capacity(limit);
    if symmetric.is_some() {
        segments.retain(|&(Reverse(sym), Reverse(ord), _, _)| sym >= sym_floor || ord >= ord_floor);
        // Reserve a slot for the ordinary leader before ranking conversion rivals.
        if limit > 0 {
            if let Some(&(Reverse(bits), _, shift, run)) = segments
                .iter()
                .filter(|&&(_, Reverse(ord), _, _)| ord >= ord_floor)
                .min_by_key(|&&(sym, ord, shift, _)| (ord, sym, shift))
            {
                placements.push(Placement {
                    bits,
                    shift: shift as isize,
                    run: run.0 as usize..run.1 as usize,
                });
            }
        }
    }
    segments.sort_unstable();
    for (Reverse(bits), _, shift, run) in segments.drain(..) {
        let shift = shift as isize;
        if symmetric.is_none()
            && placements
                .first()
                .is_some_and(|best| bits + COMPETITIVE_BITS < best.bits)
        {
            break;
        }
        let run = run.0 as usize..run.1 as usize;
        let duplicate = if symmetric.is_none() {
            placements
                .iter()
                .any(|p| p.shift.abs_diff(shift) <= SearchPolicy::CORRIDOR_SLACK)
        } else {
            // Adjacent runs can flank an indel. Overlapping runs can instead
            // explain the same query bases with different conversion copies.
            placements.iter().any(|p| {
                if p.shift == shift {
                    return true;
                }
                let overlap = p
                    .run
                    .end
                    .min(run.end)
                    .saturating_sub(p.run.start.max(run.start));
                p.shift.abs_diff(shift) <= 4 && overlap * 2 < p.run.len().min(run.len())
            })
        };
        if duplicate {
            continue;
        }
        if placements.len() == limit {
            return Ok((placements, true));
        }
        placements.push(Placement { bits, shift, run });
    }
    Ok((placements, false))
}

/// Search the leading unpaired loci of each mate for the other mate.
pub(in crate::mapper::discovery) fn rescue(
    ranking: &mut Ranking<'_>,
    max_mate_gap: u64,
) -> Result<Vec<CandidateWindow>, MapperError> {
    rescue_with(ranking, None, max_mate_gap)
}

pub(in crate::mapper::discovery) fn rescue_symmetric(
    ranking: &mut Ranking<'_>,
    sym_packed: &[PackedQuery<'_>],
    max_mate_gap: u64,
) -> Result<Vec<CandidateWindow>, MapperError> {
    rescue_with(ranking, Some(sym_packed), max_mate_gap)
}

fn rescue_with(
    ranking: &mut Ranking<'_>,
    sym_packed: Option<&[PackedQuery<'_>]>,
    max_mate_gap: u64,
) -> Result<Vec<CandidateWindow>, MapperError> {
    let (reference, queries) = (ranking.reference, ranking.queries);
    let per_mate = SearchPolicy::local_loci();
    let Some(&first) = ranking.order.first() else {
        return Ok(Vec::new());
    };
    let leader = ranking.paired_bits(first)?;
    let mut conv_cache = Vec::new();
    let seeded = ranking.chains[first].paired_score(&ranking.chains);
    let symmetric = sym_packed.is_some();
    // Symmetric scores can reorder the entire set of compared chains.
    let mut unsearched_max = [None::<i32>; 2];
    let mut loci = [const { Vec::<(usize, usize, i32)>::new() }; 2];
    let compared = if symmetric {
        ranking.order.len().min(super::COMPARED_CHAINS)
    } else {
        ranking.order.len()
    };
    for n in 0..compared {
        let i = ranking.order[n];
        let seed = &ranking.seeds[i];
        let query = &queries[seed.query];
        let (Some(owner), None) = (query.role(), ranking.chains[i].partner) else {
            continue;
        };
        let loci = &mut loci[owner.index()];
        let near = |&(j, _, _): &(usize, usize, i32)| {
            let other = &ranking.seeds[j];
            (other.query, other.contig_id) == (seed.query, seed.contig_id)
                && (other.diagonal() - seed.diagonal()).unsigned_abs()
                    <= SearchPolicy::CORRIDOR_SLACK as u128
        };
        if (!symmetric && loci.len() == 2 * per_mate) || loci.iter().any(near) {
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
        let locus_bits = if let Some(sym) = sym_packed {
            conv_cache.resize(ranking.seeds.len(), None);
            let mut symmetric_bits = |j| {
                super::super::meth::paired_conv_bits(
                    reference,
                    sym,
                    ranking.seeds,
                    ranking,
                    &mut conv_cache,
                    j,
                )
            };
            let conv_bits = symmetric_bits(i)?;
            if bits + ranking.packed[partner].perfect(0..mate.bases.len()) + COMPETITIVE_BITS
                < leader
            {
                let conv_leader = symmetric_bits(first)?;
                if conv_bits + sym[partner].perfect(0..mate.bases.len()) + COMPETITIVE_BITS
                    < conv_leader
                {
                    continue;
                }
            }
            conv_bits
        } else {
            if bits + ranking.packed[partner].perfect(0..mate.bases.len()) + COMPETITIVE_BITS
                < leader
            {
                continue;
            }
            bits
        };
        if symmetric && loci.len() == per_mate {
            let best = &mut unsearched_max[owner.index()];
            *best = (*best).max(Some(locus_bits));
        } else {
            loci.push((i, partner, locus_bits));
        }
    }

    let mut found = Vec::with_capacity(SearchPolicy::local_anchors());
    let mut scratch = Scratch::default();
    for (owner, loci) in loci.iter().enumerate() {
        let unsearched = if symmetric {
            unsearched_max[owner]
        } else {
            loci.iter().skip(per_mate).map(|&(_, _, bits)| bits).max()
        };
        for &(i, partner, bits) in loci.iter().take(per_mate) {
            let seed = &ranking.seeds[i];
            let (query, mate) = (&queries[seed.query], &queries[partner]);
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
            let (placements, dropped) = locate_with_mode(
                &mut scratch,
                partner,
                &ranking.packed[partner],
                sym_packed.map(|s| &s[partner]),
                &Corridor {
                    packed: reference.packed_bases(),
                    origin: reference.contigs()[seed.contig_id as usize].base_offset + start as u64,
                    len: (end - start) as usize,
                },
                SearchPolicy::LOCAL_COPIES,
            )?;
            let unsearched_competitor =
                unsearched.is_some_and(|other| other + COMPETITIVE_BITS >= bits);
            let sampling = Sampling::MATE_CORRIDOR
                .when(dropped || seed.sampling.marked())
                .union(Sampling::MATE_COMPETITORS.when(unsearched_competitor));
            for Placement { shift, run, .. } in placements {
                let first = (start + (run.start as isize + shift) as i128) as u64;
                found.push(CandidateWindow {
                    query: partner,
                    contig_id: seed.contig_id,
                    query_start: run.start,
                    query_end: run.end,
                    support_reference_start: first,
                    support_reference_end: first + run.len() as u64,
                    sampling,
                    mismatches: super::Mismatches::default(),
                });
            }
        }
    }
    Ok(found)
}

#[cfg(test)]
fn locate(
    scratch: &mut Scratch,
    partner: usize,
    mate: &PackedQuery<'_>,
    corridor: &Corridor<'_>,
    limit: usize,
) -> Result<(Vec<Placement>, bool), MapperError> {
    locate_with_mode(scratch, partner, mate, None, corridor, limit)
}

#[cfg(test)]
mod tests;
