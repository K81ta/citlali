//! Compare bases sixteen at a time against the packed reference. Every
//! result is exactly that of the comparison base by base, which also remains
//! in use for a block with an ambiguous base on either side.
use super::SearchSpace;
use crate::reference::{decode_base, occupied, packed_word};
use crate::search::{Result, SearchError};

const BLOCK: usize = 16;

#[inline]
pub(in crate::mapper) fn definite(word: u64, expected: u64) -> bool {
    // Removing the lowest bit in each occupied nibble must leave nothing.
    occupied(word) == expected && word & word.wrapping_sub(expected) == 0
}

/// Bits lost by a mismatch.
pub(in crate::mapper::discovery) const MISMATCH: i32 = 5;

/// Two bits for a match, one for either state of a convertible base.
pub(super) fn base_score(space: SearchSpace, x: u8, y: u8) -> i32 {
    match (space, x, y) {
        (SearchSpace::C2t, b'T', b'C' | b'T')
        | (SearchSpace::C2t, b'C', b'C')
        | (SearchSpace::G2a, b'A', b'G' | b'A')
        | (SearchSpace::G2a, b'G', b'G') => 1,
        (_, b'N', _) | (_, _, b'N') => 0,
        _ if x == y => 2,
        _ => -MISMATCH,
    }
}

/// Symmetric 3-letter score where conversion-equivalent bases (`C`/`T` in C2T,
/// `A`/`G` in G2A) match each other for 1 bit.
pub(super) fn base_score_symmetric(space: SearchSpace, x: u8, y: u8) -> i32 {
    match (space, x, y) {
        (SearchSpace::C2t, b'C' | b'T', b'C' | b'T')
        | (SearchSpace::G2a, b'A' | b'G', b'A' | b'G') => 1,
        (_, b'N', _) | (_, _, b'N') => 0,
        _ if x == y => 2,
        _ => -MISMATCH,
    }
}

/// The first `n` of sixteen nibbles.
#[inline]
fn first(n: usize) -> u64 {
    if n == 0 {
        0
    } else {
        u64::MAX << (64 - 4 * n)
    }
}

fn reversed(word: u64) -> u64 {
    const LOW: u64 = 0x0f0f_0f0f_0f0f_0f0f;
    let bytes = word.swap_bytes();
    ((bytes & LOW) << 4) | ((bytes >> 4) & LOW)
}

fn decoded(reference: &[u8], position: u64) -> Result<u8> {
    decode_base((packed_word(reference, position) >> 60) as u8)
        .map_err(|e| SearchError::Invalid(e.to_string()))
}

/// What a scan along a diagonal does with the bases that it passes.
pub(in crate::mapper::discovery) trait Scan {
    /// Consecutive matches from an offset, and their bits.
    fn matches(&mut self, at: usize, count: usize, bits: i32);
    /// Consecutive mismatches. Return true to end the scan.
    fn mismatches(&mut self, at: usize, count: usize) -> bool;

    fn mismatch(&mut self, at: usize) -> bool {
        self.mismatches(at, 1)
    }
}

/// A query with the reference bases that match each of its bases.
pub(in crate::mapper::discovery) struct PackedQuery<'a> {
    space: SearchSpace,
    bases: &'a [u8],
    /// One nibble per base, zero for an ambiguous base. The reference codes
    /// have one bit per base, so an intersection finds the matches.
    accepted: Vec<u8>,
    /// Reference bases whose match is worth one bit only, in every nibble.
    convertible: u64,
    symmetric: bool,
    perfect: i32,
}

impl<'a> PackedQuery<'a> {
    pub(super) fn new(space: SearchSpace, bases: &'a [u8]) -> Self {
        Self::build(space, bases, false)
    }

    /// Symmetric 3-letter query for WGBS extension and conversion-rival retention.
    pub(in crate::mapper::discovery) fn new_symmetric(space: SearchSpace, bases: &'a [u8]) -> Self {
        Self::build(space, bases, true)
    }

    fn build(space: SearchSpace, bases: &'a [u8], symmetric: bool) -> Self {
        let code = |base: u8| match (space, symmetric, base) {
            (SearchSpace::C2t, true, b'C' | b'T') => 0xa,
            (SearchSpace::G2a, true, b'A' | b'G') => 0x5,
            (SearchSpace::C2t, false, b'T') => 0xa,
            (SearchSpace::G2a, false, b'A') => 0x5,
            (_, _, b'A') => 0x1,
            (_, _, b'C') => 0x2,
            (_, _, b'G') => 0x4,
            (_, _, b'T') => 0x8,
            _ => 0,
        };
        // Whole words can be read from any base.
        let mut accepted = Vec::with_capacity(bases.len().div_ceil(2) + 8);
        accepted.extend(
            bases
                .chunks(2)
                .map(|pair| (code(pair[0]) << 4) | pair.get(1).map_or(0, |&b| code(b))),
        );
        accepted.extend([0; 8]);
        let score_fn = if symmetric {
            base_score_symmetric
        } else {
            base_score
        };
        Self {
            space,
            bases,
            accepted,
            symmetric,
            perfect: bases.iter().map(|&x| score_fn(space, x, x)).sum(),
            convertible: match space {
                SearchSpace::Dna => 0,
                SearchSpace::C2t => 0xaaaa_aaaa_aaaa_aaaa,
                SearchSpace::G2a => 0x5555_5555_5555_5555,
            },
        }
    }

    pub(super) fn space(&self) -> SearchSpace {
        self.space
    }

    pub(in crate::mapper::discovery) fn bases(&self) -> &'a [u8] {
        self.bases
    }

    /// The matches of `n` bases as one bit in their nibble, or nothing if any
    /// base on either side is ambiguous.
    #[inline]
    fn block(&self, reference: &[u8], q: usize, r: u64, n: usize) -> Option<u64> {
        let covered = first(n);
        let x = packed_word(&self.accepted, q as u64) & covered;
        let y = packed_word(reference, r) & covered;
        let expected = occupied(covered);
        (occupied(x) == expected && definite(y, expected)).then_some(x & y)
    }

    #[inline]
    fn bits(&self, matches: u64, count: usize) -> i32 {
        2 * count as i32 - (matches & self.convertible).count_ones() as i32
    }

    /// Both selection and mate rescue ask for the same whole-query bound.
    pub(in crate::mapper::discovery) fn perfect(&self, span: std::ops::Range<usize>) -> i32 {
        if span == (0..self.bases.len()) {
            self.perfect
        } else {
            let score_fn = if self.symmetric {
                base_score_symmetric
            } else {
                base_score
            };
            self.bases[span]
                .iter()
                .map(|&x| score_fn(self.space, x, x))
                .sum()
        }
    }

    fn score_at(&self, reference: &[u8], q: usize, r: u64) -> Result<i32> {
        let score_fn = if self.symmetric {
            base_score_symmetric
        } else {
            base_score
        };
        Ok(score_fn(self.space, self.bases[q], decoded(reference, r)?))
    }

    /// Matched information of a range of the query on one diagonal.
    pub(super) fn matched(
        &self,
        reference: &[u8],
        span: std::ops::Range<usize>,
        r: u64,
    ) -> Result<i32> {
        let mut score = 0;
        for done in (0..span.len()).step_by(BLOCK) {
            let n = BLOCK.min(span.len() - done);
            let (q, r) = (span.start + done, r + done as u64);
            if let Some(matches) = self.block(reference, q, r, n) {
                let count = matches.count_ones() as usize;
                score += self.bits(matches, count) - MISMATCH * (n - count) as i32;
            } else {
                for i in 0..n {
                    score += self.score_at(reference, q + i, r + i as u64)?;
                }
            }
        }
        Ok(score)
    }

    /// Pass over `n` bases from here on, or in reverse over the `n` bases
    /// before. Offsets count from here. Bases without a score are skipped.
    #[inline]
    pub(in crate::mapper::discovery) fn scan(
        &self,
        reference: &[u8],
        (q, r): (usize, u64),
        n: usize,
        reverse: bool,
        scan: &mut impl Scan,
    ) -> Result<()> {
        for done in (0..n).step_by(BLOCK) {
            let count = BLOCK.min(n - done);
            let (first_q, first_r) = if reverse {
                (q - done - count, r - (done + count) as u64)
            } else {
                (q + done, r + done as u64)
            };
            let Some(mut matches) = self.block(reference, first_q, first_r, count) else {
                for i in 0..count {
                    let ahead = if reverse { count - 1 - i } else { i };
                    let score =
                        self.score_at(reference, first_q + ahead, first_r + ahead as u64)?;
                    if score > 0 {
                        scan.matches(done + i, 1, score);
                    } else if score < 0 && scan.mismatch(done + i) {
                        return Ok(());
                    }
                }
                continue;
            };
            if reverse {
                matches = reversed(matches) << (4 * (BLOCK - count));
            }
            let mut mismatches = occupied(first(count)) & !occupied(matches);
            if mismatches == 0 {
                scan.matches(done, count, self.bits(matches, count));
                continue;
            }
            let mut at = 0;
            loop {
                let next = count.min(mismatches.leading_zeros() as usize / 4);
                if next > at {
                    let run = matches & first(next) & !first(at);
                    scan.matches(done + at, next - at, self.bits(run, next - at));
                }
                if next == count {
                    break;
                }
                // The next nonzero nibble ends a run of mismatches. Consecutive
                // penalties can be charged together until a match can score again.
                at = count.min((matches & !first(next)).leading_zeros() as usize / 4);
                if scan.mismatches(done + next, at - next) {
                    return Ok(());
                }
                mismatches &= !first(at);
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const QUERY: &[u8] = b"ACGTNMRWSYKVHDBacgtn";

    fn pack(codes: &[u8]) -> Vec<u8> {
        codes
            .chunks(2)
            .map(|pair| (pair[0] << 4) | pair.get(1).copied().unwrap_or(0))
            .collect()
    }

    fn random(state: &mut u64, below: usize) -> usize {
        *state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((*state >> 33) as usize) % below
    }

    /// Every event of a scan, with runs split into their bases.
    #[derive(Default, PartialEq, Debug)]
    struct Trace {
        mismatches: usize,
        limit: usize,
        steps: Vec<(usize, bool)>,
        bits: i32,
    }

    impl Scan for Trace {
        fn matches(&mut self, at: usize, count: usize, bits: i32) {
            self.steps.extend((at..at + count).map(|i| (i, true)));
            self.bits += bits;
        }

        fn mismatches(&mut self, at: usize, count: usize) -> bool {
            (at..at + count).any(|i| {
                self.steps.push((i, false));
                self.mismatches += 1;
                self.mismatches == self.limit
            })
        }
    }

    #[test]
    fn every_pair_of_codes_scores_like_single_bases() {
        for space in SearchSpace::ALL {
            for &x in QUERY {
                for code in 0..16 {
                    // Alone, and within blocks of definite bases.
                    for (length, at) in [(1, 0), (16, 0), (16, 15), (35, 20), (35, 34)] {
                        let mut bases = vec![b'G'; length];
                        let mut codes = vec![4; length];
                        (bases[at], codes[at]) = (x, code);
                        let query = PackedQuery::new(space, &bases);
                        let found = query.matched(&pack(&codes), 0..length, 0);
                        let Ok(y) = decode_base(code) else {
                            assert!(found.is_err());
                            continue;
                        };
                        let rest = base_score(space, b'G', b'G') * (length as i32 - 1);
                        assert_eq!(found.unwrap(), rest + base_score(space, x, y));
                    }
                }
            }
        }
    }

    #[test]
    fn scans_match_single_bases_in_both_directions() {
        let mut state = 7;
        for round in 0..3000 {
            let space = SearchSpace::ALL[round % 3];
            let length = 1 + random(&mut state, 70);
            let offset = random(&mut state, 5);
            let ambiguous = round % 4 == 0;
            let mut codes: Vec<u8> = (0..length + offset)
                .map(|_| [1, 2, 4, 8][random(&mut state, 4)])
                .collect();
            let mut bases: Vec<u8> = codes[offset..]
                .iter()
                .map(|&c| decode_base(c).unwrap())
                .collect();
            for base in &mut bases {
                if random(&mut state, 8) == 0 {
                    *base = QUERY[random(&mut state, if ambiguous { QUERY.len() } else { 4 })];
                }
            }
            if ambiguous {
                let i = random(&mut state, codes.len());
                codes[i] = 1 + random(&mut state, 15) as u8;
            }
            let reference = pack(&codes);
            let query = PackedQuery::new(space, &bases);
            let start = random(&mut state, length);
            let n = random(&mut state, length - start + 1);
            let score =
                |q: usize| base_score(space, bases[q], decode_base(codes[offset + q]).unwrap());
            let origin = (offset + start) as u64;
            let expected: i32 = (start..start + n).map(score).sum();
            let found = query.matched(&reference, start..start + n, origin);
            assert_eq!(found.unwrap(), expected);
            for reverse in [false, true] {
                let limit = 1 + random(&mut state, 6);
                let mut expected = Trace {
                    limit,
                    ..Trace::default()
                };
                for i in 0..n {
                    let q = if reverse {
                        start + n - 1 - i
                    } else {
                        start + i
                    };
                    match score(q) {
                        0 => {}
                        bits if bits > 0 => expected.matches(i, 1, bits),
                        _ if expected.mismatch(i) => break,
                        _ => {}
                    }
                }
                let mut found = Trace {
                    limit,
                    ..Trace::default()
                };
                let from = if reverse { start + n } else { start };
                let from = (from, (offset + from) as u64);
                query
                    .scan(&reference, from, n, reverse, &mut found)
                    .unwrap();
                assert_eq!(found, expected);
            }
        }
    }

    #[test]
    fn a_reserved_code_ends_a_scan_with_an_error() {
        let query = PackedQuery::new(SearchSpace::Dna, &[b'A'; 40]);
        let mut codes = [1; 40];
        codes[25] = 0;
        let reference = pack(&codes);
        for (from, reverse) in [(0, false), (40, true)] {
            let mut trace = Trace::default();
            let found = query.scan(&reference, (from, from as u64), 40, reverse, &mut trace);
            assert!(found.is_err());
        }
        assert!(query.matched(&reference, 0..25, 0).is_ok());
    }
}
