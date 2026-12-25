//! Compare bases sixteen at a time against the packed reference. Every
//! result is exactly that of the comparison base by base, which also remains
//! in use for a block with an ambiguous base on either side.
use super::SearchSpace;
use crate::reference::{base_code, decode_base, occupied, packed_word, CanonicalReference};
use crate::search::{Result, SearchError};

const BLOCK: usize = 16;

/// Bits lost by a mismatch.
pub(super) const MISMATCH: i32 = 5;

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
pub(super) trait Scan {
    /// Consecutive matches from an offset, and their bits.
    fn matches(&mut self, at: usize, count: usize, bits: i32);
    /// One mismatch. Whether the scan ends here.
    fn mismatch(&mut self, at: usize) -> bool;
}

/// A query with the reference bases that match each of its bases.
pub(super) struct PackedQuery<'a> {
    space: SearchSpace,
    bases: &'a [u8],
    /// One nibble per base, zero for an ambiguous base. The reference codes
    /// have one bit per base, so an intersection finds the matches.
    accepted: Vec<u8>,
    /// Reference bases whose match is worth one bit only, in every nibble.
    convertible: u64,
}

impl<'a> PackedQuery<'a> {
    pub(super) fn new(space: SearchSpace, bases: &'a [u8]) -> Self {
        let code = |base: u8| match (space, base) {
            (SearchSpace::C2t, b'T') => 0xa,
            (SearchSpace::G2a, b'A') => 0x5,
            (_, b'A') => 0x1,
            (_, b'C') => 0x2,
            (_, b'G') => 0x4,
            (_, b'T') => 0x8,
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
        Self {
            space,
            bases,
            accepted,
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

    pub(super) fn bases(&self) -> &'a [u8] {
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
        // Without its lowest bit, a single base leaves nothing.
        (occupied(x) == expected && occupied(y) == expected && y & (y - expected) == 0)
            .then_some(x & y)
    }

    #[inline]
    fn bits(&self, matches: u64) -> i32 {
        2 * matches.count_ones() as i32 - (matches & self.convertible).count_ones() as i32
    }

    /// Matched information of a range of the query without a mismatch.
    pub(super) fn perfect(&self, span: std::ops::Range<usize>) -> i32 {
        self.bases[span]
            .iter()
            .map(|&base| base_score(self.space, base, base))
            .sum()
    }

    fn score_at(&self, reference: &[u8], q: usize, r: u64) -> Result<i32> {
        Ok(base_score(
            self.space,
            self.bases[q],
            decoded(reference, r)?,
        ))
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
                let mismatches = n as i32 - matches.count_ones() as i32;
                score += self.bits(matches) - MISMATCH * mismatches;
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
    pub(super) fn scan(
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
            let mut at = 0;
            loop {
                let next = count.min(mismatches.leading_zeros() as usize / 4);
                if next > at {
                    let run = matches & first(next) & !first(at);
                    scan.matches(done + at, next - at, self.bits(run));
                }
                if next == count {
                    break;
                }
                if scan.mismatch(done + next) {
                    return Ok(());
                }
                at = next + 1;
                mismatches &= !first(at);
            }
        }
        Ok(())
    }
}

/// The bases of a query word that conversion spared. They tell some copies of
/// the same transformed word apart.
pub(super) struct Conserved {
    converted: u128,
    marks: u128,
}

impl Conserved {
    /// An extended word has at most 31 bases, so with a leading half byte it
    /// fits the sixteen bytes that are read at once.
    pub(super) const MAX_BASES: usize = 31;

    pub(super) fn new(word: &[u8], base: u8) -> Self {
        debug_assert!(word.len() <= Self::MAX_BASES);
        // The ordinary mismatches were already penalized by flank scoring.
        // Only original C/T (or G/A) differences vanished during conversion.
        let counterpart = match base {
            b'C' => b'T',
            b'G' => b'A',
            _ => unreachable!(),
        };
        let code = u128::from(base_code(counterpart).expect("a definite base"));
        let (mut codes, mut marks) = (0, 0);
        for (i, _) in word.iter().enumerate().filter(|&(_, &b)| b == base) {
            codes |= code << (124 - 4 * i);
            marks |= 1 << (124 - 4 * i);
        }
        Self {
            converted: codes,
            marks,
        }
    }

    /// Conflicts with an exact reference counterpart in the collapsed alphabet.
    #[inline]
    pub(super) fn conflicts(&self, reference: &CanonicalReference, position: u64) -> Result<u8> {
        if self.marks == 0 {
            return Ok(0);
        }
        let bases = reference.packed_bases();
        let word = (u128::from(packed_word(bases, position)) << 64)
            | u128::from(packed_word(bases, position + BLOCK as u64));
        let lanes = |w: u128| (w | (w >> 1) | (w >> 2) | (w >> 3)) & self.marks;
        if lanes(word) != self.marks {
            // Report a reserved code like any other read of it.
            for i in 0..Self::MAX_BASES as u64 {
                if (self.marks >> (124 - 4 * i)) & 1 != 0 {
                    decoded(bases, position + i)?;
                }
            }
        }
        Ok((self.marks & !lanes(word ^ self.converted)).count_ones() as u8)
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

        fn mismatch(&mut self, at: usize) -> bool {
            self.steps.push((at, false));
            self.mismatches += 1;
            self.mismatches == self.limit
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

    #[test]
    fn only_conversion_hidden_conflicts_break_ties() {
        let directory = tempfile::tempdir().unwrap();
        let (fasta, artifact) = (directory.path().join("r.fa"), directory.path().join("ref"));
        let mut bases = b"ACMGRSVTWYHKDBN".repeat(6);
        bases.extend(b"CGCGGCCCGTCAG");
        std::fs::write(&fasta, [b">r\n", bases.as_slice(), b"\n"].concat()).unwrap();
        crate::reference::prepare_reference(&fasta, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let query = b"CGTACCGNGGCATCCGGTTACGCAGCGTCAG";
        assert_eq!(query.len(), Conserved::MAX_BASES);
        for base in *b"CG" {
            let counterpart = if base == b'C' { b'T' } else { b'A' };
            for length in 0..=query.len() {
                let conserved = Conserved::new(&query[..length], base);
                for position in 0..=bases.len() - length {
                    let expected = (0..length)
                        .filter(|&i| query[i] == base)
                        .filter(|&i| {
                            reference.base_at((position + i) as u64).unwrap() == counterpart
                        })
                        .count();
                    let found = conserved.conflicts(&reference, position as u64).unwrap();
                    assert_eq!(usize::from(found), expected);
                }
            }
        }
    }
}
