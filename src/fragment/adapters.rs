//! 3' read-through adapter candidates used by production runs.

use super::{definite_base, ADAPTER_MIN_ALIGNED_BASES};
use crate::input::ReadRole;

pub(crate) const fn is_adapter_base(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T')
}

#[derive(Debug, Clone, Copy)]
struct KnownAdapter {
    id: &'static str,
    sequence: &'static [u8],
}

/// Illumina adapter trimming sequences, grouped by the read in which they occur.
/// The shorter TruSeq DNA Methylation sequences are prefixes of these TruSeq entries.
///
/// Sources:
/// https://support-docs.illumina.com/SHARE/AdapterSequences/Content/SingleIndexes.htm
/// https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-DNAMethyl.htm
/// https://support-docs.illumina.com/SHARE/AdapterSequences/Content/Nextera_Illumina-Sequences.htm
const R1_KNOWN: &[KnownAdapter] = &[
    KnownAdapter {
        id: "truseq-r1",
        sequence: b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",
    },
    KnownAdapter {
        id: "illumina-prep-nextera",
        sequence: b"CTGTCTCTTATACACATCT",
    },
    KnownAdapter {
        id: "dna-pcr-free-prep-secondary",
        sequence: b"ATGTGTATAAGAGACA",
    },
];

const R2_KNOWN: &[KnownAdapter] = &[
    KnownAdapter {
        id: "truseq-r2",
        sequence: b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
    },
    KnownAdapter {
        id: "illumina-prep-nextera",
        sequence: b"CTGTCTCTTATACACATCT",
    },
    KnownAdapter {
        id: "dna-pcr-free-prep-secondary",
        sequence: b"ATGTGTATAAGAGACA",
    },
];

/// Candidate selection for one read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MateAdapter<'a> {
    Known,
    None,
    Sequence(&'a [u8]),
}

impl MateAdapter<'_> {
    /// Visits the exact candidates used by matching and artifact provenance.
    pub(crate) fn for_each_candidate(self, role: ReadRole, mut visit: impl FnMut(&str, &[u8])) {
        match self {
            Self::None => {}
            Self::Sequence(sequence) => visit("user", sequence),
            Self::Known => {
                let candidates = match role {
                    ReadRole::R1 => R1_KNOWN,
                    ReadRole::R2 => R2_KNOWN,
                };
                for candidate in candidates {
                    visit(candidate.id, candidate.sequence);
                }
            }
        }
    }

    /// Check a boundary already selected by the mate overlap, without looking elsewhere.
    pub(super) fn matches_at(self, read: &[u8], role: ReadRole, start: usize) -> bool {
        let Some(tail) = read
            .get(start..)
            .filter(|tail| tail.len() >= ADAPTER_MIN_ALIGNED_BASES)
        else {
            return false;
        };
        let mut found = false;
        self.for_each_candidate(role, |_, adapter| found = found || matches(tail, adapter));
        found
    }

    pub(super) fn first_match(self, read: &[u8], role: ReadRole) -> Option<usize> {
        let end = read.len().checked_sub(ADAPTER_MIN_ALIGNED_BASES)? + 1;
        let mut first = None;
        self.for_each_candidate(role, |_, adapter| {
            let limit = first.unwrap_or(end);
            let mut start = 0;
            if let Some(prefix) = adapter.first_chunk::<8>() {
                let expected = u64::from_ne_bytes(*prefix);
                for window in read.windows(8).take(limit) {
                    let observed = u64::from_ne_bytes(window.try_into().unwrap());
                    // Ignore case. Adding 0x7f to each seven-bit lane sets
                    // its high bit exactly for nonzero differences. Full
                    // verification still rejects ambiguous bases.
                    let diff = (observed ^ expected) & 0x5f5f_5f5f_5f5f_5f5f;
                    let errors = (diff + 0x7f7f_7f7f_7f7f_7f7f) & 0x8080_8080_8080_8080;
                    let budget = adapter.len().min(read.len() - start) / 10;
                    if errors.count_ones() as usize <= budget && matches(&read[start..], adapter) {
                        first = Some(start);
                        return;
                    }
                    start += 1;
                }
            }
            // Six- and seven-base suffixes (and short custom adapters).
            if let Some(hit) = (start..limit).find(|&i| matches(&read[i..], adapter)) {
                first = Some(hit);
            }
        });
        first
    }
}

fn matches(tail: &[u8], adapter: &[u8]) -> bool {
    let aligned = tail.len().min(adapter.len());
    if aligned < ADAPTER_MIN_ALIGNED_BASES {
        return false;
    }
    // An early exit must use the budget for the entire compared span,
    // not the number of bases checked so far.
    let allowed_mismatches = aligned / 10;
    let mut mismatches = 0;
    for (&observed, &expected) in tail.iter().zip(adapter) {
        match (definite_base(observed), definite_base(expected)) {
            (Some(observed), Some(expected)) if observed == expected => {}
            (Some(_), Some(_)) => {
                mismatches += 1;
                if mismatches > allowed_mismatches {
                    return false;
                }
            }
            _ => return false,
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn prefix_filter_agrees_with_scalar_search() {
        let mut state = 0x8794c050u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 32) as usize
        };
        for case in 0..10_000 {
            let role = ReadRole::ALL[next() % 2];
            let known = if role == ReadRole::R1 {
                R1_KNOWN
            } else {
                R2_KNOWN
            };
            let custom: Vec<_> = (0..next() % 97).map(|_| b"ACGTacgt"[next() % 8]).collect();
            let (source, adapter) = if case % 2 == 0 {
                (MateAdapter::Known, known[next() % known.len()].sequence)
            } else {
                (MateAdapter::Sequence(&custom), custom.as_slice())
            };
            let mut read: Vec<_> = (0..next() % 175)
                .map(|_| b"ACGTNacgt"[next() % 9])
                .collect();
            let n = next() % (adapter.len() + 1);
            let mut tail = adapter[..n].to_vec();
            for _ in 0..next() % (n / 10 + 3) {
                if n != 0 {
                    tail[next() % n] = b"ACGTNRacgt"[next() % 10];
                }
            }
            read.extend(tail);
            let expected = (0..read.len()).find(|&i| {
                let mut hit = false;
                source
                    .for_each_candidate(role, |_, candidate| hit |= matches(&read[i..], candidate));
                hit
            });
            assert_eq!(source.first_match(&read, role), expected, "case {case}");
        }
    }

    #[test]
    fn allows_ten_percent_mismatches_over_the_whole_compared_span() {
        let adapter = R1_KNOWN[0].sequence;
        let source = MateAdapter::Sequence(adapter);
        let observed = |len, errors| {
            let mut observed = adapter[..len].to_vec();
            // All mismatches are at the start of the adapter.
            for base in &mut observed[..errors] {
                *base = if *base == b'A' { b'C' } else { b'A' };
            }
            observed
        };
        for (len, errors, expected) in [
            (adapter.len(), 3, Some(0)),
            (adapter.len(), 4, None),
            (30, 3, Some(0)),
            (29, 3, None),
            (10, 1, Some(0)),
            (9, 1, None),
            (6, 0, Some(0)),
            (5, 0, None),
        ] {
            assert_eq!(
                source.first_match(&observed(len, errors), ReadRole::R1),
                expected,
                "{len} bases, {errors} mismatches"
            );
        }
    }

    #[test]
    fn takes_the_leftmost_hit_across_all_candidates() {
        for (role, candidates) in [(ReadRole::R1, R1_KNOWN), (ReadRole::R2, R2_KNOWN)] {
            let observed = [b"GGGGG", candidates[2].sequence, candidates[0].sequence].concat();
            assert_eq!(
                MateAdapter::Known.first_match(&observed, role),
                Some(5),
                "{role:?}"
            );
            assert_eq!(MateAdapter::None.first_match(&observed, role), None);
        }
    }

    #[test]
    fn raw_ambiguous_bases_do_not_supply_terminal_adapter_evidence() {
        let source = MateAdapter::Sequence(b"ACGTCAGTGA");
        let read = b"GGGGGacgtcagtga";
        assert_eq!(source.first_match(read, ReadRole::R1), Some(5));
        for symbol in b"NRYSWKMBDHVnryswkmbdhv" {
            for offset in [0, 7] {
                let mut ambiguous_read = read.to_vec();
                ambiguous_read[5 + offset] = *symbol;
                assert_eq!(
                    source.first_match(&ambiguous_read, ReadRole::R1),
                    None,
                    "symbol {} at adapter offset {offset}",
                    char::from(*symbol)
                );
            }
        }
    }
}
