//! Stream the best matching contexts for each oriented query word. The key
//! is exact or a one-substitution neighbour at a requested start. Packed
//! flanks are a filtering hint;
//! in particular DNA padding and T use the same two bits.
use super::format::{invalid, AMBIGUOUS};
use super::runtime::PostingList;
use super::{Result, SearchIndex, SearchSpace};
use crate::reference::{packed_base_at, CanonicalReference, BASE_CODE_T};

#[derive(Default)]
pub(crate) struct SearchScratch {
    letters: Vec<u8>,
    hits: Vec<WordHit>,
}

#[derive(Clone, Copy)]
pub(crate) struct WordQuery<'a> {
    pub(crate) bases: &'a [u8],
    pub(crate) limit: usize,
    pub(crate) min_flank: usize,
    pub(crate) substitution_starts: Option<&'a [bool]>,
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct WordHit {
    pub(crate) contig: u64,
    /// Contig-relative coordinate of the word itself before extension.
    pub(crate) position: u64,
    pub(crate) left: u8,
    pub(crate) right: u8,
}

pub(crate) struct WordMatches<'a> {
    pub(crate) start: usize,
    pub(crate) occurrences: usize,
    /// Occurrences left by the search on the right flank. The rest are
    /// located well enough to know that they extend worse.
    pub(crate) available: usize,
    pub(crate) examined: usize,
    pub(crate) hits: &'a [WordHit],
}

impl WordMatches<'_> {
    /// Occurrences that nothing is known about.
    pub(crate) fn unexamined(&self) -> usize {
        self.available - self.examined
    }
}

impl SearchIndex {
    /// A rolling code visits all query offsets, so a run of k + stride - 1
    /// definite matching bases necessarily contains an indexed word. The
    /// optional mask selects starts where only the single-digit neighbours
    /// of the original word are requested. Ambiguities always break a word.
    /// A nonempty bucket still contributes its search counts when no hit
    /// reaches the requested number of matching flanking bases.
    pub(crate) fn matching_words(
        &self,
        reference: &CanonicalReference,
        query: WordQuery<'_>,
        scratch: &mut SearchScratch,
        mut consume: impl FnMut(WordMatches<'_>) -> Result<()>,
    ) -> Result<()> {
        let WordQuery {
            bases: query,
            limit,
            min_flank,
            substitution_starts,
        } = query;
        let k = self.key_len();
        if query.len() < k {
            return Ok(());
        }
        let space = self.space();
        let radix = space.radix();
        let modulus = radix.pow(k as u32);
        scratch.letters.clear();
        scratch
            .letters
            .extend(query.iter().map(|&b| space.digit(b).unwrap_or(AMBIGUOUS)));
        let letters = scratch.letters.as_slice();
        let contigs = reference.contigs();
        let packed_bases = reference.packed_bases();
        let hits = &mut scratch.hits;
        if hits.capacity() < limit {
            hits.reserve(limit - hits.len());
        }
        let mut contig_id = 0;
        let (mut key, mut run) = (0_u32, 0);
        // With a word of at most 15 bases and two eight-base flanks the
        // window fits in 62 bits. Mark padding and ambiguous bases separately.
        let mut context = 0_u64;
        let mut gaps = u32::MAX;
        let mut push_context = |base: u8| {
            context = (context << 2) | u64::from(base & 3);
            gaps = (gaps << 1) | u32::from(base == AMBIGUOUS);
            (context, gaps)
        };
        for &base in letters.iter().take(8) {
            push_context(base);
        }
        let left_shift = k + 8;
        for (x, &base) in letters.iter().enumerate() {
            let (context, gaps) = push_context(letters.get(x + 8).copied().unwrap_or(AMBIGUOUS));
            if base == AMBIGUOUS {
                key = 0;
                run = 0;
                continue;
            }
            key = (key * radix + u32::from(base)) % modulus;
            run += 1;
            if run < k {
                continue;
            }
            let start = x + 1 - k;
            if substitution_starts.is_some_and(|starts| !starts[start]) {
                continue;
            }
            let exact_bucket = if substitution_starts.is_none() {
                let bucket = self.bucket(key);
                if bucket.len() == 0 {
                    continue;
                }
                Some(bucket)
            } else {
                None
            };
            let code = (context as u32) << 16 | ((context >> (2 * left_shift)) as u32 & 0xffff);
            let left = (gaps >> left_shift).trailing_zeros().min(8) as usize;
            let right = (gaps as u8).leading_zeros() as usize;

            let mut visit = |bucket: PostingList<'_>| -> Result<()> {
                // The right context occupies the high bits. Shrink a repetitive
                // bucket by binary search, stopping before the first empty range.
                let mut first = 0;
                let mut end = bucket.len();
                for width in 1..=right {
                    if end - first <= limit {
                        break;
                    }
                    let mask = u32::MAX << (32 - 2 * width);
                    let split = |inclusive: bool| {
                        let (mut a, mut b) = (first, end);
                        while a < b {
                            let mid = a + (b - a) / 2;
                            let value = bucket.context(mid) & mask;
                            if value < code & mask || (inclusive && value == code & mask) {
                                a = mid + 1;
                            } else {
                                b = mid;
                            }
                        }
                        a
                    };
                    let span = split(false)..split(true);
                    if span.is_empty() {
                        break;
                    }
                    first = span.start;
                    end = span.end;
                }
                let available = end - first;
                let examined = available.min(limit);
                hits.clear();
                // The packed context gives an upper bound before resolving
                // a contig or checking individual DNA bases at ambiguities.
                let mut best = min_flank;
                #[cfg(feature = "diagnostics")]
                let mut tally = crate::diagnostics::WordTally::default();
                for i in 0..examined {
                    let offset = if examined == available {
                        i
                    } else {
                        (2 * i + 1) * available / (2 * examined)
                    };
                    let (context, global) = bucket.get(first + offset);
                    let diff = code ^ context;
                    let mut left = left.min(diff.trailing_zeros() as usize / 2);
                    let mut right = right.min(diff.leading_zeros() as usize / 2);
                    if left + right < best {
                        #[cfg(feature = "diagnostics")]
                        tally.dropped(left + right, min_flank);
                        continue;
                    }
                    let previous = &contigs[contig_id];
                    if !(previous.base_offset..previous.base_offset + previous.base_length)
                        .contains(&global)
                    {
                        contig_id = contigs.partition_point(|c| c.base_offset <= global) - 1;
                    }
                    let contig = &contigs[contig_id];
                    let position = global - contig.base_offset;
                    let after = position
                        .checked_add(k as u64)
                        .filter(|&end| end <= contig.base_length)
                        .ok_or_else(|| invalid("search word crosses its contig"))?;
                    if space == SearchSpace::Dna {
                        // All four DNA codes are in use. Validate T matches against
                        // real flanks before ranking so padding can neither hide nor
                        // displace a real hit at a contig boundary or ambiguity.
                        left = left.min(position as usize);
                        right = right.min((contig.base_length - after) as usize);
                        let definite = |q: usize, r: u64| {
                            letters[q] != 3 || packed_base_at(packed_bases, r) == BASE_CODE_T
                        };
                        for j in 0..left {
                            if !definite(start - j - 1, global - j as u64 - 1) {
                                left = j;
                                break;
                            }
                        }
                        for j in 0..right {
                            if !definite(x + 1 + j, global + (k + j) as u64) {
                                right = j;
                                break;
                            }
                        }
                    }
                    let span = left + right;
                    if span < best {
                        #[cfg(feature = "diagnostics")]
                        tally.dropped(span, min_flank);
                        continue;
                    }
                    if span > best {
                        best = span;
                        #[cfg(feature = "diagnostics")]
                        tally.displaced(hits.len());
                        hits.clear();
                    }
                    hits.push(WordHit {
                        contig: contig_id as u64,
                        position,
                        left: left as u8,
                        right: right as u8,
                    });
                }
                #[cfg(feature = "diagnostics")]
                tally.finish(
                    substitution_starts.is_some(),
                    bucket.len(),
                    available,
                    examined,
                );
                consume(WordMatches {
                    start,
                    occurrences: bucket.len(),
                    available,
                    examined,
                    hits,
                })
            };

            if let Some(bucket) = exact_bucket {
                visit(bucket)?;
            } else {
                // Change just one place in the base-radix word. Compute the
                // two flank codes once, and never probe the original key again.
                let mut weight = 1;
                for &digit in letters[start..=x].iter().rev() {
                    let digit = u32::from(digit);
                    let cleared = key - digit * weight;
                    for replacement in 0..radix {
                        if replacement != digit {
                            let bucket = self.bucket(cleared + replacement * weight);
                            if bucket.len() != 0 {
                                visit(bucket)?;
                            }
                        }
                    }
                    weight *= radix;
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    // Enumerate directly from the FASTA sequences. No packed digits, rolling
    // keys or context masks are shared with the index implementation.
    #[test]
    fn word_extensions_match_direct_enumeration_at_ends_and_ambiguities() {
        let sequences: &[&[u8]] = &[
            b"AGTACGTT",
            b"TTAGTACGTTNATACGCAGTACGTTTT",
            b"TNRGATCCGTTTATACGCAACTACGCTTTT",
            b"TTAATACATTATATATCCGGGGC",
        ];
        let temp = tempfile::tempdir().unwrap();
        let path = temp.path().join("r.fa");
        let artifact = temp.path().join("ref");
        let mut fasta = Vec::new();
        for (i, &seq) in sequences.iter().enumerate() {
            fasta.extend(format!(">r{i}\n").bytes());
            fasta.extend_from_slice(seq);
            fasta.push(b'\n');
        }
        std::fs::write(&path, fasta).unwrap();
        crate::reference::prepare_reference(&path, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let query = b"TTTAGTACGTTTTNATACGCAACTACGCTTTTAGTACGTT";
        for space in SearchSpace::ALL {
            let index = SearchIndex::open(&artifact, space, reference.reference_id()).unwrap();
            let transform = |base| match (space, base) {
                (SearchSpace::C2t, b'C') => b'T',
                (SearchSpace::G2a, b'G') => b'A',
                _ => base,
            };
            let same = |a, b| b"ACGT".contains(&a) && transform(a) == transform(b);
            let k = index.key_len();
            let mask: Vec<_> = (0..query.len()).map(|q| q % 3 != 1).collect();
            let digits = |seq: &[u8]| seq.iter().copied().map(transform).collect::<Vec<_>>();
            for changes in [0, 1] {
                let starts = (changes == 1).then_some(mask.as_slice());
                let mut expected = BTreeMap::new();
                for q in 0..=query.len() - k {
                    if starts.is_some_and(|s| !s[q])
                        || !query[q..q + k].iter().all(|b| b"ACGT".contains(b))
                    {
                        continue;
                    }
                    let mut groups = BTreeMap::<_, Vec<_>>::new();
                    for (c, &seq) in sequences.iter().enumerate() {
                        for r in (0..=seq.len() - k).step_by(index.stride()) {
                            if !seq[r..r + k].iter().all(|b| b"ACGT".contains(b))
                                || (0..k).filter(|&i| !same(query[q + i], seq[r + i])).count()
                                    != changes
                            {
                                continue;
                            }
                            let left = (1..=8.min(q).min(r))
                                .take_while(|&i| same(query[q - i], seq[r - i]))
                                .count();
                            let right = (0..8.min(query.len() - q - k).min(seq.len() - r - k))
                                .take_while(|&i| same(query[q + k + i], seq[r + k + i]))
                                .count();
                            groups
                                .entry(digits(&seq[r..r + k]))
                                .or_default()
                                .push((c as u64, r as u64, left, right));
                        }
                    }
                    for (word, mut positions) in groups {
                        let best = positions.iter().map(|h| h.2 + h.3).max().unwrap();
                        let n = positions.len();
                        positions.retain(|h| h.2 + h.3 == best);
                        expected.insert((q, word), (n, positions));
                    }
                }
                let mut actual = BTreeMap::new();
                let mut scratch = SearchScratch::default();
                index
                    .matching_words(
                        &reference,
                        WordQuery {
                            bases: query,
                            limit: 256,
                            min_flank: 0,
                            substitution_starts: starts,
                        },
                        &mut scratch,
                        |word| {
                            assert_eq!(word.examined, word.occurrences);
                            assert_eq!(word.unexamined(), 0);
                            let mut positions: Vec<_> = word
                                .hits
                                .iter()
                                .map(|h| {
                                    (
                                        h.contig,
                                        h.position,
                                        usize::from(h.left),
                                        usize::from(h.right),
                                    )
                                })
                                .collect();
                            positions.sort_unstable();
                            let (c, r, _, _) = positions[0];
                            let key = digits(&sequences[c as usize][r as usize..r as usize + k]);
                            assert!(actual
                                .insert((word.start, key), (word.occurrences, positions))
                                .is_none());
                            Ok(())
                        },
                    )
                    .unwrap();
                assert_eq!(actual, expected, "{space:?}, {changes} changes");
            }
        }
    }

    #[test]
    fn occurrences_with_a_worse_right_flank_are_not_unexamined() {
        // Eight copies of a word share its right flank. Many others differ
        // in the first flanking base.
        let word = b"ACGTTGCA";
        let mut fasta = Vec::new();
        for i in 0..64 {
            let flank: &[u8] = if i < 8 { b"CCGATTAC" } else { b"GCGATTAC" };
            fasta.extend(format!(">r{i}\n").bytes());
            fasta.extend([word.as_slice(), flank, b"\n"].concat());
        }
        let temp = tempfile::tempdir().unwrap();
        let (path, artifact) = (temp.path().join("r.fa"), temp.path().join("ref"));
        std::fs::write(&path, fasta).unwrap();
        crate::reference::prepare_reference(&path, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let index =
            SearchIndex::open(&artifact, SearchSpace::Dna, reference.reference_id()).unwrap();
        assert_eq!(index.key_len(), word.len());
        for (limit, examined, unexamined) in [(8, 8, 0), (4, 4, 4)] {
            let mut seen = Vec::new();
            index
                .matching_words(
                    &reference,
                    WordQuery {
                        bases: b"ACGTTGCACCGATTAC",
                        limit,
                        min_flank: 0,
                        substitution_starts: None,
                    },
                    &mut SearchScratch::default(),
                    |word| {
                        if word.start == 0 {
                            seen.push((word.occurrences, word.examined, word.unexamined()));
                            // Every examined copy of the best flank is kept.
                            assert_eq!(word.hits.len(), examined);
                        }
                        Ok(())
                    },
                )
                .unwrap();
            assert_eq!(seen, [(64, examined, unexamined)]);
        }
    }
}
