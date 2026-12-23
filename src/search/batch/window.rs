//! Every occurrence of a short window of a query, not just the best matches
//! of its words.
use super::*;

/// Bases of a window beside its word. The packed contexts show as many on
/// either side of a posting.
const FLANK: usize = 8;

impl SearchIndex {
    /// Bases of a window. Its occurrences without a mismatch all contain an
    /// indexed word at one of the first `stride` starts.
    pub(crate) fn window_len(&self) -> usize {
        self.key_len() + FLANK
    }

    /// Prepare a query for `window`, and count the postings of the word at
    /// each start, none for an ambiguous word.
    pub(crate) fn survey(
        &self,
        query: &[u8],
        scratch: &mut SearchScratch,
        counts: &mut Vec<Option<u32>>,
    ) {
        let k = self.key_len();
        scratch.encode(self.space(), k, query);
        let keys = scratch.keys.get(k - 1..).unwrap_or_default();
        counts.clear();
        counts.extend(keys.iter().enumerate().map(|(i, &key)| {
            if let Some(&key) = keys.get(i + DIRECTORY_LEAD).filter(|&&key| key != NO_KEY) {
                self.prefetch(key);
            }
            (key != NO_KEY).then(|| self.bucket(key).len() as u32)
        }));
    }

    /// Announce the postings of a window of the surveyed query.
    pub(crate) fn prefetch_window(&self, first: usize, limit: usize, scratch: &SearchScratch) {
        let end = first + self.key_len() - 1;
        for &key in &scratch.keys[end..end + self.stride()] {
            self.bucket(key).prefetch(limit);
        }
    }

    /// Visit the occurrences of the words of a definite window of the
    /// surveyed query that extend by at least the flank of a window. Whether
    /// these include every occurrence of the window: a word with more than
    /// `limit` similar ones is left out.
    pub(crate) fn window(
        &self,
        reference: &CanonicalReference,
        first: usize,
        limit: usize,
        scratch: &SearchScratch,
        occurrences: &mut u64,
        mut consume: impl FnMut(usize, WordHit) -> Result<()>,
    ) -> Result<bool> {
        let k = self.key_len();
        let letters = scratch.letters.as_slice();
        let mut cursor = ContigCursor::new(reference);
        let mut complete = true;
        for offset in 0..self.stride() {
            let start = first + offset;
            let bucket = self.bucket(scratch.keys[start + k - 1]);
            let flanks = flanks(letters, start, k);
            let range = narrow(
                bucket.len(),
                |i| bucket.context(i),
                |i| bucket.prefetch_at(i),
                flanks,
                limit,
            );
            // The next postings on either side share the most bases of those
            // left out. They must differ within the window.
            let shared =
                |i: usize| ((bucket.context(i) ^ flanks.code).leading_zeros() / 2) as usize;
            let outside = [
                range.start.checked_sub(1),
                (range.end < bucket.len()).then_some(range.end),
            ];
            if range.len() > limit
                || (outside.into_iter().flatten()).any(|i| shared(i) >= FLANK - offset)
            {
                complete = false;
                continue;
            }
            *occurrences += bucket.len() as u64;
            #[cfg(feature = "diagnostics")]
            let (available, mut tally) = (range.len(), crate::diagnostics::WordTally::default());
            let lookup = Lookup {
                reference,
                space: self.space(),
                letters,
                start,
                k,
                flanks,
                min_flank: FLANK,
                bucket,
                examined: range.len(),
                range,
            };
            let mut result = Ok(());
            lookup.occurrences(|context, global| {
                let (left, right) = flanks.compare(context);
                if left + right < FLANK || result.is_err() {
                    #[cfg(feature = "diagnostics")]
                    tally.dropped(left + right, FLANK);
                    return;
                }
                let hit = WordHit {
                    global,
                    left: left as u8,
                    right: right as u8,
                };
                let confirmed = if lookup.space == SearchSpace::Dna && lookup.may_shorten(&hit) {
                    lookup.confirm(&mut cursor, hit)
                } else {
                    Ok(hit)
                };
                result = confirmed.and_then(|hit| {
                    if usize::from(hit.left + hit.right) < FLANK {
                        return Ok(());
                    }
                    consume(start, hit)
                });
            });
            result?;
            #[cfg(feature = "diagnostics")]
            tally.finish(false, bucket.len(), available, available);
        }
        Ok(complete)
    }
}

/// The packed flanks of the word at any start.
fn flanks(letters: &[u8], start: usize, k: usize) -> Flanks {
    let mut flanks = Flanks {
        code: 0,
        left: 0,
        right: 0,
    };
    let definite = |b: &&u8| **b != AMBIGUOUS;
    let before = letters[..start].iter().rev().take(FLANK);
    for &base in before.take_while(definite) {
        flanks.code |= u32::from(base) << (2 * flanks.left);
        flanks.left += 1;
    }
    let after = letters[start + k..].iter().take(FLANK);
    for &base in after.take_while(definite) {
        flanks.code |= u32::from(base) << (30 - 2 * flanks.right);
        flanks.right += 1;
    }
    flanks
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeSet;

    fn random(state: &mut u64, below: usize) -> usize {
        *state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (*state >> 33) as usize % below
    }

    // Copies with changes, next to contig ends and ambiguous bases, compared
    // to every position of the sequences themselves.
    #[test]
    fn a_complete_window_shows_every_occurrence() {
        let mut state = 21_u64;
        let query: Vec<_> = (0..50).map(|_| b"ACGTT"[random(&mut state, 5)]).collect();
        for filler in [0, 1_100_000] {
            let mut contigs: Vec<Vec<u8>> = (0..60)
                .map(|_| {
                    // Padding shares a code with T.
                    let end = |state: &mut u64| {
                        let n = random(state, 9);
                        (0..n)
                            .map(|_| b"TTTTACGN"[random(state, 8)])
                            .collect::<Vec<_>>()
                    };
                    let mut contig = end(&mut state);
                    let first = random(&mut state, 25);
                    let last = first + 20 + random(&mut state, 25);
                    contig.extend(&query[first..last.min(query.len())]);
                    for _ in 0..random(&mut state, 3) {
                        let i = random(&mut state, contig.len());
                        contig[i] = b"ACGTN"[random(&mut state, 5)];
                    }
                    contig.extend(end(&mut state));
                    contig
                })
                .collect();
            // A larger reference has longer words and samples fewer of them.
            contigs.push(
                (0..filler + 30)
                    .map(|_| b"ACGT"[random(&mut state, 4)])
                    .collect(),
            );
            let directory = tempfile::tempdir().unwrap();
            let (path, artifact) = (directory.path().join("r.fa"), directory.path().join("ref"));
            let mut fasta = Vec::new();
            for (i, contig) in contigs.iter().enumerate() {
                fasta.extend([format!(">r{i}\n").as_bytes(), contig, b"\n"].concat());
            }
            std::fs::write(&path, fasta).unwrap();
            crate::reference::prepare_reference(&path, &artifact).unwrap();
            let reference = CanonicalReference::open(&artifact).unwrap();
            for space in SearchSpace::ALL {
                let index = SearchIndex::open(&artifact, space, reference.reference_id()).unwrap();
                let (k, width) = (index.key_len(), index.window_len());
                assert_eq!(index.stride() > 1, filler > 0);
                let same = |a, b| space.digit(a).is_some_and(|x| space.digit(b) == Some(x));
                let matches = |q: usize, contig: &[u8], r: usize, n: usize| {
                    (0..n).all(|i| same(query[q + i], contig[r + i]))
                };
                let mut scratch = SearchScratch::default();
                let mut counts = Vec::new();
                index.survey(&query, &mut scratch, &mut counts);
                assert_eq!(counts.len(), query.len() + 1 - k);
                let mut outcomes = [0; 2];
                for (first, limit) in (0..=query.len() - width).flat_map(|q| [(q, 256), (q, 3)]) {
                    let mut found = BTreeSet::new();
                    let mut cursor = ContigCursor::new(&reference);
                    let consume = |start: usize, hit: WordHit| {
                        let (contig, position) = cursor.locate(hit.global, k)?;
                        let (left, right) = (usize::from(hit.left), usize::from(hit.right));
                        let r = position as usize - left;
                        let sequence = &contigs[contig as usize];
                        assert!(matches(start - left, sequence, r, left + k + right));
                        assert!(left + right >= FLANK);
                        if start - left <= first && first + width <= start + k + right {
                            found.insert((contig as usize, r + first - (start - left)));
                        }
                        Ok(())
                    };
                    let complete = index
                        .window(&reference, first, limit, &scratch, &mut 0, consume)
                        .unwrap();
                    outcomes[usize::from(complete)] += 1;
                    let expected: BTreeSet<_> = (contigs.iter().enumerate())
                        .flat_map(|(c, s)| {
                            (0..(s.len() + 1).saturating_sub(width)).map(move |r| (c, r))
                        })
                        .filter(|&(c, r)| matches(first, &contigs[c], r, width))
                        .collect();
                    assert!(found.is_subset(&expected));
                    if complete {
                        assert_eq!(found, expected, "{space:?}, {first}, limit {limit}");
                    } else {
                        assert!(limit == 3);
                    }
                }
                assert!(outcomes.iter().all(|&n| n > 10), "{space:?} {outcomes:?}");
            }
        }
    }

    #[test]
    fn ambiguous_bases_have_no_words() {
        let mut state = 4_u64;
        let bases: Vec<_> = (0..200).map(|_| b"ACGT"[random(&mut state, 4)]).collect();
        let directory = tempfile::tempdir().unwrap();
        let (path, artifact) = (directory.path().join("r.fa"), directory.path().join("ref"));
        std::fs::write(&path, [b">r\n", bases.as_slice(), b"\n"].concat()).unwrap();
        crate::reference::prepare_reference(&path, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let index =
            SearchIndex::open(&artifact, SearchSpace::Dna, reference.reference_id()).unwrap();
        let (mut scratch, mut counts) = (SearchScratch::default(), Vec::new());
        let mut query = bases[50..80].to_vec();
        query[12] = b'N';
        index.survey(&query, &mut scratch, &mut counts);
        for (start, count) in counts.iter().enumerate() {
            let covers = (start..start + index.key_len()).contains(&12);
            assert_eq!(count.is_none(), covers);
        }
        index.survey(&query[..index.key_len() - 1], &mut scratch, &mut counts);
        assert!(counts.is_empty());
    }
}
