//! Stream the best matching contexts for each oriented query word. The key
//! is exact or a one-substitution neighbour at a requested start. Packed
//! flanks are a filtering hint;
//! in particular DNA padding and T use the same two bits.
use super::format::{invalid, AMBIGUOUS};
use super::runtime::PostingList;
use super::{Result, SearchIndex, SearchSpace};
use crate::reference::{packed_base_at, CanonicalReference, ContigRecord, BASE_CODE_T};

/// Marks the end of a query word with an ambiguous base. No key is as large.
const NO_KEY: u32 = u32::MAX;
/// Index lookups miss the caches. Announce the directory entry of a key this
/// many steps before its use, and its postings once the entry is there.
const DIRECTORY_LEAD: usize = 16;
const POSTINGS_LEAD: usize = 6;

#[derive(Default)]
pub(crate) struct SearchScratch {
    letters: Vec<u8>,
    keys: Vec<u32>,
    hits: Vec<WordHit>,
}

#[derive(Clone, Copy)]
pub(crate) struct WordQuery<'a> {
    pub(crate) bases: &'a [u8],
    pub(crate) limit: usize,
    pub(crate) min_flank: usize,
    pub(crate) substitution_starts: Option<&'a [bool]>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct WordHit {
    /// Reference coordinate of the word itself before extension.
    pub(crate) global: u64,
    pub(crate) left: u8,
    pub(crate) right: u8,
}

/// Resolve reference coordinates, starting from the contig found last.
pub(crate) struct ContigCursor<'a> {
    contigs: &'a [ContigRecord],
    last: usize,
}

impl<'a> ContigCursor<'a> {
    pub(crate) fn new(reference: &'a CanonicalReference) -> Self {
        Self {
            contigs: reference.contigs(),
            last: 0,
        }
    }

    /// The contig of a word of `k` bases and its position there.
    pub(crate) fn locate(&mut self, global: u64, k: usize) -> Result<(u64, u64)> {
        let previous = &self.contigs[self.last];
        if !(previous.base_offset..previous.base_offset + previous.base_length).contains(&global) {
            self.last = self.contigs.partition_point(|c| c.base_offset <= global) - 1;
        }
        let contig = &self.contigs[self.last];
        let position = global - contig.base_offset;
        position
            .checked_add(k as u64)
            .filter(|&end| end <= contig.base_length)
            .ok_or_else(|| invalid("search word crosses its contig"))?;
        Ok((self.last as u64, position))
    }
}

pub(crate) struct WordMatches<'a> {
    pub(crate) start: usize,
    pub(crate) occurrences: usize,
    /// Occurrences left by the search on the right flank. The rest are
    /// located well enough to know that they extend worse.
    pub(crate) available: usize,
    pub(crate) examined: usize,
    /// The best hits, all with the same number of flanking bases.
    pub(crate) hits: &'a [WordHit],
}

impl WordMatches<'_> {
    /// Occurrences that nothing is known about.
    pub(crate) fn unexamined(&self) -> usize {
        self.available - self.examined
    }
}

/// The packed flanks of a query word and how many of their bases count.
#[derive(Clone, Copy)]
struct Flanks {
    code: u32,
    left: usize,
    right: usize,
}

impl Flanks {
    /// The flanks of the word of `k` bases at `start`.
    fn around(letters: &[u8], start: usize, k: usize) -> Self {
        // The base next to the word has the highest bits of the right flank
        // and the lowest bits of the left one.
        let usable = |&&base: &&u8| base != AMBIGUOUS;
        let (mut code, mut left, mut right) = (0, 0, 0);
        for &base in letters[start + k..].iter().take(8).take_while(usable) {
            code |= u32::from(base) << (30 - 2 * right);
            right += 1;
        }
        for &base in letters[..start].iter().rev().take(8).take_while(usable) {
            code |= u32::from(base) << (2 * left);
            left += 1;
        }
        Self { code, left, right }
    }

    /// Matching bases next to the word, at most eight on either side. The
    /// added bit marks the end of the usable flank.
    #[inline]
    fn compare(self, context: u32) -> (usize, usize) {
        let diff = self.code ^ context;
        let left = (diff | 1 << (2 * self.left)).trailing_zeros() / 2;
        let right = (diff | (1 << 31) >> (2 * self.right)).leading_zeros() / 2;
        (left as usize, right as usize)
    }
}

/// The first index of a range for which an ordered condition no longer holds.
/// Every probe of a long list misses the caches, so both that can follow are
/// announced.
fn partition(
    mut range: std::ops::Range<usize>,
    holds: impl Fn(usize) -> bool,
    prefetch: impl Fn(usize),
) -> usize {
    while !range.is_empty() {
        let middle = range.start + range.len() / 2;
        prefetch(range.start + (middle - range.start) / 2);
        prefetch((middle + 1 + (range.end - middle - 1) / 2).min(range.end - 1));
        if holds(middle) {
            range.start = middle + 1;
        } else {
            range.end = middle;
        }
    }
    range.start
}

/// The same for offsets below a limit, and cheap if the result is small.
fn gallop(limit: usize, holds: impl Fn(usize) -> bool, prefetch: impl Fn(usize)) -> usize {
    let (mut known, mut step) = (0, 1);
    while known + step <= limit && holds(known + step - 1) {
        known += step;
        step *= 2;
        prefetch((known + 3 * step - 1).min(limit - 1));
    }
    partition(known..limit.min(known + step - 1), holds, prefetch)
}

/// The occurrences of a repetitive word that share the fewest bases of the
/// right flank that leave at most `limit`, or else the most bases that any
/// occurrence shares. The right context occupies the high bits, so each
/// further base selects a range within the one before. All of them meet
/// where the query would be inserted.
fn narrow(
    len: usize,
    context: impl Fn(usize) -> u32,
    prefetch: impl Fn(usize),
    Flanks { code, right, .. }: Flanks,
    limit: usize,
) -> std::ops::Range<usize> {
    if len <= limit || right == 0 {
        return 0..len;
    }
    let target = code & (u32::MAX << (32 - 2 * right));
    let insertion = partition(0..len, |i| context(i) < target, &prefetch);
    // Shared bases of the closest occurrence outside of a range.
    let next = |range: &std::ops::Range<usize>| {
        let shared = |i: usize| ((context(i) ^ target).leading_zeros() / 2).min(right as u32);
        let before = range.start.checked_sub(1).map_or(0, shared);
        before.max(if range.end < len {
            shared(range.end)
        } else {
            0
        })
    };
    let mut range = insertion..insertion;
    loop {
        let width = next(&range);
        if width == 0 {
            // Without a shared base, all occurrences remain.
            return if range.is_empty() { 0..len } else { range };
        }
        let same = |i: usize| (context(i) ^ target) >> (32 - 2 * width) == 0;
        // Only the first range is needed in full if it exceeds the limit.
        let reach = if range.is_empty() { len } else { limit + 1 };
        let (start, end) = (range.start, range.end);
        let before = gallop(
            start.min(reach),
            |d| same(start - 1 - d),
            |d| prefetch(start - 1 - d),
        );
        let after = gallop(
            (len - end).min(reach),
            |d| same(end + d),
            |d| prefetch(end + d),
        );
        let wider = range.start - before..range.end + after;
        if wider.len() > limit {
            return if range.is_empty() { wider } else { range };
        }
        range = wider;
    }
}

/// One posting list next to its query word.
struct Lookup<'a> {
    reference: &'a CanonicalReference,
    space: SearchSpace,
    letters: &'a [u8],
    start: usize,
    k: usize,
    flanks: Flanks,
    min_flank: usize,
    bucket: PostingList<'a>,
    range: std::ops::Range<usize>,
    examined: usize,
}

impl Lookup<'_> {
    /// Visit the occurrences to examine, evenly spread if there are more.
    #[inline]
    fn occurrences(&self, mut visit: impl FnMut(u32, u64)) {
        let available = self.range.len();
        if self.examined == available {
            return self.bucket.scan(self.range.clone(), visit);
        }
        let index = |i| self.range.start + (2 * i + 1) * available / (2 * self.examined);
        for i in 0..self.examined {
            // The samples of a long list lie on different cache lines.
            self.bucket.prefetch_at(index(i + 16));
            let (context, global) = self.bucket.get(index(i));
            visit(context, global);
        }
    }

    /// The packed contexts alone bound the flanks from above. They are exact
    /// but for DNA, where padding and T use the same two bits. Rank by them
    /// first and look at the reference only for the hits that remain, and
    /// only where it is irregular.
    fn best_hits(&self, cursor: &mut ContigCursor<'_>, hits: &mut Vec<WordHit>) -> Result<()> {
        hits.clear();
        let mut best = self.min_flank;
        self.occurrences(|context, global| {
            let (left, right) = self.flanks.compare(context);
            let span = left + right;
            if span < best {
                return;
            }
            if span > best {
                best = span;
                hits.clear();
            }
            hits.push(WordHit {
                global,
                left: left as u8,
                right: right as u8,
            });
        });
        if self.space != SearchSpace::Dna || !hits.iter().any(|hit| self.may_shorten(hit)) {
            return Ok(());
        }
        let mut count = 0;
        for i in 0..hits.len() {
            let hit = hits[i];
            if !self.may_shorten(&hit) || self.confirm(cursor, hit)? == hit {
                hits[count] = hit;
                count += 1;
            }
        }
        hits.truncate(count);
        if count == 0 {
            // An occurrence with a lower bound can now be the best.
            self.confirmed_hits(
                cursor,
                hits,
                #[cfg(feature = "diagnostics")]
                &mut Default::default(),
            )?;
        }
        Ok(())
    }

    #[inline]
    fn may_shorten(&self, hit: &WordHit) -> bool {
        let end = hit.global + (self.k + usize::from(hit.right)) as u64;
        self.reference
            .may_be_irregular(hit.global.saturating_sub(u64::from(hit.left))..end)
    }

    /// Validate T matches of DNA against the real flanks, so that padding can
    /// neither hide nor displace a real hit at a contig boundary or ambiguity.
    fn confirm(&self, cursor: &mut ContigCursor<'_>, hit: WordHit) -> Result<WordHit> {
        let (contig, position) = cursor.locate(hit.global, self.k)?;
        let after = position + self.k as u64;
        let length = self.reference.contigs()[contig as usize].base_length;
        let left = usize::from(hit.left).min(position as usize);
        let right = usize::from(hit.right).min((length - after) as usize);
        let packed_bases = self.reference.packed_bases();
        let definite = |q: usize, r: u64| {
            self.letters[q] != 3 || packed_base_at(packed_bases, r) == BASE_CODE_T
        };
        let end = self.start + self.k;
        let left = (0..left)
            .take_while(|&j| definite(self.start - j - 1, hit.global - j as u64 - 1))
            .count();
        let right = (0..right)
            .take_while(|&j| definite(end + j, hit.global + (self.k + j) as u64))
            .count();
        Ok(WordHit {
            global: hit.global,
            left: left as u8,
            right: right as u8,
        })
    }

    /// The best hits, with every occurrence that could be one confirmed
    /// before the next is compared to it.
    fn confirmed_hits(
        &self,
        cursor: &mut ContigCursor<'_>,
        hits: &mut Vec<WordHit>,
        #[cfg(feature = "diagnostics")] tally: &mut crate::diagnostics::WordTally,
    ) -> Result<()> {
        hits.clear();
        let mut best = self.min_flank;
        let mut result = Ok(());
        self.occurrences(|context, global| {
            if result.is_err() {
                return;
            }
            let (left, right) = self.flanks.compare(context);
            if left + right < best {
                #[cfg(feature = "diagnostics")]
                tally.dropped(left + right, self.min_flank);
                return;
            }
            let mut hit = WordHit {
                global,
                left: left as u8,
                right: right as u8,
            };
            if self.space == SearchSpace::Dna {
                match self.confirm(cursor, hit) {
                    Ok(confirmed) => hit = confirmed,
                    Err(error) => {
                        result = Err(error);
                        return;
                    }
                }
            }
            let span = usize::from(hit.left) + usize::from(hit.right);
            if span < best {
                #[cfg(feature = "diagnostics")]
                tally.dropped(span, self.min_flank);
                return;
            }
            if span > best {
                best = span;
                #[cfg(feature = "diagnostics")]
                tally.displaced(hits.len());
                hits.clear();
            }
            hits.push(hit);
        });
        result
    }
}

impl SearchIndex {
    /// Every occurrence of the words at these starts that also matches the
    /// `flank` bases after the word, at most eight. Words with more than
    /// `limit` such occurrences and words with an ambiguity are left out.
    pub(crate) fn rare_words(
        &self,
        reference: &CanonicalReference,
        query: &[u8],
        starts: &[usize],
        flank: usize,
        limit: usize,
        mut consume: impl FnMut(usize, WordHit) -> Result<()>,
    ) -> Result<()> {
        let k = self.key_len();
        let space = self.space();
        let letters: Vec<_> = query
            .iter()
            .map(|&b| space.digit(b).unwrap_or(AMBIGUOUS))
            .collect();
        let mut words = Vec::with_capacity(starts.len());
        for &start in starts {
            let word = &letters[start..start + k + flank];
            if word.contains(&AMBIGUOUS) {
                continue;
            }
            let key = word[..k]
                .iter()
                .fold(0, |key, &digit| key * space.radix() + u32::from(digit));
            self.prefetch(key);
            words.push((start, key));
        }
        let mut cursor = ContigCursor::new(reference);
        let mut hits = Vec::new();
        for (i, &(start, key)) in words.iter().enumerate() {
            if let Some(&(_, later)) = words.get(i + POSTINGS_LEAD) {
                self.bucket(later).prefetch(limit);
            }
            let bucket = self.bucket(key);
            let flanks = Flanks::around(&letters, start, k);
            let differs = |i: usize| (bucket.context(i) ^ flanks.code) >> (32 - 2 * flank) != 0;
            let target = flanks.code & (u32::MAX << (32 - 2 * flank));
            let first = partition(
                0..bucket.len(),
                |i| bucket.context(i) < target,
                |i| bucket.prefetch_at(i),
            );
            // Padding after a DNA word looks like T, so only confirmed hits
            // count there.
            let padded = space == SearchSpace::Dna && letters[start + k..][..flank].contains(&3);
            let same = (first..bucket.len()).take_while(|&i| !differs(i));
            if !padded && same.clone().take(limit + 1).count() > limit {
                continue;
            }
            let lookup = Lookup {
                reference,
                space,
                letters: &letters,
                start,
                k,
                flanks,
                min_flank: flank,
                bucket,
                range: first..bucket.len(),
                examined: bucket.len() - first,
            };
            for i in same {
                let (context, global) = bucket.get(i);
                let (left, right) = flanks.compare(context);
                let mut hit = WordHit {
                    global,
                    left: left as u8,
                    right: right as u8,
                };
                if space == SearchSpace::Dna && lookup.may_shorten(&hit) {
                    hit = lookup.confirm(&mut cursor, hit)?;
                }
                if usize::from(hit.right) >= flank {
                    hits.push(hit);
                    if hits.len() > limit {
                        break;
                    }
                }
            }
            if hits.len() <= limit {
                for &hit in &hits {
                    consume(start, hit)?;
                }
            }
            hits.clear();
        }
        Ok(())
    }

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
        let hits = &mut scratch.hits;
        if hits.capacity() < limit {
            hits.reserve(limit - hits.len());
        }
        let mut cursor = ContigCursor::new(reference);
        // The key of the word that ends at each base.
        let (mut key, mut run) = (0_u32, 0);
        scratch.keys.clear();
        scratch.keys.extend(letters.iter().map(|&base| {
            if base == AMBIGUOUS {
                (key, run) = (0, 0);
                return NO_KEY;
            }
            key = (key * radix + u32::from(base)) % modulus;
            run += 1;
            if run < k {
                NO_KEY
            } else {
                key
            }
        }));
        let keys = scratch.keys.as_slice();
        let announce = |keys: &[u32], i: usize| {
            if let Some(&key) = keys.get(i + DIRECTORY_LEAD).filter(|&&key| key != NO_KEY) {
                self.prefetch(key);
            }
            if let Some(&key) = keys.get(i + POSTINGS_LEAD).filter(|&&key| key != NO_KEY) {
                self.bucket(key).prefetch(limit);
            }
        };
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
        for (x, &key) in keys.iter().enumerate() {
            let (context, gaps) = push_context(letters.get(x + 8).copied().unwrap_or(AMBIGUOUS));
            if substitution_starts.is_none() {
                announce(keys, x);
            }
            if key == NO_KEY {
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
            let flanks = Flanks {
                code: (context as u32) << 16 | ((context >> (2 * left_shift)) as u32 & 0xffff),
                left: (gaps >> left_shift).trailing_zeros().min(8) as usize,
                right: (gaps as u8).leading_zeros() as usize,
            };

            let mut visit = |bucket: PostingList<'_>| -> Result<()> {
                let range = narrow(
                    bucket.len(),
                    |i| bucket.context(i),
                    |i| bucket.prefetch_at(i),
                    flanks,
                    limit,
                );
                let available = range.len();
                let examined = available.min(limit);
                let lookup = Lookup {
                    reference,
                    space,
                    letters,
                    start,
                    k,
                    flanks,
                    min_flank,
                    bucket,
                    range,
                    examined,
                };
                lookup.best_hits(&mut cursor, hits)?;
                #[cfg(any(test, feature = "diagnostics"))]
                {
                    // The shortcuts change no hit. What became of the other
                    // occurrences depends on the order of their confirmation.
                    let mut confirmed = Vec::new();
                    #[cfg(feature = "diagnostics")]
                    let mut tally = Default::default();
                    lookup.confirmed_hits(
                        &mut cursor,
                        &mut confirmed,
                        #[cfg(feature = "diagnostics")]
                        &mut tally,
                    )?;
                    assert_eq!(*hits, confirmed);
                    #[cfg(feature = "diagnostics")]
                    tally.finish(
                        substitution_starts.is_some(),
                        bucket.len(),
                        available,
                        examined,
                    );
                }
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
                let mut neighbours = [NO_KEY; 48];
                let mut count = 0;
                let mut weight = 1;
                for &digit in letters[start..=x].iter().rev() {
                    let digit = u32::from(digit);
                    let cleared = key - digit * weight;
                    for replacement in (0..radix).filter(|&r| r != digit) {
                        neighbours[count] = cleared + replacement * weight;
                        count += 1;
                    }
                    weight *= radix;
                }
                let neighbours = &neighbours[..count];
                for &key in &neighbours[..count.min(DIRECTORY_LEAD)] {
                    self.prefetch(key);
                }
                for (i, &key) in neighbours.iter().enumerate() {
                    announce(neighbours, i);
                    let bucket = self.bucket(key);
                    if bucket.len() != 0 {
                        visit(bucket)?;
                    }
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
                            let mut cursor = ContigCursor::new(&reference);
                            assert_eq!(word.examined, word.occurrences);
                            assert_eq!(word.unexamined(), 0);
                            let mut positions: Vec<_> = word
                                .hits
                                .iter()
                                .map(|h| {
                                    let (contig, position) = cursor.locate(h.global, k).unwrap();
                                    let flanks = (usize::from(h.left), usize::from(h.right));
                                    (contig, position, flanks.0, flanks.1)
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

    /// One pair of binary searches per base of the right flank.
    fn narrow_by_base(
        contexts: &[u32],
        code: u32,
        right: usize,
        limit: usize,
    ) -> std::ops::Range<usize> {
        let (mut first, mut end) = (0, contexts.len());
        for width in 1..=right {
            if end - first <= limit {
                break;
            }
            let mask = u32::MAX << (32 - 2 * width);
            let range = &contexts[first..end];
            let start = first + range.partition_point(|c| c & mask < code & mask);
            let stop = first + range.partition_point(|c| c & mask <= code & mask);
            if start == stop {
                break;
            }
            (first, end) = (start, stop);
        }
        first..end
    }

    #[test]
    fn one_search_narrows_a_bucket_like_one_per_base() {
        let mut state = 5_u64;
        let mut random = |bits: u32| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 32) as u32 >> (32 - bits)
        };
        for round in 0..400 {
            let len = [0, 1, 7, 60, 700][round % 5];
            // Few different contexts, many, or the same bases near the word.
            let mut contexts: Vec<u32> = (0..len)
                .map(|_| match round % 4 {
                    0 => random(3) << 29 | random(2),
                    1 => random(32),
                    2 => 0x1b1b_0000 ^ (random(6) << random(5)),
                    _ => 0x1b1b_0000,
                })
                .collect();
            contexts.sort_unstable();
            let mut codes = vec![0, u32::MAX, 0x1b1b_0000, random(32), random(3) << 29];
            codes.extend(contexts.iter().step_by(len / 6 + 1).map(|c| c ^ random(4)));
            for code in codes {
                for right in 0..=8 {
                    for limit in [1, 2, 4, 32, 256, 1024] {
                        let flanks = Flanks {
                            code,
                            left: 8,
                            right,
                        };
                        let found =
                            narrow(len, |i| contexts[i], |i| assert!(i < len), flanks, limit);
                        let expected = narrow_by_base(&contexts, code, right, limit);
                        assert_eq!(found, expected, "{len} {code:x} {right} {limit}");
                    }
                }
            }
        }
    }

    #[test]
    fn flanks_count_matching_bases_within_their_ends() {
        let mut state = 9_u64;
        for _ in 0..2000 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            let (code, change) = ((state >> 32) as u32, 1 << (state >> 27 & 31));
            for context in [code, code ^ change, !code] {
                let same = |shift: usize| (code ^ context) >> shift & 3 == 0;
                for (left, right) in (0..=8).flat_map(|l| [(l, 8), (8, l), (l, l)]) {
                    let expected = (
                        (0..left).take_while(|j| same(2 * j)).count(),
                        (0..right).take_while(|j| same(30 - 2 * j)).count(),
                    );
                    assert_eq!(Flanks { code, left, right }.compare(context), expected);
                }
            }
        }
    }

    /// Every occurrence by position, compared base by base.
    #[test]
    fn rare_words_are_complete_up_to_their_limit() {
        let mut state = 11_u64;
        let mut random = |n: usize| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 33) as usize % n
        };
        // Few letters give repeated words, also next to T and ambiguous bases.
        let contigs: Vec<Vec<u8>> = (0..30)
            .map(|_| {
                (0..60 + random(60))
                    .map(|_| b"TTTTTTTTACGN"[random(12)])
                    .collect()
            })
            .collect();
        let query = [&contigs[0][..], &contigs[1][..40], b"TNTT", &contigs[2]].concat();
        for space in SearchSpace::ALL {
            let fixture = fixture(&contigs, space);
            let (k, stride) = (fixture.index.key_len(), fixture.index.stride());
            let flank = 2;
            let starts: Vec<_> = (0..=query.len() - k - flank).step_by(3).collect();
            let digits =
                |bases: &[u8]| -> Vec<_> { bases.iter().map(|&b| space.digit(b)).collect() };
            let wanted = digits(&query);
            let same = |a: Option<u8>, b: Option<u8>| a.is_some() && a == b;
            let mut expected = Vec::new();
            for &start in &starts {
                let mut hits = Vec::new();
                for (c, contig) in contigs.iter().enumerate() {
                    let bases = digits(contig);
                    for r in (0..(bases.len() + 1).saturating_sub(k + flank)).step_by(stride) {
                        if !(0..k + flank).all(|i| same(wanted[start + i], bases[r + i])) {
                            continue;
                        }
                        let left = (1..=8.min(start).min(r))
                            .take_while(|&i| same(wanted[start - i], bases[r - i]))
                            .count();
                        let (q, r_end) = (start + k, r + k);
                        let right = (0..8.min(query.len() - q).min(bases.len() - r_end))
                            .take_while(|&i| same(wanted[q + i], bases[r_end + i]))
                            .count();
                        hits.push((start, c as u64, r as u64, left as u8, right as u8));
                    }
                }
                hits.sort_unstable();
                expected.push(hits);
            }
            let most = expected.iter().map(Vec::len).max().unwrap();
            assert!(most > 1);
            for limit in [1, most - 1, usize::MAX - 1] {
                let mut found = Vec::new();
                let mut cursor = ContigCursor::new(&fixture.reference);
                fixture
                    .index
                    .rare_words(
                        &fixture.reference,
                        &query,
                        &starts,
                        flank,
                        limit,
                        |start, hit| {
                            let (contig, position) = cursor.locate(hit.global, k)?;
                            found.push((start, contig, position, hit.left, hit.right));
                            Ok(())
                        },
                    )
                    .unwrap();
                found.sort_unstable();
                let complete = expected.iter().filter(|hits| hits.len() <= limit);
                assert_eq!(found, complete.flatten().copied().collect::<Vec<_>>());
            }
        }
    }

    #[test]
    fn padding_does_not_crowd_out_a_rare_word() {
        let word = b"ACGGATCA";
        let limit = 64;
        for (flank, others) in [(&b"TTTTTT"[..], 0), (b"TTTTTT", limit), (b"TTTTTC", 0)] {
            let genuine = [&word[..], flank].concat();
            // The word also ends more contigs than the limit, before padding.
            let mut contigs = vec![word.to_vec(); limit + 1];
            contigs.extend(vec![genuine.clone(); 1 + others]);
            let fixture = dna(&contigs);
            assert_eq!(fixture.index.key_len(), word.len());
            let mut found = Vec::new();
            let mut cursor = ContigCursor::new(&fixture.reference);
            fixture
                .index
                .rare_words(
                    &fixture.reference,
                    &genuine,
                    &[0],
                    flank.len(),
                    limit,
                    |_, hit| {
                        found.push((cursor.locate(hit.global, word.len())?, hit.right));
                        Ok(())
                    },
                )
                .unwrap();
            // With this many genuine occurrences it is not rare any more.
            let expected = if others < limit {
                vec![((limit as u64 + 1, 0), 6)]
            } else {
                vec![]
            };
            assert_eq!(found, expected);
        }
    }

    struct Fixture {
        _directory: tempfile::TempDir,
        reference: CanonicalReference,
        index: SearchIndex,
    }

    fn dna(contigs: &[Vec<u8>]) -> Fixture {
        fixture(contigs, SearchSpace::Dna)
    }

    fn fixture(contigs: &[Vec<u8>], space: SearchSpace) -> Fixture {
        let directory = tempfile::tempdir().unwrap();
        let (path, artifact) = (directory.path().join("r.fa"), directory.path().join("ref"));
        let mut fasta = Vec::new();
        for (i, contig) in contigs.iter().enumerate() {
            fasta.extend([format!(">r{i}\n").as_bytes(), contig, b"\n"].concat());
        }
        std::fs::write(&path, fasta).unwrap();
        crate::reference::prepare_reference(&path, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let index = SearchIndex::open(&artifact, space, reference.reference_id()).unwrap();
        Fixture {
            _directory: directory,
            reference,
            index,
        }
    }

    #[cfg(feature = "diagnostics")]
    thread_local! {
        static FIRST_WORD: std::cell::Cell<Option<crate::diagnostics::SearchCounts>> =
            const { std::cell::Cell::new(None) };
    }

    /// Contig, position and flanks of the hits of the first query word.
    fn first_word(fixture: &Fixture, query: &[u8]) -> Vec<(u64, u64, u8, u8)> {
        #[cfg(feature = "diagnostics")]
        crate::diagnostics::begin_test();
        let mut found = Vec::new();
        let mut cursor = ContigCursor::new(&fixture.reference);
        let k = fixture.index.key_len();
        let query = WordQuery {
            bases: query,
            limit: 1024,
            min_flank: 3,
            substitution_starts: None,
        };
        fixture
            .index
            .matching_words(
                &fixture.reference,
                query,
                &mut SearchScratch::default(),
                |word| {
                    if word.start == 0 {
                        #[cfg(feature = "diagnostics")]
                        FIRST_WORD.set(Some(crate::diagnostics::search_counts()));
                        for hit in word.hits {
                            let (contig, position) = cursor.locate(hit.global, k)?;
                            found.push((contig, position, hit.left, hit.right));
                        }
                    }
                    Ok(())
                },
            )
            .unwrap();
        found
    }

    #[test]
    fn a_hit_that_padding_overrates_gives_way_to_a_real_one() {
        let word = b"ACGTTGCA".as_slice();
        // In the index, eight T follow the word at the end of a contig and
        // before ambiguous bases.
        let ending = word.to_vec();
        let ambiguous = [word, b"TNNNNNNNG"].concat();
        let partial = [word, b"TTTTTGGG"].concat();
        let whole = [word, b"TTTTTTTT"].concat();
        let query = [word, b"TTTTTTTT"].concat();

        // Both kinds of overrated hits displaced the partial match.
        let fixture = dna(&[ending.clone(), ambiguous.clone(), partial.clone()]);
        assert_eq!(first_word(&fixture, &query), [(2, 0, 0, 5)]);
        // A real hit beside them stays, and nothing else.
        let fixture = dna(&[ending.clone(), ambiguous.clone(), partial, whole]);
        assert_eq!(first_word(&fixture, &query), [(3, 0, 0, 8)]);
        // Without any other occurrence, none reaches the minimum.
        let fixture = dna(&[ending, ambiguous]);
        assert_eq!(first_word(&fixture, &query), []);
    }

    #[cfg(feature = "diagnostics")]
    #[test]
    fn the_tally_follows_the_order_of_confirmation() {
        let word = b"ACGTTGCA".as_slice();
        let at = |flank: &[u8]| [word, flank].concat();
        // The bucket is in the order of the packed flank: A, G, then T.
        let fixture = dna(&[
            at(b"ACCCCCCC"),
            at(b"TTTGGGGG"),
            at(b"TTTTTGGG"),
            at(b""),
            at(b"TNNNNNNN"),
        ]);
        assert_eq!(first_word(&fixture, &at(b"TTTTTTTT")), [(2, 0, 0, 5)]);
        let counts = FIRST_WORD.take().unwrap();
        // No match, displaced, and two overrated hits below the minimum.
        assert_eq!((counts.dropped, counts.below_minimum), (4, 3));
    }

    // Copies next to contig ends and ambiguities among many regular ones. The
    // scan itself asserts that its shortcuts change no hit.
    #[test]
    fn repeats_with_irregular_copies_keep_the_same_hits() {
        let mut state = 3_u64;
        let mut random = |below: usize| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 33) as usize % below
        };
        let word = b"TTGCATTT";
        let contigs: Vec<Vec<u8>> = (0..60)
            .map(|_| {
                let mut contig = Vec::new();
                for _ in 0..1 + random(12) {
                    contig.extend((0..random(9)).map(|_| b"TTTTTTTTACGN"[random(12)]));
                    contig.extend(word);
                }
                contig.extend((0..random(9)).map(|_| b"TTTTTTTTACGN"[random(12)]));
                contig
            })
            .collect();
        let fixture = dna(&contigs);
        let query = [b"TTTTTTTT", word.as_slice(), b"TTTTTTTT", word, b"TNTTAT"].concat();
        let starts = vec![true; query.len()];
        for limit in [4, 32, 1024] {
            for substitution_starts in [None, Some(starts.as_slice())] {
                let mut words = 0;
                fixture
                    .index
                    .matching_words(
                        &fixture.reference,
                        WordQuery {
                            bases: &query,
                            limit,
                            min_flank: 3,
                            substitution_starts,
                        },
                        &mut SearchScratch::default(),
                        |_| {
                            words += 1;
                            Ok(())
                        },
                    )
                    .unwrap();
                assert!(words > 10);
            }
        }
    }
}
