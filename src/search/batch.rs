//! Stream the best matching contexts for each oriented query word. Packed
//! flanks are a filtering hint; in particular DNA padding and T use the same
//! two bits.
use super::format::{invalid, AMBIGUOUS};
use super::runtime::PostingList;
use super::{Result, SearchIndex, SearchSpace};
use crate::reference::{base_code, packed_base_at, CanonicalReference, ContigRecord};

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
mod simd;

/// Marks the end of a query word with an ambiguous base. No key is as large.
const NO_KEY: u32 = u32::MAX;
/// Index lookups miss the caches. Announce the directory entry of a key this
/// many steps before its use, and its postings once the entry is there.
const DIRECTORY_LEAD: usize = 16;
const POSTINGS_LEAD: usize = 6;
/// With two disjoint complete windows, a single substitution still leaves
/// an exact window whose postings are examined.
const COMPLETE_WINDOWS: usize = 2;

#[derive(Default)]
pub(crate) struct SearchScratch {
    letters: Vec<u8>,
    keys: Vec<u32>,
    hits: Vec<WordHit>,
}

#[derive(Clone, Copy)]
pub(crate) struct WordQuery<'a> {
    bases: &'a [u8],
    limit: usize,
    sample: usize,
    step: usize,
    min_flank_score: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct WordHit {
    /// Reference coordinate of the word itself before extension.
    pub(crate) global: u64,
    pub(crate) left: u8,
    pub(crate) right: u8,
    pub(crate) score: u8,
    left_errors: u8,
    right_errors: u8,
}

impl WordHit {
    #[inline]
    fn scored(global: u64, left_errors: u8, right_errors: u8) -> Self {
        let left = LEFT_SCORES[usize::from(left_errors)];
        let right = RIGHT_SCORES[usize::from(right_errors)];
        Self {
            global,
            left: left.length,
            right: right.length,
            score: left.value + right.value,
            left_errors,
            right_errors,
        }
    }

    /// Mismatches inside the winning flank prefixes, anchored at the end
    /// of the hit: bit zero corresponds to its last base.
    pub(crate) fn mismatch_mask(self, k: usize) -> u32 {
        if self.score == self.left + self.right {
            return 0;
        }
        let left = u32::from(self.left_errors) & ((1 << self.left) - 1);
        let right = u32::from(self.right_errors) >> (8 - self.right);
        left << (k + usize::from(self.right)) | right
    }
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
    #[cfg(test)]
    pub(crate) occurrences: usize,
    /// Occurrences left by the exact right-flank filter, before scoring.
    pub(crate) available: usize,
    pub(crate) examined: usize,
    /// Best ties for adaptive short words and DNA. Converted 16-mers
    /// retain exact 20-base rescues after the strong 26-base hits.
    pub(crate) hits: &'a [WordHit],
}

impl WordMatches<'_> {
    /// Occurrences that nothing is known about.
    pub(crate) fn unexamined(&self) -> usize {
        self.available - self.examined
    }
}

#[derive(Clone, Copy)]
struct FlankScore {
    value: u8,
    length: u8,
}

const fn flank_scores(right: bool) -> [FlankScore; 256] {
    let zero = FlankScore {
        value: 0,
        length: 0,
    };
    let mut scores = [zero; 256];
    let mut mask = 0;
    while mask < scores.len() {
        let mut best = zero;
        let mut sum = 0;
        let mut offset = 0;
        while offset < 8 {
            let bit = if right { 7 - offset } else { offset };
            sum += if mask & (1 << bit) == 0 { 1 } else { -2 };
            if sum > best.value as i8 {
                best = FlankScore {
                    value: sum as u8,
                    length: offset + 1,
                };
            }
            offset += 1;
        }
        scores[mask] = best;
        mask += 1;
    }
    scores
}

const LEFT_SCORES: [FlankScore; 256] = flank_scores(false);
const RIGHT_SCORES: [FlankScore; 256] = flank_scores(true);

/// Two-bit query bases and one bit per ambiguous or missing base.
#[derive(Clone, Copy)]
struct Flanks {
    code: u32,
    left_unknown: u8,
    right_unknown: u8,
}

impl Flanks {
    #[inline]
    fn differences(self, context: u32) -> (u8, u8) {
        // Collapse each two-bit difference to one bit, preserving order.
        let diff = self.code ^ context;
        let diff = (diff | (diff >> 1)) & 0x5555_5555;
        let diff = (diff | (diff >> 1)) & 0x3333_3333;
        let diff = (diff | (diff >> 2)) & 0x0f0f_0f0f;
        let diff = (diff | (diff >> 4)) & 0x00ff_00ff;
        (
            diff as u8 | self.left_unknown,
            (diff >> 16) as u8 | self.right_unknown,
        )
    }

    #[inline]
    fn score(self, context: u32, global: u64) -> WordHit {
        let (left, right) = self.differences(context);
        WordHit::scored(global, left, right)
    }

    fn from_window(context: u64, gaps: u32, k: usize, flank_len: usize) -> Self {
        let left_shift = k + 8;
        let mut left_unknown = (gaps >> left_shift) as u8;
        let mut right_unknown = gaps as u8;
        if flank_len < 8 {
            // Converted reference prefixes stop at the first ambiguity.
            // Stop the query there too, even for adaptive shorter keys.
            left_unknown = u8::MAX << left_unknown.trailing_zeros().min(flank_len as u32);
            right_unknown = u8::MAX >> right_unknown.leading_zeros().min(flank_len as u32);
        }
        Self {
            code: (context as u32) << 16 | ((context >> (2 * left_shift)) as u32 & 0xffff),
            left_unknown,
            right_unknown,
        }
    }

    /// A right prefix is mandatory only where the left side cannot
    /// supply four matches. With three available on the left, a 26-base
    /// hit can already tolerate a substitution at the first right base.
    fn rescue_prefix(mut self) -> Self {
        let left = self.left_unknown.trailing_zeros();
        let required = if left < 3 { 4 - left } else { 0 };
        self.right_unknown |= u8::MAX >> required;
        self
    }

    /// Compare every split of ten flanking bases. Missing bases and N
    /// stop a flank even when the substitution allowance is unused.
    fn converted_hit(self, context: u32, global: u64) -> Option<WordHit> {
        let (left_errors, right_errors) = self.differences(context);
        let left = left_errors.trailing_zeros() as u8;
        let right = right_errors.leading_zeros() as u8;
        let hit = |left, right, errors: u8| WordHit {
            global,
            left,
            right,
            score: left + right - 3 * errors,
            left_errors,
            right_errors,
        };
        if left + right >= 10 {
            return Some(hit(left, 10 - left, 0));
        }
        // A reference digit of 3 denotes padding or an ambiguous base.
        let missing = context & (context >> 1) & 0x5555_5555;
        let valid_left = self
            .left_unknown
            .trailing_zeros()
            .min(missing.trailing_zeros() / 2) as u8;
        let valid_right = self
            .right_unknown
            .leading_zeros()
            .min(missing.leading_zeros() / 2) as u8;
        // Spend the one error on either side, taking as many exact
        // bases as possible on the opposite side.
        let extended_left = (left_errors & left_errors.wrapping_sub(1)).trailing_zeros() as u8;
        if extended_left.min(valid_left) + right >= 10 {
            return Some(hit(10 - right, right, 1));
        }
        let reversed = right_errors.reverse_bits();
        let extended_right = (reversed & reversed.wrapping_sub(1)).trailing_zeros() as u8;
        if extended_right.min(valid_right) + left >= 10 {
            return Some(hit(left, 10 - left, 1));
        }
        (left + right >= 4).then(|| hit(left, right, 0))
    }
}

/// Find the shortest nonempty right prefix that fits the limit, or the
/// longest nonempty one if even that is too frequent. Search the sorted
/// contexts at intervals of `limit` postings. Two of these samples
/// sharing a prefix imply at least `limit + 1` consecutive matches.
fn narrow(
    len: usize,
    context: impl Fn(usize) -> u32,
    prefetch: impl Fn(usize),
    flanks: Flanks,
    limit: usize,
) -> std::ops::Range<usize> {
    let right = flanks.right_unknown.leading_zeros();
    if len <= limit || right == 0 {
        return 0..len;
    }
    let target = flanks.code & (u32::MAX << (32 - 2 * right));
    let step = limit.max(1);
    // One-based sample positions let zero stand for the missing left neighbour.
    let (mut lo, mut hi) = (0, len / step);
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if context((mid + 1) * step - 1) < target {
            lo = mid + 1;
        } else {
            hi = mid;
        }
        if lo < hi {
            prefetch((lo + (hi - lo) / 2 + 1) * step - 1);
        }
    }
    let shared = |p: usize| {
        if p == 0 || p > len {
            0
        } else {
            ((context(p - 1) ^ target).leading_zeros() / 2).min(right)
        }
    };
    // All prefixes longer than the second-best sample's match are confined
    // to the two gaps around the best sample, or just one gap on a tie.
    let p = lo * step;
    let (a, b) = (shared(p), shared(p + step));
    let (mut range, mut common) = match a.cmp(&b) {
        std::cmp::Ordering::Greater => (p - step..(p + step - 1).min(len), b.max(shared(p - step))),
        std::cmp::Ordering::Less => (p..(p + 2 * step - 1).min(len), a.max(shared(p + 2 * step))),
        std::cmp::Ordering::Equal => (p..(p + step - 1).min(len), a),
    };
    // Advance both binary searches together so their loads can overlap.
    let edges = |range: std::ops::Range<usize>, width: u32| {
        let mask = u32::MAX << (32 - 2 * width);
        let (mut a, mut b, mut n) = (range.start, range.start, range.len());
        if n == 0 {
            return range;
        }
        while n > 1 {
            let half = n / 2;
            if context(a + half) < target & mask {
                a += half;
            }
            if context(b + half) <= target | !mask {
                b += half;
            }
            n -= half;
        }
        a + usize::from(context(a) < target & mask)..b + usize::from(context(b) <= target | !mask)
    };
    while common < right {
        range = edges(range, common + 1);
        if range.is_empty() {
            break;
        }
        if range.len() <= limit {
            return range;
        }
        common += 1;
    }
    if common == 0 {
        0..len
    } else {
        edges(0..len, common)
    }
}

impl PostingList<'_> {
    /// Narrow a complete phase without sampling. If even the closest nonempty
    /// prefix is too frequent, the full prefix can still prove an empty range.
    pub(crate) fn right_prefix(
        self,
        code: u32,
        right: usize,
        limit: usize,
    ) -> std::ops::Range<usize> {
        let flanks = Flanks {
            code,
            left_unknown: u8::MAX,
            right_unknown: u8::MAX.checked_shr(right as u32).unwrap_or(0),
        };
        let range = narrow(
            self.len(),
            |i| self.context(i),
            |i| self.prefetch_at(i),
            flanks,
            limit,
        );
        if range.len() > limit
            && right > 0
            && (self.context(range.start) ^ code).leading_zeros() < 2 * right as u32
        {
            return 0..0;
        }
        range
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
    min_flank_score: usize,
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

    /// Packed DNA contexts can mistake padding or an ambiguous base for T.
    /// Check the packed winners first, and rank again only if none survives.
    fn best_hits(&self, cursor: &mut ContigCursor<'_>, hits: &mut Vec<WordHit>) -> Result<()> {
        self.rank::<false>(
            cursor,
            hits,
            #[cfg(feature = "diagnostics")]
            &mut Default::default(),
        )?;
        if self.space != SearchSpace::Dna || hits.is_empty() {
            return Ok(());
        }
        let mut count = 0;
        for i in 0..hits.len() {
            let hit = hits[i];
            let end = hit.global + (self.k + usize::from(hit.right)) as u64;
            let start = hit.global.saturating_sub(u64::from(hit.left));
            let confirmed = if self.reference.may_be_irregular(start..end) {
                self.confirm(cursor, hit)?
            } else {
                hit
            };
            if confirmed.score == hit.score {
                hits[count] = confirmed;
                count += 1;
            }
        }
        hits.truncate(count);
        if count == 0 {
            self.rank::<true>(
                cursor,
                hits,
                #[cfg(feature = "diagnostics")]
                &mut Default::default(),
            )?;
        }
        Ok(())
    }

    /// Recompute a DNA flank inside its contig. Fixing a false T match
    /// reduces every prefix that contains it by three, so no prefix beyond
    /// the first packed maximum can beat that maximum after correction.
    fn confirm(&self, cursor: &mut ContigCursor<'_>, hit: WordHit) -> Result<WordHit> {
        let (contig, position) = cursor.locate(hit.global, self.k)?;
        let after = position + self.k as u64;
        let length = self.reference.contigs()[contig as usize].base_length;
        let packed_bases = self.reference.packed_bases();
        let definite_codes = b"ACGT".map(|base| base_code(base).unwrap());
        let same = |q: usize, r: u64| {
            definite_codes
                .get(usize::from(self.letters[q]))
                .is_some_and(|&code| packed_base_at(packed_bases, r) == code)
        };
        let mut left = u8::MAX;
        for i in 0..u64::from(hit.left).min(position) {
            if same(self.start - i as usize - 1, hit.global - i - 1) {
                left &= !(1 << i);
            }
        }
        let mut right = u8::MAX;
        for i in 0..u64::from(hit.right).min(length - after) {
            if same(
                self.start + self.k + i as usize,
                hit.global + self.k as u64 + i,
            ) {
                right &= !(0x80 >> i);
            }
        }
        Ok(WordHit::scored(hit.global, left, right))
    }

    fn rank<const CONFIRM: bool>(
        &self,
        cursor: &mut ContigCursor<'_>,
        hits: &mut Vec<WordHit>,
        #[cfg(feature = "diagnostics")] tally: &mut crate::diagnostics::WordTally,
    ) -> Result<()> {
        hits.clear();
        if self.k == 16 && self.space != SearchSpace::Dna {
            self.occurrences(|context, global| {
                if let Some(hit) = self.flanks.converted_hit(context, global) {
                    hits.push(hit);
                } else {
                    #[cfg(feature = "diagnostics")]
                    tally.dropped(0, 4);
                }
            });
            // The caller may thin this list. Prefer full-length hits,
            // then fewer substitutions. Sort in place in the scratch buffer.
            hits.sort_unstable_by_key(|h| std::cmp::Reverse((h.left + h.right, h.score)));
            return Ok(());
        }
        // Sampling and the confirmed rerank must still visit individual postings.
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        if !CONFIRM
            && self.examined >= 16
            && self.examined == self.range.len()
            && let Some(records) = self.bucket.compact()
            && simd::rank(
                &records[self.range.clone()],
                self.flanks,
                self.min_flank_score,
                hits,
            )
        {
            return Ok(());
        }
        let mut best = self.min_flank_score;
        let mut result = Ok(());
        self.occurrences(|context, global| {
            if result.is_err() {
                return;
            }
            let mut hit = self.flanks.score(context, global);
            if CONFIRM && self.space == SearchSpace::Dna && usize::from(hit.score) >= best {
                match self.confirm(cursor, hit) {
                    Ok(confirmed) => hit = confirmed,
                    Err(error) => {
                        result = Err(error);
                        return;
                    }
                }
            }
            let score = usize::from(hit.score);
            if score < best {
                #[cfg(feature = "diagnostics")]
                tally.dropped(score, self.min_flank_score);
                return;
            }
            if score > best {
                best = score;
                #[cfg(feature = "diagnostics")]
                tally.displaced(hits.len());
                hits.clear();
            }
            hits.push(hit);
        });
        result
    }
}

/// When the query step and reference stride are coprime, a stretch of
/// this length contains a queried start in every reference phase.
fn seed_window(k: usize, stride: usize, step: usize) -> usize {
    k + step * stride - 1
}

impl<'a> WordQuery<'a> {
    pub(crate) fn with_sample(mut self, sample: usize) -> Self {
        self.sample = sample.min(self.limit);
        self
    }

    fn new(bases: &'a [u8], limit: usize, k: usize, stride: usize, paired: bool) -> Self {
        // Paired probes retain all tied hits for the join. Long mates can
        // cover two disjoint windows at step four on every sparse index
        // because its stride is odd. Independent probes thin ties, so
        // keep their closer spacing for split alignments.
        let step = if paired && stride > 1 && bases.len() >= 100 {
            4
        } else if bases.len() < 2 * seed_window(k, stride, 2) {
            1
        } else {
            2
        };
        // Discard weak flank matches before expanding ties into chains.
        // Shorter seed windows need less evidence on either side.
        let min_flank_score = if k == 16 {
            4
        } else {
            (step * stride - 1).min(6)
        };
        Self {
            bases,
            limit,
            sample: limit,
            step,
            min_flank_score,
        }
    }
}

impl SearchIndex {
    pub(crate) fn word_query<'a>(
        &self,
        bases: &'a [u8],
        limit: usize,
        paired: bool,
    ) -> WordQuery<'a> {
        WordQuery::new(bases, limit, self.key_len(), self.stride(), paired)
    }

    /// Disjoint windows covered by uncapped words allow the caller to
    /// skip common ones. Counts refer to examined postings, not retained hits.
    fn has_complete_windows(
        &self,
        keys: &[u32],
        step: usize,
        query_len: usize,
        limit: usize,
    ) -> bool {
        let width = seed_window(self.key_len(), self.stride(), step);
        // The lookahead below starts at DIRECTORY_LEAD, so warm up the
        // directory once for the earlier slots in the sampled query.
        for &key in keys
            .iter()
            .take(DIRECTORY_LEAD)
            .filter(|&&key| key != NO_KEY)
        {
            self.prefetch(key);
        }
        let (mut run, mut windows, mut free) = (0, 0, 0);
        for (i, &key) in keys.iter().enumerate() {
            if let Some(&key) = keys.get(i + DIRECTORY_LEAD).filter(|&&key| key != NO_KEY) {
                self.prefetch(key);
            }
            let complete = key != NO_KEY && self.bucket(key).len() <= limit;
            run = if complete { run + 1 } else { 0 };
            // The window can end at the end of this word or up to step - 1
            // bases later, without admitting another queried word.
            let end = i * step + self.key_len();
            let next = end.max(free + width);
            if run >= self.stride() && next < end + step && next <= query_len {
                windows += 1;
                free = next;
            }
        }
        windows >= COMPLETE_WINDOWS
    }

    #[inline]
    fn prefetch_postings(&self, key: u32, limit: usize, skip_common: bool) {
        if key != NO_KEY {
            let bucket = self.bucket(key);
            if !skip_common || bucket.len() <= limit {
                bucket.prefetch(limit);
            }
        }
    }

    /// Ambiguities break a word without changing the sampling phase.
    /// Nonempty buckets still contribute search counts when no hit reaches
    /// the minimum flank score.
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
            sample,
            step,
            min_flank_score,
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
        // Advance the rolling code at every base, but store and prefetch only
        // selected words. Their start coordinates are 0, step, 2*step, ...
        let (mut key, mut run, mut next_end) = (0_u32, 0, k - 1);
        scratch.keys.clear();
        for (end, &base) in letters.iter().enumerate() {
            if base == AMBIGUOUS {
                (key, run) = (0, 0);
            } else {
                key = (key * radix + u32::from(base)) % modulus;
                run += 1;
            }
            if end == next_end {
                scratch.keys.push(if run < k { NO_KEY } else { key });
                next_end += step;
            }
        }
        let keys = scratch.keys.as_slice();
        let skip_common = self.has_complete_windows(keys, step, query.len(), limit);
        // Warm up the posting lists that the lookahead below cannot reach.
        for &key in keys.iter().take(POSTINGS_LEAD) {
            self.prefetch_postings(key, limit, skip_common);
        }
        // A 16-mer with two eight-digit slots fills u64 exactly. Shift
        // incrementally and mask unavailable outer digits separately.
        let (mut context, mut gaps, mut loaded) = (0_u64, u32::MAX, 0);
        let flank_len = self.flank_len();
        for (i, &key) in keys.iter().enumerate() {
            let start = i * step;
            while loaded < start + k + 8 {
                let base = letters.get(loaded).copied().unwrap_or(AMBIGUOUS);
                context = (context << 2) | u64::from(base & 3);
                gaps = (gaps << 1) | u32::from(base == AMBIGUOUS);
                loaded += 1;
            }
            if let Some(&key) = keys.get(i + POSTINGS_LEAD) {
                self.prefetch_postings(key, limit, skip_common);
            }
            if key == NO_KEY {
                continue;
            }
            let bucket = self.bucket(key);
            if bucket.len() == 0 {
                continue;
            }
            if skip_common && bucket.len() > limit {
                #[cfg(feature = "diagnostics")]
                crate::diagnostics::WordTally::default().finish(bucket.len(), bucket.len(), 0);
                consume(WordMatches {
                    start,
                    #[cfg(test)]
                    occurrences: bucket.len(),
                    available: bucket.len(),
                    examined: 0,
                    hits: &[],
                })?;
                continue;
            }
            let flanks = Flanks::from_window(context, gaps, k, flank_len);
            let prefix = if k == 16 && space != SearchSpace::Dna {
                flanks.rescue_prefix()
            } else {
                flanks
            };
            let range = narrow(
                bucket.len(),
                |i| bucket.context(i),
                |i| bucket.prefetch_at(i),
                prefix,
                limit,
            );
            let available = range.len();
            // Keep complete windows and flank narrowing independent of sampling.
            let examined = if available > limit { sample } else { available };
            let lookup = Lookup {
                reference,
                space,
                letters,
                start,
                k,
                flanks,
                min_flank_score,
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
                lookup.rank::<true>(
                    &mut cursor,
                    &mut confirmed,
                    #[cfg(feature = "diagnostics")]
                    &mut tally,
                )?;
                // Confirmation does not inspect bases beyond the winning
                // prefix, so compare only the bits that affect the emitted hit.
                assert_eq!(hits.len(), confirmed.len());
                let result = |h: WordHit| (h.global, h.left, h.right, h.score, h.mismatch_mask(k));
                for (&packed, verified) in hits.iter().zip(confirmed) {
                    assert_eq!(result(packed), result(verified));
                }
                #[cfg(feature = "diagnostics")]
                tally.finish(bucket.len(), available, examined);
            }
            consume(WordMatches {
                start,
                #[cfg(test)]
                occurrences: bucket.len(),
                available,
                examined,
                hits,
            })?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    mod converted;
    mod prefix;
    use super::*;
    use std::collections::BTreeMap;

    fn direct_score(matches: impl IntoIterator<Item = bool>) -> (u8, u8) {
        let mut sum = 0;
        let mut best = (0, 0);
        for (i, matches) in matches.into_iter().enumerate() {
            sum += if matches { 1 } else { -2 };
            if sum > i32::from(best.0) {
                best = (sum as u8, i as u8 + 1);
            }
        }
        best
    }

    // Enumerate directly from the FASTA sequences. No packed digits, rolling
    // keys or context masks are shared with the index implementation.
    #[test]
    fn word_extensions_match_direct_enumeration_at_ends_and_ambiguities() {
        let sequences: &[&[u8]] = &[
            b"AGTACGTT",
            b"TTAGTACGTTNATACGCAGTACGTTTT",
            b"TNRGATCCGTTTATACGCAACTACGCTTTT",
            b"TTAATACATTATATATCCGGGGC",
            b"AAAATTTTAGTACGTTTNTTGTT",
            b"AAAATTTTAGTACGTTTTTAGAT",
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
        let query = b"AAAANTTTAGTACGTTTTNATACGCAACTACGCTTTTAGTACGTTTTTTGTT";
        for space in SearchSpace::ALL {
            let index = SearchIndex::open(&artifact, space, &reference).unwrap();
            let transform = |base| match (space, base) {
                (SearchSpace::C2t, b'C') => b'T',
                (SearchSpace::G2a, b'G') => b'A',
                _ => base,
            };
            let same = |a, b| b"ACGT".contains(&a) && transform(a) == transform(b);
            let k = index.key_len();
            let digits = |seq: &[u8]| seq.iter().copied().map(transform).collect::<Vec<_>>();
            for query in [query.as_slice(), &query[..17]] {
                let mut expected = BTreeMap::new();
                let step = if query.len() < 2 * (k + 2 * index.stride() - 1) {
                    1
                } else {
                    2
                };
                for q in (0..=query.len() - k).step_by(step) {
                    if !query[q..q + k].iter().all(|b| b"ACGT".contains(b)) {
                        continue;
                    }
                    let mut groups = BTreeMap::<_, Vec<_>>::new();
                    for (c, &seq) in sequences.iter().enumerate() {
                        for r in (0..=seq.len() - k).step_by(index.stride()) {
                            if !seq[r..r + k].iter().all(|b| b"ACGT".contains(b))
                                || !(0..k).all(|i| same(query[q + i], seq[r + i]))
                            {
                                continue;
                            }
                            let known = |(x, y): &(&u8, &u8)| {
                                space == SearchSpace::Dna
                                    || (b"ACGT".contains(x) && b"ACGT".contains(y))
                            };
                            let left = direct_score(
                                query[..q]
                                    .iter()
                                    .rev()
                                    .zip(seq[..r].iter().rev())
                                    .take(index.flank_len())
                                    .take_while(known)
                                    .map(|(&x, &y)| same(x, y)),
                            );
                            let right = direct_score(
                                query[q + k..]
                                    .iter()
                                    .zip(&seq[r + k..])
                                    .take(index.flank_len())
                                    .take_while(known)
                                    .map(|(&x, &y)| same(x, y)),
                            );
                            groups.entry(digits(&seq[r..r + k])).or_default().push((
                                c as u64,
                                r as u64,
                                left.1,
                                right.1,
                                left.0 + right.0,
                            ));
                        }
                    }
                    for (word, mut positions) in groups {
                        let best = positions.iter().map(|h| h.4).max().unwrap();
                        let n = positions.len();
                        positions.retain(|h| h.4 == best);
                        expected.insert((q, word), (n, positions));
                    }
                }
                let mut actual = BTreeMap::new();
                let mut scratch = SearchScratch::default();
                index
                    .matching_words(
                        &reference,
                        WordQuery {
                            min_flank_score: 0,
                            ..index.word_query(query, 256, false)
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
                                    let seq = sequences[contig as usize];
                                    let query_end = word.start + k + usize::from(h.right);
                                    let reference_end =
                                        position as usize + k + usize::from(h.right);
                                    let expected_errors = (0..usize::from(h.left + h.right) + k)
                                        .filter(|&i| {
                                            !same(
                                                query[query_end - i - 1],
                                                seq[reference_end - i - 1],
                                            )
                                        })
                                        .fold(0_u32, |mask, i| mask | (1 << i));
                                    assert_eq!(h.mismatch_mask(k), expected_errors, "{space:?}");
                                    (contig, position, h.left, h.right, h.score)
                                })
                                .collect();
                            positions.sort_unstable();
                            let (c, r, _, _, _) = positions[0];
                            let key = digits(&sequences[c as usize][r as usize..r as usize + k]);
                            assert!(actual
                                .insert((word.start, key), (word.occurrences, positions))
                                .is_none());
                            Ok(())
                        },
                    )
                    .unwrap();
                assert_eq!(actual, expected, "{space:?}");
            }
        }
    }

    #[test]
    fn flank_support_tracks_sampling_spacing() {
        use crate::search::format::Geometry;
        let bases = [b'A'; 150];
        for (space, ref_len, stride, dense_floor, sparse_floor) in [
            (SearchSpace::Dna, 4_u64.pow(9), 1, 0, 1),
            (SearchSpace::Dna, 4_u64.pow(11), 3, 2, 5),
            (SearchSpace::C2t, 3_u64.pow(11), 3, 2, 5),
            (SearchSpace::Dna, 3_100_000_000, 5, 4, 6),
            (SearchSpace::C2t, 3_100_000_000, 5, 4, 4),
            (SearchSpace::G2a, 3_100_000_000, 5, 4, 4),
        ] {
            let g = Geometry::new(space, ref_len);
            assert_eq!(g.stride, stride);
            let boundary = 2 * (g.key_len + 2 * stride - 1);
            let (step, floor) = if stride == 1 {
                (2, 1)
            } else if g.key_len == 16 {
                (4, 4)
            } else {
                (4, 6)
            };
            for (n, paired, step, floor) in [
                (boundary - 1, true, 1, dense_floor),
                (boundary, true, 2, sparse_floor),
                (99, true, 2, sparse_floor),
                (100, true, step, floor),
                (100, false, 2, sparse_floor),
                (150, false, 2, sparse_floor),
            ] {
                let q = WordQuery::new(&bases[..n], 256, g.key_len, stride, paired);
                assert_eq!(
                    (q.step, q.min_flank_score),
                    (step, floor),
                    "{space:?} len={n}"
                );
            }
        }
    }

    #[test]
    fn dense_and_sparse_queries_find_an_indexed_word_at_every_phase() {
        let dir = tempfile::tempdir().unwrap();
        let (path, artifact) = (dir.path().join("r.fa"), dir.path().join("ref"));
        let mut state = 125_u64;
        let origin: Vec<_> = (0..192)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(state >> 62) as usize]
            })
            .collect();
        let mut fasta = [b">origin\n".as_slice(), &origin, b"\n>padding\n"].concat();
        // Set realistic non-unit strides (3 for DNA, 5 for converted) without
        // filling the posting lists with millions of uninteresting locations.
        fasta.resize(fasta.len() + 4_usize.pow(11), b'N');
        fasta.push(b'\n');
        std::fs::write(&path, &fasta).unwrap();
        crate::reference::prepare_reference(&path, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        for (space, k, stride) in [
            (SearchSpace::Dna, 10, 3),
            (SearchSpace::C2t, 12, 5),
            (SearchSpace::G2a, 12, 5),
        ] {
            let index = SearchIndex::open(&artifact, space, &reference).unwrap();
            assert_eq!((index.key_len(), index.stride()), (k, stride));
            let sparse_width = k + 2 * stride - 1;
            // Check window boundaries (including an unsampled first or last
            // base) against direct enumeration of disjoint reference spans.
            for step in [1, 2, 4] {
                let width = k + step * stride - 1;
                for read_len in (4 * width - 1)..=(4 * width + 2) {
                    let n = (read_len - k) / step + 1;
                    for missing in 0..=n {
                        let mut keys = vec![0; n];
                        if missing < n {
                            keys[missing] = NO_KEY;
                        }
                        let mut next = 0;
                        let mut windows = 0;
                        for start in 0..=read_len - width {
                            if start >= next
                                && (start..=start + width - k)
                                    .filter(|q| q.is_multiple_of(step))
                                    .all(|q| keys[q / step] != NO_KEY)
                            {
                                next = start + width;
                                windows += 1;
                            }
                        }
                        assert_eq!(
                            index.has_complete_windows(&keys, step, read_len, 256),
                            windows >= COMPLETE_WINDOWS,
                            "step={step} {read_len} {missing}"
                        );
                    }
                }
            }
            for (step, read_len) in [
                (1, 2 * sparse_width - 1),
                (2, 2 * sparse_width),
                (2, 2 * sparse_width + 1),
                (4, 100),
            ] {
                let width = k + step * stride - 1;
                let mut misses = [0usize; 2];
                for (shorter, match_len) in [width, width - 1].into_iter().enumerate() {
                    for query_phase in 0..step.max(2) {
                        for ref_phase in 0..stride {
                            let start = 8 * stride + ref_phase;
                            let mut query = vec![b'N'; read_len];
                            query[query_phase..query_phase + match_len]
                                .copy_from_slice(&origin[start..start + match_len]);
                            let mut observed = Vec::new();
                            index
                                .matching_words(
                                    &reference,
                                    WordQuery {
                                        min_flank_score: 0,
                                        ..index.word_query(&query, 256, true)
                                    },
                                    &mut SearchScratch::default(),
                                    |word| {
                                        assert!(word.start.is_multiple_of(step));
                                        if word.hits.iter().any(|h| {
                                            h.global == (start + word.start - query_phase) as u64
                                        }) {
                                            observed.push(word.start);
                                        }
                                        Ok(())
                                    },
                                )
                                .unwrap();
                            let expected: Vec<_> = (query_phase..=query_phase + match_len - k)
                                .filter(|&q| {
                                    q.is_multiple_of(step)
                                        && (start + q - query_phase).is_multiple_of(stride)
                                })
                                .collect();
                            assert_eq!(observed, expected, "{space:?} q={query_phase} r={ref_phase} step={step} len={match_len}");
                            misses[shorter] += usize::from(observed.is_empty());
                        }
                    }
                }
                assert_eq!(misses[0], 0);
                assert!(misses[1] > 0);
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
        let index = SearchIndex::open(&artifact, SearchSpace::Dna, &reference).unwrap();
        assert_eq!(index.key_len(), word.len());
        for (limit, sample, examined, unexamined) in [
            (8, 8, 8, 0),
            (8, 0, 8, 0),
            (4, 4, 4, 4),
            (4, 2, 2, 6),
            (4, 0, 0, 8),
        ] {
            let mut seen = Vec::new();
            index
                .matching_words(
                    &reference,
                    WordQuery {
                        min_flank_score: 0,
                        ..index
                            .word_query(b"ACGTTGCACCGATTAC", limit, false)
                            .with_sample(sample)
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

    #[test]
    fn common_words_are_left_out_only_beside_enough_complete_windows() {
        let mut state = 3_u64;
        let mut random = |n: usize| -> Vec<u8> {
            let mut base = || {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(state >> 62) as usize]
            };
            (0..n).map(|_| base()).collect()
        };
        // An origin with a repeat at its start, and copies of the repeat.
        const LIMIT: usize = 40;
        let (repeat, unique) = (random(24), random(80));
        let origin = [repeat.as_slice(), &unique].concat();
        let mut fasta = [b">origin\n", origin.as_slice(), b"\n"].concat();
        for i in 0..8 * LIMIT {
            fasta.extend(format!(">r{i}\n").bytes());
            fasta.extend([&random(9), repeat.as_slice(), &random(9), b"\n"].concat());
        }
        let temp = tempfile::tempdir().unwrap();
        let (path, artifact) = (temp.path().join("r.fa"), temp.path().join("ref"));
        std::fs::write(&path, fasta).unwrap();
        crate::reference::prepare_reference(&path, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let index = SearchIndex::open(&artifact, SearchSpace::Dna, &reference).unwrap();
        let width = index.key_len() + 2 * index.stride() - 1;
        let search = |query: &[u8]| {
            let (mut common, mut skipped, mut found) = (0, 0, false);
            let query = WordQuery {
                min_flank_score: 0,
                ..index.word_query(query, LIMIT, false)
            };
            let count = |word: WordMatches<'_>| {
                common += usize::from(word.occurrences > LIMIT);
                skipped += usize::from(word.examined == 0);
                if word.examined == 0 {
                    assert!(word.occurrences > LIMIT && word.hits.is_empty());
                    assert_eq!(word.unexamined(), word.occurrences);
                }
                found |= word.hits.iter().any(|h| h.global == word.start as u64);
                Ok(())
            };
            index
                .matching_words(&reference, query, &mut SearchScratch::default(), count)
                .unwrap();
            assert!(common > 0);
            (skipped == common, skipped == 0, found)
        };
        let enough = repeat.len() + COMPLETE_WINDOWS * width;
        assert_eq!(search(&origin[..enough]), (true, false, true));
        // The first window can begin inside the repeat, but not a whole one.
        assert_eq!(search(&origin[..enough - width]), (false, true, true));
        // One mismatch fewer than windows cannot hide a place.
        for first in 0..width {
            let mut read = origin[..enough].to_vec();
            for i in 0..COMPLETE_WINDOWS - 1 {
                let base = &mut read[repeat.len() + first + i * width];
                *base = if *base == b'A' { b'C' } else { b'A' };
            }
            let (_, _, found) = search(&read);
            assert!(found, "{first}");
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
                    for limit in [0, 1, 2, 4, 32, 64, 256, 1024] {
                        let flanks = Flanks {
                            code,
                            left_unknown: 0,
                            right_unknown: u8::MAX.checked_shr(right as u32).unwrap_or(0),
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
    fn packed_flanks_match_direct_scoring_for_all_patterns() {
        for left in 0..=u8::MAX {
            let right = left.wrapping_mul(139).rotate_left(3);
            let expected_left = direct_score((0..8).map(|j| left & (1 << j) == 0));
            let expected_right = direct_score((0..8).map(|j| right & (0x80 >> j) == 0));
            for unknown in [0, 0xaa, u8::MAX] {
                let mut context = 0;
                for j in 0..8 {
                    if left & !unknown & (1 << j) != 0 {
                        context |= 1 << (2 * j);
                    }
                    if right & !unknown & (0x80 >> j) != 0 {
                        context |= 1 << (31 - 2 * j);
                    }
                }
                let flanks = Flanks {
                    code: 0,
                    left_unknown: unknown & left,
                    right_unknown: unknown & right,
                };
                let hit = flanks.score(context, 17);
                assert_eq!(
                    (hit.global, hit.left, hit.right, hit.score),
                    (
                        17,
                        expected_left.1,
                        expected_right.1,
                        expected_left.0 + expected_right.0
                    ),
                    "{left:08b} {right:08b}"
                );
            }
        }
    }

    struct Fixture {
        _directory: tempfile::TempDir,
        reference: CanonicalReference,
        index: SearchIndex,
    }

    fn dna(contigs: &[Vec<u8>]) -> Fixture {
        let directory = tempfile::tempdir().unwrap();
        let (path, artifact) = (directory.path().join("r.fa"), directory.path().join("ref"));
        let mut fasta = Vec::new();
        for (i, contig) in contigs.iter().enumerate() {
            fasta.extend([format!(">r{i}\n").as_bytes(), contig, b"\n"].concat());
        }
        std::fs::write(&path, fasta).unwrap();
        crate::reference::prepare_reference(&path, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let index = SearchIndex::open(&artifact, SearchSpace::Dna, &reference).unwrap();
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
        first_word_with_limit(fixture, query, 1024)
    }

    fn first_word_with_limit(
        fixture: &Fixture,
        query: &[u8],
        limit: usize,
    ) -> Vec<(u64, u64, u8, u8)> {
        #[cfg(feature = "diagnostics")]
        crate::diagnostics::begin_test();
        let mut found = Vec::new();
        let mut cursor = ContigCursor::new(&fixture.reference);
        let k = fixture.index.key_len();
        let query = WordQuery {
            min_flank_score: 3,
            ..fixture.index.word_query(query, limit, false)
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
    fn a_mismatch_can_hide_a_longer_better_flank() {
        let word = b"ACGTTGCA".as_slice();
        let with_flank = |flank: &[u8]| [word, flank].concat();
        let query = with_flank(b"ACGTACGT");
        let decoy = with_flank(b"ACGAGGCC");
        let origin = with_flank(b"ACTTACGT");
        let fixture = dna(&[decoy.clone(), origin.clone()]);
        assert_eq!(first_word(&fixture, &query), [(1, 0, 0, 8)]);

        // With many decoys, the existing exact-prefix filter selects their
        // range before scoring. This is not an exhaustive ranking.
        let mut copies = vec![decoy; 256];
        copies.push(origin);
        let fixture = dna(&copies);
        let hits = first_word_with_limit(&fixture, &query, 256);
        assert_eq!(hits.len(), 256);
        assert!(hits
            .iter()
            .all(|&(contig, _, _, right)| contig < 256 && right == 3));
    }

    #[test]
    fn a_tied_score_keeps_different_flank_lengths() {
        let word = b"ACGTTGCA".as_slice();
        let with_flank = |flank: &[u8]| [word, flank].concat();
        let fixture = dna(&[with_flank(b"ACGAGGCC"), with_flank(b"ACTTACCC")]);
        let mut hits = first_word(&fixture, &with_flank(b"ACGTACGT"));
        hits.sort_unstable();
        assert_eq!(hits, [(0, 0, 0, 3), (1, 0, 0, 6)]);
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

    #[test]
    fn a_corrected_ambiguous_hit_can_tie_a_shorter_packed_hit() {
        let word = b"ACGTTGCA".as_slice();
        let with_flank = |flank: &[u8]| [word, flank].concat();
        let fixture = dna(&[with_flank(b"TTNTTTTT"), with_flank(b"TTTTTGGG")]);
        let mut hits = first_word(&fixture, &with_flank(b"TTTTTTTT"));
        hits.sort_unstable();
        assert_eq!(hits, [(0, 0, 0, 8), (1, 0, 0, 5)]);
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
        for limit in [4, 32, 1024] {
            let mut words = 0;
            fixture
                .index
                .matching_words(
                    &fixture.reference,
                    WordQuery {
                        min_flank_score: 3,
                        ..fixture.index.word_query(&query, limit, false)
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
