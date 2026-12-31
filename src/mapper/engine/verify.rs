use super::{Arm, ChemistryComparison, GenomicOrientation, Penalties, MAX_BASES};
use crate::reference::{base_code, occupied, packed_base_at, CanonicalReference};
use crate::search::ContigCursor;

const WORDS: usize = (MAX_BASES + 1).div_ceil(16);
type Mask = [u64; MAX_BASES.div_ceil(64)];

#[derive(Clone, Copy, Default)]
struct Word {
    accept: u64,
    weights: u64,
}

/// Immutable read-side data, borrowed by a worker while an arm is in flight.
/// Offsets in the result are in reference-facing order, including on reverse.
#[derive(Clone)]
pub(crate) struct Prepared {
    pub(crate) arm: Arm,
    pub(super) defer_repeats: bool,
    pub(super) joint_priority: Option<[u8; MAX_BASES]>,
    len: usize,
    bases: [u8; MAX_BASES],
    quality: [u8; MAX_BASES],
    penalties: [u8; MAX_BASES],
    min_penalty: u8,
    packable: bool,
    pub(super) refundable: Mask,
    phases: [[Word; WORDS]; 2],
    pub(super) pair_slack: Option<u32>,
}

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Evidence {
    pub(crate) cost: u32,
    pub(crate) mismatches: Mask,
    pub(crate) outside: Mask,
}

/// Minimum costs on the original diagonal. A converted mismatch or a
/// prepaid disagreement cannot be charged a second time.
#[derive(Clone, Copy, Debug)]
pub(super) struct EditLoss {
    pub(super) one: i32,
    pub(super) clip: i32,
}

impl EditLoss {
    pub(super) fn gap(self) -> i32 {
        self.one.min(2 * super::banded_sw::GAP_OPEN)
    }
}

/// Earliest end of any seed starting at or after each offset. A run
/// without a charged mismatch contains a complete seed iff it reaches
/// this end. Build once per arm, independently of its candidate count.
pub(super) struct EditProfile<'a> {
    costs: &'a [u8],
    charged: Mask,
    next_end: [u16; MAX_BASES + 1],
}

impl<'a> EditProfile<'a> {
    pub(super) fn new(query: &'a Prepared, spans: &[(usize, usize)], neutral: bool) -> Self {
        let costs = &query.joint_priority.as_ref().unwrap_or(&query.penalties)[..query.len];
        let mut charged = [0; MAX_BASES.div_ceil(64)];
        for (i, &cost) in costs.iter().enumerate() {
            if cost != 0 {
                mark(&mut charged, i);
            }
        }
        if neutral {
            for (mask, refund) in charged.iter_mut().zip(query.refundable) {
                *mask &= !refund;
            }
        }
        let mut next_end = [u16::MAX; MAX_BASES + 1];
        for &(start, end) in spans {
            if end <= costs.len() {
                next_end[start] = next_end[start].min(end as u16);
            }
        }
        for i in (0..costs.len()).rev() {
            next_end[i] = next_end[i].min(next_end[i + 1]);
        }
        Self {
            costs,
            charged,
            next_end,
        }
    }

    pub(super) fn loss(&self, evidence: &Evidence) -> EditLoss {
        let n = self.costs.len();
        let fee = super::residual::CLIP_OPEN;
        let mut prefix = 0;
        let mut first = i32::MAX;
        let mut last = 0;
        let mut start = 0;
        let mut left = 0;
        let mut clip = i32::MAX;
        for (word, &mask) in self.charged[..n.div_ceil(64)].iter().enumerate() {
            let mut bits = evidence.mismatches[word] & mask;
            while bits != 0 {
                let i = 64 * word + bits.trailing_zeros() as usize;
                bits &= bits - 1;
                if usize::from(self.next_end[start]) <= i {
                    first = first.min(prefix);
                    last = prefix;
                }
                // Extending through a zero-cost run always beats clipping
                // it. A left clip can thus end only after a mismatch, and
                // a right clip start only just before one. Delay admitting
                // start == i until after testing i to exclude empty paths.
                let open = fee + 2 * start as i32 - prefix;
                if start < i {
                    left = left.min(open);
                }
                if i > 0 {
                    clip = clip.min(left + prefix + fee + 2 * (n - i) as i32);
                }
                left = left.min(open);
                prefix += i32::from(self.costs[i]);
                start = i + 1;
            }
        }
        if start < n {
            left = left.min(fee + 2 * start as i32 - prefix);
        }
        clip = clip.min(left + prefix);
        // Prefix cost is monotone. Only the first and last seed-bearing
        // runs can minimize the cost to one end. No seed gives no bound.
        let fixed = if first == i32::MAX || usize::from(self.next_end[start]) <= n {
            0
        } else {
            first.min(prefix - last)
        };
        EditLoss {
            one: super::banded_sw::GAP_OPEN + fixed,
            clip,
        }
    }
}

impl Evidence {
    pub(super) fn prefix_cost(&self, query: &Prepared, end: usize) -> u32 {
        let mut cost = 0;
        for (word, &bits) in self.mismatches[..end.div_ceil(64)].iter().enumerate() {
            let mut remaining = bits;
            while remaining != 0 {
                let i = word * 64 + remaining.trailing_zeros() as usize;
                if i >= end {
                    break;
                }
                cost += u32::from(query.penalties[i]);
                remaining &= remaining - 1;
            }
        }
        cost
    }
}

#[derive(Debug, PartialEq, Eq)]
pub(crate) enum Outcome {
    Complete(Evidence),
    OverLimit,
    OutsideContig,
}

const ACCEPTED: [[u8; 256]; 3] = {
    let mut table = [[0; 256]; 3];
    let mut i = 0;
    while i < 256 {
        if let Some(code) = base_code(i as u8) {
            if i != b'N' as usize {
                table[ChemistryComparison::Dna as usize][i] = code;
            }
            if code.is_power_of_two() {
                table[ChemistryComparison::C2T as usize][i] =
                    if code & 10 != 0 { 10 } else { code };
                table[ChemistryComparison::G2A as usize][i] = if code & 5 != 0 { 5 } else { code };
            }
        }
        i += 1;
    }
    table
};

#[inline]
pub(super) fn accepted(base: u8, chemistry: ChemistryComparison) -> u8 {
    ACCEPTED[chemistry as usize][usize::from(base)]
}

// bases.bin puts the earlier base in the HIGH nibble of each byte.
// This permutation is its own inverse on either native byte order.
#[inline]
fn lane(i: usize) -> usize {
    if cfg!(target_endian = "little") {
        i ^ 1
    } else {
        15 - i
    }
}

fn mark(bits: &mut Mask, i: usize) {
    bits[i / 64] |= 1 << (i % 64);
}

impl Prepared {
    pub(crate) fn new(arm: Arm, raw: &[u8], phred: &[u8], costs: &Penalties) -> Self {
        let len = raw.len();
        assert!((1..=MAX_BASES).contains(&len) && len == phred.len());
        let mut prepared = Self {
            arm,
            defer_repeats: false,
            joint_priority: None,
            len,
            bases: [0; MAX_BASES],
            quality: [0; MAX_BASES],
            penalties: [0; MAX_BASES],
            min_penalty: u8::MAX,
            packable: true,
            refundable: [0; MAX_BASES.div_ceil(64)],
            phases: [[Word::default(); WORDS]; 2],
            pair_slack: None,
        };
        for i in 0..len {
            let (base, q) = match arm.orientation {
                GenomicOrientation::Forward => (raw[i], phred[i]),
                GenomicOrientation::Reverse => {
                    let j = len - 1 - i;
                    (crate::output::complement_base(raw[j]), phred[j])
                }
            };
            let base = base.to_ascii_uppercase();
            prepared.bases[i] = base;
            prepared.quality[i] = q;
            let penalty = costs[usize::from(q)];
            prepared.penalties[i] = penalty;
            prepared.packable &= penalty < 16;
            prepared.min_penalty = prepared.min_penalty.min(penalty);
            if super::fragment::Column::refundable(arm.chemistry, base) {
                mark(&mut prepared.refundable, i);
            }
            let shift = 4 * (15 - i % 16);
            let word = &mut prepared.phases[0][i / 16];
            word.weights |= u64::from(penalty) << shift;
            word.accept |= u64::from(accepted(base, arm.chemistry)) << shift;
        }
        // Replanning can prepare the same arm again. Form the odd phase
        // one word at a time, carrying the last nibble across boundaries.
        // Padding matches every reference symbol and has zero cost.
        // The even phase also holds a sentinel for a full final word.
        prepared.phases[0][len / 16].accept |= u64::MAX >> (4 * (len % 16));
        let mut carry = Word {
            accept: 15 << 60,
            weights: 0,
        };
        for w in 0..(len + 1).div_ceil(16) {
            let word = prepared.phases[0][w];
            prepared.phases[1][w] = Word {
                accept: (carry.accept | (word.accept >> 4)).to_be(),
                weights: (carry.weights | (word.weights >> 4)).to_be(),
            };
            carry = Word {
                accept: word.accept << 60,
                weights: word.weights << 60,
            };
            prepared.phases[0][w] = Word {
                accept: word.accept.to_be(),
                weights: word.weights.to_be(),
            };
        }
        prepared
    }

    pub(crate) fn bases(&self) -> &[u8] {
        &self.bases[..self.len]
    }
    pub(crate) fn quality(&self) -> &[u8] {
        &self.quality[..self.len]
    }
    pub(crate) fn penalties(&self) -> &[u8] {
        &self.penalties[..self.len]
    }

    /// Limit is an inclusive penalty ceiling. A pruned arm has no exact score.
    pub(crate) fn verify(
        &self,
        reference: &CanonicalReference,
        projected: i64,
        score_limit: u32,
    ) -> Outcome {
        self.verify_with_cursor(
            reference,
            projected,
            score_limit,
            &mut ContigCursor::new(reference),
        )
    }

    pub(super) fn verify_with_cursor(
        &self,
        reference: &CanonicalReference,
        projected: i64,
        score_limit: u32,
        cursor: &mut ContigCursor<'_>,
    ) -> Outcome {
        let Ok(start) = u64::try_from(projected) else {
            return Outcome::OutsideContig;
        };
        if cursor.locate(start, self.len as u64).is_none() {
            return Outcome::OutsideContig;
        }
        #[cfg(target_arch = "x86_64")]
        if self.packable && std::is_x86_feature_detected!("bmi2") {
            // SAFETY: the dispatcher verified BMI2 support.
            return unsafe { self.verify_packed(reference, start, score_limit) };
        }
        #[cfg(target_arch = "x86_64")]
        if std::is_x86_feature_detected!("popcnt") {
            // SAFETY: POPCNT is available on this CPU.
            return unsafe { self.verify_popcnt(reference, start, score_limit) };
        }
        self.verify_words(reference, start, score_limit)
    }

    /// Extract sixteen mismatch flags at once. Packed reference bytes
    /// store the first cycle in their high nibble, so exchange each pair
    /// of extracted bits. An odd reference start has one padding nibble.
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "bmi2")]
    unsafe fn verify_packed(
        &self,
        reference: &CanonicalReference,
        start: u64,
        limit: u32,
    ) -> Outcome {
        let phase = (start & 1) as usize;
        let words = (phase + self.len).div_ceil(16);
        let bytes = &reference.packed_bases()[(start / 2) as usize..];
        let Some(bytes) = bytes.get(..words * 8) else {
            return self.scalar(reference, start, limit);
        };
        let mut result = Evidence::default();
        for (i, (&chunk, q)) in bytes
            .as_chunks::<8>()
            .0
            .iter()
            .zip(&self.phases[phase])
            .enumerate()
        {
            let packed = u64::from_ne_bytes(chunk);
            if !CanonicalReference::definite(packed) {
                return self.scalar(reference, start, limit);
            }
            let bad = 0x1111_1111_1111_1111 & !occupied(packed & q.accept);
            if bad != 0 {
                result.cost += weighted_loss(q.weights, bad);
                if result.cost > limit {
                    return Outcome::OverLimit;
                }
                let flags = std::arch::x86_64::_pext_u64(bad, 0x1111_1111_1111_1111);
                let pairs = ((flags & 0x5555) << 1) | ((flags & 0xaaaa) >> 1);
                let word = i / 4;
                if phase != 0 && i != 0 && i % 4 == 0 {
                    result.mismatches[word - 1] |= pairs << 63;
                }
                if word < result.mismatches.len() {
                    let shift = (i % 4) * 16;
                    result.mismatches[word] |= (pairs << shift) >> phase;
                }
            }
        }
        Outcome::Complete(result)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "popcnt")]
    unsafe fn verify_popcnt(
        &self,
        reference: &CanonicalReference,
        start: u64,
        score_limit: u32,
    ) -> Outcome {
        self.verify_words(reference, start, score_limit)
    }

    #[inline(always)]
    fn verify_words(
        &self,
        reference: &CanonicalReference,
        start: u64,
        score_limit: u32,
    ) -> Outcome {
        let phase = (start & 1) as usize;
        let words = (phase + self.len).div_ceil(16);
        let bytes = &reference.packed_bases()[(start / 2) as usize..];
        let Some(bytes) = bytes.get(..words * 8) else {
            return self.scalar(reference, start, score_limit);
        };
        let mut result = Evidence::default();
        for (w, (&packed, word)) in bytes
            .as_chunks::<8>()
            .0
            .iter()
            .zip(&self.phases[phase])
            .enumerate()
        {
            let packed = u64::from_ne_bytes(packed);
            if !CanonicalReference::definite(packed) {
                return self.scalar(reference, start, score_limit);
            }
            let mut bad = 0x1111_1111_1111_1111 & !occupied(packed & word.accept);
            if bad != 0 {
                if result.cost + bad.count_ones() * u32::from(self.min_penalty) > score_limit {
                    return Outcome::OverLimit;
                }
                while bad != 0 {
                    let i = w * 16 + lane(bad.trailing_zeros() as usize / 4) - phase;
                    result.cost += u32::from(self.penalties[i]);
                    mark(&mut result.mismatches, i);
                    bad &= bad - 1;
                }
                if result.cost > score_limit {
                    return Outcome::OverLimit;
                }
            }
        }
        Outcome::Complete(result)
    }

    fn scalar(&self, reference: &CanonicalReference, start: u64, limit: u32) -> Outcome {
        let mut result = Evidence::default();
        for i in 0..self.len {
            let code = packed_base_at(reference.packed_bases(), start + i as u64);
            let accept = accepted(self.bases[i], self.arm.chemistry);
            // Ambiguity breaks index keys, so it must incur the same edit
            // penalty here even if its IUPAC set contains a compatible base.
            if !code.is_power_of_two() || code & accept == 0 {
                result.cost += u32::from(self.penalties[i]);
                if result.cost > limit {
                    return Outcome::OverLimit;
                }
                mark(&mut result.mismatches, i);
            }
        }
        Outcome::Complete(result)
    }
}

impl Prepared {
    /// Retain an overhanging seed as a potential arm. Outside this contig
    /// all columns are forbidden, even where packed neighbours would match.
    pub(super) fn partial(
        &self,
        reference: &CanonicalReference,
        start: i64,
        span: std::ops::Range<u64>,
    ) -> Evidence {
        let mut result = Evidence::default();
        for i in 0..self.len {
            let x = (start + i as i64) as u64;
            if !span.contains(&x) {
                mark(&mut result.outside, i);
                mark(&mut result.mismatches, i);
                result.cost += u32::from(self.penalties[i]);
                continue;
            }
            let code = packed_base_at(reference.packed_bases(), x);
            let accept = accepted(self.bases[i], self.arm.chemistry);
            if !code.is_power_of_two() || code & accept == 0 {
                result.cost += u32::from(self.penalties[i]);
                mark(&mut result.mismatches, i);
            }
        }
        result
    }
}

/// Score both bisulfite alphabets from the same reference words. This is
/// used for ranking, not traceback. A scalar verification still handles
/// ambiguous reference blocks and contig boundaries.
#[derive(Default, Clone, Copy)]
struct ScoreWord {
    accept: [u64; 2],
    weights: u64,
}

#[inline]
pub(super) fn weighted_loss(weights: u64, mask: u64) -> u32 {
    // Expand each mismatch bit into a nibble, then sum adjacent
    // penalties. Sixteen nibbles total at most 240, so the high
    // byte of the product cannot overflow.
    const LOW: u64 = 0x0f0f_0f0f_0f0f_0f0f;
    let penalties = ((mask & 0x1111_1111_1111_1111) * 15) & weights;
    let pairs = (penalties & LOW) + ((penalties >> 4) & LOW);
    (pairs.wrapping_mul(0x0101_0101_0101_0101) >> 56) as u32
}

impl Prepared {
    /// Reject a full diagonal by a lower bound on its mismatch cost.
    /// Allow ambiguous reference codes to agree with any contained
    /// allele. For non-directional reads permit every C/T and A/G
    /// substitution, including outside CpG. Both relaxations can only
    /// admit additional candidates for exact verification.
    #[inline(always)]
    pub(super) fn can_reach(
        &self,
        reference: &CanonicalReference,
        start: u64,
        limit: u32,
        neutral: bool,
        reverse: bool,
    ) -> bool {
        self.scan::<false>(reference, start, limit, neutral, reverse)
            .is_none_or(|v| v <= limit)
    }

    /// A short word, a wide quality or an ambiguous exact comparison
    /// needs scalar verification. Neither a score nor a successful bound
    /// is a placement until the entire window lies on one contig.
    #[inline(always)]
    fn scan<const EXACT: bool>(
        &self,
        reference: &CanonicalReference,
        start: u64,
        limit: u32,
        neutral: bool,
        reverse: bool,
    ) -> Option<u32> {
        if !self.packable {
            return None;
        }
        let phase = (start & 1) as usize;
        let count = (phase + self.len).div_ceil(16);
        let byte = (start / 2) as usize;
        let bytes = reference.packed_bases().get(byte..byte + count * 8)?;
        let chunks = bytes.as_chunks::<8>().0;
        let mut cost = 0;
        for w in 0..count {
            let i = if reverse { count - w - 1 } else { w };
            let word = &self.phases[phase][i];
            let packed = u64::from_ne_bytes(chunks[i]);
            if EXACT && !CanonicalReference::definite(packed) {
                return None;
            }
            let mut mask = word.accept;
            if neutral {
                const LOW: u64 = 0x3333_3333_3333_3333;
                mask |= ((mask & LOW) << 2) | ((mask & !LOW) >> 2);
            }
            cost += weighted_loss(word.weights, !occupied(packed & mask));
            if cost > limit {
                break;
            }
        }
        Some(cost)
    }

    #[inline]
    pub(super) fn mismatch_cost(
        &self,
        reference: &CanonicalReference,
        cursor: &mut ContigCursor<'_>,
        start: u64,
        limit: u32,
        reverse: bool,
    ) -> Option<u32> {
        let cost = self.scan::<true>(reference, start, limit, false, reverse);
        if cost.is_some_and(|v| v > limit) {
            return None;
        }
        cursor.locate(start, self.len as u64)?;
        cost.or_else(|| match self.scalar(reference, start, limit) {
            Outcome::Complete(ev) => Some(ev.cost),
            _ => None,
        })
    }
}

pub(super) struct FlankProfile<'a> {
    query: &'a Prepared,
    split_mask: [u64; 2],
}

impl<'a> FlankProfile<'a> {
    pub(super) fn new(query: &'a Prepared) -> Self {
        Self {
            query,
            split_mask: std::array::from_fn(|phase| {
                let offset = (query.len / 2 + phase) % 16;
                (0..offset).fold(0, |mask, i| mask | (1 << (4 * lane(i))))
            }),
        }
    }

    pub(super) fn score(
        &self,
        reference: &CanonicalReference,
        cursor: &mut ContigCursor<'_>,
        start: i64,
        limits: [u32; 2],
    ) -> Option<[u32; 2]> {
        let q = self.query;
        let start = u64::try_from(start).ok()?;
        cursor.locate(start, q.len as u64)?;
        let phase = (start & 1) as usize;
        let split = (phase + q.len / 2) / 16;
        let count = (phase + q.len).div_ceil(16);
        let bytes = &reference.packed_bases()[(start / 2) as usize..];
        let fallback = || {
            let Outcome::Complete(ev) = q.scalar(reference, start, u32::MAX) else {
                return None;
            };
            let left = ev.prefix_cost(q, q.len / 2);
            Some([left, ev.cost - left])
        };
        if !q.packable {
            return fallback();
        }
        let Some(bytes) = bytes.get(..count * 8) else {
            return fallback();
        };
        let mut costs = [0, 0];
        for (i, &chunk) in bytes.as_chunks::<8>().0.iter().enumerate() {
            let packed = u64::from_ne_bytes(chunk);
            if !CanonicalReference::definite(packed) {
                return fallback();
            }
            let bad = !occupied(packed & q.phases[phase][i].accept);
            let weights = q.phases[phase][i].weights;
            if i == split {
                costs[0] += weighted_loss(weights, bad & self.split_mask[phase]);
                costs[1] += weighted_loss(weights, bad & !self.split_mask[phase]);
            } else {
                costs[usize::from(i > split)] += weighted_loss(weights, bad);
            }
            // Equality still competes on whole-read score and discovery order.
            if costs[0] > limits[0] && costs[1] > limits[1] {
                return None;
            }
        }
        Some(costs)
    }
}

pub(super) struct NeutralProfile<'a> {
    reference: &'a CanonicalReference,
    contigs: ContigCursor<'a>,
    words: [[ScoreWord; WORDS]; 2],
    packable: bool,
    first: usize,
    len: usize,
}

impl<'a> NeutralProfile<'a> {
    pub(super) fn new(query: &Prepared, reference: &'a CanonicalReference) -> Self {
        let len = query.len;
        let mut words = [[ScoreWord::default(); WORDS]; 2];
        // One flanking cycle on either side of the alignment. The odd
        // start has the same padding as the prepared odd phase.
        let first = usize::from(query.arm.chemistry == ChemistryComparison::G2A);
        let other = [ChemistryComparison::G2A, ChemistryComparison::C2T][first];
        for (j, &base) in (1..).zip(query.bases()) {
            words[0][j / 16].accept[1 - first] |=
                u64::from(accepted(base, other)) << (4 * (15 - j % 16));
        }
        let mut carry = ScoreWord::default();
        for (i, q) in query.phases[1][..(len + 3).div_ceil(16)].iter().enumerate() {
            let w = &mut words[0][i];
            w.accept[first] = q.accept.to_be();
            w.weights = q.weights.to_be();
            let w = *w;
            let shift = |previous: u64, current: u64| previous << 60 | current >> 4;
            words[1][i] = ScoreWord {
                accept: std::array::from_fn(|j| shift(carry.accept[j], w.accept[j])),
                weights: shift(carry.weights, w.weights),
            };
            carry = w;
        }
        Self {
            reference,
            contigs: ContigCursor::new(reference),
            words,
            packable: query.packable,
            first,
            len,
        }
    }

    pub(super) fn score(&mut self, start: i64, min_score: i32) -> Option<[i32; 2]> {
        self.rank::<false>(start, min_score).map(|p| p.0)
    }

    #[inline]
    pub(super) fn rank<const FLANKS: bool>(
        &mut self,
        start: i64,
        min_score: i32,
    ) -> Option<([i32; 2], [u32; 2])> {
        let start = u64::try_from(start).ok()?;
        // None requests both exact scalar comparisons from the caller.
        if !self.packable {
            return None;
        }
        let begin = start.checked_sub(1)?;
        self.contigs.locate(begin, self.len as u64 + 2)?;
        // Validate exactly the same rounded words as may_be_irregular, including
        // the unused nibbles beside the two flanks. Padding has zero cost.
        let bytes = self.reference.packed_bases();
        let first = (begin / 2) as usize;
        let offset = 1 + (begin & 1) as usize;
        let words = (offset + self.len + 1).div_ceil(16);
        let bytes = bytes.get(first..first + 8 * words)?;
        let mut chunks = bytes
            .as_chunks::<8>()
            .0
            .iter()
            .copied()
            .map(u64::from_be_bytes);
        let mut word = chunks.next()?;
        if !CanonicalReference::definite(word) {
            return None;
        }
        let mut score = [2 * self.len as i32; 2];
        let mut previous = 0u64;
        let (mut left, mut refunded) = (0, 0);
        let split = offset + self.len / 2;
        for (i, w) in self.words[offset - 1][..words].iter().enumerate() {
            let next = if let Some(next) = chunks.next() {
                if !CanonicalReference::definite(next) {
                    return None;
                }
                next
            } else {
                0
            };
            let packed = word;
            // C and G are encoded by bits 1 and 2 of each nibble.
            let g = packed >> 2;
            let c = packed >> 1;
            let at_g = g & ((c >> 4) | ((previous >> 1) << 60));
            let at_c = c & ((g << 4) | (next >> 62));
            let bad = w.accept.map(|a| !occupied(packed & a));
            // A is the only query symbol with bit 0 in C2T.
            // T is the only one with bit 3 in G2A.
            const LOW: u64 = 0x1111_1111_1111_1111;
            let refund = [at_g & w.accept[0] & LOW, at_c & (w.accept[1] >> 3) & LOW];
            if FLANKS {
                // Reuse the current alphabet's score. Only the word
                // straddling the midpoint and actual CpG refunds need
                // a separate sum to recover both raw flanks.
                if i == split / 16 {
                    let right = u64::MAX >> (4 * (split % 16));
                    left = (2 * self.len as i32 - score[self.first]) as u32
                        + refunded
                        + weighted_loss(w.weights, bad[self.first] & !right);
                }
                if refund[self.first] != 0 {
                    refunded += weighted_loss(w.weights, refund[self.first]);
                }
            }
            score[0] -= weighted_loss(w.weights, bad[0] & !refund[0]) as i32;
            score[1] -= weighted_loss(w.weights, bad[1] & !refund[1]) as i32;
            if score[0].max(score[1]) < min_score {
                return Some(([i32::MIN; 2], [u32::MAX; 2]));
            }
            previous = packed;
            word = next;
        }
        let total = (2 * self.len as i32 - score[self.first]) as u32 + refunded;
        Some((
            [score[self.first], score[1 - self.first]],
            [left, total - left],
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mapper::engine::residual::neutral_score;

    #[test]
    fn sparse_edit_costs_match_all_clip_boundaries_and_seed_spans() {
        let arm = Arm {
            orientation: GenomicOrientation::Forward,
            chemistry: ChemistryComparison::C2T,
        };
        let mut state = 123u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 32) as usize
        };
        for n in 1..=MAX_BASES {
            let mut read = Prepared::new(arm, &vec![b'A'; n], &vec![30; n], &[8; 256]);
            read.joint_priority = Some(std::array::from_fn(|_| (next() % 12) as u8));
            read.refundable = std::array::from_fn(|_| next() as u64 | (next() as u64) << 32);
            let mut ev = Evidence::default();
            for i in 0..n {
                if next() % 3 != 0 {
                    mark(&mut ev.mismatches, i);
                }
            }
            let spans: Vec<_> = (0..n)
                .step_by(5)
                .map(|i| (i, i + 1 + next() % 12))
                .collect();
            for neutral in [false, true] {
                let mut prefix = vec![0; n + 1];
                for i in 0..n {
                    let bit = 1 << (i % 64);
                    let paid = ev.mismatches[i / 64] & bit != 0
                        && !(neutral && read.refundable[i / 64] & bit != 0);
                    prefix[i + 1] = prefix[i]
                        + if paid {
                            i32::from(read.joint_priority.as_ref().unwrap()[i])
                        } else {
                            0
                        };
                }
                let fixed = spans
                    .iter()
                    .filter(|&&(a, b)| b <= n && prefix[a] == prefix[b])
                    .map(|&(a, _)| prefix[a].min(prefix[n] - prefix[a]))
                    .min()
                    .unwrap_or(0);
                let fee = super::super::residual::CLIP_OPEN;
                let mut clip = prefix[n];
                for a in 0..n {
                    for b in a + 1..=n {
                        clip = clip.min(
                            prefix[b] - prefix[a]
                                + 2 * (a + n - b) as i32
                                + fee * (i32::from(a > 0) + i32::from(b < n)),
                        );
                    }
                }
                let loss = EditProfile::new(&read, &spans, neutral).loss(&ev);
                assert_eq!(
                    (loss.one, loss.clip),
                    (super::super::banded_sw::GAP_OPEN + fixed, clip),
                    "n={n}, neutral={neutral}"
                );
            }
        }
    }

    #[test]
    fn packed_dispatch_matches_word_and_scalar_verifiers_at_every_length() {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("seq.fa");
        let root = dir.path().join("index");
        let mut bases = b"ACGTTGCA".repeat(166);
        bases[639..644].copy_from_slice(b"NRYSW");
        std::fs::write(&fasta, [b">c\n".as_slice(), &bases].concat()).unwrap();
        crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let raw = b"TCNATCGACGT".repeat(MAX_BASES.div_ceil(11));
        let phred: [u8; MAX_BASES] = std::array::from_fn(|i| (i % 16) as u8);
        for chemistry in [
            ChemistryComparison::Dna,
            ChemistryComparison::C2T,
            ChemistryComparison::G2A,
        ] {
            for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
                let arm = Arm {
                    orientation,
                    chemistry,
                };
                for n in 1..=MAX_BASES {
                    for wide in [false, true] {
                        let mut costs = std::array::from_fn(|i| (i % 16) as u8);
                        if wide {
                            costs[0] = 255;
                        }
                        let q = Prepared::new(arm, &raw[..n], &phred[..n], &costs);
                        assert_eq!(q.packable, !wide);
                        // Both nibble phases, an ambiguous reference and
                        // a truncated final machine word at the file end.
                        for offset in [0, 1, 637, bases.len() - n] {
                            let start = offset as u64;
                            let Outcome::Complete(exact) = q.scalar(&reference, start, u32::MAX)
                            else {
                                panic!()
                            };
                            let left = exact.prefix_cost(&q, n / 2);
                            assert_eq!(
                                FlankProfile::new(&q).score(
                                    &reference,
                                    &mut ContigCursor::new(&reference),
                                    start as i64,
                                    [u32::MAX; 2]
                                ),
                                Some([left, exact.cost - left])
                            );
                            if wide {
                                assert_eq!(
                                    NeutralProfile::new(&q, &reference)
                                        .score(start as i64, i32::MIN),
                                    None
                                );
                            }
                            for limit in [exact.cost.saturating_sub(1), exact.cost] {
                                let want = if limit < exact.cost {
                                    Outcome::OverLimit
                                } else {
                                    Outcome::Complete(exact)
                                };
                                assert_eq!(q.verify_words(&reference, start, limit), want);
                                for reverse in [false, true] {
                                    let cost = q.mismatch_cost(
                                        &reference,
                                        &mut ContigCursor::new(&reference),
                                        start,
                                        limit,
                                        reverse,
                                    );
                                    assert_eq!(cost, (limit >= exact.cost).then_some(exact.cost));
                                }
                                assert_eq!(q.verify(&reference, start as i64, limit), want);
                                #[cfg(target_arch = "x86_64")]
                                if q.packable && std::is_x86_feature_detected!("bmi2") {
                                    // SAFETY: this host provides BMI2, the complete
                                    // window lies in the contig and costs fit nibbles.
                                    let fast = unsafe { q.verify_packed(&reference, start, limit) };
                                    assert_eq!(fast, want);
                                }
                            }
                        }
                        assert_eq!(
                            q.verify(&reference, (bases.len() - n + 1) as i64, u32::MAX),
                            Outcome::OutsideContig
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn packed_cost_matches_verification_across_phases_and_contig_edges() {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("test.fa");
        let root = dir.path().join("ref");
        let mut bases = b"ACTG".repeat(120);
        bases[50] = b'N';
        bases[53] = b'R';
        std::fs::write(
            &fasta,
            [b">a\n".as_slice(), &bases[..83], b"\n>b\n", &bases[83..]].concat(),
        )
        .unwrap();
        crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        for chemistry in [
            ChemistryComparison::C2T,
            ChemistryComparison::G2A,
            ChemistryComparison::Dna,
        ] {
            for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
                for len in [1, 15, 16, 17, 31, 32, 47, MAX_BASES] {
                    for max in [8, 15] {
                        let costs = std::array::from_fn(|i| (i % (max + 1)) as u8);
                        let phred: Vec<_> = (0..len).map(|i| (i + 1) as u8).collect();
                        let q = Prepared::new(
                            Arm {
                                chemistry,
                                orientation,
                            },
                            &b"CTNGA".repeat(80)[..len],
                            &phred,
                            &costs,
                        );
                        for start in (-1..=100).chain(460..=481) {
                            for limit in [0, 8, 64, u32::MAX] {
                                let wanted = match q.verify(&reference, start, limit) {
                                    Outcome::Complete(ev) => Some(ev.cost),
                                    Outcome::OutsideContig | Outcome::OverLimit => None,
                                };
                                if let Some(cost) = wanted {
                                    for reverse in [false, true] {
                                        assert!(q.can_reach(
                                            &reference,
                                            start as u64,
                                            cost,
                                            false,
                                            reverse
                                        ));
                                    }
                                }
                                for reverse in [false, true] {
                                    assert_eq!(
                                        q.mismatch_cost(
                                            &reference,
                                            &mut ContigCursor::new(&reference),
                                            start as u64,
                                            limit,
                                            reverse
                                        ),
                                        wanted
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn neutral_windows_preserve_rounded_flanks_and_scalar_fallback() {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("test.fa");
        let root = dir.path().join("ref");
        let mut sequence = b"ACGT".repeat(80);
        sequence[48] = b'N';
        sequence[97] = b'N';
        std::fs::write(
            &fasta,
            [
                b">a\n".as_slice(),
                &sequence[..155],
                b"\n>b\n",
                &sequence[155..],
            ]
            .concat(),
        )
        .unwrap();
        crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        for n in 1..=49 {
            let queries = [ChemistryComparison::C2T, ChemistryComparison::G2A].map(|chemistry| {
                Prepared::new(
                    Arm {
                        orientation: GenomicOrientation::Forward,
                        chemistry,
                    },
                    &b"ATNCG".repeat(10)[..n],
                    &vec![8; n],
                    &[8; 256],
                )
            });
            let mut profile = NeutralProfile::new(&queries[0], &reference);
            let mut opposite = NeutralProfile::new(&queries[1], &reference);
            for start in 0..=sequence.len() as u64 {
                let end = start + n as u64;
                let scores = profile.score(start as i64, i32::MIN);
                if start == 0 || reference.may_be_irregular(start - 1..end + 1) {
                    assert!(scores.is_none(), "start={start}, len={n}");
                } else {
                    let scored = scores.unwrap();
                    for (j, q) in queries.iter().enumerate() {
                        let Outcome::Complete(ev) = q.scalar(&reference, start, u32::MAX) else {
                            panic!()
                        };
                        assert_eq!(scored[j], neutral_score(q, start as i64, &ev, &reference));
                        let fast = if j == 0 { &mut profile } else { &mut opposite };
                        let (both, raw) = fast.rank::<true>(start as i64, i32::MIN).unwrap();
                        let left = ev.prefix_cost(q, n / 2);
                        assert_eq!(both, [scored[j], scored[1 - j]]);
                        assert_eq!(raw, [left, ev.cost - left]);
                        if j == 0 {
                            let left = ev.prefix_cost(q, n / 2);
                            assert_eq!(
                                FlankProfile::new(q).score(
                                    &reference,
                                    &mut ContigCursor::new(&reference),
                                    start as i64,
                                    [u32::MAX; 2]
                                ),
                                Some([left, ev.cost - left])
                            );
                        }
                    }
                }
                // Include windows on irregular references where the
                // packed neutral scorer falls back to scalar verification.
                if ContigCursor::new(&reference)
                    .locate(start, n as u64)
                    .is_some()
                {
                    for q in &queries {
                        let Outcome::Complete(ev) = q.scalar(&reference, start, u32::MAX) else {
                            panic!()
                        };
                        let cost =
                            (2 * n as i32 - neutral_score(q, start as i64, &ev, &reference)) as u32;
                        for actual in &queries {
                            for reverse in [true, false] {
                                assert!(actual.can_reach(&reference, start, cost, true, reverse));
                            }
                        }
                    }
                }
                for q in &queries {
                    for limit in [0, 16, u32::MAX] {
                        let expected = if ContigCursor::new(&reference)
                            .locate(start, n as u64)
                            .is_none()
                        {
                            Outcome::OutsideContig
                        } else {
                            q.scalar(&reference, start, limit)
                        };
                        assert_eq!(q.verify(&reference, start as i64, limit), expected);
                        if expected != Outcome::OutsideContig {
                            assert_eq!(q.verify_words(&reference, start, limit), expected);
                        }
                    }
                }
            }
        }
    }
}
