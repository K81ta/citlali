use super::{Arm, ChemistryComparison, GenomicOrientation, Penalties, MAX_BASES};
use crate::reference::{base_code, occupied, packed_base_at, CanonicalReference};

const WORDS: usize = (MAX_BASES + 1).div_ceil(16);
type Mask = [u64; MAX_BASES.div_ceil(64)];

#[derive(Clone, Copy, Default)]
struct Word {
    accept: u64,
    active: u64,
}

/// Immutable read-side data, borrowed by a worker while an arm is in flight.
/// Offsets in the result are in reference-facing order, including on reverse.
pub(crate) struct Prepared {
    pub(crate) arm: Arm,
    len: usize,
    bases: [u8; MAX_BASES],
    quality: [u8; MAX_BASES],
    penalties: [u8; MAX_BASES],
    min_penalty: u8,
    pub(super) refundable: Mask,
    phases: [[Word; WORDS]; 2],
}

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Evidence {
    pub(crate) cost: u32,
    pub(crate) mismatches: Mask,
    pub(crate) outside: Mask,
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

fn accepted(base: u8, chemistry: ChemistryComparison) -> u8 {
    match (chemistry, base) {
        (ChemistryComparison::Dna, b) if b != b'N' => base_code(b).unwrap_or(0),
        (ChemistryComparison::C2T, b'C' | b'T') => 10,
        (ChemistryComparison::G2A, b'G' | b'A') => 5,
        _ => base_code(base).filter(|b| b.is_power_of_two()).unwrap_or(0),
    }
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
            len,
            bases: [0; MAX_BASES],
            quality: [0; MAX_BASES],
            penalties: [0; MAX_BASES],
            min_penalty: u8::MAX,
            refundable: [0; MAX_BASES.div_ceil(64)],
            phases: [[Word::default(); WORDS]; 2],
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
            prepared.min_penalty = prepared.min_penalty.min(penalty);
            if matches!(
                (arm.chemistry, base),
                (ChemistryComparison::C2T, b'A') | (ChemistryComparison::G2A, b'T')
            ) {
                mark(&mut prepared.refundable, i);
            }
            let accept = accepted(base, arm.chemistry);
            for (phase, words) in prepared.phases.iter_mut().enumerate() {
                let pos = i + phase;
                let shift = 4 * lane(pos % 16);
                let word = &mut words[pos / 16];
                word.active |= 1 << shift;
                word.accept |= u64::from(accept) << shift;
            }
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

    /// A cross-chemistry CpG refund can erase the entire mismatch cost.
    /// Before the reference is known any such column may disrupt a key for free.
    pub(super) fn disruption_penalties(&self, neutral: bool) -> [u8; MAX_BASES] {
        let mut costs = self.penalties;
        if neutral {
            for (i, cost) in costs[..self.len].iter_mut().enumerate() {
                if self.refundable[i / 64] & (1 << (i % 64)) != 0 {
                    *cost = 0;
                }
            }
        }
        costs
    }

    /// Limit is an inclusive penalty ceiling. A pruned arm has no exact score.
    pub(crate) fn verify(
        &self,
        reference: &CanonicalReference,
        projected: i64,
        score_limit: u32,
    ) -> Outcome {
        let Ok(start) = u64::try_from(projected) else {
            return Outcome::OutsideContig;
        };
        let end = start + self.len as u64;
        if end > reference.base_count() {
            return Outcome::OutsideContig;
        }
        if reference.may_be_irregular(start..end) {
            return self.scalar(reference, start, score_limit);
        }
        let phase = (start & 1) as usize;
        let bytes = &reference.packed_bases()[(start / 2) as usize..];
        let mut result = Evidence::default();
        for (w, word) in self.phases[phase][..(phase + self.len).div_ceil(16)]
            .iter()
            .enumerate()
        {
            // A regular block contains complete words, including the last one.
            let at = w * 8;
            let packed = u64::from_ne_bytes(bytes[at..at + 8].try_into().unwrap());
            let mut bad = word.active & !occupied(packed & word.accept);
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
        let contigs = reference.contigs();
        let idx = contigs.partition_point(|c| c.base_offset <= start);
        let contig = &contigs[idx - 1];
        if start + self.len as u64 > contig.base_offset + contig.base_length {
            return Outcome::OutsideContig;
        }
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
    refund: [u64; 2],
    weights: u64,
    left: u64,
}

impl ScoreWord {
    #[inline]
    fn loss(&self, mask: u64) -> u32 {
        // Expand each mismatch bit into a nibble, then sum adjacent
        // penalties. Sixteen nibbles total at most 240, so the high
        // byte of the product cannot overflow.
        const LOW: u64 = 0x0f0f_0f0f_0f0f_0f0f;
        let penalties = ((mask & 0x1111_1111_1111_1111) * 15) & self.weights;
        let pairs = (penalties & LOW) + ((penalties >> 4) & LOW);
        (pairs.wrapping_mul(0x0101_0101_0101_0101) >> 56) as u32
    }
}

pub(super) struct NeutralProfile {
    words: Vec<ScoreWord>,
    first: usize,
    len: usize,
}

impl NeutralProfile {
    pub(super) fn new(query: &Prepared) -> Self {
        let len = query.len;
        let mut words = vec![ScoreWord::default(); len.div_ceil(16)];
        for i in 0..len {
            let w = &mut words[i / 16];
            let shift = 4 * (15 - i % 16);
            let base = query.bases[i];
            for (k, chem) in [ChemistryComparison::C2T, ChemistryComparison::G2A]
                .into_iter()
                .enumerate()
            {
                w.accept[k] |= u64::from(accepted(base, chem)) << shift;
            }
            w.refund[0] |= u64::from(base == b'A') << shift;
            w.refund[1] |= u64::from(base == b'T') << shift;
            w.left |= u64::from(i < len / 2) << shift;
            debug_assert!(query.penalties[i] < 16);
            w.weights |= u64::from(query.penalties[i]) << shift;
        }
        Self {
            words,
            first: usize::from(query.arm.chemistry == ChemistryComparison::G2A),
            len,
        }
    }

    pub(super) fn score(
        &self,
        reference: &CanonicalReference,
        start: i64,
    ) -> Option<([i32; 2], (u32, u32))> {
        let start = u64::try_from(start).ok()?;
        let end = start + self.len as u64;
        if start == 0
            || end >= reference.base_count()
            || reference.may_be_irregular(start - 1..end + 1)
        {
            return None;
        }
        let bytes = reference.packed_bases();
        let mut previous = u64::from(packed_base_at(bytes, start - 1));
        let mut score = [2 * self.len as i32; 2];
        let mut left = 0;
        let mut total = 0;
        let mut packed = crate::reference::packed_word(bytes, start);
        for (i, w) in self.words.iter().enumerate() {
            let next = crate::reference::packed_word(bytes, start + (i as u64 + 1) * 16);
            // C and G are encoded by bits 1 and 2 of each nibble.
            let g = packed >> 2;
            let c = packed >> 1;
            let at_g = g & ((c >> 4) | ((previous >> 1) << 60));
            let at_c = c & ((g << 4) | (next >> 62));
            let bad = w.accept.map(|a| !occupied(packed & a));
            let raw = w.loss(bad[self.first]);
            left += w.loss(bad[self.first] & w.left);
            total += raw;
            let refund = [at_g & w.refund[0], at_c & w.refund[1]];
            score[0] -= w.loss(bad[0] & !refund[0]) as i32;
            score[1] -= w.loss(bad[1] & !refund[1]) as i32;
            previous = packed;
            packed = next;
        }
        Some((
            [score[self.first], score[1 - self.first]],
            (left, total - left),
        ))
    }
}
