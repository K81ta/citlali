//! Bounded ungapped search for concordant pairs. Hand off shifted DNA clips
//! and independently verified methylation ends for general refinement.
use super::align::ComparisonPolicy;
use super::discovery::{
    candidate::packed::definite, oriented_base, search_space, Sampling, SeedAnchor,
};
use super::error::MapperError;
use super::model::GenomicOrientation;
use super::policy::ProductionMappingPolicy;
use super::runtime::{MapperRunContext, RuntimeConfig};
use crate::fragment::{FragmentEvidenceView, FragmentExtent, ObservedBlock};
use crate::input::ReadRole;
use crate::reference::{base_code, occupied, packed_word, CanonicalReference};
use crate::runtime::memory::{MemoryAccount, MemoryBudget};
use crate::search::{batch::ContigCursor, SearchError, SearchIndex, SearchSpace};

mod capture;
mod rescue;
mod state;
#[cfg(test)]
mod tests;

const CORE: usize = 20;
const CAP: usize = 64;
const LIMIT: usize = 1024;
const MAX_READ: usize = 256;
const CLIP: usize = 20;
const METH_CLIP_GUARD: usize = 3;
const HALF_NAT: i64 = 1 << 31;

struct Query {
    bases: [u8; 2 * MAX_READ],
    blocks: [ObservedBlock; 2],
    union: Option<std::ops::Range<usize>>,
}

impl Query {
    fn arms(&self) -> [&[u8]; 2] {
        let [a, b] = self.blocks;
        match &self.union {
            Some(span) => [&self.bases[..span.len()], &[][..]],
            None => [
                &self.bases[..a.len()],
                &self.bases[a.len()..a.len() + b.len()],
            ],
        }
    }

    fn new(evidence: FragmentEvidenceView<'_, '_>) -> Option<Self> {
        let blocks = [
            evidence.mapping_blocks(ReadRole::R1).next()?,
            evidence.mapping_blocks(ReadRole::R2).next()?,
        ];
        let [a, b] = blocks;
        let first = evidence.raw().r1();
        let second = evidence.read(ReadRole::R2)?;
        for block in blocks {
            let raw = evidence.read(block.role)?.sequence();
            if raw.len() > MAX_READ
                || raw[block.start..block.end]
                    .iter()
                    .any(|&x| oriented_base(x, false) == b'N')
            {
                return None;
            }
        }
        let mut bases = [0; 2 * MAX_READ];
        let union = match evidence.extent() {
            FragmentExtent::Open => {
                bases[..a.len()].copy_from_slice(&first.sequence()[a.start..a.end]);
                for (dst, &base) in bases[a.len()..]
                    .iter_mut()
                    .zip(second.sequence()[b.start..b.end].iter().rev())
                {
                    *dst = oriented_base(base, true);
                }
                None
            }
            FragmentExtent::Direct(f) | FragmentExtent::Adapter(f) => {
                let right = f - b.end..f - b.start;
                if a.start.max(right.start) >= a.end.min(right.end) {
                    return None;
                }
                let span = a.start.min(right.start)..a.end.max(right.end);
                for (dst, p) in bases.iter_mut().zip(span.clone()) {
                    let q = f - 1 - p;
                    *dst = if !right.contains(&p)
                        || ((a.start..a.end).contains(&p)
                            && first.quality()[p] >= second.quality()[q])
                    {
                        first.sequence()[p]
                    } else {
                        oriented_base(second.sequence()[q], true)
                    };
                }
                Some(span)
            }
            _ => return None,
        };
        Some(Self {
            bases,
            blocks,
            union,
        })
    }
}

#[derive(Default)]
pub(super) struct Scratch {
    streams: Vec<Stream>,
    joins: Vec<[u64; 2]>,
    credit: Option<MemoryAccount>,
}

struct Stream {
    digits: [u8; 2 * MAX_READ],
    accepted: [u64; 2 * MAX_READ / 16],
    len: usize,
    complete: usize,
    starts: Vec<u64>,
    // Bounded witnesses in oriented query order, before full-arm projection.
    ends: [[(u64, u16, u8); CAP]; 2],
    end_count: [usize; 2],
    limited: bool,
}

// Retry immediately inward from each end. A lone odd window is centered.
fn core_start(len: usize, i: usize, count: usize) -> usize {
    match (2 * i + 1).cmp(&count) {
        std::cmp::Ordering::Less => i * CORE,
        std::cmp::Ordering::Greater => len - (count - i) * CORE,
        std::cmp::Ordering::Equal => (len - CORE) / 2,
    }
}

impl Stream {
    fn new() -> Self {
        Self {
            digits: [0; 2 * MAX_READ],
            accepted: [0; 2 * MAX_READ / 16],
            len: 0,
            complete: 0,
            starts: Vec::with_capacity(LIMIT),
            ends: [[(0, 0, 0); CAP]; 2],
            end_count: [0; 2],
            limited: false,
        }
    }

    fn prepare(&mut self, bases: &[u8], reverse: bool, space: SearchSpace) {
        self.starts.clear();
        self.end_count = [0; 2];
        self.limited = false;
        self.complete = 0;
        self.len = bases.len();
        // Query construction admits only A, C, T and G. Bits 1 and 2 of
        // their ASCII codes index this table in either case.
        let table = (*b"ACTG").map(|raw| {
            let base = oriented_base(raw, reverse);
            let mask = match (space, base) {
                (SearchSpace::C2t, b'T') => 0xa,
                (SearchSpace::G2a, b'A') => 0x5,
                _ => base_code(base).unwrap(),
            };
            (space.digit(base).unwrap(), mask)
        });
        for (chunk, (digits, word)) in self.digits[..bases.len()]
            .chunks_mut(16)
            .zip(&mut self.accepted)
            .enumerate()
        {
            let mut packed = 0;
            for (i, digit) in digits.iter_mut().enumerate() {
                let p = 16 * chunk + i;
                let raw = bases[if reverse { bases.len() - 1 - p } else { p }];
                let (code, mask) = table[usize::from((raw >> 1) & 3)];
                *digit = code;
                packed = (packed << 4) | u64::from(mask);
            }
            *word = packed << (4 * (16 - digits.len()));
        }
    }

    // Reserve all right context used for narrowing inside the disjoint footprint.
    fn windows(&self, index: &SearchIndex) -> (usize, usize) {
        if index.space() != SearchSpace::Dna {
            return (CORE, (self.len / CORE).min(6));
        }
        let width = index.key_len() + index.stride() - 1;
        let divisor = if self.len >= 3 * (width + 4) { 3 } else { 2 };
        let d = (width + 8).min(self.len / divisor);
        (d, (self.len / d).min(6))
    }

    fn extend(
        &mut self,
        index: &SearchIndex,
        retry: bool,
        bases: u64,
    ) -> Result<bool, MapperError> {
        let (d, count) = self.windows(index);
        let windows = if retry { 1..count - 1 } else { 0..2 };
        for i in windows {
            let start = if retry && index.space() != SearchSpace::Dna {
                core_start(self.len, i, count)
            } else if retry {
                (self.len - d) * i / (count - 1)
            } else {
                (self.len - d) * i
            };
            if !self.window(index, start, d, bases)? {
                return Ok(false);
            }
        }
        self.starts.sort_unstable();
        self.starts.dedup();
        Ok(true)
    }

    // An over-cap phase invalidates the proof for this window. WGBS can
    // still use the other phases as independent evidence for refinement.
    fn window(
        &mut self,
        index: &SearchIndex,
        start: usize,
        d: usize,
        bases: u64,
    ) -> Result<bool, MapperError> {
        let (k, s) = (index.key_len(), index.stride());
        let q = &self.digits[start..start + d];
        let radix = index.space().radix();
        let high = radix.pow((k - 1) as u32);
        let mut key = q[..k].iter().fold(0, |key, &b| key * radix + u32::from(b));
        let mut keys = [0; 7];
        for (j, slot) in keys[..s].iter_mut().enumerate() {
            if j != 0 {
                key = (key - u32::from(q[j - 1]) * high) * radix + u32::from(q[j + k - 1]);
            }
            *slot = key;
            index.prefetch(key);
        }
        let mut lists = [None; 7];
        for j in 0..s {
            let bucket = index.bucket(keys[j]);
            bucket.prefetch(CAP);
            lists[j] = Some(bucket);
        }
        let meth = index.space() != SearchSpace::Dna;
        let mut complete = true;
        let mut ranges = [const { 0..0 }; 7];
        let mut right = [0u32; 7];
        for j in 0..s {
            let r = (d - j - k).min(index.flank_len());
            for i in 0..r {
                right[j] |= u32::from(q[j + k + i]) << (30 - 2 * i);
            }
            let bucket = lists[j].unwrap();
            ranges[j] = bucket.right_prefix(right[j], r, CAP);
            if ranges[j].len() > CAP {
                if !meth {
                    return Ok(true);
                }
                self.limited = true;
                complete = false;
                ranges[j] = 0..0;
            }
        }
        self.complete += usize::from(complete);
        let side = usize::from(2 * start + CORE > self.len);
        let flanked = meth && start >= 3 && start + CORE + 3 <= self.len;
        let mut left = 0;
        let mut overflow = false;
        let mut invalid = false;
        for j in 0..s {
            let required = if index.space() == SearchSpace::Dna {
                s - 1 - j
            } else {
                (d - j - k).min(index.flank_len())
            };
            let mask = ((1u32 << (2 * j)) - 1)
                | u32::MAX.checked_shl(32 - 2 * required as u32).unwrap_or(0);
            let target = left | right[j];
            // Narrowing preserves exact cores, but can omit substitutions.
            self.limited |= flanked && ranges[j].len() < lists[j].unwrap().len();
            lists[j]
                .unwrap()
                .scan(ranges[j].clone(), |context, global| {
                    invalid |= global >= bases;
                    let diff = (context ^ target) & mask;
                    // Only exact cores enter the ungapped proof. Save possible
                    // one-flank errors separately for original-base verification.
                    if meth
                        && (diff == 0
                            || (flanked && ((diff | (diff >> 1)) & 0x5555_5555).is_power_of_two()))
                    {
                        if self.end_count[side] < CAP {
                            self.ends[side][self.end_count[side]] = (global, start as u16, j as u8);
                            self.end_count[side] += 1;
                        } else {
                            self.limited = true;
                        }
                    }
                    if diff == 0
                        && let Some(x) = global.checked_sub((start + j) as u64)
                    {
                        if self.starts.len() == LIMIT {
                            overflow = true;
                        } else {
                            self.starts.push(x);
                        }
                    }
                });
            left = (left << 2) | u32::from(q[j]);
        }
        if invalid {
            return Err(MapperError::Search(SearchError::Invalid(
                "posting outside reference".into(),
            )));
        }
        Ok(!overflow)
    }

    fn score(&self, reference: &[u8], start: u64) -> Option<Arm> {
        let mut mm = 0;
        // Accumulate the end mismatches in packed reference order.
        // Each end needs 20 nibbles, including a possible partial word.
        let mut ends = [0u128; 2];
        for i in (0..self.len).step_by(16) {
            let n = (self.len - i).min(16);
            let mask = u64::MAX << (4 * (16 - n));
            let y = packed_word(reference, start + i as u64) & mask;
            let ones = occupied(mask);
            if !definite(y, ones) {
                return None;
            }
            let matches = y & self.accepted[i / 16];
            let errors = n - matches.count_ones() as usize;
            mm += errors;
            if errors != 0 && (i < CLIP || i + n + CLIP > self.len) {
                let bits = u128::from(ones ^ occupied(matches));
                if i < CLIP {
                    ends[0] |= bits << (64 - 4 * i);
                }
                if i + n + CLIP > self.len {
                    ends[1] |= (bits >> (4 * (16 - n))) << (4 * (self.len - i - n));
                }
            }
        }
        let mut score = self.len as i32 - 11 * mm as i32;
        let mut clips = [0; 2];
        ends[0] >>= 128 - 4 * CLIP;
        ends[1] &= (1 << (4 * CLIP)) - 1;
        for (side, bits) in ends.into_iter().enumerate() {
            let (length, removed, gain) = best_clip(bits, side == 1);
            clips[side] = length;
            mm -= removed;
            score += gain;
        }
        Some(Arm {
            start,
            score,
            mm,
            clips,
            len: self.len,
        })
    }
}

/// The lowest bit of every mismatching nibble is set. The first base
/// occupies the highest nibble, on either side of the alignment.
fn best_clip(bits: u128, right: bool) -> (usize, usize, i32) {
    let mut removed = bits.count_ones() as usize;
    // A single mismatch cannot pay the fixed cost of a clip.
    if removed < 2 {
        return (0, 0, 0);
    }
    // Only cuts just past a mismatch can win. Removing two more errors
    // gains 22 points, more than the entire 20-base clipping allowance.
    // This leaves the two deepest mismatches as the only candidates.
    let (long, short) = if right {
        let depth = |x: u128| (u128::BITS - x.leading_zeros()).div_ceil(4) as usize;
        let long = depth(bits);
        (long, depth(bits ^ (1 << (4 * (long - 1)))))
    } else {
        let depth = |x: u128| CLIP - x.trailing_zeros() as usize / 4;
        (depth(bits), depth(bits & (bits - 1)))
    };
    // On a tie prefer less clipping on the left and more on the right.
    let length = if long - short > 11 || (!right && long - short == 11) {
        removed -= 1;
        short
    } else {
        long
    };
    let gain = 11 * removed as i32 - length as i32 - 14;
    if gain > 0 || (right && gain == 0) {
        (length, removed, gain)
    } else {
        (0, 0, 0)
    }
}

#[derive(Clone, Copy, Default)]
struct Arm {
    start: u64,
    score: i32,
    mm: usize,
    clips: [usize; 2],
    len: usize,
}

impl Arm {
    fn reference(self) -> std::ops::Range<u64> {
        let start = self.start + self.clips[0] as u64;
        start..start + self.aligned() as u64
    }

    fn aligned(self) -> usize {
        self.len - self.clips[0] - self.clips[1]
    }
}

#[derive(Clone, Copy)]
struct Candidate {
    orientation: GenomicOrientation,
    comparison: ComparisonPolicy,
    contig: u64,
    arms: [Arm; 2],
}

/// Signed diagonal offsets in physical molecule order, one bit per displacement.
#[derive(Clone, Copy, Default)]
pub(super) struct ClipShifts(u8);

impl ClipShifts {
    #[cfg(test)]
    pub(super) fn all() -> Self {
        Self(u8::MAX)
    }
    const OFFSETS: [i64; 8] = [-4, -3, -2, -1, 1, 2, 3, 4];

    pub(super) fn len(self) -> usize {
        self.0.count_ones() as usize
    }

    pub(super) fn offsets(mut self) -> impl Iterator<Item = isize> {
        std::iter::from_fn(move || {
            if self.0 == 0 {
                return None;
            }
            let bit = self.0.trailing_zeros();
            self.0 &= self.0 - 1;
            Some(Self::OFFSETS[bit as usize] as isize)
        })
    }
}

impl Candidate {
    fn score(self) -> i32 {
        self.arms[0].score + self.arms[1].score
    }

    // An ungapped winner can hide a small indel by clipping one end. Require
    // support across the whole clip before paying for general search.
    fn clip_shifts(
        &self,
        arms: &[&[u8]],
        reference: &CanonicalReference,
    ) -> Result<Option<[ClipShifts; 2]>, MapperError> {
        let mut shifts = [ClipShifts::default(); 2];
        let reverse = self.orientation == GenomicOrientation::Reverse;
        for (i, arm) in self.arms[..arms.len()].iter().enumerate() {
            for (side, &len) in arm.clips.iter().enumerate() {
                if len < 15 {
                    continue;
                }
                let bases = arms[if reverse { arms.len() - 1 - i } else { i }];
                let offset = if side == 0 { 0 } else { arm.len - len };
                let mut clip = [0; CLIP];
                for (j, base) in clip[..len].iter_mut().enumerate() {
                    let k = offset + j;
                    *base =
                        oriented_base(bases[if reverse { arm.len - 1 - k } else { k }], reverse);
                }
                let contig = &reference.contigs()[self.contig as usize];
                let mismatches = |start: u64| -> Result<usize, MapperError> {
                    let mut count = 0;
                    for (j, &base) in clip[..len].iter().enumerate() {
                        count += usize::from(
                            reference.base_at(contig.base_offset + start + j as u64)? != base,
                        );
                    }
                    Ok(count)
                };
                // The unshifted arm already fits this contig, including both clips.
                let start = arm.start + offset as u64;
                let Some(limit) = mismatches(start)?.checked_sub(5) else {
                    continue;
                };
                for (bit, delta) in ClipShifts::OFFSETS.into_iter().enumerate() {
                    let shift = if reverse { -delta } else { delta };
                    if let Some(p) = start.checked_add_signed(shift) {
                        if p <= contig.base_length - len as u64 && mismatches(p)? <= limit.min(2) {
                            shifts[i].0 |= 1 << bit;
                        }
                    }
                }
            }
        }
        Ok(shifts.iter().any(|mask| mask.0 != 0).then_some(shifts))
    }
}

#[derive(Default)]
struct Ranking {
    best: Option<Candidate>,
    second: Option<i32>,
    count: usize,
}

impl Ranking {
    // Starts have already been deduplicated within each route. Different
    // chemistries at identical coordinates still compete, even on a tie.
    fn observe(&mut self, candidate: Candidate) {
        self.count += 1;
        let mut other = candidate;
        if self.best.is_none_or(|b| b.score() < candidate.score()) {
            let Some(previous) = self.best.replace(candidate) else {
                return;
            };
            other = previous;
        }
        self.second = self.second.max(Some(other.score()));
    }

    fn winner(&self, complete: usize, floor: i64, query: &Query) -> Option<Hit> {
        let best = self.best?;
        let score = best.score();
        let lead = self.second.map_or(i32::MAX, |second| score - second);
        // Close methylation rivals can change rank with the conversion state.
        let threshold = match best.comparison {
            ComparisonPolicy::Meth(_) => 30,
            ComparisonPolicy::Dna => 14,
        };
        if (1..threshold).contains(&lead) {
            return None;
        }
        if i64::from(score) * HALF_NAT <= floor {
            return None;
        }
        for arm in best.arms.iter().filter(|a| a.len != 0) {
            if arm.mm > 10 || arm.score < 25 || complete < if arm.mm > 2 { 3 } else { 2 } {
                return None;
            }
        }
        Some(Hit {
            best,
            blocks: query.blocks,
            union: query.union.clone(),
            margin: lead.min(10 * complete as i32),
            rivals: self.count - 1,
            shared_arms: [true; 2],
        })
    }
}

pub(super) struct Hit {
    best: Candidate,
    blocks: [ObservedBlock; 2],
    union: Option<std::ops::Range<usize>>,
    margin: i32,
    rivals: usize,
    shared_arms: [bool; 2],
}

impl Hit {
    fn inferred_length(&self) -> Option<usize> {
        let [left, right] = self.best.arms;
        let distance = right.start - left.start;
        (distance < left.len as u64).then(|| {
            // The right arm starts at its last retained raw base.
            let [a, b] = self.blocks;
            let (l, r) = if self.best.orientation == GenomicOrientation::Reverse {
                (b, a)
            } else {
                (a, b)
            };
            l.start + distance as usize + r.end
        })
    }

    fn retained_ranges_change(&self, evidence: FragmentEvidenceView<'_, '_>) -> bool {
        // An inferred fragment end can shorten a read even without explicit trimming.
        self.inferred_length().is_some_and(|length| {
            let mask = evidence.trim_mask(Some(length));
            self.blocks
                .iter()
                .any(|block| mask.range(block.role) != (block.start as u64..block.end as u64))
        })
    }
}

pub(super) enum Probe {
    Accepted(Hit),
    Fallback,
    Refine(Verified),
    Limited(Verified),
}

/// Already checked against the same contig, in the original interpretation.
/// Clip shifts propose continuations without contributing seed evidence.
pub(super) struct Verified(pub(super) [Option<(SeedAnchor, ClipShifts)>; 4]);

impl Verified {
    pub(super) fn len(&self) -> usize {
        self.0.iter().flatten().count()
    }
}

impl Hit {
    fn verified(
        &self,
        evidence: FragmentEvidenceView<'_, '_>,
        shifts: [ClipShifts; 2],
    ) -> Verified {
        let reverse = self.best.orientation == GenomicOrientation::Reverse;
        let length: usize = ReadRole::ALL
            .iter()
            .map(|&r| evidence.template_offsets(r).len())
            .sum();
        Verified(std::array::from_fn(|i| {
            let arm = *self.best.arms.get(i)?;
            if arm.len == 0 {
                return None;
            }
            // Arms are ordered on the reference. Independent R2 runs from
            // the right end of the separated template, even on reverse hits.
            let (role, span) = if let Some(union) = &self.union {
                (None, union.clone())
            } else {
                let block = self.blocks[if reverse { 1 - i } else { i }];
                let span = match block.role {
                    ReadRole::R1 => block.start..block.end,
                    ReadRole::R2 => length - block.end..length - block.start,
                };
                (Some(block.role), span)
            };
            let [lo, hi] = if reverse {
                [arm.clips[1], arm.clips[0]]
            } else {
                arm.clips
            };
            let reference = arm.reference();
            Some((
                SeedAnchor {
                    physical: span.start + lo..span.end - hi,
                    raw_role: role,
                    mate: u8::from(role == Some(ReadRole::R2)),
                    orientation: self.best.orientation,
                    comparison: self.best.comparison,
                    contig_id: self.best.contig,
                    support_reference_start: reference.start,
                    support_reference_end: reference.end,
                    sampling: Sampling::NONE,
                },
                shifts[i],
            ))
        }))
    }
}

impl Scratch {
    pub(super) fn search(
        &mut self,
        evidence: FragmentEvidenceView<'_, '_>,
        context: MapperRunContext<'_>,
        config: RuntimeConfig,
        memory: &MemoryBudget,
        reserve: usize,
    ) -> Result<Probe, MapperError> {
        #[cfg(feature = "diagnostics")]
        if crate::diagnostics::overrides_search() {
            return Ok(Probe::Fallback);
        }
        let reference = context.reference;
        let policy = ProductionMappingPolicy::for_reference(context.mode, reference.base_count());
        if config.score_policy != policy.score
            || config.search_policy.validity_floor != policy.validity_floor
        {
            return Ok(Probe::Fallback);
        }
        let Some(query) = Query::new(evidence) else {
            return Ok(Probe::Fallback);
        };
        let arms = query.arms();
        let n = if query.union.is_some() { 1 } else { 2 };
        if arms[..n].iter().any(|arm| arm.len() < 50) {
            return Ok(Probe::Fallback);
        }

        let mut routes = [None; 4];
        let mut count = 0;
        for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
            for &comparison in context.mode.comparisons() {
                if context.mode.allows(comparison, orientation) {
                    let index = context
                        .index
                        .iter()
                        .find(|ix| ix.space() == search_space(comparison))
                        .ok_or("missing search index")?;
                    routes[count] = Some((orientation, comparison, index));
                    count += 1;
                }
            }
        }
        let needed = count * n;
        if self.streams.len() < needed {
            let bytes = needed * (size_of::<Stream>() + LIMIT * size_of::<u64>())
                + LIMIT * size_of::<[u64; 2]>();
            self.credit
                .get_or_insert_with(|| MemoryAccount::new(memory, reserve))
                .ensure(bytes)?;
            self.streams.reserve_exact(needed - self.streams.len());
            self.streams.resize_with(needed, Stream::new);
            if self.joins.capacity() == 0 {
                self.joins.reserve_exact(LIMIT);
            }
        }
        let streams = &mut self.streams[..needed];
        for (route, &(orientation, _, index)) in routes.iter().flatten().enumerate() {
            let reverse = orientation == GenomicOrientation::Reverse;
            for i in 0..n {
                streams[route * n + i].prepare(
                    arms[if reverse { n - 1 - i } else { i }],
                    reverse,
                    index.space(),
                );
            }
        }
        let mut limited = false;
        'probe: for retry in [false, true] {
            let mut complete = usize::MAX;
            let mut more = false;
            for (route, &(_, _, index)) in routes.iter().flatten().enumerate() {
                for stream in &mut streams[route * n..(route + 1) * n] {
                    more |= stream.windows(index).1 > 2;
                    if !stream.extend(index, retry, reference.base_count())? {
                        limited = true;
                        break 'probe;
                    }
                    complete = complete.min(stream.complete);
                }
            }
            if complete >= 2 {
                let mut ranking = Ranking::default();
                let mut remaining = LIMIT;
                self.joins.clear();
                let mut bounds = [0; 5];
                for (route, &(orientation, comparison, _)) in routes.iter().flatten().enumerate() {
                    let group = &streams[route * n..(route + 1) * n];
                    let first = self.joins.len();
                    if !append_joins(
                        group,
                        config.search_policy.max_mate_gap,
                        reference,
                        &mut self.joins,
                        first + remaining,
                    ) {
                        limited = true;
                        break 'probe;
                    }
                    remaining -= self.joins.len() - first;
                    let mut valid = first;
                    let mut cursor = ContigCursor::new(reference);
                    for j in first..self.joins.len() {
                        let [x, y] = self.joins[j];
                        let (contig, local) = cursor.locate(x, 1).map_err(MapperError::Search)?;
                        let end = reference.contigs()[contig as usize].base_length;
                        let mut arms = [Arm::default(); 2];
                        if group.iter().zip([x, y]).any(|(stream, start)| {
                            (start - (x - local))
                                .checked_add(stream.len as u64)
                                .is_none_or(|r| r > end)
                        }) {
                            continue;
                        }
                        for (i, stream) in group.iter().enumerate() {
                            let Some(mut arm) = stream.score(reference.packed_bases(), [x, y][i])
                            else {
                                limited = true;
                                break 'probe;
                            };
                            arm.start -= x - local;
                            if comparison != ComparisonPolicy::Dna {
                                // Bases beside a clip can match by chance.
                                for clip in arm.clips.iter_mut().filter(|c| **c > 0) {
                                    *clip += METH_CLIP_GUARD;
                                }
                            }
                            arms[i] = arm;
                        }
                        self.joins[valid] = [x, y];
                        valid += 1;
                        ranking.observe(Candidate {
                            orientation,
                            comparison,
                            contig,
                            arms,
                        });
                    }
                    self.joins.truncate(valid);
                    bounds[route + 1] = valid;
                }
                if let Some(mut hit) =
                    ranking.winner(complete, policy.validity_floor.score(), &query)
                {
                    // Validate only the winner so all scored rivals still count.
                    if hit.union.is_none() {
                        let [left, right] = hit.best.arms;
                        let gap = right.reference().start.saturating_sub(left.reference().end);
                        if gap > config.search_policy.max_mate_gap
                            || hit.retained_ranges_change(evidence)
                        {
                            break 'probe;
                        }
                    }
                    if hit.best.comparison == ComparisonPolicy::Dna
                        && hit.margin != 0
                        && let Some(shifts) = hit.best.clip_shifts(&arms[..n], reference)?
                    {
                        return Ok(Probe::Refine(hit.verified(evidence, shifts)));
                    }
                    if hit.rivals != 0
                        && hit.margin != 0
                        && hit.best.comparison != ComparisonPolicy::Dna
                    {
                        let mut converted = query;
                        if hit.convert_retained(&mut converted, reference)? {
                            for (route, &(orientation, comparison, _)) in
                                routes.iter().flatten().enumerate()
                            {
                                let starts = &self.joins[bounds[route]..bounds[route + 1]];
                                if !starts.is_empty() {
                                    hit.check_rivals(
                                        &converted,
                                        reference,
                                        orientation,
                                        comparison,
                                        &mut streams[route * n..(route + 1) * n],
                                        starts,
                                    );
                                }
                            }
                        }
                    }
                    return Ok(Probe::Accepted(hit));
                }
            }
            if !more {
                break;
            }
        }
        if context.mode == super::model::AnalysisMode::Dna {
            return Ok(Probe::Fallback);
        }
        rescue::ends(evidence, &query, reference, &routes, streams, limited)
    }
}

fn append_joins(
    group: &[Stream],
    gap: u64,
    reference: &CanonicalReference,
    joins: &mut Vec<[u64; 2]>,
    limit: usize,
) -> bool {
    let mut lo = 0;
    for &x in &group[0].starts {
        let ys = if let Some(right) = group.get(1) {
            let starts = &right.starts;
            while lo < starts.len() && starts[lo] < x {
                lo += 1;
            }
            &starts[lo..]
        } else {
            std::slice::from_ref(&x)
        };
        let last = x.saturating_add(group[0].len as u64).saturating_add(gap);
        for &y in ys.iter().take_while(|&&y| y <= last) {
            if joins.len() == limit {
                return false;
            }
            reference.prefetch(x);
            if y != x {
                reference.prefetch(y);
            }
            joins.push([x, y]);
        }
    }
    true
}
