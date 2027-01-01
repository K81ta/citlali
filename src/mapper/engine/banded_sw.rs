//! Intra-sequence local affine alignment. The SIMD screen keeps only the
//! preceding two anti-diagonals. Recompute a finalist row-wise, recording
//! one predecessor byte per cell.
use super::{corridor::Hit, verify::Prepared, ChemistryComparison, MAX_BASES};
use crate::fragment_record::AlignedOp;
use crate::reference::CanonicalReference;
use std::mem::MaybeUninit;
use std::ops::Range;

pub(super) const W: usize = 16;
const WIDTH: usize = 2 * W + 1;
const PADDED: usize = MAX_BASES + 2 * W;
const MATCH: i16 = 2;
const OPEN: i16 = 8;
pub(super) const GAP_OPEN: i32 = OPEN as i32;

const EXTEND: i16 = 2;

// Match reward covers at most one gap base. With M matches, I insertions
// and D deletions, I + D <= M <= n - I. The band gives D - I <= 2W.
// Hence 3D <= n + 4W and at most n + D operations can be emitted.
pub(super) fn max_ops(n: usize) -> usize {
    const _: () = assert!(MATCH <= EXTEND && EXTEND <= OPEN);
    n + (n + 4 * W) / 3
}
// Local scores never exceed the score of a perfect query. All subtractions
// are from nonnegative values with at most a byte of penalty.
const _: () = assert!(MAX_BASES * MATCH as usize <= i16::MAX as usize);

/// A reference symbol can admit more than one query symbol at a CpG.
/// Zero denotes padding. An ambiguous reference has no definite match.
/// DNA queries can carry a subset of the four definite bases.
#[inline]
pub(super) const fn convert(b: u8, chemistry: ChemistryComparison) -> u8 {
    if matches!(chemistry, ChemistryComparison::Dna) {
        return match b {
            b'A' => 1,
            b'C' => 2,
            b'G' => 4,
            b'T' => 8,
            _ => 16,
        };
    }
    // Keep the uncollapsed C or G in bit zero, so adding an allowed
    // conversion does not change the primary symbol used by short words.
    match (chemistry, b) {
        (ChemistryComparison::C2T, b'G') | (ChemistryComparison::G2A, b'C') => 1,
        (_, b'A') | (ChemistryComparison::G2A, b'G') => 2,
        (_, b'T') | (ChemistryComparison::C2T, b'C') => 4,
        _ => 16,
    }
}

pub(super) struct Profile {
    q: [u8; PADDED],
    costs: [u8; PADDED],
    len: usize,
}

impl Profile {
    pub(super) fn new(query: &Prepared) -> Self {
        let len = query.bases().len();
        let mut result = Self {
            q: [0; PADDED],
            costs: [0; PADDED],
            len,
        };
        for (dest, &b) in result.q[W..].iter_mut().zip(query.bases()) {
            // A partial DNA call such as R supports A or G in either
            // verifier. Unknown queries use a bit absent from the reference.
            let code = match query.arm.chemistry {
                ChemistryComparison::Dna => super::verify::accepted(b, ChemistryComparison::Dna),
                chemistry => convert(b, chemistry),
            };
            *dest = if matches!(code, 0 | 16) { 32 } else { code };
        }
        result.costs[W..W + len].copy_from_slice(query.penalties());
        result
    }

    pub(super) fn bases(&self) -> &[u8] {
        &self.q[W..W + self.len]
    }
}

pub(super) struct Band<'a> {
    profile: &'a Profile,
    reference: &'a [u8],
    origin: isize,
}

#[derive(Default)]
struct End {
    score: i16,
    i: usize,
    d: usize,
}

#[cfg_attr(test, derive(Debug, PartialEq, Eq))]
pub(super) struct Trace {
    pub(super) score: i32,
    pub(super) read: Range<usize>,
    pub(super) reference: Range<usize>,
    pub(super) ops: Vec<AlignedOp>,
}

const DIAG: u8 = 1;
const UP: u8 = 2;
const LEFT: u8 = 3;
const UP_EXT: u8 = 4;
const LEFT_EXT: u8 = 8;

/// One traceback can conceal another affine alignment with an identical
/// end but a different start. Fix the query span and reference end, forbid
/// the reported start and look for a second witness of the same score.
pub(super) fn alternate_start(
    reference: &CanonicalReference,
    query: &Prepared,
    hit: &Hit,
    profile: &Profile,
    scratch: &mut Vec<u8>,
) -> Option<Hit> {
    if query.arm.chemistry != ChemistryComparison::Dna
        || hit
            .ops
            .iter()
            .all(|op| matches!(op, AlignedOp::Match { .. }))
    {
        return None;
    }
    let reference_len = usize::try_from(hit.reference.end - hit.reference.start).ok()?;
    let last = (W + reference_len).checked_sub(hit.read.len())?;
    if last >= WIDTH {
        return None;
    }
    let contigs = reference.contigs();
    let id = contigs
        .partition_point(|c| c.base_offset <= hit.reference.start)
        .checked_sub(1)?;
    let first = hit
        .reference
        .start
        .saturating_sub(W as u64)
        .max(contigs[id].base_offset);
    let mut window = [0; PADDED];
    for (base, pos) in window.iter_mut().zip(first..hit.reference.end) {
        *base = convert(reference.base_at(pos).ok()?, ChemistryComparison::Dna);
    }
    let projected = (hit.reference.start - first) as isize - hit.read.start as isize;
    let mut padded = MaybeUninit::uninit();
    let band = Band::new(profile, &window, projected, &mut padded);
    scratch.reserve_exact((profile.len * WIDTH).saturating_sub(scratch.len()));
    scratch.resize(profile.len * WIDTH, 0);
    // A clipped query starts below row zero. The preceding row must stop
    // traceback even when this buffer still holds a previous alignment.
    if hit.read.start > 0 {
        let stop = hit.read.start * WIDTH;
        scratch[stop - WIDTH..stop].fill(0);
    }
    let end = band.fill::<true, true>(scratch, hit.read.clone(), last, hit.score);
    if i32::from(end.score) != hit.score {
        return None;
    }
    let trace = band.trace_from(scratch, end)?;
    let start = first + trace.reference.start as u64;
    debug_assert_eq!(trace.read, hit.read);
    debug_assert_ne!(start, hit.reference.start);
    Some(Hit {
        score: trace.score,
        read: trace.read,
        reference: start..hit.reference.end,
        ops: trace.ops,
    })
}

impl<'a> Band<'a> {
    /// The projection is the zero-based start of an ungapped query relative
    /// to the supplied (already converted) reference. It may be negative.
    fn new(
        profile: &'a Profile,
        reference: &'a [u8],
        projected: isize,
        padded: &'a mut MaybeUninit<[u8; PADDED]>,
    ) -> Self {
        // Screen and traceback use the same window. Materialize it only
        // when a contig boundary truncates the band.
        let origin = projected - W as isize;
        let len = profile.len + 2 * W;
        let skip = origin.min(0).unsigned_abs();
        let available = reference.get(origin.max(0) as usize..).unwrap_or_default();
        let reference = if skip == 0 && available.len() >= len {
            &available[..len]
        } else {
            let padded = padded.write([0; PADDED]);
            let n = len.saturating_sub(skip).min(available.len());
            if n != 0 {
                padded[skip..skip + n].copy_from_slice(&available[..n]);
            }
            &padded[..len]
        };
        Self {
            profile,
            reference,
            origin,
        }
    }

    pub(super) fn align(
        profile: &Profile,
        reference: &[u8],
        projected: isize,
        minimum: i32,
        scratch: &mut Vec<u8>,
    ) -> Option<Trace> {
        let mut padded = MaybeUninit::uninit();
        let band = Band::new(profile, reference, projected, &mut padded);
        let optimum = band.score();
        if optimum <= minimum {
            return None;
        }
        let trace = band.finish(optimum, scratch)?;
        debug_assert_eq!(trace.score, optimum);
        Some(trace)
    }

    #[inline]
    fn score(&self) -> i32 {
        #[cfg(target_arch = "x86_64")]
        if std::is_x86_feature_detected!("avx2") {
            // SAFETY: the CPU feature is checked at runtime.
            return i32::from(unsafe { self.avx2() });
        }
        i32::from(self.scalar::<false>(&mut []).score)
    }

    // d = reference offset - query offset - projected + W. Column WIDTH
    // is a permanent zero sentinel for an up transition at the right edge.
    fn scalar<const TRACE: bool>(&self, trace: &mut [u8]) -> End {
        self.fill::<TRACE, false>(trace, 0..self.profile.len, 0, 0)
    }

    fn fill<const TRACE: bool, const ALTERNATE: bool>(
        &self,
        trace: &mut [u8],
        rows: Range<usize>,
        last: usize,
        target: i32,
    ) -> End {
        let reference = self.reference;
        let mut h = [0i16; WIDTH + 1];
        let mut up = [0i16; WIDTH + 1];
        let mut best = End::default();
        for i in rows.clone() {
            let q = self.profile.q[W + i];
            let cost = i16::from(self.profile.costs[W + i]);
            let mut prev = 0;
            let mut left = 0;
            for d in 0..WIDTH {
                let r = reference[i + d];
                // In the second pass a path may start only in the first
                // row, on any diagonal except the original start (W).
                let diag = if ALTERNATE && h[d] == 0 && (i != rows.start || d == W) {
                    0
                } else {
                    h[d] + MATCH - if r & q != 0 { 0 } else { cost }
                };
                let u = h[d + 1] - OPEN;
                let ue = up[d + 1] - EXTEND;
                let l = prev - OPEN;
                let le = left - EXTEND;
                up[d] = 0.max(u).max(ue);
                left = 0.max(l).max(le);
                prev = diag.max(up[d]).max(left);
                if r == 0 {
                    prev = 0;
                    up[d] = 0;
                    left = 0;
                }
                h[d] = prev;
                if TRACE {
                    let index = i * WIDTH + d;
                    let mut code = if prev == 0 {
                        0
                    } else if prev == diag {
                        DIAG
                    } else if prev == up[d] {
                        UP
                    } else {
                        LEFT
                    };
                    if ue > u {
                        code |= UP_EXT;
                    }
                    if le > l {
                        code |= LEFT_EXT;
                    }
                    trace[index] = code;
                }
                if prev > best.score && (!ALTERNATE || (i + 1 == rows.end && d == last)) {
                    best = End {
                        score: prev,
                        i: i + 1,
                        d,
                    };
                }
            }
            if ALTERNATE {
                // The alternate start is fixed to the first row.
                // No restart is allowed and every remaining query
                // base can contribute at most one match.
                let need = (target - 2 * (rows.end - i - 1) as i32).max(1);
                if h.iter().all(|&score| i32::from(score) < need) {
                    return End::default();
                }
            }
        }
        best
    }

    /// A maximal local run on the nominated diagonal supplies the entire
    /// traceback if it achieves the screened optimum. This also preserves
    /// separate equal-scoring copies closer together than the band width.
    fn finish(&self, optimum: i32, scratch: &mut Vec<u8>) -> Option<Trace> {
        if optimum == 0 {
            return None;
        }
        let reference = self.reference;
        let mut score = 0;
        let mut start = 0;
        for (i, &q) in self.profile.bases().iter().enumerate() {
            let r = reference[W + i];
            let cost = if q & r != 0 {
                0
            } else {
                i32::from(self.profile.costs[W + i])
            };
            score += i32::from(MATCH) - cost;
            if r == 0 || score <= 0 {
                start = i + 1;
                score = 0;
            } else if score == optimum {
                let lo = (self.origin + (W + start) as isize) as usize;
                let length = i + 1 - start;
                return Some(Trace {
                    score,
                    read: start..i + 1,
                    reference: lo..lo + length,
                    ops: vec![AlignedOp::Match { certain: true }; length],
                });
            }
        }
        scratch.reserve_exact((self.profile.len * WIDTH).saturating_sub(scratch.len()));
        scratch.resize(self.profile.len * WIDTH, 0);
        #[cfg(target_arch = "x86_64")]
        if std::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 is available and the screen supplied the optimum.
            let end = unsafe { self.trace_avx2(scratch, optimum as i16) };
            return self.trace_from(scratch, end);
        }
        let end = self.scalar::<true>(scratch);
        self.trace_from(scratch, end)
    }

    fn trace_from(&self, scratch: &[u8], end: End) -> Option<Trace> {
        let End {
            score,
            mut i,
            mut d,
        } = end;
        if score == 0 {
            return None;
        }
        let r = |i: usize, d: usize| (self.origin + (i + d) as isize) as usize;
        let end = (i, r(i, d));
        let mut ops = Vec::with_capacity(i);
        let mut gap = 0;
        while i > 0 {
            let index = (i - 1) * WIDTH + d;
            let code = scratch[index];
            let step = if gap == 0 { code & 3 } else { gap };
            gap = 0;
            match step {
                DIAG => {
                    ops.push(AlignedOp::Match { certain: true });
                    i -= 1;
                }
                UP => {
                    ops.push(AlignedOp::Insertion);
                    if code & UP_EXT != 0 {
                        gap = UP;
                    }
                    i -= 1;
                    d += 1;
                }
                LEFT => {
                    ops.push(AlignedOp::Deletion);
                    if code & LEFT_EXT != 0 {
                        gap = LEFT;
                    }
                    d -= 1;
                }
                _ => break,
            }
        }
        ops.reverse();
        Some(Trace {
            score: i32::from(score),
            read: i..end.0,
            reference: r(i, d)..end.1,
            ops,
        })
    }

    /// Row order and the first lane reaching the screened maximum reproduce
    /// the scalar tie break. Horizontal gaps use a prefix maximum: reopening
    /// a gap from a left step always costs more than extending it.
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn trace_avx2(&self, trace: &mut [u8], optimum: i16) -> End {
        let reference = self.reference;
        use std::arch::x86_64::*;
        let zero = _mm256_setzero_si256();
        let splat = _mm256_set1_epi16;
        // Shift the previous row in registers. Loading at d+1 from
        // recently stored blocks would straddle two separate stores.
        let mut h = [zero; 3];
        let mut up = [zero; 3];
        let mut edge = 0;
        let shift = |a, b| _mm256_alignr_epi8::<2>(_mm256_permute2x128_si256::<0x21>(a, b), a);
        let sub = _mm256_subs_epu16;
        let max = _mm256_max_epi16;
        let gt = _mm256_cmpgt_epi16;
        let bit = |mask, flag: u8| _mm256_and_si256(mask, splat(i16::from(flag)));
        for (i, row) in trace.as_chunks_mut::<WIDTH>().0.iter_mut().enumerate() {
            let q = i16::from(self.profile.q[W + i]);
            let cost = i16::from(self.profile.costs[W + i]);
            h[2] = splat(edge);
            let mut carry = zero;
            for block in 0..2 {
                let d = block * 16;
                let bytes = &reference[i + d..i + d + 16];
                // SAFETY: the checked slice spans the entire unaligned load.
                let r = _mm256_cvtepu8_epi16(unsafe { _mm_loadu_si128(bytes.as_ptr().cast()) });
                let valid = gt(r, zero);
                let penalty = _mm256_and_si256(
                    _mm256_cmpeq_epi16(_mm256_and_si256(r, splat(q)), zero),
                    splat(cost),
                );
                let diag = sub(_mm256_add_epi16(h[block], splat(MATCH)), penalty);
                let u = sub(shift(h[block], h[block + 1]), splat(OPEN));
                let ue = sub(shift(up[block], up[block + 1]), splat(EXTEND));
                let vertical = _mm256_and_si256(valid, max(u, ue));
                up[block] = vertical;
                let base = _mm256_and_si256(valid, max(diag, vertical));

                // Gap open scores feed the following lane. Propagate the best
                // score within each half, then carry lane 7 into lanes 8..15.
                let opened = sub(base, splat(OPEN));
                let shifted = _mm256_alignr_epi8::<14>(
                    opened,
                    _mm256_permute2x128_si256::<0x08>(opened, opened),
                );
                let mut left = shifted;
                left = max(left, sub(_mm256_slli_si256::<2>(left), splat(EXTEND)));
                left = max(left, sub(_mm256_slli_si256::<4>(left), splat(2 * EXTEND)));
                left = max(left, sub(_mm256_slli_si256::<8>(left), splat(4 * EXTEND)));
                let bridge =
                    _mm256_permute2x128_si256::<0x08>(_mm256_shufflehi_epi16::<255>(left), left);
                let bridge = _mm256_shuffle_epi32::<255>(bridge);
                let decay = _mm256_setr_epi16(
                    0,
                    0,
                    0,
                    0,
                    0,
                    0,
                    0,
                    0,
                    EXTEND,
                    2 * EXTEND,
                    3 * EXTEND,
                    4 * EXTEND,
                    5 * EXTEND,
                    6 * EXTEND,
                    7 * EXTEND,
                    8 * EXTEND,
                );
                left = max(left, sub(bridge, decay));
                // Propagate the incoming gap only after computing the
                // local prefix. The two blocks can now run independently.
                let mut shifted = shifted;
                if block != 0 {
                    let last = _mm_srli_si128::<14>(_mm256_extracti128_si256::<1>(carry));
                    let distance =
                        _mm256_setr_epi16(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
                    let decay = _mm256_mullo_epi16(distance, splat(EXTEND));
                    left = max(left, sub(_mm256_broadcastw_epi16(last), decay));
                    // For the extension flag compare to opening at lane 15.
                    let prior = sub(h[0], splat(OPEN));
                    shifted = _mm256_alignr_epi8::<14>(
                        opened,
                        _mm256_permute2x128_si256::<0x03>(opened, prior),
                    );
                }
                carry = max(opened, sub(left, splat(EXTEND)));
                let score = _mm256_and_si256(valid, max(base, left));
                h[block] = score;

                let step = _mm256_blendv_epi8(
                    _mm256_blendv_epi8(splat(DIAG as i16), splat(UP as i16), gt(vertical, diag)),
                    splat(LEFT as i16),
                    gt(left, base),
                );
                let code = _mm256_or_si256(
                    _mm256_and_si256(step, gt(score, zero)),
                    _mm256_or_si256(bit(gt(ue, u), UP_EXT), bit(gt(left, shifted), LEFT_EXT)),
                );
                let packed = _mm_packus_epi16(
                    _mm256_castsi256_si128(code),
                    _mm256_extracti128_si256::<1>(code),
                );
                // SAFETY: the row contains 16 writable bytes at this offset.
                unsafe { _mm_storeu_si128(row[d..d + 16].as_mut_ptr().cast(), packed) };
                let hits = _mm256_movemask_epi8(_mm256_cmpeq_epi16(score, splat(optimum)));
                if hits != 0 {
                    return End {
                        score: optimum,
                        i: i + 1,
                        d: d + hits.trailing_zeros() as usize / 2,
                    };
                }
            }
            // No vertical predecessor at the right edge.
            let r = i16::from(reference[i + 32]);
            let diag = edge + MATCH - if q & r != 0 { 0 } else { cost };
            let carry = _mm256_extract_epi16::<15>(carry) as i16;
            edge = if r == 0 { 0 } else { diag.max(carry) };
            row[32] = if edge == 0 {
                0
            } else if diag >= carry {
                DIAG
            } else {
                LEFT | if carry > _mm256_extract_epi16::<15>(h[1]) as i16 - OPEN {
                    LEFT_EXT
                } else {
                    0
                }
            };
            if edge == optimum {
                return End {
                    score: optimum,
                    i: i + 1,
                    d: 32,
                };
            }
        }
        unreachable!("screened score must be attainable")
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn avx2(&self) -> i16 {
        use std::arch::x86_64::*;
        let zero = _mm256_setzero_si256();
        let open = _mm256_set1_epi16(OPEN);
        let extend = _mm256_set1_epi16(EXTEND);
        let reward = _mm256_set1_epi16(MATCH);
        let gap = |h, g| _mm256_max_epi16(_mm256_subs_epu16(h, open), _mm256_subs_epu16(g, extend));
        // VPALIGNR shifts each 128-bit half independently. Feed its other
        // operand the adjacent half, zero at the low edge, or cell 16 at
        // the high edge. In particular, lane 8 consumes lane 7 and vice versa.
        let up_shift = |v| _mm256_alignr_epi8::<14>(v, _mm256_permute2x128_si256::<0x08>(v, v));
        let left_shift = |v, edge| {
            let end = _mm256_srli_si256::<14>(edge);
            _mm256_alignr_epi8::<2>(_mm256_permute2x128_si256::<0x31>(v, end), v)
        };
        let load = |bytes: &[u8; PADDED], at: usize| {
            // SAFETY: the slice bounds check covers all 16 unaligned bytes.
            let p = bytes[at..at + W].as_ptr().cast();
            _mm256_cvtepu8_epi16(unsafe { _mm_loadu_si128(p) })
        };
        let reference = self.reference;
        let reverse = _mm_setr_epi8(15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0);
        let mut even = zero;
        let mut odd = zero;
        let mut odd_up = zero;
        let mut odd_left = zero;
        let mut edge = zero;
        let edge_mask = _mm256_setr_epi16(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1);
        let mut best = zero;
        let p = self.profile;
        // Lane x pairs padded query index a+x with forward reference
        // index a+W-x. The even diagonal has one more cell at x=W.
        for a in 0..p.len + W {
            // SAFETY: the slice contains all 16 bytes, including in the last window.
            let ptr = reference[a + 1..=a + W].as_ptr().cast();
            let bytes = unsafe { _mm_loadu_si128(ptr) };
            let r = _mm256_cvtepu8_epi16(_mm_shuffle_epi8(bytes, reverse));
            let step = |at, r, diag, up, left| {
                let q = load(&p.q, at);
                let penalties = load(&p.costs, at);
                let cost =
                    _mm256_and_si256(_mm256_cmpeq_epi16(_mm256_and_si256(q, r), zero), penalties);
                let valid = _mm256_cmpgt_epi16(_mm256_min_epi16(q, r), zero);
                let diag = _mm256_subs_epu16(_mm256_add_epi16(diag, reward), cost);
                let h = _mm256_max_epi16(diag, _mm256_max_epi16(up, left));
                (
                    _mm256_and_si256(h, valid),
                    _mm256_and_si256(up, valid),
                    _mm256_and_si256(left, valid),
                )
            };
            let up = gap(odd, odd_up);
            let (h, u, l) = step(a, r, even, up_shift(up), gap(odd, odd_left));
            even = h;
            // Cell W uses the last query lane of the odd step and
            // the preceding reference byte. Keep it in lane 15 beside
            // its up predecessor, with no scalar round trip or left gap.
            // SAFETY: the checked window above ends one byte farther.
            let tail = unsafe { _mm_loadu_si128(reference[a..a + W].as_ptr().cast()) };
            let tail = _mm256_cvtepu8_epi16(_mm_shuffle_epi8(tail, reverse));
            edge = step(a + 1, tail, edge, up, zero).0;
            (odd, odd_up, odd_left) = step(
                a + 1,
                r,
                odd,
                gap(h, u),
                left_shift(gap(h, l), _mm256_subs_epu16(edge, open)),
            );
            best = _mm256_max_epi16(
                _mm256_max_epi16(best, _mm256_and_si256(edge, edge_mask)),
                _mm256_max_epi16(even, odd),
            );
        }
        let mut lanes = [0i16; W];
        // SAFETY: lanes holds exactly one unaligned 256-bit vector.
        unsafe { _mm256_storeu_si256(lanes.as_mut_ptr().cast(), best) };
        lanes.into_iter().fold(0, i16::max)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mapper::engine::{Arm, GenomicOrientation};

    #[test]
    #[cfg(target_arch = "x86_64")]
    fn avx2_scores_match_scalar_for_every_length_and_truncated_window() {
        if !std::is_x86_feature_detected!("avx2") {
            return;
        }
        let mut state = 73u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 32) as usize
        };
        for n in 1..=MAX_BASES {
            let arm = Arm {
                orientation: GenomicOrientation::Forward,
                chemistry: [
                    ChemistryComparison::Dna,
                    ChemistryComparison::C2T,
                    ChemistryComparison::G2A,
                ][n % 3],
            };
            let raw: Vec<_> = (0..n).map(|_| b"ACGTN"[next() % 5]).collect();
            let costs: Vec<_> = (0..n).map(|_| (next() % 12 + 2) as u8).collect();
            let query = Prepared::new(arm, &raw, &costs, &std::array::from_fn(|i| i as u8));
            let profile = Profile::new(&query);
            let len = n + 2 * W;
            let reference: Vec<_> = (0..len)
                .map(|_| convert(b"ACGTN"[next() % 5], arm.chemistry))
                .collect();
            let start = 1 + next() % (len / 2);
            let end = 1 + next() % (len / 2);
            for (lo, hi) in [
                (0, 0),
                (start, 0),
                (0, end),
                (start, end),
                (len, 0),
                (0, len),
            ] {
                let mut padded = MaybeUninit::uninit();
                let band = Band::new(
                    &profile,
                    &reference[lo..len - hi],
                    W as isize - lo as isize,
                    &mut padded,
                );
                let expected = band.scalar::<false>(&mut []).score;
                // SAFETY: checked AVX2 support above.
                assert_eq!(unsafe { band.avx2() }, expected, "n={n}, lo={lo}, hi={hi}");
                assert_eq!(band.score(), i32::from(expected));
            }
        }
    }

    #[test]
    #[cfg(target_arch = "x86_64")]
    fn randomized_trace_matches_scalar_in_row_order() {
        if !std::is_x86_feature_detected!("avx2") {
            return;
        }
        let mut state = 41u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 32) as usize
        };
        let mut scalar = Vec::new();
        let mut simd = Vec::new();
        let rounds = if cfg!(debug_assertions) { 512 } else { 100_000 };
        for trial in 0..rounds {
            let n = next() % MAX_BASES + 1;
            let period = if trial % 5 == 0 { 2 } else { n };
            let raw: Vec<_> = (0..n)
                .map(|i| {
                    if period == 2 {
                        b"AC"[i % 2]
                    } else {
                        b"ACGTN"[next() % 5]
                    }
                })
                .collect();
            let costs: Vec<_> = (0..n)
                .map(|_| {
                    if next() % 16 == 0 {
                        255
                    } else {
                        (next() % 12) as u8
                    }
                })
                .collect();
            let arm = Arm {
                orientation: GenomicOrientation::Forward,
                chemistry: [
                    ChemistryComparison::Dna,
                    ChemistryComparison::C2T,
                    ChemistryComparison::G2A,
                ][trial % 3],
            };
            let query = Prepared::new(arm, &raw, &costs, &std::array::from_fn(|i| i as u8));
            let profile = Profile::new(&query);
            let mut reference: Vec<_> = raw.iter().map(|&b| convert(b, arm.chemistry)).collect();
            let at = next() % n;
            match trial % 4 {
                0 => reference.truncate(at),
                1 => reference
                    .splice(at..at, std::iter::repeat_n(1, next() % 18 + 1))
                    .for_each(drop),
                2 => {
                    reference.drain(at..(at + next() % 18 + 1).min(n));
                }
                _ => {
                    for base in &mut reference {
                        *base = [1, 2, 4, 8, 16, 3, 5][next() % 7];
                    }
                }
            }
            let shift = (next() % 41) as isize - 20;
            let mut padded = MaybeUninit::uninit();
            let band = Band::new(&profile, &reference, shift, &mut padded);
            scalar.resize(n * WIDTH, 0);
            simd.resize(n * WIDTH, 0);
            let end = band.scalar::<true>(&mut scalar);
            let optimum = end.score;
            let expected = band.trace_from(&scalar, end);
            if trial < 512 {
                let last = trial % WIDTH;
                let best = band.fill::<true, true>(&mut scalar, at..n, last, 0);
                for target in [i32::from(best.score), i32::from(optimum)] {
                    let pruned = band.fill::<true, true>(&mut simd, at..n, last, target);
                    if i32::from(best.score) >= target {
                        assert_eq!(pruned.score, best.score);
                    } else {
                        assert!(i32::from(pruned.score) < target);
                    }
                }
            }
            if optimum > 0 {
                // SAFETY: AVX2 checked above, optimum obtained from scalar DP.
                let actual = unsafe { band.trace_avx2(&mut simd, optimum) };
                assert_eq!(band.trace_from(&simd, actual), expected, "trial {trial}");
            }
        }
    }

    fn check(raw: &[u8], reference: &[u8], shift: isize, costs: &[u8]) -> Option<Trace> {
        let arm = Arm {
            orientation: GenomicOrientation::Forward,
            chemistry: ChemistryComparison::C2T,
        };
        let query = Prepared::new(arm, raw, costs, &std::array::from_fn(|i| i as u8));
        let profile = Profile::new(&query);
        let reference: Vec<_> = reference
            .iter()
            .map(|&b| convert(b, arm.chemistry))
            .collect();
        let mut padded = MaybeUninit::uninit();
        let band = Band::new(&profile, &reference, shift, &mut padded);
        let expected = band.scalar::<false>(&mut []).score;
        assert_eq!(
            band.score(),
            i32::from(expected),
            "n={}, m={}, shift={shift}",
            raw.len(),
            reference.len()
        );
        let mut scratch = vec![0; raw.len() * WIDTH];
        let end = band.scalar::<true>(&mut scratch);
        let trace = band.trace_from(&scratch, end);
        let mut scratch = Vec::new();
        let optimum = i32::from(expected);
        assert!(Band::align(&profile, &reference, shift, optimum, &mut scratch).is_none());
        let fast = Band::align(&profile, &reference, shift, optimum - 1, &mut scratch);
        assert_eq!(fast.as_ref().map_or(0, |t| t.score), i32::from(expected));
        assert_eq!(trace.as_ref().map_or(0, |t| t.score), i32::from(expected));
        for result in trace.iter().chain(&fast) {
            let (mut i, mut j) = (result.read.start, result.reference.start);
            let mut total = 0;
            let mut prev = None;
            for &op in &result.ops {
                assert!((j as isize - i as isize - shift).unsigned_abs() <= W);
                let gap = if Some(op) == prev { EXTEND } else { OPEN };
                match op {
                    AlignedOp::Match { .. } => {
                        total += MATCH;
                        if profile.bases()[i] & reference[j] == 0 {
                            total -= i16::from(costs[i]);
                        }
                        i += 1;
                        j += 1;
                    }
                    AlignedOp::Insertion => {
                        total -= gap;
                        i += 1;
                    }
                    AlignedOp::Deletion => {
                        total -= gap;
                        j += 1;
                    }
                }
                prev = Some(op);
            }
            assert_eq!((i, j), (result.read.end, result.reference.end));
            assert_eq!(total, expected);
        }
        trace
    }

    #[test]
    fn affine_ties_with_a_shared_end_recover_both_starts() {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("test.fa");
        let root = dir.path().join("ref");
        let prefix = b"CT".repeat(10);
        let suffix = b"AATGTCGGCGGGGGCATCTTTCCCGAGA";
        let mut genome = b">padding\nACGG\n>repeat\nCT".to_vec();
        genome.extend_from_slice(&prefix);
        genome.extend_from_slice(suffix);
        genome.extend_from_slice(b"\n>unique\nAA");
        genome.extend_from_slice(&prefix);
        genome.extend_from_slice(suffix);
        std::fs::write(&fasta, genome).unwrap();
        crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let raw = [prefix.as_slice(), b"N", suffix].concat();
        let mut costs = vec![8; raw.len()];
        costs[prefix.len()] = 2;
        let query = Prepared::new(
            Arm {
                orientation: GenomicOrientation::Forward,
                chemistry: ChemistryComparison::Dna,
            },
            &raw,
            &costs,
            &std::array::from_fn(|i| i as u8),
        );
        let mut ops = vec![AlignedOp::Match { certain: true }; raw.len()];
        ops[prefix.len()] = AlignedOp::Insertion;
        let mut insertion = Hit {
            score: 2 * (raw.len() as i32 - 1) - i32::from(OPEN),
            read: 0..raw.len(),
            reference: 6..6 + (raw.len() - 1) as u64,
            ops,
        };
        let profile = Profile::new(&query);
        let mut scratch = Vec::new();
        let deletion =
            alternate_start(&reference, &query, &insertion, &profile, &mut scratch).unwrap();
        assert_eq!(deletion.reference, 4..insertion.reference.end);
        assert!(deletion.ops.contains(&AlignedOp::Deletion));
        let recovered =
            alternate_start(&reference, &query, &deletion, &profile, &mut scratch).unwrap();
        assert_eq!(recovered, insertion);
        let clipped = [b"NNN".as_slice(), &raw].concat();
        let clipped_costs = [[8; 3].as_slice(), &costs].concat();
        let clipped_query = Prepared::new(
            query.arm,
            &clipped,
            &clipped_costs,
            &std::array::from_fn(|i| i as u8),
        );
        let mut clipped_hit = insertion.clone();
        clipped_hit.read = 3..clipped.len();
        let mut expected = deletion.clone();
        expected.read = clipped_hit.read.clone();
        scratch.resize(clipped.len() * WIDTH, DIAG);
        scratch.fill(DIAG);
        assert_eq!(
            alternate_start(
                &reference,
                &clipped_query,
                &clipped_hit,
                &Profile::new(&clipped_query),
                &mut scratch
            ),
            Some(expected)
        );
        let length = (raw.len() + 1) as u64;
        insertion.reference.start += length;
        insertion.reference.end += length;
        assert!(alternate_start(&reference, &query, &insertion, &profile, &mut scratch).is_none());
    }

    #[test]
    fn scalar_and_dispatched_scores_include_both_edges_and_exclude_escaped_paths() {
        for shift in [-16, -15, -2, -1, 0, 1, 2, 15, 16] {
            let result = check(&[b'T'; 150], &[b'C'; 150], shift, &[8; 150]).unwrap();
            assert_eq!(
                (result.score, result.read, result.reference),
                (300, 0..150, 0..150)
            );
        }
        for shift in [-17, 17] {
            assert!(check(b"A", b"A", shift, &[255]).is_none());
        }
        assert!(check(b"NNN", b"NNN", 0, &[3; 3]).is_none());
        let r = check(b"GGAAAAA", b"AAAAA", -2, &[8; 7]).unwrap();
        assert_eq!((r.read, r.reference), (2..7, 0..5));
    }

    #[test]
    fn scalar_and_dispatched_scores_match_for_affine_gaps_and_weighted_substitutions() {
        let raw = b"AAAAGGGGTTTTAAAAGGGGTTTT";
        let longer = b"AAAAGGGGTTTTGGGAAAAGGGGTTTT";
        let ins = check(longer, raw, 0, &[8; 27]).unwrap();
        let del = check(raw, longer, 0, &[8; 24]).unwrap();
        assert_eq!(ins.score, 48 - 8 - 2 * 2);
        assert_eq!(del.score, ins.score);
        assert!(ins.ops.contains(&AlignedOp::Insertion));
        assert!(del.ops.contains(&AlignedOp::Deletion));
        let mut changed = *raw;
        changed[10] = b'A';
        let mut costs = [8; 24];
        assert_eq!(check(&changed, raw, 0, &costs).unwrap().score, 40);
        costs[10] = 3;
        assert_eq!(check(&changed, raw, 0, &costs).unwrap().score, 45);
    }

    #[test]
    fn maximum_penalty_full_length_and_random_differential() {
        assert!(check(&[b'G'; MAX_BASES], &[b'A'; MAX_BASES], 0, &[255; MAX_BASES]).is_none());
        assert_eq!(
            check(&[b'G'; MAX_BASES], &[b'G'; MAX_BASES], 0, &[255; MAX_BASES])
                .unwrap()
                .score,
            MAX_BASES as i32 * i32::from(MATCH)
        );
        let mut state = 41u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 32) as usize
        };
        for _ in 0..300 {
            let n = next() % MAX_BASES + 1;
            let m = next() % (MAX_BASES + 2 * W) + 1;
            let shift = (next() % (m + n)) as isize - n as isize;
            let raw: Vec<_> = (0..n).map(|_| b"ACGTN"[next() % 5]).collect();
            let reference: Vec<_> = (0..m).map(|_| b"ACGTN"[next() % 5]).collect();
            let costs: Vec<_> = (0..n)
                .map(|_| {
                    if next() % 8 == 0 {
                        255
                    } else {
                        (next() % 10) as u8
                    }
                })
                .collect();
            check(&raw, &reference, shift, &costs);
        }
    }
    #[test]
    fn exhaustive_local_paths_agree_with_affine_alignment() {
        // Enumerate operation strings starting at every possible pair of
        // coordinates. A nonpositive prefix can always be discarded locally.
        fn extend(q: &[u8], r: &[u8], score: i32, gap: u8) -> i32 {
            if q.is_empty() || r.is_empty() {
                return score;
            }
            let mut best = score;
            for (op, a, b, delta) in [
                (0, 1, 1, if q[0] == r[0] { 2 } else { -6 }),
                (1, 1, 0, if gap == 1 { -2 } else { -8 }),
                (2, 0, 1, if gap == 2 { -2 } else { -8 }),
            ] {
                if score + delta > 0 {
                    best = best.max(extend(&q[a..], &r[b..], score + delta, op));
                }
            }
            best
        }
        let template = b"AGTGAATGGATA";
        for at in 0..=template.len() {
            for insert in [b"A".as_slice(), b"TT"] {
                let changed = [&template[..at], insert, &template[at..]].concat();
                for (q, r) in [
                    (template.as_slice(), changed.as_slice()),
                    (&changed, template),
                ] {
                    let mut best = 0;
                    for i in 0..q.len() {
                        for j in 0..r.len() {
                            best = best.max(extend(&q[i..], &r[j..], 0, 0));
                        }
                    }
                    assert_eq!(check(q, r, 0, &vec![8; q.len()]).unwrap().score, best);
                }
            }
        }
    }
}
