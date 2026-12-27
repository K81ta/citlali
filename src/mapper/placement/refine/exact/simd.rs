//! Horizontal prefix maxima for exact Q32 scoring.
use super::*;
use std::arch::x86_64::*;

// SSE2 and AVX2 lack signed i64 max. Bias integer scores into positive,
// normal binary64 bit patterns, whose ordering is the integer ordering.
// Only MAXPD sees these bits as doubles. All arithmetic stays in i64.
const ZERO: i64 = 1 << 62;
const DEAD: i64 = ZERO + UNREACHABLE;

pub(super) fn score<const AVX2: bool>(
    scratch: &mut RefinementScratch,
    rows: &[[i64; 5]],
    m: usize,
    class: impl Fn(usize) -> usize,
    band: (usize, usize),
    policy: WholeFragmentScorePolicy,
) -> Option<i64> {
    let n = rows.len();
    // Even with the column offset, each step contributes at most twice
    // this limit. Both live and dead paths stay within 2^59 of their origin.
    let limit = (1_i64 << 58) / (n + m) as i64;
    if m < 5
        || n < 2
        || policy.gap_open_cost > limit as u64
        || policy.gap_extend_cost > policy.gap_open_cost
        || rows
            .iter()
            .flatten()
            .any(|&v| v.unsigned_abs() > limit as u64)
    {
        return None;
    }
    // Reuse the scalar rows for three score arrays and the class indices.
    // The extra three columns allow a full vector at the right boundary.
    let stride = m + 4;
    scratch.previous.resize(m + 1, [DEAD; 3]);
    scratch.current.resize(m + 1, [DEAD; 3]);
    let (prev, next) = scratch.previous.as_flattened_mut().split_at_mut(stride);
    let (ins, indices) = scratch.current.as_flattened_mut().split_at_mut(stride);
    next[..stride].fill(DEAD);
    prev.fill(DEAD);
    prev[0] = ZERO;
    ins.fill(DEAD);
    let avx = AVX2 && is_x86_feature_detected!("avx2");
    let final_score = rows[n - 1][class(m - 1)];
    // AVX2 permutes pairs of 32-bit halves, one pair per class.
    // All bits set selects the unresolved class in the following blend.
    for (j, index) in indices[..m].iter_mut().enumerate() {
        let c = class(j) as i64;
        *index = match (avx, c) {
            (false, _) => c,
            (true, 4) => -1,
            (true, _) => ((2 * c + 1) << 32) | (2 * c),
        };
    }
    indices[m..stride].fill(if avx { -1 } else { 0 });
    let work = Work {
        prev,
        next,
        ins,
        indices: &indices[..m + 3],
    };
    let score = if avx {
        // SAFETY: AVX2 support was checked on this CPU.
        unsafe { avx2(work, rows, band, policy) }
    } else {
        // SAFETY: SSE2 is part of the x86-64 baseline.
        unsafe { sse2(work, rows, band, policy) }
    };
    Some(score + final_score)
}

struct Work<'a> {
    prev: &'a mut [i64],
    next: &'a mut [i64],
    ins: &'a mut [i64],
    indices: &'a [i64],
}

// Add j * extend to column j. Extending a deletion now costs zero, so
// the best deletion is the running maximum of the non-deletion scores
// minus (open - extend). Including the current cell in that maximum is
// harmless because open >= extend.
#[inline(always)]
fn kernel<const L: usize>(
    work: Work<'_>,
    rows: &[[i64; 5]],
    band: (usize, usize),
    policy: WholeFragmentScorePolicy,
    max: impl Fn([i64; L], [i64; L]) -> [i64; L],
    lookup: impl Fn(&[i64; 5], [i64; L]) -> [i64; L],
) -> i64 {
    let Work {
        mut prev,
        mut next,
        ins,
        indices,
    } = work;
    let (insertions, deletions) = band;
    let m = indices.len() - 3;
    let extend = policy.gap_extend_cost as i64;
    let open = policy.gap_open_cost as i64;
    for (q, row) in rows[..rows.len() - 1].iter().enumerate() {
        let begin = q.saturating_sub(insertions);
        let end = (q + 1 + deletions).min(m);
        next[begin] = DEAD;
        let values = row.map(|v| v + extend);
        let mut carry = [DEAD; L];
        // Round the active width up to whole vectors. Only the suffix
        // is padding, so the prefix maximum never carries it into the band.
        let read = begin..end + L - 1;
        let write = begin + 1..end + L;
        let diag = prev[read.clone()].as_chunks::<L>().0;
        let classes = indices[read].as_chunks::<L>().0;
        let gaps = ins[write.clone()].as_chunks_mut::<L>().0;
        let scores = next[write].as_chunks_mut::<L>().0;
        for (((diagonal, classes), gap), score) in diag.iter().zip(classes).zip(gaps).zip(scores) {
            let emission = lookup(&values, *classes);
            let best = max(std::array::from_fn(|k| diagonal[k] + emission[k]), *gap);
            let mut prefix = max(best, std::array::from_fn(|k| best[k.saturating_sub(1)]));
            if L == 4 {
                prefix = max(prefix, std::array::from_fn(|k| prefix[k.saturating_sub(2)]));
            }
            let deleted = max(carry, prefix.map(|v| v - (open - extend)));
            carry = [deleted[L - 1]; L];
            *score = max(best, deleted);
            *gap = max(score.map(|v| v - open), gap.map(|v| v - extend));
        }
        // The next band can grow by one column. Discard its padded gap.
        ins[end + 1] = DEAD;
        std::mem::swap(&mut prev, &mut next);
    }
    prev[m - 1] - ZERO - (m - 1) as i64 * extend
}

#[target_feature(enable = "sse2")]
fn sse2(
    work: Work<'_>,
    rows: &[[i64; 5]],
    band: (usize, usize),
    policy: WholeFragmentScorePolicy,
) -> i64 {
    // SAFETY: the vector and array have identical size and allow all bit patterns.
    let max = |a: [i64; 2], b: [i64; 2]| unsafe {
        let bits = |v| std::mem::transmute::<[i64; 2], __m128d>(v);
        std::mem::transmute::<__m128d, [i64; 2]>(_mm_max_pd(bits(a), bits(b)))
    };
    kernel(work, rows, band, policy, max, |values, idx| {
        idx.map(|i| values[i as usize])
    })
}

#[target_feature(enable = "avx2")]
fn avx2(
    work: Work<'_>,
    rows: &[[i64; 5]],
    band: (usize, usize),
    policy: WholeFragmentScorePolicy,
) -> i64 {
    // SAFETY: each cast preserves all four lanes. The unaligned load
    // reads only the first four entries of the five-element row.
    unsafe {
        let bits = |v| std::mem::transmute::<[i64; 4], __m256i>(v);
        let lanes = |v| std::mem::transmute::<__m256i, [i64; 4]>(v);
        let max = |a, b| {
            lanes(_mm256_castpd_si256(_mm256_max_pd(
                _mm256_castsi256_pd(bits(a)),
                _mm256_castsi256_pd(bits(b)),
            )))
        };
        kernel(work, rows, band, policy, max, |values, idx| {
            let bases = _mm256_loadu_si256(values.as_ptr().cast());
            let emission = _mm256_permutevar8x32_epi32(bases, bits(idx));
            lanes(_mm256_blendv_epi8(
                emission,
                _mm256_set1_epi64x(values[4]),
                bits(idx),
            ))
        })
    }
}
