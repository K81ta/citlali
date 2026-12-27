//! Filter compact postings by score. Only the scalar scorer constructs hits.
use super::{Flanks, WordHit, LEFT_SCORES, RIGHT_SCORES};
use crate::search::format::posting;
#[cfg(target_arch = "x86")]
use std::arch::x86::*;
#[cfg(target_arch = "x86_64")]
use std::arch::x86_64::*;

// Each byte holds four differences. The inner four bases contribute either
// their best prefix, or their total plus the best prefix of the outer four.
// Bias both alternatives by eight so even four errors fit an unsigned byte.
const fn tables() -> [[u8; 16]; 3] {
    let mut lut = [[0; 16]; 3];
    let mut i = 0;
    while i < 16 {
        lut[0][i] = LEFT_SCORES[i | 0xf0].value;
        lut[1][i] = RIGHT_SCORES[(i << 4) | 15].value;
        lut[2][i] = 12 - 3 * i.count_ones() as u8;
        i += 1;
    }
    lut
}

const LUT: [[u8; 16]; 3] = tables();
const SWAP: [u8; 16] = [1, 0, 3, 2, 5, 4, 7, 6, 9, 8, 11, 10, 13, 12, 15, 14];

fn vector(bytes: [u8; 16]) -> __m128i {
    // Both types are exactly 16 bytes and accept every bit pattern.
    unsafe { std::mem::transmute(bytes) }
}

impl Flanks {
    fn unknown(self) -> i32 {
        let bits = i32::from(self.left_unknown) | (i32::from(self.right_unknown) << 16);
        (bits | (bits << 4)) & 0x0f0f_0f0f
    }
}

#[target_feature(enable = "avx2")]
fn avx2(records: &[[u8; 8]; 8], query: Flanks, best: u8) -> u32 {
    // Both unaligned loads stay inside the eight complete records.
    let (a, b) = unsafe {
        let p = records.as_ptr();
        (
            _mm256_loadu_si256(p.cast()),
            _mm256_loadu_si256(p.add(4).cast()),
        )
    };
    let contexts = _mm256_shuffle_ps::<0xdd>(_mm256_castsi256_ps(a), _mm256_castsi256_ps(b));
    let contexts = _mm256_permute4x64_epi64::<0xd8>(_mm256_castps_si256(contexts));
    let x = _mm256_xor_si256(contexts, _mm256_set1_epi32(query.code as i32));
    let x = _mm256_and_si256(
        _mm256_or_si256(x, _mm256_srli_epi16::<1>(x)),
        _mm256_set1_epi8(0x55),
    );
    let x = _mm256_and_si256(
        _mm256_or_si256(x, _mm256_srli_epi16::<1>(x)),
        _mm256_set1_epi8(0x33),
    );
    let x = _mm256_and_si256(
        _mm256_or_si256(x, _mm256_srli_epi16::<2>(x)),
        _mm256_set1_epi8(15),
    );
    let x = _mm256_or_si256(x, _mm256_set1_epi32(query.unknown()));
    let broadcast = |v: [u8; 16]| _mm256_broadcastsi128_si256(vector(v));
    let lookup = |table| _mm256_shuffle_epi8(broadcast(table), x);
    let prefix = _mm256_blend_epi16::<0xaa>(lookup(LUT[0]), lookup(LUT[1]));
    let extended = _mm256_add_epi8(lookup(LUT[2]), _mm256_shuffle_epi8(prefix, broadcast(SWAP)));
    let sides = _mm256_max_epu8(_mm256_add_epi8(prefix, _mm256_set1_epi8(8)), extended);
    // The two inner bytes are at opposite ends of each 32-bit lane.
    let score = _mm256_add_epi8(sides, _mm256_slli_epi32::<24>(sides));
    let pass = _mm256_cmpgt_epi8(score, _mm256_set1_epi8((best + 15) as i8));
    _mm256_movemask_ps(_mm256_castsi256_ps(pass)) as u32
}

#[target_feature(enable = "ssse3")]
fn ssse3(records: &[[u8; 8]; 4], query: Flanks, best: u8) -> u32 {
    // Both unaligned loads stay inside the four complete records.
    let (a, b) = unsafe {
        let p = records.as_ptr();
        (_mm_loadu_si128(p.cast()), _mm_loadu_si128(p.add(2).cast()))
    };
    let contexts = _mm_shuffle_ps::<0xdd>(_mm_castsi128_ps(a), _mm_castsi128_ps(b));
    let x = _mm_xor_si128(
        _mm_castps_si128(contexts),
        _mm_set1_epi32(query.code as i32),
    );
    let x = _mm_and_si128(_mm_or_si128(x, _mm_srli_epi16::<1>(x)), _mm_set1_epi8(0x55));
    let x = _mm_and_si128(_mm_or_si128(x, _mm_srli_epi16::<1>(x)), _mm_set1_epi8(0x33));
    let x = _mm_and_si128(_mm_or_si128(x, _mm_srli_epi16::<2>(x)), _mm_set1_epi8(15));
    let x = _mm_or_si128(x, _mm_set1_epi32(query.unknown()));
    let lookup = |table: [u8; 16]| _mm_shuffle_epi8(vector(table), x);
    let left = _mm_set1_epi32(0xffff);
    let prefix = _mm_or_si128(
        _mm_and_si128(left, lookup(LUT[0])),
        _mm_andnot_si128(left, lookup(LUT[1])),
    );
    let extended = _mm_add_epi8(lookup(LUT[2]), _mm_shuffle_epi8(prefix, vector(SWAP)));
    let sides = _mm_max_epu8(_mm_add_epi8(prefix, _mm_set1_epi8(8)), extended);
    let score = _mm_add_epi8(sides, _mm_slli_epi32::<24>(sides));
    let pass = _mm_cmpgt_epi8(score, _mm_set1_epi8((best + 15) as i8));
    _mm_movemask_ps(_mm_castsi128_ps(pass)) as u32
}

#[inline(always)]
fn scan<const N: usize>(
    records: &[[u8; 8]],
    query: Flanks,
    mut best: u8,
    hits: &mut Vec<WordHit>,
    mask: impl Fn(&[[u8; 8]; N], Flanks, u8) -> u32,
) {
    // A lane can raise the threshold within its chunk. Recheck survivors
    // in increasing order, including ties spanning chunk and tail boundaries.
    let (chunks, tail) = records.as_chunks::<N>();
    let visit = |record: &[u8; 8], best: &mut u8, hits: &mut Vec<WordHit>| {
        let (context, global) = posting(record, 4);
        let hit = query.score(context, global);
        if hit.score >= *best {
            if hit.score > *best {
                *best = hit.score;
                hits.clear();
            }
            hits.push(hit);
        }
    };
    for chunk in chunks {
        let mut keep = mask(chunk, query, best);
        while keep != 0 {
            visit(&chunk[keep.trailing_zeros() as usize], &mut best, hits);
            keep &= keep - 1;
        }
    }
    for record in tail {
        visit(record, &mut best, hits);
    }
}

#[target_feature(enable = "avx2")]
unsafe fn scan_avx2(records: &[[u8; 8]], query: Flanks, best: u8, hits: &mut Vec<WordHit>) {
    scan(records, query, best, hits, |r, q, b| avx2(r, q, b));
}

#[target_feature(enable = "ssse3")]
unsafe fn scan_ssse3(records: &[[u8; 8]], query: Flanks, best: u8, hits: &mut Vec<WordHit>) {
    scan(records, query, best, hits, |r, q, b| ssse3(r, q, b));
}

pub(super) fn rank(
    records: &[[u8; 8]],
    query: Flanks,
    best: usize,
    hits: &mut Vec<WordHit>,
) -> bool {
    // Any threshold above the combined flank length rejects every posting.
    let best = best.min(17) as u8;
    // Each kernel uses only features checked here.
    if is_x86_feature_detected!("avx2") {
        unsafe { scan_avx2(records, query, best, hits) };
    } else if is_x86_feature_detected!("ssse3") {
        unsafe { scan_ssse3(records, query, best, hits) };
    } else {
        return false;
    }
    true
}

#[cfg(test)]
mod tests;
