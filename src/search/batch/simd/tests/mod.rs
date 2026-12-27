use super::*;

fn record(i: u32, context: u32) -> [u8; 8] {
    (u64::from(context) << 32 | u64::from(i)).to_le_bytes()
}

#[test]
fn every_flank_error_and_unknown_pattern_matches_scalar_thresholds() {
    let code = 0xb16f_4e23;
    for mask in 0..=u16::MAX {
        let spread = (0..16).fold(0_u32, |x, i| x | u32::from(mask >> i & 1) << (2 * i));
        for unknown in [0, mask, mask.rotate_left(5)] {
            let query = Flanks {
                code,
                left_unknown: unknown as u8,
                right_unknown: (unknown >> 8) as u8,
            };
            let records = [
                spread,
                spread * 2,
                spread * 3,
                0,
                !spread,
                spread.reverse_bits(),
                u32::MAX,
                spread.rotate_left(10),
            ]
            .map(|diff| record(42, code ^ diff));
            let scores = records.map(|r| query.score(posting(&r, 4).0, 42).score);
            for best in 0..=17 {
                let expected = scores
                    .iter()
                    .rev()
                    .fold(0, |bits, &s| bits * 2 + u32::from(s >= best));
                if is_x86_feature_detected!("avx2") {
                    assert_eq!(unsafe { avx2(&records, query, best) }, expected);
                }
                if is_x86_feature_detected!("ssse3") {
                    for (i, group) in records.as_chunks::<4>().0.iter().enumerate() {
                        assert_eq!(
                            unsafe { ssse3(group, query, best) },
                            (expected >> (4 * i)) & 15
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn ordered_ties_match_scalar_at_every_length_and_alignment() {
    let query = Flanks {
        code: 0xaaaa_5555,
        left_unknown: 0x40,
        right_unknown: 2,
    };
    let mut bytes = [0_u8; 256 * 8 + 31];
    let mut hits = Vec::with_capacity(256);
    for offset in 0..32 {
        let records = bytes[offset..].as_chunks_mut::<8>().0;
        for (i, r) in records.iter_mut().enumerate() {
            let diff = match i % 23 {
                7 | 8 | 19 => 0,
                _ => (i as u32 + 1).wrapping_mul(0x9e37_79b9),
            };
            *r = record(i as u32, query.code ^ diff);
        }
        for len in 0..=256 {
            let slice = &records[..len];
            let best = (len % 17) as u8;
            let mut expected: Vec<_> = slice
                .iter()
                .map(|r| {
                    let (c, g) = posting(r, 4);
                    query.score(c, g)
                })
                .collect();
            let top = expected.iter().map(|hit| hit.score).fold(best, u8::max);
            expected.retain(|hit| hit.score == top);
            let mut check = |kernel: unsafe fn(&[[u8; 8]], Flanks, u8, &mut Vec<WordHit>)| {
                hits.clear();
                // Callers check the kernel's instruction set.
                unsafe { kernel(slice, query, best, &mut hits) };
                assert_eq!(hits, expected, "length {len}, offset {offset}");
            };
            if is_x86_feature_detected!("avx2") {
                check(scan_avx2);
            }
            if is_x86_feature_detected!("ssse3") {
                check(scan_ssse3);
            }
        }
    }
}
