use super::{narrow, Flanks, SearchSpace, WordQuery};

// A word of sixteen A with known A on each side. Keep the eighth
// digit a real base to exercise masking of the unused slots.
fn query(left: usize, right: usize) -> Flanks {
    let gaps = (u32::from(u8::MAX) << (24 + left)) | (u32::from(u8::MAX) >> right);
    Flanks::from_window(0, gaps, 16, 7)
}

#[test]
fn converted_flanks_cover_every_phase_and_stop_at_unknowns() {
    let bases = [b'A'; 20];
    for paired in [false, true] {
        let query = WordQuery::new(&bases, 256, 16, 5, SearchSpace::C2t, paired);
        assert_eq!((query.step, query.min_flank_score), (1, 4));
    }
    for phase in 0..5 {
        let left = (5 - phase) % 5;
        let right = 4 - left;
        let flanks = query(left, right);
        let hit = flanks.score(0, 13);
        assert_eq!(
            (hit.left, hit.right, hit.score),
            (left as u8, right as u8, 4)
        );
        assert_eq!(hit.mismatch_mask(16), 0);
        // Multiple errors just outside the intact run do not erase it.
        let outside =
            (0xffff_u32 << (2 * left) & 0xffff) | (0xffff_0000 >> (2 * right) & 0xffff_0000);
        assert_eq!(query(7, 7).score(outside, 13).score, 4);
        let last = if left > 0 {
            2 * (left - 1)
        } else {
            32 - 2 * right
        };
        assert!(flanks.score(3 << last, 13).score < 4);
    }
}

#[test]
fn converted_scoring_uses_both_full_flanks() {
    let flanks = query(7, 7);
    let perfect = flanks.score(0, 42);
    assert_eq!((perfect.left, perfect.right, perfect.score), (7, 7, 14));
    let hit = flanks.score(0x4000_0001, 42);
    assert_eq!((hit.left, hit.right, hit.score), (7, 7, 8));
    assert_eq!(hit.mismatch_mask(16), (1 << 23) | (1 << 6));
}

#[test]
fn converted_narrowing_uses_the_entire_known_right_prefix() {
    // Only the seventh right base distinguishes the best copy.
    let mut contexts = [1 << 18; 257];
    contexts[0] = 0;
    for (right, expected) in [(7, 0..1), (6, 0..257)] {
        let range = narrow(
            contexts.len(),
            |i| contexts[i],
            |_| {},
            query(7, right),
            256,
        );
        assert_eq!(range, expected);
    }
}
