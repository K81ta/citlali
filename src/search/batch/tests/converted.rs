use super::{narrow, Flanks, WordQuery};

// A word of sixteen A with known A on each side. Keep the eighth
// digit a real base to exercise masking of the unused slots.
fn query(left: usize, right: usize) -> Flanks {
    let gaps = (u32::from(u8::MAX) << (24 + left)) | (u32::from(u8::MAX) >> right);
    Flanks::from_window(0, gaps, 16, 7)
}

#[test]
fn converted_rescues_cover_every_phase_and_stop_at_unknowns() {
    let bases = [b'A'; 20];
    for paired in [false, true] {
        let query = WordQuery::new(&bases, 256, 16, 5, paired);
        assert_eq!(query.step, 1);
    }
    for phase in 0..5 {
        let left = (5 - phase) % 5;
        let right = 4 - left;
        let flanks = query(left, right);
        let hit = flanks.converted_hit(0, 13).unwrap();
        assert_eq!(
            (hit.left, hit.right, hit.score),
            (left as u8, right as u8, 4)
        );
        assert_eq!(hit.mismatch_mask(16), 0);
        // Multiple errors just outside the intact run do not erase it.
        let outside =
            (0xffff_u32 << (2 * left) & 0xffff) | (0xffff_0000 >> (2 * right) & 0xffff_0000);
        assert_eq!(query(7, 7).converted_hit(outside, 13).unwrap().score, 4);
        let last = if left > 0 {
            2 * (left - 1)
        } else {
            32 - 2 * right
        };
        assert!(flanks.converted_hit(3 << last, 13).is_none());
    }
}

#[test]
fn strong_hits_allow_one_substitution_but_no_padding_on_either_side() {
    for left in 3..=7 {
        let right = 10 - left;
        let flanks = query(left, right);
        let perfect = flanks.converted_hit(0, 42).unwrap();
        assert_eq!(
            (perfect.left, perfect.right, perfect.score),
            (left as u8, right as u8, 10)
        );
        for i in 0..10 {
            let (shift, bit) = if i < left {
                (2 * i, right + 16 + i)
            } else {
                (30 - 2 * (i - left), 9 - i)
            };
            let hit = flanks.converted_hit(1 << shift, 42).unwrap();
            assert_eq!(
                (hit.left, hit.right, hit.score),
                (left as u8, right as u8, 7)
            );
            assert_eq!(hit.mismatch_mask(16), 1 << bit);
            let padded = flanks.converted_hit(3 << shift, 42);
            assert!(padded.is_none_or(|h| h.left + h.right < 10 && h.mismatch_mask(16) == 0));
        }
    }
    // Both sides break immediately, and neither substitution can be ignored.
    assert!(query(7, 7).converted_hit(0x4000_0001, 42).is_none());
}

#[test]
fn right_narrowing_preserves_left_rescues_and_first_base_substitutions() {
    let contexts = [0, 0, 0, 0x4000_0000];
    for left in 0..=7 {
        let flanks = query(left, 7);
        let range = narrow(
            contexts.len(),
            |i| contexts[i],
            |_| {},
            flanks.rescue_prefix(),
            1,
        );
        assert_eq!(range, if left < 3 { 0..3 } else { 0..4 });
        for (i, &context) in contexts.iter().enumerate() {
            if flanks.converted_hit(context, 0).is_some() {
                assert!(range.contains(&i));
            }
        }
    }
}

#[test]
fn converted_ranking_keeps_rescues_after_strong_hits_within_the_sample() {
    use super::super::{CanonicalReference, ContigCursor, Lookup, SearchIndex, SearchSpace};

    // Borrow a real small bucket. Its decoded flanks and the posting
    // iterator are identical to those in a full 16-mer directory.
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("r.fa");
    let artifact = dir.path().join("ref");
    std::fs::write(
        &path,
        b">rescue\nAAAAGGGGGGGG\n>substitution\nAAAAAGGGGGGGGCAAAA\n>perfect\nAAAAAGGGGGGGGAAAAA\n",
    )
    .unwrap();
    crate::reference::prepare_reference(&path, &artifact).unwrap();
    let reference = CanonicalReference::open(&artifact).unwrap();
    let space = SearchSpace::C2t;
    let index = SearchIndex::open(&artifact, space, &reference).unwrap();
    let bucket = index.bucket(3u32.pow(index.key_len() as u32) - 1);
    assert_eq!(bucket.len(), 3);
    let mut lookup = Lookup {
        reference: &reference,
        space,
        letters: &[],
        start: 5,
        k: 16,
        flanks: query(5, 5),
        min_flank_score: 4,
        bucket,
        range: 0..bucket.len(),
        examined: bucket.len(),
    };
    let mut hits = Vec::new();
    let mut cursor = ContigCursor::new(&reference);
    lookup.best_hits(&mut cursor, &mut hits).unwrap();
    assert_eq!(
        hits.iter().map(|hit| hit.score).collect::<Vec<_>>(),
        [10, 7, 4]
    );
    for examined in 0..3 {
        lookup.examined = examined;
        lookup.best_hits(&mut cursor, &mut hits).unwrap();
        assert_eq!(hits.len(), examined);
    }
}
