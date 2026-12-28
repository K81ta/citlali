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

#[test]
fn converted_common_word_keeps_left_supported_hits_outside_the_right_prefix() {
    use super::{CanonicalReference, SearchIndex, SearchScratch};

    let word = "ACGTTGCAAGCTTAGC";
    for (space, middle) in [(SearchSpace::C2t, 'G'), (SearchSpace::G2a, 'C')] {
        // A and T sort on opposite sides of the requested right base.
        // The intact 20-base target ends just before that base.
        let query = format!("AAAA{word}{middle}");
        for (copies, sample, other, examined, unexamined, expected) in [
            // With one spare slot, the sampled copy ties the missed one.
            (7, 1, "AAAA", 8, 1, Some(27)),
            (8, 4, "TTTT", 8, 2, Some(5)),
            (10, 4, "TTTT", 4, 8, Some(5)),
            // The sole outside sample lands after the prefix.
            (10, 2, "TTTT", 2, 10, None),
        ] {
            let mut fasta = format!(">target\nNAAAA{word}A\n>other\nN{other}{word}T\n");
            for i in 0..copies {
                fasta.push_str(&format!(">r{i}\nNTTTT{word}{middle}\n"));
            }
            let temp = tempfile::tempdir().unwrap();
            let path = temp.path().join("r.fa");
            let artifact = temp.path().join("ref");
            std::fs::write(&path, fasta).unwrap();
            crate::reference::prepare_reference(&path, &artifact).unwrap();
            let reference = CanonicalReference::open(&artifact).unwrap();
            let index = SearchIndex::converted_for_test(&reference, space);
            assert_eq!((index.key_len(), index.stride()), (16, 5));
            let mut seen = false;
            index
                .matching_words(
                    &reference,
                    index
                        .word_query(query.as_bytes(), 8, false)
                        .with_sample(sample),
                    &mut SearchScratch::default(),
                    |matches| {
                        if matches.start == 4 {
                            seen = true;
                            assert_eq!(matches.occurrences, copies + 2);
                            assert_eq!(
                                (matches.examined, matches.unexamined()),
                                (examined, unexamined)
                            );
                            if let Some(global) = expected {
                                assert_eq!(matches.hits.len(), 1);
                                let hit = matches.hits[0];
                                assert_eq!(
                                    (hit.global, hit.left, hit.right, hit.score),
                                    (global, 4, 0, 4)
                                );
                            } else {
                                assert!(matches.hits.is_empty());
                            }
                        }
                        Ok(())
                    },
                )
                .unwrap();
            assert!(seen);
        }
    }
}
