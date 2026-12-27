use super::{narrow, narrow_by_base, Flanks};

#[test]
fn exhaustive_small_prefix_ranges() {
    // Every sorted multiset of up to seven postings from eight contexts.
    // Include empty prefixes, ties, missing targets, and both bucket edges.
    fn check(contexts: &mut Vec<u32>, first: u32) {
        let len = contexts.len();
        for code in (0..8).map(|i| i << 29) {
            for right in 0..=3 {
                let flanks = Flanks {
                    code,
                    left_unknown: 0,
                    right_unknown: u8::MAX >> right,
                };
                for limit in 0..=len {
                    let range = narrow(len, |i| contexts[i], |i| assert!(i < len), flanks, limit);
                    assert_eq!(
                        range,
                        narrow_by_base(contexts, code, right, limit),
                        "{contexts:x?} code={code:x} right={right} limit={limit}",
                    );
                }
            }
        }
        if len < 7 {
            for i in first..8 {
                contexts.push(i << 29);
                check(contexts, i);
                contexts.pop();
            }
        }
    }
    check(&mut Vec::new(), 0);
}
