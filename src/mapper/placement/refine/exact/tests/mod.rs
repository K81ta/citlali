use super::*;

const POLICY: WholeFragmentScorePolicy = WholeFragmentScorePolicy {
    substitution_cost: 5 << 32,
    gap_open_cost: 7 << 32,
    gap_extend_cost: 1 << 30,
    segment_open_cost: 12 << 32,
};

fn compare(
    scratch: &mut RefinementScratch,
    rows: &[[i64; 5]],
    classes: &[u8],
    band: (usize, usize),
    policy: WholeFragmentScorePolicy,
    vectorized: bool,
) {
    let m = classes.len();
    let class = |j: usize| usize::from(classes[j]);
    let expected = scalar_score(scratch, rows, m, class, band, policy);
    let sse = simd::score::<false>(scratch, rows, m, class, band, policy);
    let native = simd::score::<true>(scratch, rows, m, class, band, policy);
    for actual in [sse, native] {
        assert_eq!(
            actual,
            vectorized.then_some(expected),
            "n={}, m={m}, band={band:?}",
            rows.len()
        );
    }
    if !vectorized {
        assert_eq!(
            affine_score(scratch, rows, m, class, band, policy),
            expected
        );
    }
}

#[test]
fn affine_scores_match_for_random_bands_and_scratch_reuse() {
    let mut scratch = RefinementScratch::new(256);
    let mut state = 0x533b_f846_09a2_515d_u64;
    let mut random = |n: u64| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 8) % n
    };
    for trial in 0..2048 {
        let n = 2 + random(80) as usize;
        let m = 5 + random(96) as usize;
        let rows: Vec<_> = (0..n)
            .map(|_| [0; 5].map(|_| random(7 << 32) as i64 - (5 << 32)))
            .collect();
        let classes: Vec<_> = (0..m).map(|_| random(5) as u8).collect();
        let extra = match trial % 4 {
            0 => 0,
            1 => n.min(m),
            _ => random(16) as usize,
        };
        let band = (n.saturating_sub(m) + extra, m.saturating_sub(n) + extra);
        let open = random(9 << 32) + 1;
        let policy = WholeFragmentScorePolicy {
            gap_open_cost: open,
            gap_extend_cost: random(open) + 1,
            ..POLICY
        };
        compare(&mut scratch, &rows, &classes, band, policy, true);
    }
}

#[test]
fn affine_scores_keep_ties_low_bits_and_long_gap_extensions() {
    let mut scratch = RefinementScratch::default();
    let linear = WholeFragmentScorePolicy {
        gap_open_cost: POLICY.gap_extend_cost,
        ..POLICY
    };
    for n in [2_usize, 5, 6, 7, 8, 151, 255] {
        for m in [5, 6, 7, 8, 151, 255] {
            let classes: Vec<_> = (0..m).map(|j| (j % 5) as u8).collect();
            for policy in [linear, POLICY] {
                let rows = vec![[1, -1, 0, 1 << 32, (1 << 32) + 1]; n];
                compare(&mut scratch, &rows, &classes, (n, m), policy, true);
                compare(
                    &mut scratch,
                    &vec![[0; 5]; n],
                    &classes,
                    (n.saturating_sub(m), m.saturating_sub(n)),
                    policy,
                    true,
                );
            }
        }
    }
}

#[test]
fn affine_scores_fall_back_at_the_range_boundary_and_on_tiny_spans() {
    let mut scratch = RefinementScratch::default();
    for n in 1..5 {
        compare(
            &mut scratch,
            &vec![[1; 5]; n],
            &vec![0; n],
            (n, n),
            POLICY,
            false,
        );
    }
    let limit = (1 << 58) / 16;
    for value in [limit, -limit, limit + 1, -limit - 1] {
        compare(
            &mut scratch,
            &[[value; 5]; 8],
            &[0; 8],
            (8, 8),
            POLICY,
            value.abs() <= limit,
        );
    }
    let expensive = WholeFragmentScorePolicy {
        gap_open_cost: limit as u64 + 1,
        ..POLICY
    };
    compare(
        &mut scratch,
        &[[1; 5]; 8],
        &[0; 8],
        (8, 8),
        expensive,
        false,
    );
}
