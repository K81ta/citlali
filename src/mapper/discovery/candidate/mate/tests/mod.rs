use super::*;

#[test]
fn packed_rescue_matches_exhaustive_diagonals() {
    let mut scratch = Scratch::default();
    for (partner, space) in SearchSpace::ALL.into_iter().enumerate() {
        let bases = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let mate = PackedQuery::new(space, bases);
        let k = if space == SearchSpace::Dna { 8 } else { 10 };
        for start in 0..16 {
            let mut reference = bases.repeat(4);
            for i in (start..reference.len()).step_by(13 + start) {
                reference[i] = b"TNMRACG"[i % 7];
            }
            let mut packed: Vec<_> = reference
                .as_chunks::<2>()
                .0
                .iter()
                .map(|pair| base_code(pair[0]).unwrap() << 4 | base_code(pair[1]).unwrap())
                .collect();
            packed.extend([0; 8]);
            let reference = &reference[start..reference.len() - start];
            let corridor = Corridor {
                packed: &packed,
                origin: start as u64,
                len: reference.len(),
            };
            let mut expected = Vec::new();
            for shift in -(bases.len() as isize)..reference.len() as isize {
                let mut local = Local {
                    length: bases.len(),
                    ..Local::default()
                };
                let mut run = 0;
                let mut seeded = false;
                for (q, &b) in bases.iter().enumerate() {
                    let Some(&r) = reference.get((shift + q as isize) as usize) else {
                        continue;
                    };
                    if space.digit(b) == space.digit(r) {
                        run += 1;
                        seeded |= run >= k;
                    } else {
                        run = 0;
                    }
                    let score = super::super::packed::base_score(space, b, r);
                    if score > 0 {
                        local.matches(q, 1, score);
                    } else if score < 0 {
                        local.mismatch(q);
                    }
                }
                if seeded && local.best.bits >= MIN_BITS {
                    expected.push((Reverse(local.best.bits), shift, local.best.run));
                }
            }
            expected.sort_unstable();
            let mut winners = Vec::new();
            for &(Reverse(bits), shift, run) in &expected {
                if bits + COMPETITIVE_BITS >= expected[0].0 .0
                    && winners
                        .iter()
                        .all(|&(_, s, _)| shift.abs_diff(s) > SearchPolicy::CORRIDOR_SLACK)
                {
                    winners.push((bits, shift, run));
                }
            }
            let (actual, more) = locate(&mut scratch, partner, &mate, &corridor, 2).unwrap();
            assert_eq!(more, winners.len() > 2);
            winners.truncate(2);
            assert_eq!(
                actual
                    .iter()
                    .map(|p| (p.bits, p.shift, (p.run.start as u32, p.run.end as u32)))
                    .collect::<Vec<_>>(),
                winners
            );
        }
    }
}

#[test]
fn symmetric_rescue_applies_final_floors_in_either_copy_order() {
    let bases = b"ACGAAGAGCGAAGCAGAG";
    let ordinary = PackedQuery::new(SearchSpace::C2t, bases);
    let symmetric = PackedQuery::new_symmetric(SearchSpace::C2t, bases);
    let weak = &b"ACGAAGAGTGAAGC"[..];
    let first = &b"ATGAAGAGTGAAGCAGAG"[..];
    let second = &b"ATGAAGAGCGAAGTAGAG"[..];
    for (copies, expected) in [
        ([weak, first, second], [(54, 33), (112, 33)]),
        ([first, second, weak], [(0, 33), (58, 33)]),
    ] {
        let reference = copies.join(&[b'N'; 40][..]);
        let mut packed: Vec<_> = reference
            .as_chunks::<2>()
            .0
            .iter()
            .map(|pair| base_code(pair[0]).unwrap() << 4 | base_code(pair[1]).unwrap())
            .collect();
        packed.extend([0; 8]);
        let corridor = Corridor {
            packed: &packed,
            origin: 0,
            len: reference.len(),
        };
        let (placements, dropped) = locate_with_mode(
            &mut Scratch::default(),
            0,
            &ordinary,
            Some(&symmetric),
            &corridor,
            2,
        )
        .unwrap();
        assert!(!dropped);
        assert_eq!(
            placements
                .iter()
                .map(|p| (p.shift, p.bits))
                .collect::<Vec<_>>(),
            expected
        );
    }
}

#[test]
fn symmetric_rescue_keeps_the_same_runs_in_either_copy_order() {
    let query = b"ACGATGATGACGACGATGACCACCGACC";
    let ordinary = PackedQuery::new(SearchSpace::C2t, query);
    let symmetric = PackedQuery::new_symmetric(SearchSpace::C2t, query);
    let a = b"ACGATGATGACGATGACG";
    let b = b"ATGATGATGATGATGATGATTATTGATT";
    let pad = [b'G'; 40];
    let locate_copies = |first: &[u8], second: &[u8]| {
        let reference = [&pad[..], first, &pad, second, &pad].concat();
        let mut packed: Vec<_> = reference
            .as_chunks::<2>()
            .0
            .iter()
            .map(|pair| base_code(pair[0]).unwrap() << 4 | base_code(pair[1]).unwrap())
            .collect();
        packed.extend([0; 8]);
        let corridor = Corridor {
            packed: &packed,
            origin: 0,
            len: reference.len(),
        };
        let (placements, dropped) = locate_with_mode(
            &mut Scratch::default(),
            0,
            &ordinary,
            Some(&symmetric),
            &corridor,
            2,
        )
        .unwrap();
        assert!(dropped);
        placements
            .iter()
            .map(|p| (p.run.clone(), p.bits))
            .collect::<Vec<_>>()
    };
    assert_eq!(locate_copies(a, b), locate_copies(b, a));
}
