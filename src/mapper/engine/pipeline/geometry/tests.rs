use super::*;
use crate::fragment_record::ChemistryComparison::{Dna, C2T, G2A};

// The oracle works in reference order and never calls the production
// column scorer. Each mate has its own retained interval. A common
// insertion consumes both observations, a deletion consumes neither,
// and a junction can omit arbitrary interior observations.
#[test]
fn every_toy_overlap_is_bounded_including_independent_terminal_clips() {
    let mut counts = [0u64; 4];
    for (mode, forward, reverse) in [
        (AnalysisMode::Dna, Dna, Dna),
        (AnalysisMode::MethDirectional, C2T, G2A),
        (AnalysisMode::MethPbat, G2A, C2T),
        (AnalysisMode::Meth, C2T, G2A),
        (AnalysisMode::Meth, G2A, C2T),
    ] {
        for (strand, chem) in [forward, reverse].into_iter().enumerate() {
            for (left, right) in [(b"ACGN", b"GTAR"), (b"CTGA", b"TCAG"), (b"YRGA", b"TAAC")] {
                let oriented = |b| {
                    if strand == 0 {
                        b
                    } else {
                        crate::output::complement_base(b)
                    }
                };
                for k in 1..=4 {
                    let a: Vec<_> = left[4 - k..]
                        .iter()
                        .enumerate()
                        .map(|(i, &b)| Observation::new(b, [31, 22, 15, 35][i], mode))
                        .collect();
                    let b: Vec<_> = right[..k]
                        .iter()
                        .enumerate()
                        .map(|(i, &b)| Observation::new(b, [25, 33, 30, 8][i], mode))
                        .collect();
                    let all = (1usize << k) - 1;
                    let interval = |v: usize| {
                        (v >> v.trailing_zeros()).is_power_of_two()
                            || ((v >> v.trailing_zeros()) + 1).is_power_of_two()
                    };
                    for word in 0..6usize.pow(k as u32) {
                        let base = |i| b"ACGTNR"[word / 6usize.pow(i as u32) % 6];
                        let reference: Vec<_> = (0..k).map(base).collect();
                        let mut costs = [[[0; 3]; 4]; 4];
                        for i in 0..k {
                            let j = if strand == 0 { i } else { k - i - 1 };
                            let r = reference[j];
                            let mut allowed = if matches!(r, b'A' | b'C' | b'G' | b'T') {
                                verify::accepted(r, chem)
                            } else {
                                0
                            };
                            if mode == AnalysisMode::Meth {
                                if r == b'C' && reference.get(j + 1) == Some(&b'G') {
                                    allowed |= 8;
                                }
                                if r == b'G' && j != 0 && reference[j - 1] == b'C' {
                                    allowed |= 1;
                                }
                            }
                            let penalty = |mask, x: u8, p| {
                                if verify::accepted(oriented(x), chem) & mask == 0 {
                                    p
                                } else {
                                    0
                                }
                            };
                            let l = |mask| penalty(mask, left[4 - k + i], a[i].cost);
                            let r = |mask| penalty(mask, right[i], b[i].cost);
                            let both = [1, 2, 4, 8]
                                .into_iter()
                                .map(|x| 8 * i32::from(x & allowed == 0) + l(x) + r(x))
                                .min()
                                .unwrap();
                            costs[i] = [
                                [2, 2, 4],
                                [l(allowed), 2, l(allowed) + 2],
                                [2, r(allowed), r(allowed) + 2],
                                [l(allowed), r(allowed), both],
                            ];
                        }
                        for x in 1..=all {
                            for y in 1..=all {
                                if x & y == 0 {
                                    continue;
                                }
                                let split = !interval(x) || !interval(y);
                                let class = if split { 3 } else { word % 3 };
                                let forced = [word % 2, (word / 2) % 2];
                                let mut loss = [3, 5, 8];
                                for (m, mask) in [x, y].into_iter().enumerate() {
                                    let fee = 2 * forced[m] as i32
                                        + 6 * (i32::from(
                                            mask & 1 == 0 || (m == 1 && forced[1] > 0),
                                        ) + i32::from(
                                            mask & (1 << (k - 1)) == 0 || (m == 0 && forced[0] > 0),
                                        ));
                                    loss[m] += fee;
                                    loss[2] += fee;
                                }
                                let pivot = (x & y).trailing_zeros() as usize;
                                for (i, row) in costs[..k].iter().enumerate() {
                                    let bits = ((x >> i) & 1) | (((y >> i) & 1) << 1);
                                    let column = if class == 1 && i == pivot {
                                        // Unrestricted latent allele, plus two lost rewards.
                                        let sequencing = [1, 2, 4, 8]
                                            .into_iter()
                                            .map(|allele| {
                                                a[i].cost
                                                    * i32::from(
                                                        verify::accepted(
                                                            oriented(left[4 - k + i]),
                                                            chem,
                                                        ) & allele
                                                            == 0,
                                                    )
                                                    + b[i].cost
                                                        * i32::from(
                                                            verify::accepted(
                                                                oriented(right[i]),
                                                                chem,
                                                            ) & allele
                                                                == 0,
                                                        )
                                            })
                                            .min()
                                            .unwrap();
                                        [10, 10, 12 + sequencing]
                                    } else {
                                        row[bits]
                                    };
                                    for (v, d) in loss.iter_mut().zip(column) {
                                        *v += d;
                                    }
                                }
                                for v in &mut loss {
                                    *v += [0, 0, 8, 21][class];
                                }
                                let partition = Partition {
                                    global: 21,
                                    shared: if x == all && y == all { loss[2] } else { 1000 },
                                    wing: 8,
                                    whole: (loss[0] + 5).max(loss[1] + 3),
                                };
                                let bound = conflict(&a, &b, forced, partition, 1000);
                                counts[class] += 1;
                                assert!(
                                    bound <= loss[2],
                                    "{mode:?} {strand} {word} {k} {x} {y} {loss:?} {bound}"
                                );
                            }
                        }
                    }
                }
            }
        }
    }
    eprintln!("overlap oracle {counts:?}");
    assert!(counts.iter().all(|&n| n > 50_000));
}

fn disrupted_read(
    chemistry: ChemistryComparison,
    orientation: GenomicOrientation,
    disrupted: &[bool; 64],
) -> Query {
    use crate::mapper::engine::{
        certificate::Certificate, keys::Key, pipeline::Search, ring::Decision,
    };
    let mut keys = Vec::new();
    for l in (0..=47).step_by(4) {
        if disrupted[l..l + 17].iter().any(|&x| x) {
            let start = if orientation == GenomicOrientation::Forward {
                l
            } else {
                64 - l - 17
            };
            keys.push(Key::interval(start, start + 17, Status::ExaminedComplete));
        }
    }
    keys.sort_by_key(|k| k.start());
    let decision = Decision {
        certificate: Certificate {
            certified: false,
            gapped_or_split: 0,
        },
        capped: true,
        keyless: false,
        repeat_count: 1,
        #[cfg(feature = "diagnostics")]
        words: [0; 3],
        exhausted_cost: 0,
        overflow: false,
        intersected: false,
        rescue: Default::default(),
        residual: true,
        winner: None,
    };
    Query {
        arms: vec![Search {
            read: super::super::prepare_query(
                crate::mapper::engine::Arm {
                    orientation,
                    chemistry,
                },
                &[b'A'; 64],
                &[30; 64],
                &super::super::COSTS,
            ),
            decision,
            keys,
            runs: Vec::new(),
            physical: Default::default(),
            candidates: Vec::new(),
            split_pruned: 0,
            continued: 0,
        }],
        ..Query::default()
    }
}

#[test]
fn interior_keys_survive_asymmetric_clipping_in_both_directions() {
    // Vary the allele, substitution quality, clips and gap location.
    // Nominate only dependencies actually disrupted in this placement.
    // The oracle minimizes directly over four latent alleles per column.
    let mut state = 0xb72691_u64;
    let mut pick = |n: usize| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as usize % n
    };
    let mut count = 0;
    let mut positive = 0;
    for (mode, forward, reverse) in [
        (AnalysisMode::Dna, Dna, Dna),
        (AnalysisMode::MethDirectional, C2T, G2A),
        (AnalysisMode::MethPbat, G2A, C2T),
    ] {
        for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
            let chemistry = if orientation == GenomicOrientation::Forward {
                forward
            } else {
                reverse
            };
            for k in 1..=64 {
                for edit in 0..3 {
                    for _ in 0..45 {
                        let a = pick(k.min(8));
                        let b = pick((k - a).min(8));
                        let spans = [
                            pick((64 - b).min(4)).min(64 - k)..64 - b,
                            a..64 - pick((64 - a).min(4)).min(64 - k),
                        ];
                        let gap = 64 - k + a + pick(k - a - b);
                        let mut loss = spans
                            .iter()
                            .map(|s| 6 * (i32::from(s.start > 0) + i32::from(s.end < 64)))
                            .sum::<i32>();
                        let mut bases = [Vec::new(), Vec::new()];
                        let mut damaged = [[false; 64]; 2];
                        let mut wings = [0; 2];
                        for x in 0..128 - k {
                            let r = b"ACGT"[pick(4)];
                            let insertion = edit == 1 && x == gap;
                            let deletion = edit == 2 && x == gap;
                            let reference = verify::accepted(r, forward);
                            let mut allele = [1, 2, 4, 8]
                                .map(|p| 8 * i32::from(!insertion && reference & p == 0));
                            for m in 0..2 {
                                let Some(i) = x.checked_sub(m * (64 - k)).filter(|&v| v < 64)
                                else {
                                    continue;
                                };
                                let read = if pick(17) == 0 { b"ACGT"[pick(4)] } else { r };
                                let o = Observation::new(read, pick(39) as u8, mode);
                                bases[m].push(o);
                                let absent = !spans[m].contains(&i);
                                let different = o.mask & reference == 0;
                                damaged[m][i] = absent || different || insertion || deletion;
                                if absent {
                                    loss += 2;
                                } else {
                                    for (s, p) in allele.iter_mut().zip([1, 2, 4, 8]) {
                                        *s += o.cost * i32::from(o.mask & p == 0);
                                    }
                                    if different && !(64 - k..64).contains(&x) {
                                        wings[m] += o.cost;
                                    }
                                }
                            }
                            loss += *allele.iter().min().unwrap()
                                + 12 * i32::from(insertion)
                                + 8 * i32::from(deletion);
                        }
                        let queries = damaged.map(|d| disrupted_read(chemistry, orientation, &d));
                        let mut i = 0;
                        let ends = bases.map(|bases| {
                            let query = &queries[i];
                            i += 1;
                            End {
                                query,
                                start: 0,
                                end: 64,
                                bases,
                                unknown: vec![],
                                fixed: vec![],
                            }
                        });
                        let g = Geometry {
                            ends,
                            global: 64,
                            covered: [None; 2],
                            neutral: false,
                        };
                        let bound = g.interior_loss([64 - k, 0], k, None, wings, loss + 1);
                        assert!(
                            bound <= loss,
                            "{mode:?} {orientation:?} {k} {spans:?} {edit}: {bound} > {loss}"
                        );
                        positive += usize::from(bound > 0);
                        count += 1;
                    }
                }
            }
        }
    }
    assert_eq!(count, 51_840);
    assert!(positive > 500);
}

#[test]
fn pair_order_cannot_hide_a_stronger_late_projection() {
    use crate::mapper::engine::{emit, Arm};
    use GenomicOrientation::{Forward, Reverse};
    let mut q = disrupted_read(Dna, Forward, &[false; 64]);
    // Overflow leaves the forward strand unresolved without invoking
    // the independent repeat guard on both orientations.
    q.arms[0].decision.capped = false;
    q.arms[0].decision.overflow = true;
    q.bases = vec![b'A'; 64];
    let parts = [
        Query {
            bases: q.bases.clone(),
            ..Query::default()
        },
        q,
    ];
    let hit = |orientation, score| {
        let arm = Arm {
            orientation,
            chemistry: Dna,
        };
        emit::Hypothesis::new(score, vec![emit::source(0, arm, vec![])])
    };
    let mut mate = Choices::default();
    mate.hits.extend((0..16).map(|_| hit(Reverse, 128)));
    // A better partner puts the weaker projection first. The local
    // split opening limits the reverse-strand deficit to 20.
    mate.hits.extend([hit(Forward, 96), hit(Forward, 116)]);
    let other = Choices {
        hits: vec![hit(Forward, 100)],
        unseen: Some(128),
        ..Choices::default()
    };
    assert_eq!(
        disjoint_limit(&parts, [&mate, &other], 1, 128, false, -63, 63),
        244
    );
    mate.hits.drain(1..16);
    let found = [&mate, &other];
    assert_eq!(
        single_limits(&parts, found, [false, true], [None; 2], None, 126)[0],
        Some(244)
    );
    mate.hits.push(hit(Forward, 126));
    assert!(!mate.clear_lead());
}
