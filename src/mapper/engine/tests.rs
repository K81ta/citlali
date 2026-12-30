use super::candidates::{Candidate, Repeats, Table};
use super::certificate::{Model, Schedule};
use super::keys::{Key, Keys, Status};
use super::ring::{Config, Ring};
use super::verify::{Evidence, Outcome, Prepared};
use super::*;
use crate::reference::CanonicalReference;
use crate::search::meth::{for_each_syncmer_key, huff_sym_from_ascii, TagRun};
use crate::search::SearchIndex;

const ARM: Arm = Arm {
    orientation: GenomicOrientation::Forward,
    chemistry: ChemistryComparison::C2T,
};
const MODEL: Model = Model {
    perfect_score: 100,
    max_mate_bonus: 2,
    min_open_cost: 15,
    threshold: 6,
};

fn random(state: &mut u64) -> usize {
    *state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
    (*state >> 32) as usize
}

fn dna(n: usize) -> Vec<u8> {
    let mut seed = 541;
    (0..n).map(|_| b"ACGT"[random(&mut seed) % 4]).collect()
}

fn reverse_complement(x: &[u8]) -> Vec<u8> {
    x.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => b'N',
        })
        .collect()
}

fn fixture(sequence: &[u8], boundary: usize, arm: Arm) -> (CanonicalReference, SearchIndex) {
    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("test.fa");
    let root = dir.path().join("ref");
    let (a, b) = sequence.split_at(boundary);
    std::fs::write(
        &fasta,
        [b">chr1\n".as_slice(), a, b"\n>chr2\n", b, b"\n"].concat(),
    )
    .unwrap();
    crate::reference::prepare_reference(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let search = SearchIndex::open(&root, arm.space(), &reference)
        .unwrap()
        .into_memory_meth();
    // Only immutable mappings survive the temporary fixture.
    (reference, search)
}

#[test]
fn a_probed_key_with_no_postings_is_not_keyless() {
    let (reference, search) = fixture(&[b'A'; 256], 128, ARM);
    let reads =
        [dna(100), vec![b'A'; 100]].map(|bases| Prepared::new(ARM, &bases, &[40; 100], &[5; 256]));
    let mut ring = Ring::default();
    ring.run(
        &search,
        &reference,
        &reads,
        &[],
        config(),
        |i, table, decision, keys| {
            let keys = keys.items();
            assert_eq!(table.len(), 0);
            assert_eq!(decision.keyless, i == 1);
            assert_eq!(keys.is_empty(), i == 1);
            assert!(keys.iter().all(|k| k.status == Status::BrokenZeroHits));
        },
    )
    .unwrap();
}

#[test]
fn key_order_is_adaptive_and_never_drops_short_read_ends() {
    let seq = dna(MAX_BASES);
    let mut keys = Keys::default();
    for n in [MAX_BASES, 300, 256, 100, 70] {
        let raw = &seq[..n];
        let mut quality = vec![40; n];
        let symbols: Vec<_> = raw
            .iter()
            .map(|&b| huff_sym_from_ascii(ARM.space(), b))
            .collect();
        let mut expected = vec![];
        for_each_syncmer_key(&symbols, n, |k| expected.push(k));
        if n == 256 {
            assert!(expected.len() > 32);
        }
        if n == MAX_BASES {
            assert!(expected.last().unwrap().start > 255);
        }
        keys.prepare(ARM, raw, &quality);
        assert_eq!(keys.items().len(), expected.len());
        for (&actual, key) in keys.items().iter().zip(&expected) {
            assert_eq!(
                (actual.start(), actual.permuted(), actual.dependency_end()),
                (key.start, key.permuted, key.dependency_end())
            );
        }
        let reverse = Arm {
            orientation: GenomicOrientation::Reverse,
            ..ARM
        };
        assert_eq!(keys.next(reverse), Some(0));
        let last = expected.len() - 1;
        assert_eq!(keys.next(ARM), Some(last));
        keys.mark(last, Status::ExaminedComplete);
        let next = keys.next(ARM).unwrap();
        assert!(keys.items()[next].dependency_end() <= keys.items()[last].start());
        quality[expected[last].dependency_end() - 1] = 0;
        keys.prepare(ARM, raw, &quality);
        assert_ne!(keys.next(ARM), Some(last));
        for _ in 0..expected.len() {
            let i = keys.next(ARM).unwrap();
            keys.mark(i, Status::BrokenZeroHits);
        }
        assert!(keys.next(ARM).is_none());
    }
    keys.prepare(ARM, b"GGAAAGAGGAGAAGGATA", &[35; 18]);
    assert_eq!(keys.next(ARM), Some(0));
    assert_eq!(
        (keys.items()[0].start(), keys.items()[0].dependency_end()),
        (0, 18)
    );
}

#[test]
fn priority_masks_and_incremental_certificates_match_full_rescans() {
    let sequence = dna(MAX_BASES);
    let mut keys = Keys::default();
    let mut schedule = Schedule::default();
    let mut seed = 183;
    for n in (17..=MAX_BASES).step_by(3) {
        let raw = &sequence[..n];
        let mut costs = [0u8; MAX_BASES];
        for c in &mut costs[..n] {
            *c = (random(&mut seed) % 24) as u8;
        }
        let model = Model {
            min_open_cost: (random(&mut seed) % 12) as u32,
            ..MODEL
        };
        for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
            let arm = Arm { orientation, ..ARM };
            keys.prepare(arm, raw, &costs[..n]);
            if n % 2 == 0 {
                keys.order_by_cost(&[8; MAX_BASES]);
            }
            schedule.prepare(keys.items(), Some(&costs[..n]));
            loop {
                let expected = keys
                    .items()
                    .iter()
                    .enumerate()
                    .filter(|(_, key)| key.status == Status::Pending)
                    .max_by_key(|(_, key)| {
                        let free = keys.items().iter().all(|k| {
                            !matches!(k.status, Status::BrokenZeroHits | Status::ExaminedComplete)
                                || k.start() >= key.dependency_end()
                                || k.dependency_end() <= key.start()
                        });
                        let distance = match orientation {
                            GenomicOrientation::Forward => key.start(),
                            GenomicOrientation::Reverse => n - key.dependency_end(),
                        };
                        (key.min_quality, free, distance)
                    })
                    .map(|(i, _)| i);
                assert_eq!(keys.next(arm), expected);
                assert_eq!(keys.has_pending(), expected.is_some());
                let Some(i) = expected else { break };
                let status = [
                    Status::CappedRepeat,
                    Status::BrokenZeroHits,
                    Status::ExaminedComplete,
                ][random(&mut seed) % 3];
                keys.mark(i, status);
                let mut full = Schedule::default();
                full.prepare(keys.items(), Some(&costs[..n]));
                assert_eq!(
                    schedule.update(keys.items(), i, model),
                    full.losses(keys.items(), model).1,
                );
            }
        }
    }
}

fn disjoint_cost(keys: &[Key], penalties: &[u8]) -> i32 {
    let mut schedule = Schedule::default();
    schedule.prepare(keys, Some(penalties));
    schedule.losses(keys, MODEL).0
}

#[test]
fn interval_dp_equals_all_disjoint_subsets() {
    use Status::*;
    let mut seed = 175;
    for _ in 0..1000 {
        let mut penalties = [0; MAX_BASES];
        for p in &mut penalties {
            *p = (random(&mut seed) % 40) as u8;
        }
        let mut keys = vec![];
        let mut start = 0;
        for _ in 0..random(&mut seed) % 12 {
            start += 4 + random(&mut seed) % 15;
            let end = start + 17 + random(&mut seed) % 18;
            let state = [
                ExaminedComplete,
                ExaminedComplete,
                ExaminedComplete,
                Pending,
                CappedRepeat,
                BrokenZeroHits,
            ][random(&mut seed) % 6];
            keys.push(Key::interval(start, end, state));
        }
        keys.sort_by_key(|key| key.dependency_end());
        let mut maximum = 0;
        'subset: for mask in 0..1 << keys.len() {
            let mut sum = 0;
            let mut occupied = [false; MAX_BASES];
            for (i, k) in keys.iter().enumerate() {
                if mask & (1 << i) == 0 {
                    continue;
                }
                if !matches!(k.status, ExaminedComplete | BrokenZeroHits) {
                    continue 'subset;
                }
                let mut cost = u8::MAX;
                for j in k.start()..k.dependency_end() {
                    if occupied[j] {
                        continue 'subset;
                    }
                    occupied[j] = true;
                    cost = cost.min(penalties[j]);
                }
                sum += i32::from(cost);
            }
            maximum = maximum.max(sum);
        }
        assert_eq!(disjoint_cost(&keys, &penalties), maximum, "{keys:?}");
    }
}

#[test]
fn split_terminal_overlap_and_model_ceilings_are_conservative() {
    use Status::*;
    let mut keys = [
        Key::interval(0, 18, ExaminedComplete),
        Key::interval(17, 35, ExaminedComplete),
        Key::interval(35, 55, ExaminedComplete),
        Key::interval(55, 75, CappedRepeat),
        Key::interval(75, 95, CappedRepeat),
        Key::interval(95, 115, Pending),
    ];
    let mut penalties = [9; 115];
    penalties[17] = 1;
    assert_eq!(disjoint_cost(&keys, &penalties), 10);
    keys[0] = Key::interval(0, 17, ExaminedComplete);
    assert_eq!(disjoint_cost(&keys, &penalties), 19);
    let mut schedule = Schedule::default();
    schedule.prepare(&keys, Some(&penalties));
    let mut decide = |model: Model, second, residual, overflow| {
        model.decide(
            schedule.losses(&keys, model).1,
            Some(100),
            second,
            residual,
            overflow,
        )
    };
    let c = decide(MODEL, Some(92), false, false);
    assert_eq!((c.gapped_or_split, c.certified), (83, true));
    assert!(!decide(MODEL, Some(93), false, false).certified);
    assert!(!decide(MODEL, None, true, false).certified);
    assert!(!decide(MODEL, None, false, true).certified);
    assert!(
        !decide(
            Model {
                min_open_cost: 3,
                ..MODEL
            },
            None,
            false,
            false
        )
        .certified
    );
    assert!(
        !decide(
            Model {
                max_mate_bonus: 14,
                ..MODEL
            },
            None,
            false,
            false
        )
        .certified
    );
}

#[test]
fn inline_dedup_preserves_neighboring_diagonals_and_arm_identity() {
    assert_eq!(size_of::<Candidate>(), 16);
    assert_eq!(size_of::<Option<Candidate>>(), 16);
    let mut table = Table::default();
    for i in -8..8 {
        assert!(table.insert(i, ARM, 18));
        assert!(!table.insert(i, ARM, 18));
    }
    assert!(table.insert(
        0,
        Arm {
            chemistry: ChemistryComparison::G2A,
            ..ARM
        },
        18
    ));
    assert!(table.insert(
        0,
        Arm {
            orientation: GenomicOrientation::Reverse,
            ..ARM
        },
        18
    ));
    assert!(!table.insert(0, ARM, 18));
    assert!(!table.unresolved);
    assert!(!table.insert(8, ARM, 18));
    assert!(table.unresolved);
    assert_eq!(table.iter().count(), 18);
    table.clear();
    assert!(!table.unresolved);
    assert_eq!(table.iter().count(), 0);
}

/// Independent ASCII oracle. No packed masks or index chemistry helpers.
fn oracle(
    reference: &[u8],
    oriented: &[u8],
    penalties: &[u8],
    chemistry: ChemistryComparison,
) -> Evidence {
    let mut evidence = Evidence::default();
    for (i, (&r, &q)) in reference.iter().zip(oriented).enumerate() {
        let (source, product) = match chemistry {
            ChemistryComparison::Dna => (0, 0),
            ChemistryComparison::C2T => (b'C', b'T'),
            ChemistryComparison::G2A => (b'G', b'A'),
        };
        if !(r == q && b"ACGT".contains(&r)
            || r == source && q == product
            || q == source && r == product)
        {
            evidence.cost += u32::from(penalties[i]);
            evidence.mismatches[i / 64] |= 1 << (i % 64);
        }
    }
    evidence
}

#[test]
fn packed_and_scalar_paths_match_ascii_oracle_in_both_phases_and_orientations() {
    let mut seq = dna(1537 + MAX_BASES);
    seq[801..812].copy_from_slice(b"NMRYSWKVHDB");
    let boundary = 1153;
    let (reference, _) = fixture(&seq, boundary, ARM);
    let costs = std::array::from_fn(|i| (i % 13 + 1) as u8);
    for chemistry in [
        ChemistryComparison::Dna,
        ChemistryComparison::C2T,
        ChemistryComparison::G2A,
    ] {
        for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
            let arm = Arm {
                orientation,
                chemistry,
            };
            for start in [
                0, 1, 256, 257, 382, 383, 784, 785, 800, 801, 1144, 1145, 1153, 1536, 1537,
            ] {
                for len in [
                    1, 2, 15, 16, 17, 31, 32, 63, 64, 65, 100, 150, 255, 256, 257, 300, 321,
                    MAX_BASES,
                ] {
                    let end = start + len;
                    let window = &seq[start..end];
                    if (256..=383).contains(&start) {
                        assert!(!reference.may_be_irregular(start as u64..end as u64));
                    }
                    for mode in 0..8 {
                        let mut oriented = window.to_vec();
                        for (i, b) in oriented.iter_mut().enumerate() {
                            *b = match mode {
                                0 if b"ACGT".contains(b) => *b,
                                0 => b'N',
                                1 if i == 0 || i == len - 1 || i == 15 || i == 64 => match *b {
                                    b'A' | b'G' => b'T',
                                    _ => b'A',
                                },
                                1 if b"ACGT".contains(b) => *b,
                                1 => b'N',
                                2 => {
                                    if matches!(*b, b'C' | b'T') {
                                        b'G'
                                    } else {
                                        b'C'
                                    }
                                }
                                _ => b"ACGTN"[mode - 3],
                            };
                        }
                        let mut raw = oriented.clone();
                        let mut quality: Vec<_> = (0..len).map(|i| (i % 41) as u8).collect();
                        let penalties: Vec<_> =
                            quality.iter().map(|&q| costs[q as usize]).collect();
                        if orientation == GenomicOrientation::Reverse {
                            raw = reverse_complement(&oriented);
                            quality.reverse();
                        }
                        let p = Prepared::new(arm, &raw, &quality, &costs);
                        let expected = oracle(window, &oriented, &penalties, chemistry);
                        for limit in [0, expected.cost.saturating_sub(1), expected.cost, u32::MAX] {
                            let want = if start < boundary && end > boundary {
                                Outcome::OutsideContig
                            } else if expected.cost > limit {
                                Outcome::OverLimit
                            } else {
                                Outcome::Complete(expected)
                            };
                            assert_eq!(
                                p.verify(&reference, start as i64, limit),
                                want,
                                "{arm:?}, {start}+{len}, mode {mode}, limit {limit}"
                            );
                        }
                    }
                }
            }
            let p = Prepared::new(arm, b"ACGT", &[1; 4], &costs);
            for pos in [-1, seq.len() as i64 - 3, i64::MAX] {
                assert_eq!(p.verify(&reference, pos, 0), Outcome::OutsideContig);
            }
        }
    }
}

fn config() -> Config {
    Config {
        model: MODEL,
        repeat_cap: 8,
        probe_budget: 4096,
        candidate_cap: 64,
        high_q: 30,
        neutral: false,
        isolated_errors: 0,
    }
}

#[test]
fn ring_refill_agrees_with_sequential_exact_tag_enumeration() {
    let seq = dna(4096);
    let (reference, search) = fixture(&seq, 3072, ARM);
    let mut reads = Vec::new();
    let costs = [5; 256];
    for i in 0..145 {
        let start = 256 + i * 17;
        let mut read = seq[start..start + 100].to_vec();
        if i % 5 == 1 {
            read[40] = b'N';
        }
        if i % 5 == 2 {
            read.fill(b'T');
        }
        if i % 5 == 3 {
            read[0] = if read[0] == b'A' { b'T' } else { b'A' };
        }
        let mut arm = ARM;
        if i % 2 == 1 {
            arm.orientation = GenomicOrientation::Reverse;
            read = reverse_complement(&read);
        }
        reads.push(Prepared::new(arm, &read, &[35; 100], &costs));
    }

    let mut seen = vec![false; reads.len()];
    let mut certified = 0;
    let mut ring = Ring::default();
    ring.run(
        &search,
        &reference,
        &reads,
        &[],
        config(),
        |i, table, decision, _| {
            assert!(!std::mem::replace(&mut seen[i], true));
            let query = &reads[i];
            let (expected, certificate) = sequential(&search, &seq, query);
            let candidates: Vec<_> = table.iter().map(|c| (c.projected_start, c.score)).collect();
            assert_eq!(expected, candidates, "read {i}");
            assert_eq!(certificate, decision.certificate, "read {i}");
            assert!(!decision.overflow && !decision.rescue.uncertain);
            if certificate.certified {
                assert_eq!(expected, [(256 + i as i64 * 17, 100)]);
                certified += 1;
            }
        },
    )
    .unwrap();
    assert!(seen.iter().all(|&s| s));
    assert!(certified > 40);
}

fn sequential(
    search: &SearchIndex,
    sequence: &[u8],
    query: &Prepared,
) -> (Vec<(i64, i32)>, certificate::Certificate) {
    let index = &search;
    let mut keys = Keys::default();
    keys.prepare(query.arm, query.bases(), query.quality());
    let mut candidates = vec![];
    let mut high = false;
    loop {
        let mut scores: Vec<i32> = candidates.iter().map(|&(_, score)| score).collect();
        scores.sort_unstable_by(|a, b| b.cmp(a));
        let mut schedule = Schedule::default();
        schedule.prepare(keys.items(), Some(query.penalties()));
        let certificate = MODEL.decide(
            schedule.losses(keys.items(), MODEL).1,
            scores.first().copied(),
            scores.get(1).copied(),
            high,
            false,
        );
        let next = keys.next(query.arm);
        if certificate.certified || next.is_none() {
            return (candidates, certificate);
        }
        let i = next.unwrap();
        let key = keys.items()[i];
        let range = index.isolate_tag_range(
            index.bucket_range(key.permuted()),
            index.tag(key.permuted()),
        );
        if range.is_empty() {
            keys.mark(i, Status::BrokenZeroHits);
            continue;
        }
        assert!(range.len() <= config().repeat_cap);
        for coord in index.iter_coords(range) {
            let start = coord as usize - key.start();
            if candidates.iter().any(|&(d, _)| d == start as i64) {
                continue;
            }
            let e = oracle(
                &sequence[start..start + query.bases().len()],
                query.bases(),
                query.penalties(),
                query.arm.chemistry,
            );
            let score = MODEL.perfect_score - e.cost as i32;
            if candidates.iter().all(|&(_, s)| s < score) {
                high = e.cost > 0;
            }
            candidates.push((start as i64, score));
        }
        keys.mark(i, Status::ExaminedComplete);
    }
}

#[test]
fn repeats_and_overflow_never_certify_or_lose_the_representative() {
    let fragment = dna(96);
    let sequence = fragment.repeat(40);
    let (reference, search) = fixture(&sequence, 96 * 20, ARM);
    let query = Prepared::new(ARM, &fragment, &[40; 96], &[10; 256]);
    let mut ring = Ring::default();
    for (cap, budget, capacity) in [
        (8, 4096, 64),
        (8, 1, 64),
        (8, 4096, 3),
        (41, 4096, 18),
        (41, 4096, 64),
    ] {
        let config = Config {
            repeat_cap: cap,
            probe_budget: budget,
            candidate_cap: capacity,
            ..config()
        };
        let mut visited = false;
        ring.run(
            &search,
            &reference,
            std::slice::from_ref(&query),
            &[],
            config,
            |_, table, d, _| {
                visited = true;
                assert!(!d.certificate.certified);
                assert_eq!(d.rescue.uncertain, cap < 40);
                assert_eq!(
                    d.rescue.exhausted,
                    cap < 40 && (budget == 1 || capacity < 40)
                );
                assert_eq!(d.overflow, cap >= 40 && capacity < 40);
                assert_eq!(
                    table
                        .iter()
                        .filter(|c| c.state == candidates::State::Scored)
                        .count()
                        > 1,
                    budget > 1
                );
                assert_eq!(
                    table.iter().count(),
                    if budget == 1 { 1 } else { capacity.min(40) }
                );
                assert!(table
                    .iter()
                    .all(|c| c.projected_start % 96 == 0 && c.score == 100));
            },
        )
        .unwrap();
        assert!(visited);
    }
    // Only the exact run lengths should select which two tags to intersect.
    let index = &search;
    let mut keys = Keys::default();
    keys.prepare(ARM, query.bases(), query.quality());
    let mut repeats = Repeats::default();
    for (key, n) in keys.items().iter().zip([32, 7, 26, 0, 4, 12]) {
        let run = index.isolate_tag_range(
            index.bucket_range(key.permuted()),
            index.tag(key.permuted()),
        );
        repeats.consider(TagRun {
            range: run.start..run.start + n,
            read_offset: key.start(),
        });
    }
    let mut starts = vec![];
    let flags = repeats.rescue(index, 4096, 64, |x| starts.push(x)).unwrap();
    assert!(flags.uncertain && !flags.exhausted);
    assert_eq!(starts, [0, 96, 192, 288]);
}

#[test]
fn unseen_bound_covers_every_unprobed_contiguous_window() {
    // Near-identical copies exercise runner-up scoring and progressive pruning.
    // A lone four-letter difference does not invalidate a three-letter proof.
    for chemistry in [ChemistryComparison::C2T, ChemistryComparison::G2A] {
        let arm = Arm { chemistry, ..ARM };
        let seed = dna(100);
        let mut seq = seed.clone();
        for changes in [2, 4, 8, 16] {
            let mut copy = seed.clone();
            for j in 0..changes {
                let i = (j * 31 + 3) % copy.len();
                copy[i] = if matches!(copy[i], b'A' | b'G') {
                    b'T'
                } else {
                    b'A'
                };
            }
            seq.extend(copy);
        }
        let boundary = seq.len();
        seq.extend(dna(64));
        let (reference, search) = fixture(&seq, boundary, arm);
        let (source, product) = match chemistry {
            ChemistryComparison::Dna => (0, 0),
            ChemistryComparison::C2T => (b'C', b'T'),
            ChemistryComparison::G2A => (b'G', b'A'),
        };
        let mut veto = seed.clone();
        veto[seed.iter().position(|&b| b == product).unwrap()] = source;
        let reads = [
            Prepared::new(arm, &seed, &[40; 100], &[5; 256]),
            Prepared::new(arm, &veto, &[40; 100], &[5; 256]),
            Prepared::new(arm, &reverse_complement(&seed), &[40; 100], &[5; 256]),
        ];
        let mut seen = 0;
        let mut ring = Ring::default();
        ring.run(
            &search,
            &reference,
            &reads,
            &[],
            config(),
            |i, table, decision, _| {
                seen += 1;
                let query = &reads[i];
                let mut scores = Vec::new();
                for (start, window) in seq[..boundary].windows(100).enumerate() {
                    let evidence = oracle(window, query.bases(), query.penalties(), chemistry);
                    let score = MODEL.perfect_score - evidence.cost as i32;
                    scores.push(score);
                    if !table.iter().any(|c| c.projected_start == start as i64) {
                        assert!(
                            i64::from(score) + i64::from(MODEL.max_mate_bonus)
                                <= i64::from(MODEL.perfect_score - decision.exhausted_cost)
                                    + i64::from(MODEL.max_mate_bonus)
                        );
                    }
                }
                scores.sort_unstable_by(|a, b| b.cmp(a));
                if decision.certificate.certified {
                    assert!(
                        scores[0] - scores[1] >= (MODEL.threshold + MODEL.max_mate_bonus) as i32
                    );
                }
                assert_eq!(decision.certificate.certified, i < 2);
            },
        )
        .unwrap();
        assert_eq!(seen, reads.len());
    }
}

#[test]
fn a_single_diagonal_can_certify_isolated_substitutions_and_a_terminal_clip() {
    let seq = dna(2048);
    let (reference, search) = fixture(&seq, 1800, ARM);
    let reads: Vec<_> = [0, 1, 2, 8]
        .into_iter()
        .map(|changes| {
            let mut bases = seq[400..650].to_vec();
            for j in 0..changes {
                let i = if changes == 8 { j } else { 50 + j * 100 };
                bases[i] = if bases[i] == b'A' { b'G' } else { b'A' };
            }
            Prepared::new(ARM, &bases, &[40; 250], &[8; 256])
        })
        .collect();
    let config = Config {
        model: Model {
            perfect_score: 0,
            max_mate_bonus: 0,
            min_open_cost: 8,
            threshold: 6,
        },
        isolated_errors: 2,
        ..config()
    };
    let mut seen = 0;
    let mut ring = Ring::default();
    ring.run(
        &search,
        &reference,
        &reads,
        &[],
        config,
        |i, table, d, _| {
            let best = table.iter().find(|c| c.projected_start == 400).unwrap();
            assert_eq!(table.len(), 1);
            assert!(d.certificate.certified, "{i}: {d:?}");
            assert_eq!(best.score, [0, -8, -16, -22][i]);
            assert_eq!(best.trim, if i == 3 { 8 } else { 0 });
            seen += 1;
        },
    )
    .unwrap();
    assert_eq!(seen, 4);
}

#[test]
fn incumbent_bounds_empty_arms_without_hiding_close_rivals() {
    let seq = dna(2048);
    let (reference, search) = fixture(&seq, 1800, ARM);
    let matching = &seq[200..450];
    let absent = reverse_complement(matching);
    let reads = [absent.as_slice(), &absent, matching, matching]
        .map(|raw| Prepared::new(ARM, raw, &[40; 250], &[8; 256]));
    let incumbents = [Some(0), Some(0), Some(0), Some(-4)];
    let config = Config {
        // Only directional searches share incumbents between arms.
        isolated_errors: 2,
        model: Model {
            perfect_score: 0,
            max_mate_bonus: 0,
            min_open_cost: 8,
            threshold: 6,
        },
        ..config()
    };
    let mut seen = 0;
    let mut ring = Ring::default();
    ring.run(
        &search,
        &reference,
        &reads,
        &incumbents,
        config,
        |i, table, d, _| {
            if i < 2 {
                assert!(d.certificate.certified);
                assert_eq!(table.iter().count(), 0);
                assert_eq!(d.exhausted_cost, 16);
            } else {
                assert!(!d.certificate.certified);
                assert!(table
                    .iter()
                    .any(|c| c.projected_start == 200 && c.score == 0));
            }
            seen += 1;
        },
    )
    .unwrap();
    assert_eq!(seen, reads.len());
}

#[test]
fn one_error_after_a_capped_key_probes_beyond_the_first_margin() {
    let mut bases = dna(250);
    let sequence = [bases.clone(), bases[180..].repeat(10)].concat();
    let (reference, search) = fixture(&sequence, 250, ARM);
    bases[80] = if bases[80] == b'A' { b'G' } else { b'A' };
    let reads = [Prepared::new(ARM, &bases, &[40; 250], &[8; 256])];
    let config = Config {
        repeat_cap: 2,
        isolated_errors: 2,
        model: Model {
            perfect_score: 0,
            max_mate_bonus: 0,
            min_open_cost: 8,
            threshold: 6,
        },
        ..config()
    };
    let mut seen = false;
    let mut ring = Ring::default();
    ring.run(
        &search,
        &reference,
        &reads,
        &[],
        config,
        |_, table, d, _| {
            assert!(d.capped && d.certificate.certified);
            assert!(table
                .iter()
                .any(|c| c.projected_start == 0 && c.score == -8));
            assert_eq!(d.exhausted_cost, 24);
            seen = true;
        },
    )
    .unwrap();
    assert!(seen);
}

#[test]
fn dna_pruning_keeps_late_near_best_copies_for_pairing() {
    let arm = Arm {
        chemistry: ChemistryComparison::Dna,
        ..ARM
    };
    let bases = dna(100);
    let mut seq = bases.repeat(18);
    let mut copy = bases.clone();
    for pos in [2, 9, 17] {
        copy[pos] = if copy[pos] == b'A' { b'G' } else { b'A' };
        seq.extend_from_slice(&copy);
    }
    let (reference, search) = fixture(&seq, 1800, arm);
    let reads = [Prepared::new(arm, &bases, &[40; 100], &[8; 256])];
    let config = Config {
        repeat_cap: 64,
        ..config()
    };
    let mut seen = false;
    let mut ring = Ring::default();
    ring.run(
        &search,
        &reference,
        &reads,
        &[],
        config,
        |_, table, d, _| {
            assert!(!d.certificate.certified);
            assert!(
                table
                    .iter()
                    .filter(|c| c.score == MODEL.perfect_score)
                    .count()
                    >= 2
            );
            for (start, loss) in [(1800, 8), (1900, 16)] {
                let c = table.iter().find(|c| c.projected_start == start).unwrap();
                assert_eq!(c.state, candidates::State::Scored);
                assert_eq!(c.score, MODEL.perfect_score - loss);
            }
            let far = table.iter().find(|c| c.projected_start == 2000).unwrap();
            assert_eq!(far.state, candidates::State::Pruned);
            seen = true;
        },
    )
    .unwrap();
    assert!(seen);
}

#[test]
fn packed_neutral_ranking_matches_both_scalar_chemistries_and_flanks() {
    let genome = dna(4096);
    let (reference, _) = fixture(&genome, 2048, ARM);
    let costs = std::array::from_fn(|i| 8.min(2 + i as u8 / 5));
    let mut seed = 171;
    for n in [17, 31, 32, 33, 75, 100, 151, MAX_BASES] {
        let bases: Vec<_> = (0..n).map(|_| b"ACGTN"[random(&mut seed) % 5]).collect();
        let quality: Vec<_> = (0..n).map(|_| (random(&mut seed) % 41) as u8).collect();
        for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
            let queries = [ChemistryComparison::C2T, ChemistryComparison::G2A].map(|chemistry| {
                Prepared::new(
                    Arm {
                        orientation,
                        chemistry,
                    },
                    &bases,
                    &quality,
                    &costs,
                )
            });
            for (i, q) in queries.iter().enumerate() {
                let mut profile = verify::NeutralProfile::new(q, &reference);
                assert!(profile.score(2040, i32::MIN).is_none());
                for x in 513..580 {
                    let scored = profile.score(x, i32::MIN).unwrap();
                    let best = scored[0].max(scored[1]);
                    assert_eq!(profile.score(x, best), Some(scored));
                    let hit = corridor::Hit {
                        score: 0,
                        read: 0..n,
                        reference: x as u64..x as u64 + n as u64,
                        ops: vec![crate::fragment_record::AlignedOp::Match { certain: true }; n],
                    };
                    assert_eq!(
                        scored[1] - scored[0],
                        residual::opposite_delta(q, &hit, &reference)
                    );
                    for (j, tile) in queries.iter().enumerate() {
                        let Outcome::Complete(ev) = tile.verify(&reference, x, u32::MAX) else {
                            panic!()
                        };
                        assert_eq!(
                            scored[i ^ j],
                            residual::neutral_score(tile, x, &ev, &reference)
                        );
                        if i == j {
                            let left = ev.prefix_cost(tile, n / 2);
                            let costs = [left, ev.cost - left];
                            assert_eq!(
                                verify::FlankProfile::new(q).score(
                                    &reference,
                                    &mut crate::search::ContigCursor::new(&reference),
                                    x,
                                    costs
                                ),
                                Some(costs)
                            );
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn overlapping_keys_need_a_shared_edit_or_separate_edits() {
    let mut keys = [
        Key::interval(0, 20, Status::ExaminedComplete),
        Key::interval(10, 30, Status::BrokenZeroHits),
        Key::interval(30, 50, Status::CappedRepeat),
    ];
    let mut costs = [8; 50];
    costs[2] = 3;
    costs[24] = 4;
    assert_eq!(certificate::disruption_cost(&keys, 0..50, &costs), 7);
    assert_eq!(certificate::disruption_cost(&keys, 10..50, &costs), 4);
    costs[17] = 5;
    assert_eq!(certificate::disruption_cost(&keys, 0..50, &costs), 5);
    keys[2].status = Status::ExaminedComplete;
    assert_eq!(certificate::disruption_cost(&keys, 0..50, &costs), 13);
}

#[test]
fn adjacent_dna_keys_share_an_insertion_opening() {
    let bases = b"ACGGTCTGCCGAAGCCATTGGTAGTGCTCACAGC";
    let mut keys = Keys::default();
    keys.prepare(
        Arm {
            chemistry: ChemistryComparison::Dna,
            ..ARM
        },
        bases,
        &[30; 34],
    );
    assert_eq!(
        keys.items().iter().map(|k| k.start()).collect::<Vec<_>>(),
        [0, 10, 17]
    );
    let mut schedule = Schedule::default();
    schedule.prepare(keys.items(), Some(&[8; 34]));
    for i in 0..3 {
        keys.mark(i, Status::ExaminedComplete);
    }
    let model = Model {
        min_open_cost: 8,
        ..MODEL
    };
    assert_eq!(schedule.losses(keys.items(), model), (16, 14));
    assert_eq!(
        certificate::disruption_cost(keys.items(), 0..34, &[8; 34]),
        14
    );
}
