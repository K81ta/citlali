use super::keys::Keys;
use super::verify::{Evidence, Prepared};
use super::*;
use crate::reference::CanonicalReference;
use crate::search::meth::{for_each_syncmer_key, huff_sym_from_ascii};
use crate::search::SearchIndex;

const ARM: Arm = Arm {
    orientation: GenomicOrientation::Forward,
    chemistry: ChemistryComparison::C2T,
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
fn keys_preserve_offsets_and_quality_across_all_read_lengths() {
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
                (actual.start, actual.permuted, actual.end),
                (key.start, key.permuted, key.dependency_end())
            );
        }
        let last = expected.last().unwrap();
        quality[last.dependency_end() - 1] = 0;
        keys.prepare(ARM, raw, &quality);
        assert_eq!(keys.items().last().unwrap().quality, 0);
    }
}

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
                        let want = (!(start < boundary && end > boundary)).then_some(expected);
                        assert_eq!(
                            p.verify(&reference, start as i64),
                            want,
                            "{arm:?}, {start}+{len}, mode {mode}"
                        );
                    }
                }
            }
            let p = Prepared::new(arm, b"ACGT", &[1; 4], &costs);
            for pos in [-1, seq.len() as i64 - 3, i64::MAX] {
                assert_eq!(p.verify(&reference, pos), None);
            }
        }
    }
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
                assert!(profile.rank(2040).is_none());
                for x in 513..580 {
                    let (scored, _) = profile.rank(x).unwrap();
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
                        let ev = tile.verify(&reference, x).unwrap();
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
