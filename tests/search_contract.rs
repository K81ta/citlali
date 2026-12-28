use citlali::reference::{
    prepare_reference, prepare_reference_with_resources, CanonicalReference, PrepareResourceRequest,
};
use citlali::search::{SearchIndex, SearchSpace, INDEX_FILE_NAME};
use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use tempfile::tempdir;

#[path = "support/reference_artifact.rs"]
mod reference_artifact;
use reference_artifact::check_artifact;

fn build(root: &Path, contigs: &[&[u8]]) -> PathBuf {
    let input = root.join("fixture.fa");
    let output = root.join("fixture.ref");
    let mut fasta = Vec::new();
    for (i, contig) in contigs.iter().enumerate() {
        fasta.extend_from_slice(format!(">contig{i}\n").as_bytes());
        fasta.extend_from_slice(contig);
        fasta.push(b'\n');
    }
    fs::write(&input, fasta).unwrap();
    prepare_reference(&input, &output).unwrap();
    output
}

fn index_path(root: &Path, space: SearchSpace) -> PathBuf {
    root.join("search")
        .join(space.directory_name())
        .join(INDEX_FILE_NAME)
}

fn digit(space: SearchSpace, byte: u8) -> Option<u32> {
    let alphabet = match space {
        SearchSpace::Dna => [b"A".as_slice(), b"C", b"G", b"T"],
        SearchSpace::C2t => [b"A".as_slice(), b"CT", b"G", b""],
        SearchSpace::G2a => [b"AG".as_slice(), b"C", b"T", b""],
    };
    alphabet
        .iter()
        .position(|group| group.contains(&byte.to_ascii_uppercase()))
        .map(|n| n as u32)
}

fn oracle(
    contigs: &[&[u8]],
    space: SearchSpace,
    key_len: usize,
    stride: usize,
    radix: u32,
) -> BTreeMap<u32, Vec<(u32, u64)>> {
    let mut buckets = BTreeMap::<u32, Vec<(u32, u64)>>::new();
    let mut base_offset = 0;
    for contig in contigs {
        for (start, word) in contig.windows(key_len).enumerate().step_by(stride) {
            let Some(key) = word
                .iter()
                .try_fold(0, |key, &byte| digit(space, byte).map(|b| key * radix + b))
            else {
                continue;
            };
            let after = start + key_len;
            let left = (0..8).rev().map(|distance| {
                start
                    .checked_sub(distance + 1)
                    .and_then(|pos| digit(space, contig[pos]))
                    .unwrap_or(3)
            });
            let right = (after..after + 8).map(|pos| {
                contig
                    .get(pos)
                    .and_then(|&base| digit(space, base))
                    .unwrap_or(3)
            });
            let context = right.chain(left).fold(0, |value, b| (value << 2) | b);
            buckets
                .entry(key)
                .or_default()
                .push((context, base_offset + start as u64));
        }
        base_offset += contig.len() as u64;
    }
    for list in buckets.values_mut() {
        list.sort_unstable();
    }
    buckets
}

#[test]
fn dense_directory_and_postings_match_an_independent_canonical_enumeration() {
    let temp = tempdir().unwrap();
    let sequence = b"cttCAGGTTTTACGTCCCGTCGACTTANGTGAACGGTCGTCCACgT".repeat(2_048);
    let contigs = [
        b"AcGTCCGTNACGTCCC".as_slice(),
        b"TACTTN",
        sequence.as_slice(),
        b"AAAAAAAAAATTTTTTTTCCCCCCCCCCGGGGGGGGGGGTAGCTA",
        b"TTCTAACGTTGTACGTACGT",
    ];
    let artifact = build(temp.path(), &contigs);
    // Verify that scheduling the builds separately gives the same index.
    let limited = [
        ("serial.ref", 1, 512 * 1024 * 1024),
        ("small.ref", 4, 135_500_000),
    ]
    .map(|(name, threads, memory_bytes)| {
        let output = temp.path().join(name);
        prepare_reference_with_resources(
            &temp.path().join("fixture.fa"),
            &output,
            &PrepareResourceRequest {
                threads: Some(threads),
                memory_bytes: Some(memory_bytes),
            },
        )
        .unwrap();
        for file in [
            "manifest.json",
            "reference/bases.bin",
            "reference/cpg-rank.bin",
        ] {
            assert_eq!(
                fs::read(artifact.join(file)).unwrap(),
                fs::read(output.join(file)).unwrap(),
                "{name} {file}"
            );
        }
        output
    });
    let reference = CanonicalReference::open(&artifact).unwrap();

    for space in SearchSpace::ALL {
        let bytes = fs::read(index_path(&artifact, space)).unwrap();
        for other in &limited {
            assert_eq!(bytes, fs::read(index_path(other, space)).unwrap());
        }
        SearchIndex::open(&artifact, space, &reference).unwrap();
        if space == SearchSpace::Dna {
            check_postings(&bytes, &contigs, space, 8, 1, 4);
        } else {
            check_meth(&bytes, &contigs, space);
        }
    }
    check_artifact(&artifact).unwrap();
    for other in &limited {
        check_artifact(other).unwrap();
    }
}

fn check_postings(
    bytes: &[u8],
    contigs: &[&[u8]],
    space: SearchSpace,
    key_len: usize,
    stride: usize,
    radix: u32,
) {
    let mut expected = oracle(contigs, space, key_len, stride, radix);

    let keys = radix.pow(key_len as u32) as usize;
    let directory = &bytes[..(keys + 1) * 4];
    let positions = &bytes[(keys + 1) * 4..];
    let directory = directory.as_chunks::<4>().0;
    assert_eq!(directory[0], [0; 4]);
    let read_offset = |i: usize| u32::from_le_bytes(directory[i]) as usize;
    assert_eq!(read_offset(keys) * 8, positions.len());
    for key in 0..keys {
        let start = read_offset(key);
        let end = read_offset(key + 1);
        let actual = positions[8 * start..8 * end]
            .as_chunks::<8>()
            .0
            .iter()
            .map(|pair| {
                let position = u32::from_le_bytes(pair[..4].try_into().unwrap());
                let context = u32::from_le_bytes(pair[4..].try_into().unwrap());
                (context, u64::from(position))
            })
            .collect::<Vec<_>>();
        assert_eq!(
            actual,
            expected.remove(&(key as u32)).unwrap_or_default(),
            "{space:?} key {key}"
        );
    }
    assert!(expected.is_empty());
}

// Enumerate each start independently, without rolling hashes or packed reference data.
fn smer_hash(word: &[u8]) -> u64 {
    let packed = word.iter().fold(0_u64, |n, &sym| 4 * n + u64::from(sym));
    let x = packed.wrapping_add(0x9e3779b97f4a7c15);
    let x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    let x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
    x ^ (x >> 31)
}

fn meth_key(run: &[u8]) -> Option<u64> {
    let (offset, _) = run
        .get(..13)?
        .windows(7)
        .enumerate()
        .min_by_key(|(_, word)| smer_hash(word))?;
    if offset != 3 {
        return None;
    }
    let mut bits = run.iter().flat_map(|&sym| match sym {
        0 => &[0_u64][..],
        1 => &[1, 0],
        2 => &[1, 1],
        _ => unreachable!(),
    });
    const KEY34_MASK: u64 = (1u64 << 34) - 1;
    const PERMUTE34_C1: u64 = 0x1_1ce4_e5b9;
    const PERMUTE34_C2: u64 = 0x3_1331_11eb;
    let mut take = |n| (0..n).try_fold(0_u64, |x, _| Some((x << 1) | *bits.next()?));
    let x = take(34)? & KEY34_MASK;
    let x = (x ^ (x >> 17)).wrapping_mul(PERMUTE34_C1) & KEY34_MASK;
    let x = (x ^ (x >> 15)).wrapping_mul(PERMUTE34_C2) & KEY34_MASK;
    Some(x ^ (x >> 17))
}

fn check_meth(bytes: &[u8], contigs: &[&[u8]], space: SearchSpace) {
    let bases = contigs.iter().map(|c| c.len() as u64).sum::<u64>();
    let expected = (bases / 7).max(1);
    let width = |n| if n <= u64::from(u32::MAX) { 4_u8 } else { 8 };
    let offset_width = width(bases / 4);
    let coord_width = width(bases.saturating_sub(1));
    let mut dir_bits = (expected / 6).max(1).ilog2().clamp(8, 26) as u8;
    let tag_width_for = |d: u8| -> u8 {
        match 34 - d {
            0..=8 => 1,
            9..=16 => 2,
            _ => 4,
        }
    };
    let est_bytes = |d: u8| -> u128 {
        ((1u128 << d) + 1) * u128::from(offset_width)
            + u128::from(expected) * u128::from(tag_width_for(d) + coord_width)
    };
    // Expand the directory if narrower tags cover the extra bytes.
    for cand in [18u8, 26u8] {
        if cand > dir_bits && est_bytes(cand) <= est_bytes(dir_bits) {
            dir_bits = cand;
        }
    }
    let tag_width = tag_width_for(dir_bits);
    let tag_bits = 34 - dir_bits;
    let (code, alphabet) = match space {
        SearchSpace::C2t => (1, [b"CT".as_slice(), b"A", b"G"]),
        SearchSpace::G2a => (2, [b"AG".as_slice(), b"C", b"T"]),
        SearchSpace::Dna => unreachable!(),
    };
    let mut buckets = vec![Vec::new(); 1 << dir_bits];
    let mut global = 0_u64;
    for contig in contigs {
        let symbols: Vec<_> = contig
            .iter()
            .map(|base| {
                alphabet
                    .iter()
                    .position(|group| group.contains(&base.to_ascii_uppercase()))
                    .unwrap_or(3) as u8
            })
            .collect();
        for run in symbols.split(|&sym| sym == 3) {
            for start in 0..run.len() {
                if let Some(key) = meth_key(&run[start..]) {
                    let bucket = (key >> tag_bits) as usize;
                    buckets[bucket].push((key & ((1 << tag_bits) - 1), global + start as u64));
                }
            }
            global += run.len() as u64 + 1;
        }
        global -= 1; // No separator after the final run.
    }
    assert_eq!(global, bases);
    let mut directory = Vec::new();
    let mut postings = Vec::new();
    let mut count = 0_u64;
    directory.extend_from_slice(&count.to_le_bytes()[..offset_width as usize]);
    for bucket in &mut buckets {
        bucket.sort_unstable();
        count += bucket.len() as u64;
        directory.extend_from_slice(&count.to_le_bytes()[..offset_width as usize]);
        for (tag, coord) in bucket {
            postings.extend_from_slice(&tag.to_le_bytes()[..tag_width as usize]);
            postings.extend_from_slice(&coord.to_le_bytes()[..coord_width as usize]);
        }
    }
    assert_eq!(&bytes[..8], b"CTLMETH2");
    assert_eq!(
        bytes[8..16],
        [
            code,
            dir_bits,
            tag_width,
            offset_width,
            coord_width,
            0,
            0,
            0
        ]
    );
    assert_eq!(bytes[16..24], bases.to_le_bytes());
    assert_eq!(bytes[24..32], count.to_le_bytes());
    let (actual_directory, actual_postings) = bytes[32..].split_at(directory.len());
    assert_eq!(actual_directory, directory);
    assert_eq!(actual_postings, postings);
}

#[test]
fn converted_syncmers_cross_batches_but_stop_at_ambiguities_and_contig_ends() {
    let tmp = tempdir().unwrap();
    let sequence = b"GTAGTTCACTAGCGGATCCTGTCGCAGTACGTTGCTACGATGCCATCA".repeat(1400);
    let split = b"GTAGTTCACTAGCGGATCCTGTCGCAGTACGTTGCTACGATGCCATCANNR".repeat(50);
    let contigs = [
        b"TGCCAACGTAGTATG".as_slice(),
        &sequence,
        &split,
        &sequence[..35],
    ];
    let artifact = build(tmp.path(), &contigs);
    for space in [SearchSpace::C2t, SearchSpace::G2a] {
        let bytes = fs::read(index_path(&artifact, space)).unwrap();
        assert_ne!(&bytes[24..32], &[0; 8]);
        check_meth(&bytes, &contigs, space);
    }
}

#[test]
fn converted_homopolymers_have_no_postings() {
    let tmp = tempdir().unwrap();
    let sequences = b"ACGT".map(|base| [base; 100]);
    let contigs = sequences.each_ref().map(|s| s.as_slice());
    let artifact = build(tmp.path(), &contigs);
    for space in [SearchSpace::C2t, SearchSpace::G2a] {
        let bytes = fs::read(index_path(&artifact, space)).unwrap();
        assert_eq!(&bytes[24..32], &[0; 8]);
        check_meth(&bytes, &contigs, space);
    }
}

#[test]
fn converted_indexes_reject_invalid_headers_lengths_and_directories() {
    let tmp = tempdir().unwrap();
    let artifact = build(
        tmp.path(),
        &[&b"GTAGTTCACTAGCGGATCCTGTCGCAGTACGTTGCTACGATGCCATCA".repeat(10)],
    );
    let reference = CanonicalReference::open(&artifact).unwrap();
    for space in [SearchSpace::C2t, SearchSpace::G2a] {
        let path = index_path(&artifact, space);
        let original = fs::read(&path).unwrap();
        SearchIndex::open(&artifact, space, &reference).unwrap();
        let reject = |bytes: &[u8]| {
            fs::write(&path, bytes).unwrap();
            assert!(SearchIndex::open(&artifact, space, &reference).is_err());
        };
        let mut stale = original.clone();
        stale[..8].copy_from_slice(b"CTLMETH1");
        reject(&stale);
        for len in [0, 7, 31, 32, original.len() - 1] {
            reject(&original[..len]);
        }
        for at in [0, 8, 9, 10, 11, 12, 13, 14, 15, 16, 24, 31] {
            let mut bytes = original.clone();
            bytes[at] ^= 3;
            reject(&bytes);
        }
        assert_eq!(original[9], 8);
        let count = u32::from_le_bytes(original[24..28].try_into().unwrap());
        assert!(count > 0);
        for (cell, value) in [(0, 1), (1, count + 1), (256, 0)] {
            let mut bytes = original.clone();
            let at = 32 + cell * 4;
            bytes[at..at + 4].copy_from_slice(&value.to_le_bytes());
            reject(&bytes);
        }
        let mut bytes = original.clone();
        bytes[36..40].copy_from_slice(&count.to_le_bytes());
        bytes[40..44].fill(0);
        reject(&bytes);
    }
}

#[test]
fn malformed_directory_bounds_and_partial_postings_are_rejected() {
    let tmp = tempdir().unwrap();
    let artifact = build(tmp.path(), &[b"ACGTACGTACGT"]);
    let reference = CanonicalReference::open(&artifact).unwrap();
    let path = index_path(&artifact, SearchSpace::Dna);
    let original = fs::read(&path).unwrap();
    let directory_end = (4_usize.pow(8) + 1) * 4;
    for (at, value) in [
        (0, 1),
        (8, 2),
        (directory_end - 4, 0),
        (directory_end - 4, u32::MAX),
    ] {
        let mut bytes = original.clone();
        bytes[at..at + 4].copy_from_slice(&value.to_le_bytes());
        fs::write(&path, bytes).unwrap();
        assert!(SearchIndex::open(&artifact, SearchSpace::Dna, &reference).is_err());
    }
    for n in [
        0,
        1,
        directory_end - 1,
        original.len() - 1,
        original.len() - 8,
    ] {
        fs::write(&path, &original[..n]).unwrap();
        assert!(SearchIndex::open(&artifact, SearchSpace::Dna, &reference).is_err());
    }
    let mut partial = original;
    partial.remove(directory_end);
    fs::write(&path, partial).unwrap();
    assert!(SearchIndex::open(&artifact, SearchSpace::Dna, &reference).is_err());
}
