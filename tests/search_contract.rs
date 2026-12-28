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
            let flank = |bases: &[u8], reverse: bool| {
                let mut digits = [3; 8];
                for (i, slot) in digits.iter_mut().enumerate().take(bases.len()) {
                    let base = if reverse {
                        bases[bases.len() - 1 - i]
                    } else {
                        bases[i]
                    };
                    let d = digit(space, base);
                    if space != SearchSpace::Dna && (i == 7 || d.is_none()) {
                        break;
                    }
                    *slot = d.unwrap_or(3);
                }
                digits
            };
            let left = flank(&contig[..start], true);
            let right = flank(&contig[after..], false);
            let context = right
                .into_iter()
                .chain(left.into_iter().rev())
                .fold(0, |value, b| (value << 2) | b);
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

    for (space, key_len, stride, radix) in [
        (SearchSpace::Dna, 8, 1, 4_u32),
        (SearchSpace::C2t, 9, 1, 3_u32),
        (SearchSpace::G2a, 9, 1, 3_u32),
    ] {
        let bytes = fs::read(index_path(&artifact, space)).unwrap();
        for other in &limited {
            assert_eq!(bytes, fs::read(index_path(other, space)).unwrap());
        }
        SearchIndex::open(&artifact, space, &reference).unwrap();
        check_postings(&bytes, &contigs, space, key_len, stride, radix);
    }
    check_artifact(&artifact).unwrap();
    for other in &limited {
        check_artifact(other).unwrap();
    }
}

// A converted flank stores a length-specific range of ternary words.
// Recover nearest-first digits and pad the missing positions with 3.
fn converted_flank(code: u32) -> [u32; 8] {
    let len = (0..=7).find(|&n| code < (3u32.pow(n + 1) - 1) / 2).unwrap();
    let word = code - (3u32.pow(len) - 1) / 2;
    let mut digits = [3; 8];
    for i in 0..len {
        digits[i as usize] = word / 3u32.pow(len - 1 - i) % 3;
    }
    digits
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
    let width = if space == SearchSpace::Dna { 8 } else { 7 };
    assert_eq!(read_offset(keys) * width, positions.len());
    for key in 0..keys {
        let start = read_offset(key);
        let end = read_offset(key + 1);
        let actual = positions[width * start..width * end]
            .chunks_exact(width)
            .map(|pair| {
                let position = u32::from_le_bytes(pair[..4].try_into().unwrap());
                let context = if space == SearchSpace::Dna {
                    u32::from_le_bytes(pair[4..].try_into().unwrap())
                } else {
                    let packed = u32::from_le_bytes([pair[4], pair[5], pair[6], 0]);
                    let left = converted_flank(packed & 0xfff);
                    let right = converted_flank(packed >> 12);
                    right
                        .into_iter()
                        .chain(left.into_iter().rev())
                        .fold(0, |value, b| (value << 2) | b)
                };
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

#[test]
fn converted_index_samples_every_third_position_for_ten_base_words() {
    let tmp = tempdir().unwrap();
    // Contig lengths and ambiguous runs have different phases modulo three.
    let repeat = b"ACGTTCAACNGTGACTTACCTT".repeat(8_500);
    let contigs = [b"TGCCAACGTAGTAT".as_slice(), repeat.as_slice()];
    let artifact = build(tmp.path(), &contigs);
    for space in [SearchSpace::C2t, SearchSpace::G2a] {
        let bytes = fs::read(index_path(&artifact, space)).unwrap();
        check_postings(&bytes, &contigs, space, 10, 3, 3);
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
