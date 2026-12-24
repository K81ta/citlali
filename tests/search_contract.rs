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
    // The small budget holds DNA alone, then C2T and G2A together.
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
        (SearchSpace::C2t, 9, 2, 3_u32),
        (SearchSpace::G2a, 9, 2, 3_u32),
    ] {
        let bytes = fs::read(index_path(&artifact, space)).unwrap();
        for other in &limited {
            assert_eq!(bytes, fs::read(index_path(other, space)).unwrap());
        }
        SearchIndex::open(&artifact, space, &reference).unwrap();
        let mut expected = oracle(&contigs, space, key_len, stride, radix);

        let keys = radix.pow(key_len as u32) as usize;
        let directory = &bytes[..(keys + 1) * 4];
        let positions = &bytes[(keys + 1) * 4..bytes.len() - 32];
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
    check_artifact(&artifact).unwrap();
    for other in &limited {
        check_artifact(other).unwrap();
    }
}

#[test]
fn same_geometry_foreign_indexes_and_swapped_conversion_indexes_are_rejected() {
    let temp = tempdir().unwrap();
    let other = tempdir().unwrap();
    let artifact = build(temp.path(), &[b"ACGTACGTTCGA"]);
    let foreign = build(other.path(), &[b"TCCGATGCAAGT"]);
    let reference = CanonicalReference::open(&artifact).unwrap();
    let first = index_path(&artifact, SearchSpace::C2t);
    let second = index_path(&artifact, SearchSpace::G2a);
    let wrong_genome = index_path(&foreign, SearchSpace::C2t);
    for source in [&second, &wrong_genome] {
        assert_eq!(
            fs::metadata(&first).unwrap().len(),
            fs::metadata(source).unwrap().len()
        );
        fs::copy(source, &first).unwrap();
        assert!(SearchIndex::open(&artifact, SearchSpace::C2t, &reference).is_err());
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
    for n in [0, 1, directory_end - 1, original.len() - 1] {
        fs::write(&path, &original[..n]).unwrap();
        assert!(SearchIndex::open(&artifact, SearchSpace::Dna, &reference).is_err());
    }
    let mut partial = original;
    partial.remove(directory_end);
    fs::write(&path, partial).unwrap();
    assert!(SearchIndex::open(&artifact, SearchSpace::Dna, &reference).is_err());
}
