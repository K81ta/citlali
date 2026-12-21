use citlali::reference::{
    load_manifest, prepare_reference, prepare_reference_with_resources, PrepareResourceRequest,
};
use citlali::search::{SearchIndex, SearchSpace, INDEX_FILE_NAME, INDEX_SCHEMA_VERSION};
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
    let serial = temp.path().join("serial.ref");
    let serial_result = prepare_reference_with_resources(
        &temp.path().join("fixture.fa"),
        &serial,
        &PrepareResourceRequest {
            threads: Some(1),
            memory_bytes: Some(512 * 1024 * 1024),
        },
    )
    .unwrap();
    assert_eq!(serial_result.resource_plan.worker_count, 1);
    assert_eq!(
        serial_result.resource_plan.memory_budget_bytes,
        512 * 1024 * 1024
    );
    let reference_id = load_manifest(&artifact).unwrap().reference.id;
    assert_eq!(serial_result.reference_id, reference_id);

    for (space, key_len, stride, radix) in [
        (SearchSpace::Dna, 8, 1, 4_u32),
        (SearchSpace::C2t, 9, 2, 3_u32),
        (SearchSpace::G2a, 9, 2, 3_u32),
    ] {
        let bytes = fs::read(index_path(&artifact, space)).unwrap();
        assert_eq!(bytes, fs::read(index_path(&serial, space)).unwrap());
        SearchIndex::open(&artifact, space, &reference_id).unwrap();
        let mut expected = oracle(&contigs, space, key_len, stride, radix);
        assert_eq!(bytes[17..21], [key_len as u8, stride as u8, 4, 4]);

        let keys = radix.pow(key_len as u32) as usize;
        let directory = &bytes[80..80 + (keys + 1) * 4];
        let positions = &bytes[80 + (keys + 1) * 4..];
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
    check_artifact(&serial).unwrap();
}

#[test]
fn manifest_and_component_bytes_cover_all_search_spaces() {
    let temp = tempdir().unwrap();
    let artifact = build(temp.path(), &[b"ACGTNCCGT", b"TTAACC"]);
    let manifest = load_manifest(&artifact).unwrap();
    for component in [
        manifest.components.dna,
        manifest.components.c2t,
        manifest.components.g2a,
    ] {
        let component = component.complete().unwrap();
        assert!(component.bytes > 0);
        assert!(component.sha256.starts_with("sha256:"));
    }
    assert_eq!(check_artifact(&artifact).unwrap().1, [true; 3]);
}

#[test]
fn unsupported_search_schema_version_is_rejected_on_open() {
    let temp = tempdir().unwrap();
    let artifact = build(temp.path(), &[b"ACGTACGT"]);
    let path = index_path(&artifact, SearchSpace::Dna);
    let mut bytes = fs::read(&path).unwrap();
    bytes[8..12].copy_from_slice(&(INDEX_SCHEMA_VERSION + 1).to_le_bytes());
    fs::write(path, bytes).unwrap();
    let reference_id = load_manifest(&artifact).unwrap().reference.id;
    assert!(SearchIndex::open(&artifact, SearchSpace::Dna, &reference_id).is_err());
}

#[test]
fn search_payload_corruption_disagrees_with_manifest_checksum() {
    let temp = tempdir().unwrap();
    let artifact = build(temp.path(), &[b"ACGTACGT"]);
    let path = index_path(&artifact, SearchSpace::Dna);
    let mut bytes = fs::read(&path).unwrap();
    *bytes.last_mut().unwrap() ^= 1;
    fs::write(&path, &bytes).unwrap();
    assert!(check_artifact(&artifact).is_err());

    let reference_id = load_manifest(&artifact).unwrap().reference.id;
    bytes[80..84].copy_from_slice(&2_u32.to_le_bytes());
    fs::write(path, &bytes).unwrap();
    assert!(SearchIndex::open(&artifact, SearchSpace::Dna, &reference_id).is_err());
}
