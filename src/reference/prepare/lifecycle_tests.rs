use super::{prepare_lock_path, PREPARE_TEMP_PREFIX};
use crate::reference::{load_manifest, prepare_reference, CanonicalReference};
use crate::search::{SearchIndex, SearchSpace};
use flate2::write::GzEncoder;
use flate2::Compression;
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use tempfile::tempdir;

fn write_fixture(path: &Path) {
    fs::write(
        path,
        b">chr1\nACGTACGTNNACCGTTACGTACGT\n>chr2\nTTTCCCGGGAAATTTCCCGGGAAA\n",
    )
    .unwrap();
}

fn temp_siblings(parent: &Path) -> Vec<PathBuf> {
    fs::read_dir(parent)
        .unwrap()
        .filter_map(|entry| {
            let entry = entry.unwrap();
            let name = entry.file_name();
            name.to_string_lossy()
                .starts_with(PREPARE_TEMP_PREFIX)
                .then(|| entry.path())
        })
        .collect()
}

fn gzip_member(bytes: &[u8]) -> Vec<u8> {
    let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
    encoder.write_all(bytes).unwrap();
    encoder.finish().unwrap()
}

#[test]
fn fresh_prepare_ignores_stale_sibling_and_publishes_one_complete_artifact() {
    let temp = tempdir().unwrap();
    let fasta = temp.path().join("reference.fa");
    let target = temp.path().join("reference.ref");
    write_fixture(&fasta);

    let stale = temp.path().join(format!("{PREPARE_TEMP_PREFIX}stale"));
    fs::create_dir(&stale).unwrap();
    fs::write(stale.join("prepare.json"), b"legacy state").unwrap();
    fs::write(stale.join("sentinel"), b"keep").unwrap();

    prepare_reference(&fasta, &target).unwrap();

    assert_eq!(fs::read(stale.join("sentinel")).unwrap(), b"keep");
    assert_eq!(temp_siblings(temp.path()), vec![stale]);
    assert!(!target.join("prepare.json").exists());
    let manifest = load_manifest(&target).unwrap();
    assert!(manifest.components.dna.is_complete());
    assert!(manifest.components.c2t.is_complete());
    assert!(manifest.components.g2a.is_complete());
    let reference = CanonicalReference::open(&target).unwrap();
    for space in SearchSpace::ALL {
        SearchIndex::open(&target, space, reference.reference_id()).unwrap();
    }
}

#[test]
fn failed_prepare_removes_only_its_own_temporary_artifact() {
    let temp = tempdir().unwrap();
    let fasta = temp.path().join("invalid.fa");
    let target = temp.path().join("reference.ref");
    fs::write(&fasta, b">chr1\nACGU\n").unwrap();

    let stale = temp.path().join(format!("{PREPARE_TEMP_PREFIX}old"));
    fs::create_dir(&stale).unwrap();
    fs::write(stale.join("sentinel"), b"keep").unwrap();

    assert!(prepare_reference(&fasta, &target).is_err());
    assert!(!target.exists());
    assert_eq!(fs::read(stale.join("sentinel")).unwrap(), b"keep");
    assert_eq!(temp_siblings(temp.path()), vec![stale]);
    assert!(prepare_lock_path(temp.path(), target.file_name().unwrap()).is_file());
}

#[test]
fn existing_file_and_directory_targets_are_preserved() {
    let temp = tempdir().unwrap();
    let fasta = temp.path().join("reference.fa");
    write_fixture(&fasta);

    let file_target = temp.path().join("file.ref");
    fs::write(&file_target, b"existing file").unwrap();
    assert!(prepare_reference(&fasta, &file_target).is_err());
    assert_eq!(fs::read(&file_target).unwrap(), b"existing file");

    let empty_dir_target = temp.path().join("empty-directory.ref");
    fs::create_dir(&empty_dir_target).unwrap();
    assert!(prepare_reference(&fasta, &empty_dir_target).is_err());
    assert_eq!(fs::read_dir(&empty_dir_target).unwrap().count(), 0);

    let dir_target = temp.path().join("directory.ref");
    fs::create_dir(&dir_target).unwrap();
    fs::write(dir_target.join("sentinel"), b"existing directory").unwrap();
    assert!(prepare_reference(&fasta, &dir_target).is_err());
    assert_eq!(
        fs::read(dir_target.join("sentinel")).unwrap(),
        b"existing directory"
    );
}

#[cfg(unix)]
#[test]
fn symlink_and_broken_symlink_targets_are_preserved() {
    use std::os::unix::fs::symlink;

    let temp = tempdir().unwrap();
    let fasta = temp.path().join("reference.fa");
    write_fixture(&fasta);

    let real = temp.path().join("real");
    fs::create_dir(&real).unwrap();
    fs::write(real.join("sentinel"), b"real").unwrap();
    let link = temp.path().join("link.ref");
    symlink(&real, &link).unwrap();
    assert!(prepare_reference(&fasta, &link).is_err());
    assert_eq!(fs::read(real.join("sentinel")).unwrap(), b"real");
    assert!(fs::symlink_metadata(&link)
        .unwrap()
        .file_type()
        .is_symlink());

    let broken = temp.path().join("broken.ref");
    symlink(temp.path().join("missing"), &broken).unwrap();
    assert!(prepare_reference(&fasta, &broken).is_err());
    assert!(fs::symlink_metadata(&broken)
        .unwrap()
        .file_type()
        .is_symlink());
}

#[test]
fn concatenated_gzip_and_plain_fasta_produce_identical_artifacts() {
    let temp = tempdir().unwrap();
    let plain = temp.path().join("reference.fa");
    let gzip = temp.path().join("reference.fa.gz");
    let plain_out = temp.path().join("plain.ref");
    let gzip_out = temp.path().join("gzip.ref");
    let first = b">chr1\nACGTACGTNN\n";
    let second = b">chr2\nTTTCCCGGGAAA\n";
    let mut bytes = first.to_vec();
    bytes.extend_from_slice(second);
    fs::write(&plain, &bytes).unwrap();

    let mut compressed = gzip_member(first);
    compressed.extend_from_slice(&gzip_member(second));
    fs::write(&gzip, compressed).unwrap();

    prepare_reference(&plain, &plain_out).unwrap();
    prepare_reference(&gzip, &gzip_out).unwrap();

    assert_eq!(
        load_manifest(&plain_out).unwrap(),
        load_manifest(&gzip_out).unwrap()
    );
    for path in [
        "reference/contigs.bin",
        "reference/bases.bin",
        "reference/mask.bin",
        "search/dna/index.bin",
        "search/c2t/index.bin",
        "search/g2a/index.bin",
        "manifest.json",
    ] {
        assert_eq!(
            fs::read(plain_out.join(path)).unwrap(),
            fs::read(gzip_out.join(path)).unwrap(),
            "{path}"
        );
    }
}
