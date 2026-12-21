use citlali::reference::{
    load_manifest, prepare_reference, prepare_reference_with_components, CanonicalReference,
    PrepareComponents, PrepareResourceRequest,
};
use citlali::search::{SearchIndex, SearchSpace};
use flate2::write::GzEncoder;
use flate2::Compression;
use serde_json::Value;
use std::fs::{self, File, OpenOptions};
use std::io::{Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::process::Command;
use tempfile::TempDir;

#[path = "support/reference_artifact.rs"]
mod reference_artifact;
use reference_artifact::check_artifact;

fn write_fasta(path: &Path, contents: &str) {
    fs::write(path, contents.as_bytes()).unwrap();
}

fn write_gzip(path: &Path, contents: &str) {
    let file = File::create(path).unwrap();
    let mut encoder = GzEncoder::new(file, Compression::default());
    encoder.write_all(contents.as_bytes()).unwrap();
    encoder.finish().unwrap();
}

fn build(root: &TempDir, label: &str, fasta: &str) -> PathBuf {
    let input = root.path().join(format!("{label}.fa"));
    let output = root.path().join(format!("{label}.ref"));
    write_fasta(&input, fasta);
    prepare_reference(&input, &output).unwrap();
    output
}

fn identity(root: &TempDir, label: &str, fasta: &str) -> String {
    let artifact = build(root, label, fasta);
    load_manifest(&artifact).unwrap().reference.id
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|byte| format!("{byte:02x}")).collect()
}

#[test]
fn plain_and_gzip_have_same_identity() {
    let root = tempfile::tempdir().unwrap();
    let fasta = ">chr1 description\nACmR\n>chr2\ntN\n";
    let plain = root.path().join("plain.fa");
    let gzip = root.path().join("compressed.fasta.gz");
    write_fasta(&plain, fasta);
    write_gzip(&gzip, fasta);
    let plain_out = root.path().join("plain-ref");
    let gzip_out = root.path().join("gzip-ref");
    let a = prepare_reference(&plain, &plain_out).unwrap();
    let b = prepare_reference(&gzip, &gzip_out).unwrap();
    assert_eq!(a.reference_id, b.reference_id);
}

#[test]
fn masked_odd_contig_boundaries_keep_their_packed_and_reference_identities() {
    let temp = tempfile::tempdir().unwrap();
    let first = "AcgTn".repeat(1641);
    let second = "tAGn".repeat(1025);
    let artifact = build(
        &temp,
        "long-contigs",
        &format!(">one\n{first}\n>two\n{second}\n"),
    );
    let (reference, _) = check_artifact(&artifact).unwrap();
    assert_eq!(
        reference.id,
        "sha256:fd48b76650dad510dc25c3e2ae30fd3d62462a93aafed4aa0f35790bead62322"
    );
    let reference = CanonicalReference::open(&artifact).unwrap();
    for (contig, bases) in reference.contigs().iter().zip([first, second]) {
        assert_eq!(
            contig.m5,
            md5::compute(bases.to_ascii_uppercase().as_bytes()).0
        );
    }
}

#[test]
fn line_wrapping_does_not_change_identity() {
    let root = tempfile::tempdir().unwrap();
    let a = identity(&root, "a", ">chr1\nACMGRS\nVTWYHKDBN\n");
    let b = identity(&root, "b", ">chr1 ignored\nAC\nMG\nRSV\nTWYHKDBN\n");
    assert_eq!(a, b);
}

#[test]
fn input_path_does_not_change_identity() {
    let root = tempfile::tempdir().unwrap();
    let left = root.path().join("left");
    let right = root.path().join("right");
    fs::create_dir(&left).unwrap();
    fs::create_dir(&right).unwrap();
    write_fasta(&left.join("x.fa"), ">chr1\nACGT\n");
    write_fasta(&right.join("y.fa"), ">chr1\nACGT\n");
    let a = prepare_reference(&left.join("x.fa"), &left.join("artifact")).unwrap();
    let b = prepare_reference(&right.join("y.fa"), &right.join("artifact")).unwrap();
    assert_eq!(a.reference_id, b.reference_id);
}

#[test]
fn contig_order_changes_identity() {
    let root = tempfile::tempdir().unwrap();
    let a = identity(&root, "a", ">a\nAC\n>b\nGT\n");
    let b = identity(&root, "b", ">b\nGT\n>a\nAC\n");
    assert_ne!(a, b);
}

#[test]
fn one_base_change_changes_identity() {
    let root = tempfile::tempdir().unwrap();
    let a = identity(&root, "a", ">chr1\nACGT\n");
    let b = identity(&root, "b", ">chr1\nACGA\n");
    assert_ne!(a, b);
}

#[test]
fn iupac_change_changes_identity() {
    let root = tempfile::tempdir().unwrap();
    let a = identity(&root, "a", ">chr1\nACMR\n");
    let b = identity(&root, "b", ">chr1\nACMS\n");
    assert_ne!(a, b);
}

#[test]
fn lowercase_change_changes_identity() {
    let root = tempfile::tempdir().unwrap();
    let a = identity(&root, "a", ">chr1\nACGT\n");
    let b = identity(&root, "b", ">chr1\nAcGT\n");
    assert_ne!(a, b);
}

#[test]
fn duplicate_contig_id_is_rejected_and_target_is_not_completed() {
    let root = tempfile::tempdir().unwrap();
    let input = root.path().join("bad.fa");
    let output = root.path().join("artifact");
    write_fasta(&input, ">chr1\nA\n>chr1 duplicate\nC\n");
    assert!(prepare_reference(&input, &output).is_err());
    assert!(!output.exists());
}

#[test]
fn invalid_sam_reference_name_is_rejected() {
    let root = tempfile::tempdir().unwrap();
    let input = root.path().join("bad.fa");
    write_fasta(&input, ">chr[1]\nACGT\n");
    assert!(prepare_reference(&input, &root.path().join("artifact")).is_err());
}

#[test]
fn invalid_fasta_is_rejected() {
    for (name, fasta) in [("missing-prefix", "ACGT\n"), ("missing-name", ">\nACGT\n")] {
        let root = tempfile::tempdir().unwrap();
        let input = root.path().join(format!("{name}.fa"));
        let output = root.path().join("artifact");
        write_fasta(&input, fasta);
        assert!(prepare_reference(&input, &output).is_err());
        assert!(!output.exists());
    }
}

#[test]
fn empty_contig_is_rejected() {
    let root = tempfile::tempdir().unwrap();
    let input = root.path().join("bad.fa");
    write_fasta(&input, ">chr1\n>chr2\nA\n");
    assert!(prepare_reference(&input, &root.path().join("artifact")).is_err());
}

#[test]
fn invalid_base_is_rejected() {
    let root = tempfile::tempdir().unwrap();
    let input = root.path().join("bad.fa");
    write_fasta(&input, ">chr1\nACGU\n");
    assert!(prepare_reference(&input, &root.path().join("artifact")).is_err());
}

#[test]
fn all_fifteen_iupac_codes_roundtrip() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "all", ">chr1\nACMGRSVTWYHKDBN\n");
    let reference = CanonicalReference::open(&artifact).unwrap();
    assert_eq!(
        reference.sequence_by_internal_id(0, 0, 15).unwrap(),
        b"ACMGRSVTWYHKDBN"
    );
    check_artifact(&artifact).unwrap();
}

#[test]
fn soft_mask_roundtrip() {
    let root = tempfile::tempdir().unwrap();
    let sequence = "aCmGrSvTwYhKdBn";
    let artifact = build(&root, "mask", &format!(">chr1\n{sequence}\n"));
    let expected: Vec<bool> = sequence
        .bytes()
        .map(|byte| byte.is_ascii_lowercase())
        .collect();
    let mask = fs::read(artifact.join("reference/mask.bin")).unwrap();
    let actual: Vec<_> = (0..sequence.len())
        .map(|i| mask[i / 8] & (128 >> (i % 8)) != 0)
        .collect();
    assert_eq!(actual, expected);
}

#[test]
fn odd_number_of_bases_uses_zero_low_nibble() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "odd", ">chr1\nACG\n");
    assert_eq!(
        fs::read(artifact.join("reference/bases.bin")).unwrap(),
        [0x12, 0x40]
    );
    check_artifact(&artifact).unwrap();
}

#[test]
fn non_multiple_of_eight_mask_uses_zero_unused_bits() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "mask", ">chr1\naCGTa\n");
    assert_eq!(
        fs::read(artifact.join("reference/mask.bin")).unwrap(),
        [0x88]
    );
    check_artifact(&artifact).unwrap();
}

#[test]
fn contig_boundary_has_no_base_or_mask_padding() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "boundary", ">a\nA\n>b\nCg\n");
    assert_eq!(
        fs::read(artifact.join("reference/bases.bin")).unwrap(),
        [0x12, 0x40]
    );
    assert_eq!(
        fs::read(artifact.join("reference/mask.bin")).unwrap(),
        [0x20]
    );
    let reference = CanonicalReference::open(&artifact).unwrap();
    assert_eq!(reference.sequence_by_internal_id(0, 0, 1).unwrap(), b"A");
    assert_eq!(reference.sequence_by_internal_id(1, 0, 2).unwrap(), b"CG");
}

#[test]
fn string_pool_and_internal_ids_roundtrip() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(
        &root,
        "pool",
        ">chrOne note\nA\n>chrTwo\nC\n>chrThree x\nG\n",
    );
    let reference = CanonicalReference::open(&artifact).unwrap();
    let names: Vec<&str> = reference
        .contigs()
        .iter()
        .map(|record| record.name.as_str())
        .collect();
    assert_eq!(names, ["chrOne", "chrTwo", "chrThree"]);
    assert_eq!(reference.contigs()[0].internal_id, 0);
    assert_eq!(reference.contigs()[1].internal_id, 1);
    assert_eq!(reference.contigs()[2].internal_id, 2);
}

#[test]
fn first_and_last_base_random_access() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "random", ">chr1\nACMGN\n");
    let reference = CanonicalReference::open(&artifact).unwrap();
    assert_eq!(reference.sequence_by_internal_id(0, 0, 1).unwrap(), b"A");
    assert_eq!(reference.sequence_by_internal_id(0, 4, 1).unwrap(), b"N");
}

#[test]
fn cross_contig_access_is_rejected() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "cross", ">a\nA\n>b\nC\n");
    let reference = CanonicalReference::open(&artifact).unwrap();
    assert!(reference.sequence_by_internal_id(0, 0, 2).is_err());
}

#[test]
fn m5_known_answer() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "m5", ">chr1\naCgTaCgT\n");
    let reference = CanonicalReference::open(&artifact).unwrap();
    assert_eq!(
        hex(&reference.contigs()[0].m5),
        "cc0af3a4fedb18378b4b57b98068e69f"
    );
}

#[test]
fn contig_header_known_answer() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "header", ">chr1\nACmR\n>chr2\ntN\n");
    let bytes = fs::read(artifact.join("reference/contigs.bin")).unwrap();
    assert_eq!(
        hex(&bytes[..48]),
        "4349544c5245460001000000300000003000000002000000000000000600000000000000080000000000000000000000"
    );
}

#[test]
fn unsupported_artifact_version_is_rejected() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "major", ">chr1\nACGT\n");
    let path = artifact.join("reference/contigs.bin");
    let mut file = OpenOptions::new().write(true).open(path).unwrap();
    file.seek(SeekFrom::Start(8)).unwrap();
    file.write_all(&2_u16.to_le_bytes()).unwrap();
    assert!(CanonicalReference::open(&artifact).is_err());
}

#[test]
fn corrupt_header_is_rejected() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "corrupt", ">chr1\nACGT\n");
    let path = artifact.join("reference/contigs.bin");
    let mut file = OpenOptions::new().write(true).open(path).unwrap();
    file.seek(SeekFrom::Start(0)).unwrap();
    file.write_all(b"X").unwrap();
    assert!(CanonicalReference::open(&artifact).is_err());
}

#[test]
fn truncated_contigs_is_rejected() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "truncated", ">chr1\nACGT\n");
    let path = artifact.join("reference/contigs.bin");
    OpenOptions::new()
        .write(true)
        .open(path)
        .unwrap()
        .set_len(47)
        .unwrap();
    assert!(CanonicalReference::open(&artifact).is_err());
}

#[test]
fn truncated_bases_is_rejected() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "truncated", ">chr1\nACGT\n");
    let path = artifact.join("reference/bases.bin");
    OpenOptions::new()
        .write(true)
        .open(path)
        .unwrap()
        .set_len(1)
        .unwrap();
    assert!(CanonicalReference::open(&artifact).is_err());
}

#[test]
fn truncated_mask_is_rejected() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "truncated", ">chr1\nACGTACGTN\n");
    let path = artifact.join("reference/mask.bin");
    OpenOptions::new()
        .write(true)
        .open(path)
        .unwrap()
        .set_len(1)
        .unwrap();
    assert!(CanonicalReference::open(&artifact).is_err());
}

#[test]
fn nonzero_mask_padding_is_rejected_on_open() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "padding", ">chr1\nACG\n");
    fs::write(artifact.join("reference/mask.bin"), [1]).unwrap();
    let Err(error) = CanonicalReference::open(&artifact) else {
        panic!("nonzero mask padding was accepted");
    };
    assert!(error.to_string().contains("unused mask.bin bits"));
}

#[test]
fn component_checksum_corruption_is_detected() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "checksum", ">chr1\nACGT\n");
    let path = artifact.join("reference/bases.bin");
    let mut file = OpenOptions::new()
        .read(true)
        .write(true)
        .open(path)
        .unwrap();
    let mut byte = [0_u8; 1];
    file.read_exact(&mut byte).unwrap();
    byte[0] ^= 0x10;
    file.seek(SeekFrom::Start(0)).unwrap();
    file.write_all(&byte).unwrap();
    assert!(check_artifact(&artifact).is_err());
}

#[test]
fn reference_identity_known_answer() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "answer", ">chr1 description\nACmR\n>chr2\ntN\n");
    assert_eq!(
        load_manifest(&artifact).unwrap().reference.id,
        "sha256:54084f98485530fd02acc574bb600da17545bd9fc8d8967fe5f0308efa0c7bc1"
    );
    check_artifact(&artifact).unwrap();
}

#[test]
fn incomplete_artifact_is_rejected() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "incomplete", ">chr1\nACGT\n");
    fs::remove_file(artifact.join("reference/mask.bin")).unwrap();
    assert!(CanonicalReference::open(&artifact).is_err());
}

#[test]
fn search_component_header_reference_identity_mismatch_is_rejected() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "search", ">chr1\nACGT\n");
    let path = artifact.join("search/dna/index.bin");
    let mut file = OpenOptions::new()
        .read(true)
        .write(true)
        .open(path)
        .unwrap();
    file.seek(SeekFrom::Start(24)).unwrap();
    file.write_all(&[0_u8; 32]).unwrap();
    let manifest = load_manifest(&artifact).unwrap();
    assert!(SearchIndex::open(&artifact, SearchSpace::Dna, &manifest.reference.id).is_err());
}

#[test]
fn complete_search_component_missing_required_metadata_is_rejected() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "search", ">chr1\nACGT\n");
    let manifest_path = artifact.join("manifest.json");
    let mut value: Value = serde_json::from_slice(&fs::read(&manifest_path).unwrap()).unwrap();
    value["components"]["dna"]["identity"]["sha256"] = Value::Null;
    fs::write(&manifest_path, serde_json::to_vec_pretty(&value).unwrap()).unwrap();
    assert!(CanonicalReference::open(&artifact).is_err());
}

#[test]
fn absent_search_component_with_completion_metadata_is_rejected() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "search", ">chr1\nACGT\n");
    let manifest_path = artifact.join("manifest.json");
    let mut value: Value = serde_json::from_slice(&fs::read(&manifest_path).unwrap()).unwrap();
    value["components"]["dna"] = serde_json::json!({
        "state": "absent",
        "identity": {
            "bytes": 0,
            "sha256": format!("sha256:{}", "0".repeat(64))
        }
    });
    fs::write(&manifest_path, serde_json::to_vec_pretty(&value).unwrap()).unwrap();
    assert!(CanonicalReference::open(&artifact).is_err());
}

#[test]
fn completed_search_manifest_identity_is_minimal() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "search", ">chr1\nACGT\n");
    let value: Value =
        serde_json::from_slice(&fs::read(artifact.join("manifest.json")).unwrap()).unwrap();
    let dna = value["components"]["dna"].as_object().unwrap();
    assert_eq!(dna.len(), 2);
    assert_eq!(dna["state"], Value::String("complete".to_owned()));
    let identity = dna["identity"].as_object().unwrap();
    assert_eq!(identity.len(), 2);
    assert!(identity.contains_key("bytes"));
    assert!(identity.contains_key("sha256"));
}

#[test]
fn manifest_escape_path_is_rejected() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "escape", ">chr1\nACGT\n");
    let manifest_path = artifact.join("manifest.json");
    let mut value: Value = serde_json::from_slice(&fs::read(&manifest_path).unwrap()).unwrap();
    value["components"]["bases"]["path"] = Value::String("../bases.bin".to_owned());
    fs::write(&manifest_path, serde_json::to_vec_pretty(&value).unwrap()).unwrap();
    assert!(CanonicalReference::open(&artifact).is_err());
}

#[test]
fn explicit_output_is_exact_target_and_existing_target_is_rejected() {
    let root = tempfile::tempdir().unwrap();
    let input = root.path().join("input.fa");
    write_fasta(&input, ">chr1\nACGT\n");
    let output = root.path().join("chosen-directory");
    let outcome = prepare_reference(&input, &output).unwrap();
    assert_eq!(outcome.output, output);
    assert!(prepare_reference(&input, &output).is_err());
}

#[test]
fn cli_prepare_smoke() {
    let root = tempfile::tempdir().unwrap();
    write_fasta(
        &root.path().join("ARS-UCD1.3.fa"),
        ">chr1\nACmR\n>chr2\ntN\n",
    );
    let binary = env!("CARGO_BIN_EXE_citlali");

    let prepare = Command::new(binary)
        .current_dir(root.path())
        .args([
            "prepare",
            "ARS-UCD1.3.fa",
            "-o",
            "prepared-reference",
            "--mem",
            "512MiB",
        ])
        .output()
        .unwrap();
    assert!(
        prepare.status.success(),
        "{}",
        String::from_utf8_lossy(&prepare.stderr)
    );
    assert!(prepare.stdout.is_empty());
    let artifact = root.path().join("prepared-reference");
    assert!(artifact.join("manifest.json").is_file());
    assert!(artifact.join("reference/contigs.bin").is_file());
    assert!(artifact.join("reference/bases.bin").is_file());
    assert!(artifact.join("reference/mask.bin").is_file());
    assert!(artifact.join("search/dna/index.bin").is_file());
}

#[test]
fn prepare_component_selection_is_exact_and_verifiable() {
    let temp = tempfile::tempdir().unwrap();
    let fasta = temp.path().join("reference.fa");
    write_fasta(&fasta, ">chr1\nACGTTTACGACGTN\n>chr2\nAAGCCGTACGTT\n");

    let all = temp.path().join("all");
    let dna = temp.path().join("dna");
    let meth = temp.path().join("meth");
    prepare_reference(&fasta, &all).unwrap();
    prepare_reference_with_components(
        &fasta,
        &dna,
        &PrepareResourceRequest::default(),
        PrepareComponents::Dna,
    )
    .unwrap();
    prepare_reference_with_components(
        &fasta,
        &meth,
        &PrepareResourceRequest::default(),
        PrepareComponents::Meth,
    )
    .unwrap();

    let expected = [
        (&all, [true, true, true]),
        (&dna, [true, false, false]),
        (&meth, [false, true, true]),
    ];
    let id = load_manifest(&all).unwrap().reference.id;
    for (path, presence) in expected {
        let (summary, present) = check_artifact(path).unwrap();
        assert_eq!(present, presence);
        assert_eq!(summary.id, id);
        let manifest = load_manifest(path).unwrap();
        let expected_rank = presence[1];
        assert_eq!(manifest.components.cpg_rank.is_some(), expected_rank);
        assert_eq!(path.join("reference/cpg-rank.bin").is_file(), expected_rank);
        for (space, should_exist) in ["dna", "c2t", "g2a"].into_iter().zip(presence) {
            assert_eq!(
                path.join(format!("search/{space}/index.bin")).exists(),
                should_exist,
                "{path:?}/{space}"
            );
        }
    }

    for (path, space) in [(&dna, "dna"), (&meth, "c2t"), (&meth, "g2a")] {
        assert_eq!(
            fs::read(path.join(format!("search/{space}/index.bin"))).unwrap(),
            fs::read(all.join(format!("search/{space}/index.bin"))).unwrap()
        );
    }
}

#[test]
fn cli_prepare_rejects_unknown_index() {
    let result = Command::new(env!("CARGO_BIN_EXE_citlali"))
        .args(["prepare", "reference.fa", "-o", "ref", "-i", "dna,typo"])
        .output()
        .unwrap();
    assert_eq!(result.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&result.stderr).contains("invalid value"));
}
