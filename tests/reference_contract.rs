use citlali::reference::{
    load_manifest, prepare_reference, prepare_reference_with_components, CanonicalReference,
    PrepareComponents, PrepareResourceRequest,
};
use serde_json::Value;
use std::fs::{self, OpenOptions};
use std::path::{Path, PathBuf};
use std::process::Command;
use tempfile::TempDir;

#[path = "support/reference_artifact.rs"]
mod reference_artifact;
use reference_artifact::check_artifact;

fn write_fasta(path: &Path, contents: &str) {
    fs::write(path, contents.as_bytes()).unwrap();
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
    CanonicalReference::open(&artifact)
        .unwrap()
        .reference_id()
        .to_owned()
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|byte| format!("{byte:02x}")).collect()
}

#[test]
fn per_contig_m5_and_reference_id_span_buffer_and_contig_boundaries() {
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
        reference,
        "sha256:0473ce0b3e4f0dc0ac3bf784f16e1b529e80480c5892948e1873d4e76d7ebea0"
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
fn contig_name_changes_identity() {
    let root = tempfile::tempdir().unwrap();
    let a = identity(&root, "a", ">chr1\nACGT\n");
    let b = identity(&root, "b", ">Chr1\nACGT\n");
    assert_ne!(a, b);
}

#[test]
fn base_case_does_not_change_the_prepared_reference_or_indexes() {
    let root = tempfile::tempdir().unwrap();
    // Include every IUPAC code, and a definite stretch long enough to populate all three indexes.
    let mixed = "aCmGrSvTwYhKdBnaCgTtGgCaAcTaCgGTAGTTCACTAGCGGATCCTGTCGCAGTACGTTGCTACGATGCCATCA";
    let prepare = |name, sequence| build(&root, name, &format!(">chr1\n{sequence}\n"));
    let upper = prepare("upper", mixed.to_ascii_uppercase());
    for (space, magic) in [
        ("dna", b"CTLDNA01"),
        ("c2t", b"CTLMETH1"),
        ("g2a", b"CTLMETH1"),
    ] {
        let component = fs::read(upper.join(format!("search/{space}/index.bin"))).unwrap();
        assert_eq!(&component[..8], magic);
        assert_ne!(&component[24..32], &[0; 8]);
    }
    for (label, sequence) in [
        ("lower", mixed.to_ascii_lowercase()),
        ("mixed", mixed.to_owned()),
    ] {
        let artifact = prepare(label, sequence);
        assert_eq!(
            load_manifest(&artifact).unwrap(),
            load_manifest(&upper).unwrap()
        );
        for path in [
            "manifest.json",
            "reference/bases.bin",
            "reference/cpg-rank.bin",
            "reference/cpg-dictionary.tsv",
            "search/dna/index.bin",
            "search/c2t/index.bin",
            "search/g2a/index.bin",
        ] {
            assert_eq!(
                fs::read(artifact.join(path)).unwrap(),
                fs::read(upper.join(path)).unwrap(),
                "{label}: {path}"
            );
        }
    }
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
    for (name, fasta) in [
        ("missing-prefix", "ACGT\n"),
        ("missing-name", ">\nACGT\n"),
        ("embedded-header", ">a\nACGT>b\nTGCA\n"),
        ("bare-cr", ">a\nACGT\rTGCA\n"),
        ("trailing-cr", ">a\nACGT\r"),
    ] {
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
fn contig_boundary_has_no_base_padding() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "boundary", ">a\nA\n>b\nCg\n");
    assert_eq!(
        fs::read(artifact.join("reference/bases.bin")).unwrap(),
        [0x12, 0x40]
    );
    let reference = CanonicalReference::open(&artifact).unwrap();
    assert_eq!(reference.sequence_by_internal_id(0, 0, 1).unwrap(), b"A");
    assert_eq!(reference.sequence_by_internal_id(1, 0, 2).unwrap(), b"CG");
}

#[test]
fn contig_names_and_internal_ids_roundtrip() {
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
fn manifest_contains_only_the_format_and_ordered_contig_dictionary() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "manifest", ">chr1\nACmR\n>chr2\ntN\n");
    let json: Value =
        serde_json::from_slice(&fs::read(artifact.join("manifest.json")).unwrap()).unwrap();
    assert_eq!(
        json,
        serde_json::json!({
            "format": 5,
            "contigs": [
                {"name": "chr1", "length": 4, "m5": format!("{:x}", md5::compute(b"ACMR"))},
                {"name": "chr2", "length": 2, "m5": format!("{:x}", md5::compute(b"TN"))}
            ]
        })
    );
    assert!(!artifact.join("reference/contigs.bin").exists());
}

#[test]
fn unsupported_formats_report_how_to_rebuild_before_opening_components() {
    let dir = tempfile::tempdir().unwrap();
    for manifest in [
        r#"{"components":{},"format":{"type":"reference","version":1}}"#,
        r#"{"format":4,"contigs":[{"name":"one","length":1,"m5":"7fc56270e7a70fa81a5935b72eacbe29"}]}"#,
        r#"{"format":6,"contigs":[]}"#,
    ] {
        fs::write(dir.path().join("manifest.json"), manifest).unwrap();
        let error = load_manifest(dir.path()).unwrap_err().to_string();
        assert!(
            error.contains("unsupported") && error.contains("citlali prepare"),
            "{error}"
        );
    }
}

#[test]
fn invalid_or_ambiguous_manifest_contig_dictionaries_are_rejected() {
    let root = tempfile::tempdir().unwrap();
    let record =
        |name, length| serde_json::json!({"name":name, "length":length, "m5":"0".repeat(32)});
    let first = record("chr1", 4u64);
    for records in [
        vec![],
        vec![record("*", 1)],
        vec![record("chr1", 0)],
        vec![first.clone(), first],
        vec![record("a", u64::MAX), record("b", 1)],
        vec![serde_json::json!({"name":"chr1","length":1,"m5":"not-a-digest"})],
    ] {
        fs::write(
            root.path().join("manifest.json"),
            serde_json::to_vec(&serde_json::json!({"format":5,"contigs":records})).unwrap(),
        )
        .unwrap();
        assert!(load_manifest(root.path()).is_err());
    }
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
fn malformed_packed_base_padding_is_rejected() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "padding", ">chr1\nACG\n");
    fs::write(artifact.join("reference/bases.bin"), [0x12, 0x41]).unwrap();
    assert!(CanonicalReference::open(&artifact).is_err());
}

#[test]
fn reference_identity_known_answer() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "answer", ">chr1 description\nACmR\n>chr2\ntN\n");
    assert_eq!(
        CanonicalReference::open(&artifact)
            .unwrap()
            .reference_id()
            .to_owned(),
        "sha256:98a8037ff98fd78da75d0a100a24f422d0e7d7ae628e89f55b3221a5e77d2d1d"
    );
    check_artifact(&artifact).unwrap();
}

#[test]
fn incomplete_artifact_is_rejected() {
    let root = tempfile::tempdir().unwrap();
    let artifact = build(&root, "incomplete", ">chr1\nACGT\n");
    fs::remove_file(artifact.join("reference/bases.bin")).unwrap();
    assert!(CanonicalReference::open(&artifact).is_err());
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
    assert!(
        String::from_utf8_lossy(&prepare.stderr).ends_with("citlali: built indexes: dna, meth\n")
    );
    let artifact = root.path().join("prepared-reference");
    assert!(artifact.join("manifest.json").is_file());
    let mut files: Vec<_> = fs::read_dir(artifact.join("reference"))
        .unwrap()
        .map(|entry| entry.unwrap().file_name())
        .collect();
    files.sort();
    assert_eq!(files, ["bases.bin", "cpg-dictionary.tsv", "cpg-rank.bin"]);
    assert!(artifact.join("search/dna/index.bin").is_file());
}

#[test]
fn prepare_component_selection_is_exact_and_verifiable() {
    let temp = tempfile::tempdir().unwrap();
    let fasta = temp.path().join("reference.fa");
    // A zero-CpG contig stays in the dictionary but takes no ordinal. Omitting
    // the scaffold, as wgbstools init_genome does, would move chr2 from 5 to 4.
    write_fasta(
        &fasta,
        ">chr1\nACGTTTACGACGTC\n>scaffold\nGc\ng\n>chrX\nAA\n>chr2\nAAGCCGTACGTT\n",
    );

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
    let id = CanonicalReference::open(&all)
        .unwrap()
        .reference_id()
        .to_owned();
    for (path, presence) in expected {
        let (summary, present) = check_artifact(path).unwrap();
        assert_eq!(present, presence);
        assert_eq!(summary, id);
        let expected_rank = presence[1];
        assert_eq!(path.join("reference/cpg-rank.bin").is_file(), expected_rank);
        let dictionary = path.join("reference/cpg-dictionary.tsv");
        if expected_rank {
            assert_eq!(
                fs::read_to_string(dictionary).unwrap(),
                "contig\tcpg_count\tfirst_cpg\nchr1\t3\t1\nscaffold\t1\t4\nchrX\t0\t.\nchr2\t2\t5\n"
            );
        } else {
            assert!(!dictionary.exists());
        }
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
