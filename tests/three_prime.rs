//! CLI regression: end settings select intervals on the original fragment.
#[path = "support/bam.rs"]
mod bam;
#[path = "support/sequence.rs"]
mod sequence;

use sequence::reverse_complement;
use std::fs;
use std::io::Read;
use std::path::Path;
use std::process::Command;

const REFERENCE: &[u8] = b"GGAATTTTGTAGTTCACTAGCGGATCCTGTCGCAGTACGTTGCTACGATGCCATCACATGCTGGAAGCGA";

fn run(args: &[&str]) {
    let output = Command::new(env!("CARGO_BIN_EXE_citlali"))
        .args(args)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

fn coverage_starts(root: &Path) -> Vec<usize> {
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(root.join("methylation.cov.gz")).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    text.lines()
        .map(|line| line.split('\t').nth(1).unwrap().parse().unwrap())
        .collect()
}

fn prepare_reference(root: &Path) -> std::path::PathBuf {
    let fasta = root.join("input.fa");
    let reference = root.join("ref");
    fs::write(&fasta, [b">chr1\n".as_slice(), REFERENCE, b"\n"].concat()).unwrap();
    run(&[
        "prepare",
        fasta.to_str().unwrap(),
        "-o",
        reference.to_str().unwrap(),
        "-t",
        "1",
        "-m",
        "512MiB",
    ]);
    reference
}

fn converted_reference() -> Vec<u8> {
    REFERENCE
        .iter()
        .map(|&base| if base == b'C' { b'T' } else { base })
        .collect()
}

fn write_pair(root: &Path, r1: &[u8], r2: &[u8]) -> [std::path::PathBuf; 2] {
    let paths = [root.join("reads1.fq"), root.join("reads2.fq")];
    for (mate, (filename, read)) in paths.iter().zip([r1, r2]).enumerate() {
        fs::write(
            filename,
            format!(
                "@pair/{}\n{}\n{}\n{}\n",
                mate + 1,
                std::str::from_utf8(read).unwrap(),
                "+",
                "I".repeat(read.len())
            ),
        )
        .unwrap();
    }
    paths
}

#[test]
fn ordinary_three_prime_ignore_excludes_the_shared_interval_and_replays() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let reference = prepare_reference(root);
    let path = |path: &Path| path.to_str().unwrap().to_owned();
    let converted = converted_reference();
    let [r1, r2] = write_pair(
        root,
        &converted[8..40],
        &reverse_complement(&converted[24..54]),
    );
    let baseline = root.join("baseline");
    let adjusted = root.join("adjusted");
    for (out, ignore) in [(&baseline, "0"), (&adjusted, "6,0")] {
        run(&[
            "run",
            "meth",
            "-r",
            &path(&reference),
            "-1",
            &path(&r1),
            "-2",
            &path(&r2),
            "-d",
            "directional",
            "-t",
            "1",
            "-m",
            "512MiB",
            "-o",
            &path(out),
            "--ignore-3p",
            ignore,
        ]);
    }

    // Position 38 falls within R1's final six bases, and also within R2's
    // retained template. Neither mate may restore this observation.
    assert_eq!(coverage_starts(&baseline), [21, 31, 38, 46]);
    assert_eq!(coverage_starts(&adjusted), [21, 31, 46]);
    assert_eq!(
        bam::content(&baseline.join("alignments.bam")),
        bam::content(&adjusted.join("alignments.bam"))
    );

    let replay = root.join("replay");
    run(&[
        "export",
        &path(&adjusted.join("mapping.citlali-fragments")),
        "-r",
        &path(&reference),
        "-o",
        &path(&replay),
        "-e",
        "bam,coverage",
        "-m",
        "512MiB",
    ]);
    assert_eq!(
        fs::read(adjusted.join("methylation.cov.gz")).unwrap(),
        fs::read(replay.join("methylation.cov.gz")).unwrap(),
    );
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(replay.join("citlali.json")).unwrap()).unwrap();
    assert_eq!(
        report["execution_summary"]["methylation_settings"]["end_excluded_bases_3p"],
        serde_json::json!([6, 0]),
    );
    let restored = root.join("recount");
    run(&[
        "export",
        &path(&baseline.join("mapping.citlali-fragments")),
        "-r",
        &path(&reference),
        "-o",
        &path(&restored),
        "-e",
        "coverage",
        "--ignore-3p",
        "6,0",
        "-m",
        "512MiB",
    ]);
    assert_eq!(coverage_starts(&restored), [21, 31, 46]);
}

#[test]
fn read_through_masks_form_a_union_and_preserve_adapter_evidence() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let reference = prepare_reference(root);
    let converted = converted_reference();
    let insert = &converted[8..54];
    let adapter = b"AGATCGGA";
    let [r1, r2] = write_pair(
        root,
        &[insert, adapter].concat(),
        &[reverse_complement(insert).as_slice(), adapter].concat(),
    );
    let path = |path: &Path| path.to_str().unwrap().to_owned();
    let baseline = root.join("baseline");
    let trimmed = root.join("trimmed");
    let excluded = root.join("excluded");
    let adjacent = root.join("same-end");
    for (out, trim, ignore, ignore_3p) in [
        (&baseline, "0", "0", "0"),
        (&trimmed, "9,0", "0", "0"),
        (&excluded, "9,0", "0,17", "0"),
        (&adjacent, "9,0", "0", "8,0"),
    ] {
        run(&[
            "run",
            "meth",
            "-r",
            &path(&reference),
            "-1",
            &path(&r1),
            "-2",
            &path(&r2),
            "-d",
            "directional",
            "-t",
            "1",
            "-m",
            "512MiB",
            "-o",
            &path(out),
            "--adapter1",
            "AGATCGGA",
            "--adapter2",
            "AGATCGGA",
            "--trim-3p",
            trim,
            "--ignore",
            ignore,
            "--ignore-3p",
            ignore_3p,
        ]);
        let report: serde_json::Value =
            serde_json::from_slice(&fs::read(out.join("citlali.json")).unwrap()).unwrap();
        assert_eq!(
            report["mapping_summary"]["counts"]["physical"]["adapter_read_through"], 1,
            "{out:?}"
        );
    }
    // Distances from the adapter boundary are 9 (CpG 46), 17 (38),
    // and 24 (31). Opposite-end 9/17 is a 17-base union, not 26 bases;
    // on the same named end, 9 trim + 8 additional ignore is also 17.
    assert_eq!(coverage_starts(&baseline), [21, 31, 38, 46]);
    assert_eq!(coverage_starts(&trimmed), [21, 31, 38]);
    assert_eq!(coverage_starts(&excluded), [21, 31]);
    assert_eq!(coverage_starts(&adjacent), [21, 31]);
    for changed_ignore in [excluded, adjacent] {
        assert_eq!(
            bam::content(&trimmed.join("alignments.bam")),
            bam::content(&changed_ignore.join("alignments.bam"))
        );
    }
}

#[test]
fn trim_removes_the_only_evidence_distinguishing_two_genomic_copies() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let reference = root.join("ref");
    let fasta = root.join("copies.fa");
    // R1 covers [8,40); R2 covers [24,54). Both read the three
    // distinguishing sites in [34,40), the ordinary R1 3′ interval.
    let mut decoy = REFERENCE.to_vec();
    for i in [34, 36, 39] {
        decoy[i] = if decoy[i] == b'A' { b'G' } else { b'A' };
    }
    fs::write(
        &fasta,
        [
            b">first\n".as_slice(),
            REFERENCE,
            b"\n>second\n",
            &decoy,
            b"\n",
        ]
        .concat(),
    )
    .unwrap();
    run(&[
        "prepare",
        fasta.to_str().unwrap(),
        "-o",
        reference.to_str().unwrap(),
        "-t",
        "1",
        "-m",
        "512MiB",
    ]);
    let converted = converted_reference();
    let [r1, r2] = write_pair(
        root,
        &converted[8..40],
        &reverse_complement(&converted[24..54]),
    );
    for (name, trim, expected_ties) in [("unmasked", "0", 0), ("masked", "6,0", 1)] {
        let out = root.join(name);
        run(&[
            "run",
            "meth",
            "-r",
            reference.to_str().unwrap(),
            "-1",
            r1.to_str().unwrap(),
            "-2",
            r2.to_str().unwrap(),
            "-d",
            "directional",
            "-t",
            "1",
            "-m",
            "512MiB",
            "-o",
            out.to_str().unwrap(),
            "--trim-3p",
            trim,
        ]);
        let report: serde_json::Value =
            serde_json::from_slice(&fs::read(out.join("citlali.json")).unwrap()).unwrap();
        assert_eq!(
            report["mapping_summary"]["mapped"], 1,
            "{name}: {}",
            report["mapping_summary"]
        );
        assert_eq!(
            report["mapping_summary"]["equal_best_distinct_identity"], expected_ties,
            "{name}: {}",
            report["mapping_summary"]
        );
    }
}

#[test]
fn export_changes_only_counting_masks_on_saved_read_through_duplicates() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let reference = prepare_reference(root);
    let converted = converted_reference();
    let insert = &converted[8..54];
    let adapter = b"AGATCGGA";
    let reads = write_pair(
        root,
        &[insert, adapter].concat(),
        &[reverse_complement(insert).as_slice(), adapter].concat(),
    );
    // Two read names, one physical molecule, with both mates sequencing
    // past its far end. A shorter ignore mask must recover saved observations.
    for read in &reads {
        let first = fs::read_to_string(read).unwrap();
        fs::write(
            read,
            format!("{first}{}", first.replace("@pair/", "@copy/")),
        )
        .unwrap();
    }
    let original = root.join("original");
    let reference = reference.to_str().unwrap();
    let emit = "bam,coverage,merged-coverage,cpg-report,cx-report,pat";
    let map = |out: &Path, five: &str, three: &str| {
        run(&[
            "run",
            "meth",
            "-r",
            reference,
            "-1",
            reads[0].to_str().unwrap(),
            "-2",
            reads[1].to_str().unwrap(),
            "-d",
            "directional",
            "-t",
            "1",
            "-m",
            "512MiB",
            "--adapter1",
            "AGATCGGA",
            "--adapter2",
            "AGATCGGA",
            "--trim-3p",
            "2,0",
            "--ignore",
            five,
            "--ignore-3p",
            three,
            "-e",
            emit,
            "-o",
            out.to_str().unwrap(),
        ]);
    };
    let replay = |from: &Path, out: &Path, overrides: &[&str]| {
        let artifact = from.join("mapping.citlali-fragments");
        let mut args = vec![
            "export",
            artifact.to_str().unwrap(),
            "-r",
            reference,
            "--projection",
            "quantification",
            "-e",
            emit,
            "-o",
            out.to_str().unwrap(),
            "-m",
            "512MiB",
        ];
        args.extend_from_slice(overrides);
        run(&args);
    };
    let report = |out: &Path| -> serde_json::Value {
        serde_json::from_slice(&fs::read(out.join("citlali.json")).unwrap()).unwrap()
    };
    map(&original, "18,0", "9,0");
    let saved = report(&original);
    assert_eq!(
        saved["mapping_summary"]["counts"]["physical"]["adapter_read_through"],
        2
    );
    assert_eq!(
        saved["execution_summary"]["molecule_summary"]["duplicates"],
        1
    );
    let artifact = original.join("mapping.citlali-fragments");
    let bytes = fs::read(&artifact).unwrap();

    for (name, five, three, flags) in [
        ("keep-3p", "0", "9,0", vec!["--ignore", "0"]),
        ("keep-5p", "18,0", "0", vec!["--ignore-3p", "0"]),
        ("clear", "0", "0", vec!["--ignore", "0", "--ignore-3p", "0"]),
    ] {
        let direct = root.join(format!("direct-{name}"));
        let actual = root.join(format!("actual-{name}"));
        let projected = root.join(format!("projected-{name}"));
        map(&direct, five, three);
        replay(&original, &actual, &flags);
        // The quantification BAM projection itself is an export option.
        replay(&direct, &projected, &[]);
        for file in [
            "methylation.cov.gz",
            "methylation.merged_CpG.cov.gz",
            "methylation.CpG_report.txt.gz",
            "methylation.CX_report.txt.gz",
            "methylation.pat.gz",
            "methylation.pat.gz.csi",
        ] {
            assert_eq!(
                fs::read(actual.join(file)).unwrap(),
                fs::read(direct.join(file)).unwrap(),
                "{name}: {file}"
            );
        }
        assert_eq!(
            bam::content(&actual.join("quantification.bam")),
            bam::content(&projected.join("quantification.bam"))
        );
        let observed = report(&actual);
        let fresh = report(&direct);
        assert_eq!(observed["mapping_summary"], saved["mapping_summary"]);
        for key in [
            "methylation_settings",
            "mbias",
            "methylation_details",
            "molecule_summary",
        ] {
            assert_eq!(
                observed["execution_summary"][key], fresh["execution_summary"][key],
                "{name}: {key}"
            );
        }
        let settings = &observed["execution_summary"]["methylation_settings"];
        assert_eq!(
            settings["ignore"],
            fresh["mapping_summary"]["end_intervals"]["ignore"]
        );
        assert_eq!(
            settings["ignore_3p"],
            fresh["mapping_summary"]["end_intervals"]["ignore_3p"]
        );
        assert!(coverage_starts(&actual).len() > coverage_starts(&original).len());
        // The HTML plot and its shaded end regions must match the fresh run,
        // while its Settings section identifies original and applied values.
        let html = fs::read_to_string(actual.join("citlali.html")).unwrap();
        let fresh_html = fs::read_to_string(direct.join("citlali.html")).unwrap();
        let plot = |doc: &str| {
            doc.split_once("<h2 id=\"mbias\">")
                .unwrap()
                .1
                .split_once("<h2>Files</h2>")
                .unwrap()
                .0
                .to_owned()
        };
        assert_eq!(plot(&html), plot(&fresh_html));
        assert!(html.contains("R1, fragment 3′ end"));
        assert!(html.contains("also excludes bases from reads that stop inside the fragment"));
        assert!(html.contains("Original ignore at the read end (3′)"));
        assert!(html.contains("Applied ignore at the read end (3′)"));
    }
    assert_eq!(fs::read(&artifact).unwrap(), bytes);
}

#[test]
fn export_rejects_explicit_ignore_even_zero_for_dna() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let reference = prepare_reference(root);
    let reads = write_pair(
        root,
        &REFERENCE[8..40],
        &reverse_complement(&REFERENCE[24..54]),
    );
    let dna = root.join("dna");
    run(&[
        "run",
        "dna",
        "-r",
        reference.to_str().unwrap(),
        "-1",
        reads[0].to_str().unwrap(),
        "-2",
        reads[1].to_str().unwrap(),
        "-o",
        dna.to_str().unwrap(),
        "-m",
        "512MiB",
        "-t",
        "1",
    ]);
    for flag in ["--ignore", "--ignore-3p"] {
        let out = root.join("invalid");
        let result = Command::new(env!("CARGO_BIN_EXE_citlali"))
            .arg("export")
            .arg(dna.join("mapping.citlali-fragments"))
            .arg("-r")
            .arg(&reference)
            .arg("-o")
            .arg(&out)
            .args([flag, "0", "-m", "512MiB"])
            .output()
            .unwrap();
        assert!(!result.status.success());
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(
            stderr.contains("require a methylation fragment artifact"),
            "{stderr}"
        );
        assert!(!out.exists());
    }
}
