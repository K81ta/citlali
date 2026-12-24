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

fn coverage(root: &Path) -> String {
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(root.join("methylation.cov.gz")).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    text
}

fn coverage_starts(root: &Path) -> Vec<usize> {
    coverage(root)
        .lines()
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
fn ordinary_three_prime_ignore_excludes_each_mate_separately_and_replays() {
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
    let r1_only = root.join("r1-only");
    let adjusted = root.join("adjusted");
    for (out, ignore) in [(&baseline, "0"), (&r1_only, "6,0"), (&adjusted, "6,17")] {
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

    // CpG 38 falls within R1's final six bases, but R2 still covers it. Only
    // with the last 17 bases of R2 left out as well is it lost. R1 keeps CpG 31.
    assert_eq!(coverage_starts(&baseline), [21, 31, 38, 46]);
    assert_eq!(coverage(&r1_only), coverage(&baseline));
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
        serde_json::json!([6, 17]),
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
        "6,17",
        "-m",
        "512MiB",
    ]);
    assert_eq!(coverage_starts(&restored), [21, 31, 46]);
}

#[test]
fn read_through_ends_are_independent_and_preserve_adapter_evidence() {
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
    let one_mate = root.join("one-mate");
    let trimmed = root.join("trimmed");
    let one_ignored = root.join("one-ignored");
    let ignored = root.join("ignored");
    for (out, trim, trim_3p, ignore, ignore_3p) in [
        (&baseline, "0", "0", "0", "0"),
        (&one_mate, "0", "9,0", "0", "0"),
        (&trimmed, "0,9", "9,0", "0", "0"),
        (&one_ignored, "0,9", "9,0", "0,8", "0"),
        (&ignored, "0,9", "9,0", "0,8", "8,0"),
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
            "--trim",
            trim,
            "--trim-3p",
            trim_3p,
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
    // Distances from the adapter boundary are 9 (CpG 46), 17 (38) and 24 (31).
    // A CpG is lost only when both mates leave it out.
    assert_eq!(coverage_starts(&baseline), [21, 31, 38, 46]);
    assert_eq!(coverage(&one_mate), coverage(&baseline));
    assert_eq!(coverage_starts(&trimmed), [21, 31, 38]);
    assert_eq!(coverage(&one_ignored), coverage(&trimmed));
    assert_eq!(coverage_starts(&ignored), [21, 31]);
    for changed_ignore in [one_ignored, ignored] {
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
    // R2 keeps its evidence when only R1 is trimmed.
    for (name, trim, expected_ties) in [
        ("unmasked", "0", 0),
        ("one-mate", "6,0", 0),
        ("masked", "6,16", 1),
    ] {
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
    map(&original, "18,9", "9,18");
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
        ("keep-3p", "0", "9,18", vec!["--ignore", "0"]),
        ("keep-5p", "18,9", "0", vec!["--ignore-3p", "0"]),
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
    for (flag, value) in [
        ("--ignore", "0"),
        ("--ignore-3p", "0"),
        ("--end-3p", "read"),
    ] {
        let out = root.join("invalid");
        let result = Command::new(env!("CARGO_BIN_EXE_citlali"))
            .arg("export")
            .arg(dna.join("mapping.citlali-fragments"))
            .arg("-r")
            .arg(&reference)
            .arg("-o")
            .arg(&out)
            .args([flag, value, "-m", "512MiB"])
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

/// Run a methylation library or export its fragments, in `root`.
fn citlali(root: &Path, command: &[&str], options: &[&str]) {
    let output = Command::new(env!("CARGO_BIN_EXE_citlali"))
        .current_dir(root)
        .args(command)
        .args(["-r", "ref", "-m", "512MiB", "-t", "1"])
        .args(options)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

#[test]
fn the_mate_that_is_kept_counts_exactly_once() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    prepare_reference(root);
    let converted = converted_reference();
    // Only R1 reads CpG 38 as methylated. It is 3 bases before the end of R1.
    let mut first = converted[8..40].to_vec();
    assert_eq!(REFERENCE[37], b'C');
    first[29] = b'C';
    let reads = write_pair(root, &first, &reverse_complement(&converted[24..54]));
    // Two bases of quality 15 disagree without making the placement uncertain.
    for (read, offset) in reads.iter().zip([29, 16]) {
        let text = fs::read_to_string(read).unwrap();
        let at = text.rfind("\n+\n").unwrap() + 3 + offset;
        let mut bytes = text.into_bytes();
        bytes[at] = b'0';
        fs::write(read, bytes).unwrap();
    }
    let paired = ["-1", "reads1.fq", "-2", "reads2.fq", "-d", "directional"];
    for (name, flag, lengths, level) in [
        ("conflict", "--ignore-3p", "0", None),
        ("without-r1", "--ignore-3p", "3,0", Some("0\t1")),
        ("without-r2", "--ignore-3p", "0,14", Some("1\t0")),
        ("trim-r1", "--trim-3p", "3,0", Some("0\t1")),
        ("trim-r2", "--trim-3p", "0,14", Some("1\t0")),
        ("without-both", "--ignore-3p", "3,14", None),
    ] {
        let options = [flag, lengths, "-e", "coverage,pat", "-o", name];
        citlali(root, &["run", "meth"], &[&paired[..], &options].concat());
        let text = coverage(&root.join(name));
        let found = text
            .lines()
            .find(|line| line.starts_with("chr1\t38\t"))
            .map(|line| line.splitn(5, '\t').nth(4).unwrap());
        assert_eq!(found, level, "{name}");
        let mut pat = String::new();
        flate2::read::MultiGzDecoder::new(
            fs::File::open(root.join(name).join("methylation.pat.gz")).unwrap(),
        )
        .read_to_string(&mut pat)
        .unwrap();
        // The CpGs at 21, 31, 38 and 46, in one molecule.
        let state = match level {
            Some("1\t0") => 'C',
            Some(_) => 'T',
            None => '.',
        };
        let expected = format!("TT{state}T\t1");
        assert!(pat.trim_end().ends_with(&expected), "{name}: {pat}");
        assert_eq!(pat.lines().count(), 1, "{name}");
    }
}

#[test]
fn fragment_end_lengths_keep_the_end_of_a_read_that_stops_inside() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    prepare_reference(root);
    let converted = converted_reference();
    // R1 stops 2 bases before the end of the fragment, where R2 starts.
    write_pair(
        root,
        &converted[8..52],
        &reverse_complement(&converted[30..54]),
    );
    let paired = ["-1", "reads1.fq", "-2", "reads2.fq", "-d", "directional"];
    // CpG 46 is base 9 from the fragment end, and base 7 from the end of R1.
    // CpG 31 is the last base of R2, well inside the fragment.
    for (name, options, expected) in [
        (
            "fragment-8",
            &["--ignore-3p", "8,0"][..],
            &[21, 31, 38, 46][..],
        ),
        ("fragment-9", &["--ignore-3p", "9,0"], &[21, 31, 38]),
        ("fragment-r2", &["--ignore-3p", "9"], &[21, 31, 38]),
    ] {
        let mut all = [&paired[..], options].concat();
        // R2 leaves CpG 46 to R1.
        all.extend(["--ignore", "0,9", "--end-3p", "fragment", "-o", name]);
        citlali(root, &["run", "meth"], &all);
        assert_eq!(coverage_starts(&root.join(name)), expected, "{name}");
    }
    let mut all = [&paired[..], &["--ignore", "0,9", "--ignore-3p", "7,0"]].concat();
    all.extend(["-o", "read"]);
    citlali(root, &["run", "meth"], &all);
    assert_eq!(coverage_starts(&root.join("read")), [21, 31, 38]);
}

#[test]
fn export_moves_the_start_of_ignore_but_not_of_the_saved_trim() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    prepare_reference(root);
    let converted = converted_reference();
    write_pair(root, &converted[8..40], b"N");
    // A single read without an adapter: its fragment end is unknown. CpG 38
    // is base 3 from the end of the read, CpG 31 base 10.
    let report = |name: &str| -> serde_json::Value {
        serde_json::from_slice(&fs::read(root.join(name).join("citlali.json")).unwrap()).unwrap()
    };
    for (saved, other, original, moved) in [
        ("read", "fragment", &[21][..], &[21, 31][..]),
        ("fragment", "read", &[21, 31, 38], &[21, 31, 38]),
    ] {
        let ignore = if saved == "read" { "6" } else { "2" };
        let options = ["-1", "reads1.fq", "-d", "directional", "--trim-3p", "4"];
        let ends = ["--ignore-3p", ignore, "--end-3p", saved, "-o", saved];
        citlali(root, &["run", "meth"], &[options, ends].concat());
        assert_eq!(coverage_starts(&root.join(saved)), original);

        let artifact = format!("{saved}/mapping.citlali-fragments");
        let kept = format!("{saved}-kept");
        citlali(root, &["export", &artifact], &["-o", &kept]);
        assert_eq!(coverage(&root.join(&kept)), coverage(&root.join(saved)));
        let changed = format!("{saved}-moved");
        let options = ["--end-3p", other, "-o", &changed];
        citlali(root, &["export", &artifact], &options);
        assert_eq!(coverage_starts(&root.join(&changed)), moved);

        let report = report(&changed);
        assert_eq!(report["mapping_summary"]["end_intervals"]["end_3p"], saved);
        assert_eq!(
            report["execution_summary"]["methylation_settings"]["end_3p"],
            other
        );
        let html = fs::read_to_string(root.join(&changed).join("citlali.html")).unwrap();
        for (label, end) in [
            ("3′ lengths count from", saved),
            ("Applied 3′ ignore counts from", other),
        ] {
            let place = match end {
                "read" => "the end of every read",
                _ => "the known fragment end",
            };
            assert!(html.contains(&format!("{label}</th><td>{place}")));
        }
    }
    // Ignore 3 from the end of the read removes CpG 38 without touching trim.
    let options = ["--end-3p", "read", "--ignore-3p", "3", "-o", "longer"];
    citlali(
        root,
        &["export", "fragment/mapping.citlali-fragments"],
        &options,
    );
    assert_eq!(coverage_starts(&root.join("longer")), [21, 31]);
}

#[test]
fn an_indel_near_the_end_does_not_move_a_length_counted_in_fragment_bases() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    prepare_reference(root);
    let converted = converted_reference();
    // Without base 49, CpG 46 is base 8 from the far end instead of base 9.
    let whole = converted[8..54].to_vec();
    let deleted = [&converted[8..48], &converted[49..54]].concat();
    let paired = ["-1", "reads1.fq", "-2", "reads2.fq", "-d", "directional"];
    let ends = ["--ignore", "0,8", "--ignore-3p", "8,0"];
    for (name, insert, expected) in [
        ("whole", &whole, &[21, 31, 38, 46][..]),
        ("deleted", &deleted, &[21, 31, 38]),
    ] {
        write_pair(root, insert, &reverse_complement(insert));
        let all = [&paired[..], &ends, &["--end-3p", "fragment", "-o", name]].concat();
        citlali(root, &["run", "meth"], &all);
        assert_eq!(coverage_starts(&root.join(name)), expected, "{name}");
    }
}

#[test]
fn dna_trim_can_be_limited_to_a_known_fragment_end() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    prepare_reference(root);
    let reads = write_pair(root, &REFERENCE[8..40], b"N");
    let mapped = |end: &str| {
        let options = ["-1", reads[0].to_str().unwrap(), "--trim-3p", "30"];
        let all = [&options[..], &["--end-3p", end, "-o", end]].concat();
        citlali(root, &["run", "dna"], &all);
        let report: serde_json::Value =
            serde_json::from_slice(&fs::read(root.join(end).join("citlali.json")).unwrap())
                .unwrap();
        report["mapping_summary"]["mapped"].as_u64().unwrap()
    };
    // The end of the fragment is unknown, so only `read` cuts the read.
    assert_eq!([mapped("read"), mapped("fragment")], [0, 1]);
}
