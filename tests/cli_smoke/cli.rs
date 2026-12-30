//! Command-line arguments, reference admission and usage errors.
use crate::support::{cli, cli_workflow as workflow, sequence};

use citlali::reference::CanonicalReference;
use citlali::search::SearchIndex;
use cli::{binary, command as run, failure, prepare, prepare_output as prepare_command};
use sequence::reverse_complement;
use std::fs;
use std::path::Path;
use std::process::{Command, Output};
use workflow::{
    export, read_report, run_read, sample_reference, sample_reference_with, write_pair,
    PAIRED_REFERENCE,
};

/// Check the error itself, not a path echoed by an earlier status line.
fn assert_input_error(result: Output, out: &Path, path: &Path, details: &[&str]) {
    let stderr = String::from_utf8_lossy(&result.stderr);
    let message = stderr
        .lines()
        .find_map(|line| line.strip_prefix("citlali: error: "))
        .unwrap_or_else(|| panic!("{stderr}"));
    assert!(message.contains(path.to_str().unwrap()), "{stderr}");
    for &detail in details {
        assert!(message.contains(detail), "{stderr}");
    }
    failure(result, 1, "citlali: error:");
    assert!(!out.exists(), "published output: {}", out.display());
}

fn missing_reason(path: &Path) -> String {
    fs::File::open(path).unwrap_err().to_string()
}

fn sample_read(root: &Path) -> std::path::PathBuf {
    let path = root.join("reads.fq");
    fs::write(&path, b"@r\nACGT\n+\nIIII\n").unwrap();
    path
}

fn map_input(command: &[&str], reference: &Path, read: &Path, out: &Path) -> Output {
    Command::new(binary())
        .args(command)
        .arg("-r")
        .arg(reference)
        .arg("-1")
        .arg(read)
        .args(["-t", "1", "-m", "512MiB", "-o"])
        .arg(out)
        .output()
        .unwrap()
}

#[test]
fn public_help_and_version_match_the_compact_command_tree() {
    let executable = Path::new(binary()).file_name().unwrap().to_str().unwrap();
    let mut root = citlali::cli::command().bin_name(executable);
    root.build();
    assert_eq!(
        root.get_subcommands()
            .map(|c| c.get_name())
            .collect::<Vec<_>>(),
        ["prepare", "run", "calibrate", "export"]
    );
    let run = root.find_subcommand("run").unwrap();
    assert_eq!(
        run.get_subcommands()
            .map(|c| c.get_name())
            .collect::<Vec<_>>(),
        ["dna", "meth"]
    );
    let calibrate = root.find_subcommand("calibrate").unwrap();
    let nodes: &[(&[&str], &clap::Command)] = &[
        (&[], &root),
        (&["prepare"], root.find_subcommand("prepare").unwrap()),
        (&["run"], run),
        (&["run", "dna"], run.find_subcommand("dna").unwrap()),
        (&["run", "meth"], run.find_subcommand("meth").unwrap()),
        (&["calibrate"], calibrate),
        (
            &["calibrate", "meth"],
            calibrate.find_subcommand("meth").unwrap(),
        ),
        (&["export"], root.find_subcommand("export").unwrap()),
    ];
    for (path, command) in nodes {
        let help = (**command).clone().render_help().to_string();
        assert!(
            !help.contains("\n\n  "),
            "blank line between help items: {help}"
        );
        for flag in ["-h", "--help"] {
            let output = Command::new(binary())
                .args(*path)
                .arg(flag)
                .env("CLICOLOR_FORCE", "1")
                .output()
                .unwrap();
            assert_eq!(output.status.code(), Some(0));
            assert!(output.stderr.is_empty());
            cli::assert_plain(&output.stdout);
            assert_eq!(String::from_utf8(output.stdout).unwrap(), help);
        }
        for flag in ["-V", "--version"] {
            let output = Command::new(binary())
                .args(*path)
                .arg(flag)
                .output()
                .unwrap();
            assert_eq!(output.status.code(), Some(0));
            assert!(output.stderr.is_empty());
            let name = std::iter::once("citlali")
                .chain(path.iter().copied())
                .collect::<Vec<_>>()
                .join("-");
            let version = citlali::version();
            let expected = if flag == "-V" {
                format!("{name} {version}\n")
            } else {
                let reference = citlali::reference::ARTIFACT_FORMAT_VERSION;
                let fragment = citlali::fragment_record::artifact::FORMAT_VERSION;
                format!(
                    "{name} {version}\nPrepared reference format: {reference}\nFragment artifact format: {fragment}\n"
                )
            };
            assert_eq!(String::from_utf8(output.stdout).unwrap(), expected);
        }
    }
}

#[test]
fn usage_errors_use_stderr_and_exit_two() {
    for args in [
        vec![],
        vec!["prepare"],
        vec!["prepare", "reference.fa"],
        vec!["calibrate"],
        vec!["run"],
        vec!["run", "dna"],
        vec!["run", "meth"],
        vec!["export"],
        vec!["ref", "prepare"],
        vec!["debug"],
        vec![
            "run",
            "dna",
            "-r",
            "ref",
            "--r1",
            "r1.fq",
            "-o",
            "out",
            "--paired-end",
        ],
        vec![
            "run",
            "meth",
            "-r",
            "ref",
            "--r1",
            "r1.fq",
            "--r2",
            "r2.fq",
            "-o",
            "out",
            "--direction",
            "invalid",
        ],
        vec![
            "run",
            "dna",
            "-r",
            "ref",
            "--r1",
            "r1.fq",
            "-o",
            "out",
            "--direction",
            "directional",
        ],
        vec!["prepare", "ref.fa", "-o", "ref", "--mem", "nonsense"],
        vec![
            "run", "dna", "-r", "ref", "--r1", "r1.fq", "-o", "out", "--umi", "r1:2-1",
        ],
    ] {
        failure(run(&args), 2, "");
    }
}

#[test]
fn zero_prepare_threads_use_stderr_and_exit_one() {
    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("reference.fa");
    fs::write(&fasta, b">chr1\nGATCACGTTGCAAGTCGATCTAGC\n").unwrap();
    let reference = dir.path().join("ref");
    failure(
        run(&[
            "prepare",
            fasta.to_str().unwrap(),
            "-o",
            reference.to_str().unwrap(),
            "--threads",
            "0",
        ]),
        1,
        "threads",
    );
    assert!(!reference.exists());
}

#[test]
fn zero_memory_budget_fails_before_input_io() {
    let dir = tempfile::tempdir().unwrap();
    let missing = dir.path().join("missing");
    let missing = missing.to_str().unwrap();
    let output = dir.path().join("uncreated/result");
    let out = output.to_str().unwrap();

    let rejects_zero =
        |args: &[&str]| failure(run(args), 2, "memory budget must be greater than zero");
    rejects_zero(&["prepare", missing, "-o", out, "-m", "0"]);
    rejects_zero(&["export", "-r", missing, "-o", out, "--mem", "0MiB", missing]);
    let mapping = ["-r", missing, "-1", missing, "-o", out, "-m", "0"];
    for command in [
        &["run", "dna"][..],
        &["run", "meth", "--direction", "directional"],
        &["calibrate", "meth", "--direction", "directional"],
    ] {
        rejects_zero(&[command, &mapping].concat());
    }
    assert!(!output.parent().unwrap().exists());
}

#[test]
fn prepare_rejects_budgets_that_cannot_cover_its_reserve_before_opening_fasta() {
    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("missing.fa");
    let output = dir.path().join("uncreated/ref");
    for memory in ["12", "128MiB"] {
        failure(
            run(&[
                "prepare",
                fasta.to_str().unwrap(),
                "-o",
                output.to_str().unwrap(),
                "--mem",
                memory,
            ]),
            1,
            "prepare requires more than 128 MiB of memory",
        );
        assert!(!output.parent().unwrap().exists());
    }
}

#[test]
fn prepared_reference_is_shared_by_dna_and_meth() {
    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("genome.fa");
    fs::write(&fasta, b">chr1\nGATCACGTTGCAAGTCGATCTAGC\n").unwrap();
    let artifact = dir.path().join("reference.ref");
    prepare(&fasta, &artifact);
    let reference = CanonicalReference::open(&artifact).unwrap();
    SearchIndex::open(&artifact, citlali::search::SearchSpace::Dna, &reference).unwrap();
    let prepare_help = String::from_utf8(run(&["prepare", "--help"]).stdout).unwrap();
    assert!(prepare_help.contains("--indexes"));
    assert!(prepare_help.contains("dna,meth"));
}

#[test]
fn invalid_adapters_fail_before_opening_the_reference_or_publishing_results() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("out");
    let reference = dir.path().join("missing-ref");
    let read = sample_read(dir.path());
    let mate = dir.path().join("r2.fq");
    fs::copy(&read, &mate).unwrap();
    for command in ["run", "calibrate"] {
        for option in ["--adapter1", "--adapter2"] {
            for sequence in ["", "ACGTA", "ACGTAN"] {
                let result = map_input(
                    &[
                        command,
                        "meth",
                        "-d",
                        "directional",
                        "-2",
                        mate.to_str().unwrap(),
                        option,
                        sequence,
                    ],
                    &reference,
                    &read,
                    &out,
                );
                failure(
                    result,
                    1,
                    &format!("{option}: expected an A/C/G/T sequence of at least 6 bases or none"),
                );
                assert!(!out.exists(), "published output: {}", out.display());
            }
        }
    }
}

#[test]
fn short_flags_and_mate_specific_adapter_options_are_independent() {
    let dir = tempfile::tempdir().unwrap();
    let ref_path = sample_reference();
    let r1 = dir.path().join("r1.fq");
    let r2 = dir.path().join("r2.fq");
    write_pair(
        [&r1, &r2],
        [
            &PAIRED_REFERENCE[8..40],
            &reverse_complement(&PAIRED_REFERENCE[24..54]),
        ],
    );
    let dna = dir.path().join("dna");
    cli::assert_success(&run_read(
        "dna",
        &ref_path,
        [&r1, &r2],
        &dna,
        &["-e", "bam"],
    ));
    failure(
        run_read("dna", dir.path(), [&r1, &r2], &dna, &["-e", "bam,pat"]),
        2,
        "possible values: bam",
    );
    let default = dir.path().join("default-adapters");
    cli::assert_success(&run_read(
        "meth",
        &ref_path,
        [&r1, &r2],
        &default,
        &["-d", "directional", "-e", "bam"],
    ));
    let report = read_report(&default, "run");
    let candidates = report["mapping_summary"]["adapter_candidates"]
        .as_array()
        .unwrap();
    assert!(candidates.is_empty());
    let selection = &report["mapping_summary"]["adapter_selection"];
    assert_eq!(selection["mode"], "auto");
    assert_eq!(selection["status"], "no_hits");
    assert_eq!(selection["sampled_fragments"], 1);
    assert!(selection["kit"].is_null());

    for (kit, count) in [
        ("truseq", 2),
        ("nextera", 4),
        ("mgi", 2),
        ("elevate", 2),
        ("none", 0),
    ] {
        let out = dir.path().join(kit);
        cli::assert_success(&run_read(
            "dna",
            &ref_path,
            [&r1, &r2],
            &out,
            &["--adapter", kit],
        ));
        let report = read_report(&out, "run");
        let mapping = &report["mapping_summary"];
        let selection = &mapping["adapter_selection"];
        assert_eq!(
            selection["mode"],
            if count == 0 { "none" } else { "preset" }
        );
        assert_eq!(selection["kit"].as_str(), (count > 0).then_some(kit));
        assert_eq!(selection["sampled_fragments"], 0);
        assert_eq!(
            mapping["adapter_candidates"].as_array().unwrap().len(),
            count
        );
    }

    for (ordinal, opts, expect_r2) in [
        ("automatic-r2", &["--adapter1", "acgtac"][..], false),
        (
            "preset-r2",
            &["--adapter1", "acgtac", "--adapter", "mgi"][..],
            true,
        ),
        (
            "disabled-r2",
            &["--adapter1", "acgtac", "--adapter2", "NoNe"][..],
            false,
        ),
    ] {
        let out = dir.path().join(ordinal);
        let mut cmd = Command::new(binary());
        cmd.args(["run", "meth", "-r"])
            .arg(&ref_path)
            .arg("-1")
            .arg(&r1)
            .arg("-2")
            .arg(&r2)
            .args(["-d", "directional", "-m", "512MiB", "-t", "1", "-T"])
            .arg(dir.path())
            .args(["-e", "bam", "-o"])
            .arg(&out)
            .args(opts);
        cli::assert_success(&cmd.output().unwrap());
        let report = read_report(&out, "run");
        let mapping = &report["mapping_summary"];
        let candidates = mapping["adapter_candidates"].as_array().unwrap();
        assert!(candidates.iter().any(|row| row["role"] == "r1"
            && row["name"] == "user"
            && row["sequence"] == "ACGTAC"));
        assert_eq!(candidates.iter().any(|row| row["role"] == "r2"), expect_r2);
        assert!(report["execution_summary"].get("mbias").is_none());
        assert!(out.join("mapping.citlali-fragments").is_file());
        assert!(!out.join("methylation.cov.gz").exists());
    }
}

#[test]
fn missing_fasta_names_the_input_in_the_error() {
    let work = tempfile::tempdir().unwrap();
    let fasta = work.path().join("genome.fa");
    let out = work.path().join("ref");
    let result = prepare_command(&fasta, &out, &[]);
    assert_input_error(result, &out, &fasta, &["FASTA", &missing_reason(&fasta)]);
}

#[test]
fn missing_or_unprepared_reference_names_the_manifest() {
    let work = tempfile::tempdir().unwrap();
    let missing = work.path().join("ref");
    let empty = work.path().join("empty");
    fs::create_dir(&empty).unwrap();
    let read = sample_read(work.path());
    let archive = work.path().join("records.citlali-fragments");
    let out = work.path().join("out");
    for reference in [&missing, &empty, &read] {
        let manifest = reference.join("manifest.json");
        for result in [
            map_input(&["run", "dna"], reference, &read, &out),
            map_input(
                &["calibrate", "meth", "-d", "directional"],
                reference,
                &read,
                &out,
            ),
            export(reference, &archive, &out, &[]),
        ] {
            assert_input_error(result, &out, &manifest, &[&missing_reason(&manifest)]);
        }
    }
}

#[test]
fn malformed_manifest_names_the_prepared_reference() {
    let work = tempfile::tempdir().unwrap();
    let manifest = work.path().join("manifest.json");
    fs::write(&manifest, "{}").unwrap();
    let out = work.path().join("out");
    assert_input_error(
        export(
            work.path(),
            &work.path().join("records.citlali-fragments"),
            &out,
            &[],
        ),
        &out,
        &manifest,
        &["citlali prepare"],
    );
}

#[test]
fn missing_reference_component_names_the_exact_file() {
    let work = tempfile::tempdir().unwrap();
    let reference = sample_reference_with(work.path(), &[]);
    let bases = reference.join("reference/bases.bin");
    fs::remove_file(&bases).unwrap();
    let out = work.path().join("out");
    let archive = work.path().join("records.citlali-fragments");
    assert_input_error(
        export(&reference, &archive, &out, &[]),
        &out,
        &bases,
        &[&missing_reason(&bases)],
    );
}

#[test]
fn missing_fragment_file_names_the_input_in_the_error() {
    let work = tempfile::tempdir().unwrap();
    let reference = sample_reference();
    let archive = work.path().join("records.citlali-fragments");
    let out = work.path().join("out");
    assert_input_error(
        export(&reference, &archive, &out, &[]),
        &out,
        &archive,
        &["fragment file", &missing_reason(&archive)],
    );
}

#[test]
fn missing_fastq_names_the_read_and_path() {
    let work = tempfile::tempdir().unwrap();
    let reference = sample_reference();
    let read = work.path().join("reads.fq");
    let out = work.path().join("out");
    assert_input_error(
        map_input(&["run", "dna"], &reference, &read, &out),
        &out,
        &read,
        &["R1", &missing_reason(&read)],
    );
}

#[test]
fn missing_dna_index_names_the_index_and_prepare_option() {
    let work = tempfile::tempdir().unwrap();
    let reference = sample_reference_with(work.path(), &["--indexes", "meth"]);
    let read = sample_read(work.path());
    let out = work.path().join("out");
    let index = reference.join("search").join("dna").join("index.bin");
    assert_input_error(
        map_input(&["run", "dna"], &reference, &read, &out),
        &out,
        &index,
        &["citlali prepare --indexes dna", &missing_reason(&index)],
    );
}

#[test]
fn missing_methylation_index_names_the_index_and_prepare_option() {
    let work = tempfile::tempdir().unwrap();
    let reference = sample_reference_with(work.path(), &["--indexes", "dna"]);
    let read = sample_read(work.path());
    let out = work.path().join("out");
    let index = reference.join("search").join("c2t").join("index.bin");
    for verb in ["run", "calibrate"] {
        assert_input_error(
            map_input(
                &[verb, "meth", "-d", "directional"],
                &reference,
                &read,
                &out,
            ),
            &out,
            &index,
            &["citlali prepare --indexes meth", &missing_reason(&index)],
        );
    }
}

#[test]
fn incompatible_index_reports_how_to_rebuild_the_reference() {
    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference_with(dir.path(), &[]);
    let path = reference.join("search/dna/index.bin");
    let mut index = fs::read(&path).unwrap();
    index[0] ^= 1;
    fs::write(path, index).unwrap();
    let reads = [dir.path().join("R1.fq"), dir.path().join("R2.fq")];
    let paths = reads.each_ref().map(|p| p.as_path());
    write_pair(
        paths,
        [PAIRED_REFERENCE, &reverse_complement(PAIRED_REFERENCE)],
    );
    let output = dir.path().join("output");
    failure(
        run_read("dna", &reference, paths, &output, &[]),
        1,
        "citlali prepare",
    );
    assert!(!output.exists());
}

#[test]
fn invalid_fastq_mates_prevent_publication() {
    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference();
    let r1 = dir.path().join("r1.fq");
    let r2 = dir.path().join("r2.fq");
    let output = dir.path().join("result");
    for (left, right, message) in [
        (
            "@read/2",
            "@read/1",
            "pair 1: header declares R2 but expected R1. Check mate order.",
        ),
        (
            "@read 1:N:0:ACGT",
            "@read 1:N:0:ACGT",
            "pair 1: header declares R1 but expected R2. Check mate order.",
        ),
    ] {
        fs::write(&r1, format!("{left}\nACGT\n+\nIIII\n")).unwrap();
        fs::write(&r2, format!("{right}\nTGCA\n+\nIIII\n")).unwrap();
        failure(
            run_read("dna", &reference, [&r1, &r2], &output, &[]),
            1,
            message,
        );
        assert!(!output.exists());
    }
    fs::write(&r1, b"@read\nACGT\n+\nIIII\n").unwrap();
    let reject = |path: &Path| {
        failure(
            run_read("dna", &reference, [&r1, path], &output, &[]),
            1,
            "same FASTQ file",
        );
        assert!(!output.exists());
    };
    reject(&r1);
}

#[test]
fn export_rejects_the_removed_projection_option() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("export");
    for previous in ["raw", "quantification"] {
        let output = export(
            &dir.path().join("reference"),
            &dir.path().join("mapping.citlali-fragments"),
            &out,
            &["--projection", previous],
        );
        assert_eq!(output.status.code(), Some(2), "{previous}");
        assert!(
            String::from_utf8_lossy(&output.stderr).contains("unexpected argument '--projection'"),
            "{previous}",
        );
        assert!(!out.exists());
    }
}

#[test]
fn export_rejects_conflicting_grouping_flags() {
    let parsed = citlali::cli::command().try_get_matches_from([
        "citlali",
        "export",
        "saved",
        "-r",
        "ref",
        "-o",
        "out",
        "--dedup",
        "--no-dedup",
    ]);
    assert_eq!(
        parsed.unwrap_err().kind(),
        clap::error::ErrorKind::ArgumentConflict
    );
}

#[test]
fn run_rejects_the_export_only_fragment_length_product() {
    let work = tempfile::tempdir().unwrap();
    let out = work.path().join("out");
    let r1 = work.path().join("r1.fq");
    let r2 = work.path().join("r2.fq");
    fs::File::create(&r1).unwrap();
    fs::File::create(&r2).unwrap();
    failure(
        run_read(
            "meth",
            &work.path().join("missing-reference"),
            [&r1, &r2],
            &out,
            &["-d", "directional", "--emit", "fragment-length-methylation"],
        ),
        1,
        "--emit fragment-length-methylation is only supported by export",
    );
    assert!(!out.exists());
}

#[test]
fn output_accepts_existing_empty_directory_and_refuses_nonempty_or_file() {
    let work = tempfile::tempdir().unwrap();
    let root = work.path();
    let fasta = root.join("reference.fa");
    fs::write(
        &fasta,
        [b">chr1\n".as_slice(), PAIRED_REFERENCE, b"\n"].concat(),
    )
    .unwrap();
    let r1 = root.join("r1.fq");
    let r2 = root.join("r2.fq");
    write_pair(
        [&r1, &r2],
        [
            &PAIRED_REFERENCE[8..40],
            &reverse_complement(&PAIRED_REFERENCE[24..54]),
        ],
    );

    let ref_empty = root.join("ref-empty");
    fs::create_dir(&ref_empty).unwrap();
    cli::assert_success(&prepare_command(&fasta, &ref_empty, &[]));
    assert!(ref_empty.join("manifest.json").is_file());

    let run_empty = root.join("run-empty");
    fs::create_dir(&run_empty).unwrap();
    cli::assert_success(&run_read(
        "meth",
        &ref_empty,
        [&r1, &r2],
        &run_empty,
        &["-d", "directional"],
    ));
    assert!(run_empty.join("mapping.citlali-fragments").is_file());

    let export_empty = root.join("export-empty");
    fs::create_dir(&export_empty).unwrap();
    cli::assert_success(&export(
        &ref_empty,
        &run_empty.join("mapping.citlali-fragments"),
        &export_empty,
        &[],
    ));
    assert!(export_empty.join("alignments.bam").is_file());

    let cal_empty = root.join("cal-empty");
    fs::create_dir(&cal_empty).unwrap();
    let cal_out = Command::new(binary())
        .args(["calibrate", "meth", "-d", "directional", "-r"])
        .arg(&ref_empty)
        .arg("-1")
        .arg(&r1)
        .arg("-2")
        .arg(&r2)
        .args(["-t", "1", "-m", "512MiB", "-o"])
        .arg(&cal_empty)
        .output()
        .unwrap();
    cli::assert_success(&cal_out);
    assert!(cal_empty.join("calibrate-metadata.tsv").is_file());

    let nonempty = root.join("nonempty");
    fs::create_dir(&nonempty).unwrap();
    fs::write(nonempty.join("sentinel"), b"keep").unwrap();
    let existing_file = root.join("existing-file");
    fs::write(&existing_file, b"keep-file").unwrap();
    for target in [&nonempty, &existing_file] {
        failure(prepare_command(&fasta, target, &[]), 1, "already exists");
        failure(
            run_read(
                "meth",
                &ref_empty,
                [&r1, &r2],
                target,
                &["-d", "directional"],
            ),
            1,
            "already exists",
        );
        failure(
            export(
                &ref_empty,
                &run_empty.join("mapping.citlali-fragments"),
                target,
                &[],
            ),
            1,
            "already exists",
        );
        let cal_fail = Command::new(binary())
            .args(["calibrate", "meth", "-d", "directional", "-r"])
            .arg(&ref_empty)
            .arg("-1")
            .arg(&r1)
            .arg("-2")
            .arg(&r2)
            .args(["-t", "1", "-m", "512MiB", "-o"])
            .arg(target)
            .output()
            .unwrap();
        failure(cal_fail, 1, "already exists");
    }
    assert_eq!(fs::read(nonempty.join("sentinel")).unwrap(), b"keep");
    assert_eq!(fs::read(&existing_file).unwrap(), b"keep-file");
}

#[test]
fn custom_first_mate_leaves_only_the_second_mate_to_vote() {
    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference();
    let [r1, r2] = ["r1", "r2"].map(|name| dir.path().join(name));
    for (path, tail) in [
        (&r1, "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"),
        (&r2, "AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG"),
    ] {
        let mut data = String::new();
        for i in 0..3 {
            let seq = format!("{}{tail}", "G".repeat(i + 8));
            data.push_str(&format!("@r{i}\n{seq}\n+\n{}\n", "I".repeat(seq.len())));
        }
        fs::write(path, data).unwrap();
    }
    let out = dir.path().join("run");
    let flags = ["-d", "directional", "--adapter1", "acgtac"];
    cli::assert_success(&run_read("meth", &reference, [&r1, &r2], &out, &flags));
    let report = read_report(&out, "run");
    let mapping = &report["mapping_summary"];
    let selection = &mapping["adapter_selection"];
    assert_eq!(selection["kit"], "mgi");
    assert_eq!(selection["votes"]["mgi"], 3);
    assert_eq!(selection["votes"]["truseq"], 0);
    assert_eq!(mapping["adapter_candidates"][0]["name"], "user");
    assert_eq!(mapping["adapter_candidates"][1]["name"], "mgi-r2");
    let calibration = dir.path().join("screen");
    cli::assert_success(
        &Command::new(binary())
            .args(["calibrate", "meth", "-r"])
            .arg(&reference)
            .arg("-1")
            .arg(&r1)
            .arg("-2")
            .arg(&r2)
            .args(flags)
            .args(["--pairs", "100", "-t", "1", "-m", "512MiB", "-o"])
            .arg(&calibration)
            .output()
            .unwrap(),
    );
    let table = fs::read_to_string(calibration.join("calibrate.tsv")).unwrap();
    assert!(table.contains(r#""--adapter","mgi""#));
    assert!(table.contains(r#""--adapter1","acgtac""#));
}

#[test]
fn automatic_adapter_warnings_are_limited_to_conflicts_and_missing_single_end_bounds() {
    let temp = tempfile::tempdir().unwrap();
    let reference = sample_reference();
    let read = temp.path().join("reads.fq");
    for (name, end, n, expected, warning) in [
        ("ordinary", "read", 1, "insufficient", false),
        ("fragment", "fragment", 1, "insufficient", true),
        ("conflict", "read", 6, "ambiguous", true),
        ("clear", "fragment", 3, "locked", false),
    ] {
        let mut data = String::new();
        for i in 0..n {
            let tail = if i < 3 {
                "CTGTCTCTTATACACATCT"
            } else {
                "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
            };
            let sequence = format!("{}{tail}", "T".repeat(i + 5));
            data.push_str(&format!(
                "@{i}\n{sequence}\n+\n{}\n",
                "I".repeat(sequence.len())
            ));
        }
        fs::write(&read, data).unwrap();
        let out = temp.path().join(name);
        let result = map_input(&["run", "dna", "--end-3p", end], &reference, &read, &out);
        cli::assert_success(&result);
        let stderr = String::from_utf8(result.stderr).unwrap();
        assert_eq!(stderr.contains("warning:"), warning, "{stderr}");
        let report = read_report(&out, "run");
        assert_eq!(
            report["mapping_summary"]["adapter_selection"]["status"],
            expected
        );
    }
}

#[test]
fn non_conversion_requires_explicit_opt_in_and_exact_thresholds() {
    let run = &[
        "run",
        "meth",
        "-r",
        "ref",
        "-1",
        "fq",
        "-o",
        "out",
        "-d",
        "directional",
    ][..];
    let replay = &["export", "saved", "-r", "ref", "-o", "out"][..];
    let enable = "--filter-non-conversion";
    let rate = "--non-conversion-min-rate";
    let retained = "--non-conversion-min-retained";
    let context = "--non-conversion-context";
    for prefix in [run, replay] {
        let parse = |extra: &[&str]| {
            citlali::cli::command().try_get_matches_from(
                std::iter::once("citlali").chain(prefix.iter().chain(extra).copied()),
            )
        };
        for args in [[context, "ch"], [rate, "50%"], [retained, "5"]] {
            assert_eq!(
                parse(&args).unwrap_err().kind(),
                clap::error::ErrorKind::MissingRequiredArgument
            );
        }
        for value in [
            "0", "0%", "50", "1.", "1.01", "101%", "nan", "inf", "1e-1", "+1", ".5 ",
        ] {
            assert!(parse(&[enable, rate, value]).is_err(), "{value}");
        }
        for value in ["0", "-1", "+1", "1.5", "18446744073709551616"] {
            assert!(parse(&[enable, retained, value]).is_err(), "{value}");
        }
        assert!(parse(&[enable, context, "ca"]).is_err());
        for value in [".5", "50%", "12.5%", "1", "100%"] {
            parse(&[
                enable,
                context,
                "cpy",
                rate,
                value,
                retained,
                "18446744073709551615",
            ])
            .unwrap();
        }
    }
    for command in [["run", "dna"], ["calibrate", "meth"]] {
        for flag in [enable, rate, retained, context] {
            failure(
                cli::command(&[command[0], command[1], flag]),
                2,
                "unexpected argument",
            );
        }
    }
}

#[test]
fn non_conversion_rejects_bam_alone_and_saved_dna_before_publication() {
    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path();
    let reference = sample_reference();
    let (r1, r2) = (root.join("1.fq"), root.join("2.fq"));
    let reads = [r1.as_path(), r2.as_path()];
    write_pair(
        reads,
        [
            &PAIRED_REFERENCE[..40],
            &reverse_complement(&PAIRED_REFERENCE[25..]),
        ],
    );
    let out = root.join("rejected");
    let flag = "--filter-non-conversion";
    let message = "requires a methylation library";
    failure(
        run_read(
            "meth",
            &reference,
            reads,
            &out,
            &["-d", "directional", flag, "-e", "bam"],
        ),
        1,
        message,
    );
    assert!(!out.exists());
    for mode in ["dna", "meth"] {
        let saved = root.join(mode);
        let args = if mode == "dna" {
            &[][..]
        } else {
            &["-d", "directional"][..]
        };
        cli::assert_success(&run_read(mode, &reference, reads, &saved, args));
        let artifact = saved.join("mapping.citlali-fragments");
        failure(
            export(&reference, &artifact, &out, &[flag, "-e", "bam"]),
            1,
            message,
        );
        assert!(!out.exists());
        if mode == "dna" {
            failure(export(&reference, &artifact, &out, &[flag]), 1, message);
            assert!(!out.exists());
        }
    }
}
