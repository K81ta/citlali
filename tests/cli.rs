#[path = "support/bam.rs"]
mod bam;
#[path = "support/cli.rs"]
mod cli;
#[path = "support/fastq_streams.rs"]
mod fastq_streams;
#[path = "support/sequence.rs"]
mod sequence;

use citlali::reference::CanonicalReference;
use citlali::search::SearchIndex;
use sequence::reverse_complement;
use std::fs;
use std::path::Path;
use std::process::{Command, Output};

fn binary() -> &'static str {
    env!("CARGO_BIN_EXE_citlali")
}
fn run(args: &[&str]) -> Output {
    cli::command(args)
}
/// Each BAM header records its own command, which also moves the index offsets.
fn assert_same_file(name: &str, actual: &Path, expected: &Path) {
    let (actual, expected) = (actual.join(name), expected.join(name));
    match name {
        "alignments.bam" => assert_eq!(bam::content(&actual), bam::content(&expected)),
        "alignments.bam.bai" => assert!(actual.is_file() && expected.is_file()),
        _ => assert_eq!(
            fs::read(&actual).unwrap(),
            fs::read(&expected).unwrap(),
            "{name}"
        ),
    }
}
fn prepare_command(fasta: &Path, out: &Path, options: &[&str]) -> Output {
    Command::new(binary())
        .arg("prepare")
        .arg(fasta)
        .arg("-o")
        .arg(out)
        .args(["-t", "1", "-m", "512MiB"])
        .args(options)
        .output()
        .unwrap()
}
fn prepare(fasta: &Path, out: &Path) {
    cli::assert_success(&prepare_command(fasta, out, &[]));
}
fn run_read(
    mode: &str,
    reference: &Path,
    reads: [&Path; 2],
    output: &Path,
    extra: &[&str],
) -> Output {
    let mut command = Command::new(binary());
    command
        .arg("run")
        .arg(mode)
        .arg("-r")
        .arg(reference)
        .arg("--r1")
        .arg(reads[0])
        .arg("--r2")
        .arg(reads[1])
        .arg("-o")
        .arg(output);
    if !extra.contains(&"--threads") {
        command.args(["--threads", "1"]);
    }
    if !extra.contains(&"--mem") {
        command.args(["--mem", "512MiB"]);
    }
    command.args(extra).output().unwrap()
}
fn export(reference: &Path, artifact: &Path, output: &Path, options: &[&str]) -> Output {
    Command::new(binary())
        .arg("export")
        .arg("--ref")
        .arg(reference)
        .arg(artifact)
        .arg("--out")
        .arg(output)
        .args(["--mem", "512MiB"])
        .args(options)
        .output()
        .unwrap()
}

/// The command names every file in its output directory, the HTML report first.
fn assert_lists_outputs(result: &Output, directory: &Path) {
    let stderr = String::from_utf8_lossy(&result.stderr);
    let listed: Vec<_> = stderr
        .lines()
        .filter_map(|line| line.strip_prefix("citlali: wrote "))
        .map(std::path::PathBuf::from)
        .collect();
    assert_eq!(listed[0], directory.join("citlali.html"));
    let written: std::collections::BTreeSet<_> = fs::read_dir(directory)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .collect();
    assert_eq!(listed.len(), written.len());
    assert_eq!(
        listed
            .into_iter()
            .collect::<std::collections::BTreeSet<_>>(),
        written
    );
}

fn failure(output: Output, code: i32, message: &str) {
    assert_eq!(
        output.status.code(),
        Some(code),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(output.stdout.is_empty());
    assert!(!output.stderr.is_empty());
    cli::assert_plain(&output.stderr);
    assert!(String::from_utf8_lossy(&output.stderr).contains(message));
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
fn short_flags_and_mate_specific_adapter_options_are_independent() {
    let dir = tempfile::tempdir().unwrap();
    let ref_path = sample_reference(dir.path());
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
    assert_eq!(candidates.len(), 6);
    for role in ["r1", "r2"] {
        assert_eq!(
            candidates.iter().filter(|row| row["role"] == role).count(),
            3
        );
    }

    for (ordinal, opts, expect_r2) in [
        ("automatic-r2", &["--adapter1", "ACGTACGT"][..], true),
        (
            "disabled-r2",
            &["--adapter1", "ACGTACGT", "--adapter2", "none"][..],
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
        assert!(candidates
            .iter()
            .any(|row| row["role"] == "r1" && row["name"] == "user"));
        assert_eq!(candidates.iter().any(|row| row["role"] == "r2"), expect_r2);
        assert!(report["execution_summary"].get("mbias").is_none());
        assert!(out.join("mapping.citlali-fragments").is_file());
        assert!(!out.join("methylation.cov.gz").exists());
    }
}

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
    let reference = sample_reference(work.path());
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
    let reference = sample_reference(work.path());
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
    let reference = sample_reference(work.path());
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

const PAIRED_REFERENCE: &[u8] =
    b"GGAATTTTGTAGTTCACTAGCGGATCCTGTCGCAGTACGTTGCTACGATGCCATCACATGCTGGAAGCGA";

fn sample_reference(root: &Path) -> std::path::PathBuf {
    sample_reference_with(root, &[])
}

fn sample_reference_with(root: &Path, options: &[&str]) -> std::path::PathBuf {
    let fasta = root.join("reference.fa");
    fs::write(
        &fasta,
        [b">chr1\n".as_slice(), PAIRED_REFERENCE, b"\n"].concat(),
    )
    .unwrap();
    let reference = root.join("reference");
    cli::assert_success(&prepare_command(&fasta, &reference, options));
    reference
}

#[test]
fn incompatible_index_reports_how_to_rebuild_the_reference() {
    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference(dir.path());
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

fn write_pair(paths: [&Path; 2], reads: [&[u8]; 2]) -> [Vec<u8>; 2] {
    let qualities = [vec![b'I'; reads[0].len()], vec![b'H'; reads[1].len()]];
    for (mate, (path, sequence)) in paths.into_iter().zip(reads).enumerate() {
        let header = format!("@physical/{}\n", mate + 1);
        fs::write(
            path,
            [
                header.as_bytes(),
                sequence,
                b"\n+\n",
                &qualities[mate],
                b"\n",
            ]
            .concat(),
        )
        .unwrap();
    }
    qualities
}

fn read_report(output: &Path, invocation: &str) -> serde_json::Value {
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(output.join("citlali.json")).unwrap()).unwrap();
    assert_eq!(report["execution_summary"]["invocation"], invocation);
    let html = fs::read_to_string(output.join("citlali.html")).unwrap();
    assert!(html.contains(&format!("<td>citlali {invocation}")));
    report
}

#[test]
fn paired_run_preserves_raw_reads_and_publishes_bam_and_artifact() {
    use citlali::fragment_record::artifact::ArtifactReader;
    use citlali::runtime::memory::MemoryBudget;

    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference(dir.path());
    let r1 = dir.path().join("r1.fq");
    let r2 = dir.path().join("r2.fq");
    let paths = [r1.as_path(), r2.as_path()];
    let second = reverse_complement(&PAIRED_REFERENCE[24..54]);
    let fasta_reads = [&PAIRED_REFERENCE[8..40], &second];
    let qualities = write_pair(paths, fasta_reads);
    let output = dir.path().join("output");
    let second_output = dir.path().join("same-different-resources");
    cli::assert_success(&run_read("dna", &reference, paths, &output, &[]));
    cli::assert_success(&run_read(
        "dna",
        &reference,
        paths,
        &second_output,
        &["--threads", &usize::MAX.to_string(), "--mem", "256MiB"],
    ));
    assert_same_file("alignments.bam", &second_output, &output);
    assert_same_file("mapping.citlali-fragments", &second_output, &output);
    let mut bam = noodles_bam::io::reader::Builder
        .build_from_path(output.join("alignments.bam"))
        .unwrap();
    let header = bam.read_header().unwrap();
    let program = header.programs().as_ref().values().next().unwrap();
    let command = noodles_sam::header::record::value::map::program::tag::COMMAND_LINE;
    let recorded = program.other_fields().get(&command).unwrap().to_string();
    assert!(recorded.contains(" run dna "), "{recorded}");
    assert!(recorded.contains(output.to_str().unwrap()), "{recorded}");
    let mate_cigar = noodles_sam::alignment::record::data::field::Tag::MATE_CIGAR;
    for (record, expected) in bam.records().map(Result::unwrap).zip(["30M", "32M"]) {
        let value = record.data().get(&mate_cigar).unwrap().unwrap();
        let noodles_sam::alignment::record::data::field::Value::String(value) = value else {
            panic!("MC must be a string");
        };
        assert_eq!(value, expected.as_bytes());
    }
    let report = read_report(&output, "run");
    assert_eq!(report["mode"], "dna");
    let execution = &report["execution_summary"];
    for (field, name) in [
        ("artifact", "mapping.citlali-fragments"),
        ("bam", "alignments.bam"),
        ("bam_index", "alignments.bam.bai"),
    ] {
        assert_eq!(execution[field], output.join(name).to_str().unwrap());
    }
    assert!(execution["coverage"].is_null());
    let repeated = read_report(&second_output, "run");
    assert_eq!(report["mapping_summary"], repeated["mapping_summary"]);
    let execution = &repeated["execution_summary"];
    assert_eq!(execution["memory"]["source"], "explicit");
    assert_eq!(execution["memory"]["budget_bytes"], 256 << 20);
    assert!(execution["memory"]["detected_ceiling_bytes"].is_null());
    assert!(execution["mapping_workers"].as_u64().unwrap() > 0);
    for stage in ["mapper", "downstream"] {
        let peak = execution[format!("{stage}_memory_budget_high_water_bytes")]
            .as_u64()
            .unwrap();
        let budget = execution[format!("{stage}_memory_budget_bytes")]
            .as_u64()
            .unwrap();
        assert!(peak > 0 && peak <= budget && budget < 256 << 20);
    }
    assert!(execution["methylation_finish_wall_time_ms"].is_null());
    assert!(execution["bam_finish_wall_time_ms"].is_u64());
    let original = CanonicalReference::open(&reference).unwrap();
    let artifact_memory = MemoryBudget::new(16 * 1024 * 1024).unwrap();
    let mut reader = ArtifactReader::open(
        &output.join("mapping.citlali-fragments"),
        &original,
        &artifact_memory,
    )
    .unwrap();
    let record = reader.next_record().unwrap().unwrap();
    assert_eq!(record.ordinal, 0);
    assert_eq!(record.qname, b"physical");
    assert_eq!(record.r1.sequence, fasta_reads[0]);
    assert_eq!(record.r1.quality, qualities[0]);
    let mate = record.r2.as_ref().unwrap();
    assert_eq!(mate.sequence, fasta_reads[1]);
    assert_eq!(mate.quality, qualities[1]);
    assert_eq!(record.physical.fragment_length, Some(46));
    assert_eq!(
        report["mapping_summary"]["fragment_lengths"],
        serde_json::json!({"histogram": {"46": 1}, "resolved": 1, "p25_bp": 46, "median_bp": 46, "p75_bp": 46})
    );
    let html = fs::read_to_string(output.join("citlali.html")).unwrap();
    assert!(html.contains("aria-label=\"Mapped fragments by physical length\""));

    assert_eq!(record.physical.same_physical_observations, 16);
    assert!(reader.next_record().unwrap().is_none());

    fs::write(&r2, b"").unwrap();
    let output = dir.path().join("mismatched-output");
    failure(
        run_read("dna", &reference, paths, &output, &[]),
        1,
        "ends before",
    );
    assert!(!output.exists());
}

#[test]
fn invalid_fastq_mates_prevent_publication() {
    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference(dir.path());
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
fn empty_reads_are_retained_through_mapping_export_and_calibration() {
    use std::io::{Read as _, Write as _};

    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let reference = sample_reference(root);
    let execute = |command: &[&str], out: &str, input: &[&str], extra: &[&str]| {
        let result = Command::new(binary())
            .current_dir(root)
            .args(command)
            .args(["-r", "reference", "-o", out, "-m", "256MiB", "-t", "1"])
            .args(input)
            .args(extra)
            .output()
            .unwrap();
        cli::assert_success(&result);
    };
    const ADAPTER: &str = "AGATCGGAAGAGCACACGTC";
    for mode in ["dna", "meth"] {
        let mut top = str::from_utf8(PAIRED_REFERENCE).unwrap().to_owned();
        if mode == "meth" {
            top = top.replace('C', "T");
        }
        let left = [&top.as_bytes()[..43], ADAPTER.as_bytes()].concat();
        let right = reverse_complement(&top.as_bytes()[24..]);
        for (file, seqs) in [
            (
                "r1.fq",
                [b"".as_slice(), &left, b"", &left, &top.as_bytes()[9..49]],
            ),
            ("r2.fq", [right.as_slice(), b"", b"", b"", b""]),
        ] {
            let mut file = fs::File::create(root.join(file)).unwrap();
            for (name, read) in ["only-r2", "only-r1", "both-empty", "copy-r1", "plain-r1"]
                .into_iter()
                .zip(seqs)
            {
                let seq = str::from_utf8(read).unwrap();
                let qual = "I".repeat(read.len());
                writeln!(file, "@{name}\n{seq}\n+\n{qual}").unwrap();
            }
        }
        for paired in [false, true] {
            let out = format!("{mode}-{}", if paired { "pe" } else { "se" });
            let output = root.join(&out);
            let mut input = vec!["-1", "r1.fq", "--adapter1", ADAPTER];
            if paired {
                input.extend(["-2", "r2.fq"]);
            }
            let emit = if mode == "meth" {
                input.extend(["-d", "directional"]);
                "bam,coverage"
            } else {
                "bam"
            };
            execute(&["run", mode], &out, &input, &["-e", emit]);
            assert_eq!(
                read_report(&output, "run")["mapping_summary"]["fragments"],
                5
            );

            let mut reader = noodles_bam::io::reader::Builder
                .build_from_path(output.join("alignments.bam"))
                .unwrap();
            let header = reader.read_header().unwrap();
            let mut flags = Vec::new();
            for row in reader.record_bufs(&header) {
                let read = row.unwrap();
                let unmapped = read.flags().is_unmapped();
                assert_eq!(read.sequence().is_empty(), unmapped);
                assert_eq!(read.quality_scores().is_empty(), unmapped);
                assert_eq!(read.cigar().as_ref().is_empty(), unmapped);
                if paired && unmapped != read.flags().is_mate_unmapped() {
                    assert!(read.alignment_start().is_some());
                    assert_eq!(read.alignment_start(), read.mate_alignment_start());
                    assert_eq!(
                        read.reference_sequence_id(),
                        read.mate_reference_sequence_id()
                    );
                }
                flags.push((read.name().unwrap().to_string(), read.flags().bits()));
            }
            flags.sort();
            let actual: Vec<_> = flags
                .iter()
                .map(|(name, flag)| format!("{name}:{flag}"))
                .collect();
            let expected = if paired {
                "both-empty:77 both-empty:141 copy-r1:73 copy-r1:133 only-r1:73 only-r1:133 only-r2:101 only-r2:153 plain-r1:73 plain-r1:133"
            } else {
                "both-empty:4 copy-r1:1024 only-r1:0 only-r2:4 plain-r1:0"
            };
            assert_eq!(actual.join(" "), expected, "{out}");

            let replay = root.join(format!("replay-{out}"));
            let archive = output.join("mapping.citlali-fragments");
            cli::assert_success(&export(&reference, &archive, &replay, &["-e", emit]));
            assert_same_file("alignments.bam", &output, &replay);
            if mode != "meth" {
                continue;
            }

            let cov = "methylation.cov.gz";
            assert_same_file(cov, &output, &replay);
            let independent = root.join(format!("independent-{out}"));
            cli::assert_success(&export(
                &reference,
                &archive,
                &independent,
                &["-e", "coverage", "--no-dedup"],
            ));
            // The R1 copy counts once under coordinate grouping and twice without it.
            for (dir, copies) in [(&output, 1), (&independent, 2)] {
                let mut actual = String::new();
                flate2::read::MultiGzDecoder::new(fs::File::open(dir.join(cov)).unwrap())
                    .read_to_string(&mut actual)
                    .unwrap();
                let mut expected = String::new();
                for (pos, dinuc) in PAIRED_REFERENCE.windows(2).enumerate() {
                    let depth = copies * usize::from(pos < 43)
                        + usize::from((9..49).contains(&pos))
                        + usize::from(paired && pos >= 24);
                    if dinuc == b"CG" && depth > 0 {
                        let coordinate = pos + 1;
                        expected +=
                            &format!("chr1\t{coordinate}\t{coordinate}\t0.000000\t0\t{depth}\n");
                    }
                }
                assert_eq!(actual, expected, "{dir:?}");
            }

            let cal = format!("cal-{out}");
            let settings = ["--pairs", "5", "--trim-range", "0:0:1"];
            execute(&["calibrate", "meth"], &cal, &input, &settings);
            let metadata =
                fs::read_to_string(root.join(cal).join("calibrate-metadata.tsv")).unwrap();
            let unit = if paired { "pairs" } else { "reads" };
            assert!(metadata
                .lines()
                .any(|line| line == format!("prefix_observed_{unit}\t5")));
        }
    }
}

#[test]
fn pure_adapter_mates_preserve_raw_bases_and_do_not_mask_a_mapped_partner() {
    use citlali::fragment_record::{artifact::ArtifactReader, FragmentRelation};
    use citlali::runtime::memory::MemoryBudget;
    use std::io::Read as _;

    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let reference = sample_reference(root);
    let [r1, r2] = [root.join("r1.fq"), root.join("r2.fq")];
    let template: Vec<_> = PAIRED_REFERENCE[..43]
        .iter()
        .map(|&base| if base == b'C' { b'T' } else { base })
        .collect();
    const ADAPTER: &str = "AGATCGGAAGAGCACACGTC";
    let adapter = ADAPTER.as_bytes();
    let reference_data = CanonicalReference::open(&reference).unwrap();
    let memory = MemoryBudget::new(16 << 20).unwrap();
    let options = [
        "-d",
        "directional",
        "--adapter1",
        ADAPTER,
        "--adapter2",
        ADAPTER,
    ];

    for (name, left, right, both) in [
        ("empty", template.as_slice(), &b""[..], false),
        ("adapter", template.as_slice(), adapter, false),
        ("both", adapter, adapter, true),
    ] {
        write_pair([&r1, &r2], [left, right]);
        let out = root.join(name);
        cli::assert_success(&run_read("meth", &reference, [&r1, &r2], &out, &options));
        let archive = out.join("mapping.citlali-fragments");
        let mut reader = ArtifactReader::open(&archive, &reference_data, &memory).unwrap();
        let record = reader.next_record().unwrap().unwrap();
        assert_eq!(record.physical.fragment_length, both.then_some(0));
        assert_eq!(
            record.representative.as_ref().map(|r| &r.relation),
            (!both).then_some(&FragmentRelation::SingleEnd)
        );
        assert_eq!(record.r1.sequence, left);
        let mate = record.r2.as_ref().unwrap();
        assert_eq!(mate.sequence, right);
        assert!(mate.template_intervals.is_empty());
        let mut bam = noodles_bam::io::reader::Builder
            .build_from_path(out.join("alignments.bam"))
            .unwrap();
        let header = bam.read_header().unwrap();
        let reads: Vec<_> = bam.record_bufs(&header).map(Result::unwrap).collect();
        assert_eq!(reads.len(), 2);
        for read in reads {
            let first = read.flags().is_first_segment();
            assert_eq!(read.flags().is_unmapped(), both || !first);
            if read.flags().is_unmapped() {
                assert_eq!(read.sequence().as_ref(), if first { left } else { right });
            } else {
                assert!(read.mapping_quality().is_some_and(|q| q.get() >= 20));
            }
        }
        let replay = root.join(format!("replay-{name}"));
        cli::assert_success(&export(
            &reference,
            &archive,
            &replay,
            &["-e", "bam,coverage"],
        ));
        assert_same_file("alignments.bam", &out, &replay);
        assert_same_file("methylation.cov.gz", &out, &replay);
        let mut coverage = String::new();
        flate2::read::MultiGzDecoder::new(fs::File::open(out.join("methylation.cov.gz")).unwrap())
            .read_to_string(&mut coverage)
            .unwrap();
        let expected = concat!(
            "chr1\t21\t21\t0.000000\t0\t1\n",
            "chr1\t31\t31\t0.000000\t0\t1\n",
            "chr1\t38\t38\t0.000000\t0\t1\n"
        );
        assert_eq!(coverage, if both { "" } else { expected });
        cli::assert_success(
            &Command::new(binary())
                .args(["calibrate", "meth", "-r"])
                .arg(&reference)
                .arg("-1")
                .arg(&r1)
                .arg("-2")
                .arg(&r2)
                .arg("-o")
                .arg(root.join(format!("cal-{name}")))
                .args(options)
                .args([
                    "-t",
                    "1",
                    "-m",
                    "512MiB",
                    "--pairs",
                    "1",
                    "--trim-range",
                    "0:0:1",
                ])
                .output()
                .unwrap(),
        );
    }
}

#[test]
fn an_unmapped_mate_is_sorted_and_indexed_with_its_mapped_mate() {
    use noodles_csi::binning_index::ReferenceSequence as _;
    use noodles_csi::BinningIndex as _;

    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference(dir.path());
    let top: Vec<_> = PAIRED_REFERENCE
        .iter()
        .map(|&base| if base == b'C' { b'T' } else { base })
        .collect();
    let junk = [b'A'; 40];
    let mut fastq = [Vec::new(), Vec::new()];
    for (name, reads) in [
        ("lost", [junk.to_vec(), junk.to_vec()]),
        ("half", [junk.to_vec(), reverse_complement(&top[20..])]),
        (
            "whole",
            [top[..30].to_vec(), reverse_complement(&top[30..])],
        ),
    ] {
        for (output, read) in fastq.iter_mut().zip(reads) {
            let quality = vec![b'I'; read.len()];
            output.extend(
                [
                    b"@",
                    name.as_bytes(),
                    b"\n",
                    &read,
                    b"\n+\n",
                    &quality,
                    b"\n",
                ]
                .concat(),
            );
        }
    }
    let paths = [dir.path().join("r1.fq"), dir.path().join("r2.fq")];
    for (path, fastq) in paths.iter().zip(fastq) {
        fs::write(path, fastq).unwrap();
    }
    let run = dir.path().join("run");
    let options = ["--direction", "directional"];
    cli::assert_success(&run_read(
        "meth",
        &reference,
        [&paths[0], &paths[1]],
        &run,
        &options,
    ));
    let replay = dir.path().join("export");
    cli::assert_success(&export(
        &reference,
        &run.join("mapping.citlali-fragments"),
        &replay,
        &["--emit", "bam"],
    ));

    for bam in [run.join("alignments.bam"), replay.join("alignments.bam")] {
        let mut reader = noodles_bam::io::reader::Builder
            .build_from_path(&bam)
            .unwrap();
        let header = reader.read_header().unwrap();
        let rows: Vec<_> = reader
            .record_bufs(&header)
            .map(|record| {
                let record = record.unwrap();
                let tag = |name: &[u8; 2]| match record.data().get(name) {
                    Some(noodles_sam::alignment::record_buf::data::field::Value::String(value)) => {
                        value.to_string()
                    }
                    _ => "-".to_owned(),
                };
                format!(
                    "{} {} {} {} {} {} {}",
                    record.name().unwrap(),
                    record.flags().bits(),
                    record.alignment_start().map_or(0, usize::from),
                    record.mate_alignment_start().map_or(0, usize::from),
                    tag(b"XG"),
                    tag(b"XR"),
                    tag(b"YD"),
                )
            })
            .collect();
        assert_eq!(
            rows,
            [
                "whole 99 1 31 CT CT f",
                "half 101 21 21 - - -",
                "half 153 21 21 CT GA f",
                "whole 147 31 1 CT GA f",
                "lost 77 0 0 - - -",
                "lost 141 0 0 - - -",
            ]
        );
        let index = noodles_bam::bai::fs::read(bam.with_extension("bam.bai")).unwrap();
        let counts = index.reference_sequences()[0].metadata().unwrap();
        assert_eq!(counts.mapped_record_count(), 3);
        assert_eq!(counts.unmapped_record_count(), 1);
        assert_eq!(index.unplaced_unmapped_record_count(), Some(2));
    }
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
fn bisulfite_strand_tags_agree_across_library_directions_and_replay() {
    use noodles_sam::alignment::record_buf::data::field::Value;

    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference(dir.path());
    let paths = [dir.path().join("r1.fq"), dir.path().join("r2.fq")];
    let reads = paths.each_ref().map(|p| p.as_path());
    let template = std::str::from_utf8(PAIRED_REFERENCE).unwrap();
    let ct = template.replace('C', "T");
    let ga = template.replace('G', "A");
    for (direction, seq, swap, expected) in [
        ("directional", ct.as_str(), false, Some(("CT", "f"))),
        ("directional", ga.as_str(), true, Some(("GA", "r"))),
        ("pbat", ct.as_str(), true, Some(("CT", "f"))),
        ("pbat", ga.as_str(), false, Some(("GA", "r"))),
        ("non-directional", ga.as_str(), false, Some(("GA", "r"))),
        ("", template, false, None),
    ] {
        let case = tempfile::tempdir_in(dir.path()).unwrap();
        let run = case.path().join("run");
        let exported = case.path().join("export");
        let mode = if expected.is_some() { "meth" } else { "dna" };
        let flags = ["--direction", direction];
        let options = if mode == "meth" { &flags[..] } else { &[] };
        let right = reverse_complement(&seq.as_bytes()[25..]);
        let mut mates = [&seq.as_bytes()[..45], &right];
        if swap {
            mates.swap(0, 1);
        }
        write_pair(reads, mates);
        cli::assert_success(&run_read(mode, &reference, reads, &run, options));
        let artifact = run.join("mapping.citlali-fragments");
        cli::assert_success(&export(
            &reference,
            &artifact,
            &exported,
            &["--emit", "bam"],
        ));
        assert_same_file("alignments.bam", &run, &exported);
        let mut reader = noodles_bam::io::reader::Builder
            .build_from_path(run.join("alignments.bam"))
            .unwrap();
        let header = reader.read_header().unwrap();
        let records: Vec<_> = reader.record_bufs(&header).map(Result::unwrap).collect();
        assert_eq!(records.len(), 2);
        for record in records {
            assert!(!record.flags().is_unmapped(), "{mode} {direction}");
            let data = record.data();
            assert_eq!(
                data.get(b"XG"),
                expected.map(|(xg, _)| Value::from(xg)).as_ref()
            );
            assert_eq!(
                data.get(b"YD"),
                expected.map(|(_, yd)| Value::from(yd)).as_ref()
            );
        }
    }
}

#[test]
fn ambiguous_reads_keep_the_same_candidate_on_both_strands() {
    use std::fmt::Write as _;

    // All three copies share the seed. Only the last fits every definite
    // base. The first ambiguity run used to stop the forward chain's
    // continuation, so the origin was absent from refinement.
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let fasta = root.join("ref.fa");
    fs::write(
        &fasta,
        concat!(
            ">decoy1\nTAACCGCTATGAACACGGATAAGGAGATAAGGTCGAGGCTTGGGTACCCGCGTCGGAATAAAATCAGGAATCCAGACGCA\n",
            ">decoy2\nTAACCGCTATGAACACGGATAAGGAGATAAGGTCGAGGCCTGGGTACCCGGTTCGGTATAAAATCAGGAGTCTAGACGCA\n",
            ">origin\nTAACCGCTATGAACACGGATAAGGAGATAAGGTCGAGGCTTGGGTACCCGCGTCGGAATAAAATCAGGAGTCTAGACGCA\n"
        ),
    )
    .unwrap();
    let index = root.join("index");
    prepare(&fasta, &index);

    let reads = root.join("reads.fq");
    let forward =
        "TAACCGCTATGAACACGGATRRRRRRATAAGRTCGAGRCTTGGRTACCCRCGTCGRAATAARATCAGRAGTCTRGACGCR";
    let reverse =
        "YGCGTCYAGACTYCTGATYTTATTYCGACGYGGGTAYCCAAGYCTCGAYCTTATYYYYYYATCCGTGTTCATAGCGGTTA";
    let mut fastq = String::new();
    for (name, read) in [("forward", forward), ("reverse", reverse)] {
        writeln!(fastq, "@{name}\n{read}\n+\n{}", "I".repeat(read.len())).unwrap();
    }
    fs::write(&reads, fastq).unwrap();
    let output = root.join("output");
    cli::assert_success(
        &Command::new(binary())
            .args(["run", "dna", "--no-dedup", "-t", "1", "-m", "512MiB"])
            .arg("-r")
            .arg(index)
            .arg("-1")
            .arg(reads)
            .arg("-o")
            .arg(&output)
            .output()
            .unwrap(),
    );

    let mut bam = noodles_bam::io::reader::Builder
        .build_from_path(output.join("alignments.bam"))
        .unwrap();
    bam.read_header().unwrap();
    let records: Vec<_> = bam.records().map(Result::unwrap).collect();
    assert_eq!(records.len(), 2);
    assert_eq!(records[0].mapping_quality(), records[1].mapping_quality());
    for record in records {
        let name = record.name().unwrap().to_string();
        assert!(!record.flags().is_unmapped(), "{name}");
        assert_eq!(record.flags().is_reverse_complemented(), name == "reverse");
        assert_eq!(
            record.reference_sequence_id().unwrap().unwrap(),
            2,
            "{name}"
        );
        assert!(record.sequence().iter().eq(forward.bytes()), "{name}");
    }
}

#[test]
fn repetitive_mates_find_the_joint_origin_and_its_competitor() {
    let root = tempfile::tempdir().unwrap();
    let r1 = root.path().join("r1.fq");
    let r2 = root.path().join("r2.fq");
    let reads = [r1.as_path(), r2.as_path()];
    let left = &PAIRED_REFERENCE[..32];
    let right = &PAIRED_REFERENCE[PAIRED_REFERENCE.len() - 32..];
    write_pair(reads, [left, &reverse_complement(right)]);
    let mut fasta = Vec::new();
    // Each end alone has more copies than a single periodic probe used
    // to keep. Only the last contigs can explain both ends in order.
    // Both inner ends must still be eligible at the maximum gap, even
    // when the seed starts are farther apart.
    const GAP: usize = 1000;
    for i in 0..96 {
        fasta.extend(format!(">left-{i}\n").bytes());
        fasta.extend_from_slice(left);
        fasta.extend(format!("\n>right-{i}\n").bytes());
        fasta.extend_from_slice(right);
        fasta.push(b'\n');
    }
    for copies in 1..=2 {
        fasta.extend(format!(">pair-{copies}\n").bytes());
        fasta.extend_from_slice(left);
        fasta.extend_from_slice(&[b'N'; GAP]);
        fasta.extend_from_slice(right);
        fasta.push(b'\n');
        let input = root.path().join("ref.fa");
        let index = root.path().join(format!("index-{copies}"));
        let output = root.path().join(format!("out-{copies}"));
        fs::write(&input, &fasta).unwrap();
        prepare(&input, &index);
        cli::assert_success(&run_read("dna", &index, reads, &output, &[]));
        let mut bam = noodles_bam::io::reader::Builder
            .build_from_path(output.join("alignments.bam"))
            .unwrap();
        let header = bam.read_header().unwrap();
        let records: Vec<_> = bam.records().map(Result::unwrap).collect();
        assert_eq!(records.len(), 2);
        let id = records[0].reference_sequence_id().unwrap().unwrap();
        assert!(header
            .reference_sequences()
            .get_index(id)
            .unwrap()
            .0
            .starts_with(b"pair-"));
        for (record, start) in records.iter().zip([1, 1 + left.len() + GAP]) {
            assert_eq!(record.reference_sequence_id().unwrap().unwrap(), id);
            assert_eq!(
                usize::from(record.alignment_start().unwrap().unwrap()),
                start
            );
            assert_eq!(record.mapping_quality().unwrap().get() == 0, copies == 2);
        }
    }
}

/// Two unique, inward-facing reads. Place the second either across a known
/// unsequenced interval on the same contig or on a separate genomic source.
fn run_mate_gap_case(
    root: &Path,
    gap: usize,
    separate_contigs: bool,
    limits: &[(&str, Option<&str>, bool)],
) {
    let left = &PAIRED_REFERENCE[..32];
    let right = &PAIRED_REFERENCE[PAIRED_REFERENCE.len() - 32..];
    let reads = [root.join("r1.fq"), root.join("r2.fq")];
    let reads = reads.each_ref().map(|p| p.as_path());
    write_pair(reads, [left, &reverse_complement(right)]);
    let mut fasta = b">first\n".to_vec();
    fasta.extend(left);
    fasta.resize(fasta.len() + gap, b'N');
    if separate_contigs {
        fasta.extend(b"\n>second\n");
    }
    fasta.extend(right);
    fasta.push(b'\n');
    let path = root.join("ref.fa");
    fs::write(&path, fasta).unwrap();
    let index = root.join("index");
    prepare(&path, &index);
    for &(name, limit, proper) in limits {
        let out = root.join(name);
        let flags: Vec<_> = limit
            .into_iter()
            .flat_map(|k| ["--max-mate-gap", k])
            .collect();
        cli::assert_success(&run_read("dna", &index, reads, &out, &flags));
        let gap_report = read_report(&out, "run")["mapping_summary"]["max_mate_gap"].clone();
        assert_eq!(gap_report, limit.unwrap_or("1000").parse::<u64>().unwrap());
        let mut bam = noodles_bam::io::reader::Builder
            .build_from_path(out.join("alignments.bam"))
            .unwrap();
        bam.read_header().unwrap();
        let records = bam.records().collect::<Result<Vec<_>, _>>().unwrap();
        assert_eq!(records.len(), 2);
        for (i, r) in records.iter().enumerate() {
            assert!(!r.flags().is_unmapped());
            assert_eq!(
                r.reference_sequence_id().unwrap().unwrap(),
                usize::from(i == 1 && separate_contigs)
            );
            assert_eq!(
                r.alignment_start().unwrap().unwrap().get(),
                if i == 0 || separate_contigs {
                    1
                } else {
                    1 + left.len() + gap
                }
            );
            assert_eq!(r.flags().is_properly_segmented(), proper, "{name}");
        }
        if proper {
            let replay = root.join("replay");
            cli::assert_success(&export(
                &index,
                &out.join("mapping.citlali-fragments"),
                &replay,
                &[],
            ));
            assert_eq!(
                read_report(&replay, "export")["mapping_summary"]["max_mate_gap"],
                gap_report
            );
            assert_same_file("alignments.bam", &out, &replay);
        }
    }
}

#[test]
fn long_insert_is_proper_at_the_configured_inner_gap() {
    let root = tempfile::tempdir().unwrap();
    run_mate_gap_case(
        root.path(),
        1200,
        false,
        &[
            ("default", None, false),
            ("one-short", Some("1199"), false),
            ("exact", Some("1200"), true),
        ],
    );
}

#[test]
fn raising_mate_gap_does_not_merge_unrelated_contigs() {
    let root = tempfile::tempdir().unwrap();
    run_mate_gap_case(root.path(), 1200, true, &[("raised", Some("5000"), false)]);
}

#[test]
fn genomic_tails_disambiguate_a_perfect_bisulfite_overlap_between_copies() {
    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("ref.fa");
    let reference = dir.path().join("index");
    let output = dir.path().join("result");
    let first = dir.path().join("r1.fq");
    let second = dir.path().join("r2.fq");
    let middle = b"AGTTGCTCTGAGACACTATGGAACTGTGCACAAATTAGGCACGGAGTTTCTTGACTCAACCGAT";
    let mut template = [PAIRED_REFERENCE, middle, PAIRED_REFERENCE].concat();
    fs::write(&fasta, [b">copies\n".as_slice(), &template, b"\n"].concat()).unwrap();
    prepare(&fasta, &reference);

    template
        .iter_mut()
        .filter(|b| **b == b'C')
        .for_each(|b| *b = b'T');
    // Both reads cross from an identical repeat into distinct genomic sequence.
    let len = PAIRED_REFERENCE.len() + 8;
    let start = template.len() - len;
    let paths = [first.as_path(), second.as_path()];
    write_pair(
        paths,
        [&template[..len], &reverse_complement(&template[start..])],
    );
    cli::assert_success(&run_read(
        "meth",
        &reference,
        paths,
        &output,
        &["--direction", "directional"],
    ));
    let mut bam = noodles_bam::io::reader::Builder
        .build_from_path(output.join("alignments.bam"))
        .unwrap();
    bam.read_header().unwrap();
    let starts: Vec<_> = bam
        .records()
        .map(|record| usize::from(record.unwrap().alignment_start().unwrap().unwrap()))
        .collect();
    assert_eq!(starts, [1, start + 1]);
    let report = read_report(&output, "run");
    assert_eq!(
        report["mapping_summary"]["counts"]["physical"]["short_insert"],
        0
    );
}

#[test]
fn repetitive_seeds_retain_their_raw_offsets_after_reference_supported_read_through() {
    let root = tempfile::tempdir().unwrap();
    let reference = root.path().join("ref");
    let input = root.path().join("copies.fa");
    let template = "TGGGTTAACCATTCGCTCCAGCGTCATGAAAG";
    let mut copies = String::new();
    // Enough copies for a subsampled posting list in either orientation.
    for i in 0..1050 {
        copies.push_str(&format!(">copy{i}\n{template}\n"));
    }
    fs::write(&input, copies).unwrap();
    prepare(&input, &reference);
    let output = root.path().join("out");
    let r1 = root.path().join("r1.fq");
    let r2 = root.path().join("r2.fq");
    // Only ten paired bases meet the direct-overlap quality floor. R1
    // therefore seeds in reverse order before the short length is known.
    for (path, bases, quality, tail) in [
        (
            &r1,
            reverse_complement(template.as_bytes()),
            "*".repeat(22) + "IIIIIIIIII",
            73,
        ),
        (&r2, template.as_bytes().to_vec(), "I".repeat(32), 118),
    ] {
        let prefix = String::from_utf8(bases).unwrap();
        fs::write(
            path,
            format!(
                "@read\n{prefix}{}\n+\n{quality}{}\n",
                "N".repeat(tail),
                "!".repeat(tail)
            ),
        )
        .unwrap();
    }
    cli::assert_success(&run_read("dna", &reference, [&r1, &r2], &output, &[]));
    let report = read_report(&output, "run");
    let counts = &report["mapping_summary"]["counts"];
    assert_eq!(counts["physical"]["reference_resolved"], 1);
    assert_eq!(counts["physical"]["short_insert"], 1);
    assert_eq!(counts["equal_best_distinct_identity"], 1);
}

#[test]
fn copied_primers_cannot_establish_a_genomic_insert() {
    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference(dir.path());
    let r1 = dir.path().join("r1.fq");
    let r2 = dir.path().join("r2.fq");
    let paths = [r1.as_path(), r2.as_path()];
    let adapter = b"AGATCGGAAGAGC";
    let template = &PAIRED_REFERENCE[9..34];
    let first = [template, adapter].concat();
    let second = [reverse_complement(template).as_slice(), adapter].concat();
    write_pair(paths, [&first, &second]);
    // The adapters establish the same physical length in both runs.
    // Without both copies of both primers, the last case has no base left.
    for (name, lengths, three, expected_mapped) in [
        ("short", "4,5", "5,4", true),
        ("5p-only", "9,16", "0", true),
        ("both-copies", "9,16", "16,9", false),
    ] {
        let output = dir.path().join(name);
        cli::assert_success(&run_read(
            "meth",
            &reference,
            paths,
            &output,
            &[
                "--direction",
                "pbat",
                "--trim",
                lengths,
                "--trim-3p",
                three,
                "--end-3p",
                "fragment",
                "--adapter1",
                "AGATCGGAAGAGC",
                "--adapter2",
                "AGATCGGAAGAGC",
            ],
        ));
        let mut bam = noodles_bam::io::reader::Builder
            .build_from_path(output.join("alignments.bam"))
            .unwrap();
        bam.read_header().unwrap();
        let records: Vec<_> = bam.records().map(Result::unwrap).collect();
        assert_eq!(records.len(), 2);
        for record in records {
            assert_eq!(!record.flags().is_unmapped(), expected_mapped, "{name}");
        }
    }
}

#[test]
fn converted_seed_decoys_cannot_hide_a_true_mapping_tie() {
    use std::io::Read;

    let root = tempfile::tempdir().unwrap();
    let true_copy = b"GTGGTCGCTGCGTGAGTTCGCCCCCCACGCATATTCGCAGCAACTTCACGTTCTAACGTTGAGAATCTAGCGAGGG\
        GGTGGCCTCAGCCGAATTTCCCAGTCGTCTGATAGCGACGTGAAGCCGTTAGGCCACAGATCGCATGCTTTCCTCA\
        ATTGCTGTACGCGACTGTACCACACTGAGATGTGCCGAAACTCACTAAGCCTATATGATATCGGTATCCGTCTGAC\
        TGGCCTGCAAAGCTCACCTGGACTTGTTCACGGTCTGTGGGCCTTCGCAGTTAAATCTGGATTTGTAAGGAGCCCT\
        ATAATGTGGAAAAGGACGCCTGATGCGTCAACGCCTGTGAGGCTCCTTGTTCCAAGAAGTTGGCCCTGCCGCGCAT\
        TTAGG";
    let seed_decoy: Vec<_> = true_copy
        .iter()
        .map(|&b| if b == b'C' { b'T' } else { b })
        .collect();
    let mut pbat_query = true_copy.to_vec();
    for (base, following) in pbat_query.iter_mut().zip(&true_copy[1..]) {
        if *base == b'C' && *following != b'G' {
            *base = b'T';
        }
    }
    assert_eq!(true_copy[180], b'G');
    pbat_query[180] = b'A';
    let pbat_first = reverse_complement(&pbat_query[164..265]);
    let directional_second = reverse_complement(&true_copy[164..265]);

    let files = [root.path().join("tie-r1.fq"), root.path().join("tie-r2.fq")];
    let reads = [files[0].as_path(), files[1].as_path()];
    for (case, tied, decoys) in [
        ("late", true, 6),
        ("early", true, 6),
        ("unique", false, 6),
        ("late-high", true, 148),
    ] {
        let mut fasta = [b">true-a\n", true_copy.as_slice(), b"\n"].concat();
        if case == "early" {
            fasta.extend([b">true-b\n", true_copy.as_slice(), b"\n"].concat());
        }
        for i in 0..decoys {
            fasta.extend(format!(">decoy-{i}\n").bytes());
            fasta.extend_from_slice(&seed_decoy);
            fasta.push(b'\n');
        }
        if case.starts_with("late") {
            fasta.extend([b">true-b\n", true_copy.as_slice(), b"\n"].concat());
        }
        let path = root.path().join(format!("{case}.fa"));
        let reference = root.path().join(format!("{case}-reference"));
        fs::write(&path, fasta).unwrap();
        prepare(&path, &reference);
        let canonical = CanonicalReference::open(&reference).unwrap();
        let modes: &[&str] = if case == "late-high" {
            &["pbat"]
        } else {
            &["directional", "pbat"]
        };
        for &mode in modes {
            let mut options = vec!["--direction", mode];
            if mode == "pbat" {
                // Both mates observe the substitution that divides the converted match.
                write_pair(reads, [&pbat_first, &pbat_query[120..221]]);
                options.extend(["--trim", "4", "--ignore", "6"]);
            } else {
                write_pair(reads, [&true_copy[120..221], &directional_second]);
            }
            let output = root.path().join(format!("{case}-{mode}-output"));
            cli::assert_success(&run_read("meth", &reference, reads, &output, &options));
            let mut bam = noodles_bam::io::reader::Builder
                .build_from_path(output.join("alignments.bam"))
                .unwrap();
            bam.read_header().unwrap();
            let records: Vec<_> = bam.records().map(Result::unwrap).collect();
            assert_eq!(records.len(), 2, "{case} {mode}");
            for (record, pos) in records.iter().zip([121, 165]) {
                let contig = record.reference_sequence_id().unwrap().unwrap();
                assert!(
                    canonical.contigs()[contig].name.starts_with("true-"),
                    "{case} {mode}"
                );
                assert_eq!(
                    usize::from(record.alignment_start().unwrap().unwrap()),
                    pos,
                    "{case} {mode}"
                );
                let mapq = record.mapping_quality().unwrap().get();
                assert_eq!(mapq == 0, tied, "{case} {mode}");
            }
            let mut coverage = String::new();
            flate2::read::MultiGzDecoder::new(
                fs::File::open(output.join("methylation.cov.gz")).unwrap(),
            )
            .read_to_string(&mut coverage)
            .unwrap();
            assert_eq!(
                coverage.is_empty(),
                tied,
                "{case} {mode}: only the unique fragment contributes coverage"
            );
            let html = fs::read_to_string(output.join("citlali.html")).unwrap();
            assert_eq!(
                html.contains("No CpG has a methylated or unmethylated call."),
                tied
            );
        }
    }
}

#[test]
fn tied_pbat_chimera_counts_only_the_fixed_source_once_across_copies() {
    use std::io::Read;

    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("ref.fa");
    let reference = dir.path().join("reference");
    let fixed = std::str::from_utf8(PAIRED_REFERENCE).unwrap();
    let repeated = "TTAATCGGCATCGCCGGTTAACTCAGACTACCAGGAATAGACCCTCGGCCAATAACTCAACGGGCCCT";
    fs::write(
        &fasta,
        format!(">fixed\n{fixed}\n>a\n{repeated}\n>b\n{repeated}\n"),
    )
    .unwrap();
    prepare(&fasta, &reference);
    let sequence = format!("{fixed}{repeated}").replace('G', "A");
    let reverse = reverse_complement(sequence.as_bytes());
    let paths = [dir.path().join("r1.fq"), dir.path().join("r2.fq")];
    for (path, read) in paths
        .iter()
        .zip([sequence.as_str(), std::str::from_utf8(&reverse).unwrap()])
    {
        let quality = "I".repeat(read.len());
        fs::write(
            path,
            format!("@first\n{read}\n+\n{quality}\n@second\n{read}\n+\n{quality}\n"),
        )
        .unwrap();
    }
    let out = dir.path().join("out");
    cli::assert_success(&run_read(
        "meth",
        &reference,
        paths.each_ref().map(|p| p.as_path()),
        &out,
        &["--direction", "pbat", "--trim", "6"],
    ));
    let report = read_report(&out, "run");
    assert_eq!(report["mapping_summary"]["equal_best_distinct_identity"], 2);
    let per_contig = &report["execution_summary"]["per_contig"];
    assert_eq!(per_contig["multi_contig_fragments"], 2);
    let rows = per_contig["contigs"].as_array().unwrap();
    assert!(rows.iter().all(|row| row["mapped_fragments"] == 0));
    assert_eq!(rows[0]["name"], "fixed");
    assert!(
        rows[0]["context_calls"]["cg"]["unmethylated"]
            .as_u64()
            .unwrap()
            > 0
    );
    let mut bam = noodles_bam::io::reader::Builder
        .build_from_path(out.join("alignments.bam"))
        .unwrap();
    let header = bam.read_header().unwrap();
    let mut supplementary = 0;
    for record in bam.record_bufs(&header).map(Result::unwrap) {
        assert_eq!(record.mapping_quality().unwrap().get(), 0);
        assert!(!record.flags().is_duplicate());
        supplementary += usize::from(record.flags().is_supplementary());
        assert_eq!(
            record.data().get(b"YD"),
            Some(&noodles_sam::alignment::record_buf::data::field::Value::from("r"))
        );
    }
    assert!(supplementary > 0);
    let mut coverage = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(out.join("methylation.cov.gz")).unwrap())
        .read_to_string(&mut coverage)
        .unwrap();
    let expected: String = fixed
        .match_indices("CG")
        .map(|(i, _)| i + 2) // Canonical G, 1-based
        .map(|p| format!("fixed\t{p}\t{p}\t0.000000\t0\t1\n"))
        .collect();
    assert_eq!(coverage, expected);
}

#[test]
fn no_dedup_counts_confident_sources_of_tied_pairs_in_both_methylation_states() {
    use std::fmt::Write as _;
    use std::io::Read;

    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("reference.fa");
    let reference = dir.path().join("reference");
    let genome = include_str!("fixtures/tied-mate-methylation.fa");
    fs::write(&fasta, genome).unwrap();
    cli::assert_success(&prepare_command(&fasta, &reference, &["--indexes", "meth"]));
    let core = |name: &str| {
        &genome
            .lines()
            .skip_while(|line| *line != name)
            .nth(1)
            .unwrap()
            .as_bytes()[50..175]
    };
    let mut fastq = [String::new(), String::new()];
    for label in ["both-tied", "state-resolves"] {
        for (state, restore) in [("u", false), ("m", true)] {
            let [mut first, mut second] = ["fixed", "left"].map(|role| {
                core(&format!(">{label}-{role}"))
                    .iter()
                    .map(|&base| if base == b'C' { b'T' } else { base })
                    .collect::<Vec<_>>()
            });
            if restore {
                first[35] = b'C';
                first[80] = b'C';
                second[49] = b'C';
            }
            for (mate, read) in [first, reverse_complement(&second)].iter().enumerate() {
                writeln!(
                    fastq[mate],
                    "@{label}-{state}/{}\n{}\n+\n{}",
                    mate + 1,
                    std::str::from_utf8(read).unwrap(),
                    "I".repeat(read.len())
                )
                .unwrap();
            }
        }
    }
    let reads = [dir.path().join("r1.fq"), dir.path().join("r2.fq")];
    for (path, text) in reads.iter().zip(fastq) {
        fs::write(path, text).unwrap();
    }
    let out = dir.path().join("run");
    let emit = ["--emit", "bam,coverage,cx-report,pat"];
    cli::assert_success(&run_read(
        "meth",
        &reference,
        reads.each_ref().map(|path| path.as_path()),
        &out,
        &[&["--direction", "directional", "--no-dedup"][..], &emit].concat(),
    ));
    let report = read_report(&out, "run");
    assert_eq!(report["mapping_summary"]["mapped"], 4);
    assert_eq!(report["mapping_summary"]["equal_best_distinct_identity"], 3);
    let execution = &report["execution_summary"];
    assert_eq!(execution["pat"]["patterns"], 0);
    let mut coverage = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(out.join("methylation.cov.gz")).unwrap())
        .read_to_string(&mut coverage)
        .unwrap();
    for label in ["both-tied-fixed", "state-resolves-fixed"] {
        for coordinate in [86, 131] {
            let row = format!("{label}\t{coordinate}\t{coordinate}\t50.000000\t1\t1");
            assert!(coverage.lines().any(|line| line == row), "missing {row}");
        }
    }
    assert!(coverage.lines().all(|line| {
        line.starts_with("both-tied-fixed\t") || line.starts_with("state-resolves-fixed\t")
    }));

    let contigs = execution["per_contig"]["contigs"].as_array().unwrap();
    for contig in contigs {
        let name = contig["name"].as_str().unwrap();
        let contexts = &contig["context_calls"];
        if name == "both-tied-fixed" {
            for context in ["chg", "chh"] {
                assert!(contexts[context]["unmethylated"].as_u64().unwrap() > 0);
            }
        }
        if name == "both-tied-left" || name == "both-tied-right" {
            for context in ["cg", "chg", "chh", "unresolved"] {
                assert_eq!(contexts[context]["methylated"], 0, "{name} {context}");
                assert_eq!(contexts[context]["unmethylated"], 0, "{name} {context}");
            }
        }
    }
    for stage in ["pre_exclusion", "final_support"] {
        let counts = &execution["mbias"][stage]["36"]["r1"][0];
        assert_eq!(counts["c2t_m"], 2, "{stage}");
        assert_eq!(counts["c2t_u"], 2, "{stage}");
    }
    let replay = dir.path().join("export");
    cli::assert_success(&export(
        &reference,
        &out.join("mapping.citlali-fragments"),
        &replay,
        &emit,
    ));
    for name in [
        "alignments.bam",
        "methylation.cov.gz",
        "methylation.CX_report.txt.gz",
        "methylation.pat.gz",
        "methylation.pat.gz.csi",
    ] {
        assert_same_file(name, &out, &replay);
    }
    let replay_report = read_report(&replay, "export");
    assert_eq!(replay_report["mapping_summary"], report["mapping_summary"]);
    for key in ["methylation_details", "mbias", "per_contig"] {
        assert_eq!(replay_report["execution_summary"][key], execution[key]);
    }
}

#[test]
fn a_conversion_change_at_a_junction_does_not_create_a_false_cpg() {
    use std::io::Read;

    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("ref.fa");
    let index = dir.path().join("index");
    let left = std::str::from_utf8(PAIRED_REFERENCE).unwrap();
    let edge = "TCGGGTGAAAGTGGGAGTGGAGG";
    let core = "AGGCGGTGGGTGTCTAGCATTAATACTATCAAAAGCACCAAAGAAAGTATACAATTCCCACCGGAAAAAGCAACTTGGCC";
    fs::write(&fasta, format!(">left\n{left}\n>right\n{edge}{core}\n")).unwrap();
    prepare(&fasta, &index);
    let paths = [dir.path().join("R1.fq"), dir.path().join("R2.fq")];
    let paths = paths.each_ref().map(|p| p.as_path());
    let converted = core.replace('G', "A");
    let switched = edge.replace("CG", "CA");
    for (name, prefix, rest, expected) in [
        ("retained", edge, converted.as_str(), vec![28, 86]),
        ("converted", &switched, &converted, vec![28, 86]),
        ("uniform", edge, core, vec![3, 28, 86]),
    ] {
        let molecule = format!("{}{prefix}{rest}", left.replace('G', "A"));
        let seq = molecule.as_bytes();
        write_pair(paths, [seq, &reverse_complement(seq)]);
        let options = ["--direction", "pbat", "--trim", "6"];
        let out = dir.path().join(name);
        cli::assert_success(&run_read("meth", &index, paths, &out, &options));
        let mut coverage = String::new();
        flate2::read::MultiGzDecoder::new(fs::File::open(out.join("methylation.cov.gz")).unwrap())
            .read_to_string(&mut coverage)
            .unwrap();
        let positions = |contig: &str| {
            coverage
                .lines()
                .filter_map(|line| {
                    let mut fields = line.split('\t');
                    (fields.next() == Some(contig))
                        .then(|| fields.next().unwrap().parse::<usize>().unwrap())
                })
                .collect::<Vec<_>>()
        };
        assert_eq!(positions("left"), [22, 32, 39, 47, 69], "{name}");
        assert_eq!(positions("right"), expected, "{name}");
    }
}

#[test]
fn export_inherits_or_overrides_duplicate_grouping_in_both_directions() {
    use std::io::Read;

    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference(dir.path());
    let reads = [dir.path().join("R1.fq"), dir.path().join("R2.fq")];
    let paths = reads.each_ref().map(|p| p.as_path());
    for mode in ["dna", "meth"] {
        let sequence: Vec<_> = PAIRED_REFERENCE
            .iter()
            .map(|&b| if mode == "meth" && b == b'C' { b'T' } else { b })
            .collect();
        write_pair(
            paths,
            [&sequence[8..40], &reverse_complement(&sequence[24..54])],
        );
        for (mate, path) in paths.iter().enumerate() {
            let first = fs::read_to_string(path).unwrap();
            let (_, tail) = first.split_once('\n').unwrap();
            let role = mate + 1;
            fs::write(
                path,
                format!(
                    "{first}@independent/{role}\n{tail}@unmapped/{role}\nNNNNNNNN\n+\nIIIIIIII\n"
                ),
            )
            .unwrap();
        }

        let baseline = dir.path().join(format!("{mode}-coordinate"));
        let separate = dir.path().join(format!("{mode}-separate"));
        let mut flags = vec![];
        if mode == "meth" {
            flags.extend(["--direction", "directional", "-e", "bam,coverage,pat"]);
        }
        cli::assert_success(&run_read(mode, &reference, paths, &baseline, &flags));
        flags.push("--no-dedup");
        cli::assert_success(&run_read(mode, &reference, paths, &separate, &flags));
        for (directory, copies, policy) in [(&baseline, 1, "coordinate"), (&separate, 2, "none")] {
            let report = read_report(directory, "run");
            assert_eq!(report["mapping_summary"]["molecule_grouping"], policy);
            assert_eq!(report["execution_summary"]["molecule_grouping"], policy);
            let mut reader = noodles_bam::io::reader::Builder
                .build_from_path(directory.join("alignments.bam"))
                .unwrap();
            reader.read_header().unwrap();
            let flags: Vec<_> = reader.records().map(|r| r.unwrap().flags()).collect();
            assert_eq!(flags.len(), 6);
            assert_eq!(
                flags.iter().filter(|f| f.is_duplicate()).count(),
                if copies == 1 { 2 } else { 0 }
            );
            if mode == "meth" {
                let mut coverage = String::new();
                flate2::read::MultiGzDecoder::new(
                    fs::File::open(directory.join("methylation.cov.gz")).unwrap(),
                )
                .read_to_string(&mut coverage)
                .unwrap();
                // The mates overlap at CpGs 31 and 38: count once per input fragment, never twice.
                let expected: String = [21, 31, 38, 46]
                    .iter()
                    .map(|pos| format!("chr1\t{pos}\t{pos}\t0.000000\t0\t{copies}\n"))
                    .collect();
                assert_eq!(coverage, expected);
            }
        }

        for original in [&baseline, &separate] {
            let artifact = original.join("mapping.citlali-fragments");
            for (label, flag, expected) in [
                ("inherited", None, original),
                ("coordinate", Some("--dedup"), &baseline),
                ("separate", Some("--no-dedup"), &separate),
            ] {
                let replay = original.join(label);
                let mut options: Vec<&str> = flag.into_iter().collect();
                if mode == "meth" {
                    options.extend(["-e", "bam,coverage,pat"]);
                }
                cli::assert_success(&export(&reference, &artifact, &replay, &options));
                let report = read_report(&replay, "export");
                assert_eq!(
                    report["mapping_summary"],
                    read_report(original, "run")["mapping_summary"]
                );
                let expected_report = read_report(expected, "run");
                let execution = &report["execution_summary"];
                assert_eq!(
                    execution["molecule_grouping"],
                    expected_report["execution_summary"]["molecule_grouping"]
                );
                assert_eq!(
                    execution["molecule_summary"]["key_counts"],
                    expected_report["execution_summary"]["molecule_summary"]["key_counts"]
                );
                if original == &separate && expected == &baseline {
                    let producer_keys = &report["mapping_summary"]["counts"]["molecule_keys"];
                    assert_eq!(producer_keys["complete"], 0);
                    assert_eq!(producer_keys["assay_not_enabled"], 2);
                }
                if expected == &baseline {
                    assert_eq!(execution["molecule_summary"]["key_counts"]["complete"], 2);
                    assert_eq!(
                        execution["molecule_summary"]["key_counts"]["no_placement"],
                        1
                    );
                } else {
                    assert!(execution["molecule_summary"]["key_counts"].is_null());
                }
                let html = fs::read_to_string(replay.join("citlali.html")).unwrap();
                assert_eq!(
                    html.contains("Original duplicate grouping"),
                    original != expected
                );
                // Explain the keys the current output actually used.
                assert_eq!(
                    html.contains("not checked for duplicates: 1 not mapped."),
                    expected == &baseline
                );
                assert_same_file("alignments.bam", &replay, expected);
                if mode == "meth" {
                    assert_same_file("methylation.cov.gz", &replay, expected);
                    assert_same_file("methylation.pat.gz", &replay, expected);
                }
            }
        }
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
fn mbias_report_distinguishes_before_exclusions_and_final_calls() {
    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference(dir.path());
    let reads = [dir.path().join("R1.fq"), dir.path().join("R2.fq")];
    let paths = reads.each_ref().map(|p| p.as_path());
    let converted = PAIRED_REFERENCE
        .iter()
        .map(|&base| if base == b'C' { b'T' } else { base })
        .collect::<Vec<_>>();
    write_pair(
        paths,
        [&converted[8..40], &reverse_complement(&converted[24..54])],
    );
    // Two identical physical molecules in the FASTQ: coordinate grouping
    // collapses them, and the two mates overlap at CpGs.
    for (i, path) in reads.iter().enumerate() {
        let first = fs::read_to_string(path).unwrap();
        let (_, tail) = first.split_once('\n').unwrap();
        fs::write(path, format!("{first}@duplicate/{}\n{tail}", i + 1)).unwrap();
    }
    let flags = ["--direction", "directional", "--trim", "6", "--ignore", "4"];
    let baseline = dir.path().join("baseline");
    let mut baseline_flags = flags.to_vec();
    baseline_flags.push("--no-mbias");
    cli::assert_success(&run_read(
        "meth",
        &reference,
        paths,
        &baseline,
        &baseline_flags,
    ));
    let original = read_report(&baseline, "run");
    assert!(original["execution_summary"].get("mbias").is_none());
    let run = dir.path().join("report");
    cli::assert_success(&run_read("meth", &reference, paths, &run, &flags));
    let artifact = run.join("mapping.citlali-fragments");
    let replay = dir.path().join("replay");
    cli::assert_success(&export(&reference, &artifact, &replay, &[]));
    for name in ["methylation.cov.gz", "alignments.bam", "alignments.bam.bai"] {
        assert_same_file(name, &run, &baseline);
        assert_same_file(name, &replay, &baseline);
    }
    let without_trace = dir.path().join("without-trace");
    cli::assert_success(&export(
        &reference,
        &artifact,
        &without_trace,
        &["--emit", "coverage"],
    ));
    let report = read_report(&run, "run");
    let export_report = read_report(&replay, "export");
    assert_eq!(
        report["execution_summary"]["mbias"],
        read_report(&without_trace, "export")["execution_summary"]["mbias"]
    );
    let execution = &report["execution_summary"];
    let data = &execution["mbias"];
    assert_eq!(*data, export_report["execution_summary"]["mbias"]);
    assert_eq!(
        execution["methylation_details"],
        original["execution_summary"]["methylation_details"]
    );
    let lengths = &report["mapping_summary"]["fragment_lengths"];
    assert_eq!(
        lengths,
        &export_report["mapping_summary"]["fragment_lengths"]
    );
    assert_eq!(lengths["histogram"], serde_json::json!({"46": 2}));
    assert_eq!(execution["molecule_summary"]["duplicates"], 1);
    assert_eq!(
        execution["methylation_settings"]["end_excluded_bases"],
        serde_json::json!([10, 10])
    );
    let by_stage = |name: &str| data[name].as_object().unwrap();
    let counts = |stage: &str, context, state: char| -> u64 {
        by_stage(stage)
            .values()
            .flat_map(|e| ["r1", "r2"].map(|mate| &e[mate][context]))
            .flat_map(|e| {
                [format!("c2t_{state}"), format!("g2a_{state}")]
                    .map(|key| e[&key].as_u64().unwrap())
            })
            .sum()
    };
    for (i, label) in ["cg", "chg", "chh"].into_iter().enumerate() {
        for (state, detail) in [('m', "methylated"), ('u', "unmethylated")] {
            assert_eq!(
                counts("final_support", i, state),
                execution["methylation_details"]["context_calls"][label][detail]
                    .as_u64()
                    .unwrap()
            );
        }
    }
    assert!(counts("pre_exclusion", 0, 'u') > counts("final_support", 0, 'u'));
    assert!(by_stage("pre_exclusion")
        .keys()
        .any(|c| c.parse::<u64>().unwrap() <= 10));
    assert!(by_stage("final_support")
        .keys()
        .all(|c| c.parse::<u64>().unwrap() > 10));

    let html = fs::read_to_string(run.join("citlali.html")).unwrap();
    assert!(html.contains("<h2 id=\"mbias\">"));
    assert!(!html.contains("<script") && !html.contains("src=\"http"));
}

#[test]
fn bam_checks_names_and_labels_without_restricting_native_archive_export() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let reference = sample_reference(root);
    let paths = [root.join("R1.fq"), root.join("R2.fq")];
    let reads = paths.each_ref().map(|path| path.as_path());
    let reverse = reverse_complement(PAIRED_REFERENCE);
    for (case, name, label, message) in [
        (
            "at",
            &b"a@b"[..],
            None,
            "invalid BAM read name \"a@b\" at fragment 1",
        ),
        (
            "star",
            &b"*"[..],
            None,
            "invalid BAM read name \"*\" at fragment 1",
        ),
        (
            "del",
            &b"a\x7f"[..],
            None,
            "invalid BAM read name \"a\\x7f\" at fragment 1",
        ),
        (
            "non-ascii",
            &b"a\xff"[..],
            None,
            "invalid BAM read name \"a\\xff\" at fragment 1",
        ),
        (
            "group",
            &b"read"[..],
            Some(("--rg", "ID")),
            "--rg (ID) must be nonempty printable ASCII",
        ),
        (
            "sample",
            &b"read"[..],
            Some(("--sample", "SM")),
            "--sample (SM) must be nonempty printable ASCII",
        ),
        (
            "library",
            &b"read"[..],
            Some(("--library", "LB")),
            "--library (LB) must be nonempty printable ASCII",
        ),
    ] {
        for (index, (path, sequence)) in reads
            .into_iter()
            .zip([PAIRED_REFERENCE, &reverse])
            .enumerate()
        {
            let mut record = vec![b'@'];
            record.extend_from_slice(name);
            record.extend_from_slice(if index == 0 { b"/1\n" } else { b"/2\n" });
            record.extend_from_slice(sequence);
            record.extend_from_slice(b"\n+\n");
            record.extend(std::iter::repeat_n(b'I', sequence.len()));
            record.push(b'\n');
            fs::write(path, record).unwrap();
        }
        let mut options = vec!["--direction", "directional", "--emit", "coverage"];
        if let Some((flag, _)) = label {
            options.extend([flag, "試料"]);
        }
        let native = root.join(case);
        cli::assert_success(&run_read("meth", &reference, reads, &native, &options));
        let archive = native.join("mapping.citlali-fragments");
        let replay = root.join(format!("{case}-coverage"));
        cli::assert_success(&export(
            &reference,
            &archive,
            &replay,
            &["--emit", "coverage"],
        ));
        assert_same_file("methylation.cov.gz", &native, &replay);

        options[3] = "bam";
        let bam_run = root.join(format!("{case}-bam-run"));
        let run = run_read("meth", &reference, reads, &bam_run, &options);
        let stderr = String::from_utf8_lossy(&run.stderr);
        assert!(stderr.contains("The run stopped before publishing a fragment archive."));
        assert!(stderr.contains("use --emit coverage"));
        failure(run, 1, message);
        assert!(!bam_run.exists());
        assert!(!root
            .join(format!("{case}-bam-run.recovered.citlali-fragments"))
            .exists());

        let bytes = fs::read(&archive).unwrap();
        let bam_export = root.join(format!("{case}-bam-export"));
        let result = export(&reference, &archive, &bam_export, &["--emit", "bam"]);
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(stderr.contains("The saved fragment archive is unchanged."));
        assert!(stderr.contains("use --emit coverage"));
        let expected = if let Some((flag, tag)) = label {
            assert!(stderr.contains(&format!(
                "Map the FASTQs with a printable ASCII value for {flag} to get BAM."
            )));
            assert!(!stderr.contains(message));
            format!("saved @RG {tag} must be nonempty printable ASCII")
        } else {
            assert!(stderr.contains("Correct the FASTQ read names and map again to get BAM."));
            message.to_owned()
        };
        failure(result, 1, &expected);
        assert_eq!(fs::read(&archive).unwrap(), bytes);
        assert!(!bam_export.exists());

        if case == "star" {
            let out = root.join("dna-bam-run");
            let result = run_read("dna", &reference, reads, &out, &[]);
            assert!(!String::from_utf8_lossy(&result.stderr).contains("--emit coverage"));
            failure(result, 1, message);
        }
    }
}

#[test]
fn bam_writes_only_explicit_sample_and_library_labels_in_run_and_export() {
    use noodles_sam::alignment::record_buf::data::field::Value;
    use noodles_sam::header::record::value::map::read_group::tag::{LIBRARY, SAMPLE};

    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference(dir.path());
    let r1 = dir.path().join("r1.fq");
    let r2 = dir.path().join("r2.fq");
    let reads = [r1.as_path(), r2.as_path()];
    let converted: Vec<_> = PAIRED_REFERENCE
        .iter()
        .map(|&base| if base == b'C' { b'T' } else { base })
        .collect();
    write_pair(
        reads,
        [&converted[8..40], &reverse_complement(&converted[24..54])],
    );

    let mut unlabeled_records = None;
    for (case, sample, library, read_group) in [
        ("none", None, None, None),
        ("sample", Some("specimen-A"), None, None),
        ("library", None, Some("library-B"), None),
        ("both", Some("specimen A"), Some("library B"), Some("run C")),
    ] {
        let mut args = vec!["--direction", "directional"];
        for (flag, value) in [
            ("--sample", sample),
            ("--library", library),
            ("--rg", read_group),
        ] {
            if let Some(value) = value {
                args.extend([flag, value]);
            }
        }
        let mapped = dir.path().join(case);
        let replay = dir.path().join(format!("{case}-export"));
        cli::assert_success(&run_read("meth", &reference, reads, &mapped, &args));
        cli::assert_success(&export(
            &reference,
            &mapped.join("mapping.citlali-fragments"),
            &replay,
            &[],
        ));

        let id = read_group.unwrap_or("citlali");
        for output in [&mapped, &replay] {
            let mut reader = noodles_bam::io::reader::Builder
                .build_from_path(output.join("alignments.bam"))
                .unwrap();
            let header = reader.read_header().unwrap();
            assert_eq!(header.read_groups().len(), 1);
            let rg = &header.read_groups()[id.as_bytes()];
            let fields = rg.other_fields();
            assert_eq!(
                fields.get(&SAMPLE).map(|s| &s[..]),
                sample.map(str::as_bytes)
            );
            assert_eq!(
                fields.get(&LIBRARY).map(|s| &s[..]),
                library.map(str::as_bytes)
            );

            let mut records: Vec<_> = reader.record_bufs(&header).map(Result::unwrap).collect();
            assert_eq!(records.len(), 2);
            for record in &mut records {
                assert!(record.flags().is_properly_segmented());
                assert!(record.data().get(b"ZP").is_none());
                let (_, tag) = record.data_mut().remove(b"RG").expect("missing BAM RG tag");
                assert_eq!(tag, Value::from(id));
            }
            assert_eq!(
                unlabeled_records.get_or_insert_with(|| records.clone()),
                &records
            );
            assert_same_file("methylation.cov.gz", output, &dir.path().join("none"));
        }
    }
}

#[test]
fn directional_wgbs_run_excludes_fragment_ends_once_in_coverage() {
    use std::io::Read;

    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference(dir.path());
    let output = dir.path().join("wgbs");
    let r1 = dir.path().join("r1.fq");
    let r2 = dir.path().join("r2.fq");
    let paths = [r1.as_path(), r2.as_path()];
    let converted: Vec<_> = PAIRED_REFERENCE
        .iter()
        .map(|&base| if base == b'C' { b'T' } else { base })
        .collect();
    let second = reverse_complement(&converted[24..54]);
    write_pair(paths, [&converted[8..40], &second]);
    let options = ["--direction", "directional", "--trim", "6", "--ignore", "4"];
    cli::assert_success(&run_read("meth", &reference, paths, &output, &options));
    let mut coverage = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(output.join("methylation.cov.gz")).unwrap())
        .read_to_string(&mut coverage)
        .unwrap();
    let calls: Vec<_> = coverage
        .lines()
        .map(|line| {
            let fields: Vec<_> = line.split('\t').collect();
            (fields[1].parse::<usize>().unwrap(), fields[4], fields[5])
        })
        .collect();
    // CpG 46 is eight bases in from the R2 physical end. CpGs 31 and
    // 38 are read by both mates, but each contributes only one U call.
    assert_eq!(calls, [(21, "0", "1"), (31, "0", "1"), (38, "0", "1")]);
    let asymmetric = dir.path().join("asymmetric");
    cli::assert_success(&run_read(
        "meth",
        &reference,
        paths,
        &asymmetric,
        &[
            "--direction",
            "directional",
            "--trim",
            "6,3",
            "--ignore",
            "17,4",
            "--platform",
            "illumina",
        ],
    ));
    let replay = dir.path().join("asymmetric-export");
    cli::assert_success(&export(
        &reference,
        &asymmetric.join("mapping.citlali-fragments"),
        &replay,
        &["--platform", "ILLUMINA"],
    ));
    let bam = asymmetric.join("alignments.bam");
    let mut reader = noodles_bam::io::reader::Builder
        .build_from_path(&bam)
        .unwrap();
    let header = reader.read_header().unwrap();
    let rg = header.read_groups().values().next().unwrap();
    let pl = noodles_sam::header::record::value::map::read_group::tag::PLATFORM;
    assert_eq!(rg.other_fields().get(&pl).unwrap(), "ILLUMINA");
    assert_same_file("alignments.bam", &replay, &asymmetric);
    let asymmetric_run = read_report(&asymmetric, "run");
    let asymmetric_export = read_report(&replay, "export");
    assert_eq!(
        asymmetric_run["execution_summary"]["methylation_settings"],
        serde_json::json!({
            "end_3p": "read",
            "end_excluded_bases": [23, 7],
            "ignore": [17, 4],
            "ignore_3p": [0, 0]
        })
    );
    assert_eq!(
        asymmetric_run["execution_summary"]["methylation_settings"],
        asymmetric_export["execution_summary"]["methylation_settings"]
    );
    assert_eq!(
        asymmetric_run["mapping_summary"]["methylation_directionality"],
        "directional"
    );
    assert_eq!(
        asymmetric_run["mapping_summary"],
        asymmetric_export["mapping_summary"]
    );
    let html = fs::read_to_string(replay.join("citlali.html")).unwrap();
    assert!(html.contains("Methylation library, directional"));
    assert!(html.contains("Original ignore at the read start (5′)</th><td>R1 17, R2 4 bases"));
    assert!(html.contains("Applied ignore at the read start (5′)</th><td>R1 17, R2 4 bases"));
    let saved = fs::read(asymmetric.join("methylation.cov.gz")).unwrap();
    assert_eq!(saved, fs::read(replay.join("methylation.cov.gz")).unwrap());
    let mut adjusted = String::new();
    flate2::read::MultiGzDecoder::new(&saved[..])
        .read_to_string(&mut adjusted)
        .unwrap();
    // Excluding 23 bases of R1 leaves CpG 21 without a base. R2 still
    // covers CpG 31, and its own seven bases leave CpG 46 accessible.
    assert_eq!(
        adjusted
            .lines()
            .map(|line| line.split('\t').nth(1).unwrap())
            .collect::<Vec<_>>(),
        ["31", "38", "46"]
    );
    // Lowercasing the sequence in the FASTA must not invalidate the saved run.
    let lower_fasta = dir.path().join("lower.fa");
    fs::write(
        &lower_fasta,
        [
            b">chr1\n".as_slice(),
            &PAIRED_REFERENCE.to_ascii_lowercase(),
            b"\n",
        ]
        .concat(),
    )
    .unwrap();
    let lower_reference = dir.path().join("lower-ref");
    prepare(&lower_fasta, &lower_reference);
    let regenerated = dir.path().join("export");
    cli::assert_success(&export(
        &lower_reference,
        &output.join("mapping.citlali-fragments"),
        &regenerated,
        &[],
    ));
    assert_eq!(
        fs::read(output.join("methylation.cov.gz")).unwrap(),
        fs::read(regenerated.join("methylation.cov.gz")).unwrap()
    );
    let report = read_report(&output, "run");
    assert_eq!(report["mode"], "meth");
    let execution = &report["execution_summary"];
    assert_eq!(
        execution["reference_format_version"],
        citlali::reference::ARTIFACT_FORMAT_VERSION
    );
    assert_eq!(
        execution["fragment_format_version"],
        citlali::fragment_record::artifact::FORMAT_VERSION
    );
    assert_eq!(
        execution["coverage"],
        output.join("methylation.cov.gz").to_str().unwrap()
    );
    assert_eq!(execution["methylation_sites"], calls.len());
    assert_eq!(
        report["mapping_summary"],
        read_report(&regenerated, "export")["mapping_summary"]
    );

    for (emit, files, omitted) in [
        (
            "coverage",
            ["methylation.cov.gz"].as_slice(),
            ["alignments.bam", "alignments.bam.bai"].as_slice(),
        ),
        (
            "bam",
            ["alignments.bam", "alignments.bam.bai"].as_slice(),
            ["methylation.cov.gz"].as_slice(),
        ),
    ] {
        let selected = dir.path().join(emit);
        let mut args = options.to_vec();
        let requested = ["--emit", emit];
        args.extend_from_slice(&requested);
        args.push("--no-fragments");
        cli::assert_success(&run_read("meth", &reference, paths, &selected, &args));
        let replay = dir.path().join(format!("export-{emit}"));
        cli::assert_success(&export(
            &reference,
            &output.join("mapping.citlali-fragments"),
            &replay,
            &requested,
        ));
        assert_eq!(
            read_report(&replay, "export")["mapping_summary"],
            report["mapping_summary"]
        );
        let selected_report = read_report(&selected, "run");
        let details = &selected_report["execution_summary"];
        assert!(details["artifact"].is_null());
        assert_eq!(
            details["reference_format_version"],
            citlali::reference::ARTIFACT_FORMAT_VERSION
        );
        assert_eq!(
            details.get("fragment_format_version"),
            Some(&serde_json::Value::Null)
        );
        assert!(!selected.join("mapping.citlali-fragments").exists());
        assert_eq!(details["molecule_summary"], execution["molecule_summary"]);
        let mut expected_mapping = report["mapping_summary"].clone();
        expected_mapping["artifact_integrity"] = serde_json::Value::Null;
        assert_eq!(selected_report["mapping_summary"], expected_mapping);
        for key in [
            "bam",
            "bam_index",
            "bam_sha256",
            "bam_index_sha256",
            "bam_records",
            "mapped_bam_records",
        ] {
            assert_eq!(details[key].is_null(), emit == "coverage", "{key}");
        }
        for key in [
            "coverage",
            "coverage_sha256",
            "methylation_sites",
            "methylation_details",
            "methylation_settings",
        ] {
            assert_eq!(details[key].is_null(), emit == "bam", "{key}");
        }
        for result in [&selected, &replay] {
            for name in files {
                assert_same_file(name, result, &output);
            }
            for name in omitted {
                assert!(!result.join(name).exists());
            }
        }
    }
    let invalid = dir.path().join("invalid");
    failure(
        export(
            &reference,
            &output.join("mapping.citlali-fragments"),
            &invalid,
            &["--emit", "coverage", "--platform", "ILLUMINA"],
        ),
        1,
        "--platform requires BAM",
    );
    assert!(!invalid.exists());
    failure(
        run_read(
            "meth",
            &reference,
            paths,
            &invalid,
            &["--direction", "directional", "--emit", "bam", "--cpg-trace"],
        ),
        2,
        "--cpg-trace",
    );
    assert!(!invalid.exists());
}

#[test]
fn distinct_affine_starts_sharing_an_end_have_zero_paired_mapq() {
    use citlali::fragment_record::artifact::ArtifactReader;
    use citlali::runtime::memory::MemoryBudget;

    let dir = tempfile::tempdir().unwrap();
    let sequence = concat!(
        "CTCTCTCTCTCTCTCTCTCTCTAATGTCGGCGGGGGCATCTTTCCCGAGACAGCGAAAATACTCTGCGGCGCTCGTATT",
        "GGCCTAGGCGGGTAAACCGTGATCTGAGAGTCGTTCAAACTCATAGGGCCGACTGCGAGCCTTCGTAATTGGAGTCTTT",
        "AGGAGGAGATCGTGTGTGCTCCTATTGCGTTCTCGTATACCGGTGCGACCGCTTCTGCCGCCCTTGCTTAGACGCGGCA",
        "ATTTCATGTTCTCCAGAATACGGAATGCGGTGTCCAATGAGGCAGAACTGATCGCTCGCTACTAGCCGAAAATGCGGCG",
        "GAAGAAACAGAGTCTTGGTACCCTTCAAAAGCACCGTCCATGCTTACCGCTCTACCATAGCCTGATTGATACGTCTTTG",
        "CCCCCTTAATCCGGGTCGAAACCGTTCACAACCACATTGGATCATTAATGTTCCAGATCCTCTTCGGCGCGCTACGAAC",
        "CAGA",
    );
    let fasta = dir.path().join("reference.fa");
    let reference = dir.path().join("reference");
    fs::write(&fasta, format!(">chr1\n{sequence}\n")).unwrap();
    prepare(&fasta, &reference);
    let first = [
        &sequence.as_bytes()[..20],
        b"N",
        &sequence.as_bytes()[22..139],
    ]
    .concat();
    let second = reverse_complement(&sequence.as_bytes()[299..448]);
    let paths = [dir.path().join("r1.fq"), dir.path().join("r2.fq")];
    for (mate, (path, read)) in paths.iter().zip([&first, &second]).enumerate() {
        let qualities = vec![b'I'; read.len()];
        fs::write(
            path,
            [
                format!("@same-end/{}\n", mate + 1).as_bytes(),
                read,
                b"\n+\n",
                &qualities,
                b"\n",
            ]
            .concat(),
        )
        .unwrap();
    }
    // Starting at 1 with 20M1D118M or at 3 with 20M1I117M yields 137
    // informative matches and a single gap open. The N contributes no
    // information. Both paths end at 139 and pair with the same R2.
    let output = dir.path().join("output");
    cli::assert_success(&run_read(
        "dna",
        &reference,
        [&paths[0], &paths[1]],
        &output,
        &[],
    ));
    let original = CanonicalReference::open(&reference).unwrap();
    let memory = MemoryBudget::new(16 * 1024 * 1024).unwrap();
    let mut artifact = ArtifactReader::open(
        &output.join("mapping.citlali-fragments"),
        &original,
        &memory,
    )
    .unwrap();
    assert!(
        artifact
            .next_record()
            .unwrap()
            .unwrap()
            .equal_best_distinct_identity
    );

    let mut bam = noodles_bam::io::reader::Builder
        .build_from_path(output.join("alignments.bam"))
        .unwrap();
    bam.read_header().unwrap();
    let mut positions = Vec::new();
    for alignment in bam.records() {
        let alignment = alignment.unwrap();
        assert!(!alignment.flags().is_unmapped());
        assert_eq!(alignment.mapping_quality().unwrap().get(), 0);
        positions.push(usize::from(alignment.alignment_start().unwrap().unwrap()));
    }
    assert_eq!(positions, [1, 300]);
}

#[test]
fn pat_counts_physical_molecules_once_and_replays() {
    use std::io::Read;

    let work = tempfile::tempdir().unwrap();
    let fasta = work.path().join("reference.fa");
    let reference = work.path().join("reference");
    let sequence = std::str::from_utf8(PAIRED_REFERENCE).unwrap();
    fs::write(&fasta, format!(">chr1\n{sequence}\n")).unwrap();
    prepare(&fasta, &reference);

    let converted = sequence.replace('G', "A");
    let reverse = reverse_complement(converted.as_bytes());
    let r1 = work.path().join("r1.fq");
    let r2 = work.path().join("r2.fq");
    for (path, read) in [(&r1, converted.as_bytes()), (&r2, reverse.as_slice())] {
        let seq = std::str::from_utf8(read).unwrap();
        let quality = "I".repeat(read.len());
        fs::write(
            path,
            format!("@a\n{seq}\n+\n{quality}\n@b\n{seq}\n+\n{quality}\n"),
        )
        .unwrap();
    }
    let out = work.path().join("run");
    let result = run_read(
        "meth",
        &reference,
        [&r1, &r2],
        &out,
        &["--direction", "pbat", "--emit", "coverage,pat"],
    );
    cli::assert_success(&result);
    assert_lists_outputs(&result, &out);
    let pat = out.join("methylation.pat.gz");
    let mut lines = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(&pat).unwrap())
        .read_to_string(&mut lines)
        .unwrap();
    assert_eq!(
        lines,
        format!(
            "chr1\t1\t{}\t1\n",
            "T".repeat(sequence.matches("CG").count())
        )
    );
    let report = read_report(&out, "run");
    assert_eq!(
        report["execution_summary"]["pat"]["path"],
        pat.to_str().unwrap()
    );
    assert_eq!(report["execution_summary"]["pat"]["molecules"], 1);
    let replay = work.path().join("export");
    let result = export(
        &reference,
        &out.join("mapping.citlali-fragments"),
        &replay,
        &["--emit", "coverage,pat"],
    );
    cli::assert_success(&result);
    assert_lists_outputs(&result, &replay);
    for file in [
        "methylation.pat.gz",
        "methylation.pat.gz.csi",
        "methylation.cov.gz",
    ] {
        assert_eq!(
            fs::read(out.join(file)).unwrap(),
            fs::read(replay.join(file)).unwrap(),
            "{file}"
        );
    }
    let pat_only = work.path().join("pat-only");
    cli::assert_success(&export(
        &reference,
        &out.join("mapping.citlali-fragments"),
        &pat_only,
        &["-e", "pat", "--no-mbias"],
    ));
    assert_eq!(
        fs::read(pat_only.join("methylation.pat.gz")).unwrap(),
        fs::read(&pat).unwrap()
    );
    let pat_report = read_report(&pat_only, "export");
    assert!(pat_report["execution_summary"]["coverage"].is_null());
    assert!(pat_report["execution_summary"].get("mbias").is_none());
    assert!(!pat_only.join("methylation.cov.gz").exists());
    assert!(!pat_only.join("alignments.bam").exists());
    // On the overlapped mates, exclude the first CpG from both observations.
    // The saved fragment still knows its old extent, but PAT starts at CpG 2.
    let cutoff = sequence.find("CG").unwrap() + 2;
    let left = format!("{cutoff},0");
    let opposite_tail = format!("0,{cutoff}");
    let masked = work.path().join("end-excluded");
    cli::assert_success(&export(
        &reference,
        &out.join("mapping.citlali-fragments"),
        &masked,
        &[
            "--emit",
            "pat",
            "--ignore",
            &left,
            "--ignore-3p",
            &opposite_tail,
        ],
    ));
    let masked_pat = masked.join("methylation.pat.gz");
    let mut masked_lines = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(&masked_pat).unwrap())
        .read_to_string(&mut masked_lines)
        .unwrap();
    let masked_row = format!(
        "chr1\t2\t{}\t1",
        "T".repeat(sequence.matches("CG").count() - 1)
    );
    assert_eq!(masked_lines.trim_end(), masked_row);
    let index = noodles_csi::fs::read(masked.join("methylation.pat.gz.csi")).unwrap();
    let mut indexed =
        noodles_csi::io::IndexedReader::new(fs::File::open(&masked_pat).unwrap(), index);
    let region = "chr1:2-2".parse().unwrap();
    let rows: Vec<_> = indexed
        .query(&region)
        .unwrap()
        .map(|row| row.unwrap().as_ref().to_owned())
        .collect();
    assert_eq!(rows, [masked_row]);
    let plain = work.path().join("plain");
    cli::assert_success(&export(
        &reference,
        &out.join("mapping.citlali-fragments"),
        &plain,
        &[],
    ));
    assert!(read_report(&plain, "export")["execution_summary"]
        .get("pat")
        .is_none());
    assert!(!plain.join("methylation.pat.gz").exists());
}

#[test]
fn cpg_coverage_and_report_count_both_strands_next_to_unknown_reference_bases() {
    use std::io::Read;

    let work = tempfile::tempdir().unwrap();
    let fasta = work.path().join("reference.fa");
    let reference = work.path().join("reference");
    let (left, right) = PAIRED_REFERENCE.split_at(32);
    let reference_bases = [left, b"NCGN", right].concat();
    fs::write(
        &fasta,
        [b">chr1\n".as_slice(), &reference_bases, b"\n"].concat(),
    )
    .unwrap();
    cli::assert_success(&prepare_command(&fasta, &reference, &["--indexes", "meth"]));

    let r1 = work.path().join("r1.fq");
    let r2 = work.path().join("r2.fq");
    let emit = ["--emit", "coverage,cpg-report"];
    for (label, direction, unconverted, converted, offset, strand) in [
        ("forward", "directional", b'C', b'T', 1, '+'),
        ("reverse", "pbat", b'G', b'A', 2, '-'),
    ] {
        let read: Vec<_> = reference_bases
            .iter()
            .map(|&base| match base {
                b'N' => b'A',
                other if other == unconverted => converted,
                other => other,
            })
            .collect();
        write_pair([&r1, &r2], [&read, &reverse_complement(&read)]);
        let out = work.path().join(format!("run-{label}"));
        cli::assert_success(&run_read(
            "meth",
            &reference,
            [&r1, &r2],
            &out,
            &[&["--direction", direction][..], &emit].concat(),
        ));
        let replay = work.path().join(format!("export-{label}"));
        cli::assert_success(&export(
            &reference,
            &out.join("mapping.citlali-fragments"),
            &replay,
            &emit,
        ));

        let position = left.len() + offset + 1;
        for (file, row) in [
            (
                "methylation.cov.gz",
                format!("chr1\t{position}\t{position}\t0.000000\t0\t1"),
            ),
            (
                "methylation.CpG_report.txt.gz",
                format!("chr1\t{position}\t{strand}\t0\t1\tCG\tCGN"),
            ),
        ] {
            assert_same_file(file, &out, &replay);
            let mut contents = String::new();
            flate2::read::MultiGzDecoder::new(fs::File::open(out.join(file)).unwrap())
                .read_to_string(&mut contents)
                .unwrap();
            assert!(contents.lines().any(|line| line == row), "missing {row}");
        }
    }
}

#[test]
fn cx_report_matches_stranded_callable_totals_and_saved_export() {
    use std::collections::BTreeMap;
    use std::io::Read;

    let work = tempfile::tempdir().unwrap();
    let fasta = work.path().join("reference.fa");
    let reference = work.path().join("reference");
    let sequence = std::str::from_utf8(PAIRED_REFERENCE).unwrap();
    fs::write(&fasta, format!(">chr1\n{sequence}\n")).unwrap();
    prepare(&fasta, &reference);

    let converted = sequence.replace('G', "A");
    let reverse = reverse_complement(converted.as_bytes());
    let r1 = work.path().join("r1.fq");
    let r2 = work.path().join("r2.fq");
    write_pair([&r1, &r2], [converted.as_bytes(), &reverse]);
    let out = work.path().join("run");
    cli::assert_success(&run_read(
        "meth",
        &reference,
        [&r1, &r2],
        &out,
        &["--direction", "pbat", "--emit", "coverage,cx-report"],
    ));
    let site_table = out.join("methylation.CX_report.txt.gz");
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(&site_table).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    let report = read_report(&out, "run");
    let execution = &report["execution_summary"];
    assert_eq!(execution["cx_report"]["path"], site_table.to_str().unwrap());
    let mut totals = BTreeMap::<String, [u64; 3]>::new();
    for line in text.lines() {
        let x: Vec<_> = line.split('\t').collect();
        assert_eq!(x.len(), 7);
        let pos = x[1].parse::<usize>().unwrap();
        let bases = sequence.as_bytes();
        let context = if x[2] == "+" {
            assert_eq!(bases[pos - 1], b'C');
            if bases[pos] == b'G' {
                "CG"
            } else if bases[pos + 1] == b'G' {
                "CHG"
            } else {
                "CHH"
            }
        } else {
            assert_eq!(x[2], "-");
            assert_eq!(bases[pos - 1], b'G');
            if bases[pos - 2] == b'C' {
                "CG"
            } else if bases[pos - 3] == b'C' {
                "CHG"
            } else {
                "CHH"
            }
        };
        assert_eq!(x[5], context);
        let trinucleotide = if x[2] == "+" {
            sequence[pos - 1..pos + 2].to_owned()
        } else {
            String::from_utf8(reverse_complement(&bases[pos - 3..pos])).unwrap()
        };
        assert_eq!(x[6], trinucleotide);
        let nums: Vec<_> = x[3..5].iter().map(|x| x.parse::<u64>().unwrap()).collect();
        assert!(nums[0] + nums[1] > 0);
        let total = totals.entry(x[5].to_ascii_lowercase()).or_default();
        total[0] += nums[0];
        total[1] += nums[1];
        total[2] += 1;
    }
    for ctx in ["cg", "chg", "chh"] {
        let stats = &execution["methylation_details"]["context_calls"][ctx];
        let found = totals.get(ctx).copied().unwrap_or_default();
        assert_eq!(
            found,
            ["methylated", "unmethylated", "callable_sites"].map(|k| stats[k].as_u64().unwrap())
        );
    }
    assert!(totals.keys().any(|ctx| ctx != "cg"));
    let replay = work.path().join("export");
    let artifact = out.join("mapping.citlali-fragments");
    cli::assert_success(&export(
        &reference,
        &artifact,
        &replay,
        &["--emit", "cx-report"],
    ));
    assert_eq!(
        fs::read(&site_table).unwrap(),
        fs::read(replay.join("methylation.CX_report.txt.gz")).unwrap()
    );
    assert!(!replay.join("methylation.cov.gz").exists());
    let merged = work.path().join("merged");
    cli::assert_success(&export(
        &reference,
        &artifact,
        &merged,
        &["--emit", "merged-coverage"],
    ));
    let mut sums = BTreeMap::<usize, [u64; 2]>::new();
    for x in text
        .lines()
        .map(|line| line.split('\t').collect::<Vec<_>>())
    {
        if x[5] == "CG" {
            let start = x[1].parse::<usize>().unwrap() - usize::from(x[2] == "-");
            let sum = sums.entry(start).or_default();
            sum[0] += x[3].parse::<u64>().unwrap();
            sum[1] += x[4].parse::<u64>().unwrap();
        }
    }
    let expected: String = sums
        .iter()
        .map(|(start, [m, u])| {
            let percent = 100.0 * *m as f64 / (m + u) as f64;
            format!("chr1\t{start}\t{}\t{percent:.6}\t{m}\t{u}\n", start + 1)
        })
        .collect();
    let mut found = String::new();
    let merged_table = merged.join("methylation.merged_CpG.cov.gz");
    flate2::read::MultiGzDecoder::new(fs::File::open(merged_table).unwrap())
        .read_to_string(&mut found)
        .unwrap();
    assert!(!expected.is_empty());
    assert_eq!(found, expected);
    assert!(!merged.join("methylation.cov.gz").exists());
    let genome_wide = work.path().join("genome-wide");
    cli::assert_success(&export(
        &reference,
        &artifact,
        &genome_wide,
        &["--emit", "cpg-report"],
    ));
    let called: BTreeMap<_, _> = text
        .lines()
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .filter(|x| x[5] == "CG")
        .map(|x| {
            (
                x[1].parse::<usize>().unwrap(),
                format!("{}\t{}", x[3], x[4]),
            )
        })
        .collect();
    let mut expected = String::new();
    let mut rows = 0;
    for start in 0..sequence.len() - 1 {
        // Bismark omits a cytosine without a complete trinucleotide.
        if &sequence[start..start + 2] != "CG" || start + 2 == sequence.len() {
            continue;
        }
        let third = &sequence[start + 2..start + 3];
        let counts = |position| called.get(&position).map_or("0\t0", String::as_str);
        expected += &format!(
            "chr1\t{}\t+\t{}\tCG\tCG{third}\n",
            start + 1,
            counts(start + 1)
        );
        rows += 1;
        if start > 0 {
            let third = reverse_complement(&sequence.as_bytes()[start - 1..start]);
            let third = std::str::from_utf8(&third).unwrap();
            expected += &format!(
                "chr1\t{}\t-\t{}\tCG\tCG{third}\n",
                start + 2,
                counts(start + 2)
            );
            rows += 1;
        }
    }
    assert!(!called.is_empty() && called.len() < rows);
    let cpg_report = genome_wide.join("methylation.CpG_report.txt.gz");
    let mut found = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(&cpg_report).unwrap())
        .read_to_string(&mut found)
        .unwrap();
    assert_eq!(found, expected);
    let genome_report = read_report(&genome_wide, "export");
    let summary = &genome_report["execution_summary"]["cpg_report"];
    assert_eq!(summary["path"], cpg_report.to_str().unwrap());
    assert_eq!(summary["sites"], rows);
    let replay_report = read_report(&replay, "export");
    assert!(replay_report["execution_summary"]["coverage"].is_null());
    assert!(replay_report["execution_summary"]["coverage_sha256"].is_null());
    assert_eq!(execution["methylation_sites"], called.len());
    for report_only in [replay_report, genome_report, read_report(&merged, "export")] {
        let summary = &report_only["execution_summary"];
        assert_eq!(summary["methylation_sites"], 0);
        assert_eq!(
            summary["methylation_details"]["context_calls"],
            execution["methylation_details"]["context_calls"]
        );
    }
    let cx_only_run = work.path().join("run-cx-only");
    cli::assert_success(&run_read(
        "meth",
        &reference,
        [&r1, &r2],
        &cx_only_run,
        &["--direction", "pbat", "--emit", "cx-report"],
    ));
    let report = read_report(&cx_only_run, "run");
    assert_eq!(report["execution_summary"]["methylation_sites"], 0);
    assert_same_file("methylation.CX_report.txt.gz", &out, &cx_only_run);
    assert!(!cx_only_run.join("methylation.cov.gz").exists());

    let plain = work.path().join("plain");
    cli::assert_success(&export(&reference, &artifact, &plain, &[]));
    assert!(!plain.join("methylation.CX_report.txt.gz").exists());
    assert_eq!(
        fs::read(out.join("methylation.cov.gz")).unwrap(),
        fs::read(plain.join("methylation.cov.gz")).unwrap()
    );
}

#[cfg(unix)]
#[test]
fn published_files_and_directories_follow_the_umask() {
    use std::os::unix::fs::PermissionsExt;

    fn mode(path: &Path) -> u32 {
        fs::metadata(path).unwrap().permissions().mode() & 0o777
    }
    fn check(path: &Path, expected: [u32; 2]) {
        assert_eq!(
            mode(path),
            expected[usize::from(path.is_dir())],
            "{}",
            path.display()
        );
        if path.is_dir() {
            for entry in fs::read_dir(path).unwrap() {
                check(&entry.unwrap().path(), expected);
            }
        }
    }

    let work = tempfile::tempdir().unwrap();
    let reference = sample_reference(work.path());
    let reads = [work.path().join("R1.fq"), work.path().join("R2.fq")];
    let reads = reads.each_ref().map(|p| p.as_path());
    write_pair(
        reads,
        [PAIRED_REFERENCE, &reverse_complement(PAIRED_REFERENCE)],
    );
    let directory = work.path().join("plain");
    fs::create_dir(&directory).unwrap();
    let expected = [mode(reads[0]), mode(&directory)];

    let [dna, meth, exported, calibrated] =
        ["dna", "meth", "export", "calibrate"].map(|name| work.path().join(name));
    let emit = [
        "--emit",
        "bam,coverage,pat,cx-report,cpg-report,merged-coverage",
    ];
    cli::assert_success(&run_read("dna", &reference, reads, &dna, &[]));
    let options = [&["--direction", "directional"], &emit[..]].concat();
    cli::assert_success(&run_read("meth", &reference, reads, &meth, &options));
    let artifact = meth.join("mapping.citlali-fragments");
    cli::assert_success(&export(&reference, &artifact, &exported, &emit));
    let calibration = Command::new(binary())
        .args(["calibrate", "meth", "--direction", "directional", "-r"])
        .arg(&reference)
        .arg("--r1")
        .arg(reads[0])
        .arg("--r2")
        .arg(reads[1])
        .arg("-o")
        .arg(&calibrated)
        .args(["--threads", "1", "--mem", "512MiB", "--pairs", "1"])
        .output()
        .unwrap();
    cli::assert_success(&calibration);
    for output in [reference, dna, meth, exported, calibrated] {
        check(&output, expected);
    }
}

#[test]
fn export_and_run_accept_threads_and_produce_identical_outputs_across_thread_counts() {
    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference(dir.path());
    let top: Vec<_> = PAIRED_REFERENCE
        .iter()
        .map(|&base| if base == b'C' { b'T' } else { base })
        .collect();
    let r1 = dir.path().join("r1.fq");
    let r2 = dir.path().join("r2.fq");
    write_pair([&r1, &r2], [&top[..40], &reverse_complement(&top[20..60])]);

    let emit = [
        "--emit",
        "bam,coverage,merged-coverage,cpg-report,cx-report,pat",
    ];
    let [run_t1, run_t2, run_t4] = ["1", "2", "4"].map(|t| {
        let out = dir.path().join(format!("run-t{t}"));
        cli::assert_success(&run_read(
            "meth",
            &reference,
            [&r1, &r2],
            &out,
            &[&["--direction", "directional", "--threads", t], &emit[..]].concat(),
        ));
        out
    });

    let artifact = run_t1.join("mapping.citlali-fragments");
    failure(
        export(
            &reference,
            &artifact,
            &dir.path().join("bad-t0"),
            &["-t", "0"],
        ),
        1,
        "threads",
    );

    let export_dirs: Vec<_> = [1, 2, 4, 8]
        .into_iter()
        .map(|t| {
            let out = dir.path().join(format!("export-t{t}"));
            let t_str = t.to_string();
            let args = [&["-t", t_str.as_str()], &emit[..]].concat();
            cli::assert_success(&export(&reference, &artifact, &out, &args));
            out
        })
        .collect();

    let byte_exact_files = [
        "methylation.pat.gz",
        "methylation.pat.gz.csi",
        "methylation.cov.gz",
        "methylation.merged_CpG.cov.gz",
        "methylation.CpG_report.txt.gz",
        "methylation.CX_report.txt.gz",
    ];
    for other in [&run_t2, &run_t4] {
        assert_same_file("mapping.citlali-fragments", other, &run_t1);
    }
    for other in [&run_t2, &run_t4].into_iter().chain(export_dirs.iter()) {
        assert_same_file("alignments.bam", other, &run_t1);
        assert_same_file("alignments.bam.bai", other, &run_t1);
        for name in byte_exact_files {
            assert_eq!(
                fs::read(other.join(name)).unwrap(),
                fs::read(run_t1.join(name)).unwrap(),
                "{name} differed for {}",
                other.display()
            );
        }
    }
}

#[test]
fn output_defaults_resolve_per_assay_and_explicit_outputs_replace_them() {
    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference(dir.path());
    let reads = [dir.path().join("R1.fq"), dir.path().join("R2.fq")];
    let reads = reads.each_ref().map(|path| path.as_path());
    write_pair(
        reads,
        [PAIRED_REFERENCE, &reverse_complement(PAIRED_REFERENCE)],
    );

    let dna = dir.path().join("dna");
    cli::assert_success(&run_read("dna", &reference, reads, &dna, &[]));
    assert!(dna.join("alignments.bam").is_file());
    assert!(!dna.join("methylation.cov.gz").exists());

    let bad = dir.path().join("invalid");
    failure(
        run_read("dna", &reference, reads, &bad, &["--emit", "bam,coverage"]),
        2,
        "invalid value",
    );
    assert!(!bad.exists());

    let meth = dir.path().join("meth");
    cli::assert_success(&run_read(
        "meth",
        &reference,
        reads,
        &meth,
        &["--direction", "directional"],
    ));
    assert!(meth.join("alignments.bam").is_file());
    assert!(meth.join("methylation.cov.gz").is_file());

    let replay = dir.path().join("replay");
    let result = export(
        &reference,
        &meth.join("mapping.citlali-fragments"),
        &replay,
        &["--emit", "cx-report"],
    );
    cli::assert_success(&result);
    assert_lists_outputs(&result, &replay);
    assert!(replay.join("methylation.CX_report.txt.gz").is_file());
    assert!(!replay.join("methylation.cov.gz").exists());
    assert!(!replay.join("alignments.bam").exists());
}

#[test]
fn bam_nm_and_md_report_ambiguous_bases_as_differences() {
    use noodles_sam::alignment::record::data::field::Tag;
    use noodles_sam::alignment::record_buf::data::field::Value;

    let mut bases = *b"GCGACTTTTCTCAAATTAAGTTGCTAGCGGAAGTCCTTAATGGCAATCGTGGCAAGTGATCGAATACATGTTGCCAGTATAGGGTTATACATATCGTTGTCGGCAACGTAAGGAATAAGTC";
    let mut read = bases;
    // C/T conversion, two equal ambiguous symbols, a compatible ambiguous
    // read base, and an N on only one side in each direction.
    for (i, reference, observed) in [
        (30, b'C', b'T'),
        (50, b'N', b'N'),
        (60, b'R', b'R'),
        (70, b'A', b'R'),
        (80, b'N', b'A'),
        (90, b'C', b'N'),
    ] {
        bases[i] = reference;
        read[i] = observed;
    }
    bases.make_ascii_lowercase();
    read.make_ascii_lowercase();
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let fasta = root.join("genome.fa");
    let reads = root.join("reads.fq");
    let reference = root.join("ref");
    fs::write(
        &fasta,
        format!(">chr1\n{}\n", std::str::from_utf8(&bases).unwrap()),
    )
    .unwrap();
    fs::write(
        &reads,
        format!(
            "@read\n{}\n+\n{}\n",
            std::str::from_utf8(&read).unwrap(),
            "I".repeat(read.len())
        ),
    )
    .unwrap();
    prepare(&fasta, &reference);

    for mode in ["dna", "meth"] {
        let mapped = root.join(mode);
        let replayed = root.join(format!("{mode}-export"));
        let mut command = Command::new(binary());
        command
            .args(["run", mode, "-t", "1", "-m", "512MiB"])
            .arg("-r")
            .arg(&reference)
            .arg("-1")
            .arg(&reads)
            .arg("-o")
            .arg(&mapped);
        if mode == "meth" {
            command.args(["-d", "directional"]);
        }
        cli::assert_success(&command.output().unwrap());
        cli::assert_success(&export(
            &reference,
            &mapped.join("mapping.citlali-fragments"),
            &replayed,
            &[],
        ));
        assert_same_file("alignments.bam", &mapped, &replayed);
        if mode == "meth" {
            assert_same_file("methylation.cov.gz", &mapped, &replayed);
        }

        let mut bam = noodles_bam::io::reader::Builder
            .build_from_path(mapped.join("alignments.bam"))
            .unwrap();
        let header = bam.read_header().unwrap();
        let mut records = bam.record_bufs(&header);
        let record = records.next().unwrap().unwrap();
        assert!(records.next().is_none());
        assert!(!record.flags().is_unmapped() && !record.flags().is_reverse_complemented());
        assert_eq!(record.alignment_start().unwrap().get(), 1);
        assert_eq!(
            record
                .data()
                .get(&Tag::EDIT_DISTANCE)
                .and_then(Value::as_int),
            Some(6),
            "{mode}",
        );
        assert_eq!(
            record.data().get(&Tag::MISMATCHED_POSITIONS),
            Some(&Value::from("30C19N9R9A9N9C30")),
            "{mode}",
        );
    }
}

#[test]
fn iupac_read_bases_supply_partial_placement_evidence() {
    // The reference copies differ only at the uncertain read base. R supports
    // A, B supports C, and N does not distinguish the copies.
    const SITE: usize = 50;
    let a = b"GGCGATCTTCTAGTATCAGCCTTGTGCTTCGTCCAAGGGACGGGGACCTTATGCTGTGGTATGGTACGCTTCTGCGGCAAAATATTTGCGTTCGAGCACG";
    let mut c = *a;
    c[SITE] = b'C';
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let fasta = root.join("genome.fa");
    fs::write(
        &fasta,
        format!(
            ">adenine\n{}\n>cytosine\n{}\n",
            std::str::from_utf8(a).unwrap(),
            std::str::from_utf8(&c).unwrap()
        ),
    )
    .unwrap();
    let reference = root.join("ref");
    prepare(&fasta, &reference);

    let cases = [
        ("purine", b'R', false, b'R', Some(0)),
        ("reverse_purine", b'y', true, b'R', Some(0)),
        ("not_adenine", b'B', false, b'B', Some(1)),
        ("unknown", b'N', false, b'N', None),
    ];
    let mut fastq = String::new();
    for (name, base, reverse, _, _) in cases {
        let mut read = if reverse {
            reverse_complement(a)
        } else {
            a.to_vec()
        };
        let position = if reverse { a.len() - 1 - SITE } else { SITE };
        read[position] = base;
        use std::fmt::Write as _;
        writeln!(
            fastq,
            "@{name}\n{}\n+\n{}",
            std::str::from_utf8(&read).unwrap(),
            "I".repeat(read.len())
        )
        .unwrap();
    }
    let reads = root.join("reads.fq");
    fs::write(&reads, fastq).unwrap();
    let output = root.join("run");
    cli::assert_success(&run(&[
        "run",
        "dna",
        "-r",
        reference.to_str().unwrap(),
        "-1",
        reads.to_str().unwrap(),
        "-o",
        output.to_str().unwrap(),
        "-t",
        "1",
        "-m",
        "512MiB",
        "--no-dedup",
    ]));
    let mut bam = noodles_bam::io::reader::Builder
        .build_from_path(output.join("alignments.bam"))
        .unwrap();
    bam.read_header().unwrap();
    let mut seen = 0;
    for record in bam.records().map(Result::unwrap) {
        let name = record.name().unwrap().to_string();
        let &(_, _, reverse, reported_base, contig) =
            cases.iter().find(|case| case.0 == name).unwrap();
        assert!(!record.flags().is_unmapped(), "{name}");
        assert_eq!(record.flags().is_reverse_complemented(), reverse, "{name}");
        assert_eq!(
            record.sequence().iter().nth(SITE),
            Some(reported_base),
            "{name}"
        );
        let mapq = record.mapping_quality().unwrap().get();
        if let Some(contig) = contig {
            assert_eq!(
                record.reference_sequence_id().unwrap().unwrap(),
                contig,
                "{name}"
            );
            assert!(mapq > 0, "{name}");
        } else {
            assert_eq!(mapq, 0, "{name}");
        }
        seen += 1;
    }
    assert_eq!(seen, cases.len());
}
