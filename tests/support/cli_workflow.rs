//! Shared workflow fixtures for the CLI contract, mapping, and output suites.
use super::bam;
use super::cli::{self, binary, prepare_output};
use std::fs;
use std::path::Path;
use std::process::{Command, Output};
use std::sync::OnceLock;

pub const PAIRED_REFERENCE: &[u8] =
    b"GGAATTTTGTAGTTCACTAGCGGATCCTGTCGCAGTACGTTGCTACGATGCCATCACATGCTGGAAGCGA";

/// Each BAM header records its own command, which also moves the index offsets.
pub fn assert_same_file(name: &str, actual: &Path, expected: &Path) {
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

pub fn run_read(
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

pub fn export(reference: &Path, artifact: &Path, output: &Path, options: &[&str]) -> Output {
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
pub fn assert_lists_outputs(result: &Output, directory: &Path) {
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

/// Read-only. Tests that change the reference must call `sample_reference_with` instead.
pub fn sample_reference() -> std::path::PathBuf {
    static ROOT: OnceLock<tempfile::TempDir> = OnceLock::new();
    let root = ROOT.get_or_init(|| {
        let root = tempfile::tempdir_in(env!("CARGO_TARGET_TMPDIR")).unwrap();
        sample_reference_with(root.path(), &[]);
        root
    });
    root.path().join("reference")
}

pub fn sample_reference_with(root: &Path, options: &[&str]) -> std::path::PathBuf {
    let fasta = root.join("reference.fa");
    fs::write(
        &fasta,
        [b">chr1\n".as_slice(), PAIRED_REFERENCE, b"\n"].concat(),
    )
    .unwrap();
    let reference = root.join("reference");
    cli::assert_success(&prepare_output(&fasta, &reference, options));
    reference
}

pub fn write_pair(paths: [&Path; 2], reads: [&[u8]; 2]) -> [Vec<u8>; 2] {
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

pub fn read_report(output: &Path, invocation: &str) -> serde_json::Value {
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(output.join("citlali.json")).unwrap()).unwrap();
    assert_eq!(report["execution_summary"]["invocation"], invocation);
    let html = fs::read_to_string(output.join("citlali.html")).unwrap();
    assert!(html.contains(&format!("<td><code>citlali {invocation}")));
    report
}
