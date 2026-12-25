//! Exercise archive recovery through a real run; keep stdin open so each
//! filesystem fault is in place before the mapper can finish.
#[path = "support/bam.rs"]
mod bam;
#[path = "support/cli.rs"]
mod cli;

use std::{
    fs,
    io::Write,
    path::{Path, PathBuf},
    process::{Command, Output, Stdio},
    thread,
    time::{Duration, Instant},
};

const SEQ: &str =
    "ATAAGATCGGATCCGTGTCAATGCCGAGACGTTATGATCTGCTACTCGGTAAGTCCGTTGACTACTCATGAGCGTCCAACTGATGA";

fn checked(result: Output) {
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
}

fn run(root: &Path, out: &str, save: bool, fastq: &str, inject: impl FnOnce(&Path)) -> Output {
    let mut cmd = Command::new(cli::binary());
    cmd.current_dir(root).args([
        "run",
        "meth",
        "-d",
        "directional",
        "-1",
        "-",
        "-r",
        "ref",
        "-t",
        "1",
        "--emit",
        "bam,coverage,pat",
        "--no-mbias",
        "--platform",
        "ILLUMINA",
        "-o",
        out,
    ]);
    if !save {
        cmd.arg("--no-fragments");
    }
    let mut child = cmd
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let deadline = Instant::now() + Duration::from_secs(30);
    let stage = loop {
        let found = fs::read_dir(root)
            .unwrap()
            .map(|entry| entry.unwrap().path())
            .find(|p| {
                p.file_name()
                    .unwrap()
                    .to_string_lossy()
                    .starts_with(".citlali-run-")
                    && (!save || p.join("mapping.citlali-fragments").exists())
            });
        if let Some(stage) = found {
            break stage;
        }
        if child.try_wait().unwrap().is_some() {
            panic!(
                "run exited before staging: {}",
                String::from_utf8_lossy(&child.wait_with_output().unwrap().stderr)
            );
        }
        if Instant::now() > deadline {
            child.kill().unwrap();
            child.wait().unwrap();
            panic!("timed out waiting for staging");
        }
        thread::sleep(Duration::from_millis(5));
    };
    inject(&stage);
    child
        .stdin
        .take()
        .unwrap()
        .write_all(fastq.as_bytes())
        .unwrap();
    child.wait_with_output().unwrap()
}

#[test]
fn replay_sealed_archive_after_late_errors_only() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    fs::write(root.join("ref.fa"), format!(">chr1\n{SEQ}\n")).unwrap();
    checked(
        cli::prepare_command(Path::new("ref.fa"), Path::new("ref"))
            .current_dir(root)
            .args(["-i", "meth"])
            .output()
            .unwrap(),
    );
    let fastq = format!("@read\n{SEQ}\n+\n{}\n", "I".repeat(SEQ.len()));
    checked(run(root, "control", true, &fastq, |_| {}));

    // A name collision during final publication is distinct from a failure
    // while generating a staged report or BAM. None may publish partial files.
    let existing = root.join("late.recovered.citlali-fragments");
    fs::write(&existing, b"previous recovery").unwrap();
    #[cfg(unix)]
    let (link, missing) = {
        let link = root.join("late.recovered-1.citlali-fragments");
        let missing = root.join("missing");
        std::os::unix::fs::symlink(&missing, &link).unwrap();
        (link, missing)
    };
    let expected_number = if cfg!(unix) { 2 } else { 1 };
    for (file, out) in [
        (Some("alignments.bam"), "bam"),
        (Some("alignments.bam.bai"), "bam-index"),
        (Some("citlali.json"), "report"),
        (None, "late"),
    ] {
        let result = run(root, out, true, &fastq, |stage| {
            fs::write(
                file.map_or_else(|| root.join(out), |name| stage.join(name)),
                b"keep",
            )
            .unwrap();
        });
        assert_eq!(result.status.code(), Some(1));
        let stderr = String::from_utf8(result.stderr).unwrap();
        let recovered = stderr
            .lines()
            .find_map(|line| line.strip_prefix("Recovered completed fragment archive: "))
            .unwrap_or_else(|| panic!("{stderr}"));
        assert!(stderr.contains("citlali export -r REFERENCE -o NEW_OUTPUT -- ARCHIVE"));
        assert!(
            stderr.contains(
                "To match the original outputs, repeat any options supported by export, such as --emit, --no-mbias or --platform."
            )
        );
        if file.is_some() {
            assert!(!root.join(out).exists());
        } else {
            assert_eq!(fs::read(root.join(out)).unwrap(), b"keep");
        }
        if out == "late" {
            assert_eq!(
                Path::new(recovered).file_name().unwrap(),
                Path::new(&format!(
                    "late.recovered-{expected_number}.citlali-fragments"
                ))
                .as_os_str()
            );
        }
        assert_eq!(fs::read(&existing).unwrap(), b"previous recovery");
        #[cfg(unix)]
        {
            assert_eq!(fs::read_link(&link).unwrap(), missing);
            assert!(!missing.exists());
        }
        assert_eq!(
            fs::read(root.join(recovered)).unwrap(),
            fs::read(root.join("control/mapping.citlali-fragments")).unwrap()
        );
        let replay = format!("replay-{out}");
        checked(
            Command::new(cli::binary())
                .current_dir(root)
                .args([
                    "export",
                    "-r",
                    "ref",
                    "--emit",
                    "bam,coverage,pat",
                    "--no-mbias",
                    "--platform",
                    "ILLUMINA",
                    "-t",
                    "1",
                    "-o",
                    &replay,
                    "--",
                    recovered,
                ])
                .output()
                .unwrap(),
        );
        // The run and export commands intentionally have different @PG CL
        // headers (and therefore different BAM virtual offsets in the BAI).
        assert_eq!(
            bam::content(&root.join("control/alignments.bam")),
            bam::content(&root.join(&replay).join("alignments.bam"))
        );
        for name in [
            "methylation.cov.gz",
            "methylation.pat.gz",
            "methylation.pat.gz.csi",
        ] {
            assert_eq!(
                fs::read(root.join("control").join(name)).unwrap(),
                fs::read(root.join(&replay).join(name)).unwrap(),
                "{name}"
            );
        }
        let mapping = |dir: PathBuf| {
            let json: serde_json::Value =
                serde_json::from_slice(&fs::read(dir.join("citlali.json")).unwrap()).unwrap();
            assert_eq!(json["mapping_summary"]["mapped"], 1);
            assert!(json["execution_summary"]["mbias"].is_null());
            json["mapping_summary"].clone()
        };
        assert_eq!(mapping(root.join("control")), mapping(root.join(replay)));
    }

    for (out, save, input) in [
        ("early", true, "@bad\nACG\n+\nI\n"),
        ("disabled", false, fastq.as_str()),
    ] {
        let result = run(root, out, save, input, |stage| {
            fs::write(stage.join("citlali.json"), b"occupied").unwrap();
        });
        assert_eq!(result.status.code(), Some(1));
        assert!(!String::from_utf8(result.stderr)
            .unwrap()
            .contains("citlali export"));
        assert!(!root.join(out).exists());
        assert!(!root
            .join(format!("{out}.recovered.citlali-fragments"))
            .exists());
    }
}
