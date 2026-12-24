use super::{bam, binary, cli, failure, prepare, reverse_complement};
use flate2::{write::GzEncoder, Compression};
use std::fs;
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Output, Stdio};
use std::thread;
use std::time::{Duration, Instant};

const REFERENCE: &[u8] = b"ATGGCTAACCCTAGAGTTGCTAGGATGTACATGCTACGGCCTTATGCCAGGCGATCACAGTTAACGTTCAGACTGTGAGCGGAGTTTGACGTCGGTTATGCGCCTGGGGTACTAACTCCGTCTGCAACTTATCGACGTGTGCTGATTCTGAGTCTGGACTATGCACTA";

fn fastq(name: &str, seq: &[u8]) -> Vec<u8> {
    let mut record = format!("@{name}\n").into_bytes();
    record.extend_from_slice(seq);
    record.extend_from_slice(b"\n+\n");
    record.extend(std::iter::repeat_n(b'I', seq.len()));
    record.push(b'\n');
    record
}

fn gzip(bytes: &[u8]) -> Vec<u8> {
    let mut encoder = GzEncoder::new(Vec::new(), Compression::fast());
    encoder.write_all(bytes).unwrap();
    encoder.finish().unwrap()
}

fn fixture(path: &Path) -> (PathBuf, [Vec<u8>; 2], [Vec<u8>; 2]) {
    let fasta = path.join("reference.fa");
    fs::write(&fasta, [b">chr1\n".as_slice(), REFERENCE, b"\n"].concat()).unwrap();
    let reference = path.join("ref");
    prepare(&fasta, &reference);
    (
        reference,
        [
            fastq("first/1", &REFERENCE[..60]),
            fastq("second/1", &REFERENCE[10..70]),
        ],
        [
            fastq("first/2", &reverse_complement(&REFERENCE[90..150])),
            fastq("second/2", &reverse_complement(&REFERENCE[100..160])),
        ],
    )
}

fn mapping(mode: &str, reference: &Path, r1: &Path, r2: Option<&Path>, out: &Path) -> Command {
    let mut command = Command::new(binary());
    command
        .args(["run", mode, "-r"])
        .arg(reference)
        .arg("-1")
        .arg(r1)
        .arg("-o")
        .arg(out)
        .args(["-m", "512MiB", "-t", "2"]);
    if mode == "meth" {
        command.args(["-d", "directional"]);
    }
    if let Some(r2) = r2 {
        command.arg("-2").arg(r2);
    }
    command
}

fn wait(child: &mut Child) -> bool {
    let deadline = Instant::now() + Duration::from_secs(15);
    loop {
        if child.try_wait().unwrap().is_some() {
            return true;
        }
        if Instant::now() >= deadline {
            let _ = child.kill();
            return false;
        }
        thread::sleep(Duration::from_millis(10));
    }
}

fn pipe(command: &mut Command, data: Option<Vec<u8>>, split: bool) -> Output {
    let mut child = command
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let writer = data.map(|bytes| {
        let mut stdin = child.stdin.take().unwrap();
        thread::spawn(move || -> io::Result<()> {
            if split {
                stdin.write_all(&bytes[..1])?;
                thread::sleep(Duration::from_millis(100));
                stdin.write_all(&bytes[1..])
            } else {
                stdin.write_all(&bytes)
            }
        })
    });
    // Without a writer, leave stdin open to verify rejection before any reads.
    let exited = wait(&mut child);
    let output = child.wait_with_output().unwrap();
    if let Some(writer) = writer {
        let result = writer.join().unwrap();
        if output.status.success() {
            result.unwrap();
        }
    }
    assert!(exited, "CLI did not exit before the timeout");
    output
}

fn assert_same_outputs(file: &Path, streamed: &Path) {
    assert_eq!(
        bam::content(&file.join("alignments.bam")),
        bam::content(&streamed.join("alignments.bam")),
    );
    for name in ["methylation.cov.gz", "mapping.citlali-fragments"] {
        if file.join(name).exists() {
            assert_eq!(
                fs::read(file.join(name)).unwrap(),
                fs::read(streamed.join(name)).unwrap()
            );
        }
    }
}

#[test]
fn fastq_streams_match_regular_files() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let (reference, r1, r2) = fixture(dir);
    let r1_path = dir.join("r1.fastq");
    let r2_path = dir.join("r2.fastq.gz");
    fs::write(&r1_path, r1.concat()).unwrap();
    // Test one gzip member per record; neither the sniff nor the parser may
    // discard the split signature or stop at the first gzip member.
    let compressed = [gzip(&r2[0]), gzip(&r2[1])].concat();
    fs::write(&r2_path, &compressed).unwrap();
    for (mode, disk_r2, stream_r1, stream_r2, data, split) in [
        ("dna", None, Path::new("-"), None, r1.concat(), false),
        (
            "meth",
            Some(r2_path.as_path()),
            r1_path.as_path(),
            Some(Path::new("-")),
            compressed,
            true,
        ),
    ] {
        let file = dir.join(format!("{mode}-file"));
        cli::assert_success(
            &mapping(mode, &reference, &r1_path, disk_r2, &file)
                .output()
                .unwrap(),
        );
        let streamed = dir.join(format!("{mode}-pipe"));
        cli::assert_success(&pipe(
            &mut mapping(mode, &reference, stream_r1, stream_r2, &streamed),
            Some(data),
            split,
        ));
        assert_same_outputs(&file, &streamed);
    }
}

#[test]
fn fastq_streams_reject_invalid_inputs_without_publishing() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let (reference, r1, r2) = fixture(dir);
    let r2_path = dir.join("r2.fastq");
    fs::write(&r2_path, r2.concat()).unwrap();

    let truncated = gzip(&r1.concat());
    let cases = [
        (
            Some([r1[0].as_slice(), b"@bad/1\nA\n+\n!bad\n"].concat()),
            None,
            "the sequence has",
        ),
        (
            Some(truncated[..truncated.len() - 2].to_vec()),
            None,
            "truncated gzip stream",
        ),
        (
            Some([r1[0].as_slice(), b"@truncated/1\nA\n"].concat()),
            None,
            "truncated four-line FASTQ record",
        ),
        (
            Some(r1[0].clone()),
            Some(r2_path.as_path()),
            "- ends before",
        ),
        (
            Some([r1[0].as_slice(), b"@different/1\nA\n+\nI\n"].concat()),
            Some(r2_path.as_path()),
            "R1 and R2 read names differ at pair 2: different (-) and second",
        ),
        (
            None,
            Some(Path::new("-")),
            "cannot both read from standard input",
        ),
    ];
    for (index, (data, r2, message)) in cases.into_iter().enumerate() {
        let out = dir.join(format!("invalid-{index}"));
        failure(
            pipe(
                &mut mapping("dna", &reference, Path::new("-"), r2, &out),
                data,
                false,
            ),
            1,
            message,
        );
        assert!(!out.exists());
    }
}

#[test]
fn invalid_structural_lines_do_not_wait_for_the_next_line() {
    let temp = tempfile::tempdir().unwrap();
    let (reference, _, _) = fixture(temp.path());
    let out = temp.path().join("invalid-stream");
    for (data, reason) in [
        (b"not-a-header\n".as_slice(), "header must start"),
        (b"@read\nACGT\nnot-a-separator\n", "third FASTQ line"),
    ] {
        let mut child = mapping("dna", &reference, Path::new("-"), None, &out)
            .stdin(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        child.stdin.as_mut().unwrap().write_all(data).unwrap();
        // Keep the writer open. Reading another line would wait for its producer.
        let exited = wait(&mut child);
        let result = child.wait_with_output().unwrap();
        assert!(exited, "waited for input after {reason}");
        failure(result, 1, &format!("-, record 1: {reason}"));
        assert!(!out.exists());
    }
}

#[test]
fn interleaved_file_and_stdin_match_separate_fastqs() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let (reference, r1, r2) = fixture(dir);
    let first = dir.join("r1.fq");
    let second = dir.join("r2.fq");
    let interleaved = dir.join("interleaved.fq");
    fs::write(&first, r1.concat()).unwrap();
    fs::write(&second, r2.concat()).unwrap();
    let bytes = [&r1[0][..], &r2[0], &r1[1], &r2[1]].concat();
    fs::write(&interleaved, &bytes).unwrap();

    for (mode, from_stdin) in [("dna", false), ("meth", true)] {
        let options = [
            "--adapter2",
            "none",
            "--max-mate-gap",
            "1000",
            "--trim",
            "0,1",
        ];
        let baseline = dir.join(format!("{mode}-split"));
        cli::assert_success(
            &mapping(mode, &reference, &first, Some(&second), &baseline)
                .args(options)
                .output()
                .unwrap(),
        );

        let out = dir.join(format!("{mode}-interleaved"));
        let mut cmd = Command::new(binary());
        cmd.args(["run", mode, "-r"])
            .arg(&reference)
            .arg("--interleaved")
            .arg(if from_stdin {
                Path::new("-")
            } else {
                &interleaved
            })
            .arg("-o")
            .arg(&out)
            .args(["-m", "512MiB", "-t", "2"])
            .args(options);
        let result = if from_stdin {
            pipe(cmd.args(["-d", "directional"]), Some(gzip(&bytes)), true)
        } else {
            cmd.output().unwrap()
        };
        cli::assert_success(&result);
        assert_same_outputs(&baseline, &out);
    }
}

#[test]
fn interleaved_rejects_incomplete_mismatched_reversed_and_conflicting_input() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let (reference, r1, r2) = fixture(dir);
    let out = dir.join("out");
    let command = || {
        let mut c = Command::new(binary());
        c.args(["run", "dna", "--interleaved", "-", "-r"])
            .arg(&reference)
            .arg("-o")
            .arg(&out)
            .args(["-m", "512MiB", "-t", "1"]);
        c
    };
    for (input, error) in [
        (r1[0].clone(), "missing R2 in interleaved FASTQ"),
        (
            [&r1[0][..], &r2[0], &r1[1], &r2[0]].concat(),
            "R1 and R2 read names differ at pair 2: second (-) and first (-)",
        ),
        (
            [&r1[0][..], &r2[0], &r2[1], &r1[1]].concat(),
            "-, pair 2: header declares R2 but expected R1. Check mate order.",
        ),
        (
            [&r1[0][..], &r2[0], &r1[1], b"@second/2\nAC\n+\nI\n"].concat(),
            "-, record 4: the sequence has 2 bases but the quality has 1",
        ),
    ] {
        failure(pipe(&mut command(), Some(input), false), 1, error);
        assert!(!out.exists());
    }
    for mate in ["-1", "-2"] {
        failure(
            pipe(command().args([mate, "other.fq"]), None, false),
            2,
            "--interleaved",
        );
        assert!(!out.exists());
    }
}

#[test]
fn calibration_uses_the_same_complete_interleaved_prefix() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let (reference, r1, r2) = fixture(dir);
    let first = dir.join("r1.fq");
    let second = dir.join("r2.fq");
    fs::write(&first, r1.concat()).unwrap();
    fs::write(&second, r2.concat()).unwrap();
    let command = |out: &Path| {
        let mut c = Command::new(binary());
        c.args(["calibrate", "meth", "-d", "directional", "-r"])
            .arg(&reference)
            .arg("-o")
            .arg(out)
            .args([
                "--pairs",
                "1",
                "--ends",
                "r2-3p",
                "--trim-range",
                "0:1:1",
                "--ignore-range",
                "0:1:1",
                "-m",
                "512MiB",
                "-t",
                "1",
            ]);
        c
    };
    let baseline = dir.join("split");
    let out = dir.join("interleaved");
    cli::assert_success(
        &command(&baseline)
            .arg("-1")
            .arg(first)
            .arg("-2")
            .arg(second)
            .output()
            .unwrap(),
    );
    // A malformed third record is outside the requested one-pair prefix.
    let bytes = [&r1[0][..], &r2[0], b"malformed third record\n"].concat();
    cli::assert_success(&pipe(
        command(&out).args(["--interleaved", "-"]),
        Some(bytes),
        false,
    ));
    for name in ["calibrate-metadata.tsv", "calibrate-cycles.tsv"] {
        assert_eq!(
            fs::read(baseline.join(name)).unwrap(),
            fs::read(out.join(name)).unwrap()
        );
    }
    let results = fs::read_to_string(out.join("calibrate.tsv")).unwrap();
    assert!(results.contains(r#""--interleaved","READS""#));
    assert_eq!(
        results.replace(r#""--interleaved","READS""#, r#""-1","R1","-2","R2""#),
        fs::read_to_string(baseline.join("calibrate.tsv")).unwrap()
    );
}

#[cfg(unix)]
#[test]
fn fastq_streams_support_two_fifos() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let (reference, r1, r2) = fixture(dir);
    let files = [dir.join("r1.fastq"), dir.join("r2.fastq.gz")];
    fs::write(&files[0], r1.concat()).unwrap();
    fs::write(&files[1], gzip(&r2.concat())).unwrap();
    let file = dir.join("file");
    cli::assert_success(
        &mapping("meth", &reference, &files[0], Some(&files[1]), &file)
            .output()
            .unwrap(),
    );

    let fifos = [dir.join("r1.pipe"), dir.join("r2.pipe")];
    assert!(Command::new("mkfifo")
        .args(&fifos)
        .status()
        .unwrap()
        .success());
    let mut producer = Command::new("sh")
        .args([
            "-c",
            r#"exec 3>"$1" 4>"$2"; cat "$3" >&3; cat "$4" >&4"#,
            "producer",
        ])
        .args(&fifos)
        .args(&files)
        .spawn()
        .unwrap();
    let streamed = dir.join("fifo");
    let mut child = mapping("meth", &reference, &fifos[0], Some(&fifos[1]), &streamed)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let exited = wait(&mut child);
    if !exited || !child.try_wait().unwrap().unwrap().success() {
        let _ = producer.kill();
    }
    let producer_exited = wait(&mut producer);
    let producer_ok = producer.wait().unwrap().success();
    let output = child.wait_with_output().unwrap();
    assert!(
        exited && producer_exited,
        "FIFO processes did not exit before the timeout"
    );
    cli::assert_success(&output);
    assert!(producer_ok);
    assert_same_outputs(&file, &streamed);
}
