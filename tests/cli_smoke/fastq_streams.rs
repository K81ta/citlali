//! FASTQ files, streams, FIFOs and lane boundaries at the CLI.
use crate::support::{bam, cli, sequence};

use cli::{binary, failure, prepare};
use flate2::{write::GzEncoder, Compression};
use sequence::reverse_complement;
use std::fs;
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Output, Stdio};
use std::sync::OnceLock;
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

fn stream_reference() -> PathBuf {
    static ROOT: OnceLock<tempfile::TempDir> = OnceLock::new();
    let root = ROOT.get_or_init(|| {
        let root = tempfile::tempdir_in(env!("CARGO_TARGET_TMPDIR")).unwrap();
        let fasta = root.path().join("reference.fa");
        fs::write(&fasta, [b">chr1\n".as_slice(), REFERENCE, b"\n"].concat()).unwrap();
        prepare(&fasta, &root.path().join("ref"));
        root
    });
    root.path().join("ref")
}

fn fixture() -> (PathBuf, [Vec<u8>; 2], [Vec<u8>; 2]) {
    (
        stream_reference(),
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
    let (reference, r1, r2) = fixture();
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
    let (reference, r1, r2) = fixture();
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
            "standard input (-) can be listed only once",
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
    let (reference, _, _) = fixture();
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
    let (reference, r1, r2) = fixture();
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
    let (reference, r1, r2) = fixture();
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
    let (reference, r1, r2) = fixture();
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
    let reference = stream_reference();
    let r1 = [fastq("a/1", b"AGATCGGAAGA"), fastq("b/1", b"AGATCGGAAGC")];
    let r2 = [fastq("a/2", b"AGATCGGAAGG"), fastq("b/2", b"AGATCGGAAGT")];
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
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(streamed.join("citlali.json")).unwrap()).unwrap();
    assert_eq!(
        report["mapping_summary"]["adapter_selection"]["kit"],
        "truseq"
    );
}

fn lane_command(dir: &Path, args: &[&str], inputs: &[&str], out: &str) -> Command {
    let mut cmd = Command::new(binary());
    cmd.current_dir(dir)
        .args(args)
        .arg("-r")
        .arg(stream_reference())
        .args(["-m", "512MiB", "-t", "2", "-o", out])
        .args(inputs);
    cmd
}

#[test]
fn lanes_match_joined_fastqs_and_mark_duplicates_across_files() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let (_, r1, r2) = fixture();
    let copy1 = fastq("copy/1", &REFERENCE[..60]);
    let copy2 = fastq("copy/2", &reverse_complement(&REFERENCE[90..150]));
    let interleaved = [&r1[0][..], &r2[0], &r1[1], &r2[1]].concat();
    let copy_pair = [&copy1[..], &copy2].concat();
    for (stem, first, second) in [
        ("r1", r1.concat(), copy1),
        ("r2", r2.concat(), copy2),
        ("pe", interleaved, copy_pair),
    ] {
        fs::write(dir.join(format!("{stem}.a")), &first).unwrap();
        fs::write(dir.join(format!("{stem}.b.gz")), gzip(&second)).unwrap();
        fs::write(dir.join(stem), [first, second].concat()).unwrap();
    }
    for (layout, split, joined) in [
        ("se", vec!["-1", "r1.a", "r1.b.gz"], vec!["-1", "r1"]),
        (
            "pe",
            vec!["-1", "r1.a", "r1.b.gz", "-2", "r2.a", "r2.b.gz"],
            vec!["-1", "r1", "-2", "r2"],
        ),
        (
            "interleaved",
            vec!["--interleaved", "pe.a", "pe.b.gz"],
            vec!["--interleaved", "pe"],
        ),
    ] {
        for mode in ["dna", "meth"] {
            let mut args = vec!["run", mode];
            if mode == "meth" {
                args.extend(["-d", "directional", "-e", "bam,coverage,pat"]);
            }
            let base = format!("{layout}-{mode}-joined");
            let lanes = format!("{layout}-{mode}-lanes");
            for (inputs, output) in [(&split, &lanes), (&joined, &base)] {
                cli::assert_success(&lane_command(dir, &args, inputs, output).output().unwrap());
            }
            assert!(dir.join(&base).join("mapping.citlali-fragments").is_file());
            assert_same_outputs(&dir.join(&base), &dir.join(&lanes));
            if mode == "meth" {
                for file in ["methylation.pat.gz", "methylation.pat.gz.csi"] {
                    assert_eq!(
                        fs::read(dir.join(&lanes).join(file)).unwrap(),
                        fs::read(dir.join(&base).join(file)).unwrap()
                    );
                }
            }
            let mut bam = noodles_bam::io::Reader::new(
                fs::File::open(dir.join(lanes).join("alignments.bam")).unwrap(),
            );
            bam.read_header().unwrap();
            let duplicates = bam
                .records()
                .map(Result::unwrap)
                .filter(|r| r.flags().is_duplicate())
                .count();
            assert_eq!(
                duplicates,
                if layout == "se" { 1 } else { 2 },
                "{mode} {layout}"
            );
        }
    }
}

#[test]
fn invalid_lane_lists_are_rejected_before_reading_any_records() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::create_dir(dir.join("lane-dir")).unwrap();
    for file in ["a", "b", "c"] {
        fs::write(dir.join(file), b"not a FASTQ record\n").unwrap();
    }
    for (inputs, expected) in [
        (vec!["-1", "a", "b", "-2", "c"], "-1 has 2, -2 has 1"),
        (
            vec!["-1", "a", "a"],
            "same FASTQ file was listed more than once: a",
        ),
        (
            vec!["-1", "a", "b", "-2", "c", "a"],
            "same FASTQ file was listed more than once: a",
        ),
        (
            vec!["--interleaved", "-", "-"],
            "standard input (-) can be listed only once",
        ),
        (
            vec!["-1", "a", "missing-last-lane.fq"],
            "missing-last-lane.fq",
        ),
        (
            vec!["-1", "a", "lane-dir"],
            "lane-dir is a directory, not a FASTQ file",
        ),
    ] {
        let out = dir.join("out");
        let output = pipe(
            &mut lane_command(dir, &["run", "dna"], &inputs, "out"),
            None,
            false,
        );
        failure(output, 1, expected);
        assert!(!out.exists());
    }
    let repeated = lane_command(dir, &["run", "dna"], &["-1", "a", "-1", "b"], "out")
        .output()
        .unwrap();
    assert_eq!(repeated.status.code(), Some(2));
    assert!(!dir.join("out").exists());
}

#[cfg(unix)]
#[test]
fn unreadable_regular_lane_is_reported_before_parsing_the_first_lane() {
    use std::os::unix::fs::PermissionsExt;

    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(dir.join("first.fq"), b"not a FASTQ header\n").unwrap();
    let denied = dir.join("denied.fq");
    fs::write(&denied, b"").unwrap();
    fs::set_permissions(&denied, fs::Permissions::from_mode(0o000)).unwrap();
    let expected = match fs::File::open(&denied) {
        Err(error) => format!("R1 denied.fq: {error}"),
        // A privileged account can read mode-000 files. In that case the first
        // lane's malformed record, not a synthetic permission error, comes first.
        Ok(_) => "first.fq, record 1:".into(),
    };
    for args in [
        &["run", "dna"][..],
        &["calibrate", "meth", "-d", "directional", "--pairs", "1"],
    ] {
        let output = lane_command(dir, args, &["-1", "first.fq", "denied.fq"], "out")
            .output()
            .unwrap();
        failure(output, 1, &expected);
        assert!(!dir.join("out").exists());
    }
}

#[test]
fn unequal_pairs_are_not_joined_across_lane_boundaries() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let (_, r1, r2) = fixture();
    // Totals match, but lane B lacks its final R2 and lane C lacks its final R1.
    for (name, bytes) in [
        ("a1", r1.concat()),
        ("a2", r2.concat()),
        ("b1", r1.concat()),
        ("b2", r2[0].clone()),
        ("c1", r1[0].clone()),
        ("c2", r2.concat()),
    ] {
        fs::write(dir.join(name), bytes).unwrap();
    }
    let inputs = ["-1", "a1", "b1", "c1", "-2", "a2", "b2", "c2"];
    let got = lane_command(dir, &["run", "dna"], &inputs, "out")
        .output()
        .unwrap();
    failure(got, 1, "b2 ends before b1, after 1");
    assert!(!dir.join("out").exists());
}

#[test]
fn calibration_prefix_continues_into_the_next_lane_only_when_needed() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let (_, r1, r2) = fixture();
    for (mate, reads) in [("1", r1), ("2", r2)] {
        fs::write(dir.join(format!("a{mate}")), &reads[0]).unwrap();
        fs::write(dir.join(format!("b{mate}.gz")), gzip(&reads[1])).unwrap();
        fs::write(dir.join(format!("all{mate}")), reads.concat()).unwrap();
    }
    for n in ["1", "2"] {
        let args = ["calibrate", "meth", "-d", "directional", "--pairs", n];
        let split = format!("split{n}");
        let joined = format!("joined{n}");
        for (inputs, output) in [
            (vec!["-1", "a1", "b1.gz", "-2", "a2", "b2.gz"], &split),
            (vec!["-1", "all1", "-2", "all2"], &joined),
        ] {
            cli::assert_success(&lane_command(dir, &args, &inputs, output).output().unwrap());
        }
        let split_results = fs::read_to_string(dir.join(&split).join("calibrate.tsv")).unwrap();
        let lane_args = r#""R1_L1","R1_L2","-2","R2_L1","R2_L2""#;
        assert!(split_results.contains(lane_args));
        assert_eq!(
            split_results.replace(lane_args, r#""R1","-2","R2""#),
            fs::read_to_string(dir.join(&joined).join("calibrate.tsv")).unwrap()
        );
        for file in ["calibrate-metadata.tsv", "calibrate-cycles.tsv"] {
            assert_eq!(
                fs::read(dir.join(&split).join(file)).unwrap(),
                fs::read(dir.join(&joined).join(file)).unwrap(),
                "{file}, {n} pairs"
            );
        }
    }
    #[cfg(unix)]
    {
        // Opening a FIFO without a writer would block. One pair from lane A is enough.
        assert!(Command::new("mkfifo")
            .current_dir(dir)
            .args(["future1", "future2"])
            .status()
            .unwrap()
            .success());
        let args = ["calibrate", "meth", "-d", "directional", "--pairs", "1"];
        let mut cmd = lane_command(
            dir,
            &args,
            &["-1", "a1", "future1", "-2", "a2", "future2"],
            "fifo-cutoff",
        );
        cli::assert_success(&pipe(&mut cmd, None, false));
    }
}

#[test]
fn one_kit_across_lanes_threads_spill_and_calibration() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let reference = stream_reference();
    let pair = |name: &str, seq: &[u8]| {
        [
            fastq(&format!("{name}/1"), seq),
            fastq(&format!("{name}/2"), seq),
        ]
        .concat()
    };
    // The second distinct dimer is the very last vote. Including the next
    // pair or restarting the ordinal in the second lane would veto the lock.
    let first = pair(&"a".repeat(110), b"AGATCGGAAGA");
    let second = pair("b", b"AGATCGGAAGC");
    let late = pair("c", b"CTGTCTCTTATA");
    let mut lane = first.repeat(19_998);
    lane.extend_from_slice(&second);
    lane.extend_from_slice(&late);
    fs::write(dir.join("a.fq"), &first).unwrap();
    fs::write(dir.join("b.fq"), &lane).unwrap();
    let command = |out: &str, threads: &str, memory: &str| {
        let mut cmd = Command::new(binary());
        cmd.current_dir(dir)
            .args(["run", "meth", "-d", "directional", "-r"])
            .arg(&reference)
            .args(["-o", out, "-t", threads, "-m", memory, "--interleaved"]);
        cmd
    };
    cli::assert_success(
        &command("lanes", "4", "512MiB")
            .args(["a.fq", "b.fq"])
            .output()
            .unwrap(),
    );
    cli::assert_success(&pipe(
        command("pipe", "1", "24MiB").arg("-"),
        Some([first, lane].concat()),
        false,
    ));
    assert_same_outputs(&dir.join("lanes"), &dir.join("pipe"));
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(dir.join("lanes/citlali.json")).unwrap()).unwrap();
    let mapping = &report["mapping_summary"];
    assert_eq!(mapping["fragments"], 20_001);
    let selection = &mapping["adapter_selection"];
    assert_eq!(selection["sampled_fragments"], 20_000);
    assert_eq!(selection["kit"], "truseq");
    assert_eq!(selection["votes"]["truseq"], 2);
    assert_eq!(selection["votes"]["nextera"], 0);

    for (pairs, expected) in [("100", Some("none")), ("40000", None)] {
        let out = dir.join(pairs);
        cli::assert_success(
            &Command::new(binary())
                .current_dir(dir)
                .args(["calibrate", "meth", "-d", "directional", "-r"])
                .arg(&reference)
                .args([
                    "--interleaved",
                    "a.fq",
                    "b.fq",
                    "--pairs",
                    pairs,
                    "-t",
                    "4",
                    "-m",
                    "512MiB",
                    "-o",
                ])
                .arg(&out)
                .output()
                .unwrap(),
        );
        let tsv = fs::read_to_string(out.join("calibrate.tsv")).unwrap();
        let row = tsv.lines().nth(1).unwrap();
        let argv: Vec<String> = serde_json::from_str(row.split('\t').next_back().unwrap()).unwrap();
        assert_eq!(
            argv.windows(2)
                .find(|w| w[0] == "--adapter")
                .map(|w| w[1].as_str()),
            expected
        );
        if pairs == "40000" {
            let lengths = fs::read_to_string(out.join("calibrate-placements.tsv")).unwrap();
            let column = lengths
                .lines()
                .next()
                .unwrap()
                .split('\t')
                .position(|key| key == "no_template_reads")
                .unwrap();
            assert_eq!(
                lengths.lines().nth(1).unwrap().split('\t').nth(column),
                Some("40000")
            );
        }
    }
}
