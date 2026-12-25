#[path = "support/cli.rs"]
mod cli;
#[path = "support/sequence.rs"]
mod sequence;

use sequence::reverse_complement;
use serde_json::{json, Value};
use std::fmt::Write as _;
use std::fs;
use std::path::Path;

fn fastq(data: &mut String, name: &str, bases: &[u8]) {
    writeln!(
        data,
        "@{name}\n{}\n+\n{}",
        std::str::from_utf8(bases).unwrap(),
        "I".repeat(bases.len())
    )
    .unwrap();
}

fn check_report(root: &Path, expected: &Value, nondirectional: bool) {
    let json: Value =
        serde_json::from_slice(&fs::read(root.join("citlali.json")).unwrap()).unwrap();
    assert_eq!(
        &json["mapping_summary"]["bisulfite_strands"], expected,
        "{json}"
    );
    let html = fs::read_to_string(root.join("citlali.html")).unwrap();
    assert_eq!(html.contains("<h2>Bisulfite strands</h2>"), nondirectional);
}

#[test]
fn converted_strands_have_the_same_counts_in_run_and_archive_replay() {
    let root = tempfile::tempdir().unwrap();
    let root = root.path();
    let template = "GGAATTTTGTAGTTCACTAGCGGATCCTGTCGCAGTACGTTGCTACGATGCCATCACATGCTGGAAGCGA";
    let fasta = root.join("ref.fa");
    fs::write(&fasta, format!(">source\n{template}\n")).unwrap();
    let reference = root.join("ref");
    let reference = reference.to_str().unwrap();
    cli::assert_success(&cli::command(&[
        "prepare",
        fasta.to_str().unwrap(),
        "-o",
        reference,
        "-t",
        "1",
        "-m",
        "512MiB",
    ]));
    let ct = template.replace('C', "T");
    let ga = template.replace('G', "A");
    let mut single = String::new();
    let (mut firsts, mut seconds) = (String::new(), String::new());
    for (name, seq, reverse) in [
        ("ot", ct.as_bytes(), false),
        ("ctot", ct.as_bytes(), true),
        ("ctob", ga.as_bytes(), false),
        ("ob", ga.as_bytes(), true),
    ] {
        let read = if reverse {
            reverse_complement(seq)
        } else {
            seq.to_vec()
        };
        fastq(&mut single, name, &read);
        let left = &seq[..45];
        let right = reverse_complement(&seq[25..]);
        let (first, second) = if reverse {
            (right.as_slice(), left)
        } else {
            (left, right.as_slice())
        };
        fastq(&mut firsts, name, first);
        fastq(&mut seconds, name, second);
    }
    // With only R2 mapped, the same OT chemistry belongs to the R1 frame.
    fastq(&mut firsts, "r2-ot", &[]);
    fastq(
        &mut seconds,
        "r2-ot",
        &reverse_complement(&ct.as_bytes()[25..]),
    );
    fastq(&mut firsts, "unmapped", &[b'A'; 45]);
    fastq(&mut seconds, "unmapped", &[b'A'; 45]);
    let [se, r1, r2] = ["se.fq", "r1.fq", "r2.fq"].map(|name| root.join(name));
    for (path, data) in [(&se, single), (&r1, firsts), (&r2, seconds)] {
        fs::write(path, data).unwrap();
    }
    for (name, first, second, expected_ot) in
        [("single", &se, None, 1), ("pairs", &r1, Some(&r2), 2)]
    {
        let run = root.join(name);
        let run_path = run.to_str().unwrap();
        let mut args = vec![
            "run",
            "meth",
            "-r",
            reference,
            "-1",
            first.to_str().unwrap(),
            "-d",
            "non-directional",
            "-o",
            run_path,
            "-m",
            "512MiB",
            "-t",
            "2",
            "--emit",
            "coverage",
            "--no-mbias",
        ];
        if let Some(second) = second {
            args.extend(["-2", second.to_str().unwrap()]);
        }
        cli::assert_success(&cli::command(&args));
        let archive = run.join("mapping.citlali-fragments");
        let expected = json!({
            "single_source_fragments": {"ot": expected_ot, "ctot": 1, "ctob": 1, "ob": 1, "unclassified": 0},
            "split_sources": {"ot": 0, "ctot": 0, "ctob": 0, "ob": 0, "unclassified": 0},
        });
        check_report(&run, &expected, true);
        for threads in ["1", "2"] {
            let replay = root.join(format!("{name}-replay-{threads}"));
            cli::assert_success(&cli::command(&[
                "export",
                archive.to_str().unwrap(),
                "-r",
                reference,
                "-o",
                replay.to_str().unwrap(),
                "-m",
                "512MiB",
                "-t",
                threads,
                "--emit",
                "bam",
                "--no-dedup",
            ]));
            check_report(&replay, &expected, true);
        }
    }
    let dna = root.join("dna");
    cli::assert_success(&cli::command(&[
        "run",
        "dna",
        "-r",
        reference,
        "-1",
        se.to_str().unwrap(),
        "-o",
        dna.to_str().unwrap(),
        "-m",
        "512MiB",
        "-t",
        "1",
        "--no-fragments",
    ]));
    check_report(&dna, &Value::Null, false);
}
