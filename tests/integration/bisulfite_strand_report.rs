use crate::support::{cli, sequence};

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

fn check_report(root: &Path, expected: &Value, direction: Option<&str>) -> Value {
    let json: Value =
        serde_json::from_slice(&fs::read(root.join("citlali.json")).unwrap()).unwrap();
    assert_eq!(
        &json["mapping_summary"]["bisulfite_strands"], expected,
        "{json}"
    );
    let mapping = &json["mapping_summary"];
    assert_eq!(mapping["methylation_directionality"], json!(direction));
    if let Some(counts) = expected.as_object() {
        let total: u64 = counts.values().map(|n| n.as_u64().unwrap()).sum();
        assert_eq!(mapping["mapped"], total);
    } else {
        assert!(mapping.get("bisulfite_strands").is_none());
    }
    let html = fs::read_to_string(root.join("citlali.html")).unwrap();
    assert_eq!(
        html.contains("<h2>Bisulfite strands</h2>"),
        direction == Some("non-directional")
    );
    json
}

#[test]
fn converted_strands_have_the_same_counts_in_run_and_archive_replay() {
    let root = tempfile::tempdir().unwrap();
    let root = root.path();
    let template = "GGAATTTTGTAGTTCACTAGCGGATCCTGTCGCAGTACGTTGCTACGATGCCATCACATGCTGGAAGCGA";
    let fasta = root.join("ref.fa");
    let other = "TTAATCGGCATCGCCGGTTAACTCAGACTACCAGGAATAGACCCTCGGCCAATAACTCAACGGGCCCT";
    fs::write(&fasta, format!(">source\n{template}\n>other\n{other}\n")).unwrap();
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
    let (mut directional, mut pbat) = (String::new(), String::new());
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
        if matches!(name, "ot" | "ob") {
            fastq(&mut directional, name, &read);
        } else {
            fastq(&mut pbat, name, &read);
        }
        let left = &seq[..45];
        let right = reverse_complement(&seq[25..]);
        let (first, second) = if reverse {
            (right.as_slice(), left)
        } else {
            (left, right.as_slice())
        };
        fastq(&mut firsts, name, first);
        fastq(&mut seconds, name, second);
        if name == "ot" {
            fastq(&mut firsts, "ot-copy", first);
            fastq(&mut seconds, "ot-copy", second);
        }
    }
    // With only R2 mapped, the same OT chemistry belongs to the R1 frame.
    fastq(&mut firsts, "r2-ot", &[]);
    fastq(
        &mut seconds,
        "r2-ot",
        &reverse_complement(&ct.as_bytes()[25..]),
    );
    // A converted fragment joining two contigs is placed but has one
    // unclassified vote, even though it produces two selected sources.
    let chimera = format!("{template}{other}").replace('C', "T");
    fastq(&mut firsts, "split", chimera.as_bytes());
    fastq(
        &mut seconds,
        "split",
        &reverse_complement(chimera.as_bytes()),
    );
    fastq(&mut firsts, "unmapped", &[b'A'; 45]);
    fastq(&mut seconds, "unmapped", &[b'A'; 45]);
    let [se, r1, r2] = ["se.fq", "r1.fq", "r2.fq"].map(|name| root.join(name));
    for (path, data) in [(&se, single), (&r1, firsts), (&r2, seconds)] {
        fs::write(path, data).unwrap();
    }
    for (name, first, second, expected_ot, splits, unmapped) in [
        ("single", &se, None, 1, 0, 0),
        ("pairs", &r1, Some(&r2), 3, 1, 1),
    ] {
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
        let expected =
            json!({"ot": expected_ot, "ctot": 1, "ctob": 1, "ob": 1, "unclassified": splits});
        let mapping = check_report(&run, &expected, Some("non-directional"));
        let mapping = &mapping["mapping_summary"];
        assert_eq!(mapping["unmapped"], unmapped);
        let qc = &mapping["read_qc"];
        assert_eq!(qc.get("r2").is_some(), second.is_some());
        for mate in qc.as_object().unwrap().values() {
            let gc = mate["gc_percent"].as_array().unwrap();
            assert_eq!(gc.len(), 101);
            assert_eq!(
                gc.iter().map(|v| v.as_u64().unwrap()).sum::<u64>()
                    + mate["no_canonical_bases"].as_u64().unwrap(),
                mapping["fragments"]
            );
            assert_eq!(
                mate["phred_sum"][0],
                40 * mate["raw_bases"][0].as_u64().unwrap()
            );
        }
        assert!(mapping["insert_sizes"].is_object());
        assert_eq!(
            mapping["counts"]["component_confidence"]["multi_source_fragments"],
            splits
        );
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
            let replay = check_report(&replay, &expected, Some("non-directional"));
            assert_eq!(&replay["mapping_summary"], mapping);
        }
    }
    for (mode, reads, strands) in [
        ("directional", directional, [1, 0, 0, 1]),
        ("pbat", pbat, [0, 1, 1, 0]),
    ] {
        let reads_path = root.join(format!("{mode}.fq"));
        fs::write(&reads_path, reads).unwrap();
        let out = root.join(mode);
        cli::assert_success(&cli::command(&[
            "run",
            "meth",
            "-r",
            reference,
            "-1",
            reads_path.to_str().unwrap(),
            "-d",
            mode,
            "-o",
            out.to_str().unwrap(),
            "-t",
            "1",
            "-m",
            "512MiB",
            "--emit",
            "bam",
            "--no-fragments",
        ]));
        let [ot, ctot, ctob, ob] = strands;
        check_report(
            &out,
            &json!({"ot": ot, "ctot": ctot, "ctob": ctob, "ob": ob, "unclassified": 0}),
            Some(mode),
        );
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
    check_report(&dna, &Value::Null, None);
}
