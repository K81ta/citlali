#[path = "support/cli.rs"]
mod cli;
#[path = "support/sequence.rs"]
mod sequence;

use serde_json::Value;
use std::collections::BTreeMap;
use std::fs;
use std::io::Read;
use std::path::Path;

fn report(root: &Path) -> Value {
    serde_json::from_slice(&fs::read(root.join("citlali.json")).unwrap()).unwrap()
}

fn gzip_text(path: &Path) -> String {
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(path).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    text
}

#[test]
fn per_contig_reports_match_molecular_outputs_and_replay() {
    let work = tempfile::tempdir().unwrap();
    let ref_path = work.path().join("ref.fa");
    let reference = work.path().join("ref");
    let left = "GGAATTTTGTAGTTCACTAGCGGATCCTGTCGCAGTACGTTGCTACGATGCCATCACATGCTGGAAGCGA";
    let right = "TTAATCGGCATCGCCGGTTAACTCAGACTACCAGGAATAGACCCTCGGCCAATAACTCAACGGGCCCT";
    fs::write(
        &ref_path,
        format!(">control&left\n{left}\n>control-right\n{right}\n>unused\nAAACCGTTTCAATGGTT\n"),
    )
    .unwrap();
    let reference = reference.to_str().unwrap();
    cli::assert_success(&cli::command(&[
        "prepare",
        ref_path.to_str().unwrap(),
        "-o",
        reference,
        "-t",
        "1",
        "-m",
        "512MiB",
    ]));

    let r1 = work.path().join("r1.fq");
    let r2 = work.path().join("r2.fq");
    let mut fastqs = [String::new(), String::new()];
    // Identical pairs on the first contig are PCR copies. Mapping counts both;
    // quantification should use the same molecule grouping as the output files.
    for (name, seq) in [("left1", left), ("left2", left), ("right", right)] {
        let g2a: Vec<_> = seq
            .bytes()
            .enumerate()
            .map(|(i, b)| if i % 2 == 0 && b == b'G' { b'A' } else { b })
            .collect();
        let mates = [g2a.clone(), sequence::reverse_complement(&g2a)];
        for (fastq, seq) in fastqs.iter_mut().zip(mates) {
            let seq = std::str::from_utf8(&seq).unwrap();
            fastq.push_str(&format!("@{name}\n{seq}\n+\n{}\n", "I".repeat(seq.len())));
        }
    }
    fs::write(&r1, &fastqs[0]).unwrap();
    fs::write(&r2, &fastqs[1]).unwrap();
    let run = work.path().join("run");
    let alternative = work.path().join("alternative");
    let outputs = "coverage,cx-report,bam";
    for (threads, memory, output) in [("1", "512MiB", &run), ("2", "256MiB", &alternative)] {
        let mut args = vec![
            "run",
            "meth",
            "-r",
            reference,
            "-1",
            r1.to_str().unwrap(),
            "-2",
            r2.to_str().unwrap(),
            "-d",
            "pbat",
            "-e",
            outputs,
            "-m",
            memory,
            "-t",
            threads,
            "-o",
            output.to_str().unwrap(),
        ];
        if threads == "2" {
            args.push("--no-fragments");
        }
        cli::assert_success(&cli::command(&args));
    }
    let artifact = run.join("mapping.citlali-fragments");
    let artifact = artifact.to_str().unwrap();
    let exported = work.path().join("export");
    let bam_only = work.path().join("bam-only");
    let no_dedup = work.path().join("no-dedup");
    let ignored = work.path().join("ignored");
    for (emit, out, extra) in [
        (outputs, &exported, &[][..]),
        ("bam", &bam_only, &[][..]),
        (outputs, &no_dedup, &["--no-dedup"][..]),
        (
            outputs,
            &ignored,
            &[
                "--ignore",
                "12",
                "--ignore-3p",
                "12",
                "--end-3p",
                "fragment",
            ][..],
        ),
    ] {
        let mut args = vec![
            "export",
            artifact,
            "-r",
            reference,
            "-e",
            emit,
            "-m",
            "384MiB",
            "-o",
            out.to_str().unwrap(),
        ];
        args.extend(extra);
        cli::assert_success(&cli::command(&args));
    }

    let run_report = report(&run);
    let execution = &run_report["execution_summary"];
    let per_contig = &execution["per_contig"];
    assert_eq!(
        *per_contig,
        report(&alternative)["execution_summary"]["per_contig"]
    );
    assert_eq!(
        *per_contig,
        report(&exported)["execution_summary"]["per_contig"]
    );
    assert_eq!(run_report["mapping_summary"]["mapped"], 3);
    assert_eq!(per_contig["multi_contig_fragments"], 0);
    let rows = per_contig["contigs"].as_array().unwrap();
    assert_eq!(rows.len(), 3);
    for (row, name, mapped) in [
        (&rows[0], "control&left", 2),
        (&rows[1], "control-right", 1),
        (&rows[2], "unused", 0),
    ] {
        assert_eq!(row["name"], name);
        assert_eq!(row["mapped_fragments"], mapped);
    }

    let mut coverage = BTreeMap::<&str, [u64; 2]>::new();
    let cov_text = gzip_text(&run.join("methylation.cov.gz"));
    for line in cov_text.lines() {
        let row: Vec<_> = line.split('\t').collect();
        let totals = coverage.entry(row[0]).or_default();
        for (total, value) in totals.iter_mut().zip(&row[4..6]) {
            *total += value.parse::<u64>().unwrap();
        }
    }
    let mut cx = BTreeMap::<(&str, &str), [u64; 3]>::new();
    let cx_text = gzip_text(&run.join("methylation.CX_report.txt.gz"));
    for line in cx_text.lines() {
        let row: Vec<_> = line.split('\t').collect();
        let totals = cx.entry((row[0], row[5])).or_default();
        for (total, value) in totals.iter_mut().zip(&row[3..5]) {
            *total += value.parse::<u64>().unwrap();
        }
        totals[2] += 1;
    }
    assert_eq!(coverage.len(), 2);
    assert!(cx.len() > coverage.len()); // Non-CG sites are also counted.
    let fields = ["methylated", "unmethylated", "callable_sites", "no_call"];
    for (lower, upper) in [
        ("cg", "CG"),
        ("chg", "CHG"),
        ("chh", "CHH"),
        ("unresolved", ""),
    ] {
        let mut total = [0; 4];
        for row in rows {
            let name = row["name"].as_str().unwrap();
            let counts = fields.map(|field| row["context_calls"][lower][field].as_u64().unwrap());
            if lower == "cg" {
                assert_eq!(counts[..2], coverage.get(name).copied().unwrap_or_default());
            }
            if lower != "unresolved" {
                assert_eq!(
                    counts[..3],
                    cx.get(&(name, upper)).copied().unwrap_or_default()
                );
            }
            for (sum, count) in total.iter_mut().zip(counts) {
                *sum += count;
            }
        }
        assert_eq!(
            total,
            fields.map(
                |field| execution["methylation_details"]["context_calls"][lower][field]
                    .as_u64()
                    .unwrap()
            ),
        );
    }
    for (bam_row, row) in report(&bam_only)["execution_summary"]["per_contig"]["contigs"]
        .as_array()
        .unwrap()
        .iter()
        .zip(rows)
    {
        let mut expected = row.clone();
        expected["context_calls"] = Value::Null;
        assert_eq!(*bam_row, expected);
    }
    let depth = |row: &Value| {
        let cg = &row["context_calls"]["cg"];
        cg["methylated"].as_u64().unwrap() + cg["unmethylated"].as_u64().unwrap()
    };
    let raw = report(&no_dedup);
    let raw_rows = &raw["execution_summary"]["per_contig"]["contigs"];
    assert_eq!(raw_rows[0]["mapped_fragments"], rows[0]["mapped_fragments"]);
    assert_eq!(depth(&raw_rows[0]), 2 * depth(&rows[0]));
    assert_eq!(raw_rows[1], rows[1]);
    let changed = report(&ignored);
    let changed_rows = &changed["execution_summary"]["per_contig"]["contigs"];
    assert_eq!(
        changed_rows[0]["mapped_fragments"],
        rows[0]["mapped_fragments"]
    );
    assert!(depth(&changed_rows[0]) < depth(&rows[0]));

    let html = fs::read_to_string(run.join("citlali.html")).unwrap();
    assert!(html.contains("Per-contig summary"));
    assert!(html.contains("control&amp;left"));
    assert!(html.contains("CHH"));
}
