//! The benchmark trace must describe the production result, not a second one.
#![cfg(feature = "diagnostics")]
#[path = "support/sequence.rs"]
mod sequence;

use std::collections::BTreeMap;
use std::fs;
use std::io::{Read, Write};
use std::path::Path;
use std::process::Command;

use serde_json::Value;

const READ: usize = 90;
const TAIL: usize = 12;

fn run(program: &str, root: &Path, args: &[&str]) {
    let output = Command::new(program)
        .current_dir(root)
        .args(args)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
}

fn diagnose(root: &Path, out: &str, extra: &[&str]) {
    let mut args = vec!["--mode", "directional", "-r", "ref", "-1", "r1.fq"];
    args.extend(["-2", "r2.fq", "-m", "512MiB", "-o", out]);
    args.extend(extra);
    run(env!("CARGO_BIN_EXE_citlali-bench-diag"), root, &args);
}

fn gunzip(path: &Path) -> String {
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(path).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    text
}

fn bases(seed: u32, n: usize) -> Vec<u8> {
    let mut x = seed;
    (0..n)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 17;
            x ^= x << 5;
            b"ACGT"[(x >> 30) as usize]
        })
        .collect()
}

/// Molecules of a unique contig and of two exact copies, some with a PCR copy, and one
/// molecule whose short true end is lost among hundreds of copies.
fn prepare(root: &Path) {
    let (unique, copy) = (bases(2873301, 6000), bases(98312345, 900));
    let repeat = [&copy[..], &bases(77, 1500), &copy].concat();
    let decoys = (0..300)
        .flat_map(|i| [unique[5000..5000 + TAIL].to_vec(), bases(1000 + i, 20)].concat())
        .collect();
    let contigs = [("chr1", unique), ("chr2", repeat), ("chr3", decoys)];
    let mut fasta = String::new();
    for (name, sequence) in &contigs {
        fasta += &format!(">{name}\n{}\n", std::str::from_utf8(sequence).unwrap());
    }
    fs::write(root.join("ref.fa"), fasta).unwrap();

    let (mut r1, mut r2, mut truth) = (String::new(), String::new(), String::new());
    truth += "read_name\ttrue_fragment_len\tsegments\n";
    let quality = "I".repeat(READ);
    let mut number = 0;
    for i in 0..60 {
        let (name, sequence) = &contigs[usize::from(i % 6 == 5)];
        let length = 70 + (i * 7) % 180;
        let start = (i * 97) % (sequence.len() - length);
        let mut fragment = sequence[start..start + length].to_vec();
        let mut segments = format!("{name}:{start}-{}:+:C2T:{length}=", start + length);
        if i == 1 {
            let (kept, tail) = (length - TAIL, 5000);
            fragment.splice(kept.., sequence[tail..tail + TAIL].iter().copied());
            segments = format!(
                "{name}:{start}-{}:+:C2T:{kept}=;{name}:{tail}-{}:+:C2T:{TAIL}=",
                start + kept,
                tail + TAIL
            );
        }
        for at in 0..length {
            let cpg = fragment.get(at + 1) == Some(&b'G');
            if fragment[at] == b'C' && !(cpg && (i + at) % 3 != 0) {
                fragment[at] = b'T';
            }
        }
        let other = sequence::reverse_complement(&fragment);
        for _ in 0..1 + usize::from(i % 4 == 0) {
            for (reads, template, adapter) in [
                (&mut r1, &fragment, "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"),
                (&mut r2, &other, "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"),
            ] {
                let mut read = template.clone();
                read.extend(adapter.bytes());
                read.truncate(READ);
                let read = String::from_utf8(read).unwrap();
                *reads += &format!("@f{number}\n{read}\n+\n{quality}\n");
            }
            truth += &format!("f{number}\t{length}\t{segments}\n");
            number += 1;
        }
    }
    fs::write(root.join("r1.fq"), r1).unwrap();
    fs::write(root.join("r2.fq"), r2).unwrap();
    let file = fs::File::create(root.join("truth.tsv.gz")).unwrap();
    let mut table = flate2::write::GzEncoder::new(file, flate2::Compression::fast());
    table.write_all(truth.as_bytes()).unwrap();
    table.finish().unwrap();
    let args = ["prepare", "ref.fa", "-o", "ref", "-m", "512MiB", "-t", "2"];
    run(env!("CARGO_BIN_EXE_citlali"), root, &args);
}

type Sites = BTreeMap<(String, u64), [u64; 2]>;

fn call_totals(run: &Path) -> Sites {
    let mut sites = Sites::new();
    for line in gunzip(&run.join("molecule_cpg_calls.tsv.gz"))
        .lines()
        .skip(1)
    {
        let f: Vec<_> = line.split('\t').collect();
        let site = (f[3].to_owned(), f[4].parse().unwrap());
        sites.entry(site).or_default()[usize::from(f[6] == "U")] += 1;
    }
    sites
}

fn coverage(run: &Path) -> Sites {
    gunzip(&run.join("methylation.cov.gz"))
        .lines()
        .map(|line| {
            let f: Vec<_> = line.split('\t').collect();
            let position = f[1].parse::<u64>().unwrap() - 1;
            let counts = [f[4].parse().unwrap(), f[5].parse().unwrap()];
            ((f[0].to_owned(), position), counts)
        })
        .collect()
}

fn trace(run: &Path) -> Vec<Value> {
    gunzip(&run.join("stage_trace.jsonl.gz"))
        .lines()
        .map(|line| serde_json::from_str(line).unwrap())
        .collect()
}

fn summary(run: &Path) -> Value {
    serde_json::from_slice(&fs::read(run.join("summary.json")).unwrap()).unwrap()
}

#[test]
fn trace_reproduces_the_production_run_and_its_coverage() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    prepare(root);
    let mut args = vec![
        "run",
        "meth",
        "-d",
        "directional",
        "-r",
        "ref",
        "-1",
        "r1.fq",
        "-2",
        "r2.fq",
    ];
    args.extend(["-m", "512MiB", "-t", "2", "-o", "production"]);
    run(env!("CARGO_BIN_EXE_citlali"), root, &args);
    diagnose(root, "one", &["-t", "1"]);
    diagnose(root, "many", &["-t", "4"]);

    let [production, one, many] = ["production", "one", "many"].map(|name| root.join(name));
    for name in ["mapping.citlali-fragments", "methylation.cov.gz"] {
        let expected = fs::read(production.join(name)).unwrap();
        assert!(expected == fs::read(one.join(name)).unwrap(), "{name}");
    }
    for name in [
        "stage_trace.jsonl.gz",
        "molecule_cpg_calls.tsv.gz",
        "summary.json",
    ] {
        let expected = fs::read(one.join(name)).unwrap();
        assert!(expected == fs::read(many.join(name)).unwrap(), "{name}");
    }

    let calls = call_totals(&one);
    assert!(calls.values().flatten().sum::<u64>() > 100);
    assert_eq!(calls, coverage(&one));
    let summary = summary(&one);
    assert_eq!(summary["cov_gz_parity"]["identical"], true);
    assert_eq!(summary["cov_gz_parity"]["mismatched_sites"], 0);
    assert_eq!(summary["fragment_counts"]["injected_anchors"], 0);

    let trace = trace(&one);
    assert_eq!(trace.len(), 75);
    for fragment in &trace {
        let mapping = &fragment["mapping"];
        assert!(mapping["primary_words"]["words"].as_u64().unwrap() > 0);
        assert!(!mapping["anchors"].as_array().unwrap().is_empty());
        let witnesses = &mapping["placement"]["witnesses"];
        assert!(!witnesses.as_array().unwrap().is_empty());
        assert!(fragment["report"]["mapq"].is_u64());
        assert!(fragment["quantification"]["route"].is_string());
    }
    let some = |test: &dyn Fn(&Value) -> bool| trace.iter().any(test);
    assert!(some(&|f| f["quantification"]["duplicate_of"].is_u64()));
    assert!(some(
        &|f| f["report"]["equal_best_distinct_identity"] == true
    ));
    assert!(some(
        &|f| f["report"]["physical_resolution"] == "adapter_supported"
    ));
    assert!(some(
        &|f| f["report"]["physical_resolution"] == "direct_overlap"
    ));
    // A tied overlap is compared with the separated mates, a clear one is not.
    assert!(some(&|f| f["mapping"]["separated_fallback"] == true));
    assert!(some(&|f| {
        f["mapping"]["separated_fallback"] == false
            && f["report"]["physical_resolution"] == "direct_overlap"
    }));
}

#[test]
fn overrides_are_explicit_and_keep_the_coverage_consistent() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    prepare(root);
    diagnose(root, "enlarged", &["-t", "2", "--enlarge-budget"]);
    let truth = ["-t", "2", "--inject-truth", "truth.tsv.gz"];
    diagnose(root, "injected", &truth);
    for (name, option) in [("enlarged", "enlarge_budget"), ("injected", "inject_truth")] {
        let run = root.join(name);
        let summary = summary(&run);
        for key in ["enlarge_budget", "inject_truth"] {
            assert_eq!(summary["options"][key], key == option);
        }
        assert_eq!(call_totals(&run), coverage(&run));
    }
    let injected = |run: &str| {
        let trace = trace(&root.join(run));
        let anchors = trace
            .iter()
            .flat_map(|f| f["mapping"]["anchors"].as_array().unwrap().clone());
        anchors.filter(|a| a["origin"] == "injected").count()
    };
    assert_eq!(injected("enlarged"), 0);
    assert!(injected("injected") > 0);
}
