//! The benchmark trace must describe the production result, not a second one.
#![cfg(feature = "diagnostics")]
#[path = "support/bam.rs"]
mod bam;
#[path = "support/cli.rs"]
mod cli;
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

fn prepare_index(root: &Path, args: &[&str]) {
    let output = cli::prepare_command(Path::new("ref.fa"), Path::new("ref"))
        .current_dir(root)
        .args(args)
        .output()
        .unwrap();
    cli::assert_success(&output);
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
        // A retained ambiguity sends this direct overlap to the general search.
        if i == 5 {
            fragment[10] = b'N';
        }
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
    prepare_index(root, &["-m", "512MiB", "-t", "2"]);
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
        let state = match f[6] {
            "M" => 0,
            "U" => 1,
            other => panic!("unexpected methylation state {other}"),
        };
        sites.entry(site).or_default()[state] += 1;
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

// The archive has no tie flag without a placement. The trace still has
// the measured competitors, including their individual scores.
fn assert_unplaced_tie(fragment: &Value) {
    let report = &fragment["report"];
    assert_eq!(report["mapped"], false);
    assert_eq!(report["equal_best_distinct_identity"], false);
    assert_eq!(report["segments"], serde_json::json!([]));
    assert_eq!(report["transitions"], serde_json::json!([]));
    let evidence = &report["mapq_evidence"];
    let best = evidence["best_score"].as_i64().unwrap();
    assert_eq!(evidence["best_competitor_score"], best);
    let witnesses = fragment["mapping"]["placement"]["witnesses"]
        .as_array()
        .unwrap();
    assert_eq!(
        witnesses.len() as u64,
        evidence["observed_competitors"].as_u64().unwrap() + 1
    );
    assert_eq!(witnesses[0]["score"], best);
    assert!(witnesses[1..]
        .iter()
        .any(|w| w["score"] == best && w["components"] != witnesses[0]["components"]));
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
    run(cli::binary(), root, &args);
    diagnose(root, "one", &["-t", "1"]);
    diagnose(root, "many", &["-t", "4"]);

    let [production, one, many] = ["production", "one", "many"].map(|name| root.join(name));
    // Each invocation contributes its own @PG command line to the BAM.
    let expected_bam = bam::content(&production.join("alignments.bam"));
    for run in [&one, &many] {
        assert_eq!(expected_bam, bam::content(&run.join("alignments.bam")));
    }
    for name in ["mapping.citlali-fragments", "methylation.cov.gz"] {
        let expected = fs::read(production.join(name)).unwrap();
        for run in [&one, &many] {
            assert!(
                expected == fs::read(run.join(name)).unwrap(),
                "{run:?}/{name}"
            );
        }
    }
    for name in [
        "stage_trace.jsonl.gz",
        "molecule_cpg_calls.tsv.gz",
        "summary.json",
    ] {
        let expected = fs::read(one.join(name)).unwrap();
        assert!(expected == fs::read(many.join(name)).unwrap(), "{name}");
    }

    let report: Value =
        serde_json::from_slice(&fs::read(production.join("citlali.json")).unwrap()).unwrap();
    assert_eq!(
        report["mapping_summary"]["adapter_selection"]["kit"],
        "truseq"
    );
    let physical = &report["mapping_summary"]["counts"]["physical"];
    let classified: u64 = [
        "direct_overlap_resolved",
        "adapter_resolved",
        "reference_resolved",
        "unresolved_pairs",
    ]
    .map(|key| physical[key].as_u64().unwrap())
    .iter()
    .sum();
    assert_eq!(classified, 75);

    let calls = call_totals(&one);
    assert!(calls.values().flatten().sum::<u64>() > 100);
    assert_eq!(calls, coverage(&one));
    let summary = summary(&one);
    let mu = [0, 1].map(|state| calls.values().map(|counts| counts[state]).sum::<u64>());
    assert_eq!(summary["cpg_calls"]["calls"], mu.iter().sum::<u64>());
    assert_eq!(
        summary["cov_gz_parity"],
        serde_json::json!({
            "identical": true, "mismatched_sites": 0, "sites": calls.len(),
            "coverage_mu": mu, "molecule_calls_mu": mu,
        })
    );
    assert_eq!(summary["fragment_counts"]["injected_anchors"], 0);

    let trace = trace(&one);
    assert_eq!(trace.len(), 75);
    for fragment in &trace {
        let mapping = &fragment["mapping"];
        let placement = &mapping["placement"];
        assert!(mapping["primary_words"]["words"].as_u64().unwrap() > 0);
        assert!(!mapping["anchors"].as_array().unwrap().is_empty());
        assert!(!placement["witnesses"].as_array().unwrap().is_empty());
        let sources = fragment["report"]["segments"].as_array().unwrap();
        assert!(sources.iter().all(|source| source["mapq"].is_u64()));
        // The trace keeps the evidence that the fragment file leaves out.
        let report = &fragment["report"];
        let fields = ["observed_competitors", "physical_atoms", "aligned_atoms"];
        let complete = |evidence: &Value| {
            evidence["best_score"].is_i64() && fields.iter().all(|&key| evidence[key].is_u64())
        };
        assert!(sources.iter().all(|source| complete(&source["evidence"])));
        for source in sources {
            let evidence = &source["evidence"];
            assert_eq!(
                evidence["support_cap"],
                evidence["aligned_atoms"].as_u64().unwrap().min(60)
            );
        }
        if report["mapped"] == true {
            assert!(complete(&report["mapq_evidence"]));
            assert!(report["mapq_evidence"]["physical_atoms"].as_u64().unwrap() > 0);
            let transitions = report["transitions"].as_array().unwrap();
            assert_eq!(transitions.len(), sources.len() - 1);
        } else {
            assert!(complete(&report["mapq_evidence"]));
            assert_unplaced_tie(fragment);
        }
        assert!(fragment["quantification"]["route"].is_string());
    }
    let some = |test: &dyn Fn(&Value) -> bool| trace.iter().any(test);
    let mut remerged = 0;
    for fragment in &trace {
        let report = &fragment["report"];
        if let Some(mapped) = report["mapq_evidence"].as_object() {
            let witnesses = fragment["mapping"]["placement"]["witnesses"]
                .as_array()
                .unwrap();
            assert_eq!(witnesses[0]["score"], mapped["best_score"]);
            assert_eq!(
                witnesses.len() as u64,
                mapped["observed_competitors"].as_u64().unwrap() + 1
            );
        }
        if report["physical_resolution"] == "reference_supported" {
            remerged += 1;
            let relation = format!("overlap:{}", report["fragment_length"]);
            let placement = &fragment["mapping"]["placement"];
            assert_eq!(placement["selected_relation"], relation);
            assert_eq!(placement["witnesses"][0]["relation"], relation);
        }
    }
    assert!(remerged > 0);
    assert!(some(&|f| f["quantification"]["duplicate_of"].is_u64()));
    assert!(some(&|f| f["report"]["mapped"] == false));
    assert!(some(
        &|f| f["report"]["physical_resolution"] == "adapter_supported"
    ));
    assert!(some(
        &|f| f["report"]["physical_resolution"] == "direct_overlap"
    ));
    // Even an unambiguous physical overlap can have two genomic origins.
    assert!(some(&|f| {
        !f["mapping"]["placement"].is_null()
            && f["report"]["physical_resolution"] == "direct_overlap"
            && f["report"]["mapped"] == false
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

#[test]
fn only_observed_competitors_set_the_margin_even_on_repetitive_reads() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let unique = bases(2873311, 60);
    // Use repeats with actual centered syncmers. A pure AC tract has
    // none, so it cannot test how measured alternatives affect MAPQ.
    let periodic = b"ACGTGCAATTGC".repeat(6);
    let crowded = bases(193, 80);
    let mut reference = [
        bases(31, 120),
        unique.clone(),
        bases(50, 120),
        periodic.clone(),
    ]
    .concat();
    for i in 0..800 {
        reference.extend(bases(1100 + i, 60));
        reference.extend(&crowded);
    }
    let mut fasta = b">chrA\n".to_vec();
    fasta.extend(&reference);
    fasta.push(b'\n');
    fs::write(root.join("ref.fa"), fasta).unwrap();
    let mut reads = String::new();
    for (name, read) in [
        ("unique", &unique),
        ("periodic", &periodic),
        ("crowded", &crowded),
    ] {
        reads += &format!(
            "@{name}\n{}\n+\n{}\n",
            std::str::from_utf8(read).unwrap(),
            "I".repeat(read.len())
        );
    }
    fs::write(root.join("reads.fq"), reads).unwrap();
    prepare_index(root, &["--indexes", "dna"]);
    run(
        env!("CARGO_BIN_EXE_citlali-bench-diag"),
        root,
        &[
            "--mode", "dna", "-r", "ref", "-1", "reads.fq", "-t", "1", "-o", "trace",
        ],
    );
    let fragments = trace(&root.join("trace"));
    let count = |directory: &str| {
        let report: Value =
            serde_json::from_slice(&fs::read(root.join(directory).join("citlali.json")).unwrap())
                .unwrap();
        let counts = &report["mapping_summary"]["counts"];
        assert!(counts.get("search").is_none());
        counts["search_limited"].as_u64().unwrap()
    };
    let limited = fragments
        .iter()
        .filter(|f| f["report"]["search_limited"] == true)
        .count() as u64;
    assert!(limited > 0 && limited < fragments.len() as u64);
    assert_eq!(count("trace"), limited);
    run(
        cli::binary(),
        root,
        &[
            "export",
            "trace/mapping.citlali-fragments",
            "-r",
            "ref",
            "-o",
            "export",
        ],
    );
    assert_eq!(count("export"), limited);
    let [unique, periodic, crowded] = fragments.as_slice() else {
        panic!("three test fragments")
    };
    for f in [unique, periodic] {
        let source = &f["report"]["segments"][0];
        let evidence = &source["evidence"];
        assert_ne!(f["report"]["equal_best_distinct_identity"], true);
        // The periodic tract occurs once. Its period alone cannot impose a MAPQ cap.
        let support = evidence["support_cap"].as_u64().unwrap();
        let expected = evidence["best_competitor_score"]
            .as_i64()
            .map_or(support, |runner| {
                let delta = evidence["best_score"].as_i64().unwrap() - runner;
                ((delta as u64 * 4343) / (1000 << 32)).clamp(1, support)
            });
        assert_eq!(source["mapq"], expected, "{evidence}");
    }
    let report = &crowded["report"];
    assert_eq!(report["search_limited"], true);
    assert_unplaced_tie(crowded);
}

#[test]
fn repeated_mate_placements_reach_the_anchor_budget() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let fragment = bases(237, 240);
    let mut reference = Vec::new();
    for i in 0..144 {
        writeln!(reference, ">copy{i}").unwrap();
        reference.extend(bases(100 + i, 32));
        reference.extend(&fragment);
        reference.extend(bases(200 + i, 32));
        reference.push(b'\n');
    }
    fs::write(root.join("ref.fa"), reference).unwrap();
    // Short mates exercise discovery even when the copies tie perfectly.
    for (mate, seq) in [
        fragment[..49].to_vec(),
        sequence::reverse_complement(&fragment[191..]),
    ]
    .iter()
    .enumerate()
    {
        let name = format!("r{}.fq", mate + 1);
        let read = std::str::from_utf8(seq).unwrap();
        fs::write(
            root.join(name),
            format!("@p\n{read}\n+\n{}\n", "I".repeat(read.len())),
        )
        .unwrap();
    }
    prepare_index(root, &["-i", "dna"]);
    run(
        env!("CARGO_BIN_EXE_citlali-bench-diag"),
        root,
        &[
            "--mode", "dna", "-r", "ref", "-1", "r1.fq", "-2", "r2.fq", "-o", "trace", "-t", "1",
        ],
    );
    let output = root.join("trace");
    let observed = trace(&output);
    assert_eq!(observed[0]["mapping"]["anchor_budget_reached"], true);
    assert_eq!(observed[0]["mapping"]["seed_limit_reached"], false);
    assert_eq!(observed[0]["report"]["search_limited"], true);
    assert_eq!(
        summary(&output)["fragment_counts"]["limited_by_anchor_budget"],
        1
    );
    run(
        env!("CARGO_BIN_EXE_citlali-bench-diag"),
        root,
        &[
            "--mode",
            "dna",
            "-r",
            "ref",
            "-1",
            "r1.fq",
            "-2",
            "r2.fq",
            "-o",
            "enlarged",
            "-t",
            "1",
            "--enlarge-budget",
        ],
    );
    let enlarged = trace(&root.join("enlarged"));
    let witnesses = |f: &Value| {
        f["mapping"]["placement"]["witnesses"]
            .as_array()
            .unwrap()
            .len()
    };
    assert!(witnesses(&observed[0]) > 1);
    assert!(witnesses(&enlarged[0]) > witnesses(&observed[0]));
    for (dir, records) in [("trace", observed), ("enlarged", enlarged)] {
        assert_eq!(records.len(), 1);
        assert_unplaced_tie(&records[0]);
        for read in bam::pair(&root.join(dir).join("alignments.bam")) {
            assert!(read.flags().is_unmapped());
            assert!(read.cigar().is_empty());
        }
    }
}

#[test]
fn injected_diagonal_is_scored_for_a_read_shorter_than_an_index_key() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    fs::write(root.join("ref.fa"), ">chrA\nAAAAAGTACGTTACCGTTAAGGGGG\n").unwrap();
    fs::write(
        root.join("read.fq"),
        concat!(
            "@short\nGTACGTTACCGTTAAG\n+\nIIIIIIIIIIIIIIII\n",
            "@unknown-tail\nGTACGTTACCGTTAAG\n+\nIIIIIIIIIIIIIIII\n",
        ),
    )
    .unwrap();
    let file = fs::File::create(root.join("truth.tsv.gz")).unwrap();
    let mut table = flate2::write::GzEncoder::new(file, flate2::Compression::fast());
    writeln!(
        table,
        "read_name\ttrue_fragment_len\tsegments\nshort\t16\tchrA:5-21:+:C2T:16=\n\
         unknown-tail\t17\tchrA:5-21:+:C2T:16=;missing:0-1:+:C2T:1="
    )
    .unwrap();
    table.finish().unwrap();
    prepare_index(root, &["-i", "meth"]);
    for injected in [false, true] {
        let out = if injected { "injected" } else { "ordinary" };
        let mut args = vec![
            "--mode",
            "directional",
            "-r",
            "ref",
            "-1",
            "read.fq",
            "-o",
            out,
            "-t",
            "1",
        ];
        if injected {
            args.extend(["--inject-truth", "truth.tsv.gz"]);
        }
        run(env!("CARGO_BIN_EXE_citlali-bench-diag"), root, &args);
        let trace = trace(&root.join(out));
        assert_eq!(trace.len(), 2);
        // A missing contig invalidates even the known, observable prefix.
        assert_eq!(trace[1]["name"], "unknown-tail");
        assert_eq!(trace[1]["report"]["mapped"], false);
        let report = &trace[0]["report"];
        assert_eq!(report["mapped"], injected);
        if injected {
            let segment = &report["segments"][0];
            assert_eq!(segment["start"], 5);
            assert_eq!(segment["end"], 21);
            assert_eq!(segment["mapq"], 16);
            assert_eq!(trace[0]["mapping"]["anchors"][0]["origin"], "injected");
        }
        assert!(coverage(&root.join(out)).is_empty());
    }
}

#[test]
fn state_dependent_masks_count_only_retention_sensitive_ties() {
    let mut retained = bases(25211, READ);
    retained[42..44].copy_from_slice(b"CG");
    let mut rival = retained.clone();
    rival[42] = b'T';
    let text = |s: &[u8]| String::from_utf8(s.to_vec()).unwrap();
    let copies = [text(&retained), text(&rival)];
    let converted = text(&retained).replace('C', "T");
    let mut observed = converted.clone().into_bytes();
    observed[42] = b'C';
    let quality = "I".repeat(READ);
    for (a, b, expected) in [(0, 1, READ), (1, 0, READ), (0, 0, 0)] {
        let temp = tempfile::tempdir().unwrap();
        let root = temp.path();
        fs::write(
            root.join("ref.fa"),
            format!(">a\n{}\n>b\n{}\n", copies[a], copies[b]),
        )
        .unwrap();
        fs::write(
            root.join("reads.fq"),
            format!(
                "@retained\n{}\n+\n{quality}\n@converted\n{converted}\n+\n{quality}\n",
                text(&observed)
            ),
        )
        .unwrap();
        prepare_index(root, &["-i", "meth"]);
        run(
            env!("CARGO_BIN_EXE_citlali-bench-diag"),
            root,
            &[
                "--mode",
                "directional",
                "-r",
                "ref",
                "-1",
                "reads.fq",
                "-o",
                "out",
                "-t",
                "1",
            ],
        );
        let output = root.join("out");
        let fragments = trace(&output);
        assert_eq!(fragments.len(), 2);
        for (f, count) in fragments.iter().zip([expected, 0]) {
            assert_unplaced_tie(f);
            assert_eq!(f["mapping"]["masked_atoms"]["state_dependent"], count);
        }
        assert!(coverage(&output).is_empty());
    }
}

#[test]
fn tied_mate_keeps_fragment_competition_and_only_the_fixed_source_evidence() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let fixture = include_str!("fixtures/tied-mate-methylation.fa");
    let core = |i| &fixture.lines().nth(i).unwrap()[50..175];
    let (fixed, cpg, tpg) = (core(7), core(9), core(11));
    fs::write(
        root.join("ref.fa"),
        format!(">fixed\n{fixed}\n>a\n{cpg}\n>b\n{tpg}\n"),
    )
    .unwrap();
    prepare_index(root, &["-i", "meth"]);
    let quality = "I".repeat(fixed.len());
    let mut reads = [String::new(), String::new()];
    for (label, copy) in [("m", cpg), ("u", tpg)] {
        let mate = sequence::reverse_complement(copy.as_bytes());
        let mate = std::str::from_utf8(&mate).unwrap();
        for (fq, seq) in reads.iter_mut().zip([fixed, mate]) {
            *fq += &format!("@{label}\n{seq}\n+\n{quality}\n");
        }
    }
    for (name, fq) in ["r1.fq", "r2.fq"].into_iter().zip(reads) {
        fs::write(root.join(name), fq).unwrap();
    }
    diagnose(root, "trace", &["-t", "1"]);
    let fragments = trace(&root.join("trace"));
    assert_eq!(fragments.len(), 2);
    for fragment in &fragments {
        let report = &fragment["report"];
        assert_eq!(report["mapped"], true);
        assert_eq!(report["equal_best_distinct_identity"], true);
        assert_eq!(report["transitions"], serde_json::json!([]));
        let evidence = &report["mapq_evidence"];
        let score = evidence["best_score"].as_i64().unwrap();
        assert_eq!(evidence["best_competitor_score"], score);
        let witnesses = fragment["mapping"]["placement"]["witnesses"]
            .as_array()
            .unwrap();
        for contig in ["a", "b"] {
            assert!(witnesses.iter().any(|w| w["score"] == score
                && w["components"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .any(|c| c["contig"] == contig)));
        }
        let [source] = report["segments"].as_array().unwrap().as_slice() else {
            panic!("only the fixed source should be reported")
        };
        assert_eq!(source["contig"], "fixed");
        assert!(source["mapq"].as_u64().unwrap() >= 20);
        assert_eq!(source["evidence"]["aligned_atoms"], fixed.len());
        assert_eq!(source["evidence"]["best_score"], score);
        assert_ne!(source["evidence"]["best_competitor_score"], score);
    }
    assert_eq!(fragments[0]["report"], fragments[1]["report"]);
}
