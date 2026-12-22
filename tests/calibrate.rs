//! Calibrate measures the public workflow on exactly the same prefix.
use serde_json::Value;
use std::{collections::BTreeMap, fs, path::Path, process::Command};

fn run(args: &[&str]) -> String {
    let output = Command::new(env!("CARGO_BIN_EXE_citlali"))
        .args(args)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(output.stdout.is_empty());
    String::from_utf8(output.stderr).unwrap()
}
fn s(path: &Path) -> &str {
    path.to_str().unwrap()
}
fn json(path: &Path) -> Value {
    serde_json::from_slice(&fs::read(path).unwrap()).unwrap()
}

#[test]
fn measured_conditions_match_independent_runs_and_do_not_consume_the_next_pair() {
    let root = tempfile::tempdir().unwrap();
    let root = root.path();
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/paired-workflows");
    let reference = root.join("ref");
    run(&[
        "prepare",
        s(&fixture.join("reference.fa")),
        "-o",
        s(&reference),
        "-t",
        "1",
        "-m",
        "256MiB",
    ]);
    let inputs = [root.join("source1"), root.join("source2")];
    let clean = [root.join("prefix1"), root.join("prefix2")];
    for (i, suffix) in ["R1", "R2"].into_iter().enumerate() {
        let original = fs::read_to_string(fixture.join(format!("wgbs_{suffix}.fastq"))).unwrap();
        fs::write(&clean[i], &original).unwrap();
        fs::write(
            &inputs[i],
            format!("{original}this malformed record is outside the prefix\n"),
        )
        .unwrap();
    }
    let cases = root.join("cases.tsv");
    fs::write(
        &cases,
        "name\ttrim\tignore\ttrim-3p\tignore-3p\njoint\t0,2\t1,0\t0,2\t0,1\n",
    )
    .unwrap();
    let mut outputs = vec![];
    for (threads, memory) in [("1", "96MiB"), ("2", "256MiB")] {
        let out = root.join(format!("screen-{threads}"));
        let status = run(&[
            "calibrate",
            "meth",
            "-r",
            s(&reference),
            "-1",
            s(&inputs[0]),
            "-2",
            s(&inputs[1]),
            "-d",
            "directional",
            "-o",
            s(&out),
            "-t",
            threads,
            "-m",
            memory,
            "--pairs",
            "2",
            "--max-mate-gap",
            "1450",
            "--trim",
            "1,0",
            "--ends",
            "r2-3p",
            "--trim-range",
            "0:1:1",
            "--ignore-range",
            "0:1:1",
            "--cases",
            s(&cases),
        ]);
        let report = out.join("calibrate.html");
        assert!(status.contains(&format!("citlali: wrote {}\n", report.display())));
        outputs.push(out);
    }
    let mut checked = 0;
    for f in fs::read_dir(&outputs[0]).unwrap() {
        let f = f.unwrap();
        let n = f.file_name();
        assert_eq!(
            fs::read(f.path()).unwrap(),
            fs::read(outputs[1].join(n)).unwrap()
        );
    }
    let text = fs::read_to_string(outputs[0].join("calibrate.tsv")).unwrap();
    let mut lines = text.lines();
    let keys: Vec<_> = lines.next().unwrap().split('\t').collect();
    for line in lines {
        let fields: BTreeMap<_, _> = keys.iter().copied().zip(line.split('\t')).collect();
        let argv: Vec<String> = serde_json::from_str(fields["run_argv_json"]).unwrap();
        let dest = root.join(format!("exact-{checked}"));
        let args: Vec<&str> = argv
            .iter()
            .skip(1)
            .map(|x| match x.as_str() {
                "REF" => s(&reference),
                "R1" => s(&clean[0]),
                "R2" => s(&clean[1]),
                "OUT" => s(&dest),
                s => s,
            })
            .chain([
                "-e",
                "coverage",
                "--no-fragments",
                "-t",
                "1",
                "-m",
                "256MiB",
            ])
            .collect();
        run(&args);
        let measured = json(&dest.join("citlali.json"));
        assert_eq!(measured["mapping_summary"]["max_mate_gap"], 1450);
        assert_eq!(
            fields["mapped_pairs"].parse::<u64>().unwrap(),
            measured["mapping_summary"]["mapped"].as_u64().unwrap()
        );
        let cg = &measured["execution_summary"]["methylation_details"]["context_calls"]["cg"];
        for (table, field) in [
            ("cpg_m", "methylated"),
            ("cpg_u", "unmethylated"),
            ("cpg_no_call", "no_call"),
            ("cpg_sites", "callable_sites"),
        ] {
            assert_eq!(
                fields[table].parse::<u64>().unwrap(),
                cg[field].as_u64().unwrap(),
                "{} {field}",
                fields["condition"]
            );
        }
        checked += 1;
    }
    assert_eq!(checked, 5);
    assert!(!outputs[0].join("mapping.citlali-fragments").exists());
}

#[test]
fn prefix_identifier_tracks_consumed_mates_fields_and_pair_order() {
    use std::io::Write;

    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/paired-workflows");
    let reference = root.join("ref");
    run(&[
        "prepare",
        s(&fixture.join("reference.fa")),
        "-i",
        "meth",
        "-o",
        s(&reference),
        "-t",
        "1",
        "-m",
        "256MiB",
    ]);
    let payload = ["R1", "R2"].map(|role| {
        let reads = fs::read_to_string(fixture.join(format!("wgbs_{role}.fastq"))).unwrap();
        let lines: Vec<_> = reads.lines().collect();
        std::array::from_fn::<_, 2, _>(|i| {
            let r = &lines[i * 4..i * 4 + 4];
            format!(
                "{}\n{}\n+\n{}\n",
                r[0].split_whitespace().next().unwrap(),
                r[1],
                r[3]
            )
        })
    });
    let whole = payload.each_ref().map(|p| p.concat());
    let identify = |label: &str, reads: [&str; 2], compressed: bool, limit: &str| {
        let paths = [1, 2].map(|mate| root.join(format!("{label}-{mate}")));
        for (path, reads) in paths.iter().zip(reads) {
            if compressed {
                let mut gz = flate2::write::GzEncoder::new(
                    fs::File::create(path).unwrap(),
                    flate2::Compression::default(),
                );
                gz.write_all(reads.as_bytes()).unwrap();
                gz.finish().unwrap();
            } else {
                fs::write(path, reads).unwrap();
            }
        }
        let out = root.join(label);
        run(&[
            "calibrate",
            "meth",
            "-r",
            s(&reference),
            "-1",
            s(&paths[0]),
            "-2",
            s(&paths[1]),
            "-d",
            "directional",
            "-o",
            s(&out),
            "-t",
            "1",
            "-m",
            "96MiB",
            "--pairs",
            limit,
            "--ends",
            "r1-5p",
            "--trim-range",
            "0:0:1",
            "--ignore-range",
            "0:0:1",
        ]);
        let meta = fs::read_to_string(out.join("calibrate-metadata.tsv")).unwrap();
        let keys: BTreeMap<_, _> = meta
            .lines()
            .skip(1)
            .map(|l| l.split_once('\t').unwrap())
            .collect();
        let id: String = serde_json::from_str(keys["prefix_id"]).unwrap();
        assert_eq!(keys["prefix_requested_pairs"], limit);
        assert!(id.len() == 64 && id.bytes().all(|b| b.is_ascii_hexdigit()));
        let html = fs::read_to_string(out.join("calibrate.html")).unwrap();
        assert!(html.contains(&id));
        assert!(!html.contains(s(root)));
        assert!(!meta.contains(s(root)));
        assert!(!html.contains("wgbs_fragment"));
        assert!(!meta.contains("wgbs_fragment"));
        (id, keys["prefix_observed_pairs"].parse::<u64>().unwrap())
    };

    let expected = identify("plain", whole.each_ref().map(String::as_str), false, "2");
    assert_eq!(
        expected,
        (
            "e598809b460edbabaad9ee8a0dbe945188b2ea48c97d66dd3a6904171255c67a".to_owned(),
            2
        ),
    );
    assert_eq!(
        expected,
        identify("gzip", whole.each_ref().map(String::as_str), true, "5")
    );
    let tails = whole.each_ref().map(|p| format!("{p}unparsed tail\n"));
    assert_eq!(
        expected,
        identify("tail", tails.each_ref().map(String::as_str), false, "2")
    );
    let reversed = payload.each_ref().map(|p| format!("{}{}", p[1], p[0]));
    assert_ne!(
        expected,
        identify(
            "reversed",
            reversed.each_ref().map(String::as_str),
            false,
            "2"
        )
    );
    assert_ne!(
        expected,
        identify("swapped", [&whole[1], &whole[0]], false, "2")
    );
    let changed = whole[0].replacen("IIII", "HIII", 1);
    assert_ne!(
        expected,
        identify("quality", [&changed, &whole[1]], false, "2")
    );
    let changed = whole[0].replacen("TTGT", "ATGT", 1);
    assert_ne!(
        expected,
        identify("sequence", [&changed, &whole[1]], false, "2")
    );
    let empty = identify("empty", ["", ""], false, "4");
    assert_eq!(empty.1, 0);
    assert_eq!(empty, identify("empty-gzip", ["", ""], true, "2"));
}
