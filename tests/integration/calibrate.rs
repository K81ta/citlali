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
fn default_screen_maps_once_at_the_supplied_trim_and_cases_can_add_placements() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/paired-workflows");
    let reference = root.join("ref");
    let r1 = fixture.join("wgbs_R1.fastq");
    let r2 = fixture.join("wgbs_R2.fastq");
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
    let screen = |label: &str, paired, extra: &[&str]| {
        let out = root.join(label);
        let mut args = vec![
            "calibrate",
            "meth",
            "-r",
            s(&reference),
            "-1",
            s(&r1),
            "-d",
            "directional",
            "-o",
            s(&out),
            "-t",
            "1",
            "-m",
            "256MiB",
        ];
        if paired {
            args.extend(["-2", s(&r2), "--trim", "1,2", "--trim-3p", "3,4"]);
        } else {
            args.extend(["--trim", "1", "--trim-3p", "3"]);
        }
        args.extend_from_slice(extra);
        run(&args);
        out
    };

    for (label, paired, trim) in [
        ("paired", true, ["1", "2", "3", "4"]),
        ("single", false, ["1", "0", "3", "0"]),
    ] {
        let out = screen(label, paired, &["--ignore", "1"]);
        let metadata = fs::read_to_string(out.join("calibrate-metadata.tsv")).unwrap();
        let unit = if paired { "pairs" } else { "reads" };
        for (key, value) in [
            (format!("prefix_requested_{unit}"), "40000"),
            (format!("prefix_observed_{unit}"), "2"),
            ("unique_placements".to_owned(), "1"),
            ("unique_conditions".to_owned(), "1"),
        ] {
            assert!(metadata
                .lines()
                .any(|line| line == format!("{key}\t{value}")));
        }
        let placements = fs::read_to_string(out.join("calibrate-placements.tsv")).unwrap();
        assert_eq!(placements.lines().count(), 2);
        let row: Vec<_> = placements.lines().nth(1).unwrap().split('\t').collect();
        assert_eq!(
            row[6].parse::<u64>().unwrap(),
            row[9..]
                .iter()
                .map(|n| n.parse::<u64>().unwrap())
                .sum::<u64>()
        );
        assert!(metadata.contains("directionality\t"));
        assert!(metadata.contains("adapter_kit\t"));
        assert_eq!(
            placements
                .lines()
                .nth(1)
                .unwrap()
                .split('\t')
                .skip(1)
                .take(4)
                .collect::<Vec<_>>(),
            trim,
        );

        let mut files: Vec<_> = fs::read_dir(&out)
            .unwrap()
            .map(|entry| entry.unwrap().file_name())
            .collect();
        files.sort();
        assert_eq!(
            files,
            [
                "calibrate-cycles.tsv",
                "calibrate-distributions.tsv",
                "calibrate-metadata.tsv",
                "calibrate-placements.tsv",
                "calibrate.html",
                "calibrate.tsv",
            ]
            .map(std::ffi::OsString::from)
        );
        let settings = fs::read_to_string(out.join("calibrate.tsv")).unwrap();
        let setting = settings
            .lines()
            .nth(1)
            .unwrap()
            .split('\t')
            .collect::<Vec<_>>();
        assert_eq!(
            &setting[7..11],
            if paired {
                &["1", "1", "0", "0"]
            } else {
                &["1", "0", "0", "0"]
            }
        );
        let html = fs::read_to_string(out.join("calibrate.html")).unwrap();
        assert!(html.contains("<h2>End Diagnostics</h2>"));
        assert!(html.contains("<h2>Bisulfite Strand Balance</h2>"));
        assert!(!html.contains("<h2>Measured Effect of Trimming</h2>"));
        assert!(html.contains(r#"href="calibrate-cycles.tsv""#));
        assert!(!html.contains(r#"href="calibrate-changes.tsv""#));
        let data: Value = serde_json::from_str(
            html.split_once(r#"id="citlali-report-data">"#)
                .unwrap()
                .1
                .split_once("</script>")
                .unwrap()
                .0,
        )
        .unwrap();
        assert_eq!(data["paired"], paired);
        assert_eq!(data["placements"].as_array().unwrap().len(), 1);
        let counts = &data["placements"][0]["diagnostics"]["bisulfite_strands"];
        for (key, n) in ["ot", "ctot", "ctob", "ob", "unclassified"]
            .into_iter()
            .zip(&row[9..])
        {
            assert_eq!(counts[key], n.parse::<u64>().unwrap());
        }
    }

    let trim = screen(
        "trim-only",
        true,
        &[
            "--ends",
            "r2-5p",
            "--trim-range",
            "0:2:2",
            "--ignore",
            "4,2",
            "--ignore-3p",
            "1,0",
        ],
    );
    let settings = fs::read_to_string(trim.join("calibrate.tsv")).unwrap();
    let measured = settings.lines().skip(1).collect::<Vec<_>>();
    assert_eq!(measured.len(), 2);
    for row in measured {
        assert_eq!(
            &row.split('\t').collect::<Vec<_>>()[7..11],
            &["4", "2", "1", "0"]
        );
    }
    let sweep = fs::read_to_string(trim.join("calibrate-sweep.tsv")).unwrap();
    assert_eq!(
        sweep.lines().skip(1).collect::<Vec<_>>(),
        ["r2-5p\t0\t0", "r2-5p\t2\t1"]
    );

    let html = fs::read_to_string(trim.join("calibrate.html")).unwrap();
    assert!(html.contains("<h2>Measured Effect of Trimming</h2>"));
    assert!(html.contains(r#"href="calibrate-sweep.tsv""#));
    assert!(html.contains(r#"href="calibrate-changes.tsv""#));
    assert!(!trim.join("calibrate-comparison.svg").exists());
    assert!(!trim.join("calibrate-diagnostic.svg").exists());
    let changes = fs::read_to_string(trim.join("calibrate-changes.tsv")).unwrap();
    assert!(changes.contains("\tr2-5p\tfrom_zero\t"));
    let assert_edges = |out: &Path, expected: &[&str]| {
        let file = fs::read_to_string(out.join("calibrate-changes.tsv")).unwrap();
        let edges: Vec<_> = file
            .lines()
            .skip(1)
            .map(|line| line.split('\t').take(4).collect::<Vec<_>>().join("\t"))
            .collect();
        assert_eq!(edges, expected);
    };
    let coarse = screen(
        "coarse-trim",
        true,
        &["--ends", "r2-5p", "--trim-range", "0:10:5"],
    );
    assert_edges(
        &coarse,
        &[
            "0\t1\tr2-5p\tfrom_zero",
            "0\t2\tr2-5p\tfrom_zero",
            "1\t2\tr2-5p\tadjacent",
        ],
    );
    let no_zero = screen(
        "nonzero-trim",
        false,
        &["--ends", "r1-3p", "--trim-range", "6:12:3"],
    );
    assert_edges(
        &no_zero,
        &["0\t1\tr1-3p\tadjacent", "1\t2\tr1-3p\tadjacent"],
    );
    let html = fs::read_to_string(no_zero.join("calibrate.html")).unwrap();
    assert!(html.contains("<h2>Measured Effect of Trimming</h2>"));
    assert!(!html.contains(r#""kind":"from_zero""#));
    let point = screen(
        "one-trim-point",
        false,
        &["--ends", "r1-3p", "--trim-range", "3:3:1"],
    );
    assert!(point.join("calibrate-sweep.tsv").exists());
    assert!(!point.join("calibrate-comparison.svg").exists());
    assert!(!point.join("calibrate-changes.tsv").exists());

    let bad = Command::new(env!("CARGO_BIN_EXE_citlali"))
        .args([
            "calibrate",
            "meth",
            "-r",
            s(&reference),
            "-1",
            s(&r1),
            "-2",
            s(&r2),
            "-d",
            "directional",
            "-o",
            s(&root.join("ends-without-range")),
            "--ends",
            "r2-5p",
        ])
        .output()
        .unwrap();
    assert!(!bad.status.success());
    assert!(String::from_utf8_lossy(&bad.stderr).contains("--ends requires --trim-range"));

    let removed = Command::new(env!("CARGO_BIN_EXE_citlali"))
        .args(["calibrate", "meth", "--ignore-range", "0:5:1"])
        .output()
        .unwrap();
    assert!(!removed.status.success());
    assert!(
        String::from_utf8_lossy(&removed.stderr).contains("unexpected argument '--ignore-range'")
    );

    let cases = root.join("cases.tsv");
    fs::write(
        &cases,
        concat!(
            "name\ttrim\tignore\ttrim-3p\tignore-3p\n",
            "baseline\t\t\t\t\n",
            "joint\t0,2\t1,0\t3,5\t0,2\n",
        ),
    )
    .unwrap();
    let out = screen(
        "cases",
        true,
        &[
            "--pairs",
            "1",
            "--ends",
            "r2-3p",
            "--trim-range",
            "4:5:1",
            "--cases",
            s(&cases),
        ],
    );
    let named_only = screen("named-only", true, &["--pairs", "1", "--cases", s(&cases)]);
    let named_metadata = fs::read_to_string(named_only.join("calibrate-metadata.tsv")).unwrap();
    assert!(named_metadata.contains("unique_placements\t2\n"));
    assert!(named_metadata.contains("unique_conditions\t2\n"));
    let named_changes = fs::read_to_string(named_only.join("calibrate-changes.tsv")).unwrap();
    assert_eq!(named_changes.lines().count(), 2);
    assert!(!named_only.join("calibrate-sweep.tsv").exists());
    assert!(!named_only.join("calibrate-comparison.svg").exists());
    assert!(fs::read_to_string(named_only.join("calibrate.html"))
        .unwrap()
        .contains("Compare Settings &amp; Production Command"));
    assert!(named_changes
        .lines()
        .nth(1)
        .unwrap()
        .contains("\tcase\tcase\t"));

    let metadata = fs::read_to_string(out.join("calibrate-metadata.tsv")).unwrap();
    assert!(metadata.contains("prefix_requested_pairs\t1\n"));
    assert!(metadata.contains("prefix_observed_pairs\t1\n"));
    assert!(metadata.contains("unique_placements\t3\n"));
    assert!(metadata.contains("unique_conditions\t3\n"));
    let settings = fs::read_to_string(out.join("calibrate.tsv")).unwrap();
    for row in [
        "\t[\"baseline\"]\t1\t2\t3\t4\t",
        "\t[\"joint\"]\t0\t2\t3\t5\t1\t0\t0\t2\t",
    ] {
        assert!(settings.contains(row));
    }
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
            "--end-3p",
            "fragment",
            "--ends",
            "r2-3p",
            "--trim-range",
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
    let metadata = fs::read_to_string(outputs[0].join("calibrate-metadata.tsv")).unwrap();
    assert!(metadata.contains("end_3p\t\"fragment\"\n"));
    assert!(metadata.contains("unique_placements\t3\n"));
    assert!(metadata.contains("unique_conditions\t3\n"));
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
            measured["mapping_summary"]["end_intervals"]["end_3p"],
            "fragment"
        );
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
    assert_eq!(checked, 3);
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

#[test]
fn calibrate_no_dedup_counts_identical_coordinate_paired_fragments_separately() {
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
    fn revcomp(seq: &[u8]) -> Vec<u8> {
        seq.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                _ => unreachable!(),
            })
            .collect()
    }
    fn parse_tsv(text: &str) -> (Vec<&str>, Vec<BTreeMap<&str, &str>>) {
        let mut lines = text.lines();
        let header: Vec<_> = lines.next().unwrap().split('\t').collect();
        let rows = lines
            .map(|line| header.iter().copied().zip(line.split('\t')).collect())
            .collect();
        (header, rows)
    }

    let root_dir = tempfile::tempdir().unwrap();
    let root = root_dir.path();

    // Build a deterministic 320 bp reference with 4 controlled CpGs inside [60..124):
    //   offset  8: non-overlapping R1 (R1 covers 0..44)
    //   offset 26: overlapping R1 & R2 (R2 covers 20..64) -> concordant M
    //   offset 34: overlapping R1 & R2 -> discordant R1=M / R2=U => NoCall
    //   offset 52: non-overlapping R2 -> U
    let mut chr = bases(7123457, 320);
    let start = 60;
    let frag_len = 64;
    for i in start..(start + frag_len) {
        if chr[i] == b'C' && chr[i + 1] == b'G' {
            chr[i + 1] = b'A';
        }
    }
    for offset in [8, 26, 34, 52] {
        chr[start + offset] = b'C';
        chr[start + offset + 1] = b'G';
    }
    let ref_fa = root.join("ref.fa");
    fs::write(
        &ref_fa,
        format!(">chr1\n{}\n", std::str::from_utf8(&chr).unwrap()),
    )
    .unwrap();
    let reference = root.join("ref");
    run(&[
        "prepare",
        s(&ref_fa),
        "-i",
        "meth",
        "-o",
        s(&reference),
        "-t",
        "1",
        "-m",
        "256MiB",
    ]);

    let template = &chr[start..(start + frag_len)];
    let make_pair = |r1_meth_offsets: &[usize], r2_meth_offsets: &[usize]| -> (String, String) {
        let mut top_r1: Vec<u8> = template[0..44]
            .iter()
            .map(|&b| if b == b'C' { b'T' } else { b })
            .collect();
        for &off in r1_meth_offsets {
            top_r1[off] = b'C';
        }
        let mut top_r2: Vec<u8> = template[20..64]
            .iter()
            .map(|&b| if b == b'C' { b'T' } else { b })
            .collect();
        for &off in r2_meth_offsets {
            top_r2[off - 20] = b'C';
        }
        let r1 = String::from_utf8(top_r1).unwrap();
        let r2 = String::from_utf8(revcomp(&top_r2)).unwrap();
        (r1, r2)
    };
    // Fragment 1: offset 8 = M, offset 26 = M (both mates), offset 34 = conflict (R1=M, R2=U), offset 52 = U
    let (f1_r1, f1_r2) = make_pair(&[8, 26, 34], &[26]);
    // Fragment 2: identical endpoints/strand; offset 8 = U, offset 26 = M (both mates), offset 34 = conflict (R1=M, R2=U), offset 52 = U
    let (f2_r1, f2_r2) = make_pair(&[26, 34], &[26]);

    let q40 = "I".repeat(44);
    let q39 = "H".repeat(44);
    let r1_fq = root.join("r1.fq");
    let r2_fq = root.join("r2.fq");
    fs::write(
        &r1_fq,
        format!("@frag1/1\n{f1_r1}\n+\n{q40}\n@frag2/1\n{f2_r1}\n+\n{q39}\n"),
    )
    .unwrap();
    fs::write(
        &r2_fq,
        format!("@frag1/2\n{f1_r2}\n+\n{q40}\n@frag2/2\n{f2_r2}\n+\n{q39}\n"),
    )
    .unwrap();

    let cases = root.join("cases.tsv");
    fs::write(
        &cases,
        "name\ttrim\tignore\ttrim-3p\tignore-3p\njoint\t0,1\t9,0\t0,1\t0,1\n",
    )
    .unwrap();

    let out_default = root.join("cal-default");
    let out_no_dedup = root.join("cal-no-dedup");
    for (out, extra) in [
        (&out_default, Vec::<&str>::new()),
        (&out_no_dedup, vec!["--no-dedup"]),
    ] {
        let mut args = vec![
            "calibrate",
            "meth",
            "-r",
            s(&reference),
            "-1",
            s(&r1_fq),
            "-2",
            s(&r2_fq),
            "-d",
            "directional",
            "-o",
            s(out),
            "-t",
            "1",
            "-m",
            "256MiB",
            "--pairs",
            "2",
            "--trim",
            "1,0",
            "--ends",
            "r1-5p",
            "--trim-range",
            "0:1:1",
            "--cases",
            s(&cases),
        ];
        args.extend(extra);
        run(&args);
    }

    let read_meta = |dir: &Path| -> BTreeMap<String, String> {
        fs::read_to_string(dir.join("calibrate-metadata.tsv"))
            .unwrap()
            .lines()
            .skip(1)
            .map(|l| {
                let (k, v) = l.split_once('\t').unwrap();
                (k.to_owned(), v.to_owned())
            })
            .collect()
    };
    let meta_default = read_meta(&out_default);
    let meta_no_dedup = read_meta(&out_no_dedup);
    assert_eq!(meta_default["molecule_grouping"], "\"coordinate\"");
    assert_eq!(meta_no_dedup["molecule_grouping"], "\"none\"");
    assert_eq!(meta_default["prefix_id"], meta_no_dedup["prefix_id"]);

    let html_no_dedup = fs::read_to_string(out_no_dedup.join("calibrate.html")).unwrap();
    assert!(html_no_dedup.contains("Off (fragments counted separately)"));
    assert!(html_no_dedup.contains(r#""molecule_grouping":"none""#));
    assert!(!out_no_dedup.join("calibrate-comparison.svg").exists());

    let verify_mode = |label: &str, dir: &Path, expect_no_dedup: bool| {
        let text = fs::read_to_string(dir.join("calibrate.tsv")).unwrap();
        let (_, rows) = parse_tsv(&text);
        assert_eq!(rows.len(), 3);

        // Find the baseline (trim=0,0,0,0 ignore=0,0,0,0) row and check exact counts.
        let base = rows
            .iter()
            .find(|r| {
                r["trim_r1_5p"] == "0"
                    && r["trim_r2_5p"] == "0"
                    && r["ignore_r1_5p"] == "0"
                    && r["ignore_r2_5p"] == "0"
                    && r["trim_r1_3p"] == "0"
                    && r["trim_r2_3p"] == "0"
                    && r["ignore_r1_3p"] == "0"
                    && r["ignore_r2_3p"] == "0"
            })
            .unwrap();
        assert_eq!(base["mapped_pairs"], "2");
        if expect_no_dedup {
            // Both fragments counted separately; overlapping mate CpG counted once per fragment (2, not 4).
            assert_eq!(base["cpg_m"], "3");
            assert_eq!(base["cpg_u"], "3");
            assert_eq!(base["cpg_no_call"], "2");
            assert_eq!(base["cpg_sites"], "3");
        } else {
            // Two identical-coordinate fragments collapsed to depth 1 (frag1 wins by higher quality).
            assert_eq!(base["cpg_m"], "2");
            assert_eq!(base["cpg_u"], "1");
            assert_eq!(base["cpg_no_call"], "1");
            assert_eq!(base["cpg_sites"], "3");
        }

        for (idx, fields) in rows.iter().enumerate() {
            let argv: Vec<String> = serde_json::from_str(fields["run_argv_json"]).unwrap();
            assert_eq!(
                argv.iter().any(|arg| arg == "--no-dedup"),
                expect_no_dedup,
                "{label} row {idx}: {argv:?}"
            );
            let dest = root.join(format!("verify-{label}-{idx}"));
            let args: Vec<&str> = argv
                .iter()
                .skip(1)
                .map(|x| match x.as_str() {
                    "REF" => s(&reference),
                    "R1" => s(&r1_fq),
                    "R2" => s(&r2_fq),
                    "OUT" => s(&dest),
                    other => other,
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
                    "{label} condition {} {field}",
                    fields["condition"]
                );
            }
            assert_eq!(
                fields["cpg_sites"].parse::<u64>().unwrap(),
                measured["execution_summary"]["methylation_sites"]
                    .as_u64()
                    .unwrap(),
                "{label} condition {} methylation_sites",
                fields["condition"]
            );
        }
    };

    verify_mode("default", &out_default, false);
    verify_mode("no-dedup", &out_no_dedup, true);

    let changes_text = fs::read_to_string(out_no_dedup.join("calibrate-changes.tsv")).unwrap();
    let (_, change_rows) = parse_tsv(&changes_text);
    assert!(!change_rows.is_empty());
    for row in &change_rows {
        assert!(
            row["matched_groups"].parse::<u64>().unwrap() > 0,
            "expected matched_groups > 0: {row:?}"
        );
    }
}

#[cfg(unix)]
#[test]
fn closed_stderr_does_not_prevent_workflow_publication() {
    use std::{os::fd::OwnedFd, os::unix::net::UnixStream, process::Stdio};

    let temp = tempfile::tempdir().unwrap();
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/paired-workflows");
    let reference = temp.path().join("ref");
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

    for (command, output_file) in [
        ("run", "methylation.cov.gz"),
        ("calibrate", "calibrate-metadata.tsv"),
    ] {
        for mode in ["broken_pipe", "read_only_fd"] {
            let output = temp.path().join(format!("{command}-{mode}"));
            let stderr = match mode {
                "broken_pipe" => {
                    let (reader, writer) = UnixStream::pair().unwrap();
                    drop(reader);
                    Stdio::from(OwnedFd::from(writer))
                }
                "read_only_fd" => Stdio::from(std::fs::File::open("/dev/null").unwrap()),
                _ => unreachable!(),
            };
            let status = Command::new(env!("CARGO_BIN_EXE_citlali"))
                .args([
                    command,
                    "meth",
                    "-d",
                    "directional",
                    "-t",
                    "1",
                    "-m",
                    "256MiB",
                ])
                .arg("-r")
                .arg(&reference)
                .arg("-1")
                .arg(fixture.join("wgbs_R1.fastq"))
                .arg("-2")
                .arg(fixture.join("wgbs_R2.fastq"))
                .arg("-o")
                .arg(&output)
                .stderr(stderr)
                .status()
                .unwrap();

            assert!(status.success(), "{command} ({mode}): {status}");
            assert!(
                output.join(output_file).is_file(),
                "{command} ({mode}) did not publish its result"
            );
        }
    }
}
