//! Exercise the user-facing workflows without a second FASTQ.
use crate::support::{bam, sequence};
use std::{fs, io::Read, path::Path, process::Command};

fn command(root: &Path, args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_citlali"))
        .current_dir(root)
        .args(args)
        .output()
        .unwrap()
}
fn run(root: &Path, args: &[&str]) {
    let o = command(root, args);
    assert!(
        o.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&o.stderr)
    );
}
fn bases(seed: u32, n: usize) -> String {
    let mut x = seed;
    (0..n)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 17;
            x ^= x << 5;
            char::from(b"ACGT"[(x >> 30) as usize])
        })
        .collect()
}
fn fq(id: &str, bases: &str) -> String {
    format!("@{id}\n{bases}\n+\n{}\n", "I".repeat(bases.len()))
}
fn gunzip(p: &Path) -> String {
    let mut s = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(p).unwrap())
        .read_to_string(&mut s)
        .unwrap();
    s
}
fn read_bam(p: &Path) -> Vec<noodles_bam::Record> {
    let mut reader = noodles_bam::io::Reader::new(fs::File::open(p).unwrap());
    reader.read_header().unwrap();
    reader
        .records()
        .map(Result::unwrap)
        .inspect(|r| {
            // SAM: PAIRED, PROPER_PAIR, MUNMAP, MREVERSE, READ1, READ2
            assert_eq!(r.flags().bits() & 0xeb, 0);
            assert!(r.mate_reference_sequence_id().is_none());
            assert!(r.mate_alignment_start().is_none());
            assert_eq!(r.template_length(), 0);
            assert!(r
                .data()
                .get(&noodles_sam::alignment::record::data::field::Tag::MATE_CIGAR)
                .is_none());
        })
        .collect()
}
fn report(root: &Path, dir: &str) -> serde_json::Value {
    serde_json::from_slice(&fs::read(root.join(dir).join("citlali.json")).unwrap()).unwrap()
}

#[test]
fn supplementary_sa_lists_the_middle_primary_first() {
    use noodles_sam::alignment::record::data::field::{Tag, Value};

    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path();
    let first = bases(2873301, 412);
    let middle = bases(98312345, 412);
    let last = bases(2244391, 412);
    fs::write(
        root.join("ref.fa"),
        format!(">first\n{first}\n>middle\n{middle}\n>last\n{last}\n"),
    )
    .unwrap();
    let read = [&first[50..114], &middle[82..186], &last[120..184]].concat();
    fs::write(root.join("three.fq"), fq("three", &read)).unwrap();
    run(
        root,
        &["prepare", "ref.fa", "-i", "dna", "-o", "ref", "-t", "1"],
    );
    run(
        root,
        &[
            "run", "dna", "-r", "ref", "-1", "three.fq", "-o", "mapped", "-t", "1",
        ],
    );

    let mapped = root.join("mapped/alignments.bam");
    let records = read_bam(&mapped);
    assert_eq!(records.len(), 3);
    for (record, (id, supplementary, ordered_seqs)) in records.iter().zip([
        (0, true, ["middle", "last"]),
        (1, false, ["first", "last"]),
        (2, true, ["middle", "first"]),
    ]) {
        assert_eq!(
            record.reference_sequence_id().transpose().unwrap(),
            Some(id)
        );
        assert_eq!(record.flags().is_supplementary(), supplementary);
        let Some(Ok(Value::String(sa))) = record.data().get(&Tag::OTHER_ALIGNMENTS) else {
            panic!("missing SA tag");
        };
        let names: Vec<_> = std::str::from_utf8(sa)
            .unwrap()
            .split_terminator(';')
            .map(|entry| entry.split_once(',').unwrap().0)
            .collect();
        assert_eq!(names, ordered_seqs);
    }

    run(
        root,
        &[
            "export",
            "mapped/mapping.citlali-fragments",
            "-r",
            "ref",
            "-o",
            "replayed",
            "-t",
            "1",
        ],
    );
    assert_eq!(
        bam::content(&mapped),
        bam::content(&root.join("replayed/alignments.bam"))
    );
}

#[test]
fn single_reads_preserve_flags_molecules_and_calls_through_all_commands() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let chr = bases(2873301, 412);
    let chr2 = bases(98312345, 412);
    fs::write(
        root.join("ref.fa"),
        format!(">chr1\n{chr}\n>chr2\n{chr2}\n"),
    )
    .unwrap();
    run(
        root,
        &["prepare", "ref.fa", "-o", "ref", "-m", "512MiB", "-t", "1"],
    );
    // Anchor the final base at a CpG to test physical 3′ indexing from a
    // confirmed adapter, not from the last sequenced base or an absent mate.
    let start = 24;
    let end = chr[120..].find("CG").unwrap() + 121;
    let source = &chr[start..end];
    let mut dna = fq("unique", source);
    dna += &fq("split", &format!("{}{}", &chr[190..252], &chr2[20..84]));
    dna += &fq("unmapped", &"N".repeat(40));
    fs::write(root.join("dna.fq"), dna).unwrap();
    run(
        root,
        &[
            "run", "dna", "-r", "ref", "-1", "dna.fq", "-o", "dna", "-m", "512MiB", "-t", "1",
        ],
    );
    let alignments = read_bam(&root.join("dna/alignments.bam"));
    assert!(alignments.iter().any(|r| r.flags().is_unmapped()));
    assert!(alignments
        .iter()
        .any(|r| r.flags().is_supplementary() && r.name().unwrap() == b"split".as_slice()));
    assert_eq!(
        alignments
            .iter()
            .filter(|r| !r.flags().is_supplementary())
            .count(),
        3
    );

    let expected: Vec<_> = (start..end).filter(|&i| &chr[i..i + 2] == "CG").collect();
    assert!(expected.len() >= 3);
    let mut converted: Vec<_> = source
        .bytes()
        .map(|b| if b == b'C' { b'T' } else { b })
        .collect();
    // Retain exactly the last CpG as methylated.
    *converted.last_mut().unwrap() = b'C';
    const ADAPTER: &str = "AGATCGGAAGAGCACACGTC";
    for mode in ["directional", "pbat", "non-directional"] {
        let template = if mode == "pbat" {
            sequence::reverse_complement(&converted)
        } else {
            converted.clone()
        };
        let read = format!("{}{ADAPTER}", std::str::from_utf8(&template).unwrap());
        fs::write(
            root.join("meth.fq"),
            fq("first", &read) + &fq("copy", &read),
        )
        .unwrap();
        run(
            root,
            &[
                "run",
                "meth",
                "-r",
                "ref",
                "-1",
                "meth.fq",
                "-o",
                mode,
                "-d",
                mode,
                "--adapter1",
                ADAPTER,
                "-e",
                "bam,coverage,pat",
                "-t",
                "1",
                "-m",
                "512MiB",
            ],
        );
        let dir = root.join(mode);
        let reads = read_bam(&dir.join("alignments.bam"));
        assert_eq!(reads.len(), 2);
        assert!(reads.iter().all(|r| !r.flags().is_unmapped()));
        assert_eq!(reads.iter().filter(|r| r.flags().is_duplicate()).count(), 1);
        let observed: Vec<_> = gunzip(&dir.join("methylation.cov.gz"))
            .lines()
            .map(|line| {
                let cols: Vec<_> = line.split('\t').collect();
                (
                    cols[1].parse::<usize>().unwrap(),
                    cols[4].parse::<u64>().unwrap(),
                    cols[5].parse::<u64>().unwrap(),
                )
            })
            .collect();
        let truth: Vec<_> = expected
            .iter()
            .map(|&i| (i + 1, u64::from(i + 1 == end), u64::from(i + 1 != end)))
            .collect();
        assert_eq!(observed, truth, "{mode}");
        let pat = gunzip(&dir.join("methylation.pat.gz"));
        let pattern = format!("{}C", "T".repeat(expected.len() - 1));
        assert!(pat.contains(&format!("\t{pattern}\t1")), "{pat}");
        let summary = report(root, mode);
        assert_eq!(summary["mapping_summary"]["single_end"], true);
        assert!(summary["mapping_summary"].get("max_mate_gap").is_none());
        assert!(summary["mapping_summary"].get("outer_5p_spans").is_none());
        assert_eq!(
            summary["mapping_summary"]["fragment_lengths"]["median_bp"],
            end - start
        );
        assert_eq!(
            summary["mapping_summary"]["fragment_lengths"]["resolved"],
            2
        );
        let physical = &summary["mapping_summary"]["counts"]["physical"];
        assert_eq!(physical["adapter_resolved"], 2);
        assert_eq!(physical["unresolved_pairs"], 0);
        let html = fs::read_to_string(dir.join("citlali.html")).unwrap();
        assert!(html.contains("<dd class=\"of\">reads</dd>") && !html.contains("<h3>R2,"));
        assert_eq!(
            summary["execution_summary"]["molecule_summary"]["duplicates"],
            1
        );
        assert!(!summary["execution_summary"]["mbias"]["far_end"]
            .as_object()
            .unwrap()
            .is_empty());
        let replay = format!("replay-{mode}");
        run(
            root,
            &[
                "export",
                &format!("{mode}/mapping.citlali-fragments"),
                "-r",
                "ref",
                "-o",
                &replay,
                "-m",
                "512MiB",
                "-e",
                "bam,coverage,pat",
            ],
        );
        for name in ["methylation.cov.gz", "methylation.pat.gz"] {
            assert_eq!(
                fs::read(dir.join(name)).unwrap(),
                fs::read(root.join(&replay).join(name)).unwrap()
            );
        }
        assert_eq!(
            bam::content(&dir.join("alignments.bam")),
            bam::content(&root.join(&replay).join("alignments.bam"))
        );
        let replay_report = report(root, &replay);
        assert_eq!(
            physical,
            &replay_report["mapping_summary"]["counts"]["physical"]
        );
        assert_eq!(
            summary["execution_summary"]["mbias"],
            replay_report["execution_summary"]["mbias"]
        );
    }
    // Replay with an override uses the saved layout; the missing mate cannot
    // restore a base or receive an implicit second end mask.
    let artifact = "non-directional/mapping.citlali-fragments";
    run(
        root,
        &[
            "export",
            artifact,
            "-r",
            "ref",
            "-o",
            "recount",
            "--ignore-3p",
            "1",
            "-e",
            "coverage,pat",
            "-m",
            "512MiB",
        ],
    );
    run(
        root,
        &[
            "run",
            "meth",
            "-d",
            "non-directional",
            "-r",
            "ref",
            "-1",
            "meth.fq",
            "-o",
            "direct-ignore",
            "--adapter1",
            ADAPTER,
            "--ignore-3p",
            "1",
            "-e",
            "coverage,pat",
            "-m",
            "512MiB",
            "-t",
            "2",
        ],
    );
    for name in ["methylation.cov.gz", "methylation.pat.gz"] {
        assert_eq!(
            fs::read(root.join("recount").join(name)).unwrap(),
            fs::read(root.join("direct-ignore").join(name)).unwrap()
        );
    }
    assert_eq!(
        gunzip(&root.join("recount/methylation.cov.gz"))
            .lines()
            .count(),
        expected.len() - 1
    );
    // Replaying fixed-end libraries independently counts both observed molecules.
    run(
        root,
        &[
            "export",
            artifact,
            "-r",
            "ref",
            "-o",
            "independent",
            "-e",
            "bam,coverage,pat",
            "--no-dedup",
            "-m",
            "512MiB",
        ],
    );
    assert!(read_bam(&root.join("independent/alignments.bam"))
        .iter()
        .all(|r| !r.flags().is_duplicate()));
    for line in gunzip(&root.join("independent/methylation.cov.gz")).lines() {
        let count: u64 = line
            .split('\t')
            .skip(4)
            .map(|n| n.parse::<u64>().unwrap())
            .sum();
        assert_eq!(count, 2);
    }
    assert!(gunzip(&root.join("independent/methylation.pat.gz"))
        .contains(&format!("\t{}C\t2", "T".repeat(expected.len() - 1))));
    for emit in ["bam", "coverage"] {
        let o = command(
            root,
            &[
                "export", artifact, "-r", "ref", "-o", "invalid", "--ignore", "1,1", "-e", emit,
                "-m", "512MiB",
            ],
        );
        assert!(
            !o.status.success() && String::from_utf8_lossy(&o.stderr).contains("--ignore: R1,R2")
        );
        assert!(!root.join("invalid").exists());
    }
    // Compare measured settings against independent native runs on the exact prefix.
    let prefix = fq(
        "first",
        &format!("{}{ADAPTER}", std::str::from_utf8(&converted).unwrap()),
    );
    fs::write(root.join("prefix.fq"), &prefix).unwrap();
    fs::write(root.join("meth.fq"), prefix + "invalid trailing record\n").unwrap();
    fs::write(
        root.join("cases.tsv"),
        "name\ttrim\tignore\ttrim-3p\tignore-3p\nasymmetric\t1\t2\t3\t1\n",
    )
    .unwrap();
    run(
        root,
        &[
            "calibrate",
            "meth",
            "-r",
            "ref",
            "-1",
            "meth.fq",
            "-d",
            "directional",
            "--adapter1",
            ADAPTER,
            "--pairs",
            "1",
            "--cases",
            "cases.tsv",
            "--trim-range",
            "0:1:1",
            "-t",
            "2",
            "-m",
            "512MiB",
            "-o",
            "cal",
        ],
    );
    let sweep = fs::read_to_string(root.join("cal/calibrate-sweep.tsv")).unwrap();
    assert_eq!(sweep.lines().count(), 1 + 2 * 2);
    assert!(sweep.contains("r1-3p") && !sweep.contains("r2-"));
    let rows = fs::read_to_string(root.join("cal/calibrate.tsv")).unwrap();
    let zero: Vec<_> = rows.lines().nth(1).unwrap().split('\t').collect();
    assert_eq!(
        (zero[12], zero[13].parse::<usize>().unwrap()),
        ("1", expected.len() - 1)
    );
    for line in rows.lines().skip(1) {
        let args: Vec<String> =
            serde_json::from_str(line.split('\t').next_back().unwrap()).unwrap();
        assert!(!args.iter().any(|v| v == "-2" || v.contains(',')));
        let cols: Vec<_> = line.split('\t').collect();
        let output = format!("condition-{}", cols[0]);
        let mut args: Vec<_> = args
            .iter()
            .skip(1)
            .map(|v| match v.as_str() {
                "REF" => "ref",
                "R1" => "prefix.fq",
                "OUT" => &output,
                arg => arg,
            })
            .collect();
        args.extend([
            "-e",
            "coverage",
            "--no-fragments",
            "-t",
            "1",
            "-m",
            "320MiB",
        ]);
        run(root, &args);
        let native = report(root, &output);
        let cg = &native["execution_summary"]["methylation_details"]["context_calls"]["cg"];
        for (col, key) in [
            (12, "methylated"),
            (13, "unmethylated"),
            (14, "no_call"),
            (15, "callable_sites"),
        ] {
            assert_eq!(cg[key].as_u64().unwrap(), cols[col].parse::<u64>().unwrap());
        }
    }
    let distributions = fs::read_to_string(root.join("cal/calibrate-distributions.tsv")).unwrap();
    assert!(distributions
        .lines()
        .any(|l| l == "0\tboundary_support\t\"R1:read-through-3p:adapter\"\t1"));
    let cycles = fs::read_to_string(root.join("cal/calibrate-cycles.tsv")).unwrap();
    assert!(cycles
        .lines()
        .any(|l| l.starts_with("0\tR1\tread-through-3p\t1\t1\t0\t")));
    assert!(!cycles.contains("\tR2\t"));
}

#[test]
fn reject_absent_mate_in_flags_and_candidate_tables() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    fs::write(
        root.join("cases.tsv"),
        "name\ttrim\tignore\ttrim-3p\tignore-3p\nbad\t\t2,2\t\t\n",
    )
    .unwrap();
    for (cmd, flags, reason) in [
        ("run", vec!["--adapter2", "none"], "--r2"),
        ("run", vec!["--max-mate-gap", "5000"], "--r2"),
        ("run", vec!["--trim", "0,0"], "R1,R2"),
        ("run", vec!["--ignore-3p", "3,0"], "R1,R2"),
        (
            "calibrate",
            vec!["--trim-range", "0:1:1", "--ends", "r2-3p"],
            "R2",
        ),
        ("calibrate", vec!["--cases", "cases.tsv"], "cases.tsv:2"),
    ] {
        let mut args = vec![
            cmd,
            "meth",
            "-r",
            "ref",
            "-1",
            "reads.fq",
            "-d",
            "directional",
            "-o",
            "out",
        ];
        args.extend(flags);
        let out = command(root, &args);
        assert!(!out.status.success());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(reason),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert!(!root.join("out").exists());
    }
}

#[test]
fn calibrate_no_dedup_counts_identical_single_end_fragments_separately() {
    use std::collections::BTreeMap;

    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let chr = bases(2873301, 412);
    fs::write(root.join("ref.fa"), format!(">chr1\n{chr}\n")).unwrap();
    run(
        root,
        &[
            "prepare", "ref.fa", "-i", "meth", "-o", "ref", "-m", "256MiB", "-t", "1",
        ],
    );

    let start = 24;
    let end = chr[120..].find("CG").unwrap() + 121;
    let source = &chr[start..end];
    let expected: Vec<_> = (start..end).filter(|&i| &chr[i..i + 2] == "CG").collect();
    assert!(expected.len() >= 3);
    let mut converted: Vec<_> = source
        .bytes()
        .map(|b| if b == b'C' { b'T' } else { b })
        .collect();
    *converted.last_mut().unwrap() = b'C';
    const ADAPTER: &str = "AGATCGGAAGAGCACACGTC";
    let read = format!("{}{ADAPTER}", std::str::from_utf8(&converted).unwrap());
    let prefix = fq("first", &read) + &fq("copy", &read);
    fs::write(root.join("prefix.fq"), &prefix).unwrap();
    fs::write(
        root.join("cases.tsv"),
        "name\ttrim\tignore\ttrim-3p\tignore-3p\njoint\t1\t2\t1\t1\nignore-only\t\t2\t\t\n",
    )
    .unwrap();

    for (out, extra) in [
        ("cal-default", Vec::<&str>::new()),
        ("cal-no-dedup", vec!["--no-dedup"]),
    ] {
        let mut args = vec![
            "calibrate",
            "meth",
            "-r",
            "ref",
            "-1",
            "prefix.fq",
            "-d",
            "directional",
            "--adapter1",
            ADAPTER,
            "--pairs",
            "2",
            "--cases",
            "cases.tsv",
            "--trim-range",
            "0:1:1",
            "-t",
            "1",
            "-m",
            "256MiB",
            "-o",
            out,
        ];
        args.extend(extra);
        run(root, &args);
    }

    let meta_default = fs::read_to_string(root.join("cal-default/calibrate-metadata.tsv")).unwrap();
    let meta_no_dedup =
        fs::read_to_string(root.join("cal-no-dedup/calibrate-metadata.tsv")).unwrap();
    assert!(meta_default.contains("molecule_grouping\t\"coordinate\"\n"));
    assert!(meta_no_dedup.contains("molecule_grouping\t\"none\"\n"));

    let default_rows = fs::read_to_string(root.join("cal-default/calibrate.tsv")).unwrap();
    let default_zero: Vec<_> = default_rows.lines().nth(1).unwrap().split('\t').collect();
    assert_eq!(default_zero[11], "2"); // mapped_reads
    assert_eq!(default_zero[12].parse::<usize>().unwrap(), 1); // cpg_m (collapsed to 1 molecule)
    assert_eq!(
        default_zero[13].parse::<usize>().unwrap(),
        expected.len() - 1
    ); // cpg_u

    let no_dedup_rows = fs::read_to_string(root.join("cal-no-dedup/calibrate.tsv")).unwrap();
    let no_dedup_zero: Vec<_> = no_dedup_rows.lines().nth(1).unwrap().split('\t').collect();
    assert_eq!(no_dedup_zero[11], "2"); // mapped_reads
    assert_eq!(no_dedup_zero[12].parse::<usize>().unwrap(), 2); // cpg_m (2 separate fragments)
    assert_eq!(
        no_dedup_zero[13].parse::<usize>().unwrap(),
        2 * (expected.len() - 1)
    ); // cpg_u

    for line in no_dedup_rows.lines().skip(1) {
        let cols: Vec<_> = line.split('\t').collect();
        let argv: Vec<String> = serde_json::from_str(cols.last().unwrap()).unwrap();
        assert!(argv.iter().any(|v| v == "--no-dedup"), "{argv:?}");
        assert!(
            !argv.iter().any(|v| v == "-2" || v.contains(',')),
            "{argv:?}"
        );
        let output = format!("native-no-dedup-{}", cols[0]);
        let mut args: Vec<&str> = argv
            .iter()
            .skip(1)
            .map(|v| match v.as_str() {
                "REF" => "ref",
                "R1" => "prefix.fq",
                "OUT" => &output,
                arg => arg,
            })
            .collect();
        args.extend([
            "-e",
            "coverage",
            "--no-fragments",
            "-t",
            "1",
            "-m",
            "256MiB",
        ]);
        run(root, &args);
        let native = report(root, &output);
        let cg = &native["execution_summary"]["methylation_details"]["context_calls"]["cg"];
        for (col, key) in [
            (12, "methylated"),
            (13, "unmethylated"),
            (14, "no_call"),
            (15, "callable_sites"),
        ] {
            assert_eq!(
                cg[key].as_u64().unwrap(),
                cols[col].parse::<u64>().unwrap(),
                "condition {} {key}",
                cols[0]
            );
        }
    }

    let changes = fs::read_to_string(root.join("cal-no-dedup/calibrate-changes.tsv")).unwrap();
    let mut lines = changes.lines();
    let head: Vec<_> = lines.next().unwrap().split('\t').collect();
    let ignore_id = no_dedup_rows
        .lines()
        .find(|l| l.contains(r#"["ignore-only"]"#))
        .unwrap()
        .split('\t')
        .next()
        .unwrap();
    let mut saw_ignore_case = false;
    for line in lines {
        let row: BTreeMap<_, _> = head.iter().copied().zip(line.split('\t')).collect();
        if row["to_condition"] == ignore_id {
            saw_ignore_case = true;
            assert_eq!(row["kind"], "case");
            assert_eq!(row["matched_groups"], "2", "{row:?}");
        }
    }
    assert!(saw_ignore_case);
}

#[test]
fn retained_non_cpg_cannot_resolve_a_paralog_for_methylation() {
    for (marker, reverse, paralog) in [
        ("CAG", false, false),
        ("CAG", false, true),
        ("CAA", true, true),
    ] {
        let tmp = tempfile::tempdir().unwrap();
        let root = tmp.path();
        let mut source = bases(98312345, 240);
        source.replace_range(59..63, "CCGG");
        source.replace_range(110..113, marker);
        let orient = |s: &str| {
            if reverse {
                String::from_utf8(sequence::reverse_complement(s.as_bytes())).unwrap()
            } else {
                s.to_owned()
            }
        };
        let mut fasta = format!(">source\n{}\n", orient(&source));
        if paralog {
            let mut copy = source.clone();
            copy.replace_range(110..111, "T");
            fasta.push_str(&format!(">copy\n{}\n", orient(&copy)));
        }
        fs::write(root.join("ref.fa"), fasta).unwrap();
        // Raw cycle zero is the CpG at the MspI cut (C|CGG). Only the
        // shorter read shares that physical 5' end with the first read.
        let reads = fq("first", &source[60..180])
            + &fq("short", &source[60..170])
            + &fq("next", &source[61..180]);
        fs::write(root.join("r.fq"), reads).unwrap();
        run(
            root,
            &["prepare", "ref.fa", "-i", "meth", "-o", "ref", "-t", "1"],
        );
        run(
            root,
            &[
                "run",
                "meth",
                "-r",
                "ref",
                "-1",
                "r.fq",
                "-o",
                "out",
                "-d",
                "directional",
                "--adapter1",
                "none",
                "-e",
                "bam,cpg-report,cx-report",
                "-t",
                "1",
                "-m",
                "512MiB",
            ],
        );

        let records = read_bam(&root.join("out/alignments.bam"));
        assert_eq!(records.len(), 3);
        for name in ["first", "short", "next"] {
            let record = records.iter().find(|r| r.name().unwrap() == name).unwrap();
            assert_eq!(record.flags().is_unmapped(), paralog);
            assert_eq!(
                record.reference_sequence_id().transpose().unwrap(),
                (!paralog).then_some(0)
            );
            assert_eq!(
                record.flags().is_reverse_complemented(),
                !paralog && reverse
            );
            assert_eq!(record.cigar().is_empty(), paralog);
            assert_eq!(
                record.mapping_quality().unwrap().get(),
                if paralog { 0 } else { 60 }
            );
            // An all-tied source has no shared endpoint for grouping.
            // Only the unique-reference control can mark the shorter copy.
            assert_eq!(record.flags().is_duplicate(), !paralog && name == "short");
        }

        let cpg = gunzip(&root.join("out/methylation.CpG_report.txt.gz"));
        let cx = gunzip(&root.join("out/methylation.CX_report.txt.gz"));
        assert!(!cpg.is_empty());
        if paralog {
            for line in cpg.lines() {
                let fields: Vec<_> = line.split('\t').collect();
                assert_eq!(&fields[3..5], &["0", "0"], "{marker}: {line}");
            }
            assert!(cx.is_empty(), "{marker}: {cx}");
        } else {
            let cut = "source\t61\t+\t1\t0\tCG\tCGG";
            assert!(cpg.lines().any(|line| line == cut));
            assert!(cx.lines().any(|line| line == cut));
            assert!(cx.contains("source\t70\t+\t2\t0\tCHH\tCCC"));
            assert!(cx.contains("source\t111\t+\t2\t0\tCHG\tCAG"));
        }
    }
}
