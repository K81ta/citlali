//! Native output files, their contents, and archive replay through the command line.
use crate::support::{cli, cli_workflow as workflow, sequence};

use citlali::reference::CanonicalReference;
use cli::{binary, failure, prepare, prepare_output as prepare_command};
use sequence::reverse_complement;
use serde_json::Value;
use std::fs;
use std::path::Path;
use std::process::Command;
use workflow::{
    assert_lists_outputs, assert_same_file, export, read_report, run_read, sample_reference,
    write_pair, PAIRED_REFERENCE,
};

#[test]
fn paired_run_preserves_raw_reads_and_publishes_bam_and_artifact() {
    use citlali::fragment_record::artifact::ArtifactReader;
    use citlali::runtime::memory::MemoryBudget;

    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference();
    let r1 = dir.path().join("r1.fq");
    let r2 = dir.path().join("r2.fq");
    let paths = [r1.as_path(), r2.as_path()];
    let second = reverse_complement(&PAIRED_REFERENCE[24..54]);
    let fasta_reads = [&PAIRED_REFERENCE[8..40], &second];
    let qualities = write_pair(paths, fasta_reads);
    let output = dir.path().join("output");
    let second_output = dir.path().join("same-different-resources");
    let run = run_read("dna", &reference, paths, &output, &[]);
    cli::assert_success(&run);
    assert!(String::from_utf8_lossy(&run.stderr).contains("workflow time:"));
    cli::assert_success(&run_read(
        "dna",
        &reference,
        paths,
        &second_output,
        &["--threads", &usize::MAX.to_string(), "--mem", "256MiB"],
    ));
    assert_same_file("alignments.bam", &second_output, &output);
    assert_same_file("mapping.citlali-fragments", &second_output, &output);
    let mut bam = noodles_bam::io::reader::Builder
        .build_from_path(output.join("alignments.bam"))
        .unwrap();
    let header = bam.read_header().unwrap();
    let program = header.programs().as_ref().values().next().unwrap();
    let command = noodles_sam::header::record::value::map::program::tag::COMMAND_LINE;
    let recorded = program.other_fields().get(&command).unwrap().to_string();
    assert!(recorded.contains(" run dna "), "{recorded}");
    assert!(recorded.contains(output.to_str().unwrap()), "{recorded}");
    let mate_cigar = noodles_sam::alignment::record::data::field::Tag::MATE_CIGAR;
    for (record, expected) in bam.records().map(Result::unwrap).zip(["30M", "32M"]) {
        let value = record.data().get(&mate_cigar).unwrap().unwrap();
        let noodles_sam::alignment::record::data::field::Value::String(value) = value else {
            panic!("MC must be a string");
        };
        assert_eq!(value, expected.as_bytes());
    }
    let report = read_report(&output, "run");
    assert_eq!(report["mode"], "dna");
    let execution = &report["execution_summary"];
    for (field, name) in [
        ("artifact", "mapping.citlali-fragments"),
        ("bam", "alignments.bam"),
        ("bam_index", "alignments.bam.bai"),
    ] {
        assert_eq!(execution[field], name);
    }
    assert!(execution["coverage"].is_null());
    for name in ["citlali.json", "citlali.html"] {
        assert_same_file(name, &second_output, &output);
        let text = fs::read_to_string(output.join(name)).unwrap();
        assert!(!text.contains(dir.path().file_name().unwrap().to_str().unwrap()));
    }
    assert!(report.get("runtime").is_none());
    for key in [
        "memory",
        "mapping_workers",
        "wall_time_ms",
        "bam_sha256",
        "bam_index_sha256",
        "coverage_sha256",
        "reference_format_version",
        "fragment_format_version",
    ] {
        assert!(execution.get(key).is_none(), "{key}");
    }
    let original = CanonicalReference::open(&reference).unwrap();
    let artifact_memory = MemoryBudget::new(16 * 1024 * 1024).unwrap();
    let mut reader = ArtifactReader::open(
        &output.join("mapping.citlali-fragments"),
        &original,
        &artifact_memory,
    )
    .unwrap();
    let record = reader.next_record().unwrap().unwrap();
    assert_eq!(record.ordinal, 0);
    assert_eq!(record.qname, b"physical");
    assert_eq!(record.r1.sequence, fasta_reads[0]);
    assert_eq!(record.r1.quality, qualities[0]);
    let mate = record.r2.as_ref().unwrap();
    assert_eq!(mate.sequence, fasta_reads[1]);
    assert_eq!(mate.quality, qualities[1]);
    assert_eq!(record.physical.fragment_length, Some(46));
    assert_eq!(
        report["mapping_summary"]["fragment_lengths"],
        serde_json::json!({"histogram": {"46": 1}, "resolved": 1, "p25_bp": 46, "median_bp": 46, "p75_bp": 46})
    );
    let html = fs::read_to_string(output.join("citlali.html")).unwrap();
    assert!(html.contains("<h2>Fragment length</h2>"));

    let joint: u32 = (record.sources.iter())
        .flat_map(|source| &source.intervals)
        .filter(|interval| interval.read_start.iter().all(Option::is_some))
        .map(|interval| interval.length)
        .sum();
    assert_eq!(joint, 16);
    assert!(reader.next_record().unwrap().is_none());

    fs::write(&r2, b"").unwrap();
    let output = dir.path().join("mismatched-output");
    failure(
        run_read("dna", &reference, paths, &output, &[]),
        1,
        "ends before",
    );
    assert!(!output.exists());
}

#[test]
fn an_unmapped_mate_is_sorted_and_indexed_with_its_mapped_mate() {
    use noodles_csi::binning_index::ReferenceSequence as _;
    use noodles_csi::BinningIndex as _;

    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference();
    let top: Vec<_> = PAIRED_REFERENCE
        .iter()
        .map(|&base| if base == b'C' { b'T' } else { base })
        .collect();
    let junk = [b'A'; 40];
    let mut fastq = [Vec::new(), Vec::new()];
    for (name, reads) in [
        ("lost", [junk.to_vec(), junk.to_vec()]),
        ("half", [junk.to_vec(), reverse_complement(&top[20..])]),
        (
            "whole",
            [top[..30].to_vec(), reverse_complement(&top[30..])],
        ),
    ] {
        for (output, read) in fastq.iter_mut().zip(reads) {
            let quality = vec![b'I'; read.len()];
            output.extend(
                [
                    b"@",
                    name.as_bytes(),
                    b"\n",
                    &read,
                    b"\n+\n",
                    &quality,
                    b"\n",
                ]
                .concat(),
            );
        }
    }
    let paths = [dir.path().join("r1.fq"), dir.path().join("r2.fq")];
    for (path, fastq) in paths.iter().zip(fastq) {
        fs::write(path, fastq).unwrap();
    }
    let run = dir.path().join("run");
    let options = ["--direction", "directional"];
    cli::assert_success(&run_read(
        "meth",
        &reference,
        [&paths[0], &paths[1]],
        &run,
        &options,
    ));
    let replay = dir.path().join("export");
    cli::assert_success(&export(
        &reference,
        &run.join("mapping.citlali-fragments"),
        &replay,
        &["--emit", "bam"],
    ));

    for bam in [run.join("alignments.bam"), replay.join("alignments.bam")] {
        let mut reader = noodles_bam::io::reader::Builder
            .build_from_path(&bam)
            .unwrap();
        let header = reader.read_header().unwrap();
        let rows: Vec<_> = reader
            .record_bufs(&header)
            .map(|record| {
                let record = record.unwrap();
                let tag = |name: &[u8; 2]| match record.data().get(name) {
                    Some(noodles_sam::alignment::record_buf::data::field::Value::String(value)) => {
                        value.to_string()
                    }
                    _ => "-".to_owned(),
                };
                format!(
                    "{} {} {} {} {} {} {}",
                    record.name().unwrap(),
                    record.flags().bits(),
                    record.alignment_start().map_or(0, usize::from),
                    record.mate_alignment_start().map_or(0, usize::from),
                    tag(b"XG"),
                    tag(b"XR"),
                    tag(b"YD"),
                )
            })
            .collect();
        assert_eq!(
            rows,
            [
                "whole 99 1 31 CT CT f",
                // The complete pair has the same R2 end, so `half` is a copy.
                "half 1125 21 21 - - -",
                "half 1177 21 21 CT GA f",
                "whole 147 31 1 CT GA f",
                "lost 77 0 0 - - -",
                "lost 141 0 0 - - -",
            ]
        );
        let index = noodles_bam::bai::fs::read(bam.with_extension("bam.bai")).unwrap();
        let counts = index.reference_sequences()[0].metadata().unwrap();
        assert_eq!(counts.mapped_record_count(), 3);
        assert_eq!(counts.unmapped_record_count(), 1);
        assert_eq!(index.unplaced_unmapped_record_count(), Some(2));
    }
}

#[test]
fn bisulfite_strand_tags_agree_across_library_directions_and_replay() {
    use noodles_sam::alignment::record_buf::data::field::Value;

    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference();
    let paths = [dir.path().join("r1.fq"), dir.path().join("r2.fq")];
    let reads = paths.each_ref().map(|p| p.as_path());
    let template = std::str::from_utf8(PAIRED_REFERENCE).unwrap();
    let ct = template.replace('C', "T");
    let ga = template.replace('G', "A");
    for (direction, seq, swap, expected) in [
        ("directional", ct.as_str(), false, Some(("CT", "f"))),
        ("directional", ga.as_str(), true, Some(("GA", "r"))),
        ("pbat", ct.as_str(), true, Some(("CT", "f"))),
        ("pbat", ga.as_str(), false, Some(("GA", "r"))),
        ("non-directional", ga.as_str(), false, Some(("GA", "r"))),
        ("", template, false, None),
    ] {
        let case = tempfile::tempdir_in(dir.path()).unwrap();
        let run = case.path().join("run");
        let exported = case.path().join("export");
        let mode = if expected.is_some() { "meth" } else { "dna" };
        let flags = ["--direction", direction];
        let options = if mode == "meth" { &flags[..] } else { &[] };
        let right = reverse_complement(&seq.as_bytes()[25..]);
        let mut mates = [&seq.as_bytes()[..45], &right];
        if swap {
            mates.swap(0, 1);
        }
        write_pair(reads, mates);
        cli::assert_success(&run_read(mode, &reference, reads, &run, options));
        let artifact = run.join("mapping.citlali-fragments");
        cli::assert_success(&export(
            &reference,
            &artifact,
            &exported,
            &["--emit", "bam"],
        ));
        assert_same_file("alignments.bam", &run, &exported);
        let mut reader = noodles_bam::io::reader::Builder
            .build_from_path(run.join("alignments.bam"))
            .unwrap();
        let header = reader.read_header().unwrap();
        let records: Vec<_> = reader.record_bufs(&header).map(Result::unwrap).collect();
        assert_eq!(records.len(), 2);
        for record in records {
            assert!(!record.flags().is_unmapped(), "{mode} {direction}");
            let data = record.data();
            assert_eq!(
                data.get(b"XG"),
                expected.map(|(xg, _)| Value::from(xg)).as_ref()
            );
            assert_eq!(
                data.get(b"YD"),
                expected.map(|(_, yd)| Value::from(yd)).as_ref()
            );
        }
    }
}

#[test]
fn export_inherits_or_overrides_duplicate_grouping_in_both_directions() {
    use std::io::Read;

    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference();
    let reads = [dir.path().join("R1.fq"), dir.path().join("R2.fq")];
    let paths = reads.each_ref().map(|p| p.as_path());
    for mode in ["dna", "meth"] {
        let sequence: Vec<_> = PAIRED_REFERENCE
            .iter()
            .map(|&b| if mode == "meth" && b == b'C' { b'T' } else { b })
            .collect();
        // Leave a gap for DNA and retain overlapping CpGs for methylation.
        let (left, right) = if mode == "dna" {
            (&sequence[..32], &sequence[38..70])
        } else {
            (&sequence[8..40], &sequence[24..54])
        };
        write_pair(paths, [left, &reverse_complement(right)]);
        for (mate, path) in paths.iter().enumerate() {
            let first = fs::read_to_string(path).unwrap();
            let (_, tail) = first.split_once('\n').unwrap();
            let role = mate + 1;
            fs::write(
                path,
                format!(
                    "{first}@independent/{role}\n{tail}@unmapped/{role}\nNNNNNNNN\n+\nIIIIIIII\n"
                ),
            )
            .unwrap();
        }

        let baseline = dir.path().join(format!("{mode}-coordinate"));
        let separate = dir.path().join(format!("{mode}-separate"));
        let mut flags = vec![];
        if mode == "meth" {
            flags.extend(["--direction", "directional", "-e", "bam,coverage,pat"]);
        }
        cli::assert_success(&run_read(mode, &reference, paths, &baseline, &flags));
        flags.push("--no-dedup");
        cli::assert_success(&run_read(mode, &reference, paths, &separate, &flags));
        for (directory, copies, policy) in [(&baseline, 1, "coordinate"), (&separate, 2, "none")] {
            let report = read_report(directory, "run");
            let mapping = &report["mapping_summary"];
            assert_eq!(mapping["molecule_grouping"], policy);
            let mapq = mapping["fragment_mapq"].as_array().unwrap();
            assert_eq!(mapq.len(), 61);
            assert_eq!(mapq.iter().map(|n| n.as_u64().unwrap()).sum::<u64>(), 2);
            assert_eq!(mapping["mapped"], 2);
            let mut spans = vec![0; 101];
            if mode == "dna" {
                spans[6] = 2; // Both copies span 70 bp before duplicate selection.
                assert_eq!(mapping["fragment_lengths"]["resolved"], 0);
            }
            assert_eq!(mapping["outer_5p_spans"], serde_json::json!(spans));
            assert_eq!(report["execution_summary"]["molecule_grouping"], policy);
            let mut reader = noodles_bam::io::reader::Builder
                .build_from_path(directory.join("alignments.bam"))
                .unwrap();
            reader.read_header().unwrap();
            let flags: Vec<_> = reader.records().map(|r| r.unwrap().flags()).collect();
            assert_eq!(flags.len(), 6);
            assert_eq!(
                flags.iter().filter(|f| f.is_duplicate()).count(),
                if copies == 1 { 2 } else { 0 }
            );
            if mode == "meth" {
                let mut coverage = String::new();
                flate2::read::MultiGzDecoder::new(
                    fs::File::open(directory.join("methylation.cov.gz")).unwrap(),
                )
                .read_to_string(&mut coverage)
                .unwrap();
                // The mates overlap at CpGs 31 and 38: count once per input fragment, never twice.
                let expected: String = [21, 31, 38, 46]
                    .iter()
                    .map(|pos| format!("chr1\t{pos}\t{pos}\t0.000000\t0\t{copies}\n"))
                    .collect();
                assert_eq!(coverage, expected);
            }
        }

        for original in [&baseline, &separate] {
            let artifact = original.join("mapping.citlali-fragments");
            for (label, flag, expected) in [
                ("inherited", None, original),
                ("coordinate", Some("--dedup"), &baseline),
                ("separate", Some("--no-dedup"), &separate),
            ] {
                let replay = original.join(label);
                let mut options: Vec<&str> = flag.into_iter().collect();
                if mode == "meth" {
                    options.extend(["-e", "bam,coverage,pat"]);
                }
                cli::assert_success(&export(&reference, &artifact, &replay, &options));
                let report = read_report(&replay, "export");
                assert_eq!(
                    report["mapping_summary"],
                    read_report(original, "run")["mapping_summary"]
                );
                let expected_report = read_report(expected, "run");
                let execution = &report["execution_summary"];
                assert_eq!(
                    execution["molecule_grouping"],
                    expected_report["execution_summary"]["molecule_grouping"]
                );
                assert_eq!(
                    execution["molecule_summary"]["key_counts"],
                    expected_report["execution_summary"]["molecule_summary"]["key_counts"]
                );
                if expected == &baseline {
                    assert_eq!(execution["molecule_summary"]["key_counts"]["complete"], 2);
                    assert_eq!(
                        execution["molecule_summary"]["key_counts"]["no_placement"],
                        1
                    );
                } else {
                    assert!(execution["molecule_summary"]["key_counts"].is_null());
                }
                let html = fs::read_to_string(replay.join("citlali.html")).unwrap();
                assert_eq!(
                    html.contains("Original duplicate grouping"),
                    original != expected
                );
                // Explain the keys the current output actually used.
                assert_eq!(
                    html.contains(if mode == "meth" {
                        "not checked for duplicates: 1 not mapped."
                    } else {
                        "Not checked, unmapped</th><td>1</td>"
                    }),
                    expected == &baseline
                );
                assert_same_file("alignments.bam", &replay, expected);
                if mode == "meth" {
                    assert_same_file("methylation.cov.gz", &replay, expected);
                    assert_same_file("methylation.pat.gz", &replay, expected);
                }
            }
        }
    }
}

#[test]
fn mbias_report_distinguishes_before_exclusions_and_final_calls() {
    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference();
    let reads = [dir.path().join("R1.fq"), dir.path().join("R2.fq")];
    let paths = reads.each_ref().map(|p| p.as_path());
    let converted = PAIRED_REFERENCE
        .iter()
        .map(|&base| if base == b'C' { b'T' } else { base })
        .collect::<Vec<_>>();
    write_pair(
        paths,
        [&converted[8..40], &reverse_complement(&converted[24..54])],
    );
    // Two identical physical molecules in the FASTQ: coordinate grouping
    // collapses them, and the two mates overlap at CpGs.
    for (i, path) in reads.iter().enumerate() {
        let first = fs::read_to_string(path).unwrap();
        let (_, tail) = first.split_once('\n').unwrap();
        fs::write(path, format!("{first}@duplicate/{}\n{tail}", i + 1)).unwrap();
    }
    let flags = ["--direction", "directional", "--trim", "6", "--ignore", "4"];
    let baseline = dir.path().join("baseline");
    let mut baseline_flags = flags.to_vec();
    baseline_flags.push("--no-mbias");
    cli::assert_success(&run_read(
        "meth",
        &reference,
        paths,
        &baseline,
        &baseline_flags,
    ));
    let original = read_report(&baseline, "run");
    assert!(original["execution_summary"].get("mbias").is_none());
    let run = dir.path().join("report");
    cli::assert_success(&run_read("meth", &reference, paths, &run, &flags));
    let artifact = run.join("mapping.citlali-fragments");
    let replay = dir.path().join("replay");
    cli::assert_success(&export(&reference, &artifact, &replay, &[]));
    for name in ["methylation.cov.gz", "alignments.bam", "alignments.bam.bai"] {
        assert_same_file(name, &run, &baseline);
        assert_same_file(name, &replay, &baseline);
    }
    let without_trace = dir.path().join("without-trace");
    cli::assert_success(&export(
        &reference,
        &artifact,
        &without_trace,
        &["--emit", "coverage"],
    ));
    let report = read_report(&run, "run");
    let export_report = read_report(&replay, "export");
    assert_eq!(
        report["execution_summary"]["mbias"],
        read_report(&without_trace, "export")["execution_summary"]["mbias"]
    );
    let execution = &report["execution_summary"];
    let data = &execution["mbias"];
    assert_eq!(*data, export_report["execution_summary"]["mbias"]);
    assert_eq!(
        execution["methylation_details"],
        original["execution_summary"]["methylation_details"]
    );
    let lengths = &report["mapping_summary"]["fragment_lengths"];
    assert_eq!(
        lengths,
        &export_report["mapping_summary"]["fragment_lengths"]
    );
    assert_eq!(lengths["histogram"], serde_json::json!({"46": 2}));
    assert_eq!(execution["molecule_summary"]["duplicates"], 1);
    assert_eq!(
        execution["methylation_settings"]["end_excluded_bases"],
        serde_json::json!([10, 10])
    );
    assert!(data.get("final_support").is_none());
    let cycles = data["pre_exclusion"].as_object().unwrap();
    assert!(cycles.keys().any(|c| c.parse::<u64>().unwrap() <= 10));
    let unmethylated: u64 = cycles
        .values()
        .flat_map(|e| ["r1", "r2"].map(|mate| &e[mate][0]))
        .flat_map(|e| ["c2t_u", "g2a_u"].map(|key| e[key].as_u64().unwrap()))
        .sum();
    assert!(
        unmethylated
            > execution["methylation_details"]["context_calls"]["cg"]["unmethylated"]
                .as_u64()
                .unwrap()
    );

    let html = fs::read_to_string(run.join("citlali.html")).unwrap();
    assert!(html.contains("<h2>M-bias</h2>"));
    assert!(html.contains("citlali-report-data") && !html.contains("src=\"http"));
}

#[test]
fn bam_checks_names_and_labels_without_restricting_native_archive_export() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let reference = sample_reference();
    let paths = [root.join("R1.fq"), root.join("R2.fq")];
    let reads = paths.each_ref().map(|path| path.as_path());
    let reverse = reverse_complement(PAIRED_REFERENCE);
    for (case, name, label, message) in [
        (
            "at",
            &b"a@b"[..],
            None,
            "invalid BAM read name \"a@b\" at fragment 1",
        ),
        (
            "star",
            &b"*"[..],
            None,
            "invalid BAM read name \"*\" at fragment 1",
        ),
        (
            "del",
            &b"a\x7f"[..],
            None,
            "invalid BAM read name \"a\\x7f\" at fragment 1",
        ),
        (
            "non-ascii",
            &b"a\xff"[..],
            None,
            "invalid BAM read name \"a\\xff\" at fragment 1",
        ),
        (
            "group",
            &b"read"[..],
            Some(("--rg", "ID")),
            "--rg (ID) must be nonempty printable ASCII",
        ),
        (
            "sample",
            &b"read"[..],
            Some(("--sample", "SM")),
            "--sample (SM) must be nonempty printable ASCII",
        ),
        (
            "library",
            &b"read"[..],
            Some(("--library", "LB")),
            "--library (LB) must be nonempty printable ASCII",
        ),
    ] {
        for (index, (path, sequence)) in reads
            .into_iter()
            .zip([PAIRED_REFERENCE, &reverse])
            .enumerate()
        {
            let mut record = vec![b'@'];
            record.extend_from_slice(name);
            record.extend_from_slice(if index == 0 { b"/1\n" } else { b"/2\n" });
            record.extend_from_slice(sequence);
            record.extend_from_slice(b"\n+\n");
            record.extend(std::iter::repeat_n(b'I', sequence.len()));
            record.push(b'\n');
            fs::write(path, record).unwrap();
        }
        let mut options = vec!["--direction", "directional", "--emit", "coverage"];
        if let Some((flag, _)) = label {
            options.extend([flag, "試料"]);
        }
        let native = root.join(case);
        cli::assert_success(&run_read("meth", &reference, reads, &native, &options));
        let archive = native.join("mapping.citlali-fragments");
        let replay = root.join(format!("{case}-coverage"));
        cli::assert_success(&export(
            &reference,
            &archive,
            &replay,
            &["--emit", "coverage"],
        ));
        assert_same_file("methylation.cov.gz", &native, &replay);

        options[3] = "bam";
        let bam_run = root.join(format!("{case}-bam-run"));
        let run = run_read("meth", &reference, reads, &bam_run, &options);
        let stderr = String::from_utf8_lossy(&run.stderr);
        assert!(stderr.contains("The run stopped before publishing a fragment archive."));
        assert!(stderr.contains("use --emit coverage"));
        failure(run, 1, message);
        assert!(!bam_run.exists());
        assert!(!root
            .join(format!("{case}-bam-run.recovered.citlali-fragments"))
            .exists());

        let bytes = fs::read(&archive).unwrap();
        let bam_export = root.join(format!("{case}-bam-export"));
        let result = export(&reference, &archive, &bam_export, &["--emit", "bam"]);
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(stderr.contains("The saved fragment archive is unchanged."));
        assert!(stderr.contains("use --emit coverage"));
        let expected = if let Some((flag, tag)) = label {
            assert!(stderr.contains(&format!(
                "Give a printable ASCII value for {flag} to get BAM."
            )));
            assert!(!stderr.contains(message));
            format!("saved @RG {tag} must be nonempty printable ASCII")
        } else {
            assert!(stderr.contains("Correct the FASTQ read names and map again to get BAM."));
            message.to_owned()
        };
        failure(result, 1, &expected);
        assert_eq!(fs::read(&archive).unwrap(), bytes);
        assert!(!bam_export.exists());

        if case == "star" {
            let out = root.join("dna-bam-run");
            let result = run_read("dna", &reference, reads, &out, &[]);
            assert!(!String::from_utf8_lossy(&result.stderr).contains("--emit coverage"));
            failure(result, 1, message);
        }
    }
}

#[test]
fn bam_writes_only_explicit_sample_and_library_labels_in_run_and_export() {
    use noodles_sam::alignment::record_buf::data::field::Value;
    use noodles_sam::header::record::value::map::read_group::tag::{LIBRARY, SAMPLE};

    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference();
    let r1 = dir.path().join("r1.fq");
    let r2 = dir.path().join("r2.fq");
    let reads = [r1.as_path(), r2.as_path()];
    let converted: Vec<_> = PAIRED_REFERENCE
        .iter()
        .map(|&base| if base == b'C' { b'T' } else { base })
        .collect();
    write_pair(
        reads,
        [&converted[8..40], &reverse_complement(&converted[24..54])],
    );

    let mut unlabeled_records = None;
    for (case, sample, library, read_group) in [
        ("none", None, None, None),
        ("sample", Some("specimen-A"), None, None),
        ("library", None, Some("library-B"), None),
        ("both", Some("specimen A"), Some("library B"), Some("run C")),
    ] {
        let mut args = vec!["--direction", "directional"];
        for (flag, value) in [
            ("--sample", sample),
            ("--library", library),
            ("--rg", read_group),
        ] {
            if let Some(value) = value {
                args.extend([flag, value]);
            }
        }
        let mapped = dir.path().join(case);
        let replay = dir.path().join(format!("{case}-export"));
        cli::assert_success(&run_read("meth", &reference, reads, &mapped, &args));
        cli::assert_success(&export(
            &reference,
            &mapped.join("mapping.citlali-fragments"),
            &replay,
            &[],
        ));

        let id = read_group.unwrap_or("citlali");
        for output in [&mapped, &replay] {
            let mut reader = noodles_bam::io::reader::Builder
                .build_from_path(output.join("alignments.bam"))
                .unwrap();
            let header = reader.read_header().unwrap();
            assert_eq!(header.read_groups().len(), 1);
            let rg = &header.read_groups()[id.as_bytes()];
            let fields = rg.other_fields();
            assert_eq!(
                fields.get(&SAMPLE).map(|s| &s[..]),
                sample.map(str::as_bytes)
            );
            assert_eq!(
                fields.get(&LIBRARY).map(|s| &s[..]),
                library.map(str::as_bytes)
            );

            let mut records: Vec<_> = reader.record_bufs(&header).map(Result::unwrap).collect();
            assert_eq!(records.len(), 2);
            for record in &mut records {
                assert!(record.flags().is_properly_segmented());
                assert!(record.data().get(b"ZP").is_none());
                let (_, tag) = record.data_mut().remove(b"RG").expect("missing BAM RG tag");
                assert_eq!(tag, Value::from(id));
            }
            assert_eq!(
                unlabeled_records.get_or_insert_with(|| records.clone()),
                &records
            );
            assert_same_file("methylation.cov.gz", output, &dir.path().join("none"));
        }
    }
}

#[test]
fn export_inherits_saved_read_group_fields_and_overrides_each_alone() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let reference = sample_reference();
    let (r1, r2) = (root.join("r1.fq"), root.join("r2.fq"));
    let reads = [r1.as_path(), r2.as_path()];
    let reverse = reverse_complement(PAIRED_REFERENCE);
    write_pair(reads, [PAIRED_REFERENCE, &reverse]);
    let saved = [
        ("--rg", "ID", "run-1"),
        ("--sample", "SM", "specimen"),
        ("--library", "LB", "prep"),
        ("--platform", "PL", "ILLUMINA"),
    ];
    // The platform is saved even if this run writes no BAM.
    let mut options = vec!["--direction", "directional", "--emit", "coverage"];
    options.extend(saved.iter().flat_map(|&(flag, _, value)| [flag, value]));
    let mapped = root.join("mapped");
    cli::assert_success(&run_read("meth", &reference, reads, &mapped, &options));
    let archive = mapped.join("mapping.citlali-fragments");

    let read_group = |out: &Path| {
        let mut reader = noodles_bam::io::reader::Builder
            .build_from_path(out.join("alignments.bam"))
            .unwrap();
        let header = reader.read_header().unwrap();
        let (id, fields) = header.read_groups().first().unwrap();
        let mut found = std::collections::BTreeMap::from([("ID".to_owned(), id.to_string())]);
        for (tag, value) in fields.other_fields() {
            let tag = String::from_utf8(tag.as_ref().to_vec()).unwrap();
            found.insert(tag, value.to_string());
        }
        found
    };
    let expected: std::collections::BTreeMap<_, _> = saved
        .iter()
        .map(|&(_, tag, value)| (tag.to_owned(), value.to_owned()))
        .collect();
    let inherited = root.join("inherited");
    cli::assert_success(&export(&reference, &archive, &inherited, &[]));
    assert_eq!(read_group(&inherited), expected);
    for ((flag, tag, _), value) in saved
        .into_iter()
        .zip(["run 2", "other", "again", "ELEMENT"])
    {
        let out = root.join(tag);
        cli::assert_success(&export(&reference, &archive, &out, &[flag, value]));
        let mut changed = expected.clone();
        changed.insert(tag.to_owned(), value.to_owned());
        assert_eq!(read_group(&out), changed, "{flag}");
        let json: serde_json::Value =
            serde_json::from_slice(&fs::read(out.join("citlali.json")).unwrap()).unwrap();
        let names = &json["mapping_summary"]["sample_library"];
        assert_eq!(names["sample_label"], changed["SM"], "{flag}");
        assert_eq!(names["library_label"], changed["LB"], "{flag}");
        assert_same_file("methylation.cov.gz", &out, &inherited);
    }

    // The options are checked before the reference and the archive are opened.
    let missing = root.join("missing");
    for (flag, tag, _) in saved {
        let message = if flag == "--platform" {
            "unknown SAM platform".to_owned()
        } else {
            format!("{flag} ({tag}) must be nonempty printable ASCII")
        };
        for value in ["\u{8a66}\u{6599}", "a\tb", "a\u{1b}b", ""] {
            let out = root.join("rejected");
            let result = export(&missing, &missing, &out, &[flag, value]);
            failure(result, if flag == "--platform" { 2 } else { 1 }, &message);
            assert!(!out.exists());
        }
    }
}

#[test]
fn pat_counts_physical_molecules_once_and_replays() {
    use std::io::Read;

    let work = tempfile::tempdir().unwrap();
    let fasta = work.path().join("reference.fa");
    let reference = work.path().join("reference");
    let sequence = std::str::from_utf8(PAIRED_REFERENCE).unwrap();
    fs::write(&fasta, format!(">chr1\n{sequence}\n")).unwrap();
    prepare(&fasta, &reference);

    let converted = sequence.replace('G', "A");
    let reverse = reverse_complement(converted.as_bytes());
    let r1 = work.path().join("r1.fq");
    let r2 = work.path().join("r2.fq");
    for (path, read) in [(&r1, converted.as_bytes()), (&r2, reverse.as_slice())] {
        let seq = std::str::from_utf8(read).unwrap();
        let quality = "I".repeat(read.len());
        fs::write(
            path,
            format!("@a\n{seq}\n+\n{quality}\n@b\n{seq}\n+\n{quality}\n"),
        )
        .unwrap();
    }
    let out = work.path().join("run");
    let result = run_read(
        "meth",
        &reference,
        [&r1, &r2],
        &out,
        &["--direction", "pbat", "--emit", "coverage,pat"],
    );
    cli::assert_success(&result);
    assert_lists_outputs(&result, &out);
    let pat = out.join("methylation.pat.gz");
    let mut lines = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(&pat).unwrap())
        .read_to_string(&mut lines)
        .unwrap();
    assert_eq!(
        lines,
        format!(
            "chr1\t1\t{}\t1\n",
            "T".repeat(sequence.matches("CG").count())
        )
    );
    let report = read_report(&out, "run");
    let patterns = &report["execution_summary"]["pat"];
    assert_eq!(patterns["path"], "methylation.pat.gz");
    assert_eq!(patterns["index_path"], "methylation.pat.gz.csi");
    assert_eq!(patterns["molecules"], 1);
    assert!(patterns.get("sha256").is_none());
    assert!(patterns.get("index_sha256").is_none());
    let replay = work.path().join("export");
    let result = export(
        &reference,
        &out.join("mapping.citlali-fragments"),
        &replay,
        &["--emit", "coverage,pat"],
    );
    cli::assert_success(&result);
    assert_lists_outputs(&result, &replay);
    for file in [
        "methylation.pat.gz",
        "methylation.pat.gz.csi",
        "methylation.cov.gz",
    ] {
        assert_eq!(
            fs::read(out.join(file)).unwrap(),
            fs::read(replay.join(file)).unwrap(),
            "{file}"
        );
    }
    let pat_only = work.path().join("pat-only");
    cli::assert_success(&export(
        &reference,
        &out.join("mapping.citlali-fragments"),
        &pat_only,
        &["-e", "pat", "--no-mbias"],
    ));
    assert_eq!(
        fs::read(pat_only.join("methylation.pat.gz")).unwrap(),
        fs::read(&pat).unwrap()
    );
    let pat_report = read_report(&pat_only, "export");
    assert!(pat_report["execution_summary"]["coverage"].is_null());
    assert!(pat_report["execution_summary"].get("mbias").is_none());
    assert!(!pat_only.join("methylation.cov.gz").exists());
    assert!(!pat_only.join("alignments.bam").exists());
    // On the overlapped mates, exclude the first CpG from both observations.
    // The saved fragment still knows its old extent, but PAT starts at CpG 2.
    let cutoff = sequence.find("CG").unwrap() + 2;
    let left = format!("{cutoff},0");
    let opposite_tail = format!("0,{cutoff}");
    let masked = work.path().join("end-excluded");
    cli::assert_success(&export(
        &reference,
        &out.join("mapping.citlali-fragments"),
        &masked,
        &[
            "--emit",
            "pat",
            "--ignore",
            &left,
            "--ignore-3p",
            &opposite_tail,
        ],
    ));
    let masked_pat = masked.join("methylation.pat.gz");
    let mut masked_lines = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(&masked_pat).unwrap())
        .read_to_string(&mut masked_lines)
        .unwrap();
    let masked_row = format!(
        "chr1\t2\t{}\t1",
        "T".repeat(sequence.matches("CG").count() - 1)
    );
    assert_eq!(masked_lines.trim_end(), masked_row);
    let index = noodles_csi::fs::read(masked.join("methylation.pat.gz.csi")).unwrap();
    let mut indexed =
        noodles_csi::io::IndexedReader::new(fs::File::open(&masked_pat).unwrap(), index);
    let region = "chr1:2-2".parse().unwrap();
    let rows: Vec<_> = indexed
        .query(&region)
        .unwrap()
        .map(|row| row.unwrap().as_ref().to_owned())
        .collect();
    assert_eq!(rows, [masked_row]);
    let plain = work.path().join("plain");
    cli::assert_success(&export(
        &reference,
        &out.join("mapping.citlali-fragments"),
        &plain,
        &[],
    ));
    assert!(read_report(&plain, "export")["execution_summary"]
        .get("pat")
        .is_none());
    assert!(!plain.join("methylation.pat.gz").exists());
}

#[test]
fn cpg_coverage_and_report_count_both_strands_next_to_unknown_reference_bases() {
    use std::io::Read;

    let work = tempfile::tempdir().unwrap();
    let fasta = work.path().join("reference.fa");
    let reference = work.path().join("reference");
    let (left, right) = PAIRED_REFERENCE.split_at(32);
    let reference_bases = [left, b"NCGN", right].concat();
    fs::write(
        &fasta,
        [b">chr1\n".as_slice(), &reference_bases, b"\n"].concat(),
    )
    .unwrap();
    cli::assert_success(&prepare_command(&fasta, &reference, &["--indexes", "meth"]));

    let r1 = work.path().join("r1.fq");
    let r2 = work.path().join("r2.fq");
    let emit = ["--emit", "coverage,cpg-report"];
    for (label, direction, unconverted, converted, offset, strand) in [
        ("forward", "directional", b'C', b'T', 1, '+'),
        ("reverse", "pbat", b'G', b'A', 2, '-'),
    ] {
        let read: Vec<_> = reference_bases
            .iter()
            .map(|&base| match base {
                b'N' => b'A',
                other if other == unconverted => converted,
                other => other,
            })
            .collect();
        write_pair([&r1, &r2], [&read, &reverse_complement(&read)]);
        let out = work.path().join(format!("run-{label}"));
        cli::assert_success(&run_read(
            "meth",
            &reference,
            [&r1, &r2],
            &out,
            &[&["--direction", direction][..], &emit].concat(),
        ));
        let replay = work.path().join(format!("export-{label}"));
        cli::assert_success(&export(
            &reference,
            &out.join("mapping.citlali-fragments"),
            &replay,
            &emit,
        ));

        let position = left.len() + offset + 1;
        for (file, row) in [
            (
                "methylation.cov.gz",
                format!("chr1\t{position}\t{position}\t0.000000\t0\t1"),
            ),
            (
                "methylation.CpG_report.txt.gz",
                format!("chr1\t{position}\t{strand}\t0\t1\tCG\tCGN"),
            ),
        ] {
            assert_same_file(file, &out, &replay);
            let mut contents = String::new();
            flate2::read::MultiGzDecoder::new(fs::File::open(out.join(file)).unwrap())
                .read_to_string(&mut contents)
                .unwrap();
            assert!(contents.lines().any(|line| line == row), "missing {row}");
        }
    }
}

#[test]
fn cx_report_matches_stranded_callable_totals_and_saved_export() {
    use std::collections::BTreeMap;
    use std::io::Read;

    let work = tempfile::tempdir().unwrap();
    let fasta = work.path().join("reference.fa");
    let reference = work.path().join("reference");
    let sequence = std::str::from_utf8(PAIRED_REFERENCE).unwrap();
    fs::write(&fasta, format!(">chr1\n{sequence}\n")).unwrap();
    prepare(&fasta, &reference);

    let converted = sequence.replace('G', "A");
    let reverse = reverse_complement(converted.as_bytes());
    let r1 = work.path().join("r1.fq");
    let r2 = work.path().join("r2.fq");
    write_pair([&r1, &r2], [converted.as_bytes(), &reverse]);
    let out = work.path().join("run");
    cli::assert_success(&run_read(
        "meth",
        &reference,
        [&r1, &r2],
        &out,
        &["--direction", "pbat", "--emit", "coverage,cx-report"],
    ));
    let site_table = out.join("methylation.CX_report.txt.gz");
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(&site_table).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    let report = read_report(&out, "run");
    let execution = &report["execution_summary"];
    assert_eq!(
        execution["cx_report"]["path"],
        "methylation.CX_report.txt.gz"
    );
    assert!(execution["cx_report"].get("sha256").is_none());
    let mut totals = BTreeMap::<String, [u64; 3]>::new();
    for line in text.lines() {
        let x: Vec<_> = line.split('\t').collect();
        assert_eq!(x.len(), 7);
        let pos = x[1].parse::<usize>().unwrap();
        let bases = sequence.as_bytes();
        let context = if x[2] == "+" {
            assert_eq!(bases[pos - 1], b'C');
            if bases[pos] == b'G' {
                "CG"
            } else if bases[pos + 1] == b'G' {
                "CHG"
            } else {
                "CHH"
            }
        } else {
            assert_eq!(x[2], "-");
            assert_eq!(bases[pos - 1], b'G');
            if bases[pos - 2] == b'C' {
                "CG"
            } else if bases[pos - 3] == b'C' {
                "CHG"
            } else {
                "CHH"
            }
        };
        assert_eq!(x[5], context);
        let trinucleotide = if x[2] == "+" {
            sequence[pos - 1..pos + 2].to_owned()
        } else {
            String::from_utf8(reverse_complement(&bases[pos - 3..pos])).unwrap()
        };
        assert_eq!(x[6], trinucleotide);
        let nums: Vec<_> = x[3..5].iter().map(|x| x.parse::<u64>().unwrap()).collect();
        assert!(nums[0] + nums[1] > 0);
        let total = totals.entry(x[5].to_ascii_lowercase()).or_default();
        total[0] += nums[0];
        total[1] += nums[1];
        total[2] += 1;
    }
    for ctx in ["cg", "chg", "chh"] {
        let stats = &execution["methylation_details"]["context_calls"][ctx];
        let found = totals.get(ctx).copied().unwrap_or_default();
        assert_eq!(
            found,
            ["methylated", "unmethylated", "callable_sites"].map(|k| stats[k].as_u64().unwrap())
        );
    }
    assert!(totals.keys().any(|ctx| ctx != "cg"));
    let replay = work.path().join("export");
    let artifact = out.join("mapping.citlali-fragments");
    cli::assert_success(&export(
        &reference,
        &artifact,
        &replay,
        &["--emit", "cx-report"],
    ));
    assert_eq!(
        fs::read(&site_table).unwrap(),
        fs::read(replay.join("methylation.CX_report.txt.gz")).unwrap()
    );
    assert!(!replay.join("methylation.cov.gz").exists());
    let merged = work.path().join("merged");
    cli::assert_success(&export(
        &reference,
        &artifact,
        &merged,
        &["--emit", "merged-coverage"],
    ));
    let mut sums = BTreeMap::<usize, [u64; 2]>::new();
    for x in text
        .lines()
        .map(|line| line.split('\t').collect::<Vec<_>>())
    {
        if x[5] == "CG" {
            let start = x[1].parse::<usize>().unwrap() - usize::from(x[2] == "-");
            let sum = sums.entry(start).or_default();
            sum[0] += x[3].parse::<u64>().unwrap();
            sum[1] += x[4].parse::<u64>().unwrap();
        }
    }
    let expected: String = sums
        .iter()
        .map(|(start, [m, u])| {
            let percent = 100.0 * *m as f64 / (m + u) as f64;
            format!("chr1\t{start}\t{}\t{percent:.6}\t{m}\t{u}\n", start + 1)
        })
        .collect();
    let mut found = String::new();
    let merged_table = merged.join("methylation.merged_CpG.cov.gz");
    flate2::read::MultiGzDecoder::new(fs::File::open(merged_table).unwrap())
        .read_to_string(&mut found)
        .unwrap();
    assert!(!expected.is_empty());
    assert_eq!(found, expected);
    assert!(!merged.join("methylation.cov.gz").exists());
    let genome_wide = work.path().join("genome-wide");
    cli::assert_success(&export(
        &reference,
        &artifact,
        &genome_wide,
        &["--emit", "cpg-report"],
    ));
    let called: BTreeMap<_, _> = text
        .lines()
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .filter(|x| x[5] == "CG")
        .map(|x| {
            (
                x[1].parse::<usize>().unwrap(),
                format!("{}\t{}", x[3], x[4]),
            )
        })
        .collect();
    let mut expected = String::new();
    let mut rows = 0;
    for start in 0..sequence.len() - 1 {
        // Bismark omits a cytosine without a complete trinucleotide.
        if &sequence[start..start + 2] != "CG" || start + 2 == sequence.len() {
            continue;
        }
        let third = &sequence[start + 2..start + 3];
        let counts = |position| called.get(&position).map_or("0\t0", String::as_str);
        expected += &format!(
            "chr1\t{}\t+\t{}\tCG\tCG{third}\n",
            start + 1,
            counts(start + 1)
        );
        rows += 1;
        if start > 0 {
            let third = reverse_complement(&sequence.as_bytes()[start - 1..start]);
            let third = std::str::from_utf8(&third).unwrap();
            expected += &format!(
                "chr1\t{}\t-\t{}\tCG\tCG{third}\n",
                start + 2,
                counts(start + 2)
            );
            rows += 1;
        }
    }
    assert!(!called.is_empty() && called.len() < rows);
    let cpg_report = genome_wide.join("methylation.CpG_report.txt.gz");
    let mut found = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(&cpg_report).unwrap())
        .read_to_string(&mut found)
        .unwrap();
    assert_eq!(found, expected);
    let genome_report = read_report(&genome_wide, "export");
    let summary = &genome_report["execution_summary"]["cpg_report"];
    assert_eq!(summary["path"], "methylation.CpG_report.txt.gz");
    assert!(summary.get("sha256").is_none());
    assert_eq!(summary["sites"], rows);
    let replay_report = read_report(&replay, "export");
    assert!(replay_report["execution_summary"]["coverage"].is_null());
    assert!(replay_report["execution_summary"]
        .get("coverage_sha256")
        .is_none());
    assert_eq!(execution["methylation_sites"], called.len());
    let merged_report = read_report(&merged, "export");
    let table = &merged_report["execution_summary"]["merged_coverage"];
    assert_eq!(table["path"], "methylation.merged_CpG.cov.gz");
    assert!(table.get("sha256").is_none());
    for report_only in [replay_report, genome_report, merged_report] {
        let summary = &report_only["execution_summary"];
        assert_eq!(summary["methylation_sites"], 0);
        let mut expected = execution["methylation_details"].clone();
        if summary["cx_report"].is_null() {
            // The sites of the other contexts are not kept apart, only their calls.
            for context in ["chg", "chh", "unresolved"] {
                assert!(expected["context_calls"][context]["callable_sites"].is_u64());
                expected["context_calls"][context]["callable_sites"] = Value::Null;
            }
        }
        assert_eq!(summary["methylation_details"], expected);
    }
    let cx_only_run = work.path().join("run-cx-only");
    cli::assert_success(&run_read(
        "meth",
        &reference,
        [&r1, &r2],
        &cx_only_run,
        &["--direction", "pbat", "--emit", "cx-report"],
    ));
    let report = read_report(&cx_only_run, "run");
    assert_eq!(report["execution_summary"]["methylation_sites"], 0);
    assert_same_file("methylation.CX_report.txt.gz", &out, &cx_only_run);
    assert!(!cx_only_run.join("methylation.cov.gz").exists());

    let plain = work.path().join("plain");
    cli::assert_success(&export(&reference, &artifact, &plain, &[]));
    assert!(!plain.join("methylation.CX_report.txt.gz").exists());
    assert_eq!(
        fs::read(out.join("methylation.cov.gz")).unwrap(),
        fs::read(plain.join("methylation.cov.gz")).unwrap()
    );
}

#[cfg(unix)]
#[test]
fn published_files_and_directories_follow_the_umask() {
    use std::os::unix::fs::PermissionsExt;

    fn mode(path: &Path) -> u32 {
        fs::metadata(path).unwrap().permissions().mode() & 0o777
    }
    fn check(path: &Path, expected: [u32; 2]) {
        assert_eq!(
            mode(path),
            expected[usize::from(path.is_dir())],
            "{}",
            path.display()
        );
        if path.is_dir() {
            for entry in fs::read_dir(path).unwrap() {
                check(&entry.unwrap().path(), expected);
            }
        }
    }

    let work = tempfile::tempdir().unwrap();
    let reference = sample_reference();
    let reads = [work.path().join("R1.fq"), work.path().join("R2.fq")];
    let reads = reads.each_ref().map(|p| p.as_path());
    write_pair(
        reads,
        [PAIRED_REFERENCE, &reverse_complement(PAIRED_REFERENCE)],
    );
    let directory = work.path().join("plain");
    fs::create_dir(&directory).unwrap();
    let expected = [mode(reads[0]), mode(&directory)];

    let [dna, meth, exported, calibrated] =
        ["dna", "meth", "export", "calibrate"].map(|name| work.path().join(name));
    let emit = [
        "--emit",
        "bam,coverage,pat,cx-report,cpg-report,merged-coverage",
    ];
    cli::assert_success(&run_read("dna", &reference, reads, &dna, &[]));
    let options = [&["--direction", "directional"], &emit[..]].concat();
    cli::assert_success(&run_read("meth", &reference, reads, &meth, &options));
    let artifact = meth.join("mapping.citlali-fragments");
    cli::assert_success(&export(&reference, &artifact, &exported, &emit));
    let calibration = Command::new(binary())
        .args(["calibrate", "meth", "--direction", "directional", "-r"])
        .arg(&reference)
        .arg("--r1")
        .arg(reads[0])
        .arg("--r2")
        .arg(reads[1])
        .arg("-o")
        .arg(&calibrated)
        .args(["--threads", "1", "--mem", "512MiB", "--pairs", "1"])
        .output()
        .unwrap();
    cli::assert_success(&calibration);
    for output in [reference, dna, meth, exported, calibrated] {
        check(&output, expected);
    }
}

#[test]
fn export_and_run_accept_threads_and_produce_identical_outputs_across_thread_counts() {
    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference();
    let top: Vec<_> = PAIRED_REFERENCE
        .iter()
        .map(|&base| if base == b'C' { b'T' } else { base })
        .collect();
    let r1 = dir.path().join("r1.fq");
    let r2 = dir.path().join("r2.fq");
    write_pair([&r1, &r2], [&top[..40], &reverse_complement(&top[20..60])]);

    let emit = [
        "--emit",
        "bam,coverage,merged-coverage,cpg-report,cx-report,pat",
    ];
    let [run_t1, run_t2, run_t4] = ["1", "2", "4"].map(|t| {
        let out = dir.path().join(format!("run-t{t}"));
        cli::assert_success(&run_read(
            "meth",
            &reference,
            [&r1, &r2],
            &out,
            &[&["--direction", "directional", "--threads", t], &emit[..]].concat(),
        ));
        out
    });

    let artifact = run_t1.join("mapping.citlali-fragments");
    failure(
        export(
            &reference,
            &artifact,
            &dir.path().join("bad-t0"),
            &["-t", "0"],
        ),
        1,
        "threads",
    );

    let export_dirs: Vec<_> = [1, 2, 4, 8]
        .into_iter()
        .map(|t| {
            let out = dir.path().join(format!("export-t{t}"));
            let t_str = t.to_string();
            let args = [&["-t", t_str.as_str()], &emit[..]].concat();
            cli::assert_success(&export(&reference, &artifact, &out, &args));
            out
        })
        .collect();

    let byte_exact_files = [
        "methylation.pat.gz",
        "methylation.pat.gz.csi",
        "methylation.cov.gz",
        "methylation.merged_CpG.cov.gz",
        "methylation.CpG_report.txt.gz",
        "methylation.CX_report.txt.gz",
    ];
    for other in [&run_t2, &run_t4] {
        assert_same_file("mapping.citlali-fragments", other, &run_t1);
    }
    for other in [&run_t2, &run_t4].into_iter().chain(export_dirs.iter()) {
        assert_same_file("alignments.bam", other, &run_t1);
        assert_same_file("alignments.bam.bai", other, &run_t1);
        for name in byte_exact_files {
            assert_eq!(
                fs::read(other.join(name)).unwrap(),
                fs::read(run_t1.join(name)).unwrap(),
                "{name} differed for {}",
                other.display()
            );
        }
    }
}

#[test]
fn output_defaults_resolve_per_assay_and_explicit_outputs_replace_them() {
    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference();
    let reads = [dir.path().join("R1.fq"), dir.path().join("R2.fq")];
    let reads = reads.each_ref().map(|path| path.as_path());
    write_pair(
        reads,
        [PAIRED_REFERENCE, &reverse_complement(PAIRED_REFERENCE)],
    );

    let dna = dir.path().join("dna");
    cli::assert_success(&run_read("dna", &reference, reads, &dna, &[]));
    assert!(dna.join("alignments.bam").is_file());
    assert!(!dna.join("methylation.cov.gz").exists());

    let bad = dir.path().join("invalid");
    failure(
        run_read("dna", &reference, reads, &bad, &["--emit", "bam,coverage"]),
        2,
        "invalid value",
    );
    assert!(!bad.exists());

    let meth = dir.path().join("meth");
    cli::assert_success(&run_read(
        "meth",
        &reference,
        reads,
        &meth,
        &["--direction", "directional"],
    ));
    assert!(meth.join("alignments.bam").is_file());
    assert!(meth.join("methylation.cov.gz").is_file());

    let replay = dir.path().join("replay");
    let result = export(
        &reference,
        &meth.join("mapping.citlali-fragments"),
        &replay,
        &["--emit", "cx-report"],
    );
    cli::assert_success(&result);
    assert_lists_outputs(&result, &replay);
    assert!(replay.join("methylation.CX_report.txt.gz").is_file());
    assert!(!replay.join("methylation.cov.gz").exists());
    assert!(!replay.join("alignments.bam").exists());
}

#[test]
fn bam_nm_and_md_report_ambiguous_bases_as_differences() {
    use noodles_sam::alignment::record::data::field::Tag;
    use noodles_sam::alignment::record_buf::data::field::Value;

    let mut bases = *b"GCGACTTTTCTCAAATTAAGTTGCTAGCGGAAGTCCTTAATGGCAATCGTGGCAAGTGATCGAATACATGTTGCCAGTATAGGGTTATACATATCGTTGTCGGCAACGTAAGGAATAAGTC";
    let mut read = bases;
    // C/T conversion, two equal ambiguous symbols, a compatible ambiguous
    // read base, and an N on only one side in each direction.
    for (i, reference, observed) in [
        (30, b'C', b'T'),
        (50, b'N', b'N'),
        (60, b'R', b'R'),
        (70, b'A', b'R'),
        (80, b'N', b'A'),
        (90, b'C', b'N'),
    ] {
        bases[i] = reference;
        read[i] = observed;
    }
    bases.make_ascii_lowercase();
    read.make_ascii_lowercase();
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let fasta = root.join("genome.fa");
    let reads = root.join("reads.fq");
    let reference = root.join("ref");
    fs::write(
        &fasta,
        format!(">chr1\n{}\n", std::str::from_utf8(&bases).unwrap()),
    )
    .unwrap();
    fs::write(
        &reads,
        format!(
            "@read\n{}\n+\n{}\n",
            std::str::from_utf8(&read).unwrap(),
            "I".repeat(read.len())
        ),
    )
    .unwrap();
    prepare(&fasta, &reference);

    for mode in ["dna", "meth"] {
        let mapped = root.join(mode);
        let replayed = root.join(format!("{mode}-export"));
        let mut command = Command::new(binary());
        command
            .args(["run", mode, "-t", "1", "-m", "512MiB"])
            .arg("-r")
            .arg(&reference)
            .arg("-1")
            .arg(&reads)
            .arg("-o")
            .arg(&mapped);
        if mode == "meth" {
            command.args(["-d", "directional"]);
        }
        cli::assert_success(&command.output().unwrap());
        cli::assert_success(&export(
            &reference,
            &mapped.join("mapping.citlali-fragments"),
            &replayed,
            &[],
        ));
        assert_same_file("alignments.bam", &mapped, &replayed);
        if mode == "meth" {
            assert_same_file("methylation.cov.gz", &mapped, &replayed);
        }

        let mut bam = noodles_bam::io::reader::Builder
            .build_from_path(mapped.join("alignments.bam"))
            .unwrap();
        let header = bam.read_header().unwrap();
        let mut records = bam.record_bufs(&header);
        let record = records.next().unwrap().unwrap();
        assert!(records.next().is_none());
        assert!(!record.flags().is_unmapped() && !record.flags().is_reverse_complemented());
        assert_eq!(record.alignment_start().unwrap().get(), 1);
        assert_eq!(
            record
                .data()
                .get(&Tag::EDIT_DISTANCE)
                .and_then(Value::as_int),
            Some(6),
            "{mode}",
        );
        assert_eq!(
            record.data().get(&Tag::MISMATCHED_POSITIONS),
            Some(&Value::from("30C19N9R9A9N9C30")),
            "{mode}",
        );
    }
}

#[test]
fn non_conversion_gates_every_product_and_replay_starts_unfiltered() {
    use std::io::Read;
    let temp = tempfile::tempdir().unwrap();
    let at = |name: &str| temp.path().join(name);
    let reference = sample_reference();
    let (r1, r2) = (at("1.fq"), at("2.fq"));
    let reads = [r1.as_path(), r2.as_path()];
    write_pair(
        reads,
        [PAIRED_REFERENCE, &reverse_complement(PAIRED_REFERENCE)],
    );
    let products = "bam,coverage,merged-coverage,cpg-report,cx-report,pat";
    let flag = "--filter-non-conversion";
    let run = |name, extra: &[&str]| {
        let mut args = vec!["-d", "directional", "-e", products];
        args.extend(extra);
        cli::assert_success(&run_read("meth", &reference, reads, &at(name), &args));
        read_report(&at(name), "run")
    };
    let off = run("off", &[]);
    let on = run("on", &[flag]);
    let archive = "mapping.citlali-fragments";
    assert_same_file(archive, &at("on"), &at("off"));
    assert_same_file("alignments.bam", &at("on"), &at("off"));
    assert_eq!(off["mapping_summary"], on["mapping_summary"]);
    for key in [
        "mbias",
        "molecule_summary",
        "methylation_confidence_rejected_fragments",
    ] {
        assert_eq!(on["execution_summary"][key], off["execution_summary"][key]);
    }
    let before = &off["execution_summary"]["methylation_details"];
    let after = &on["execution_summary"]["methylation_details"];
    let qc = &after["non_conversion"];
    assert_eq!(qc["evaluated_representatives"], 1);
    assert_eq!(qc["pre_filter"], before["non_conversion"]["pre_filter"]);
    assert!(before["non_conversion"].get("applied_filter").is_none());
    assert_eq!(qc["applied_filter"]["fraction"], 1.0);
    for ctx in ["cg", "chg", "chh"] {
        for state in ["methylated", "unmethylated"] {
            assert_eq!(
                qc["applied_filter"]["removed_calls"][ctx][state],
                before["context_calls"][ctx][state]
            );
            assert_eq!(after["context_calls"][ctx][state], 0);
        }
    }
    assert_eq!(
        after["cpg_coverage"]["reference_cpgs"],
        before["cpg_coverage"]["reference_cpgs"]
    );
    assert_eq!(after["cpg_coverage"]["forward"]["fraction"], 0.0);
    assert_eq!(after["site_depth_histogram"], serde_json::json!({}));
    let text = |file| {
        let mut text = String::new();
        flate2::read::MultiGzDecoder::new(fs::File::open(at("on").join(file)).unwrap())
            .read_to_string(&mut text)
            .unwrap();
        text
    };
    let files = [
        "methylation.cov.gz",
        "methylation.merged_CpG.cov.gz",
        "methylation.CX_report.txt.gz",
        "methylation.pat.gz",
    ];
    for file in files {
        assert_eq!(text(file), "");
    }
    let cpg = text("methylation.CpG_report.txt.gz");
    assert!(!cpg.is_empty() && cpg.lines().all(|line| line.contains("\t0\t0\tCG\t")));
    noodles_csi::fs::read(at("on/methylation.pat.gz.csi")).unwrap();

    for (name, original, args) in [
        ("restore", "off", vec!["-e", products]),
        ("again", "on", vec!["-e", products, flag]),
    ] {
        cli::assert_success(&export(
            &reference,
            &at("on").join(archive),
            &at(name),
            &args,
        ));
        let replay = read_report(&at(name), "export");
        let expected = read_report(&at(original), "run");
        for key in [
            "methylation_details",
            "mbias",
            "molecule_summary",
            "per_contig",
        ] {
            assert_eq!(
                replay["execution_summary"][key], expected["execution_summary"][key],
                "{key}"
            );
        }
        for file in files.into_iter().chain([
            "alignments.bam",
            "methylation.CpG_report.txt.gz",
            "methylation.pat.gz.csi",
        ]) {
            assert_same_file(file, &at(name), &at(original));
        }
    }
    for product in [
        "coverage",
        "merged-coverage",
        "cpg-report",
        "cx-report",
        "pat",
        "fragment-length-methylation",
    ] {
        cli::assert_success(&export(
            &reference,
            &at("off").join(archive),
            &at(product),
            &["-e", product, flag, "--no-mbias"],
        ));
        let replay = read_report(&at(product), "export");
        assert_eq!(
            replay["execution_summary"]["methylation_details"]["non_conversion"],
            *qc
        );
        assert!(replay["execution_summary"]["mbias"].is_null());
    }
    let length = fs::read_to_string(at(
        "fragment-length-methylation/methylation.fragment-length.tsv",
    ))
    .unwrap();
    assert!(length
        .lines()
        .skip(1)
        .all(|line| line.ends_with("\t0\t0\t0\t.")));
    let no_archive = run(
        "no-archive",
        &[flag, "--no-fragments", "--no-mbias", "--no-dedup"],
    );
    assert!(!at("no-archive").join(archive).exists());
    assert_eq!(
        no_archive["execution_summary"]["methylation_details"]["non_conversion"],
        *qc
    );

    for path in reads {
        fs::write(path, []).unwrap();
    }
    let empty = run("empty", &[flag]);
    let qc = &empty["execution_summary"]["methylation_details"]["non_conversion"];
    assert_eq!(qc["evaluated_representatives"], 0);
    assert!(qc["applied_filter"]["fraction"].is_null());
    assert!(qc["pre_filter"]["ch"]["fraction"].is_null());
    let html = fs::read_to_string(at("empty/citlali.html")).unwrap();
    for label in ["CH", "CpY"] {
        assert!(html.contains(&format!(
            r#"<th scope="row">{label}</th><td>0</td><td>–</td><td>0</td><td>0</td>"#
        )));
    }
}
