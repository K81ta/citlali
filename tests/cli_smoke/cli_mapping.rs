//! Placement, paired evidence, and confidence through the command line.
use crate::support::{bam, cli, cli_workflow as workflow, sequence};

use citlali::reference::CanonicalReference;
use cli::{binary, command as run, failure, prepare, prepare_output as prepare_command};
use sequence::reverse_complement;
use std::fs;
use std::path::Path;
use std::process::Command;
use workflow::{
    assert_same_file, export, read_report, run_read, sample_reference, write_pair, PAIRED_REFERENCE,
};

fn assert_unplaced_pair(records: &[noodles_bam::Record]) {
    assert_eq!(records.len(), 2);
    for (mate, record) in records.iter().enumerate() {
        let flags = record.flags();
        assert!(flags.is_segmented() && !flags.is_properly_segmented());
        assert_eq!(flags.is_first_segment(), mate == 0);
        assert_eq!(flags.is_last_segment(), mate == 1);
        assert!(flags.is_unmapped() && flags.is_mate_unmapped());
        assert!(record.reference_sequence_id().is_none() && record.alignment_start().is_none());
        assert!(
            record.mate_reference_sequence_id().is_none()
                && record.mate_alignment_start().is_none()
        );
        assert!(record.cigar().is_empty());
        assert_eq!(record.mapping_quality().unwrap().get(), 0);
        assert_eq!(record.template_length(), 0);
    }
}

fn run_mate_gap_case(
    root: &Path,
    gap: usize,
    separate_contigs: bool,
    limits: &[(&str, Option<&str>, bool)],
) {
    let left = &PAIRED_REFERENCE[..32];
    let right = &PAIRED_REFERENCE[PAIRED_REFERENCE.len() - 32..];
    let reads = [root.join("r1.fq"), root.join("r2.fq")];
    let reads = reads.each_ref().map(|p| p.as_path());
    write_pair(reads, [left, &reverse_complement(right)]);
    let mut fasta = b">first\n".to_vec();
    fasta.extend(left);
    fasta.resize(fasta.len() + gap, b'N');
    if separate_contigs {
        fasta.extend(b"\n>second\n");
    }
    fasta.extend(right);
    fasta.push(b'\n');
    let path = root.join("ref.fa");
    fs::write(&path, fasta).unwrap();
    let index = root.join("index");
    prepare(&path, &index);
    for &(name, limit, proper) in limits {
        let out = root.join(name);
        let flags: Vec<_> = limit
            .into_iter()
            .flat_map(|k| ["--max-mate-gap", k])
            .collect();
        cli::assert_success(&run_read("dna", &index, reads, &out, &flags));
        let gap_report = read_report(&out, "run")["mapping_summary"]["max_mate_gap"].clone();
        assert_eq!(gap_report, limit.unwrap_or("1000").parse::<u64>().unwrap());
        let records = bam::pair(&out.join("alignments.bam"));
        // The unsequenced gap contributes to TLEN on one contig, never to a
        // deletion in either mate, even when the configured gap is exceeded.
        let span = if separate_contigs {
            0
        } else {
            i32::try_from(left.len() + gap + right.len()).unwrap()
        };
        for (i, r) in records.iter().enumerate() {
            assert!(!r.flags().is_unmapped());
            assert_eq!(r.flags().is_first_segment(), i == 0);
            assert_eq!(r.template_length(), [span, -span][i]);
            let cigar = r.cigar();
            let mut ops = cigar.iter();
            let op = ops.next().unwrap().unwrap();
            assert_eq!(
                op.kind(),
                noodles_sam::alignment::record::cigar::op::Kind::Match
            );
            assert_eq!(op.len(), [left.len(), right.len()][i]);
            assert!(ops.next().is_none());
            assert_eq!(
                r.reference_sequence_id().unwrap().unwrap(),
                usize::from(i == 1 && separate_contigs)
            );
            assert_eq!(
                r.alignment_start().unwrap().unwrap().get(),
                if i == 0 || separate_contigs {
                    1
                } else {
                    1 + left.len() + gap
                }
            );
            assert_eq!(r.flags().is_properly_segmented(), proper, "{name}");
        }
        if proper {
            let replay = root.join("replay");
            cli::assert_success(&export(
                &index,
                &out.join("mapping.citlali-fragments"),
                &replay,
                &[],
            ));
            assert_eq!(
                read_report(&replay, "export")["mapping_summary"]["max_mate_gap"],
                gap_report
            );
            assert_same_file("alignments.bam", &out, &replay);
        }
    }
}

#[test]
fn empty_reads_are_retained_through_mapping_export_and_calibration() {
    use std::io::{Read as _, Write as _};

    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let reference = sample_reference();
    let execute = |command: &[&str], out: &str, input: &[&str], extra: &[&str]| {
        let result = Command::new(binary())
            .current_dir(root)
            .args(command)
            .arg("-r")
            .arg(&reference)
            .args(["-o", out, "-m", "256MiB", "-t", "1"])
            .args(input)
            .args(extra)
            .output()
            .unwrap();
        cli::assert_success(&result);
    };
    const ADAPTER: &str = "AGATCGGAAGAGCACACGTC";
    for mode in ["dna", "meth"] {
        let mut top = str::from_utf8(PAIRED_REFERENCE).unwrap().to_owned();
        if mode == "meth" {
            top = top.replace('C', "T");
        }
        let left = [&top.as_bytes()[..43], ADAPTER.as_bytes()].concat();
        let right = reverse_complement(&top.as_bytes()[24..]);
        for (file, seqs) in [
            (
                "r1.fq",
                [b"".as_slice(), &left, b"", &left, &top.as_bytes()[9..49]],
            ),
            ("r2.fq", [right.as_slice(), b"", b"", b"", b""]),
        ] {
            let mut file = fs::File::create(root.join(file)).unwrap();
            for (name, read) in ["only-r2", "only-r1", "both-empty", "copy-r1", "plain-r1"]
                .into_iter()
                .zip(seqs)
            {
                let seq = str::from_utf8(read).unwrap();
                let qual = "I".repeat(read.len());
                writeln!(file, "@{name}\n{seq}\n+\n{qual}").unwrap();
            }
        }
        for paired in [false, true] {
            let out = format!("{mode}-{}", if paired { "pe" } else { "se" });
            let output = root.join(&out);
            let mut input = vec!["-1", "r1.fq", "--adapter1", ADAPTER];
            if paired {
                input.extend(["-2", "r2.fq"]);
            }
            let emit = if mode == "meth" {
                input.extend(["-d", "directional"]);
                "bam,coverage"
            } else {
                "bam"
            };
            execute(&["run", mode], &out, &input, &["-e", emit]);
            assert_eq!(
                read_report(&output, "run")["mapping_summary"]["fragments"],
                5
            );

            let mut reader = noodles_bam::io::reader::Builder
                .build_from_path(output.join("alignments.bam"))
                .unwrap();
            let header = reader.read_header().unwrap();
            let mut flags = Vec::new();
            for row in reader.record_bufs(&header) {
                let read = row.unwrap();
                let unmapped = read.flags().is_unmapped();
                assert_eq!(read.sequence().is_empty(), unmapped);
                assert_eq!(read.quality_scores().is_empty(), unmapped);
                assert_eq!(read.cigar().as_ref().is_empty(), unmapped);
                if paired && unmapped != read.flags().is_mate_unmapped() {
                    assert!(read.alignment_start().is_some());
                    assert_eq!(read.alignment_start(), read.mate_alignment_start());
                    assert_eq!(
                        read.reference_sequence_id(),
                        read.mate_reference_sequence_id()
                    );
                }
                flags.push((read.name().unwrap().to_string(), read.flags().bits()));
            }
            flags.sort();
            let actual: Vec<_> = flags
                .iter()
                .map(|(name, flag)| format!("{name}:{flag}"))
                .collect();
            let expected = if paired {
                "both-empty:77 both-empty:141 copy-r1:1097 copy-r1:1157 only-r1:73 only-r1:133 only-r2:101 only-r2:153 plain-r1:73 plain-r1:133"
            } else {
                "both-empty:4 copy-r1:1024 only-r1:0 only-r2:4 plain-r1:0"
            };
            assert_eq!(actual.join(" "), expected, "{out}");

            let replay = root.join(format!("replay-{out}"));
            let archive = output.join("mapping.citlali-fragments");
            cli::assert_success(&export(&reference, &archive, &replay, &["-e", emit]));
            assert_same_file("alignments.bam", &output, &replay);
            if mode != "meth" {
                continue;
            }

            let cov = "methylation.cov.gz";
            assert_same_file(cov, &output, &replay);
            let independent = root.join(format!("independent-{out}"));
            cli::assert_success(&export(
                &reference,
                &archive,
                &independent,
                &["-e", "coverage", "--no-dedup"],
            ));
            // The R1 copy counts once under coordinate grouping and twice without it.
            for (dir, copies) in [(&output, 1), (&independent, 2)] {
                let mut actual = String::new();
                flate2::read::MultiGzDecoder::new(fs::File::open(dir.join(cov)).unwrap())
                    .read_to_string(&mut actual)
                    .unwrap();
                let mut expected = String::new();
                for (pos, dinuc) in PAIRED_REFERENCE.windows(2).enumerate() {
                    let depth = copies * usize::from(pos < 43)
                        + usize::from((9..49).contains(&pos))
                        + usize::from(paired && pos >= 24);
                    if dinuc == b"CG" && depth > 0 {
                        let coordinate = pos + 1;
                        expected +=
                            &format!("chr1\t{coordinate}\t{coordinate}\t0.000000\t0\t{depth}\n");
                    }
                }
                assert_eq!(actual, expected, "{dir:?}");
            }

            let cal = format!("cal-{out}");
            let settings = ["--pairs", "5", "--trim-range", "0:0:1"];
            execute(&["calibrate", "meth"], &cal, &input, &settings);
            let metadata =
                fs::read_to_string(root.join(cal).join("calibrate-metadata.tsv")).unwrap();
            let unit = if paired { "pairs" } else { "reads" };
            assert!(metadata
                .lines()
                .any(|line| line == format!("prefix_observed_{unit}\t5")));
        }
    }
}

#[test]
fn pure_adapter_mates_preserve_raw_bases_and_do_not_mask_a_mapped_partner() {
    use citlali::fragment_record::artifact::ArtifactReader;
    use citlali::runtime::memory::Capacity;
    use std::io::Read as _;

    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let reference = sample_reference();
    let [r1, r2] = [root.join("r1.fq"), root.join("r2.fq")];
    let template: Vec<_> = PAIRED_REFERENCE[..43]
        .iter()
        .map(|&base| if base == b'C' { b'T' } else { base })
        .collect();
    const ADAPTER: &str = "AGATCGGAAGAGCACACGTC";
    let adapter = ADAPTER.as_bytes();
    let reference_data = CanonicalReference::open(&reference).unwrap();
    let memory = Capacity::new(16 << 20).unwrap();
    let options = [
        "-d",
        "directional",
        "--adapter1",
        ADAPTER,
        "--adapter2",
        ADAPTER,
    ];

    for (name, left, right, both) in [
        ("empty", template.as_slice(), &b""[..], false),
        ("adapter", template.as_slice(), adapter, false),
        ("both", adapter, adapter, true),
    ] {
        write_pair([&r1, &r2], [left, right]);
        let out = root.join(name);
        cli::assert_success(&run_read("meth", &reference, [&r1, &r2], &out, &options));
        let archive = out.join("mapping.citlali-fragments");
        let mut reader = ArtifactReader::open(&archive, &reference_data, &memory).unwrap();
        let record = reader.next_record().unwrap().unwrap();
        assert_eq!(record.physical.fragment_length, both.then_some(0));
        assert_eq!(
            record.sources.len(),
            usize::from(!both),
            "only R1 can be placed"
        );
        assert_eq!(record.r1.sequence, left);
        let mate = record.r2.as_ref().unwrap();
        assert_eq!(mate.sequence, right);
        assert_eq!(mate.template_end, 0);
        let mut bam = noodles_bam::io::reader::Builder
            .build_from_path(out.join("alignments.bam"))
            .unwrap();
        let header = bam.read_header().unwrap();
        let reads: Vec<_> = bam.record_bufs(&header).map(Result::unwrap).collect();
        assert_eq!(reads.len(), 2);
        for read in reads {
            let first = read.flags().is_first_segment();
            assert_eq!(read.flags().is_unmapped(), both || !first);
            if read.flags().is_unmapped() {
                assert_eq!(read.sequence().as_ref(), if first { left } else { right });
            } else {
                assert!(read.mapping_quality().is_some_and(|q| q.get() >= 20));
            }
        }
        let replay = root.join(format!("replay-{name}"));
        cli::assert_success(&export(
            &reference,
            &archive,
            &replay,
            &["-e", "bam,coverage"],
        ));
        assert_same_file("alignments.bam", &out, &replay);
        assert_same_file("methylation.cov.gz", &out, &replay);
        let mut coverage = String::new();
        flate2::read::MultiGzDecoder::new(fs::File::open(out.join("methylation.cov.gz")).unwrap())
            .read_to_string(&mut coverage)
            .unwrap();
        let expected = concat!(
            "chr1\t21\t21\t0.000000\t0\t1\n",
            "chr1\t31\t31\t0.000000\t0\t1\n",
            "chr1\t38\t38\t0.000000\t0\t1\n"
        );
        assert_eq!(coverage, if both { "" } else { expected });
        cli::assert_success(
            &Command::new(binary())
                .args(["calibrate", "meth", "-r"])
                .arg(&reference)
                .arg("-1")
                .arg(&r1)
                .arg("-2")
                .arg(&r2)
                .arg("-o")
                .arg(root.join(format!("cal-{name}")))
                .args(options)
                .args([
                    "-t",
                    "1",
                    "-m",
                    "512MiB",
                    "--pairs",
                    "1",
                    "--trim-range",
                    "0:0:1",
                ])
                .output()
                .unwrap(),
        );
    }
}

#[test]
fn ambiguous_reads_keep_the_same_candidate_on_both_strands() {
    use std::fmt::Write as _;

    // All three copies share the seed. Only the last fits every definite
    // base. The first ambiguity run used to stop the forward chain's
    // continuation, so the origin was absent from refinement.
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let fasta = root.join("ref.fa");
    fs::write(
        &fasta,
        concat!(
            ">decoy1\nTAACCGCTATGAACACGGATAAGGAGATAAGGTCGAGGCTTGGGTACCCGCGTCGGAATAAAATCAGGAATCCAGACGCA\n",
            ">decoy2\nTAACCGCTATGAACACGGATAAGGAGATAAGGTCGAGGCCTGGGTACCCGGTTCGGTATAAAATCAGGAGTCTAGACGCA\n",
            ">origin\nTAACCGCTATGAACACGGATAAGGAGATAAGGTCGAGGCTTGGGTACCCGCGTCGGAATAAAATCAGGAGTCTAGACGCA\n"
        ),
    )
    .unwrap();
    let index = root.join("index");
    prepare(&fasta, &index);

    let reads = root.join("reads.fq");
    let forward =
        "TAACCGCTATGAACACGGATRRRRRRATAAGRTCGAGRCTTGGRTACCCRCGTCGRAATAARATCAGRAGTCTRGACGCR";
    let reverse =
        "YGCGTCYAGACTYCTGATYTTATTYCGACGYGGGTAYCCAAGYCTCGAYCTTATYYYYYYATCCGTGTTCATAGCGGTTA";
    let mut fastq = String::new();
    for (name, read) in [("forward", forward), ("reverse", reverse)] {
        writeln!(fastq, "@{name}\n{read}\n+\n{}", "I".repeat(read.len())).unwrap();
    }
    fs::write(&reads, fastq).unwrap();
    let output = root.join("output");
    cli::assert_success(
        &Command::new(binary())
            .args(["run", "dna", "--no-dedup", "-t", "1", "-m", "512MiB"])
            .arg("-r")
            .arg(index)
            .arg("-1")
            .arg(reads)
            .arg("-o")
            .arg(&output)
            .output()
            .unwrap(),
    );

    let records = bam::records(&output.join("alignments.bam"));
    assert_eq!(records.len(), 2);
    assert_eq!(records[0].mapping_quality(), records[1].mapping_quality());
    for record in records {
        let name = record.name().unwrap().to_string();
        assert!(!record.flags().is_unmapped(), "{name}");
        assert_eq!(record.flags().is_reverse_complemented(), name == "reverse");
        assert_eq!(
            record.reference_sequence_id().unwrap().unwrap(),
            2,
            "{name}"
        );
        assert!(record.sequence().iter().eq(forward.bytes()), "{name}");
    }
}

#[test]
fn repetitive_mates_find_the_joint_origin_and_its_competitor() {
    let root = tempfile::tempdir().unwrap();
    let r1 = root.path().join("r1.fq");
    let r2 = root.path().join("r2.fq");
    let reads = [r1.as_path(), r2.as_path()];
    let left = &PAIRED_REFERENCE[..32];
    let right = &PAIRED_REFERENCE[PAIRED_REFERENCE.len() - 32..];
    write_pair(reads, [left, &reverse_complement(right)]);
    let mut fasta = Vec::new();
    // Each end alone has more copies than a single periodic probe used
    // to keep. Only the last contigs can explain both ends in order.
    // Both inner ends must still be eligible at the maximum gap, even
    // when the seed starts are farther apart.
    const GAP: usize = 1000;
    for i in 0..96 {
        fasta.extend(format!(">left-{i}\n").bytes());
        fasta.extend_from_slice(left);
        fasta.extend(format!("\n>right-{i}\n").bytes());
        fasta.extend_from_slice(right);
        fasta.push(b'\n');
    }
    for copies in 1..=2 {
        fasta.extend(format!(">pair-{copies}\n").bytes());
        fasta.extend_from_slice(left);
        fasta.extend_from_slice(&[b'N'; GAP]);
        fasta.extend_from_slice(right);
        fasta.push(b'\n');
        let input = root.path().join("ref.fa");
        let index = root.path().join(format!("index-{copies}"));
        let output = root.path().join(format!("out-{copies}"));
        fs::write(&input, &fasta).unwrap();
        prepare(&input, &index);
        cli::assert_success(&run_read("dna", &index, reads, &output, &[]));
        let mut bam = noodles_bam::io::reader::Builder
            .build_from_path(output.join("alignments.bam"))
            .unwrap();
        let header = bam.read_header().unwrap();
        let records: Vec<_> = bam.records().map(Result::unwrap).collect();
        assert_eq!(records.len(), 2);
        if copies == 2 {
            assert_unplaced_pair(&records);
            continue;
        }
        let id = records[0].reference_sequence_id().unwrap().unwrap();
        assert!(header
            .reference_sequences()
            .get_index(id)
            .unwrap()
            .0
            .starts_with(b"pair-"));
        for (record, start) in records.iter().zip([1, 1 + left.len() + GAP]) {
            assert_eq!(record.reference_sequence_id().unwrap().unwrap(), id);
            assert_eq!(
                usize::from(record.alignment_start().unwrap().unwrap()),
                start
            );
            assert!(record.mapping_quality().unwrap().get() > 0);
        }
    }
}

#[test]
fn long_insert_is_proper_at_the_configured_inner_gap() {
    let root = tempfile::tempdir().unwrap();
    run_mate_gap_case(
        root.path(),
        1200,
        false,
        &[
            ("default", None, false),
            ("one-short", Some("1199"), false),
            ("exact", Some("1200"), true),
        ],
    );
}

#[test]
fn file_backed_length_counts_survive_run_export_and_calibration() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let index = root.join("index");
    let genome = winner_reference(root, None);
    // A resolved insert beyond the in-memory histogram prefix. Its counts
    // remain live after sorting, including across calibration settings.
    let mut insert = genome[100..655].to_vec();
    for base in &mut insert {
        if *base == b'C' {
            *base = b'T';
        }
    }
    let paths = [root.join("r1.fq"), root.join("r2.fq")];
    let reads = paths.each_ref().map(|p| p.as_path());
    write_pair(reads, [&insert[..300], &reverse_complement(&insert[255..])]);
    let scratch = root.join("shared");
    fs::create_dir(&scratch).unwrap();
    fs::write(scratch.join("keep"), b"other sample").unwrap();
    let options = [
        "-d",
        "directional",
        "--adapter",
        "none",
        "-T",
        scratch.to_str().unwrap(),
    ];
    let out = root.join("run");
    cli::assert_success(&run_read("meth", &index, reads, &out, &options));
    let replay = root.join("replay");
    fs::create_dir(&replay).unwrap();
    // The same empty directory may have different spellings for -o and -T.
    let alias = scratch.join("..").join("replay");
    cli::assert_success(&export(
        &index,
        &out.join("mapping.citlali-fragments"),
        &replay,
        &["-T", alias.to_str().unwrap()],
    ));
    for (path, action) in [(&out, "run"), (&replay, "export")] {
        let mapping = &read_report(path, action)["mapping_summary"];
        assert_eq!(mapping["insert_sizes"]["555"], 1);
        assert_eq!(mapping["fragment_lengths"]["median_bp"], 555);
    }
    assert_same_file("methylation.cov.gz", &out, &replay);
    let cal = root.join("cal");
    cli::assert_success(
        &Command::new(binary())
            .args(["calibrate", "meth"])
            .args(options)
            .args(["--pairs", "1", "--trim-range", "0:1:1", "-t", "1", "-r"])
            .arg(&index)
            .arg("-1")
            .arg(reads[0])
            .arg("-2")
            .arg(reads[1])
            .arg("-o")
            .arg(&cal)
            .output()
            .unwrap(),
    );
    let table = fs::read_to_string(cal.join("calibrate-distributions.tsv")).unwrap();
    assert!(
        table
            .lines()
            .filter(|line| line.ends_with("\tmapped_fragment_length_bp\t\"555\"\t1"))
            .count()
            > 1
    );
    assert_eq!(fs::read(scratch.join("keep")).unwrap(), b"other sample");
    assert_eq!(fs::read_dir(scratch).unwrap().count(), 1);
}

#[test]
fn raising_mate_gap_does_not_merge_unrelated_contigs() {
    let root = tempfile::tempdir().unwrap();
    run_mate_gap_case(root.path(), 1200, true, &[("raised", Some("5000"), false)]);
}

#[test]
fn genomic_tails_distinguish_copies_with_a_perfect_bisulfite_overlap() {
    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("ref.fa");
    let reference = dir.path().join("index");
    let output = dir.path().join("result");
    let first = dir.path().join("r1.fq");
    let second = dir.path().join("r2.fq");
    let middle = b"AGTTGCTCTGAGACACTATGGAACTGTGCACAAATTAGGCACGGAGTTTCTTGACTCAACCGAT";
    let mut template = [PAIRED_REFERENCE, middle, PAIRED_REFERENCE].concat();
    fs::write(&fasta, [b">copies\n".as_slice(), &template, b"\n"].concat()).unwrap();
    prepare(&fasta, &reference);

    template
        .iter_mut()
        .filter(|b| **b == b'C')
        .for_each(|b| *b = b'T');
    // Both reads cross from an identical repeat into distinct genomic sequence.
    let len = PAIRED_REFERENCE.len() + 8;
    let start = template.len() - len;
    let paths = [first.as_path(), second.as_path()];
    write_pair(
        paths,
        [&template[..len], &reverse_complement(&template[start..])],
    );
    cli::assert_success(&run_read(
        "meth",
        &reference,
        paths,
        &output,
        &["--direction", "directional"],
    ));
    let starts = bam::pair(&output.join("alignments.bam"))
        .map(|record| record.alignment_start().unwrap().unwrap().get());
    assert_eq!(starts, [1, start + 1]);
    let report = read_report(&output, "run");
    assert_eq!(
        report["mapping_summary"]["counts"]["physical"]["short_insert"],
        0
    );
}

#[test]
fn repetitive_seeds_retain_their_raw_offsets_after_reference_supported_read_through() {
    let root = tempfile::tempdir().unwrap();
    let reference = root.path().join("ref");
    let input = root.path().join("copies.fa");
    let template = "TGGGTTAACCATTCGCTCCAGCGTCATGAAAG";
    let mut copies = String::new();
    // Enough copies for a subsampled posting list in either orientation.
    for i in 0..1050 {
        copies.push_str(&format!(">copy{i}\n{template}\n"));
    }
    fs::write(&input, copies).unwrap();
    prepare(&input, &reference);
    let output = root.path().join("out");
    let r1 = root.path().join("r1.fq");
    let r2 = root.path().join("r2.fq");
    // Only ten paired bases meet the direct-overlap quality floor. R1
    // therefore seeds in reverse order before the short length is known.
    for (path, bases, quality, tail) in [
        (
            &r1,
            reverse_complement(template.as_bytes()),
            "*".repeat(22) + "IIIIIIIIII",
            73,
        ),
        (&r2, template.as_bytes().to_vec(), "I".repeat(32), 118),
    ] {
        let prefix = String::from_utf8(bases).unwrap();
        fs::write(
            path,
            format!(
                "@read\n{prefix}{}\n+\n{quality}{}\n",
                "N".repeat(tail),
                "!".repeat(tail)
            ),
        )
        .unwrap();
    }
    cli::assert_success(&run_read("dna", &reference, [&r1, &r2], &output, &[]));
    let report = read_report(&output, "run");
    let counts = &report["mapping_summary"]["counts"];
    assert_eq!(counts["physical"]["reference_resolved"], 1);
    assert_eq!(counts["physical"]["short_insert"], 1);
    assert_eq!(counts["equal_best_distinct_identity"], 0);
    assert_eq!(report["mapping_summary"]["mapped"], 0);
    assert_unplaced_pair(&bam::pair(&output.join("alignments.bam")));
}

#[test]
fn copied_primers_cannot_establish_a_genomic_insert() {
    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference();
    let r1 = dir.path().join("r1.fq");
    let r2 = dir.path().join("r2.fq");
    let paths = [r1.as_path(), r2.as_path()];
    let adapter = b"AGATCGGAAGAGC";
    let template = &PAIRED_REFERENCE[9..59];
    let first = [template, adapter].concat();
    let second = [reverse_complement(template).as_slice(), adapter].concat();
    write_pair(paths, [&first, &second]);
    // The adapters establish the same physical length in both runs.
    // Without both copies of both primers, the last case has no base left.
    for (name, lengths, three, expected_mapped) in [
        ("short", "8,10", "10,8", true),
        ("5p-only", "18,32", "0", true),
        ("both-copies", "18,32", "32,18", false),
    ] {
        let output = dir.path().join(name);
        cli::assert_success(&run_read(
            "meth",
            &reference,
            paths,
            &output,
            &[
                "--direction",
                "pbat",
                "--trim",
                lengths,
                "--trim-3p",
                three,
                "--end-3p",
                "fragment",
                "--adapter1",
                "AGATCGGAAGAGC",
                "--adapter2",
                "AGATCGGAAGAGC",
            ],
        ));
        let records = bam::pair(&output.join("alignments.bam"));
        for record in records {
            assert_eq!(!record.flags().is_unmapped(), expected_mapped, "{name}");
        }
    }
}

#[test]
fn converted_seed_decoys_cannot_make_a_true_tie_confident() {
    use noodles_sam::alignment::record::cigar::op::Kind;
    use std::io::Read;

    let root = tempfile::tempdir().unwrap();
    let true_copy = b"GTGGTCGCTGCGTGAGTTCGCCCCCCACGCATATTCGCAGCAACTTCACGTTCTAACGTTGAGAATCTAGCGAGGG\
        GGTGGCCTCAGCCGAATTTCCCAGTCGTCTGATAGCGACGTGAAGCCGTTAGGCCACAGATCGCATGCTTTCCTCA\
        ATTGCTGTACGCGACTGTACCACACTGAGATGTGCCGAAACTCACTAAGCCTATATGATATCGGTATCCGTCTGAC\
        TGGCCTGCAAAGCTCACCTGGACTTGTTCACGGTCTGTGGGCCTTCGCAGTTAAATCTGGATTTGTAAGGAGCCCT\
        ATAATGTGGAAAAGGACGCCTGATGCGTCAACGCCTGTGAGGCTCCTTGTTCCAAGAAGTTGGCCCTGCCGCGCAT\
        TTAGG";
    let seed_decoy: Vec<_> = true_copy
        .iter()
        .map(|&b| if b == b'C' { b'T' } else { b })
        .collect();
    let mut pbat_query = true_copy.to_vec();
    for (base, following) in pbat_query.iter_mut().zip(&true_copy[1..]) {
        if *base == b'C' && *following != b'G' {
            *base = b'T';
        }
    }
    assert_eq!(true_copy[180], b'G');
    pbat_query[180] = b'A';
    let pbat_first = reverse_complement(&pbat_query[164..265]);
    let directional_second = reverse_complement(&true_copy[164..265]);

    let files = [root.path().join("tie-r1.fq"), root.path().join("tie-r2.fq")];
    let reads = [files[0].as_path(), files[1].as_path()];
    for (case, tied, decoys) in [
        ("late", true, 6),
        ("early", true, 6),
        ("unique", false, 0),
        // C/T changes the digest but preserves the three-letter score.
        ("conversion-only", true, 6),
        ("late-high", true, 148),
    ] {
        let mut fasta = [b">true-a\n", true_copy.as_slice(), b"\n"].concat();
        if case == "early" {
            fasta.extend([b">true-b\n", true_copy.as_slice(), b"\n"].concat());
        }
        for i in 0..decoys {
            fasta.extend(format!(">decoy-{i}\n").bytes());
            fasta.extend_from_slice(&seed_decoy);
            fasta.push(b'\n');
        }
        if case.starts_with("late") {
            fasta.extend([b">true-b\n", true_copy.as_slice(), b"\n"].concat());
        }
        let path = root.path().join(format!("{case}.fa"));
        let reference = root.path().join(format!("{case}-reference"));
        fs::write(&path, fasta).unwrap();
        prepare(&path, &reference);
        let canonical = CanonicalReference::open(&reference).unwrap();
        let modes: &[&str] = if case == "late-high" {
            &["pbat"]
        } else {
            &["directional", "pbat"]
        };
        for &mode in modes {
            let mut options = vec!["--direction", mode];
            if mode == "pbat" {
                // Both mates observe the substitution that divides the converted match.
                write_pair(reads, [&pbat_first, &pbat_query[120..221]]);
                options.extend(["--trim", "4", "--ignore", "6"]);
            } else {
                write_pair(reads, [&true_copy[120..221], &directional_second]);
            }
            let output = root.path().join(format!("{case}-{mode}-output"));
            cli::assert_success(&run_read("meth", &reference, reads, &output, &options));
            let mut bam = noodles_bam::io::reader::Builder
                .build_from_path(output.join("alignments.bam"))
                .unwrap();
            bam.read_header().unwrap();
            let records: Vec<_> = bam.records().map(Result::unwrap).collect();
            assert_eq!(records.len(), 2, "{case} {mode}");
            if tied {
                assert_unplaced_pair(&records);
            } else {
                for (record, pos) in records.iter().zip([121, 165]) {
                    let contig = record.reference_sequence_id().unwrap().unwrap();
                    assert_eq!(canonical.contigs()[contig].name, "true-a");
                    let leading_clip = record.cigar().iter().next().unwrap().unwrap();
                    let offset = if leading_clip.kind() == Kind::SoftClip {
                        leading_clip.len()
                    } else {
                        0
                    };
                    assert_eq!(
                        usize::from(record.alignment_start().unwrap().unwrap()) - offset,
                        pos,
                        "{case} {mode}"
                    );
                    let mapq = record.mapping_quality().unwrap().get();
                    assert!(mapq >= 20, "{case} {mode} MAPQ {mapq}");
                }
            }
            let mut coverage = String::new();
            flate2::read::MultiGzDecoder::new(
                fs::File::open(output.join("methylation.cov.gz")).unwrap(),
            )
            .read_to_string(&mut coverage)
            .unwrap();
            let withheld = tied;
            let report = read_report(&output, "run");
            assert_eq!(
                report["mapping_summary"]["mapped"],
                u64::from(!tied),
                "{case} {mode}"
            );
            assert_eq!(
                report["mapping_summary"]["counts"]["equal_best_distinct_identity"], 0,
                "{case} {mode}"
            );
            assert_eq!(
                coverage.is_empty(),
                withheld,
                "{case} {mode}: only the unique fragment contributes coverage"
            );
            let html = fs::read_to_string(output.join("citlali.html")).unwrap();
            assert_eq!(
                html.contains("No CpG has a methylated or unmethylated call."),
                withheld,
                "{case} {mode}"
            );
        }
    }
}

#[test]
fn tied_pbat_chimera_counts_only_the_fixed_source_once_across_copies() {
    use std::io::Read;

    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("ref.fa");
    let reference = dir.path().join("reference");
    let fixed = std::str::from_utf8(PAIRED_REFERENCE).unwrap();
    let repeated = "TTAATCGGCATCGCCGGTTAACTCAGACTACCAGGAATAGACCCTCGGCCAATAACTCAACGGGCCCT";
    fs::write(
        &fasta,
        format!(">fixed\n{fixed}\n>a\n{repeated}\n>b\n{repeated}\n"),
    )
    .unwrap();
    prepare(&fasta, &reference);
    let sequence = format!("{fixed}{repeated}").replace('G', "A");
    let reverse = reverse_complement(sequence.as_bytes());
    let paths = [dir.path().join("r1.fq"), dir.path().join("r2.fq")];
    for (path, read) in paths
        .iter()
        .zip([sequence.as_str(), std::str::from_utf8(&reverse).unwrap()])
    {
        let quality = "I".repeat(read.len());
        fs::write(
            path,
            format!("@first\n{read}\n+\n{quality}\n@second\n{read}\n+\n{quality}\n"),
        )
        .unwrap();
    }
    let out = dir.path().join("out");
    cli::assert_success(&run_read(
        "meth",
        &reference,
        paths.each_ref().map(|p| p.as_path()),
        &out,
        &["--direction", "pbat", "--trim", "6"],
    ));
    let report = read_report(&out, "run");
    assert_eq!(
        report["mapping_summary"]["counts"]["equal_best_distinct_identity"],
        2
    );
    let mut mapq = vec![0; 61];
    mapq[0] = 2;
    assert_eq!(
        report["mapping_summary"]["fragment_mapq"],
        serde_json::json!(mapq)
    );
    let per_contig = &report["execution_summary"]["per_contig"];
    assert_eq!(per_contig["multi_contig_fragments"], 0);
    let rows = per_contig["contigs"].as_array().unwrap();
    assert_eq!(rows[0]["mapped_fragments"], 2);
    assert!(rows[1..].iter().all(|row| row["mapped_fragments"] == 0));
    assert_eq!(rows[0]["name"], "fixed");
    assert!(
        rows[0]["context_calls"]["cg"]["unmethylated"]
            .as_u64()
            .unwrap()
            > 0
    );
    let mut bam = noodles_bam::io::reader::Builder
        .build_from_path(out.join("alignments.bam"))
        .unwrap();
    let header = bam.read_header().unwrap();
    let records: Vec<_> = bam.record_bufs(&header).map(Result::unwrap).collect();
    assert_eq!(records.len(), 4);
    for record in records {
        assert_eq!(record.reference_sequence_id(), Some(0));
        assert!(!record.flags().is_unmapped() && !record.flags().is_supplementary());
        assert!(record.mapping_quality().unwrap().get() >= 20);
        assert!(record.data().get(b"SA").is_none());
        assert_eq!(
            record.data().get(b"ZT"),
            Some(&noodles_sam::alignment::record_buf::data::field::Value::from(1u8))
        );
        // The fixed source identifies the copies, although the repeat ties.
        assert_eq!(
            record.flags().is_duplicate(),
            record.name().unwrap() == "second"
        );
        assert_eq!(
            record.data().get(b"YD"),
            Some(&noodles_sam::alignment::record_buf::data::field::Value::from("r"))
        );
    }
    let mut coverage = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(out.join("methylation.cov.gz")).unwrap())
        .read_to_string(&mut coverage)
        .unwrap();
    let expected: String = fixed
        .match_indices("CG")
        .map(|(i, _)| i + 2) // Canonical G, 1-based
        .map(|p| format!("fixed\t{p}\t{p}\t0.000000\t0\t1\n"))
        .collect();
    assert_eq!(coverage, expected);
}

#[test]
fn tied_mate_retention_cannot_change_duplicate_endpoints_or_r1_counts() {
    use citlali::fragment_record::{
        artifact::ArtifactReader, MoleculeGroupingPolicy, MoleculeKey, MoleculeKeyDerivability,
    };
    use citlali::runtime::memory::Capacity;
    use std::io::Read;

    let fixture = include_str!("../fixtures/tied-mate-methylation.fa");
    let core = |i| &fixture.lines().nth(i).unwrap().as_bytes()[50..175];
    let (fixed, cpg, tpg) = (core(7), core(9), core(11));
    assert_eq!((&cpg[49..51], &tpg[49..51]), (&b"CG"[..], &b"TG"[..]));
    let mut key = None;
    let states = [[("m", cpg), ("u", tpg)], [("u", tpg), ("m", cpg)]];
    for (order, reads) in [[tpg, cpg], [cpg, tpg]]
        .into_iter()
        .flat_map(|order| states.map(|reads| (order, reads)))
    {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("ref.fa");
        let index = dir.path().join("ref");
        fs::write(
            &fasta,
            [
                b">fixed\n".as_slice(),
                fixed,
                b"\n>a\n",
                order[0],
                b"\n>b\n",
                order[1],
                b"\n",
            ]
            .concat(),
        )
        .unwrap();
        prepare(&fasta, &index);
        let reference = CanonicalReference::open(&index).unwrap();
        let memory = Capacity::new(16 << 20).unwrap();
        let files = ["r1", "r2"].map(|name| dir.path().join(name));
        for (mate, path) in files.iter().enumerate() {
            let mut fq = Vec::new();
            for (label, copy) in reads {
                let bases = if mate == 0 {
                    fixed.to_vec()
                } else {
                    reverse_complement(copy)
                };
                fq.extend(format!("@{label}\n").bytes());
                fq.extend(&bases);
                fq.extend(b"\n+\n");
                fq.extend(vec![b'I'; bases.len()]);
                fq.push(b'\n');
            }
            fs::write(path, fq).unwrap();
        }
        let out = dir.path().join("out");
        cli::assert_success(&run_read(
            "meth",
            &index,
            files.each_ref().map(|p| p.as_path()),
            &out,
            &["-d", "directional"],
        ));
        let mut archive =
            ArtifactReader::open(&out.join("mapping.citlali-fragments"), &reference, &memory)
                .unwrap();
        for _ in 0..2 {
            let record = archive.next_record().unwrap().unwrap();
            assert_eq!(record.sources.len(), 1);
            let source = &record.sources[0];
            assert!(record.equal_best_distinct_identity && record.mapq == 0);
            assert!(source.mapq >= 20 && !source.tied);
            assert!(source
                .intervals
                .iter()
                .all(|i| i.read_start[0].is_some() && i.read_start[1].is_none()));
            let current = record.molecule_key(MoleculeGroupingPolicy::Coordinate);
            let MoleculeKeyDerivability::Complete(MoleculeKey::OneMate(end)) = current else {
                panic!("expected only the fixed endpoint")
            };
            assert_eq!((end.contig_id, end.unclipped_5p), (0, 0));
            assert_eq!(*key.get_or_insert(end), end);
        }
        assert!(archive.next_record().unwrap().is_none());
        let replay = out.join("replay");
        cli::assert_success(&export(
            &index,
            &out.join("mapping.citlali-fragments"),
            &replay,
            &[],
        ));
        for name in ["alignments.bam", "methylation.cov.gz"] {
            assert_same_file(name, &out, &replay);
        }
        let mut bam = noodles_bam::io::reader::Builder
            .build_from_path(out.join("alignments.bam"))
            .unwrap();
        let header = bam.read_header().unwrap();
        let records: Vec<_> = bam.record_bufs(&header).map(Result::unwrap).collect();
        assert_eq!(records.len(), 4);
        for (label, _) in reads {
            for mate in [false, true] {
                assert_eq!(
                    records
                        .iter()
                        .filter(
                            |r| r.name().unwrap() == label && r.flags().is_last_segment() == mate
                        )
                        .count(),
                    1
                );
            }
        }
        for record in records {
            let flags = record.flags();
            let second = flags.is_last_segment();
            assert_eq!(flags.is_unmapped(), second);
            assert_eq!(flags.is_mate_unmapped(), !second);
            assert!(!flags.is_properly_segmented() && !flags.is_supplementary());
            assert_eq!(flags.is_duplicate(), record.name().unwrap() == reads[1].0);
            assert_eq!(record.reference_sequence_id(), Some(0));
            assert_eq!(record.alignment_start().unwrap().get(), 1);
            assert_eq!(
                record.mate_reference_sequence_id(),
                record.reference_sequence_id()
            );
            assert_eq!(record.mate_alignment_start(), record.alignment_start());
            assert_eq!(record.template_length(), 0);
            assert_eq!(record.cigar().as_ref().is_empty(), second);
            assert_eq!(record.mapping_quality().unwrap().get() == 0, second);
            assert_eq!(
                record.data().get(b"ZT"),
                Some(&noodles_sam::alignment::record_buf::data::field::Value::from(1u8))
            );
        }
        let mut coverage = String::new();
        flate2::read::MultiGzDecoder::new(fs::File::open(out.join("methylation.cov.gz")).unwrap())
            .read_to_string(&mut coverage)
            .unwrap();
        assert!(
            coverage
                .lines()
                .any(|row| row == "fixed\t36\t36\t100.000000\t1\t0"),
            "{coverage}"
        );
        assert!(coverage
            .lines()
            .all(|row| row.starts_with("fixed\t") && row.ends_with("\t1\t0")));
    }
}

#[test]
fn no_dedup_counts_confident_sources_of_tied_pairs_in_both_methylation_states() {
    use std::fmt::Write as _;
    use std::io::Read;

    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("reference.fa");
    let reference = dir.path().join("reference");
    let genome = include_str!("../fixtures/tied-mate-methylation.fa");
    fs::write(&fasta, genome).unwrap();
    cli::assert_success(&prepare_command(&fasta, &reference, &["--indexes", "meth"]));
    let core = |name: &str| {
        &genome
            .lines()
            .skip_while(|line| *line != name)
            .nth(1)
            .unwrap()
            .as_bytes()[50..175]
    };
    let mut fastq = [String::new(), String::new()];
    for label in ["both-tied", "state-resolves"] {
        for (state, restore) in [("u", false), ("m", true)] {
            let [mut first, mut second] = ["fixed", "left"].map(|role| {
                core(&format!(">{label}-{role}"))
                    .iter()
                    .map(|&base| if base == b'C' { b'T' } else { base })
                    .collect::<Vec<_>>()
            });
            if restore {
                first[35] = b'C';
                first[80] = b'C';
                second[49] = b'C';
            }
            for (mate, read) in [first, reverse_complement(&second)].iter().enumerate() {
                writeln!(
                    fastq[mate],
                    "@{label}-{state}/{}\n{}\n+\n{}",
                    mate + 1,
                    std::str::from_utf8(read).unwrap(),
                    "I".repeat(read.len())
                )
                .unwrap();
            }
        }
    }
    let reads = [dir.path().join("r1.fq"), dir.path().join("r2.fq")];
    for (path, text) in reads.iter().zip(fastq) {
        fs::write(path, text).unwrap();
    }
    let out = dir.path().join("run");
    let emit = ["--emit", "bam,coverage,cx-report,pat"];
    cli::assert_success(&run_read(
        "meth",
        &reference,
        reads.each_ref().map(|path| path.as_path()),
        &out,
        &[&["--direction", "directional", "--no-dedup"][..], &emit].concat(),
    ));
    let report = read_report(&out, "run");
    assert_eq!(report["mapping_summary"]["mapped"], 4);
    assert_eq!(
        report["mapping_summary"]["counts"]["equal_best_distinct_identity"],
        4
    );
    // Restoring C at offset 49 cannot distinguish the two R2 copies.
    // R1 remains informative in all four fragments.
    let mut bam = noodles_bam::io::reader::Builder
        .build_from_path(out.join("alignments.bam"))
        .unwrap();
    let header = bam.read_header().unwrap();
    let mut seen = [0; 2];
    for record in bam.record_bufs(&header).map(Result::unwrap) {
        let mate = usize::from(record.flags().is_last_segment());
        seen[mate] += 1;
        assert_eq!(record.flags().is_unmapped(), mate == 1);
        assert_eq!(record.flags().is_mate_unmapped(), mate == 0);
        assert!(!record.flags().is_duplicate() && !record.flags().is_properly_segmented());
        assert_eq!(record.mapping_quality().unwrap().get(), [60, 0][mate]);
        assert_eq!(
            record.data().get(b"ZT"),
            Some(&noodles_sam::alignment::record_buf::data::field::Value::from(1u8))
        );
    }
    assert_eq!(seen, [4, 4]);
    let execution = &report["execution_summary"];
    assert_eq!(execution["pat"]["patterns"], 0);
    let mut coverage = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(out.join("methylation.cov.gz")).unwrap())
        .read_to_string(&mut coverage)
        .unwrap();
    for label in ["both-tied-fixed", "state-resolves-fixed"] {
        for coordinate in [86, 131] {
            let row = format!("{label}\t{coordinate}\t{coordinate}\t50.000000\t1\t1");
            assert!(coverage.lines().any(|line| line == row), "missing {row}");
        }
    }
    assert!(coverage.lines().all(|line| {
        line.starts_with("both-tied-fixed\t") || line.starts_with("state-resolves-fixed\t")
    }));

    let contigs = execution["per_contig"]["contigs"].as_array().unwrap();
    for contig in contigs {
        let name = contig["name"].as_str().unwrap();
        let contexts = &contig["context_calls"];
        if name == "both-tied-fixed" {
            for context in ["chg", "chh"] {
                assert!(contexts[context]["unmethylated"].as_u64().unwrap() > 0);
            }
        }
        if name.ends_with("-left") || name.ends_with("-right") {
            for context in ["cg", "chg", "chh", "unresolved"] {
                assert_eq!(contexts[context]["methylated"], 0, "{name} {context}");
                assert_eq!(contexts[context]["unmethylated"], 0, "{name} {context}");
            }
        }
    }
    let counts = &execution["mbias"]["pre_exclusion"]["36"]["r1"][0];
    assert_eq!(counts["c2t_m"], 2);
    assert_eq!(counts["c2t_u"], 2);
    let replay = dir.path().join("export");
    cli::assert_success(&export(
        &reference,
        &out.join("mapping.citlali-fragments"),
        &replay,
        &emit,
    ));
    for name in [
        "alignments.bam",
        "methylation.cov.gz",
        "methylation.CX_report.txt.gz",
        "methylation.pat.gz",
        "methylation.pat.gz.csi",
    ] {
        assert_same_file(name, &out, &replay);
    }
    let replay_report = read_report(&replay, "export");
    assert_eq!(replay_report["mapping_summary"], report["mapping_summary"]);
    for key in ["methylation_details", "mbias", "per_contig"] {
        assert_eq!(replay_report["execution_summary"][key], execution[key]);
    }
}

#[test]
fn directional_wgbs_run_excludes_fragment_ends_once_in_coverage() {
    use std::io::Read;

    let dir = tempfile::tempdir().unwrap();
    let reference = sample_reference();
    let output = dir.path().join("wgbs");
    let r1 = dir.path().join("r1.fq");
    let r2 = dir.path().join("r2.fq");
    let paths = [r1.as_path(), r2.as_path()];
    let converted: Vec<_> = PAIRED_REFERENCE
        .iter()
        .map(|&base| if base == b'C' { b'T' } else { base })
        .collect();
    let second = reverse_complement(&converted[24..54]);
    write_pair(paths, [&converted[8..40], &second]);
    let options = ["--direction", "directional", "--trim", "6", "--ignore", "4"];
    cli::assert_success(&run_read("meth", &reference, paths, &output, &options));
    let mut coverage = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(output.join("methylation.cov.gz")).unwrap())
        .read_to_string(&mut coverage)
        .unwrap();
    let calls: Vec<_> = coverage
        .lines()
        .map(|line| {
            let fields: Vec<_> = line.split('\t').collect();
            (fields[1].parse::<usize>().unwrap(), fields[4], fields[5])
        })
        .collect();
    // CpG 46 is eight bases in from the R2 physical end. CpGs 31 and
    // 38 are read by both mates, but each contributes only one U call.
    assert_eq!(calls, [(21, "0", "1"), (31, "0", "1"), (38, "0", "1")]);
    let asymmetric = dir.path().join("asymmetric");
    cli::assert_success(&run_read(
        "meth",
        &reference,
        paths,
        &asymmetric,
        &[
            "--direction",
            "directional",
            "--trim",
            "6,3",
            "--ignore",
            "17,4",
            "--platform",
            "illumina",
        ],
    ));
    let replay = dir.path().join("asymmetric-export");
    cli::assert_success(&export(
        &reference,
        &asymmetric.join("mapping.citlali-fragments"),
        &replay,
        &[],
    ));
    let bam = asymmetric.join("alignments.bam");
    let mut reader = noodles_bam::io::reader::Builder
        .build_from_path(&bam)
        .unwrap();
    let header = reader.read_header().unwrap();
    let rg = header.read_groups().values().next().unwrap();
    let pl = noodles_sam::header::record::value::map::read_group::tag::PLATFORM;
    assert_eq!(rg.other_fields().get(&pl).unwrap(), "ILLUMINA");
    assert_same_file("alignments.bam", &replay, &asymmetric);
    let asymmetric_run = read_report(&asymmetric, "run");
    let asymmetric_export = read_report(&replay, "export");
    assert_eq!(
        asymmetric_run["execution_summary"]["methylation_settings"],
        serde_json::json!({
            "end_3p": "read",
            "end_excluded_bases": [23, 7],
            "ignore": [17, 4],
            "ignore_3p": [0, 0]
        })
    );
    assert_eq!(
        asymmetric_run["execution_summary"]["methylation_settings"],
        asymmetric_export["execution_summary"]["methylation_settings"]
    );
    assert_eq!(
        asymmetric_run["mapping_summary"]["methylation_directionality"],
        "directional"
    );
    assert_eq!(
        asymmetric_run["mapping_summary"],
        asymmetric_export["mapping_summary"]
    );
    let html = fs::read_to_string(replay.join("citlali.html")).unwrap();
    assert!(html.contains("Methylation, directional"));
    assert!(html.contains("Original ignore 5′</th><td>17</td><td>4</td>"));
    assert!(html.contains("Applied ignore 5′</th><td>17</td><td>4</td>"));
    let saved = fs::read(asymmetric.join("methylation.cov.gz")).unwrap();
    assert_eq!(saved, fs::read(replay.join("methylation.cov.gz")).unwrap());
    let mut adjusted = String::new();
    flate2::read::MultiGzDecoder::new(&saved[..])
        .read_to_string(&mut adjusted)
        .unwrap();
    // Excluding 23 bases of R1 leaves CpG 21 without a base. R2 still
    // covers CpG 31, and its own seven bases leave CpG 46 accessible.
    assert_eq!(
        adjusted
            .lines()
            .map(|line| line.split('\t').nth(1).unwrap())
            .collect::<Vec<_>>(),
        ["31", "38", "46"]
    );
    // Lowercasing the sequence in the FASTA must not invalidate the saved run.
    let lower_fasta = dir.path().join("lower.fa");
    fs::write(
        &lower_fasta,
        [
            b">chr1\n".as_slice(),
            &PAIRED_REFERENCE.to_ascii_lowercase(),
            b"\n",
        ]
        .concat(),
    )
    .unwrap();
    let lower_reference = dir.path().join("lower-ref");
    prepare(&lower_fasta, &lower_reference);
    let regenerated = dir.path().join("export");
    cli::assert_success(&export(
        &lower_reference,
        &output.join("mapping.citlali-fragments"),
        &regenerated,
        &[],
    ));
    assert_eq!(
        fs::read(output.join("methylation.cov.gz")).unwrap(),
        fs::read(regenerated.join("methylation.cov.gz")).unwrap()
    );
    let report = read_report(&output, "run");
    assert_eq!(report["mode"], "meth");
    let execution = &report["execution_summary"];
    assert_eq!(execution["coverage"], "methylation.cov.gz");
    assert!(report.get("runtime").is_none());
    assert!(!report
        .to_string()
        .contains(dir.path().file_name().unwrap().to_str().unwrap()));
    for key in execution.as_object().unwrap().keys() {
        assert!(
            !key.ends_with("_format_version")
                && !key.ends_with("_sha256")
                && !key.ends_with("wall_time_ms")
                && !key.ends_with("_high_water_bytes")
                && !key.contains("memory")
                && key != "mapping_workers",
            "{key}"
        );
    }
    assert_eq!(execution["methylation_sites"], calls.len());
    assert_eq!(
        report["mapping_summary"],
        read_report(&regenerated, "export")["mapping_summary"]
    );

    for (emit, files, omitted) in [
        (
            "coverage",
            ["methylation.cov.gz"].as_slice(),
            ["alignments.bam", "alignments.bam.bai"].as_slice(),
        ),
        (
            "bam",
            ["alignments.bam", "alignments.bam.bai"].as_slice(),
            ["methylation.cov.gz"].as_slice(),
        ),
    ] {
        let selected = dir.path().join(emit);
        let mut args = options.to_vec();
        let requested = ["--emit", emit];
        args.extend_from_slice(&requested);
        args.push("--no-fragments");
        cli::assert_success(&run_read("meth", &reference, paths, &selected, &args));
        let replay = dir.path().join(format!("export-{emit}"));
        cli::assert_success(&export(
            &reference,
            &output.join("mapping.citlali-fragments"),
            &replay,
            &requested,
        ));
        assert_eq!(
            read_report(&replay, "export")["mapping_summary"],
            report["mapping_summary"]
        );
        let selected_report = read_report(&selected, "run");
        let details = &selected_report["execution_summary"];
        assert!(details["artifact"].is_null());
        for key in [
            "reference_format_version",
            "fragment_format_version",
            "bam_sha256",
            "bam_index_sha256",
            "coverage_sha256",
        ] {
            assert!(details.get(key).is_none(), "{key}");
        }
        assert!(!selected.join("mapping.citlali-fragments").exists());
        assert_eq!(details["molecule_summary"], execution["molecule_summary"]);
        let expected_mapping = report["mapping_summary"].clone();
        assert_eq!(selected_report["mapping_summary"], expected_mapping);
        for key in ["bam", "bam_index", "bam_records", "mapped_bam_records"] {
            assert_eq!(details[key].is_null(), emit == "coverage", "{key}");
        }
        for key in [
            "coverage",
            "methylation_sites",
            "methylation_details",
            "methylation_settings",
        ] {
            assert_eq!(details[key].is_null(), emit == "bam", "{key}");
        }
        for result in [&selected, &replay] {
            for name in files {
                assert_same_file(name, result, &output);
            }
            for name in omitted {
                assert!(!result.join(name).exists());
            }
        }
    }
    let invalid = dir.path().join("invalid");
    failure(
        run_read(
            "meth",
            &reference,
            paths,
            &invalid,
            &["--direction", "directional", "--emit", "bam", "--cpg-trace"],
        ),
        2,
        "--cpg-trace",
    );
    assert!(!invalid.exists());
}

#[test]
fn distinct_affine_starts_sharing_an_end_have_zero_paired_mapq() {
    use citlali::fragment_record::artifact::ArtifactReader;
    use citlali::runtime::memory::Capacity;

    let dir = tempfile::tempdir().unwrap();
    let sequence = concat!(
        "CTCTCTCTCTCTCTCTCTCTCTAATGTCGGCGGGGGCATCTTTCCCGAGACAGCGAAAATACTCTGCGGCGCTCGTATT",
        "GGCCTAGGCGGGTAAACCGTGATCTGAGAGTCGTTCAAACTCATAGGGCCGACTGCGAGCCTTCGTAATTGGAGTCTTT",
        "AGGAGGAGATCGTGTGTGCTCCTATTGCGTTCTCGTATACCGGTGCGACCGCTTCTGCCGCCCTTGCTTAGACGCGGCA",
        "ATTTCATGTTCTCCAGAATACGGAATGCGGTGTCCAATGAGGCAGAACTGATCGCTCGCTACTAGCCGAAAATGCGGCG",
        "GAAGAAACAGAGTCTTGGTACCCTTCAAAAGCACCGTCCATGCTTACCGCTCTACCATAGCCTGATTGATACGTCTTTG",
        "CCCCCTTAATCCGGGTCGAAACCGTTCACAACCACATTGGATCATTAATGTTCCAGATCCTCTTCGGCGCGCTACGAAC",
        "CAGA",
    );
    let fasta = dir.path().join("reference.fa");
    let reference = dir.path().join("reference");
    fs::write(&fasta, format!(">chr1\n{sequence}\n")).unwrap();
    prepare(&fasta, &reference);
    let first = [
        &sequence.as_bytes()[..20],
        b"N",
        &sequence.as_bytes()[22..139],
    ]
    .concat();
    let second = reverse_complement(&sequence.as_bytes()[299..448]);
    let paths = [dir.path().join("r1.fq"), dir.path().join("r2.fq")];
    for (mate, (path, read)) in paths.iter().zip([&first, &second]).enumerate() {
        let qualities = vec![b'I'; read.len()];
        fs::write(
            path,
            [
                format!("@same-end/{}\n", mate + 1).as_bytes(),
                read,
                b"\n+\n",
                &qualities,
                b"\n",
            ]
            .concat(),
        )
        .unwrap();
    }
    // Starting at 1 with 20M1D118M or at 3 with 20M1I117M yields 137
    // informative matches and a single gap open. The N contributes no
    // information. Both paths end at 139 and pair with the same R2.
    let output = dir.path().join("output");
    cli::assert_success(&run_read(
        "dna",
        &reference,
        [&paths[0], &paths[1]],
        &output,
        &[],
    ));
    let original = CanonicalReference::open(&reference).unwrap();
    let memory = Capacity::new(16 * 1024 * 1024).unwrap();
    let mut artifact = ArtifactReader::open(
        &output.join("mapping.citlali-fragments"),
        &original,
        &memory,
    )
    .unwrap();
    assert!(
        artifact
            .next_record()
            .unwrap()
            .unwrap()
            .equal_best_distinct_identity
    );

    let mut bam = noodles_bam::io::reader::Builder
        .build_from_path(output.join("alignments.bam"))
        .unwrap();
    bam.read_header().unwrap();
    let mut positions = Vec::new();
    for alignment in bam.records() {
        let alignment = alignment.unwrap();
        assert!(!alignment.flags().is_unmapped());
        assert_eq!(alignment.mapping_quality().unwrap().get(), 0);
        if alignment.flags().is_first_segment() {
            use noodles_sam::alignment::record::cigar::op::Kind;
            let cigar: Vec<_> = alignment.cigar().iter().map(Result::unwrap).collect();
            assert_eq!(cigar.len(), 2);
            assert_eq!((cigar[0].kind(), cigar[0].len()), (Kind::SoftClip, 21));
            assert_eq!((cigar[1].kind(), cigar[1].len()), (Kind::Match, 117));
        }
        positions.push(usize::from(alignment.alignment_start().unwrap().unwrap()));
    }
    // The paths first agree after the ambiguous N at raw offset 20.
    assert_eq!(positions, [23, 300]);
}

#[test]
fn iupac_read_bases_supply_partial_placement_evidence() {
    // The reference copies differ only at the uncertain read base. R supports
    // A, B supports C, and N does not distinguish the copies.
    const SITE: usize = 50;
    let a = b"GGCGATCTTCTAGTATCAGCCTTGTGCTTCGTCCAAGGGACGGGGACCTTATGCTGTGGTATGGTACGCTTCTGCGGCAAAATATTTGCGTTCGAGCACG";
    let mut c = *a;
    c[SITE] = b'C';
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let fasta = root.join("genome.fa");
    fs::write(
        &fasta,
        format!(
            ">adenine\n{}\n>cytosine\n{}\n",
            std::str::from_utf8(a).unwrap(),
            std::str::from_utf8(&c).unwrap()
        ),
    )
    .unwrap();
    let reference = root.join("ref");
    prepare(&fasta, &reference);

    let cases = [
        ("purine", b'R', false, b'R', Some(0)),
        ("reverse_purine", b'y', true, b'R', Some(0)),
        ("not_adenine", b'B', false, b'B', Some(1)),
        ("unknown", b'N', false, b'N', None),
    ];
    let mut fastq = String::new();
    for (name, base, reverse, _, _) in cases {
        let mut read = if reverse {
            reverse_complement(a)
        } else {
            a.to_vec()
        };
        let position = if reverse { a.len() - 1 - SITE } else { SITE };
        read[position] = base;
        use std::fmt::Write as _;
        writeln!(
            fastq,
            "@{name}\n{}\n+\n{}",
            std::str::from_utf8(&read).unwrap(),
            "I".repeat(read.len())
        )
        .unwrap();
    }
    let reads = root.join("reads.fq");
    fs::write(&reads, fastq).unwrap();
    let output = root.join("run");
    cli::assert_success(&run(&[
        "run",
        "dna",
        "-r",
        reference.to_str().unwrap(),
        "-1",
        reads.to_str().unwrap(),
        "-o",
        output.to_str().unwrap(),
        "-t",
        "1",
        "-m",
        "512MiB",
        "--no-dedup",
    ]));
    let mut bam = noodles_bam::io::reader::Builder
        .build_from_path(output.join("alignments.bam"))
        .unwrap();
    bam.read_header().unwrap();
    let mut seen = 0;
    for record in bam.records().map(Result::unwrap) {
        let name = record.name().unwrap().to_string();
        let &(_, _, reverse, reported_base, contig) =
            cases.iter().find(|case| case.0 == name).unwrap();
        assert_eq!(record.flags().is_unmapped(), contig.is_none(), "{name}");
        assert_eq!(record.flags().is_reverse_complemented(), reverse, "{name}");
        assert_eq!(
            record.sequence().iter().nth(SITE),
            Some(reported_base),
            "{name}"
        );
        let mapq = record.mapping_quality().unwrap().get();
        if let Some(contig) = contig {
            assert_eq!(
                record.reference_sequence_id().unwrap().unwrap(),
                contig,
                "{name}"
            );
            assert!(mapq > 0, "{name}");
        } else {
            assert_eq!(mapq, 0, "{name}");
            assert!(record.reference_sequence_id().is_none() && record.cigar().is_empty());
        }
        seen += 1;
    }
    assert_eq!(seen, cases.len());
}

#[test]
fn a_conversion_equivalent_split_tail_preserves_the_unique_main_body() {
    use citlali::fragment_record::artifact::ArtifactReader;
    use citlali::runtime::memory::Capacity;
    use std::io::Read;

    let body = "TTTCCTCATGCAATTCAAAACCATGTCCGTAATGTAGGCGAAATAGTAAACCATTTTACGGAGGATACCAAATTCCTCCTTATTCAGGACCTAACCTGAGGTAAACCAGGTCTCTCCGCCCCCTTATAAA";
    // The tail aligns in the same three-letter alphabet as the body.
    let (tail, elsewhere) = (
        "AGTGGCTGCATACAGTTAACTGCAGTTCATGGCAGTAA",
        "AGTGGTTGTATATAGTTAATTGTAGTTTATGGTAGTAA",
    );
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let fasta = root.join("genome.fa");
    let [left, right] = [
        "GTTCAACGGCAGCTGCAATGGAAATAGGCAATGACGGATATATATTAAAAAGTGTTTTAA",
        "GATACATTGAGGCCCGTTCGTGCTCCTCGCCCTGAAGCATTGCTTTGTGAAGAGGGACTT",
    ];
    let [before, after] = [
        "CAGCCAATAGACCTGCATACCGGCTCATTCTTCATGTGCAACCTAGGGAGAATGTGTACA",
        "TACGCTCTTACTGCGGTCGCGTCTAATAATATACATTTGCTTCGTTGACTAGCAACCCAG",
    ];
    fs::write(
        &fasta,
        format!(">body\n{left}{body}{right}\n>tail\n{before}{elsewhere}{after}\n"),
    )
    .unwrap();
    let reference = root.join("ref");
    prepare(&fasta, &reference);
    let reads = root.join("reads.fq");
    let read = format!("{body}{tail}");
    fs::write(
        &reads,
        format!("@read\n{read}\n+\n{}\n", "I".repeat(read.len())),
    )
    .unwrap();
    let output = root.join("run");
    cli::assert_success(&run(&[
        "run",
        "meth",
        "-d",
        "directional",
        "-r",
        reference.to_str().unwrap(),
        "-1",
        reads.to_str().unwrap(),
        "-o",
        output.to_str().unwrap(),
        "-t",
        "1",
        "-m",
        "512MiB",
    ]));

    let reference = CanonicalReference::open(&reference).unwrap();
    let memory = Capacity::new(16 << 20).unwrap();
    let artifact = output.join("mapping.citlali-fragments");
    let mut artifact = ArtifactReader::open(&artifact, &reference, &memory).unwrap();
    let record = artifact.next_record().unwrap().unwrap();
    assert_eq!(record.sources.len(), 2);
    assert_eq!(record.sources[1].contig_id, 1);
    assert!(record.mapq >= 20);

    let mut bam = noodles_bam::io::reader::Builder
        .build_from_path(output.join("alignments.bam"))
        .unwrap();
    bam.read_header().unwrap();
    let alignment = bam.records().next().unwrap().unwrap();
    assert_eq!(
        usize::from(alignment.alignment_start().unwrap().unwrap()),
        left.len() + 1
    );
    assert_eq!(alignment.mapping_quality().unwrap().get(), 60);
    let mut coverage = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(output.join("methylation.cov.gz")).unwrap())
        .read_to_string(&mut coverage)
        .unwrap();
    assert_eq!(coverage.lines().count(), body.matches("CG").count());
}

#[test]
fn a_junction_that_can_shift_lowers_neither_the_unique_piece_nor_admits_its_edge() {
    use std::io::Read;

    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("ref.fa");
    let reference = dir.path().join("reference");
    let genome = include_str!("../fixtures/shifted-junction.fa");
    fs::write(&fasta, genome).unwrap();
    prepare(&fasta, &reference);
    let contigs: Vec<_> = genome
        .lines()
        .filter(|line| !line.starts_with('>'))
        .collect();
    // The weak piece ends with the three bases that also precede the unique
    // one. They hold a CpG in both places.
    assert_eq!(&contigs[0][125..128], &contigs[1][100..103]);
    assert_eq!(&contigs[1][101..103], "CG");
    let fragment = [&contigs[0][90..128], &contigs[1][103..323]].concat();
    let original: Vec<_> = (fragment.bytes().enumerate())
        .map(|(i, base)| match base {
            b'C' if fragment.as_bytes().get(i + 1) != Some(&b'G') => b'T',
            _ => base,
        })
        .collect();
    let expected: String = (contigs[1].match_indices("CG"))
        .map(|(i, _)| i + 1)
        .filter(|position| (104..=323).contains(position))
        .map(|p| format!("unique\t{p}\t{p}\t100.000000\t1\t0\n"))
        .collect();
    // One substitution changes which path wins. Both close alternatives
    // must withhold the disputed junction and retain the unique interior.
    for errors in [5, 6] {
        let mut read = original.clone();
        for i in [1, 4, 7, 10, 13, 16].into_iter().take(errors) {
            read[i] = if read[i] == b'A' { b'T' } else { b'A' };
        }
        let path = dir.path().join("r1.fq");
        let read = String::from_utf8(read).unwrap();
        let quality = "I".repeat(read.len());
        fs::write(&path, format!("@read\n{read}\n+\n{quality}\n")).unwrap();
        let out = dir.path().join(format!("out-{errors}"));
        let result = Command::new(binary())
            .args(["run", "meth", "--direction", "directional", "-r"])
            .arg(&reference)
            .arg("-1")
            .arg(&path)
            .arg("-o")
            .arg(&out)
            .args(["-t", "1", "-m", "256MiB"])
            .output()
            .unwrap();
        cli::assert_success(&result);
        let mut bam = noodles_bam::io::reader::Builder
            .build_from_path(out.join("alignments.bam"))
            .unwrap();
        bam.read_header().unwrap();
        let mut records = bam.records().map(Result::unwrap);
        let unique = records.next().unwrap();
        assert!(records.next().is_none());
        assert!(!unique.flags().is_supplementary());
        assert_eq!(unique.reference_sequence_id().unwrap().unwrap(), 1);
        assert!(unique.mapping_quality().unwrap().get() >= 20);
        // AAG can move to the weak arm too. The two-base context guard
        // starts after the last possible split, at offset 106.
        assert_eq!(&contigs[0][128..131], &contigs[1][103..106]);
        assert_ne!(contigs[0].as_bytes()[131], contigs[1].as_bytes()[106]);
        assert_eq!(unique.alignment_start().unwrap().unwrap().get(), 109);
        let cigar: Vec<_> = unique.cigar().iter().map(Result::unwrap).collect();
        use noodles_sam::alignment::record::cigar::op::Kind;
        assert_eq!(cigar.len(), 2);
        assert_eq!((cigar[0].kind(), cigar[0].len()), (Kind::SoftClip, 43));
        assert_eq!((cigar[1].kind(), cigar[1].len()), (Kind::Match, 215));
        let mut coverage = String::new();
        flate2::read::MultiGzDecoder::new(fs::File::open(out.join("methylation.cov.gz")).unwrap())
            .read_to_string(&mut coverage)
            .unwrap();
        assert_eq!(coverage, expected);
    }
}

// Use the same reference stream as the Tier 1 winner tests.
fn winner_reference(root: &Path, difference: Option<usize>) -> Vec<u8> {
    winner_reference_with_seed(root, difference, 7143183)
}

fn winner_reference_with_seed(root: &Path, difference: Option<usize>, mut state: u64) -> Vec<u8> {
    let mut bases: Vec<_> = (0..900)
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(state >> 32) as usize % 4]
        })
        .collect();
    if let Some(offset) = difference {
        bases.copy_within(100..200, 600);
        complement(&mut bases[600 + offset..602 + offset]);
    }
    let fasta = root.join("ref.fa");
    fs::write(&fasta, [b">ref\n".as_slice(), &bases, b"\n"].concat()).unwrap();
    prepare(&fasta, &root.join("index"));
    bases
}

fn complement(bases: &mut [u8]) {
    bases.copy_from_slice(&reverse_complement(bases));
    bases.reverse();
}

fn run_winner_case(
    root: &Path,
    name: &str,
    mode: &str,
    options: &[&str],
    gap: u64,
) -> citlali::fragment_record::FragmentRecord {
    use citlali::fragment_record::artifact::ArtifactReader;
    use citlali::runtime::memory::Capacity;
    use noodles_sam::alignment::record::cigar::op::Kind;

    let index = root.join("index");
    let out = root.join(name);
    let reads = [root.join("r1.fq"), root.join("r2.fq")];
    let limit = gap.to_string();
    let mut flags = vec!["--adapter1", "none", "--adapter2", "none"];
    flags.extend(["--max-mate-gap", &limit]);
    flags.extend_from_slice(options);
    cli::assert_success(&run_read(
        mode,
        &index,
        reads.each_ref().map(|p| p.as_path()),
        &out,
        &flags,
    ));
    let archive = out.join("mapping.citlali-fragments");
    let replay = out.join("replay");
    cli::assert_success(&export(&index, &archive, &replay, &[]));
    assert_same_file("alignments.bam", &out, &replay);

    let reference = CanonicalReference::open(&index).unwrap();
    let memory = Capacity::new(16 << 20).unwrap();
    let mut reader = ArtifactReader::open(&archive, &reference, &memory).unwrap();
    let saved = reader.next_record().unwrap().unwrap();
    let mut bam = noodles_bam::io::reader::Builder
        .build_from_path(out.join("alignments.bam"))
        .unwrap();
    let header = bam.read_header().unwrap();
    let records: Vec<_> = bam.record_bufs(&header).map(Result::unwrap).collect();
    assert_eq!(records.len(), 2);
    assert!(reader.next_record().unwrap().is_none());
    let sources = [0, 1].map(|mate| {
        saved.sources.iter().find(|source| {
            source
                .intervals
                .iter()
                .any(|i| i.read_start[mate].is_some())
        })
    });
    let paired = sources.iter().all(Option::is_some) && saved.sources.len() == 1;
    let mut seen = [false; 2];
    let mut spans = [0..0, 0..0];
    for read in records {
        let reverse = read.flags().is_reverse_complemented();
        let mate = usize::from(read.flags().is_last_segment());
        assert!(read.flags().is_segmented());
        assert_eq!(read.flags().is_first_segment(), mate == 0);
        assert!(!seen[mate], "duplicate mate in {name}");
        seen[mate] = true;
        assert_eq!(read.flags().is_unmapped(), sources[mate].is_none());
        assert_eq!(read.flags().is_mate_unmapped(), sources[1 - mate].is_none());
        assert_eq!(read.flags().is_properly_segmented(), paired);
        let Some(source) = sources[mate] else {
            assert!(read.cigar().as_ref().is_empty());
            assert_eq!(read.mapping_quality().unwrap().get(), 0);
            assert_eq!(
                read.alignment_start().is_some(),
                sources[1 - mate].is_some()
            );
            assert_eq!(read.alignment_start(), read.mate_alignment_start());
            continue;
        };
        assert_eq!(reverse, mate == 1);
        let mut intervals = source
            .intervals
            .iter()
            .filter(|i| i.read_start[mate].is_some());
        let first = intervals.next().unwrap();
        let last = intervals.next_back().unwrap_or(first);
        let start = read.alignment_start().unwrap().get() as u64 - 1;
        let end = read.alignment_end().unwrap().get() as u64;
        assert_eq!(
            read.reference_sequence_id(),
            Some(source.contig_id as usize)
        );
        assert_eq!(start..end, first.reference_start..last.reference_end());
        spans[mate] = start..end;
        let len = read.sequence().len() as u32;
        let offset = |raw: u32| if reverse { len - 1 - raw } else { raw };
        let cigar = read.cigar().as_ref();
        let clips = [cigar.first(), cigar.last()].map(|op| {
            op.filter(|o| o.kind() == Kind::SoftClip)
                .map_or(0, |o| o.len() as u32)
        });
        assert_eq!(
            clips,
            [
                offset(first.read_start[mate].unwrap()),
                len - offset(last.read_start[mate].unwrap()) - last.length
            ]
        );
    }
    if paired {
        let inner = spans[1].start.saturating_sub(spans[0].end);
        assert!(
            inner <= gap,
            "{name}: {spans:?} leave {inner} bp, limit {gap}"
        );
    }
    saved
}

#[test]
fn winner_spacing_limits_the_saved_pair_after_reporting_clips() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let bases = winner_reference_with_seed(root, None, 7143184);
    let mut left = bases[100..200].to_vec();
    let mut right = reverse_complement(&bases[210..310]);
    complement(&mut left[96..]);
    complement(&mut right[96..]);
    write_pair([&root.join("r1.fq"), &root.join("r2.fq")], [&left, &right]);
    let run = |name, gap, extra: &[&str]| {
        let options = [&["-d", "directional"][..], extra].concat();
        run_winner_case(root, name, "meth", &options, gap)
    };
    // Four mismatches at each inner end leave 10 + 4 + 4 unobserved bases.
    // Reporting must not trim another pair of matching bases from either end.
    let equal = run("equal", 18, &[]);
    assert_eq!(equal.sources.len(), 1);
    let intervals = &equal.sources[0].intervals;
    assert_eq!(intervals.first().unwrap().reference_end(), 196);
    assert_eq!(intervals.last().unwrap().reference_start, 214);
    let ignored = run("ignored", 18, &["--ignore", "0,10", "--ignore-3p", "10,0"]);
    assert_eq!(ignored.sources, equal.sources);
    // General search may choose different clips or separate the sources.
    run("over", 17, &[]);
}

#[test]
fn winner_fragment_trim_leaves_both_copies_unplaced_when_excluded_bases_swap() {
    use citlali::fragment_record::PhysicalResolution;
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let bases = winner_reference(root, Some(90));
    for (first, second) in [(100, 600), (600, 100)] {
        write_pair(
            [&root.join("r1.fq"), &root.join("r2.fq")],
            [
                &bases[first..first + 100],
                &reverse_complement(&bases[second..second + 100]),
            ],
        );
        let run = |trim: &str| {
            let flags = ["--trim", "0,10", "--trim-3p", trim, "--end-3p", "fragment"];
            run_winner_case(root, &format!("{first}-{trim}"), "dna", &flags, 0)
        };
        // R2 lacks the distinguishing bases. Only untrimmed R1 selects its copy.
        let informative = run("0");
        assert_eq!(
            informative.physical.resolution,
            PhysicalResolution::ReferenceSupported
        );
        assert_eq!(informative.physical.fragment_length, Some(100));
        assert_eq!(informative.sources.len(), 1);
        assert!(!informative.equal_best_distinct_identity);
        assert_eq!(
            informative.sources[0].intervals[0].reference_start,
            first as u64
        );
        let trimmed = run("10,0");
        assert_eq!(trimmed.physical, informative.physical);
        assert!(trimmed.sources.is_empty());
        assert_eq!(trimmed.mapq, 0);
        assert!(!trimmed.equal_best_distinct_identity);
    }
}

#[test]
fn an_overhang_cannot_select_a_copy_beyond_the_inferred_end() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let bases = winner_reference(root, Some(96));
    for first in [100, 600] {
        // Only the last five bases of R1 distinguish the copies. A mate
        // ending at 95 leaves those cycles outside the inferred template.
        // Extending it through the same variant identifies both ends.
        for length in [95, 100] {
            let mut right = reverse_complement(&bases[first..first + length]);
            complement(&mut right[40..42]);
            write_pair(
                [&root.join("r1.fq"), &root.join("r2.fq")],
                [&bases[first..first + 100], &right],
            );
            let saved = run_winner_case(root, &format!("{first}-{length}"), "dna", &[], 0);
            assert_eq!(saved.physical.fragment_length, Some(length as u64));
            if length == 95 {
                assert!(saved.sources.is_empty());
                assert!(!saved.equal_best_distinct_identity);
                assert_eq!(saved.mapq, 0);
            } else {
                assert_eq!(saved.sources.len(), 1);
                let source = &saved.sources[0];
                assert_eq!(source.intervals.len(), 1);
                assert_eq!(source.intervals[0].reference_start, first as u64);
                assert_eq!(source.intervals[0].read_start, [Some(0), Some(99)]);
                assert_eq!(source.intervals[0].length, 100);
                assert!(source.mapq >= 20 && !source.tied);
                assert!(saved.mapq >= 20 && !saved.equal_best_distinct_identity);
            }
        }
    }
}

#[test]
fn directional_and_pbat_chimeras_recover_cpgs_on_both_arms() {
    use std::io::Read;

    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let genome = include_str!("../fixtures/shifted-junction.fa");
    let contigs: Vec<_> = genome
        .lines()
        .filter(|line| !line.starts_with('>'))
        .collect();
    let fasta = root.join("ref.fa");
    let reference = root.join("reference");
    fs::write(&fasta, genome).unwrap();
    prepare(&fasta, &reference);
    for (left, right) in [(50, 100), (70, 80)] {
        let arms = [&contigs[0][80..80 + left], &contigs[1][110..110 + right]];
        let fragment = arms.concat().replace('C', "T");
        for mode in ["directional", "pbat"] {
            let read = if mode == "pbat" {
                String::from_utf8(reverse_complement(fragment.as_bytes())).unwrap()
            } else {
                fragment.clone()
            };
            let path = root.join("r.fq");
            fs::write(
                &path,
                format!("@chimera\n{read}\n+\n{}\n", "I".repeat(read.len())),
            )
            .unwrap();
            let out = root.join(format!("{mode}-{left}"));
            cli::assert_success(
                &Command::new(binary())
                    .args(["run", "meth", "-d", mode, "-r"])
                    .arg(&reference)
                    .arg("-1")
                    .arg(&path)
                    .arg("-o")
                    .arg(&out)
                    .args(["-t", "1", "-m", "256MiB"])
                    .output()
                    .unwrap(),
            );
            let mut bam = noodles_bam::io::reader::Builder
                .build_from_path(out.join("alignments.bam"))
                .unwrap();
            bam.read_header().unwrap();
            let mut placed: Vec<_> = bam
                .records()
                .map(|record| {
                    let record = record.unwrap();
                    assert!(record.mapping_quality().unwrap().get() >= 20);
                    record.reference_sequence_id().unwrap().unwrap()
                })
                .collect();
            placed.sort_unstable();
            assert_eq!(placed, [0, 1], "{mode} {left}");
            let mut coverage = String::new();
            flate2::read::MultiGzDecoder::new(
                fs::File::open(out.join("methylation.cov.gz")).unwrap(),
            )
            .read_to_string(&mut coverage)
            .unwrap();
            for (name, offset, arm) in [("weak", 80, arms[0]), ("unique", 110, arms[1])] {
                let expected: Vec<_> = arm
                    .match_indices("CG")
                    .filter(|(i, _)| *i >= 4 && *i + 5 < arm.len())
                    .map(|(i, _)| offset + i + 1)
                    .collect();
                assert!(!expected.is_empty());
                for p in expected {
                    assert!(
                        coverage
                            .lines()
                            .any(|line| line == format!("{name}\t{p}\t{p}\t0.000000\t0\t1")),
                        "{mode} {left} {name} {p}: {coverage}"
                    );
                }
            }
        }
    }
}
