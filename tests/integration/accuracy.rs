//! Accuracy regression: map simulated reads and compare them with their known origins.
//!
//! `benchmarks/simulate.py` generated the fixtures from 100 kb of GRCh38 chr22
//! (UCSC hg38, 0-based 30,000,000-30,100,000):
//!   python3 benchmarks/simulate.py example/genome.fa.gz \
//!     tests/fixtures/accuracy --pairs 200
use crate::support::cli;

use std::collections::HashMap;
use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::OnceLock;

use noodles_sam::alignment::record::cigar::op::Kind;

const READ_LENGTH: usize = 100;
/// Contig, 0-based position and whether the read matches the reverse strand.
type Base<'a> = (&'a str, usize, bool);

#[derive(Debug)]
struct Score {
    bases: usize,
    bases_correct: usize,
    bases_wrong: usize,
    cpgs: u64,
    cpgs_correct: u64,
    cpgs_wrong: u64,
}

fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/accuracy")
}

fn read_gzip(path: &Path) -> String {
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(path).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    text
}

fn citlali(arguments: &[&str], paths: &[(&str, &Path)]) {
    let mut command = Command::new(cli::binary());
    command.args(arguments).args(["-t", "2", "-m", "512MiB"]);
    for (flag, path) in paths {
        command.arg(flag).arg(path);
    }
    let output = command.output().unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

fn example_reference() -> PathBuf {
    static ROOT: OnceLock<tempfile::TempDir> = OnceLock::new();
    let root = ROOT.get_or_init(|| {
        let root = tempfile::tempdir_in(env!("CARGO_TARGET_TMPDIR")).unwrap();
        let fasta = Path::new(env!("CARGO_MANIFEST_DIR")).join("example/genome.fa.gz");
        cli::assert_success(
            &cli::prepare_command(&fasta, &root.path().join("ref"))
                .args(["-i", "meth", "-t", "2", "-m", "512MiB"])
                .output()
                .unwrap(),
        );
        root
    });
    root.path().join("ref")
}

fn score(condition: &str, direction: &str, trim: &str) -> Score {
    let root = tempfile::tempdir().unwrap();
    let run = root.path().join("run");
    let reference = example_reference();
    let reads = fixtures().join(condition);
    citlali(
        &["run", "meth", "-d", direction, "--trim", trim],
        &[
            ("-r", &reference),
            ("-1", &reads.join("R1.fastq.gz")),
            ("-2", &reads.join("R2.fastq.gz")),
            ("-o", &run),
        ],
    );

    if condition == "short" {
        let report: serde_json::Value =
            serde_json::from_slice(&fs::read(run.join("citlali.json")).unwrap()).unwrap();
        assert_eq!(
            report["mapping_summary"]["adapter_selection"]["kit"],
            "truseq"
        );
    }
    let mut score = Score {
        bases: 0,
        bases_correct: 0,
        bases_wrong: 0,
        cpgs: 0,
        cpgs_correct: 0,
        cpgs_wrong: 0,
    };
    let mut origins = HashMap::new();
    let mut calls: HashMap<(String, usize, char), u64> = HashMap::new();
    let truth = read_gzip(&reads.join("truth.tsv.gz"));
    for row in truth.lines().skip(1) {
        let [name, original, clip, segments, cpgs] =
            row.split('\t').collect::<Vec<_>>().try_into().unwrap();
        let clip: usize = clip.parse().unwrap();
        let mut template: Vec<Base<'_>> = Vec::new();
        for segment in segments.split(',') {
            let [contig, interval, strand] =
                segment.split(':').collect::<Vec<_>>().try_into().unwrap();
            let (start, end) = interval.split_once('-').unwrap();
            let positions = start.parse::<usize>().unwrap()..end.parse().unwrap();
            if strand == "+" {
                template.extend(positions.map(|p| (contig, p, false)));
            } else {
                template.extend(positions.rev().map(|p| (contig, p, true)));
            }
        }
        score.bases += 2 * (template.len().min(READ_LENGTH) - clip);
        assert!(origins
            .insert(name.as_bytes(), (clip, template, [false; 2]))
            .is_none());
        // PCR copies observe the same molecule, so only the original counts.
        if name == original && cpgs != "." {
            for cpg in cpgs.split(',') {
                let [contig, position, state] =
                    cpg.split(':').collect::<Vec<_>>().try_into().unwrap();
                let key = (
                    contig.to_owned(),
                    position.parse().unwrap(),
                    state.parse().unwrap(),
                );
                *calls.entry(key).or_default() += 1;
                score.cpgs += 1;
            }
        }
    }

    let mut bam = noodles_bam::io::reader::Builder
        .build_from_path(run.join("alignments.bam"))
        .unwrap();
    let header = bam.read_header().unwrap();
    let contigs: Vec<_> = header
        .reference_sequences()
        .keys()
        .map(|name| name.to_string())
        .collect();
    for record in bam.records() {
        let record = record.unwrap();
        let flags = record.flags();
        assert!(flags.is_segmented() && !flags.is_secondary());
        assert_ne!(flags.is_first_segment(), flags.is_last_segment());
        let name: &[u8] = record.name().unwrap();
        let (clip, template, primary) = origins.get_mut(name).unwrap();
        let second = flags.is_last_segment();
        if !flags.is_supplementary() {
            let seen = &mut primary[usize::from(second)];
            assert!(!*seen, "repeated primary for {:?}", record.name());
            *seen = true;
        }
        if flags.is_unmapped() {
            continue;
        }
        let contig = &contigs[record.reference_sequence_id().unwrap().unwrap()];
        let reverse = flags.is_reverse_complemented();
        let mut position = record.alignment_start().unwrap().unwrap().get() - 1;
        let mut offset = 0;
        for operation in record.cigar().iter() {
            let operation = operation.unwrap();
            let (kind, length) = (operation.kind(), operation.len());
            if matches!(
                kind,
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch
            ) {
                for i in 0..length {
                    let shown = offset + i;
                    let cycle = if reverse {
                        READ_LENGTH - 1 - shown
                    } else {
                        shown
                    };
                    if cycle < *clip {
                        continue;
                    }
                    // R1 reads the template forwards and R2 reads it backwards.
                    let slot = if second {
                        template.len().checked_sub(cycle + 1)
                    } else {
                        Some(cycle)
                    };
                    let expected = slot.and_then(|slot| template.get(slot));
                    if expected.is_some_and(|(c, p, strand)| {
                        *c == contig.as_str() && *p == position + i && *strand ^ second == reverse
                    }) {
                        score.bases_correct += 1;
                    } else {
                        score.bases_wrong += 1;
                    }
                }
            }
            if kind.consumes_read() {
                offset += length;
            }
            if kind.consumes_reference() {
                position += length;
            }
        }
    }

    for (name, (_, _, primary)) in origins {
        assert_eq!(
            primary,
            [true; 2],
            "missing primary for {}",
            String::from_utf8_lossy(name)
        );
    }

    for row in read_gzip(&run.join("methylation.cov.gz")).lines() {
        let fields: Vec<_> = row.split('\t').collect();
        for (state, count) in [('M', fields[4]), ('U', fields[5])] {
            let count: u64 = count.parse().unwrap();
            let key = (
                fields[0].to_owned(),
                fields[1].parse::<usize>().unwrap() - 1,
                state,
            );
            let correct = count.min(calls.remove(&key).unwrap_or(0));
            score.cpgs_correct += correct;
            score.cpgs_wrong += count - correct;
        }
    }
    score
}

/// These are coarse CI regression bounds. Full-genome and real-library
/// benchmarks evaluate finer trade-offs between speed and accuracy.
fn check(score: Score, bases: [usize; 2], cpgs: [u64; 2]) {
    assert!(
        score.bases_correct >= bases[0]
            && score.bases_wrong <= bases[1]
            && score.cpgs_correct >= cpgs[0]
            && score.cpgs_wrong <= cpgs[1],
        "accuracy fell below bases {bases:?}, CpGs {cpgs:?}: {score:?}"
    );
}

#[test]
fn ordinary_directional_fragments_and_pcr_copies() {
    check(score("wgbs", "directional", "0"), [38_500, 500], [380, 5]);
}

#[test]
fn short_fragments_that_read_into_adapters() {
    // Looking up every second read position (#232) calls one CpG fewer than the
    // former limit of 102, with the same bases placed. On simulated WGBS from
    // all of GRCh38, correct CpGs rose from 277,137 to 277,465 and wrong ones
    // fell from 422 to 396, while CPU time on real 2x100 bp WGBS fell by 17%.
    check(score("short", "directional", "0"), [23_200, 250], [95, 3]);
}

#[test]
fn pbat_fragments_with_primer_mismatches() {
    // Coarse CI bounds for PBAT fragments with primer mismatches; v0.1.1
    // recovered 335 CpGs.
    check(score("pbat", "pbat", "6"), [36_000, 250], [315, 3]);
}

#[test]
fn chimeric_pbat_fragments() {
    // v0.1.1 recovered 317 CpGs. The deeper search finds competing placements
    // for a few of these fragments and withholds their calls.
    // Scored flanks (#230) and looking up every second read position (#232)
    // together place 12 bases fewer than the former limit of 36,971. This is a
    // deliberate trade for speed: on 20,000 such pairs from all of GRCh38,
    // correct bases fell by 0.5% (3,465,810 to 3,447,513) while correct CpGs
    // held (27,036 to 27,054), and CPU time on real PBAT fell by 9-16%.
    check(score("chimera", "pbat", "6"), [35_500, 900], [290, 5]);
}

#[test]
fn repeated_dna_pair_does_not_emit_confident_subperfect_singleton() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let q = b"GGGATTAAGGGAGTGATTATACGGTATGTGGAGAAAAAGGTAGATG";
    let t: Vec<u8> = q
        .iter()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect();
    let r2: Vec<u8> = q.iter().rev().copied().collect();
    let mut fasta = String::new();
    for i in 0..17 {
        fasta.push_str(&format!(">decoy{i}\n{}\n", std::str::from_utf8(q).unwrap()));
    }
    let mut a = q.to_vec();
    a[17..19].copy_from_slice(b"AC");
    a.extend_from_slice(&t);
    let mut b = q[..22].to_vec();
    b.push(b'T');
    b.extend_from_slice(&q[22..]);
    b.extend_from_slice(&t);
    fasta.push_str(&format!(">a\n{}\n", std::str::from_utf8(&a).unwrap()));
    fasta.push_str(&format!(">b\n{}\n", std::str::from_utf8(&b).unwrap()));
    let fa_path = root.join("ref.fa");
    let ref_dir = root.join("ref");
    fs::write(&fa_path, fasta).unwrap();
    cli::assert_success(&cli::prepare_output(&fa_path, &ref_dir, &["-i", "dna"]));

    let r1_path = root.join("r1.fq");
    let r2_path = root.join("r2.fq");
    let qual = "I".repeat(q.len());
    fs::write(
        &r1_path,
        format!("@r\n{}\n+\n{qual}\n", std::str::from_utf8(q).unwrap()),
    )
    .unwrap();
    fs::write(
        &r2_path,
        format!("@r\n{}\n+\n{qual}\n", std::str::from_utf8(&r2).unwrap()),
    )
    .unwrap();
    let out = root.join("run");
    let status = Command::new(env!("CARGO_BIN_EXE_citlali"))
        .args([
            "run",
            "dna",
            "-r",
            ref_dir.to_str().unwrap(),
            "-1",
            r1_path.to_str().unwrap(),
            "-2",
            r2_path.to_str().unwrap(),
            "-t",
            "1",
            "-m",
            "512MiB",
            "-o",
            out.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        status.status.success(),
        "{}",
        String::from_utf8_lossy(&status.stderr)
    );
    let mut bam = noodles_bam::io::reader::Builder
        .build_from_path(out.join("alignments.bam"))
        .unwrap();
    let header = bam.read_header().unwrap();
    let contigs: Vec<_> = header
        .reference_sequences()
        .keys()
        .map(|name| name.to_string())
        .collect();
    let records: Vec<_> = bam.records().map(Result::unwrap).collect();
    assert_eq!(records.len(), 2);
    for rec in records {
        // The gapped copy at b now survives the 17 perfect but unpaired
        // decoys. It pays 8 for the deletion versus 16 for two mismatches
        // at a. Both records must support that same concordant placement.
        let id = rec.reference_sequence_id().unwrap().unwrap();
        assert_eq!(contigs[id], "b");
        assert!(rec.flags().is_properly_segmented());
        assert_eq!(rec.mapping_quality().unwrap().get(), 17);
        let start = if rec.flags().is_first_segment() {
            1
        } else {
            48
        };
        assert_eq!(rec.alignment_start().unwrap().unwrap().get(), start);
    }
}
