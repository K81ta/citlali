//! Mapping workers may prepare chunks in any order; archives, rows and counts
//! still follow exactly the single-thread run.
#[path = "support/bam.rs"]
mod bam;

use std::collections::BTreeMap;
use std::fs;
use std::io::{BufRead, BufReader, Write};
use std::path::Path;
use std::process::Command;

use flate2::read::MultiGzDecoder;
use serde_json::Value;

fn invoke(root: &Path, args: &[&str]) {
    let result = Command::new(env!("CARGO_BIN_EXE_citlali"))
        .current_dir(root)
        .args(args)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&result.stderr)
    );
}

fn outcomes(root: &Path) -> BTreeMap<String, Vec<u8>> {
    let out = root.join("out");
    let mut all = BTreeMap::new();
    for entry in fs::read_dir(&out).unwrap() {
        let path = entry.unwrap().path();
        let name = path.file_name().unwrap().to_str().unwrap().to_owned();
        match name.as_str() {
            "citlali.html" => continue,       // includes elapsed time
            "alignments.bam.bai" => continue, // indexes offsets in the invocation-specific BAM
            "alignments.bam" => {
                let (head, records) = bam::content(&path);
                all.insert("bam header".to_string(), head.into_bytes());
                all.insert("bam records".to_string(), records);
            }
            "citlali.json" => {
                let mut report: Value = serde_json::from_slice(&fs::read(path).unwrap()).unwrap();
                report["execution_summary"]
                    .as_object_mut()
                    .unwrap()
                    .retain(|k, _| {
                        !(k.contains("memory")
                            || k.ends_with("_ms")
                            || k.contains("spill")
                            || matches!(
                                k.as_str(),
                                "mapping_workers" | "bam_sha256" | "bam_index_sha256"
                            ))
                    });
                all.insert(name.to_owned(), serde_json::to_vec(&report).unwrap());
            }
            _ => {
                all.insert(name.to_owned(), fs::read(path).unwrap());
            }
        }
    }
    fs::remove_dir_all(out).unwrap();
    all
}

#[test]
fn prepared_run_matches_serial_across_threads_and_optional_products() {
    let root = tempfile::tempdir().unwrap();
    let root = root.path();
    let example = Path::new(env!("CARGO_MANIFEST_DIR")).join("example");
    fs::copy(example.join("genome.fa.gz"), root.join("genome.fa.gz")).unwrap();
    for mate in ["R1", "R2"] {
        let path = example.join(format!("sample_{mate}.fastq.gz"));
        let reader = BufReader::new(MultiGzDecoder::new(fs::File::open(path).unwrap()));
        let mut fq = fs::File::create(root.join(mate)).unwrap();
        // More than one 24 KiB input chunk, even for single-end reads.
        for line in reader.lines().take(4 * 192) {
            writeln!(fq, "{}", line.unwrap()).unwrap();
        }
    }
    invoke(
        root,
        &[
            "prepare",
            "genome.fa.gz",
            "-i",
            "meth",
            "-o",
            "ref",
            "-t",
            "1",
            "-m",
            "512MiB",
        ],
    );
    for paired in [false, true] {
        for mask in 0..8 {
            let mut reference: Option<BTreeMap<String, Vec<u8>>> = None;
            for threads in ["1", "2", "8"] {
                let mut args = vec![
                    "run",
                    "meth",
                    "-d",
                    "directional",
                    "-r",
                    "ref",
                    "-1",
                    "R1",
                    "-e",
                    "bam,coverage,pat",
                    "-o",
                    "out",
                    "-m",
                    "512MiB",
                    "-t",
                    threads,
                ];
                if paired {
                    args.extend(["-2", "R2"]);
                }
                for (bit, flag) in ["--no-fragments", "--no-dedup", "--no-mbias"]
                    .into_iter()
                    .enumerate()
                {
                    if (mask & (1 << bit)) != 0 {
                        args.push(flag);
                    }
                }
                invoke(root, &args);
                let current = outcomes(root);
                if let Some(reference) = &reference {
                    assert_eq!(
                        current.keys().collect::<Vec<_>>(),
                        reference.keys().collect::<Vec<_>>()
                    );
                    for (key, bytes) in &current {
                        assert!(
                            bytes == &reference[key],
                            "{key}: paired={paired} flags={mask} threads={threads}"
                        );
                    }
                } else {
                    reference = Some(current);
                }
            }
        }
    }
}

#[cfg(unix)]
#[test]
fn archive_write_failure_does_not_publish_a_parallel_run() {
    let root = tempfile::tempdir().unwrap();
    let root = root.path();
    let bases = "ACGTCGATCTACGGTAGCTGACTCATGCTCTTAGGCAACGGTACGTCGACTGAC";
    fs::write(root.join("ref.fa"), format!(">chr1\n{bases}\n")).unwrap();
    // Force a real block flush during delivery, not just in complete(): the
    // 1 MiB archive block fills well before the malformed last record, and the
    // varying quality scores do not compress into the writer's 8 KiB buffer.
    let mut reads = std::io::BufWriter::new(fs::File::create(root.join("reads.fq")).unwrap());
    let bases = "N".repeat(128);
    let mut seed = 1_u32;
    for n in 0..8_192 {
        writeln!(reads, "@read-{n}\n{bases}\n+").unwrap();
        let quality: [u8; 128] = std::array::from_fn(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            b'!' + (seed >> 26) as u8
        });
        reads.write_all(&quality).unwrap();
        writeln!(reads).unwrap();
    }
    writeln!(reads, "@malformed\nAC\n+\nI").unwrap();
    reads.flush().unwrap();
    drop(reads);
    invoke(
        root,
        &[
            "prepare", "ref.fa", "-i", "dna", "-o", "ref", "-m", "512MiB",
        ],
    );
    // The child gets EFBIG instead of a signal when flushing the real archive.
    // The test process, pipes, inputs and previously prepared index are unaffected.
    let output = Command::new("sh")
        .env("LC_ALL", "C")
        .current_dir(root)
        .args([
            "-c",
            r#"trap '' XFSZ; ulimit -f 0 || exit 2; exec "$@""#,
            "writer-test",
            env!("CARGO_BIN_EXE_citlali"),
            "run",
            "dna",
            "-r",
            "ref",
            "-1",
            "reads.fq",
            "-t",
            "4",
            "-o",
            "out",
            "-m",
            "512MiB",
        ])
        .output()
        .unwrap();
    assert_eq!(
        output.status.code(),
        Some(1),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let stderr = String::from_utf8_lossy(&output.stderr);
    // If writes were deferred until after mapping, the last record's FASTQ
    // error would win. The sink prefix distinguishes an in-run write from the
    // final trailer flush and from setup errors.
    assert!(
        stderr.contains("FragmentRecord sink error: File too large"),
        "{stderr}"
    );
    assert!(!root.join("out").exists());
    for entry in fs::read_dir(root).unwrap() {
        let name = entry.unwrap().file_name();
        let name = name.to_str().unwrap();
        assert!(
            !name.starts_with(".citlali-") && !name.contains("recovered"),
            "{name}"
        );
    }
}
