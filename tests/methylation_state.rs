//! Reads that differ only in the methylation of their CpGs must reach the
//! same sites, also where another copy of the sequence has lost a CpG.
#[path = "support/sequence.rs"]
mod sequence;
use std::{fs, io::Read, path::Path, process::Command};

fn run(root: &Path, args: &[&str]) {
    let output = Command::new(env!("CARGO_BIN_EXE_citlali"))
        .current_dir(root)
        .args(args)
        .args(["-t", "1", "-m", "512MiB"])
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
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

/// Bisulfite-convert the top strand and keep its CpGs if methylated.
fn convert(top: &[u8], methylated: bool) -> Vec<u8> {
    (0..top.len())
        .map(|i| match top[i] {
            b'C' if methylated && top.get(i + 1) == Some(&b'G') => b'C',
            b'C' => b'T',
            base => base,
        })
        .collect()
}

/// Sites of `original` counted as (position, methylated, unmethylated).
fn calls(copy: &[u8], original: &[u8], methylated: bool, bottom: bool) -> Vec<(usize, u64, u64)> {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let text = |s: &[u8]| String::from_utf8(s.to_vec()).unwrap();
    fs::write(
        root.join("ref.fa"),
        format!(">original\n{}\n>copy\n{}\n", text(original), text(copy)),
    )
    .unwrap();
    run(root, &["prepare", "ref.fa", "-o", "ref"]);
    let source = &original[100..220];
    let read = if bottom {
        convert(&sequence::reverse_complement(source), methylated)
    } else {
        convert(source, methylated)
    };
    fs::write(
        root.join("r.fq"),
        format!("@r\n{}\n+\n{}\n", text(&read), "I".repeat(read.len())),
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
            "r.fq",
            "-o",
            "out",
            "-e",
            "bam,coverage",
            "-d",
            "directional",
        ],
    );
    let mut coverage = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(root.join("out/methylation.cov.gz")).unwrap())
        .read_to_string(&mut coverage)
        .unwrap();
    coverage
        .lines()
        .map(|line| {
            let cols: Vec<_> = line.split('\t').collect();
            assert_eq!(cols[0], "original");
            let number = |i: usize| cols[i].parse::<u64>().unwrap();
            (number(1) as usize - 1, number(4), number(5))
        })
        .collect()
}

#[test]
fn a_copy_without_the_cpg_does_not_favour_methylated_reads() {
    // CpGs at 130, 160 and 190 only.
    let mut original = bases(98312345, 320);
    for i in 1..original.len() {
        if original[i - 1] == b'C' && original[i] == b'G' {
            original[i] = b'A';
        }
    }
    for i in [130, 160, 190] {
        original[i - 1] = b'A';
        original[i..i + 2].copy_from_slice(b"CG");
        original[i + 2] = b'A';
    }
    for bottom in [false, true] {
        let sites = |methylated: bool| {
            [130, 160, 190].map(|i| {
                (
                    i + usize::from(bottom),
                    u64::from(methylated),
                    u64::from(!methylated),
                )
            })
        };
        // The copy lost one CpG by the mutation that conversion imitates.
        let mut twin = original.clone();
        if bottom {
            twin[161] = b'A';
        } else {
            twin[160] = b'T';
        }
        for methylated in [false, true] {
            assert_eq!(
                calls(&twin, &original, methylated, bottom),
                [],
                "{methylated} {bottom}"
            );
        }
        // The mutation is visible on the opposite strand.
        for methylated in [false, true] {
            let read = calls(&twin, &original, methylated, !bottom);
            assert_eq!(read.len(), 3, "{methylated} {bottom}");
        }
        // One more difference, independent of methylation, identifies the source.
        twin[145] = if matches!(original[145], b'A' | b'G') {
            b'T'
        } else {
            b'A'
        };
        for methylated in [false, true] {
            assert_eq!(
                calls(&twin, &original, methylated, bottom),
                sites(methylated),
                "{methylated} {bottom}"
            );
        }
    }
}
