//! CpG counts must not depend on where they are added up, and a run that does
//! not list the other cytosines must say that it did not count their sites.
#[path = "support/cli.rs"]
mod cli;
#[path = "support/sequence.rs"]
mod sequence;

use serde_json::Value;
use std::collections::BTreeMap;
use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};

fn random_bases(len: usize, mut state: u64) -> Vec<u8> {
    let next = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        b"ACGT"[(state >> 40) as usize & 3]
    };
    std::iter::repeat_with(next).take(len).collect()
}

fn gunzip(path: &Path) -> Vec<u8> {
    let mut text = Vec::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(path).unwrap())
        .read_to_end(&mut text)
        .unwrap();
    text
}

struct Fixture {
    root: tempfile::TempDir,
    genome: Vec<u8>,
}

impl Fixture {
    /// Directional pairs on the first contig. The second only has CpGs to count.
    fn new(filler: &[u8]) -> Self {
        let root = tempfile::tempdir().unwrap();
        let at = |name: &str| root.path().join(name).to_str().unwrap().to_owned();
        let genome = random_bases(20_000, 7);
        let fasta = [b">chr1\n", &genome[..], b"\n>filler\n", filler, b"\n"].concat();
        fs::write(at("ref.fa"), fasta).unwrap();
        cli::assert_success(&cli::prepare_output(
            at("ref.fa").as_ref(),
            at("ref").as_ref(),
            &["-i", "meth"],
        ));
        let mut fastq = [Vec::new(), Vec::new()];
        for i in 0..400 {
            let start = i * 97 % (genome.len() - 300);
            let mut fragment = genome[start..start + 120 + i % 150].to_vec();
            for (j, base) in fragment.iter_mut().enumerate() {
                if *base == b'C' && (i + j) % 5 != 0 {
                    *base = b'T';
                }
            }
            if i % 2 == 1 {
                // The other bisulfite strand.
                fragment = sequence::reverse_complement(&genome[start..start + 200]);
                for base in fragment.iter_mut().filter(|base| **base == b'C') {
                    *base = b'T';
                }
            }
            let mates = [fragment.clone(), sequence::reverse_complement(&fragment)];
            for (text, mate) in fastq.iter_mut().zip(mates) {
                let read = &mate[..mate.len().min(100)];
                text.extend(format!("@pair{i}\n").bytes());
                text.extend_from_slice(read);
                text.extend(format!("\n+\n{}\n", "I".repeat(read.len())).bytes());
            }
        }
        for (name, text) in ["1.fq", "2.fq"].iter().zip(fastq) {
            fs::write(at(name), text).unwrap();
        }
        cli::assert_success(&cli::command(&[
            "run",
            "meth",
            "-r",
            &at("ref"),
            "-1",
            &at("1.fq"),
            "-2",
            &at("2.fq"),
            "-d",
            "directional",
            "-e",
            "coverage",
            "-t",
            "2",
            "-m",
            "512MiB",
            "-o",
            &at("run"),
        ]));
        Self { root, genome }
    }

    fn export(&self, name: &str, emit: &str, memory: &str, extra: &[&str]) -> (PathBuf, Value) {
        let at = |name: &str| self.root.path().join(name);
        let out = at(name);
        let mut args = vec!["export"];
        let (archive, reference) = (at("run/mapping.citlali-fragments"), at("ref"));
        args.extend([archive.to_str().unwrap(), "-r", reference.to_str().unwrap()]);
        args.extend(["-e", emit, "-m", memory, "-t", "1"]);
        args.extend(["-o", out.to_str().unwrap()]);
        args.extend(extra);
        cli::assert_success(&cli::command(&args));
        let report = fs::read(out.join("citlali.json")).unwrap();
        (out, serde_json::from_slice(&report).unwrap())
    }
}

fn contexts(report: &Value) -> Vec<Value> {
    let run = &report["execution_summary"];
    let contigs = run["per_contig"]["contigs"].as_array().unwrap();
    let contigs = contigs.iter().map(|row| row["context_calls"].clone());
    let whole = run["methylation_details"]["context_calls"].clone();
    std::iter::once(whole).chain(contigs).collect()
}

#[test]
fn low_memory_falls_back_to_sorting_without_changing_the_outputs() {
    // The counts of half a million CpGs take 8 MB, a third of 24 MB.
    let filler = [b"CGA", &b"CGT"[..]].concat().repeat(250_000);
    let fixture = Fixture::new(&filler);
    let emit = "coverage,merged-coverage,cpg-report,pat,fragment-length-methylation";
    for extra in [&[][..], &["--no-dedup"]] {
        let name = |kind: &str| format!("{kind}{}", extra.len());
        let (array, array_report) = fixture.export(&name("array"), emit, "512MiB", extra);
        let (sorted, sorted_report) = fixture.export(&name("sorted"), emit, "20MiB", extra);
        for file in fs::read_dir(&array).unwrap() {
            let file = file.unwrap().file_name().into_string().unwrap();
            if !file.starts_with("citlali.") {
                let [array, sorted] = [&array, &sorted].map(|out| fs::read(out.join(&file)));
                assert!(array.unwrap() == sorted.unwrap(), "{file} differs");
            }
        }
        let [array, sorted] = [&array_report, &sorted_report].map(|r| &r["execution_summary"]);
        for field in [
            "methylation_details",
            "per_contig",
            "molecule_summary",
            "mbias",
        ] {
            assert_eq!(array[field], sorted[field], "{field}");
        }
        // Only the large budget has held the counts of all CpGs.
        let counts = 16
            * array["methylation_details"]["cpg_coverage"]["reference_cpgs"]
                .as_u64()
                .unwrap();
        let peak = |run: &Value| {
            run["downstream_memory_budget_high_water_bytes"]
                .as_u64()
                .unwrap()
        };
        assert!(counts > 8_000_000);
        assert!(peak(array) > counts && peak(sorted) < counts);
    }
}

#[test]
fn only_a_cx_report_counts_the_sites_of_other_contexts() {
    let fixture = Fixture::new(b"ACGTCCGGA");
    let (plain, without) = fixture.export("plain", "coverage", "512MiB", &[]);
    let (cx, with) = fixture.export("cx", "coverage,cx-report", "512MiB", &[]);
    let coverage = fs::read(plain.join("methylation.cov.gz")).unwrap();
    assert!(coverage == fs::read(cx.join("methylation.cov.gz")).unwrap());

    let (without_calls, mut with_calls) = (contexts(&without), contexts(&with));
    assert_eq!(without_calls.len(), 3);
    for calls in &mut with_calls {
        for context in ["chg", "chh", "unresolved"] {
            assert!(calls[context]["callable_sites"].take().is_u64());
        }
        assert!(calls["cg"]["callable_sites"].is_u64());
    }
    assert!(with_calls[0]["chh"]["unmethylated"].as_u64().unwrap() > 0);
    assert_eq!(without_calls, with_calls);

    // Everything but those sites is the same, and follows from the CpG table.
    let [without, with] = [&without, &with].map(|r| &r["execution_summary"]["methylation_details"]);
    for field in ["site_depth_histogram", "cpg_coverage"] {
        assert_eq!(without[field], with[field]);
    }
    let cpgs: Vec<_> = (0..fixture.genome.len() - 1)
        .filter(|&p| fixture.genome[p..].starts_with(b"CG"))
        .collect();
    let mut depths = BTreeMap::<String, u64>::new();
    let mut covered = [0_u64; 2];
    let table = String::from_utf8(gunzip(&plain.join("methylation.cov.gz"))).unwrap();
    for row in table.lines() {
        let row: Vec<_> = row.split('\t').collect();
        let number = |i: usize| row[i].parse::<u64>().unwrap();
        *depths
            .entry((number(4) + number(5)).to_string())
            .or_default() += 1;
        let forward = cpgs.binary_search(&(number(1) as usize - 1)).is_ok();
        covered[usize::from(!forward)] += 1;
    }
    let mut histogram = without["site_depth_histogram"].as_object().unwrap().clone();
    histogram.remove("0");
    assert_eq!(
        serde_json::to_value(&depths).unwrap(),
        Value::from(histogram)
    );
    let reference_cpgs = cpgs.len() as u64 + 2;
    let coverage = &without["cpg_coverage"];
    assert_eq!(coverage["reference_cpgs"], reference_cpgs);
    for (strand, covered) in ["forward", "reverse"].into_iter().zip(covered) {
        assert!(covered > 0);
        assert_eq!(coverage[strand]["covered_cpgs"], covered);
        let fraction = covered as f64 / reference_cpgs as f64;
        assert_eq!(coverage[strand]["fraction"], fraction);
    }

    for out in [plain, cx] {
        let html = fs::read_to_string(out.join("citlali.html")).unwrap();
        assert!(!html.contains("Cytosines</th>") && !html.contains("all contexts"));
        assert!(html.contains("aria-label=\"CpG cytosines by depth\""));
        assert!(html.contains("Molecules per covered CpG cytosine."));
        for (strand, covered) in ["Forward", "Reverse"].into_iter().zip(covered) {
            let share = 100.0 * covered as f64 / reference_cpgs as f64;
            let row = format!("{strand}</th><td>{covered}</td><td>{share:.1}%</td>");
            assert!(html.replace(',', "").contains(&row), "{row}");
        }
    }
}
