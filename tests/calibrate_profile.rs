//! Native endpoint profiles distinguish a physical template terminus from a raw read cycle.
use std::fs;
use std::path::Path;
use std::process::Command;

const REF: &str = "GGAATTTTGTAGTTCACTAGCGGATCCTGTCGCAGTACGTTGCTACGATGCCATCACATGCTGGAAGCGA";
const ADAPTER: &str = "AGATCGGA";

fn run(root: &Path, args: &[&str]) {
    let out = Command::new(env!("CARGO_BIN_EXE_citlali"))
        .current_dir(root)
        .args(args)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
}
fn reverse_complement(sequence: &str) -> String {
    sequence
        .bytes()
        .rev()
        .map(|c| match c {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            b'T' => 'A',
            _ => unreachable!(),
        })
        .collect()
}

#[test]
fn unequal_read_through_inserts_align_on_their_last_template_base() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    fs::write(root.join("ref.fa"), format!(">chr1\n{REF}\n")).unwrap();
    let mut fastq = [String::new(), String::new()];
    let mut pair = |id: &str, r1: String, r2: String, q: &str| {
        use std::fmt::Write;
        for (i, s) in [r1, r2].into_iter().enumerate() {
            writeln!(fastq[i], "@{id}/{}\n{s}\n+\n{}", i + 1, q.repeat(s.len())).unwrap();
        }
    };
    // R1 template ends at raw cycles 44 and 58. Both last template bases
    // are reference CpGs; one is retained (M), the other converted (U).
    // Two other template ends are CHG (CTG, position 61) and CHH (CTA, position 43).
    for (i, (start, end, terminal)) in [(2, 46, "C"), (10, 68, "T"), (5, 61, "C"), (5, 43, "T")]
        .into_iter()
        .enumerate()
    {
        let mut template = REF[start..end - 1].replace('C', "T");
        template.push_str(terminal);
        pair(
            &format!("insert{i}"),
            format!("{template}{ADAPTER}"),
            format!("{}{ADAPTER}", reverse_complement(&template)),
            "I",
        );
    }
    pair("unmapped", "N".repeat(40), "N".repeat(40), "!");
    let converted = REF.replace('C', "T");
    let mut ordinary = converted[8..40].to_owned();
    ordinary.replace_range(10..11, "C"); // A→C, not a conversion
    pair(
        "ordinary",
        ordinary,
        reverse_complement(&converted[24..54]),
        "I",
    );
    for (i, reads) in fastq.into_iter().enumerate() {
        fs::write(root.join(format!("r{}.fq", i + 1)), reads).unwrap();
    }
    run(
        root,
        &["prepare", "ref.fa", "-o", "ref", "-t", "1", "-m", "256MiB"],
    );
    run(
        root,
        &[
            "calibrate",
            "meth",
            "-r",
            "ref",
            "-1",
            "r1.fq",
            "-2",
            "r2.fq",
            "-d",
            "directional",
            "--adapter1",
            ADAPTER,
            "--adapter2",
            ADAPTER,
            "-o",
            "out",
            "--ends",
            "r1-3p",
            "--trim-range",
            "0:1:1",
            "-t",
            "1",
            "-m",
            "256MiB",
        ],
    );

    let text = fs::read_to_string(root.join("out/calibrate-cycles.tsv")).unwrap();
    let headers: Vec<_> = text.lines().next().unwrap().split('\t').collect();
    assert_eq!(&headers[4..8], &["cpg_m", "cpg_u", "cpg_n", "compared"]);
    let value = |placement: &str, mate: &str, end: &str, bp: &str, column: &str| {
        let row = text
            .lines()
            .skip(1)
            .map(|l| l.split('\t').collect::<Vec<_>>())
            .find(|r| r[0] == placement && r[1] == mate && r[2] == end && r[3] == bp)
            .unwrap();
        row[headers.iter().position(|&s| s == column).unwrap()]
            .parse::<u64>()
            .unwrap()
    };
    // Trimmed bases do not enter the clipping numerator or denominator.
    // Raw input observables still describe the same input at both settings.
    assert!(value("0", "R1", "read-through-3p", "1", "clip_eligible") > 0);
    for column in ["clip_eligible", "clipped"] {
        assert_eq!(value("1", "R1", "read-through-3p", "1", column), 0);
    }
    assert_eq!(
        value("0", "R1", "5p", "1", "raw_bases"),
        value("1", "R1", "5p", "1", "raw_bases"),
    );
    // Trimming R1 3′ leaves the bases of R2 at the same place.
    for (mate, end, trimmed) in [("R1", "read-through-3p", 0), ("R2", "5p", 1)] {
        assert_eq!(value("0", mate, end, "1", "cpg_m"), 1);
        assert_eq!(value("0", mate, end, "1", "cpg_u"), 1);
        assert_eq!(value("1", mate, end, "1", "cpg_m"), trimmed);
        assert_eq!(value("1", mate, end, "1", "cpg_u"), trimmed);
        for (column, n) in [
            ("cpg_n", 2),
            ("chg_m", 1),
            ("chg_u", 0),
            ("chg_n", 1),
            ("chh_m", 0),
            ("chh_u", 1),
            ("chh_n", 1),
        ] {
            assert_eq!(value("0", mate, end, "1", column), n, "{mate} {column}");
            assert_eq!(
                value("1", mate, end, "1", column),
                n * trimmed,
                "trimmed {mate} {column}"
            );
        }
    }
    assert_eq!(value("0", "R1", "read-through-3p", "1", "compared"), 4);
    assert_eq!(
        value(
            "0",
            "R1",
            "read-through-3p",
            "1",
            "nonconversion_mismatches"
        ),
        0
    );
    assert_eq!(value("0", "R1", "read-through-3p", "1", "clip_eligible"), 4);
    assert_eq!(value("0", "R1", "read-through-3p", "1", "clipped"), 0);
    assert_eq!(value("0", "R1", "ordinary-3p", "1", "clip_eligible"), 1);
    // Only the ordinary read spans this axis: in its untrimmed last 15 bp,
    // CAG at distance 8 and CCT at distance 15 are both converted.
    assert_eq!(value("0", "R1", "ordinary-3p", "8", "chg_u"), 1);
    assert_eq!(value("0", "R1", "ordinary-3p", "15", "chh_u"), 1);
    assert_eq!(value("0", "R1", "ordinary-3p", "1", "chg_n"), 0);
    assert_eq!(value("0", "R1", "ordinary-3p", "1", "chh_n"), 0);
    assert_eq!(value("0", "R1", "5p", "11", "nonconversion_mismatches"), 1);
    for placement in ["0", "1"] {
        assert_eq!(value(placement, "R1", "raw-3p", "1", "base_other"), 1);
        assert_eq!(value(placement, "R1", "raw-3p", "1", "raw_bases"), 6);
        assert_eq!(value(placement, "R1", "raw-3p", "1", "q_sum"), 200);
    }
}
