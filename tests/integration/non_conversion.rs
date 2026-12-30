//! Build v9 inputs directly so aligner heuristics cannot change the test oracle.
use crate::fragment_record::{record, source};
use crate::support::{bam, cli, cli_workflow, sequence::reverse_complement};
use citlali::fragment_record::artifact::{ArtifactMetadata, ArtifactWriter};
use citlali::fragment_record::*;
use citlali::reference::CanonicalReference;
use citlali::runtime::memory::MemoryBudget;
use serde_json::{json, Value};
use std::{fs, path::PathBuf};

const ENABLE: &str = "--filter-non-conversion";
const PRODUCTS: &str =
    "bam,coverage,merged-coverage,cpg-report,cx-report,pat,fragment-length-methylation";

struct Fixture {
    dir: tempfile::TempDir,
    reference: CanonicalReference,
}

impl Fixture {
    fn new(contigs: &[&str]) -> Self {
        let dir = tempfile::tempdir().unwrap();
        let fa = dir.path().join("ref.fa");
        let root = dir.path().join("ref");
        let text: String = contigs
            .iter()
            .enumerate()
            .map(|(i, s)| format!(">chr{i}\n{s}\n"))
            .collect();
        fs::write(&fa, text).unwrap();
        citlali::reference::prepare_reference(&fa, &root).unwrap();
        Self {
            dir,
            reference: CanonicalReference::open(&root).unwrap(),
        }
    }

    fn archive(
        &self,
        name: &str,
        records: &[FragmentRecord],
        ends: FragmentEndIntervals,
    ) -> PathBuf {
        let mut entry = LibraryMetadata::new(true, ends);
        entry.molecule_grouping = MoleculeGroupingPolicy::Coordinate;
        let catalog =
            RunSemanticCatalog::new(self.reference.reference_id(), AnalysisMode::Meth, entry)
                .unwrap();
        let memory = MemoryBudget::new(16 << 20).unwrap();
        let metadata = ArtifactMetadata::new(&catalog, &self.reference, &memory).unwrap();
        let path = self.dir.path().join(format!("{name}.citlali-fragments"));
        let mut writer = ArtifactWriter::create(&path, &metadata, 32 << 10, &memory).unwrap();
        for (ordinal, mut row) in records.iter().cloned().enumerate() {
            row.ordinal = ordinal as u64;
            writer.push(&row).unwrap();
        }
        writer.complete().unwrap();
        path
    }

    fn replay(&self, archive: &std::path::Path, name: &str, extra: &[&str]) -> (PathBuf, Value) {
        let out = self.dir.path().join(name);
        let mut args = vec!["-t", "1", "-e", PRODUCTS];
        args.extend(extra);
        cli::assert_success(&cli_workflow::export(
            &self.dir.path().join("ref"),
            archive,
            &out,
            &args,
        ));
        let report = cli_workflow::read_report(&out, "export");
        let execution = &report["execution_summary"];
        assert_eq!(
            execution["methylation_details"]["non_conversion"]["evaluated_representatives"],
            execution["molecule_summary"]["groups"]
        );
        (out, execution.clone())
    }
}

/// Both mates cover the same template. The second mate runs backwards.
fn pair(contig: u64, sequence: &[u8], chemistry: ChemistryComparison) -> FragmentRecord {
    let n = sequence.len() as u64;
    let mut row = record(contig, chemistry, b"", false);
    let read = |sequence| RawTemplateRead {
        sequence,
        quality: vec![b'I'; n as usize],
        template_end: n,
    };
    row.r1 = read(sequence.to_vec());
    row.r2 = Some(read(reverse_complement(sequence)));
    row.physical.resolution = PhysicalResolution::DirectOverlap;
    row.physical.fragment_length = Some(n);
    let columns: Vec<_> = (0..n)
        .map(|i| ([Some(i), Some(n - i - 1)], Some(i), true))
        .collect();
    row.sources = vec![source(
        contig,
        chemistry,
        GenomicOrientation::Forward,
        &columns,
    )];
    row
}

#[test]
fn ch_and_cpy_remove_different_winners_and_match_survivor_only_exports() {
    use ChemistryComparison::{C2T, G2A};
    let a = format!("ACGA{}{}", "CAG".repeat(5), "CTA".repeat(5));
    let b = format!("ACGA{}{}", "CTG".repeat(5), "CAA".repeat(6));
    let b_ref = reverse_complement(b.as_bytes());
    let c = format!("ACGA{}CTG", "CCA".repeat(4));
    let fixture = Fixture::new(&[
        &a,
        std::str::from_utf8(&b_ref).unwrap(),
        &c,
        "ACGACTNCC",
        "ACGAT",
    ]);
    let mut c_row = pair(2, c.as_bytes(), C2T);
    // Only the first C of each CCA is certain. Opposing observations cancel at CTG.
    for i in 0..4 {
        c_row.sources[0].intervals[5 + 3 * i].op = AlignedOp::Match { certain: false };
    }
    c_row.r2.as_mut().unwrap().sequence[2] = b'A';
    let rows = [
        pair(0, a.replace("CTA", "TTA").as_bytes(), C2T),
        pair(
            1,
            &reverse_complement(b.replace("ACGA", "ATGA").replace("CAA", "TAA").as_bytes()),
            G2A,
        ),
        c_row,
        pair(3, b"ACGACTACC", C2T),
    ];
    let archive = fixture.archive("all", &rows, Default::default());
    let (off, baseline) = fixture.replay(&archive, "off", &[]);
    let fixed = &baseline["methylation_details"]["non_conversion"]["pre_filter"];
    for context in ["ch", "cpy"] {
        assert_eq!(fixed[context]["meeting_rule"], 1);
        assert_eq!(fixed[context]["fraction"], 0.25);
        assert_eq!(fixed[context]["insufficient_callable_sites"], 2);
    }
    assert_eq!(fixed["ch"]["retention_histogram"][10], 1);
    assert_eq!(fixed["ch"]["retention_histogram"][9], 1);
    assert_eq!(fixed["cpy"]["retention_histogram"][0], 1);
    assert_eq!(fixed["cpy"]["retention_histogram"][19], 1);
    let context = "--non-conversion-context";
    let rate = "--non-conversion-min-rate";
    for (name, flags, lost) in [
        ("ch", vec![ENABLE], vec![0]),
        ("cpy", vec![ENABLE, context, "cpy", rate, "70%"], vec![1]),
        (
            "custom",
            vec![
                ENABLE,
                context,
                "cpy",
                rate,
                "100%",
                "--non-conversion-min-retained",
                "4",
            ],
            vec![1, 2],
        ),
    ] {
        let (out, filtered) = fixture.replay(&archive, name, &flags);
        let qc = &filtered["methylation_details"]["non_conversion"];
        assert_eq!(&qc["pre_filter"], fixed);
        let rule = &qc["applied_filter"];
        assert_eq!(rule["excluded_representatives"], lost.len());
        assert_eq!(rule["fraction"], lost.len() as f64 / 4.);
        if lost.len() == 1 {
            let (m, u, converted) = if name == "ch" { (1, 0, 5) } else { (0, 1, 6) };
            assert_eq!(
                rule["removed_calls"],
                json!({
                    "cg":{"methylated":m,"unmethylated":u},
                    "chg":{"methylated":5,"unmethylated":0},
                    "chh":{"methylated":0,"unmethylated":converted},
                })
            );
        }
        assert_eq!(filtered["mbias"], baseline["mbias"]);
        assert_eq!(filtered["molecule_summary"], baseline["molecule_summary"]);
        assert_eq!(
            bam::content(&out.join("alignments.bam")),
            bam::content(&off.join("alignments.bam"))
        );
        let survivors: Vec<_> = rows
            .iter()
            .enumerate()
            .filter(|(i, _)| !lost.contains(i))
            .map(|(_, r)| r.clone())
            .collect();
        let subset = fixture.archive(name, &survivors, Default::default());
        let (expected, oracle) = fixture.replay(&subset, &format!("only-{name}"), &[]);
        for key in ["context_calls", "cpg_coverage", "site_depth_histogram"] {
            assert_eq!(
                filtered["methylation_details"][key],
                oracle["methylation_details"][key]
            );
        }
        for file in fs::read_dir(&expected).unwrap() {
            let name = file.unwrap().file_name();
            if name.to_str().unwrap().starts_with("methylation.") {
                assert_eq!(
                    fs::read(out.join(&name)).unwrap(),
                    fs::read(expected.join(&name)).unwrap(),
                    "{name:?}"
                );
            }
        }
    }
}

#[test]
fn failing_winner_never_promotes_a_copy_and_mate_weights_precede_filtering() {
    let seq = "CTACTACTACTACTACGA";
    let fixture = Fixture::new(&[seq]);
    let mut high = pair(0, seq.as_bytes(), ChemistryComparison::C2T);
    let mut low = pair(
        0,
        seq.replace('C', "T").as_bytes(),
        ChemistryComparison::C2T,
    );
    low.r1.quality.fill(b'H');
    low.qname = b"copy".to_vec();
    let archive = fixture.archive("copies", &[low.clone(), high.clone()], Default::default());
    let test = |name: &str, archive: &std::path::Path, args: &[&str], n, excluded, cg| {
        let (_, e) = fixture.replay(archive, name, args);
        let d = &e["methylation_details"];
        let qc = &d["non_conversion"];
        assert_eq!(qc["evaluated_representatives"], n, "{name}");
        assert_eq!(
            qc["applied_filter"]["excluded_representatives"], excluded,
            "{name}"
        );
        let calls = &d["context_calls"]["cg"];
        assert_eq!(
            calls["methylated"].as_u64().unwrap() + calls["unmethylated"].as_u64().unwrap(),
            cg,
            "{name}"
        );
    };
    test("winner", &archive, &[ENABLE], 1, 1, 0);
    test("both", &archive, &[ENABLE, "--no-dedup"], 2, 1, 1);
    let mut single = low.clone();
    for column in &mut single.sources[0].intervals {
        column.read_start[1] = None;
    }
    let mut tie = high.clone();
    tie.equal_best_distinct_identity = true;
    tie.qname = b"tie".to_vec();
    tie.mapq = 0;
    crate::fragment_record::set_mapq(&mut tie.sources[0], 0);
    let blocked = fixture.archive("blocked", &[single, high.clone(), tie], Default::default());
    test("pair-only", &blocked, &[ENABLE], 1, 1, 0);
    test("ungrouped", &blocked, &[ENABLE, "--no-dedup"], 3, 1, 1);
    low.r1.quality.fill(b'J');
    let clean = fixture.archive("clean", &[low, high.clone()], Default::default());
    test("reverse", &clean, &[ENABLE, "--dedup"], 1, 0, 1);
    let r = high.r2.as_mut().unwrap();
    *r.sequence.last_mut().unwrap() = b'A';
    let contested = fixture.archive("conflict", &[high.clone()], Default::default());
    test("equal", &contested, &[ENABLE], 1, 0, 1);
    test("one", &contested, &[ENABLE, "--ignore-3p", "0,1"], 1, 1, 0);
    test(
        "neither",
        &contested,
        &[ENABLE, "--ignore", "1,0", "--ignore-3p", "0,1"],
        1,
        0,
        1,
    );
    *high.r2.as_mut().unwrap().quality.last_mut().unwrap() = b'&';
    let unequal = fixture.archive("unequal", &[high.clone()], Default::default());
    test("strong", &unequal, &[ENABLE], 1, 1, 0);
    high.r1.quality.fill(b')');
    high.r2 = pair(0, seq.as_bytes(), ChemistryComparison::C2T).r2;
    high.r2.as_mut().unwrap().quality.fill(b')');
    let weak = fixture.archive("weak", &[high.clone()], Default::default());
    test("joint", &weak, &[ENABLE], 1, 1, 0);
    for end_3p in [End3p::Read, End3p::Fragment] {
        let ends = FragmentEndIntervals {
            trim: EndLengths([1, 0]),
            trim_3p: EndLengths([0, 1]),
            end_3p,
            ..Default::default()
        };
        let trimmed = fixture.archive(&format!("{end_3p:?}"), &[high.clone()], ends);
        test(&format!("trim-{end_3p:?}"), &trimmed, &[ENABLE], 1, 0, 1);
    }
    high.sources[0].acceptance = Some(BaseAcceptance::Shared(vec![1..4, 4..18]));
    let shared = fixture.archive("shared", &[high.clone()], Default::default());
    test("partial", &shared, &[ENABLE], 1, 0, 1);
    high.sources[0].state_dependent = true;
    let withheld = fixture.archive("veto", &[high], Default::default());
    test("withheld", &withheld, &[ENABLE], 1, 0, 0);
}

#[test]
fn split_pieces_pool_before_filtering_even_without_reference_cpgs() {
    let fixture = Fixture::new(&["CAACAACAA", "CAACAACAACAACAACAACAA"]);
    let mut row = pair(
        0,
        b"CAACAACAACAACAATAATAATAATAATAA",
        ChemistryComparison::C2T,
    );
    let mut second = row.sources[0].clone();
    second.contig_id = 1;
    second.intervals = row.sources[0].intervals.split_off(9);
    for interval in &mut second.intervals {
        interval.reference_start -= 9;
    }
    row.sources.push(second);
    let archive = fixture.archive("split", &[row], Default::default());
    let (_, e) = fixture.replay(&archive, "ch", &[ENABLE, "--no-dedup"]);
    let d = &e["methylation_details"];
    let qc = &d["non_conversion"];
    assert_eq!(qc["applied_filter"]["excluded_representatives"], 1);
    assert_eq!(qc["pre_filter"]["ch"]["retention_histogram"][10], 1);
    assert_eq!(qc["pre_filter"]["cpy"]["insufficient_callable_sites"], 1);
    assert!(d["cpg_coverage"]["forward"]["fraction"].is_null());
    let (_, e) = fixture.replay(
        &archive,
        "cpy",
        &[ENABLE, "--no-dedup", "--non-conversion-context", "cpy"],
    );
    let d = &e["methylation_details"];
    assert_eq!(d["non_conversion"]["applied_filter"]["fraction"], 0.0);
    assert_eq!(d["context_calls"]["chh"]["methylated"], 5);
    assert_eq!(d["context_calls"]["chh"]["unmethylated"], 5);
}

#[test]
fn repeated_sites_across_a_tile_edge_and_missing_cpg_calls_do_not_survive_rejection() {
    let sequence = "CTACTACTACTACTACGA";
    let genome = format!("{}{sequence}", "A".repeat(1023));
    let fixture = Fixture::new(&[&genome]);
    let mut row = pair(0, sequence.as_bytes(), ChemistryComparison::C2T);
    for column in &mut row.sources[0].intervals {
        column.reference_start += 1023;
    }
    // Turn the two observations into separate correspondences at each site.
    let mut other = row.sources[0].clone();
    for column in &mut other.intervals {
        column.read_start[0] = None;
    }
    for column in &mut row.sources[0].intervals {
        column.read_start[1] = None;
    }
    row.sources.push(other);
    row.r2.as_mut().unwrap().sequence[2] = b'A';
    let archive = fixture.archive("edge", &[row], Default::default());
    let (_, before) = fixture.replay(&archive, "before", &["--no-dedup"]);
    let (_, after) = fixture.replay(&archive, "after", &["--no-dedup", ENABLE]);
    let details = &before["methylation_details"];
    assert_eq!(details["context_calls"]["chh"]["methylated"], 5);
    assert_eq!(details["context_calls"]["cg"]["no_call"], 1);
    let details = &after["methylation_details"];
    assert_eq!(details["context_calls"]["cg"]["no_call"], 0);
    assert_eq!(
        details["non_conversion"]["applied_filter"]["removed_calls"]["chh"]["methylated"],
        5
    );
    assert_eq!(details["site_depth_histogram"], json!({}));
}
