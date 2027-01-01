//! JSON and HTML views of a completed workflow.
mod html;
pub(crate) mod qc;
pub use qc::Histogram;
pub(crate) mod web;

use crate::fragment_record::{
    AdapterCandidateSummary, End3p, FragmentEndIntervals, MappingCounts, MoleculeGroupingPolicy,
};
use crate::methylation::aggregation::{
    ContextBreakdown, MbiasData, MethylationDetails, MethylationSettings,
};
use crate::molecule::MoleculeSummary;
use crate::runtime::budget::MemoryPlan;
use serde::Serialize;

use std::fs::File;
use std::io::{BufWriter, Write as _};
use std::path::Path;

#[derive(Debug, Clone, Serialize)]
pub struct WorkflowSummary {
    pub mode: &'static str,
    pub mapping_summary: MappingReport,
    pub execution_summary: ExecutionReport,
    #[serde(skip)]
    pub runtime: ExecutionTelemetry,
}

pub(crate) const FRAGMENT_MAPQ_BINS: usize = 61;
pub(crate) const OUTER_5P_BIN_WIDTH: usize = 10;
pub(crate) const OUTER_5P_BINS: usize = 101;

#[derive(Debug, Clone, Serialize)]
pub struct MappingReport {
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub single_end: bool,
    pub citlali_version: String,
    pub methylation_directionality: Option<&'static str>,
    pub reference_identity: String,
    pub fragments: u64,
    pub mapped: u64,
    pub unmapped: u64,
    pub counts: MappingCounts,
    pub read_qc: ReadQc,
    /// Resolved physical lengths and eligible disjoint outer spans, in bp.
    pub insert_sizes: Histogram,
    pub fragment_lengths: FragmentLengthReport,
    /// Mapped fragments by placement MAPQ, before duplicate grouping.
    pub fragment_mapq: Vec<u64>,
    /// Unresolved, disjoint inward pairs by unclipped span, with a final overflow bin.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub outer_5p_spans: Option<Vec<u64>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bisulfite_strands: Option<BisulfiteStrandCounts>,
    pub end_intervals: FragmentEndIntervals,
    pub molecule_grouping: MoleculeGroupingPolicy,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub max_mate_gap: Option<u64>,
    pub adapter_candidates: Vec<AdapterCandidateSummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub adapter_selection: Option<crate::fragment_record::AdapterSelection>,
    pub sample_library: SampleLibraryReport,
}

#[derive(Debug, Clone, Default, Serialize)]
pub struct ReadQc {
    pub r1: MateQc,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub r2: Option<MateQc>,
}

#[derive(Debug, Clone)]
pub struct MateQc {
    pub(crate) cycles: qc::Rows<7>,
    pub(crate) length: usize,
    pub gc_percent: [u64; 101],
    pub no_canonical_bases: u64,
}

impl Default for MateQc {
    fn default() -> Self {
        Self {
            cycles: Default::default(),
            length: 0,
            gc_percent: [0; 101],
            no_canonical_bases: 0,
        }
    }
}

impl MateQc {
    /// Raw base count, Phred sum and A/C/G/T/other counts in cycle order.
    pub fn cycles(&self) -> impl Iterator<Item = Result<(u64, u64, [u64; 5]), String>> + '_ {
        let mut rows = self.cycles.iter().peekable();
        (1..=self.length as u64).map(move |key| match rows.peek() {
            Some(Ok((position, _))) if *position > self.length as u64 => {
                Err("invalid read QC cycle".into())
            }
            Some(Ok((position, _))) if *position > key => Ok((0, 0, [0; 5])),
            None => Ok((0, 0, [0; 5])),
            _ => {
                let (position, [n, q, a, c, g, t, other]) = rows.next().unwrap()?;
                if position != key {
                    return Err("invalid read QC cycle".into());
                }
                Ok((n, q, [a, c, g, t, other]))
            }
        })
    }
}

struct CycleColumn<'a>(&'a MateQc, usize);
impl Serialize for CycleColumn<'_> {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        use serde::ser::{Error as _, SerializeSeq};
        let mut seq = serializer.serialize_seq(Some(self.0.length))?;
        for cycle in self.0.cycles() {
            let (n, q, bases) = cycle.map_err(S::Error::custom)?;
            match self.1 {
                0 => seq.serialize_element(&n)?,
                1 => seq.serialize_element(&q)?,
                _ => seq.serialize_element(&bases)?,
            }
        }
        seq.end()
    }
}

impl Serialize for MateQc {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        use serde::ser::SerializeStruct;
        let mut fields = serializer.serialize_struct("MateQc", 5)?;
        for (i, name) in ["raw_bases", "phred_sum", "bases"].into_iter().enumerate() {
            fields.serialize_field(name, &CycleColumn(self, i))?;
        }
        fields.serialize_field("gc_percent", self.gc_percent.as_slice())?;
        fields.serialize_field("no_canonical_bases", &self.no_canonical_bases)?;
        fields.end()
    }
}

/// Each mapped fragment has one count, before duplicate grouping.
#[derive(Debug, Clone, Copy, Default, Serialize)]
pub struct BisulfiteStrandCounts {
    pub ot: u64,
    pub ctot: u64,
    pub ctob: u64,
    pub ob: u64,
    pub unclassified: u64,
}

impl BisulfiteStrandCounts {
    pub(super) fn classified(self) -> [u64; 4] {
        [self.ot, self.ctot, self.ctob, self.ob]
    }
}

/// Exact physical lengths of mapped fragments, before molecule grouping.
#[derive(Debug, Clone, Default, Serialize)]
pub struct FragmentLengthReport {
    pub histogram: Histogram,
    pub resolved: u64,
    pub p25_bp: Option<u64>,
    pub median_bp: Option<u64>,
    pub p75_bp: Option<u64>,
}

impl From<Histogram> for FragmentLengthReport {
    fn from(histogram: Histogram) -> Self {
        let [p25_bp, median_bp, p75_bp] = histogram.quartiles;
        Self {
            resolved: histogram.total,
            p25_bp,
            median_bp,
            p75_bp,
            histogram,
        }
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct SampleLibraryReport {
    pub sample_label: Option<String>,
    pub library_label: Option<String>,
}

#[derive(Debug, Clone, Serialize)]
pub struct PatReport {
    pub path: String,
    pub index_path: String,
    pub molecules: u64,
    pub patterns: u64,
    pub overlong: u64,
}

#[derive(Debug, Clone, Serialize)]
pub struct CytosineReport {
    pub path: String,
    pub sites: u64,
}

#[derive(Debug, Clone, Serialize)]
pub struct OutputFileReport {
    pub path: String,
}

#[derive(Debug, Clone, Default, Serialize)]
pub struct PerContigReport {
    pub contigs: Vec<ContigReport>,
    pub multi_contig_fragments: u64,
}

#[derive(Debug, Clone, Serialize)]
pub struct ContigReport {
    pub name: String,
    pub mapped_fragments: u64,
    pub context_calls: Option<ContextBreakdown>,
}

#[derive(Debug, Clone, Serialize)]
pub struct ExecutionReport {
    pub invocation: &'static str,
    pub citlali_version: &'static str,
    pub methylation_settings: Option<MethylationSettings>,
    pub bam_records: Option<u64>,
    pub mapped_bam_records: Option<u64>,
    pub methylation_sites: Option<u64>,
    pub methylation_confidence_rejected_fragments: Option<u64>,
    pub molecule_summary: Option<MoleculeSummary>,
    pub molecule_grouping: MoleculeGroupingPolicy,
    pub per_contig: PerContigReport,
    pub methylation_details: Option<MethylationDetails>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mbias: Option<MbiasData>,
    pub artifact: Option<String>,
    pub bam: Option<String>,
    pub bam_index: Option<String>,
    pub coverage: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pat: Option<PatReport>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cx_report: Option<CytosineReport>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cpg_report: Option<CytosineReport>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub merged_coverage: Option<CytosineReport>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fragment_length_methylation: Option<OutputFileReport>,
}

/// Resource usage and timings for the caller, excluded from published reports.
#[derive(Debug, Clone, Default)]
pub struct ExecutionTelemetry {
    pub memory: Option<MemoryPlan>,
    pub mapping_workers: Option<usize>,
    pub mapper_memory_budget_bytes: Option<usize>,
    pub mapper_memory_budget_high_water_bytes: Option<usize>,
    pub downstream_memory_budget_bytes: usize,
    /// Maximum sampled sum of catalog and tallies, per-record projections,
    /// weights and methylation counts. Excludes sorters, QC and codec storage.
    pub observed_projection_and_counts_bytes: u64,
    /// Peak bytes reported for completed external-sort spill files.
    pub reported_sort_spill_high_water_bytes: Option<u64>,
    pub streaming_wall_time_ms: u64,
    pub molecule_finish_wall_time_ms: Option<u64>,
    pub methylation_finish_wall_time_ms: Option<u64>,
    pub bam_finish_wall_time_ms: Option<u64>,
    /// Elapsed workflow time through output finalization, before writing reports.
    pub wall_time_ms: u64,
}

pub(crate) fn write_reports(root: &Path, summary: &WorkflowSummary) -> std::io::Result<()> {
    let mut json = BufWriter::new(File::create_new(root.join("citlali.json"))?);
    serde_json::to_writer_pretty(&mut json, summary)?;
    json.flush()?;
    json.get_ref().sync_all()?;

    let mut html = BufWriter::new(File::create_new(root.join("citlali.html"))?);
    html::write(&mut html, summary)?;
    html.flush()?;
    html.get_ref().sync_all()?;
    Ok(())
}

/// Where 3′ lengths start, in words.
pub(crate) fn three_prime_start(end: End3p) -> &'static str {
    match end {
        End3p::Read => "the end of every read",
        End3p::Fragment => "the known fragment end",
    }
}

/// Escape directly into the enclosing formatter, even for large user labels.
pub(crate) fn escape_html(value: &str) -> impl std::fmt::Display + '_ {
    struct Escaped<'a>(&'a str);
    impl std::fmt::Display for Escaped<'_> {
        fn fmt(&self, out: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
            let mut start = 0;
            for (i, byte) in self.0.bytes().enumerate() {
                let entity = match byte {
                    b'&' => "&amp;",
                    b'<' => "&lt;",
                    b'>' => "&gt;",
                    b'"' => "&quot;",
                    b'\'' => "&#39;",
                    _ => continue,
                };
                out.write_str(&self.0[start..i])?;
                out.write_str(entity)?;
                start = i + 1;
            }
            out.write_str(&self.0[start..])
        }
    }
    Escaped(value)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fragment_length_quartiles_count_fragments_not_distinct_lengths() {
        let (_dir, config, memory, tracker) = qc::test_config();
        let mut sizes = qc::GroupSizes::new(&config, &memory, &tracker).unwrap();
        for size in [40, 110, 110, 166] {
            sizes.add(size).unwrap();
        }
        let report = FragmentLengthReport::from(sizes.finish().unwrap());
        assert_eq!(report.resolved, 4);
        assert_eq!(
            [report.p25_bp, report.median_bp, report.p75_bp],
            [Some(40), Some(110), Some(110)]
        );
    }

    fn assert_chart_data(html: &str, json: &serde_json::Value) {
        let mut expected = json.clone();
        expected.as_object_mut().unwrap().remove("mode");
        for (section, plotted) in [
            (
                "mapping_summary",
                &[
                    "single_end",
                    "mapped",
                    "read_qc",
                    "insert_sizes",
                    "fragment_lengths",
                    "fragment_mapq",
                ][..],
            ),
            (
                "execution_summary",
                &[
                    "molecule_summary",
                    "methylation_settings",
                    "methylation_details",
                    "mbias",
                ][..],
            ),
        ] {
            expected[section]
                .as_object_mut()
                .unwrap()
                .retain(|k, _| plotted.contains(&k.as_str()));
        }
        assert_eq!(web::check_document(html), expected);
    }

    fn test_report() -> WorkflowSummary {
        WorkflowSummary {
            mode: "dna",
            mapping_summary: MappingReport {
                single_end: false,
                citlali_version: "test".into(),
                methylation_directionality: None,
                reference_identity: "<script>alert('x')</script>".into(),
                fragments: 4,
                mapped: 3,
                unmapped: 1,
                counts: MappingCounts {
                    equal_best_distinct_identity: 1,
                    ..Default::default()
                },
                read_qc: Default::default(),
                insert_sizes: Default::default(),
                fragment_lengths: FragmentLengthReport::default(),
                fragment_mapq: vec![0; FRAGMENT_MAPQ_BINS],
                outer_5p_spans: Some(vec![0; OUTER_5P_BINS]),
                bisulfite_strands: None,
                end_intervals: FragmentEndIntervals::default(),
                molecule_grouping: MoleculeGroupingPolicy::Coordinate,
                max_mate_gap: Some(1000),
                adapter_candidates: vec![],
                adapter_selection: None,
                sample_library: SampleLibraryReport {
                    sample_label: Some("A & B".into()),
                    library_label: None,
                },
            },
            execution_summary: ExecutionReport {
                invocation: "export",
                citlali_version: "test",
                methylation_settings: None,
                bam_records: None,
                mapped_bam_records: None,
                methylation_sites: None,
                methylation_confidence_rejected_fragments: None,
                molecule_summary: None,
                molecule_grouping: MoleculeGroupingPolicy::None,
                per_contig: PerContigReport::default(),
                methylation_details: None,
                artifact: None,
                bam: None,
                bam_index: None,
                coverage: None,
                pat: None,
                cx_report: None,
                cpg_report: None,
                merged_coverage: None,
                fragment_length_methylation: None,
                mbias: None,
            },
            runtime: ExecutionTelemetry::default(),
        }
    }

    #[test]
    fn both_reports_replay_the_same_sparse_tail_and_empty_cycles() {
        let (scratch, config, memory, tracker) = qc::test_config();
        let mut report = test_report();
        let mut lengths = qc::Counters::<2, 1>::new(&config, &memory, &tracker).unwrap();
        lengths.observe(0, 100, [1, 1]).unwrap();
        lengths.observe(0, 901, [0, 1]).unwrap();
        let [rows] = lengths.finish().unwrap();
        report.mapping_summary.insert_sizes = Histogram::new(rows.clone(), 1).unwrap();
        report.mapping_summary.fragment_lengths = Histogram::new(rows, 0).unwrap().into();
        let mut cycles = qc::Counters::<7, 1>::new(&config, &memory, &tracker).unwrap();
        cycles.observe(0, 1, [1, 21, 1, 0, 0, 0, 0]).unwrap();
        cycles.observe(0, 600, [1, 40, 0, 1, 0, 0, 0]).unwrap();
        let [rows] = cycles.finish().unwrap();
        let mate = &mut report.mapping_summary.read_qc.r1;
        mate.length = 601;
        mate.cycles = rows;
        report.mapping_summary.sample_library.sample_label =
            Some("試料</script>\u{2028}&\u{2029}".into());
        let output = tempfile::tempdir().unwrap();
        write_reports(output.path(), &report).unwrap();
        let replay = report.clone();
        drop(report);
        let json: serde_json::Value =
            serde_json::from_slice(&std::fs::read(output.path().join("citlali.json")).unwrap())
                .unwrap();
        let html = std::fs::read_to_string(output.path().join("citlali.html")).unwrap();
        assert_chart_data(&html, &json);
        assert_eq!(serde_json::to_value(replay).unwrap(), json);
        assert_eq!(scratch.path().read_dir().unwrap().count(), 0);
        scratch.close().unwrap();
        assert!(html.contains("500.5 bp"));
        let mapping = &json["mapping_summary"];
        assert_eq!(mapping["fragment_lengths"]["median_bp"], 100);
        assert_eq!(mapping["insert_sizes"]["901"], 1);
        let r1 = &mapping["read_qc"]["r1"];
        assert_eq!(r1["bases"].as_array().unwrap().len(), 601);
        assert_eq!(r1["bases"][599], serde_json::json!([0, 1, 0, 0, 0]));
        assert_eq!(r1["phred_sum"][598], 0);
        assert_eq!(r1["phred_sum"][599], 40);
        assert_eq!(r1["raw_bases"][600], 0);
    }

    #[test]
    fn json_preserves_pretty_serialization_and_never_overwrites() {
        let temp = tempfile::tempdir().unwrap();
        let mut report = test_report();
        let mut details = MethylationDetails::default();
        details.context_calls.cg.methylated = 3;
        details.context_calls.cg.unmethylated = 6;
        details.context_calls.cg.no_call = 4;
        report.execution_summary.methylation_details = Some(details);
        write_reports(temp.path(), &report).unwrap();
        let path = temp.path().join("citlali.json");
        let original = std::fs::read(&path).unwrap();
        assert_eq!(original, serde_json::to_vec_pretty(&report).unwrap());
        let value: serde_json::Value = serde_json::from_slice(&original).unwrap();
        assert_eq!(
            value["mapping_summary"]["counts"]["equal_best_distinct_identity"],
            1
        );
        assert!(value["mapping_summary"]
            .get("equal_best_distinct_identity")
            .is_none());
        let execution = &value["execution_summary"];
        for key in [
            "unavailable_molecule_keys",
            "methylation_evidence_rows",
            "molecule_site_calls",
            "methylation_no_calls",
        ] {
            assert!(execution.get(key).is_none(), "{key} is duplicated");
        }
        let details = &execution["methylation_details"];
        assert_eq!(details["context_calls"]["cg"]["no_call"], 4);
        for key in [
            "whole_confidence_rejected_fragments",
            "component_confidence_rejected_fragments",
        ] {
            assert!(details.get(key).is_none(), "{key} is not a report metric");
        }
        assert!(write_reports(temp.path(), &report).is_err());
        assert_eq!(std::fs::read(path).unwrap(), original);
    }

    #[test]
    fn methylation_dashboard_embeds_the_same_data_with_or_without_quantification() {
        let mut report = test_report();
        report.mode = "meth";
        report.mapping_summary.methylation_directionality = Some("pbat");
        report.mapping_summary.bisulfite_strands = Some(Default::default());
        let html = html::render(&report);
        assert!(html.contains("<h3>Bisulfite strands</h3>"));
        assert!(!html.contains("<h2>M-bias</h2>"));
        assert!(!html.contains("<h3>Molecule non-conversion"));
        let mut details = MethylationDetails {
            non_conversion: Some(crate::methylation::aggregation::NonConversion::new(None)),
            ..Default::default()
        };
        report.execution_summary.methylation_details = Some(details.clone());
        let html = html::render(&report);
        assert!(html.contains("<h3>Molecule non-conversion (≥50%, ≥5 retained)</h3>"));
        assert!(!html.contains("<h3>Applied filter</h3>"));
        assert!(html.contains("Non-conversion filter</th><td>Off"));
        assert!(!html.contains(">Removed M<"));
        details.non_conversion = Some(crate::methylation::aggregation::NonConversion::new(Some(
            crate::workflow::NonConversionFilter {
                context: crate::workflow::NonConversionContext::Cpy,
                min_rate: "70%".parse().unwrap(),
                ..Default::default()
            },
        )));
        report.execution_summary.methylation_details = Some(details);
        report.execution_summary.mbias = Some(Default::default());
        let html = html::render(&report);
        assert!(html.contains("<h2>M-bias</h2>"));
        assert!(html.contains(r#"<th scope="col">&lt;5 sites</th><th scope="col">Evaluated</th>"#));
        let summary = html
            .split_once("<h3>Applied filter</h3>")
            .unwrap()
            .1
            .split_once("<figure")
            .unwrap()
            .0;
        assert!(summary.contains("<h3>Molecule non-conversion (≥50%, ≥5 retained)</h3>"));
        assert!(!summary.contains(r#"<p class="note">"#));
        assert!(html.contains(r#"data-rate="70%""#));
        assert!(html.contains("CpY, ≥70%, ≥5 retained"));
        assert!(html.contains(">Removed M<"));
        assert_eq!(html, html::render(&report));
        assert_chart_data(&html, &serde_json::to_value(&report).unwrap());
    }

    #[test]
    fn html_propagates_a_short_write_inside_the_static_summary() {
        let report = test_report();
        let expected = html::render(&report);
        let limit = expected.find("Mapped without tie").unwrap() + 1;
        let mut prefix = vec![0; limit];
        let error = html::write(&mut prefix.as_mut_slice(), &report).unwrap_err();
        assert_eq!(error.kind(), std::io::ErrorKind::WriteZero);
        assert_eq!(prefix, &expected.as_bytes()[..limit]);
    }

    #[test]
    fn html_renders_typed_values_and_escapes_untrusted_metadata() {
        let mut report = test_report();
        let html = html::render(&report);
        assert!(html.contains("Input</dt><dd class=\"n\">4<"));
        assert!(html.contains("Mapped</dt><dd class=\"n\">75.0%<"));
        assert!(html.contains("Mapped without tie</th><td>2</td><td>50.0%</td>"));
        assert!(html.contains("Tied for best</th><td>1</td><td>25.0%</td>"));
        assert!(!html.contains("Run time"));
        assert!(!html.contains("Mapping threads") && !html.contains("Methylation"));
        assert!(html.contains("<h1>A &amp; B</h1>"));
        assert!(html.contains("&lt;script&gt;"));
        assert!(!html.contains("<script>alert"));
        assert_eq!(html, html::render(&report));
        assert_chart_data(&html, &serde_json::to_value(&report).unwrap());
        assert!(html.contains("Trim 5′</th><td>0</td><td>0</td>"));
        report
            .execution_summary
            .per_contig
            .contigs
            .push(ContigReport {
                name: "unplotted-control".to_owned(),
                mapped_fragments: 1,
                context_calls: None,
            });
        assert_eq!(html::render(&report), html);
        assert_eq!(
            serde_json::to_value(&report).unwrap()["execution_summary"]["per_contig"]["contigs"][0]
                ["name"],
            "unplotted-control"
        );
        let mut single = report;
        single.mapping_summary.single_end = true;
        let html = html::render(&single);
        assert!(html.contains("Reads</th>"));
        assert!(html.contains("Trim 5′</th><td>0</td></tr>"));
        assert!(!html.contains("R2 (bp)"));
    }
}
