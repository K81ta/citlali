//! JSON and HTML views of a completed workflow.
mod html;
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
use std::collections::BTreeMap;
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
    pub insert_sizes: BTreeMap<u64, u64>,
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

#[derive(Debug, Clone, Serialize)]
pub struct MateQc {
    pub raw_bases: Vec<u64>,
    pub phred_sum: Vec<u64>,
    /// A, C, G, T and other bases at each raw cycle.
    pub bases: Vec<[u64; 5]>,
    #[serde(serialize_with = "serialize_gc")]
    pub gc_percent: [u64; 101],
    pub no_canonical_bases: u64,
}

fn serialize_gc<S: serde::Serializer>(bins: &[u64; 101], serializer: S) -> Result<S::Ok, S::Error> {
    bins.as_slice().serialize(serializer)
}

impl Default for MateQc {
    fn default() -> Self {
        Self {
            raw_bases: vec![],
            phred_sum: vec![],
            bases: vec![],
            gc_percent: [0; 101],
            no_canonical_bases: 0,
        }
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
    pub histogram: BTreeMap<u64, u64>,
    pub resolved: u64,
    pub p25_bp: Option<u64>,
    pub median_bp: Option<u64>,
    pub p75_bp: Option<u64>,
}

impl From<BTreeMap<u64, u64>> for FragmentLengthReport {
    fn from(histogram: BTreeMap<u64, u64>) -> Self {
        let resolved: u64 = histogram.values().sum();
        let quartile = |quarter: u128| {
            let rank = (u128::from(resolved) * quarter).div_ceil(4) as u64;
            let mut seen = 0;
            histogram.iter().find_map(|(&bp, &count)| {
                seen += count;
                (seen >= rank).then_some(bp)
            })
        };
        Self {
            resolved,
            p25_bp: quartile(1),
            median_bp: quartile(2),
            p75_bp: quartile(3),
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
    /// Peak bytes charged to the output budget across streaming and finalization.
    pub downstream_memory_budget_high_water_bytes: u64,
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

    let mut html = File::create_new(root.join("citlali.html"))?;
    html.write_all(html::render(summary).as_bytes())?;
    html.sync_all()?;
    Ok(())
}

/// Where 3′ lengths start, in words.
pub(crate) fn three_prime_start(end: End3p) -> &'static str {
    match end {
        End3p::Read => "the end of every read",
        End3p::Fragment => "the known fragment end",
    }
}

pub(crate) fn escape_html(value: &str) -> String {
    let mut out = String::with_capacity(value.len());
    for ch in value.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&#39;"),
            other => out.push(other),
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fragment_length_quartiles_count_fragments_not_distinct_lengths() {
        let report = FragmentLengthReport::from(BTreeMap::from([(40, 1), (110, 2), (166, 1)]));
        assert_eq!(report.resolved, 4);
        assert_eq!(
            [report.p25_bp, report.median_bp, report.p75_bp],
            [Some(40), Some(110), Some(110)]
        );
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
        assert_eq!(
            web::check_document(&html),
            serde_json::to_value(&report).unwrap()
        );
    }

    #[test]
    fn html_renders_typed_values_and_escapes_untrusted_metadata() {
        let report = test_report();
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
        assert_eq!(
            web::check_document(&html),
            serde_json::to_value(&report).unwrap()
        );
        assert!(html.contains("Trim 5′</th><td>0</td><td>0</td>"));
        let mut single = report;
        single.mapping_summary.single_end = true;
        let html = html::render(&single);
        assert!(html.contains("Reads</th>"));
        assert!(html.contains("Trim 5′</th><td>0</td></tr>"));
        assert!(!html.contains("R2 (bp)"));
    }
}
