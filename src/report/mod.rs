//! JSON and HTML views of a completed workflow.
use crate::fragment_record::{
    MappingCounts, MappingMeasurements, MappingPolicyProvenance, SourceAdapterSummary,
};
use crate::methylation::aggregation::{MbiasData, MethylationDetails, MethylationSettings};
use crate::molecule::MoleculeSummary;
use crate::runtime::budget::MemoryPlan;
use serde::Serialize;
use serde_json::Value;
use std::fmt::Write as _;
use std::fs::OpenOptions;
use std::io::Write as _;
use std::path::{Path, PathBuf};

pub const REPORT_FORMAT_VERSION: u32 = 1;

#[derive(Debug, Clone, Serialize)]
pub struct WorkflowSummary {
    pub format_version: u32,
    pub mode: &'static str,
    pub mapping_summary: MappingReport,
    pub execution_summary: ExecutionReport,
}

#[derive(Debug, Clone, Serialize)]
pub struct MappingReport {
    pub citlali_version: String,
    pub methylation_directionality: Option<&'static str>,
    pub reference_identity: String,
    pub logical_input_identity: String,
    pub artifact_integrity: Option<String>,
    pub fragments: u64,
    pub mapped: u64,
    pub equal_best_distinct_identity: u64,

    pub unmapped: u64,
    pub counts: MappingCounts,
    pub measurements: MappingMeasurements,
    pub policies: Vec<MappingPolicyProvenance>,
    pub adapter: Vec<SourceAdapterSummary>,
    pub sample_library: SampleLibraryReport,
}

#[derive(Debug, Clone, Serialize)]
pub struct SampleLibraryReport {
    pub sample_id: u64,
    pub sample_label: Option<String>,
    pub library_id: u64,
    pub library_label: Option<String>,
}

#[derive(Debug, Clone, Serialize)]
pub struct PatReport {
    pub path: PathBuf,
    pub index_path: PathBuf,
    pub sha256: String,
    pub index_sha256: String,
    pub molecules: u64,
    pub patterns: u64,
    pub overlong: u64,
}

#[derive(Debug, Clone, Serialize)]
pub struct CytosineReport {
    pub path: PathBuf,
    pub sha256: String,
    pub sites: u64,
}

#[derive(Debug, Clone, Serialize)]
pub struct ExecutionReport {
    pub invocation: &'static str,
    pub citlali_version: &'static str,
    pub methylation_settings: Option<MethylationSettings>,
    pub bam_records: Option<u64>,
    pub mapped_bam_records: Option<u64>,
    pub methylation_sites: Option<u64>,
    pub unavailable_molecule_keys: Option<u64>,
    pub methylation_confidence_rejected_fragments: Option<u64>,
    pub methylation_evidence_rows: Option<u64>,
    pub molecule_site_calls: Option<u64>,
    pub methylation_no_calls: Option<u64>,
    pub molecule_summary: Option<MoleculeSummary>,
    pub methylation_details: Option<MethylationDetails>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mbias: Option<MbiasData>,
    pub artifact: Option<PathBuf>,
    pub bam: Option<PathBuf>,
    pub bam_index: Option<PathBuf>,
    pub coverage: Option<PathBuf>,
    pub cpg_trace: Option<PathBuf>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pat: Option<PatReport>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cytosines: Option<CytosineReport>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cpg_report: Option<CytosineReport>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub merged_coverage: Option<CytosineReport>,
    pub bam_sha256: Option<String>,
    pub bam_index_sha256: Option<String>,
    pub coverage_sha256: Option<String>,
    pub memory: Option<MemoryPlan>,
    pub mapping_workers: Option<usize>,
    pub mapper_memory_budget_bytes: Option<usize>,
    pub mapper_memory_budget_high_water_bytes: Option<usize>,
    pub downstream_memory_budget_bytes: usize,
    /// Peak bytes charged to the output budget across streaming and finalization.
    pub downstream_memory_budget_high_water_bytes: u64,
    /// Whole execution temporary-file peak; absent until all spool files are measured.
    pub temporary_disk_high_water_bytes: Option<u64>,
    /// Peak bytes reported for completed external-sort spill files.
    pub reported_sort_spill_high_water_bytes: Option<u64>,
    pub streaming_wall_time_ms: u64,
    pub molecule_finish_wall_time_ms: Option<u64>,
    pub methylation_finish_wall_time_ms: Option<u64>,
    pub bam_finish_wall_time_ms: Option<u64>,
    /// Elapsed workflow time through output finalization, before writing reports.
    pub wall_time_ms: u64,
    pub cpu_time_ms: Option<u64>,
}

pub(crate) fn write_reports(root: &Path, summary: &WorkflowSummary) -> Result<(), String> {
    let json = serde_json::to_vec_pretty(summary).map_err(|error| error.to_string())?;
    let html = render_html(summary);
    let mut options = OpenOptions::new();
    options.write(true).create_new(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        options.mode(0o600);
    }
    for (name, bytes) in [
        ("citlali.json", json.as_slice()),
        ("citlali.html", html.as_bytes()),
    ] {
        // Only called while the whole report directory is still private.
        let mut file = options
            .open(root.join(name))
            .map_err(|error| error.to_string())?;
        file.write_all(bytes).map_err(|error| error.to_string())?;
        file.sync_all().map_err(|error| error.to_string())?;
    }
    Ok(())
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

fn as_text(value: &Value) -> String {
    match value {
        Value::Null => "not available".to_owned(),
        Value::String(value) => value.clone(),
        Value::Bool(value) => value.to_string(),
        Value::Number(value) => value.to_string(),
        other => other.to_string(),
    }
}

fn row(html: &mut String, label: &str, text: impl std::fmt::Display) {
    write!(
        html,
        "<tr><th scope=\"row\">{}</th><td>{}</td></tr>",
        escape_html(label),
        escape_html(&text.to_string())
    )
    .expect("string formatting");
}

fn optional_row(html: &mut String, label: &str, value: Option<impl std::fmt::Display>) {
    if let Some(value) = value {
        row(html, label, value);
    }
}

fn value_row(html: &mut String, label: &str, value: &Value) {
    row(html, label, as_text(value));
}

fn named_rows(html: &mut String, object: &Value) {
    match object {
        Value::Object(object) => {
            for (key, value) in object {
                value_row(html, key, value);
            }
        }
        Value::Array(items) => {
            for (index, item) in items.iter().enumerate() {
                value_row(html, &format!("entry {}", index + 1), item);
            }
        }
        _ => {}
    }
}

fn start_table(html: &mut String, title: &str) {
    write!(html, "<h3>{}</h3><table><tbody>", escape_html(title)).expect("string formatting");
}

fn end_table(html: &mut String) {
    html.push_str("</tbody></table>");
}

// These tables display the fields of typed subrecords under their serialized
// names, in the same lexical order as the original HTML. No report bytes are read.
fn serialized_rows(html: &mut String, fields: &impl Serialize) {
    named_rows(
        html,
        &serde_json::to_value(fields).expect("report table fields serialize to JSON"),
    );
}

fn object_table(html: &mut String, title: &str, fields: &impl Serialize) {
    start_table(html, title);
    serialized_rows(html, fields);
    end_table(html);
}

fn displayed(value: Option<impl std::fmt::Display>) -> String {
    value.map_or_else(|| "not available".to_owned(), |value| value.to_string())
}

fn percent(numerator: u64, denominator: u64) -> String {
    if denominator == 0 {
        return "not available".to_owned();
    }
    format!("{:.2}%", 100.0 * numerator as f64 / denominator as f64)
}

fn bytes_row(html: &mut String, label: &str, bytes: Option<impl std::fmt::Display>) {
    optional_row(html, label, bytes.map(|value| format!("{value} bytes")));
}

fn statistical_rows(html: &mut String, summary: &MappingReport) {
    let counts = &summary.counts;
    let physical = &counts.physical;
    html.push_str("<h2>Fragment interpretation</h2>");
    object_table(html, "Physical R1/R2 evidence", physical);
    object_table(html, "Input read roles", &counts.reads_by_role);

    html.push_str("<h2>Mapping</h2>");
    start_table(html, "Fragment outcomes");
    for (label, count) in [
        ("Fragments", summary.fragments),
        ("Mapped", summary.mapped),
        ("Distinct equal-best", summary.equal_best_distinct_identity),
        ("Unmapped", summary.unmapped),
    ] {
        row(html, label, count);
    }
    row(
        html,
        "Mapped fraction",
        percent(summary.mapped, summary.fragments),
    );
    end_table(html);
    if summary.fragments == 0 {
        html.push_str("<p>The input contained no fragments.</p>");
    } else if summary.mapped == 0 {
        html.push_str("<p>No input fragments were mapped.</p>");
    }

    let status = &counts.mapq_status;
    write!(
        html,
        "<p>Calibrated confidence: {}. Uncalibrated confidence: {}.</p>",
        status.calibrated, status.uncalibrated
    )
    .expect("string formatting");
    object_table(html, "MAPQ status", status);
    object_table(html, "Calibrated MAPQ histogram", &counts.calibrated_mapq);
    object_table(html, "Finite search diagnostics", &counts.search);
    object_table(
        html,
        "Multi-source confidence",
        &counts.component_confidence.mapq_status,
    );
    start_table(html, "Multi-source component counts");
    row(
        html,
        "Multi-source fragments",
        counts.component_confidence.multi_source_fragments,
    );
    row(html, "Components", counts.component_confidence.components);
    end_table(html);
    object_table(
        html,
        "Multi-source calibrated MAPQ histogram",
        &counts.component_confidence.calibrated_mapq,
    );
    object_table(html, "Molecule key availability", &counts.molecule_keys);
    object_table(html, "Mapping policies", &summary.policies);
    object_table(html, "Adapter candidates", &summary.adapter);
}

fn methylation_rows(html: &mut String, execution: &ExecutionReport, mode: &str) {
    let Some(details) = &execution.methylation_details else {
        html.push_str(if mode == "dna" {
            "<h2>Methylation</h2><p>Not applicable (DNA mode).</p>"
        } else {
            "<h2>Methylation</h2><p>CpG coverage was not requested.</p>"
        });
        return;
    };
    html.push_str("<h2>Methylation</h2>");
    let excluded = execution
        .methylation_settings
        .map(|settings| settings.end_excluded_bases);
    start_table(html, "Fragment ends excluded from quantification");
    row(
        html,
        "Bases from the R1 end",
        displayed(excluded.map(|ends| ends[0])),
    );
    row(
        html,
        "Bases from the R2 end",
        displayed(excluded.map(|ends| ends[1])),
    );
    end_table(html);
    if let Some(settings) = execution.methylation_settings {
        if settings.end_excluded_bases_3p != [0; 2] {
            start_table(html, "Read-local 3′ bases excluded from quantification");
            row(html, "R1", settings.end_excluded_bases_3p[0]);
            row(html, "R2", settings.end_excluded_bases_3p[1]);
            end_table(html);
        }
        object_table(html, "Coverage target", &settings.coverage_target);
        object_table(
            html,
            "Contexts emitted to coverage",
            &settings.coverage_contexts,
        );
    } else {
        object_table(html, "Coverage target", &());
        object_table(html, "Contexts emitted to coverage", &());
    }
    start_table(html, "Methylation processing");
    for (label, count) in [
        ("Coverage sites", execution.methylation_sites),
        (
            "Unavailable molecule keys",
            execution.unavailable_molecule_keys,
        ),
        (
            "Confidence rejected fragments",
            execution.methylation_confidence_rejected_fragments,
        ),
        (
            "Physical cytosine evidence rows",
            execution.methylation_evidence_rows,
        ),
        ("Molecule/site calls", execution.molecule_site_calls),
        ("NoCall", execution.methylation_no_calls),
    ] {
        row(html, label, displayed(count));
    }
    end_table(html);
    if execution.methylation_sites == Some(0) {
        html.push_str("<p>Coverage ran with no callable CpG sites. The methylated fraction is undefined when there are no methylated or unmethylated calls.</p>");
    }
    start_table(html, "Confidence exclusions");
    row(
        html,
        "Whole-fragment confidence",
        details.whole_confidence_rejected_fragments,
    );
    row(
        html,
        "Component confidence",
        details.component_confidence_rejected_fragments,
    );
    end_table(html);

    let contexts = &details.context_calls;
    for (context, counts) in [
        ("CG", &contexts.cg),
        ("CHG", &contexts.chg),
        ("CHH", &contexts.chh),
        ("UNRESOLVED", &contexts.unresolved),
    ] {
        object_table(html, &format!("{context} molecule/site calls"), counts);
        let fraction = percent(
            counts.methylated,
            counts.methylated.saturating_add(counts.unmethylated),
        );
        write!(
            html,
            "<p>{context} methylated callable fraction: {fraction}</p>"
        )
        .expect("string formatting");
    }
    object_table(
        html,
        "Callable depth histogram",
        &details.site_depth_histogram,
    );
    object_table(html, "Raw chemistry evidence", &details.chemistry_evidence);
    html.push_str("<h3>Raw-cycle methylation evidence</h3>");
    html.push_str("<p>Each array contains CG, CHG and CHH in that order. These are accepted raw observations after exclusions, before the molecule-site call.</p>");
    start_table(html, "Cycle / mate / context / chemistry");
    serialized_rows(html, &details.raw_cycle_evidence);
    end_table(html);
    if let Some(mbias) = &execution.mbias {
        mbias_rows(html, mbias);
    }
}

fn mbias_rows(html: &mut String, data: &MbiasData) {
    html.push_str("<h3 id=\"mbias\">M-bias by raw sequencing cycle</h3>");
    html.push_str("<p>See the fragment-end exclusions above. Raw cycles are 1-based from the FASTQ 5′ end. Unobserved rows are omitted; no exclusions are inferred from these rates.</p>");
    html.push_str("<p>Before exclusions: mapped and interpretable observations before terminal or primer exclusion and molecule-site reduction. Final support: one agreeing physical observation per final callable molecule-site, not every observation in an overlapping pair.</p>");
    start_table(
        html,
        "Recorded explicit primer intervals (raw 0-based, half-open)",
    );
    if data.primer_intervals.is_empty() {
        row(html, "Intervals", "No explicit primer intervals recorded");
    }
    for interval in &data.primer_intervals {
        row(
            html,
            &format!("{:?}:{}–{}", interval.mate, interval.start, interval.end),
            interval.annotations,
        );
    }
    end_table(html);
    for (label, cycles) in [
        ("Before exclusions", &data.pre_exclusion),
        ("Final molecular support", &data.final_support),
    ] {
        write!(html, "<details open><summary>{label}</summary><table><thead><tr><th scope=\"col\">Mate</th><th scope=\"col\">Context</th><th scope=\"col\">Chemistry</th><th scope=\"col\">Cycle</th><th scope=\"col\">M</th><th scope=\"col\">U</th><th scope=\"col\">Depth</th><th scope=\"col\">Methylated</th></tr></thead><tbody>").expect("string formatting");
        let mut any = false;
        for (&cycle, evidence) in cycles {
            for (mate, contexts) in [("R1", &evidence.r1), ("R2", &evidence.r2)] {
                for (context, counts) in ["CG", "CHG", "CHH"].into_iter().zip(contexts) {
                    for (chemistry, m, u) in [
                        ("C2T", counts.c2t_m, counts.c2t_u),
                        ("G2A", counts.g2a_m, counts.g2a_u),
                    ] {
                        let depth = m.saturating_add(u);
                        if depth == 0 {
                            continue;
                        }
                        any = true;
                        let methylated = percent(m, depth);
                        write!(html, "<tr><td>{mate}</td><td>{context}</td><td>{chemistry}</td><td>{cycle}</td><td>{m}</td><td>{u}</td><td>{depth}</td><td>{methylated}</td></tr>").expect("string formatting");
                    }
                }
            }
        }
        if !any {
            html.push_str("<tr><td colspan=\"8\">No observations</td></tr>");
        }
        html.push_str("</tbody></table></details>");
    }
}

fn render_html(summary: &WorkflowSummary) -> String {
    let mapping = &summary.mapping_summary;
    let execution = &summary.execution_summary;
    let mode = summary.mode;
    let mut html = String::from(
        "<!doctype html><html lang=\"en\"><head><meta charset=\"utf-8\">\
         <meta name=\"viewport\" content=\"width=device-width,initial-scale=1\">\
         <title>CITLALI report</title>\
         <style>body{font:16px/1.5 system-ui,sans-serif;max-width:80rem;margin:2rem auto;\
         padding:0 1rem;color:#111;background:#fff}section{margin:2rem 0}\
         table{border-collapse:collapse;max-width:100%;display:block;overflow-x:auto}\
         th,td{padding:.35rem .8rem;text-align:left;border-bottom:1px solid #bbb;\
         vertical-align:top;overflow-wrap:anywhere}th{font-weight:600}\
         h1,h2,h3{line-height:1.3}small{display:block}</style></head><body>",
    );
    write!(html, "<h1>CITLALI {}</h1>", escape_html(mode)).expect("string formatting");
    start_table(&mut html, "Run identity");
    row(&mut html, "Report format version", summary.format_version);
    row(
        &mut html,
        "Mapping software version",
        &mapping.citlali_version,
    );
    row(
        &mut html,
        "Report software version",
        execution.citlali_version,
    );
    row(&mut html, "Reference identity", &mapping.reference_identity);
    row(
        &mut html,
        "Logical input identity",
        &mapping.logical_input_identity,
    );
    row(
        &mut html,
        "Artifact integrity",
        mapping
            .artifact_integrity
            .as_deref()
            .unwrap_or("not available"),
    );
    row(&mut html, "Invocation", execution.invocation);
    let sample_library = &mapping.sample_library;
    row(
        &mut html,
        "Sample label",
        sample_library
            .sample_label
            .as_deref()
            .unwrap_or("not available"),
    );
    row(&mut html, "Sample ID", sample_library.sample_id);
    row(
        &mut html,
        "Library label",
        sample_library
            .library_label
            .as_deref()
            .unwrap_or("not available"),
    );
    row(&mut html, "Library ID", sample_library.library_id);
    if mode == "meth" {
        row(
            &mut html,
            "WGBS library directionality",
            mapping
                .methylation_directionality
                .unwrap_or("not available"),
        );
    }
    end_table(&mut html);

    statistical_rows(&mut html, mapping);
    if let Some(molecule) = &execution.molecule_summary {
        html.push_str("<h2>Molecule grouping</h2>");
        object_table(&mut html, "Molecule grouping", molecule);
        object_table(
            &mut html,
            "Molecule family-size histogram",
            &molecule.class_size_histogram,
        );
    } else {
        html.push_str("<h2>Molecule grouping</h2><p>Not applicable (DNA mode).</p>");
    }
    methylation_rows(&mut html, execution, mode);

    html.push_str("<h2>Resource measurements</h2>");
    start_table(&mut html, "Execution resources");
    if let Some(memory) = &execution.memory {
        let source = serde_json::to_value(memory.source).expect("memory budget source serializes");
        value_row(&mut html, "Memory budget source", &source);
        bytes_row(
            &mut html,
            "Detected memory ceiling",
            memory.detected_ceiling_bytes,
        );
        bytes_row(&mut html, "Memory budget", Some(memory.budget_bytes));
    }
    optional_row(&mut html, "Mapping workers", execution.mapping_workers);
    bytes_row(
        &mut html,
        "Mapper working memory budget",
        execution.mapper_memory_budget_bytes,
    );
    bytes_row(
        &mut html,
        "Peak mapper memory reservation",
        execution.mapper_memory_budget_high_water_bytes,
    );
    bytes_row(
        &mut html,
        "Output memory budget after streaming",
        Some(execution.downstream_memory_budget_bytes),
    );
    bytes_row(
        &mut html,
        "Peak downstream memory reservation",
        Some(execution.downstream_memory_budget_high_water_bytes),
    );
    bytes_row(
        &mut html,
        "Reported sort spill peak",
        execution.reported_sort_spill_high_water_bytes,
    );
    bytes_row(
        &mut html,
        "Execution temporary disk",
        execution.temporary_disk_high_water_bytes,
    );
    end_table(&mut html);
    start_table(&mut html, "Workflow time (ms)");
    let streaming = if execution.invocation == "export" {
        "Artifact reading and streaming"
    } else {
        "FASTQ input, mapping and streaming"
    };
    for (label, time) in [
        (streaming, Some(execution.streaming_wall_time_ms)),
        (
            "Molecule grouping and output routing",
            execution.molecule_finish_wall_time_ms,
        ),
        (
            "Methylation output",
            execution.methylation_finish_wall_time_ms,
        ),
        ("BAM and index output", execution.bam_finish_wall_time_ms),
        (
            "Workflow wall time before reporting",
            Some(execution.wall_time_ms),
        ),
        ("Workflow CPU time", execution.cpu_time_ms),
    ] {
        optional_row(&mut html, label, time);
    }
    end_table(&mut html);
    let mapper = &mapping.measurements;
    if mapper.mapper_memory_budget_high_water_bytes.is_some()
        || mapper.temporary_disk_high_water_bytes.is_some()
        || mapper.wall_time_ms.is_some()
        || mapper.cpu_time_ms.is_some()
    {
        object_table(&mut html, "Recorded mapping measurements", mapper);
    }

    html.push_str("<h2>Output files</h2>");
    start_table(&mut html, "Output paths and SHA-256");
    for (label, path) in [
        ("Artifact", &execution.artifact),
        ("BAM", &execution.bam),
        ("BAM index", &execution.bam_index),
        ("Coverage", &execution.coverage),
        ("CpG contributions", &execution.cpg_trace),
    ] {
        optional_row(&mut html, label, path.as_deref().map(Path::display));
    }
    for (label, digest) in [
        ("BAM SHA-256", &execution.bam_sha256),
        ("BAM index SHA-256", &execution.bam_index_sha256),
        ("Coverage SHA-256", &execution.coverage_sha256),
    ] {
        optional_row(&mut html, label, digest.as_deref());
    }
    if let Some(pat) = &execution.pat {
        row(&mut html, "Molecular CpG patterns", pat.path.display());
        row(&mut html, "PAT index", pat.index_path.display());
        row(&mut html, "PAT SHA-256", &pat.sha256);
        row(&mut html, "PAT index SHA-256", &pat.index_sha256);
        row(&mut html, "PAT molecules", pat.molecules);
        row(&mut html, "Distinct PAT patterns", pat.patterns);
        row(&mut html, "PAT molecules omitted for span", pat.overlong);
    }
    if let Some(report) = &execution.cytosines {
        row(
            &mut html,
            "Stranded CG/CHG/CHH cytosine table",
            report.path.display(),
        );
        row(&mut html, "Cytosine table SHA-256", &report.sha256);
        row(&mut html, "Callable cytosine sites", report.sites);
    }
    if let Some(report) = &execution.merged_coverage {
        row(
            &mut html,
            "Strand-merged CpG coverage",
            report.path.display(),
        );
        row(&mut html, "Merged coverage SHA-256", &report.sha256);
        row(&mut html, "Covered CpG sites, strands merged", report.sites);
    }
    if let Some(report) = &execution.cpg_report {
        row(&mut html, "Genome-wide CpG report", report.path.display());
        row(&mut html, "CpG report SHA-256", &report.sha256);
        row(&mut html, "Reference CpG cytosines", report.sites);
    }
    optional_row(&mut html, "BAM records", execution.bam_records);
    optional_row(
        &mut html,
        "Mapped BAM records",
        execution.mapped_bam_records,
    );
    end_table(&mut html);
    html.push_str("</body></html>");
    html
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn html_renders_typed_values_and_escapes_untrusted_metadata() {
        let mut counts = MappingCounts::default();
        counts.mapq_status.calibrated = 2;
        counts.mapq_status.uncalibrated = 1;
        let report = WorkflowSummary {
            format_version: REPORT_FORMAT_VERSION,
            mode: "dna",
            mapping_summary: MappingReport {
                citlali_version: "test".into(),
                methylation_directionality: None,
                reference_identity: "<script>alert('x')</script>".into(),
                logical_input_identity: "abc".into(),
                artifact_integrity: Some("def".into()),
                fragments: 4,
                mapped: 3,
                equal_best_distinct_identity: 0,
                unmapped: 1,
                counts,
                measurements: MappingMeasurements::default(),
                policies: vec![],
                adapter: vec![],
                sample_library: SampleLibraryReport {
                    sample_id: 0,
                    sample_label: Some("A & B".into()),
                    library_id: 0,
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
                unavailable_molecule_keys: None,
                methylation_confidence_rejected_fragments: None,
                methylation_evidence_rows: None,
                molecule_site_calls: None,
                methylation_no_calls: None,
                molecule_summary: None,
                methylation_details: None,
                artifact: None,
                bam: None,
                bam_index: None,
                coverage: None,
                cpg_trace: None,
                pat: None,
                cytosines: None,
                cpg_report: None,
                merged_coverage: None,
                mbias: None,
                bam_sha256: None,
                bam_index_sha256: None,
                coverage_sha256: None,
                memory: None,
                mapping_workers: None,
                mapper_memory_budget_bytes: None,
                mapper_memory_budget_high_water_bytes: None,
                downstream_memory_budget_bytes: 0,
                downstream_memory_budget_high_water_bytes: 0,
                temporary_disk_high_water_bytes: None,
                reported_sort_spill_high_water_bytes: Some(0),
                streaming_wall_time_ms: 26,
                molecule_finish_wall_time_ms: None,
                methylation_finish_wall_time_ms: None,
                bam_finish_wall_time_ms: None,
                wall_time_ms: 26,
                cpu_time_ms: None,
            },
        };
        let html = render_html(&report);
        assert!(html.contains("CITLALI dna"));
        assert!(html.contains("Fragments</th><td>4"));
        assert!(html.contains("Mapped fraction</th><td>75.00%"));
        assert!(html.contains("Calibrated confidence: 2"));
        assert!(html.contains("Artifact reading and streaming</th><td>26"));
        assert!(html.contains("Reported sort spill peak</th><td>0 bytes"));
        assert!(!html.contains("Mapping workers"));
        assert!(html.contains("Not applicable (DNA mode)."));
        assert!(html.contains("A &amp; B"));
        assert!(html.contains("&lt;script&gt;"));
        assert!(!html.contains("<script>"));
    }
}
