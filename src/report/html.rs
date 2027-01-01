//! Static summary, file links and provenance remain readable without scripts.
use super::web::{count, number_rows, percent, table};
use super::{escape_html, web, WorkflowSummary};
use crate::fragment_record::{MoleculeGroupingPolicy, MoleculeKeyCounts};
use crate::methylation::aggregation::MethylationDetails;
use crate::workflow::{NonConversionContext, NonConversionFilter};
use std::fmt;

fn meter(n: u64, total: u64, tone: &str) -> String {
    format!(
        r#"<span class="meter" aria-hidden="true"><i style="width:{};background:var(--{tone})"></i></span>"#,
        percent(n, total.max(1), 4)
    )
}

// Average both central observations, including pair spans in the plotted distribution.
fn median_length(hist: &super::Histogram) -> String {
    let (Some(a), Some(b)) = (hist.quartiles[1], hist.upper_middle) else {
        return "–".into();
    };
    let fraction = if (b - a) % 2 == 0 { "" } else { ".5" };
    format!("{}{fraction} bp", count(a + (b - a) / 2))
}

/// The pairs that duplicate marking had to leave out, and why.
fn unchecked_pairs(keys: &MoleculeKeyCounts, unit: &str) -> Option<String> {
    let reasons: Vec<_> = [
        (keys.endpoint_unresolved, "with an uncertain fragment end"),
        (keys.equal_best, "with placements tied for best"),
        (keys.no_placement, "not mapped"),
    ]
    .into_iter()
    .filter(|&(pairs, _)| pairs > 0)
    .map(|(pairs, reason)| format!("{} {reason}", count(pairs)))
    .collect();
    (!reasons.is_empty())
        .then(|| format!("{unit} not checked for duplicates: {}.", reasons.join(", ")))
}

#[cfg(test)]
pub(super) fn render(summary: &WorkflowSummary) -> String {
    let mut html = Vec::new();
    write(&mut html, summary).unwrap();
    String::from_utf8(html).unwrap()
}

pub(super) fn write(
    out: &mut impl std::io::Write,
    summary: &WorkflowSummary,
) -> std::io::Result<()> {
    let title = summary
        .mapping_summary
        .sample_library
        .sample_label
        .as_deref()
        .unwrap_or("Mapping report");
    let js = if summary.mode == "meth" {
        concat!(
            include_str!("web/strands.js"),
            include_str!("web/methylation.js"),
            include_str!("web/report.js")
        )
    } else {
        include_str!("web/report.js")
    };
    // Stream the chart inputs without cloning histogram or cycle data.
    // In particular, the full per-contig table belongs only in citlali.json.
    let m = &summary.mapping_summary;
    let e = &summary.execution_summary;
    let charts = ChartData {
        mapping_summary: MappingCharts {
            single_end: m.single_end,
            mapped: m.mapped,
            read_qc: &m.read_qc,
            insert_sizes: &m.insert_sizes,
            fragment_lengths: &m.fragment_lengths,
            fragment_mapq: &m.fragment_mapq,
        },
        execution_summary: ExecutionCharts {
            molecule_summary: e.molecule_summary.as_ref(),
            methylation_settings: e.methylation_settings.as_ref(),
            methylation_details: e.methylation_details.as_ref(),
            mbias: e.mbias.as_ref(),
        },
    };
    web::write(out, title, Body(summary, title), &charts, js)
}

#[derive(serde::Serialize)]
struct ChartData<'a> {
    mapping_summary: MappingCharts<'a>,
    execution_summary: ExecutionCharts<'a>,
}

#[derive(serde::Serialize)]
struct MappingCharts<'a> {
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    single_end: bool,
    mapped: u64,
    read_qc: &'a super::ReadQc,
    insert_sizes: &'a super::Histogram,
    fragment_lengths: &'a super::FragmentLengthReport,
    fragment_mapq: &'a [u64],
}

#[derive(serde::Serialize)]
struct ExecutionCharts<'a> {
    molecule_summary: Option<&'a super::MoleculeSummary>,
    methylation_settings: Option<&'a super::MethylationSettings>,
    methylation_details: Option<&'a MethylationDetails>,
    #[serde(skip_serializing_if = "Option::is_none")]
    mbias: Option<&'a super::MbiasData>,
}

struct Body<'a>(&'a WorkflowSummary, &'a str);
impl fmt::Display for Body<'_> {
    fn fmt(&self, html: &mut fmt::Formatter<'_>) -> fmt::Result {
        write_body(html, self.0, self.1)
    }
}

fn write_body(
    html: &mut fmt::Formatter<'_>,
    summary: &WorkflowSummary,
    title: &str,
) -> fmt::Result {
    let mapping = &summary.mapping_summary;
    let run = &summary.execution_summary;
    let methylation = summary.mode == "meth";
    let details = run.methylation_details.as_ref();
    let grouped = run
        .molecule_summary
        .as_ref()
        .filter(|molecules| molecules.class_size_histogram.is_some());
    let labels = &mapping.sample_library;
    let protocol = mapping
        .methylation_directionality
        .map_or_else(|| "DNA".to_owned(), |d| format!("Methylation, {d}"));
    let layout = if mapping.single_end {
        "Single-end"
    } else {
        "Paired-end"
    };
    let adapter = match mapping.adapter_selection {
        Some(s) => web::kit(s.kit, s.mode),
        None => "Unspecified",
    };
    let adapters = web::adapter_label(adapter);
    write!(
        html,
        r#"<header id="overview" data-nav="Overview"><h1>{}</h1><p class="meta">{protocol} · {layout}"#,
        escape_html(title),
    )?;
    if let Some(library) = &labels.library_label {
        write!(html, " · {}", escape_html(library))?;
    }
    write!(
        html,
        r#" · {adapters} · CITLALI {}</p><dl class="stats">"#,
        escape_html(run.citlali_version)
    )?;
    let tied = mapping.counts.equal_best_distinct_identity;
    let (unit, column) = if mapping.single_end {
        ("reads", "Reads")
    } else {
        ("pairs", "Pairs")
    };
    let pairs = mapping.fragments;
    let mut stat = |name: &str, value: String, note: String| {
        let class = if value.chars().count() > 10 {
            "n long"
        } else {
            "n"
        };
        write!(html, "<div><dt>{name}</dt><dd class=\"{class}\">{value}</dd><dd class=\"of\">{note}</dd></div>")
    };
    stat("Input", count(pairs), unit.to_owned())?;
    stat(
        "Mapped",
        percent(mapping.mapped, pairs, 1),
        format!("{} {unit}", count(mapping.mapped)),
    )?;
    if !methylation {
        stat(
            "Tied for best",
            percent(tied, pairs, 1),
            format!("{} {unit}", count(tied)),
        )?;
    }
    if let Some(molecules) = grouped {
        let [duplicates, eligible] = [molecules.duplicates, molecules.eligible_fragments];
        stat(
            "Duplicates",
            percent(duplicates, eligible, 1),
            format!("{} of {} {unit}", count(duplicates), count(eligible)),
        )?;
    }
    if let Some(details) = details {
        for (name, calls, decimals) in [
            ("CpG methylation", &details.context_calls.cg, 1),
            ("CHH methylation", &details.context_calls.chh, 2),
        ] {
            let total = calls.methylated + calls.unmethylated;
            stat(
                name,
                percent(calls.methylated, total, decimals),
                format!("{} calls", count(total)),
            )?;
        }
    }
    if !methylation {
        let total = mapping.insert_sizes.total;
        stat(
            "Median length",
            median_length(&mapping.insert_sizes),
            format!("{} fragments", count(total)),
        )?;
    }
    html.write_str("</dl></header>")?;
    if run.mbias.is_some() {
        html.write_str(r#"<section class="interactive" id="mbias" data-nav="M-bias"><div class="head"><h2>M-bias</h2></div></section>"#)?;
    }
    if let Some(details) = details {
        coverage_section(html, details)?;
    }
    html.write_str(r#"<section class="interactive" id="length" data-nav="Fragment length"><div class="head"><h2>Fragment length</h2></div></section>"#)?;
    let heading = if grouped.is_some() {
        "Mapping and duplicates"
    } else {
        "Mapping"
    };
    write!(
        html,
        r#"<section id="mapping" data-nav="Mapping"><h2>{heading}</h2><div class="pair"><div><h3>Placement</h3><div class="share" aria-hidden="true">"#
    )?;
    let outcomes = [
        ("Mapped without tie", mapping.mapped - tied, "blue"),
        ("Tied for best", tied, "blue-2"),
        ("Unmapped", mapping.unmapped, "gray"),
    ];
    for (_, n, tone) in outcomes {
        if n > 0 {
            write!(html, r#"<i style="flex:{n};background:var(--{tone})"></i>"#)?;
        }
    }
    html.write_str("</div>")?;
    number_rows(html, &["Outcome", column, "Share"], outcomes.into_iter().map(|(name,n,tone)| (
        format!(r#"<i class="swatch" aria-hidden="true" style="background:var(--{tone})"></i>{name}"#),
        [count(n),percent(n,pairs,1)])))?;
    html.write_str("</div>")?;
    if let Some(strands) = mapping.bisulfite_strands {
        html.write_str("<div><h3>Bisulfite strands</h3>")?;
        let total = strands.classified().iter().sum();
        let rows = [
            ("OT", strands.ot, "blue"),
            ("CTOT", strands.ctot, "blue-2"),
            ("CTOB", strands.ctob, "rust-2"),
            ("OB", strands.ob, "rust"),
        ]
        .into_iter()
        .map(|(name, n, tone)| {
            (
                name,
                [meter(n, total, tone), count(n), percent(n, total, 1)],
            )
        });
        number_rows(html, &["Strand", "", column, "Share"], rows)?;
        write!(
            html,
            r#"<p class="note">Share of {} classified {unit}. {} are unclassified.</p></div>"#,
            count(total),
            count(strands.unclassified)
        )?;
    } else if let Some(m) = grouped {
        html.write_str("<div><h3>Duplicates</h3>")?;
        let rows = [
            ("Checked for duplicates", [count(m.eligible_fragments)]),
            ("Duplicates", [count(m.duplicates)]),
        ];
        let skipped = m.key_counts.iter().flat_map(|k| {
            [
                (
                    "Not checked, uncertain fragment end",
                    [count(k.endpoint_unresolved)],
                ),
                ("Not checked, tied for best", [count(k.equal_best)]),
                ("Not checked, unmapped", [count(k.no_placement)]),
            ]
        });
        number_rows(html, &["Outcome", column], rows.into_iter().chain(skipped))?;
        html.write_str("</div>")?;
    }
    html.write_str(r#"</div><div class="pair interactive" id="mapping-plots"></div></section>
<section class="interactive" id="reads" data-nav="Read quality"><h2>Read quality</h2></section>
<section id="files" data-nav="Files and settings"><h2>Files and settings</h2><div class="pair"><div><h3>Files</h3>"#)?;
    let artifact = run.artifact.as_deref();
    let saved = artifact.filter(|_| run.invocation == "run");
    let pat = run.pat.as_ref();
    let files = [
        ("Alignments", run.bam.as_deref()),
        ("Alignment index", run.bam_index.as_deref()),
        ("CpG coverage", run.coverage.as_deref()),
        (
            "CpG coverage, strands merged",
            run.merged_coverage.as_ref().map(|r| r.path.as_str()),
        ),
        (
            "CpG calls by physical fragment length",
            run.fragment_length_methylation
                .as_ref()
                .map(|r| r.path.as_str()),
        ),
        (
            "Reference CpGs including uncovered sites",
            run.cpg_report.as_ref().map(|r| r.path.as_str()),
        ),
        (
            "CpG, CHG and CHH cytosines",
            run.cx_report.as_ref().map(|r| r.path.as_str()),
        ),
        ("CpG patterns of molecules", pat.map(|r| r.path.as_str())),
        ("CpG pattern index", pat.map(|r| r.index_path.as_str())),
        ("Fragments, for <code>citlali export</code>", saved),
        ("All counts of this report", Some("citlali.json")),
    ];
    web::files(html, files)?;

    html.write_str("</div><div><h3>Read ends</h3>")?;
    let ends = &mapping.end_intervals;
    let applied = run
        .methylation_settings
        .filter(|_| methylation && run.invocation == "export");
    let mut matrix = vec![("Trim 5′", ends.trim.0), ("Trim 3′", ends.trim_3p.0)];
    if let Some(settings) = applied {
        matrix.extend([
            ("Original ignore 5′", ends.ignore.0),
            ("Original ignore 3′", ends.ignore_3p.0),
            ("Applied ignore 5′", settings.ignore.0),
            ("Applied ignore 3′", settings.ignore_3p.0),
        ]);
    } else if methylation {
        matrix.extend([
            ("Ignore 5′", ends.ignore.0),
            ("Ignore 3′", ends.ignore_3p.0),
        ]);
    }
    let mates = if mapping.single_end { 1 } else { 2 };
    number_rows(
        html,
        &["Setting", "R1 (bp)", "R2 (bp)"][..=mates],
        matrix
            .into_iter()
            .map(|(label, bases)| (label, bases.into_iter().take(mates))),
    )?;
    html.write_str("</div></div><h3>Settings</h3>")?;
    let mut rows = Vec::new();
    let mut add = |label: &'static str, value: String| rows.push((label, value));
    if run.invocation == "export" {
        add("Command", "<code>citlali export</code>".to_owned());
        if let Some(artifact) = artifact {
            add(
                "Fragments",
                format!("<code>{}</code>", escape_html(artifact)),
            );
        }
        add(
            "Mapped with",
            format!("CITLALI {}", escape_html(&mapping.citlali_version)),
        );
    } else {
        add(
            "Command",
            format!("<code>citlali run {}</code>", summary.mode),
        );
    }
    add(
        "Reference",
        format!("<code>{}</code>", escape_html(&mapping.reference_identity)),
    );
    if let Some(gap) = mapping.max_mate_gap {
        add("Maximum unsequenced mate gap", format!("{gap} bp"));
    }
    add("Adapter kit", adapter.to_owned());
    if let Some(qc) = details.and_then(|details| details.non_conversion.as_ref()) {
        add(
            "Non-conversion filter",
            qc.applied_filter
                .as_ref()
                .map_or_else(|| "Off".to_owned(), |filter| rule_label(filter.rule)),
        );
    }
    add(
        "Version",
        format!("CITLALI {}", escape_html(run.citlali_version)),
    );
    add(
        "3′ lengths count from",
        super::three_prime_start(ends.end_3p).to_owned(),
    );
    if let Some(settings) = applied {
        add(
            "Applied 3′ ignore counts from",
            super::three_prime_start(settings.end_3p).to_owned(),
        );
    }
    let grouping_name = |policy| match policy {
        MoleculeGroupingPolicy::Coordinate => "By fragment coordinates",
        MoleculeGroupingPolicy::None => "Off (fragments counted separately)",
    };
    add(
        "Duplicate grouping",
        grouping_name(run.molecule_grouping).to_owned(),
    );
    if mapping.molecule_grouping != run.molecule_grouping {
        add(
            "Original duplicate grouping",
            grouping_name(mapping.molecule_grouping).to_owned(),
        );
    }
    table(html, rows)?;
    if methylation
        && let Some(molecules) = grouped
        && let Some(keys) = &molecules.key_counts
        && let Some(note) = unchecked_pairs(keys, column)
    {
        write!(html, "<p class=\"note\">{note}</p>")?;
    }
    html.write_str("</section>")
}

fn rule_label(rule: NonConversionFilter) -> String {
    let context = match rule.context {
        NonConversionContext::Ch => "CH",
        NonConversionContext::Cpy => "CpY",
    };
    format!(
        "{context}, ≥{}, ≥{} retained",
        rule.min_rate,
        count(rule.min_retained.get())
    )
}

fn coverage_section(html: &mut fmt::Formatter<'_>, details: &MethylationDetails) -> fmt::Result {
    let qc = details.non_conversion.as_ref();
    let applied = qc.and_then(|qc| qc.applied_filter.as_ref());
    html.write_str(
        r#"<section id="coverage" data-nav="Methylation"><h2>Methylation and CpG coverage</h2>"#,
    )?;
    if applied.is_none() {
        html.write_str(r#"<div class="pair"><div>"#)?;
    }
    html.write_str("<h3>Methylation by context</h3>")?;
    let contexts = &details.context_calls;
    let mut head = vec!["Context", "Level", "", "Methylated", "Unmethylated"];
    if applied.is_some() {
        head.extend(["Removed M", "Removed U"]);
    }
    let rows = [
        ("CpG", &contexts.cg),
        ("CHG", &contexts.chg),
        ("CHH", &contexts.chh),
    ]
    .into_iter()
    .enumerate()
    .map(|(i, (name, calls))| {
        let total = calls.methylated + calls.unmethylated;
        let mut row = vec![
            percent(calls.methylated, total, 2),
            meter(calls.methylated, total, "blue"),
            count(calls.methylated),
            count(calls.unmethylated),
        ];
        if let Some(filter) = applied {
            let removed = &filter.removed_calls;
            let calls = [removed.cg, removed.chg, removed.chh][i];
            row.extend([count(calls.methylated), count(calls.unmethylated)]);
        }
        (name, row)
    });
    number_rows(html, &head, rows)?;
    if contexts.cg.methylated + contexts.cg.unmethylated == 0 {
        html.write_str("<p>No CpG has a methylated or unmethylated call.</p>")?;
    }
    if applied.is_some() {
        html.write_str(r#"<div class="pair"><div>"#)?;
    }
    html.write_str("<h3>Reference CpGs covered</h3>")?;
    let coverage = &details.cpg_coverage;
    let rows =
        [("Forward", coverage.forward), ("Reverse", coverage.reverse)].map(|(strand, covered)| {
            (
                strand,
                [
                    count(covered.covered_cpgs),
                    percent(covered.covered_cpgs, coverage.reference_cpgs, 2),
                ],
            )
        });
    number_rows(html, &["Strand", "Covered CpGs", "Share"], rows)?;
    if let Some(qc) = qc {
        let n = qc.evaluated_representatives;
        if let Some(filter) = applied {
            let excluded = filter.excluded_representatives;
            let kept = n - excluded;
            html.write_str(r#"<h3>Applied filter</h3><div class="share" aria-hidden="true">"#)?;
            for (value, tone) in [(kept, "blue"), (excluded, "rust")] {
                if value > 0 {
                    write!(
                        html,
                        r#"<i style="flex:{value};background:var(--{tone})"></i>"#
                    )?;
                }
            }
            html.write_str("</div>")?;
            number_rows(
                html,
                &["Applied rule", "Kept", "Excluded", "Share"],
                [(
                    rule_label(filter.rule),
                    [count(kept), count(excluded), percent(excluded, n, 2)],
                )],
            )?;
        }
        let fixed = &qc.pre_filter;
        write!(
            html,
            "</div><div><h3>Molecule non-conversion (≥{}, ≥{} retained)</h3>",
            fixed.min_rate,
            count(fixed.min_retained)
        )?;
        let rows = [("CH", &fixed.ch), ("CpY", &fixed.cpy)].map(|(label, indicator)| {
            (
                label,
                [
                    count(indicator.meeting_rule),
                    percent(indicator.meeting_rule, n, 2),
                    count(indicator.insufficient_callable_sites),
                    count(n),
                ],
            )
        });
        number_rows(
            html,
            &["Context", "Flagged", "Share", "&lt;5 sites", "Evaluated"],
            rows,
        )?;
    }
    html.write_str(r#"</div></div><div class="pair interactive"><figure id="depth"><div class="head"><h3>CpG depth</h3></div><div id="depth-tabs" class="controls"></div></figure>"#)?;
    if qc.is_some() {
        // Preserve the exact label even when the rational exceeds JavaScript integer precision.
        let rate = applied
            .map(|f| f.rule.min_rate.to_string())
            .unwrap_or_default();
        write!(
            html,
            r#"<figure id="retention" data-rate="{rate}"><div class="head"><h3>Non-CpG retention per molecule</h3></div><div id="retention-tabs" class="controls"></div></figure>"#
        )?;
    }
    html.write_str("</div></section>")
}
