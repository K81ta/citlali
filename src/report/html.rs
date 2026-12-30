//! Static summary, file links and provenance remain readable without scripts.
use super::web::{count, number_table, percent, table};
use super::{escape_html, web, WorkflowSummary};
use crate::fragment_record::{MoleculeGroupingPolicy, MoleculeKeyCounts};
use crate::methylation::aggregation::MethylationDetails;
use crate::workflow::{NonConversionContext, NonConversionFilter};
use std::fmt::Write as _;

/// `write!` into a `String`, which cannot fail.
macro_rules! put {
    ($out:expr, $($arg:tt)*) => { write!($out, $($arg)*).expect("string formatting") };
}

fn meter(n: u64, total: u64, tone: &str) -> String {
    format!(
        r#"<span class="meter" aria-hidden="true"><i style="width:{};background:var(--{tone})"></i></span>"#,
        percent(n, total.max(1), 4)
    )
}

// Average both central observations, including pair spans in the plotted distribution.
fn median_length(hist: &std::collections::BTreeMap<u64, u64>, total: u64) -> String {
    if total == 0 {
        return "–".into();
    }
    let at = |index| {
        let mut seen = 0;
        hist.iter()
            .find_map(|(&bp, &n)| {
                seen += n;
                (seen > index).then_some(bp)
            })
            .expect("rank within the histogram")
    };
    let a = at((total - 1) / 2);
    let b = at(total / 2);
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

pub(super) fn render(summary: &WorkflowSummary) -> String {
    let mapping = &summary.mapping_summary;
    let run = &summary.execution_summary;
    let methylation = summary.mode == "meth";
    let details = run.methylation_details.as_ref();
    let grouped = run
        .molecule_summary
        .as_ref()
        .and_then(|molecules| Some((molecules, molecules.class_size_histogram.as_ref()?)));
    let labels = &mapping.sample_library;
    let title = labels.sample_label.as_deref().unwrap_or("Mapping report");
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
    let mut html = format!(
        r#"<header id="overview" data-nav="Overview"><h1>{}</h1><p class="meta">{protocol} · {layout}"#,
        escape_html(title),
    );
    if let Some(library) = &labels.library_label {
        put!(html, " · {}", escape_html(library));
    }
    put!(
        html,
        r#" · {adapters} · CITLALI {}</p><dl class="stats">"#,
        escape_html(run.citlali_version)
    );
    let tied = mapping.counts.equal_best_distinct_identity;
    let (unit, column) = if mapping.single_end {
        ("reads", "Reads")
    } else {
        ("pairs", "Pairs")
    };
    let pairs = mapping.fragments;
    let mut stats = vec![
        ("Input", count(pairs), unit.to_owned()),
        (
            "Mapped",
            percent(mapping.mapped, pairs, 1),
            format!("{} {unit}", count(mapping.mapped)),
        ),
    ];
    if !methylation {
        stats.push((
            "Tied for best",
            percent(tied, pairs, 1),
            format!("{} {unit}", count(tied)),
        ));
    }
    if let Some((molecules, _)) = grouped {
        let [duplicates, eligible] = [molecules.duplicates, molecules.eligible_fragments];
        stats.push((
            "Duplicates",
            percent(duplicates, eligible, 1),
            format!("{} of {} {unit}", count(duplicates), count(eligible)),
        ));
    }
    if let Some(details) = details {
        for (name, calls, decimals) in [
            ("CpG methylation", &details.context_calls.cg, 1),
            ("CHH methylation", &details.context_calls.chh, 2),
        ] {
            let total = calls.methylated + calls.unmethylated;
            stats.push((
                name,
                percent(calls.methylated, total, decimals),
                format!("{} calls", count(total)),
            ));
        }
    }
    if !methylation {
        let total = mapping.insert_sizes.values().sum();
        stats.push((
            "Median length",
            median_length(&mapping.insert_sizes, total),
            format!("{} fragments", count(total)),
        ));
    }
    for (name, value, note) in stats {
        let class = if value.chars().count() > 10 {
            "n long"
        } else {
            "n"
        };
        put!(
            html,
            "<div><dt>{name}</dt><dd class=\"{class}\">{value}</dd><dd class=\"of\">{note}</dd></div>"
        );
    }
    html.push_str("</dl></header>");
    if run.mbias.is_some() {
        html.push_str(r#"<section class="interactive" id="mbias" data-nav="M-bias"><div class="head"><h2>M-bias</h2></div></section>"#);
    }
    if let Some(details) = details {
        coverage_section(&mut html, details);
    }
    html.push_str(r#"<section class="interactive" id="length" data-nav="Fragment length"><div class="head"><h2>Fragment length</h2></div></section>"#);
    let heading = if grouped.is_some() {
        "Mapping and duplicates"
    } else {
        "Mapping"
    };
    put!(
        html,
        r#"<section id="mapping" data-nav="Mapping"><h2>{heading}</h2><div class="pair"><div><h3>Placement</h3><div class="share" aria-hidden="true">"#
    );
    let outcomes = [
        ("Mapped without tie", mapping.mapped - tied, "blue"),
        ("Tied for best", tied, "blue-2"),
        ("Unmapped", mapping.unmapped, "gray"),
    ];
    for (_, n, tone) in outcomes {
        if n > 0 {
            put!(html, r#"<i style="flex:{n};background:var(--{tone})"></i>"#);
        }
    }
    html.push_str("</div>");
    number_table(&mut html, &["Outcome", column, "Share"], &outcomes.map(|(name,n,tone)| vec![
        format!(r#"<i class="swatch" aria-hidden="true" style="background:var(--{tone})"></i>{name}"#),
        count(n),percent(n,pairs,1)]));
    html.push_str("</div>");
    if let Some(strands) = mapping.bisulfite_strands {
        html.push_str("<div><h3>Bisulfite strands</h3>");
        let total = strands.classified().iter().sum();
        let rows = [
            ("OT", strands.ot, "blue"),
            ("CTOT", strands.ctot, "blue-2"),
            ("CTOB", strands.ctob, "rust-2"),
            ("OB", strands.ob, "rust"),
        ]
        .map(|(name, n, tone)| {
            vec![
                name.to_owned(),
                meter(n, total, tone),
                count(n),
                percent(n, total, 1),
            ]
        });
        number_table(&mut html, &["Strand", "", column, "Share"], &rows);
        put!(
            html,
            r#"<p class="note">Share of {} classified {unit}. {} are unclassified.</p></div>"#,
            count(total),
            count(strands.unclassified)
        );
    } else if let Some((m, _)) = grouped {
        html.push_str("<div><h3>Duplicates</h3>");
        let mut rows = vec![
            vec![
                "Checked for duplicates".to_owned(),
                count(m.eligible_fragments),
            ],
            vec!["Duplicates".to_owned(), count(m.duplicates)],
        ];
        if let Some(k) = &m.key_counts {
            for (reason, n) in [
                ("uncertain fragment end", k.endpoint_unresolved),
                ("tied for best", k.equal_best),
                ("unmapped", k.no_placement),
            ] {
                rows.push(vec![format!("Not checked, {reason}"), count(n)]);
            }
        }
        number_table(&mut html, &["Outcome", column], &rows);
        html.push_str("</div>");
    }
    html.push_str(r#"</div><div class="pair interactive" id="mapping-plots"></div></section>
<section class="interactive" id="reads" data-nav="Read quality"><h2>Read quality</h2></section>
<section id="files" data-nav="Files and settings"><h2>Files and settings</h2><div class="pair"><div><h3>Files</h3>"#);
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
    ];
    let mut rows = Vec::new();
    for (label, path) in files {
        let Some(path) = path else { continue };
        let file = escape_html(path);
        rows.push((
            label.to_owned(),
            format!("<a href=\"{file}\"><code>{file}</code></a>"),
        ));
    }
    rows.push((
        "All counts of this report".to_owned(),
        "<a href=\"citlali.json\"><code>citlali.json</code></a>".to_owned(),
    ));
    table(&mut html, &rows);

    html.push_str("</div><div><h3>Read ends</h3>");
    let ends = &mapping.end_intervals;
    let applied = run
        .methylation_settings
        .filter(|_| methylation && run.invocation == "export");
    let mut matrix = Vec::new();
    let mut end_row = |label: &str, bases: [u32; 2]| {
        let mut row = vec![label.to_owned(), bases[0].to_string()];
        if !mapping.single_end {
            row.push(bases[1].to_string());
        }
        matrix.push(row);
    };
    end_row("Trim 5′", ends.trim.0);
    end_row("Trim 3′", ends.trim_3p.0);
    if let Some(settings) = applied {
        end_row("Original ignore 5′", ends.ignore.0);
        end_row("Original ignore 3′", ends.ignore_3p.0);
        end_row("Applied ignore 5′", settings.ignore.0);
        end_row("Applied ignore 3′", settings.ignore_3p.0);
    } else if methylation {
        end_row("Ignore 5′", ends.ignore.0);
        end_row("Ignore 3′", ends.ignore_3p.0);
    }
    let columns = if mapping.single_end { 2 } else { 3 };
    number_table(
        &mut html,
        &["Setting", "R1 (bp)", "R2 (bp)"][..columns],
        &matrix,
    );
    html.push_str("</div></div><h3>Settings</h3>");
    let mut rows = Vec::new();
    let mut add = |label: &str, value: String| rows.push((label.to_owned(), value));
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
    table(&mut html, &rows);
    if methylation
        && let Some((molecules, _)) = grouped
        && let Some(keys) = &molecules.key_counts
        && let Some(note) = unchecked_pairs(keys, column)
    {
        put!(html, "<p class=\"note\">{note}</p>");
    }
    html.push_str("</section>");
    let js = if methylation {
        concat!(
            include_str!("web/strands.js"),
            include_str!("web/methylation.js"),
            include_str!("web/report.js")
        )
    } else {
        include_str!("web/report.js")
    };
    web::render(title, &html, summary, js)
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

fn coverage_section(html: &mut String, details: &MethylationDetails) {
    let qc = details.non_conversion.as_ref();
    let applied = qc.and_then(|qc| qc.applied_filter.as_ref());
    html.push_str(
        r#"<section id="coverage" data-nav="Methylation"><h2>Methylation and CpG coverage</h2>"#,
    );
    if applied.is_none() {
        html.push_str(r#"<div class="pair"><div>"#);
    }
    html.push_str("<h3>Methylation by context</h3>");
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
            name.to_owned(),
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
        row
    })
    .collect::<Vec<_>>();
    number_table(html, &head, &rows);
    if contexts.cg.methylated + contexts.cg.unmethylated == 0 {
        html.push_str("<p>No CpG has a methylated or unmethylated call.</p>");
    }
    if applied.is_some() {
        html.push_str(r#"<div class="pair"><div>"#);
    }
    html.push_str("<h3>Reference CpGs covered</h3>");
    let coverage = &details.cpg_coverage;
    let rows =
        [("Forward", coverage.forward), ("Reverse", coverage.reverse)].map(|(strand, covered)| {
            vec![
                strand.to_owned(),
                count(covered.covered_cpgs),
                percent(covered.covered_cpgs, coverage.reference_cpgs, 2),
            ]
        });
    number_table(html, &["Strand", "Covered CpGs", "Share"], &rows);
    if let Some(qc) = qc {
        let n = qc.evaluated_representatives;
        if let Some(filter) = applied {
            let excluded = filter.excluded_representatives;
            let kept = n - excluded;
            html.push_str(r#"<h3>Applied filter</h3><div class="share" aria-hidden="true">"#);
            for (value, tone) in [(kept, "blue"), (excluded, "rust")] {
                if value > 0 {
                    put!(
                        html,
                        r#"<i style="flex:{value};background:var(--{tone})"></i>"#
                    );
                }
            }
            html.push_str("</div>");
            number_table(
                html,
                &["Applied rule", "Kept", "Excluded", "Share"],
                &[vec![
                    rule_label(filter.rule),
                    count(kept),
                    count(excluded),
                    percent(excluded, n, 2),
                ]],
            );
            html.push_str(r#"<p class="note">BAM and M-bias remain pre-filter.</p>"#);
        }
        html.push_str("</div><div><h3>Molecule non-conversion</h3>");
        let fixed = &qc.pre_filter;
        let rows = [("CH", &fixed.ch), ("CpY", &fixed.cpy)].map(|(label, indicator)| {
            vec![
                label.to_owned(),
                count(indicator.meeting_rule),
                percent(indicator.meeting_rule, n, 2),
                count(indicator.insufficient_callable_sites),
            ]
        });
        number_table(html, &["Context", "Flagged", "Share", "&lt;5 sites"], &rows);
        let status = if applied.is_some() { "on" } else { "off" };
        put!(
            html,
            r#"<p class="note">Evaluated: {} representatives · Fixed rule: ≥{} retained, ≥{} · Filtering: {status}</p>"#,
            count(n),
            fixed.min_retained,
            fixed.min_rate
        );
        html.push_str(r#"<p class="note">Both rows use all representatives before filtering. CpY includes CC and CT. Retention can reflect genuine methylation.</p>"#);
    }
    html.push_str(r#"</div></div><div class="pair interactive"><figure id="depth"><div class="head"><h3>CpG depth</h3></div><div id="depth-tabs" class="controls"></div></figure>"#);
    if qc.is_some() {
        html.push_str(r#"<figure id="retention"><div class="head"><h3>Non-CpG retention per molecule</h3></div><div id="retention-tabs" class="controls"></div></figure>"#);
    }
    html.push_str("</div></section>");
}
