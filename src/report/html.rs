//! Static summary, file links and provenance remain readable without scripts.
use super::web::count;
use super::{escape_html, web, WorkflowSummary};
use crate::fragment_record::{MoleculeGroupingPolicy, MoleculeKeyCounts};
use std::fmt::Write as _;

/// `write!` into a `String`, which cannot fail.
macro_rules! put {
    ($out:expr, $($arg:tt)*) => { write!($out, $($arg)*).expect("string formatting") };
}

fn percent(part: u64, whole: u64, decimals: usize) -> String {
    if whole == 0 {
        return "–".to_owned();
    }
    format!("{:.decimals$}%", 100.0 * part as f64 / whole as f64)
}

/// Rows of a label and a value, both HTML.
fn table(html: &mut String, rows: &[(String, String)]) {
    html.push_str("<div class=\"scroll\"><table><tbody>");
    for (label, value) in rows {
        put!(
            html,
            "<tr><th scope=\"row\">{label}</th><td>{value}</td></tr>"
        );
    }
    html.push_str("</tbody></table></div>");
}

/// Columns of numbers. The first column holds the row labels.
fn number_table(html: &mut String, head: &[&str], rows: &[Vec<String>]) {
    html.push_str("<div class=\"scroll\"><table class=\"num\"><thead><tr>");
    for name in head {
        put!(html, "<th scope=\"col\">{name}</th>");
    }
    html.push_str("</tr></thead><tbody>");
    for row in rows {
        put!(html, "<tr><th scope=\"row\">{}</th>", row[0]);
        for value in &row[1..] {
            put!(html, "<td>{value}</td>");
        }
        html.push_str("</tr>");
    }
    html.push_str("</tbody></table></div>");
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
        .map_or_else(|| "DNA".to_owned(), |d| format!("Methylation · {d}"));
    let layout = if mapping.single_end { "SE" } else { "PE" };
    let adapter = match mapping.adapter_selection {
        Some(s) => web::kit(s.kit, s.mode),
        None => "Unspecified",
    };
    let mut html = format!(
        r#"<header id="overview" data-nav="Overview"><div class="kicker">Sample report</div><h1>{}</h1><div class="meta"><span>{protocol} · {layout} · {} · CITLALI {}</span>"#,
        escape_html(title),
        run.invocation,
        escape_html(run.citlali_version)
    );
    if let Some(library) = &labels.library_label {
        put!(html, "<span>Library · {}</span>", escape_html(library));
    }
    put!(
        html,
        r#"<span class="badge">Adapter · {adapter}</span></div><dl class="stats">"#
    );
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
    for (name, value, note) in stats {
        let class = if value.len() > 9 { "n long" } else { "n" };
        put!(
            html,
            "<div><dt>{name}</dt><dd class=\"{class}\">{value}</dd><dd class=\"of\">{note}</dd></div>"
        );
    }
    html.push_str("</dl></header><noscript>");
    let tied = mapping.counts.equal_best_distinct_identity;
    let outcomes = [
        ("Mapped without tie", mapping.mapped - tied),
        ("Tied for best", tied),
        ("Unmapped", mapping.unmapped),
    ];
    number_table(
        &mut html,
        &["Placement", column, "Share"],
        &outcomes.map(|(name, n)| vec![name.to_owned(), count(n), percent(n, pairs, 1)]),
    );
    html.push_str("</noscript>");
    if run.mbias.is_some() {
        html.push_str(r#"<section id="mbias" data-nav="M-bias"><h2>M-bias</h2></section>"#);
    }
    let fragment = r#"<section id="length" data-nav="Fragment length"><h2>Fragment Length (Insert Size)</h2></section>"#;
    if !methylation {
        html.push_str(fragment);
    }
    let heading = if grouped.is_some() {
        "Mapping &amp; Duplicates"
    } else {
        "Mapping"
    };
    put!(
        html,
        r#"<section id="mapping" data-nav="Mapping"><h2>{heading}</h2><div class="grid" id="mapping-plots"></div></section>"#
    );
    if let Some(strands) = mapping.bisulfite_strands {
        html.push_str(r#"<section id="strands" data-nav="Strand balance"><h2>Bisulfite Strand Balance</h2><noscript>"#);
        let mut row = strands.classified().map(count).to_vec();
        row.push(count(strands.unclassified));
        number_table(
            &mut html,
            &["OT", "CTOT", "CTOB", "OB", "Unclassified"],
            &[row],
        );
        html.push_str("</noscript></section>");
    }
    if let Some(details) = details {
        html.push_str(r#"<section id="coverage" data-nav="Methylation"><h2>Methylation &amp; CpG Coverage</h2><div class="grid"><div class="card contexts"><h3>Context methylation</h3>"#);
        let contexts = &details.context_calls;
        let rows = [
            ("CpG", &contexts.cg),
            ("CHG", &contexts.chg),
            ("CHH", &contexts.chh),
        ]
        .map(|(name, calls)| {
            let total = calls.methylated + calls.unmethylated;
            vec![
                name.to_owned(),
                format!(
                    r#"<strong>{}</strong><div class="track"><i style="width:{}"></i></div>"#,
                    percent(calls.methylated, total, 2),
                    percent(calls.methylated, total.max(1), 2)
                ),
                count(calls.methylated),
                count(calls.unmethylated),
            ]
        });
        let head = ["", "Level", "Methylated", "Unmethylated"];
        number_table(&mut html, &head, &rows);
        if contexts.cg.methylated + contexts.cg.unmethylated == 0 {
            html.push_str("<p>No CpG has a methylated or unmethylated call.</p>");
        }
        html.push_str("<h3>Strand coverage</h3>");
        let coverage = &details.cpg_coverage;
        let rows = [("Forward", coverage.forward), ("Reverse", coverage.reverse)].map(
            |(strand, covered)| {
                vec![
                    strand.to_owned(),
                    count(covered.covered_cpgs),
                    percent(covered.covered_cpgs, coverage.reference_cpgs, 1),
                ]
            },
        );
        number_table(&mut html, &["Strand", "Covered CpGs", "Share"], &rows);
        html.push_str(r#"</div><div class="card" id="depth"><div class="head"><h3>CpG depth &amp; cumulative coverage</h3></div><div id="depth-tabs" class="controls"></div><div data-plots></div>"#);
        html.push_str("</div></div></section>");
    }
    if methylation {
        html.push_str(fragment);
    }
    html.push_str(r#"<section id="reads" data-nav="Read QC"><h2>Read QC</h2></section><section id="files" data-nav="Files"><h2>Files</h2><div class="card">"#);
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

    html.push_str(r#"</div></section><section id="details" data-nav="Details"><h2>Details</h2><details class="card"><summary>Settings</summary>"#);
    let mut rows = Vec::new();
    let mut add = |label: &str, value: String| rows.push((label.to_owned(), value));
    if run.invocation == "export" {
        add("Command", "citlali export".to_owned());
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
        add("Command", format!("citlali run {}", summary.mode));
    }
    add(
        "Reference",
        format!("<code>{}</code>", escape_html(&mapping.reference_identity)),
    );
    if let Some(gap) = mapping.max_mate_gap {
        add("Maximum unsequenced mate gap", format!("{gap} bp"));
    }
    add("Adapter kit", adapter.to_owned());
    add(
        "Version",
        format!("CITLALI {}", escape_html(run.citlali_version)),
    );
    let ends = &mapping.end_intervals;
    let applied = run
        .methylation_settings
        .filter(|_| run.invocation == "export");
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
    if let Some((molecules, _)) = grouped
        && let Some(keys) = &molecules.key_counts
        && let Some(note) = unchecked_pairs(keys, column)
    {
        put!(html, "<p class=\"note\">{note}</p>");
    }
    html.push_str("<h3>Read ends</h3>");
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
    html.push_str("</details></section>");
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
