//! The HTML report: a summary, the figures a user checks, and the output files.
//! Everything else is in the JSON report.
use super::{escape_html, WorkflowSummary};
use crate::fragment_record::MoleculeKeyCounts;
use crate::methylation::aggregation::{MbiasData, RawCycleEvidence};
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::Path;

const BLUE: &str = "var(--blue)";
const ORANGE: &str = "var(--orange)";
const AQUA: &str = "var(--aqua)";
const MUTE: &str = "var(--mute)";

/// `write!` into a `String`, which cannot fail.
macro_rules! put {
    ($out:expr, $($arg:tt)*) => { write!($out, $($arg)*).expect("string formatting") };
}

fn count(value: u64) -> String {
    let digits = value.to_string();
    let mut out = String::new();
    for (index, digit) in digits.chars().enumerate() {
        if index > 0 && (digits.len() - index).is_multiple_of(3) {
            out.push(',');
        }
        out.push(digit);
    }
    out
}

/// A count for a chart, where long numbers do not fit: 2,500,000 is "2.5M".
fn short_count(value: u64) -> String {
    let (unit, name) = match value {
        0..1_000_000 => return count(value),
        1_000_000..1_000_000_000 => (1e6, 'M'),
        _ => (1e9, 'B'),
    };
    let scaled = value as f64 / unit;
    format!("{}{name}", (scaled * 10.0).round() / 10.0)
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

fn legend(html: &mut String, items: &[(&str, &str)]) {
    html.push_str("<div class=\"legend\">");
    for (name, color) in items {
        put!(
            html,
            "<span><i class=\"key\" style=\"background:{color}\"></i>{name}</span>"
        );
    }
    html.push_str("</div>");
}

const WIDTH: f64 = 460.0;
const TOP: f64 = 16.0;
const LEFT: f64 = 46.0;
/// Room below the plot for the tick labels and the axis title.
const BELOW: f64 = 34.0;

fn start_plot(html: &mut String, title: &str, x_title: &str, plot: f64, ticks: &[(f64, String)]) {
    let height = TOP + plot + BELOW;
    put!(
        html,
        "<svg viewBox=\"0 0 {WIDTH} {height}\" role=\"img\" aria-label=\"{title}\">"
    );
    for (index, (fraction, label)) in ticks.iter().enumerate() {
        let y = TOP + plot * (1.0 - fraction);
        let class = if index == 0 { "axis" } else { "grid" };
        put!(
            html,
            "<line class=\"{class}\" x1=\"{LEFT}\" x2=\"{WIDTH}\" y1=\"{y:.1}\" y2=\"{y:.1}\"/>\
             <text x=\"{}\" y=\"{:.1}\" text-anchor=\"end\">{label}</text>",
            LEFT - 7.0,
            y + 4.0
        );
    }
    put!(
        html,
        "<text x=\"{}\" y=\"{}\" text-anchor=\"middle\">{x_title}</text>",
        (LEFT + WIDTH) / 2.0,
        height - 2.0
    );
}

fn x_label(html: &mut String, x: f64, plot: f64, label: &str) {
    let y = TOP + plot + 15.0;
    put!(
        html,
        "<text x=\"{x:.1}\" y=\"{y}\" text-anchor=\"middle\">{label}</text>"
    );
}

/// The smallest of 1, 2, 5, 10, 20, ... that is not below `value`.
fn round_up(value: u64) -> u64 {
    let mut step = 1_u64;
    loop {
        for factor in [1, 2, 5] {
            let candidate = step.saturating_mul(factor);
            if candidate >= value {
                return candidate;
            }
        }
        step = step.saturating_mul(10);
    }
}

/// Columns for the counts at 1, 2, 3, ... The last column pools a long tail.
fn histogram(
    html: &mut String,
    counts: &BTreeMap<u64, u64>,
    title: &str,
    x_title: &str,
    unit: &str,
) {
    let largest = counts.keys().next_back().copied().unwrap_or(1).max(1);
    // Three times the median shows the whole peak of an ordinary library.
    let last = largest.min((3 * median(counts).unwrap_or(0)).clamp(30, 100));
    let mut columns = vec![0_u64; last as usize];
    for (&key, &value) in counts.range(1..) {
        columns[key.min(last) as usize - 1] += value;
    }
    let plot = 140.0;
    let top = round_up(columns.iter().copied().max().unwrap_or(0).max(2));
    let ticks = [0, top / 2, top].map(|tick| (tick as f64 / top as f64, short_count(tick)));
    start_plot(html, title, x_title, plot, &ticks);
    let step = (WIDTH - LEFT) / last as f64;
    let width = (step - 2.0).min(24.0);
    let every = round_up(last.div_ceil(12));
    for (key, value) in (1..=last).zip(columns) {
        let middle = LEFT + step * (key as f64 - 0.5);
        let pooled = key == last && largest > last;
        let label = format!("{key}{}", if pooled { "+" } else { "" });
        if value > 0 {
            let height = (plot * value as f64 / top as f64).max(1.5);
            let radius = height.min(width / 2.0).min(4.0);
            let y = TOP + plot - height;
            put!(
                html,
                "<path class=\"col\" fill=\"{BLUE}\" d=\"M{:.1} {}V{:.1}q0 {:.1} {radius:.1} {:.1}h{:.1}q{radius:.1} 0 {radius:.1} {radius:.1}V{}z\"><title>{label}: {} {unit}</title></path>",
                middle - width / 2.0,
                TOP + plot,
                y + radius,
                -radius,
                -radius,
                width - 2.0 * radius,
                TOP + plot,
                count(value)
            );
            if last <= 8 {
                put!(
                    html,
                    "<text x=\"{middle:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text>",
                    y - 4.0,
                    short_count(value)
                );
            }
        }
        let labelled = match every {
            1 | 2 => (key - 1).is_multiple_of(every),
            _ => key == 1 || key.is_multiple_of(every),
        };
        if labelled || pooled {
            x_label(html, middle, plot, &label);
        }
    }
    html.push_str("</svg>");
}

/// Methylated calls and all calls of one mate in one context, both strands together.
fn calls(evidence: &RawCycleEvidence, mate: usize, context: usize) -> (u64, u64) {
    let counts = &[&evidence.r1, &evidence.r2][mate][context];
    let methylated = counts.c2t_m + counts.g2a_m;
    (methylated, methylated + counts.c2t_u + counts.g2a_u)
}

type Cycles = BTreeMap<u64, RawCycleEvidence>;

struct Line<'a> {
    name: &'a str,
    style: &'a str,
    cycles: &'a Cycles,
    context: usize,
}

/// Methylation of one mate by cycle. The vertical axis ends at `top` percent.
fn cycle_plot(html: &mut String, mate: usize, title: &str, plot: f64, top: f64, lines: &[Line]) {
    let last: u64 = lines
        .iter()
        .filter_map(|line| line.cycles.keys().next_back().copied())
        .max()
        .unwrap_or(1);
    let steps = if top == 100.0 { 4 } else { 2 };
    let ticks: Vec<_> = (0..=steps)
        .map(|index| {
            let fraction = f64::from(index) / f64::from(steps);
            (fraction, format!("{}%", top * fraction))
        })
        .collect();
    start_plot(html, title, "Sequencing cycle", plot, &ticks);
    let step = (WIDTH - LEFT) / last.saturating_sub(1).max(1) as f64;
    let x = |cycle: u64| LEFT + step * (cycle - 1) as f64;
    let every = round_up(last.div_ceil(8));
    x_label(html, x(1), plot, "1");
    for cycle in (1..=last / every)
        .map(|index| index * every)
        .filter(|&cycle| cycle > 1)
    {
        x_label(html, x(cycle), plot, &cycle.to_string());
    }
    for line in lines {
        let mut path = String::new();
        let mut previous = None;
        for (&cycle, evidence) in line.cycles {
            let (methylated, total) = calls(evidence, mate, line.context);
            if total == 0 {
                continue;
            }
            let share = (100.0 * methylated as f64 / total as f64 / top).min(1.0);
            let command = if previous == Some(cycle - 1) {
                'L'
            } else {
                'M'
            };
            put!(
                path,
                "{command}{:.1} {:.1}",
                x(cycle),
                TOP + plot * (1.0 - share)
            );
            previous = Some(cycle);
        }
        put!(html, "<path class=\"ln\" {} d=\"{path}\"/>", line.style);
    }
    for cycle in 1..=last {
        let mut label = format!("Cycle {cycle}");
        for line in lines {
            if let Some(evidence) = line.cycles.get(&cycle) {
                let (methylated, total) = calls(evidence, mate, line.context);
                put!(
                    label,
                    "\n{}: {} ({} of {})",
                    line.name,
                    percent(methylated, total, 1),
                    count(methylated),
                    count(total)
                );
            }
        }
        put!(
            html,
            "<rect class=\"hit\" x=\"{:.1}\" y=\"{TOP}\" width=\"{step:.1}\" height=\"{plot}\"><title>{label}</title></rect>",
            x(cycle) - step / 2.0
        );
    }
    html.push_str("</svg>");
}

fn mbias(html: &mut String, data: &MbiasData, excluded: bool) {
    let before = &data.pre_exclusion;
    html.push_str("<h2 id=\"mbias\">M-bias</h2><p class=\"soft\">Methylation at each sequencing cycle, before <code>--ignore</code>. The lines should be flat. A rise or fall at the start or end of a read usually comes from library preparation. Leave out the first bases with <code>--ignore</code> and the last bases with <code>--ignore-3p</code>. For example, <code>--ignore 0,10</code> leaves out the first 10 bases of R2.");
    if excluded {
        html.push_str(" The dashed line shows the calls that were kept.");
    }
    html.push_str("</p>");
    // Rare calls would stretch the axis, so cycles with few calls do not set it.
    let rates = || {
        [0, 1].into_iter().flat_map(|mate| {
            [1, 2].into_iter().flat_map(move |context| {
                let deepest = before.values().map(|e| calls(e, mate, context).1).max();
                before
                    .values()
                    .map(move |evidence| calls(evidence, mate, context))
                    .filter(move |&(_, total)| total > 0 && Some(total * 4) >= deepest)
                    .map(|(methylated, total)| 100.0 * methylated as f64 / total as f64)
            })
        })
    };
    let highest = rates().fold(0.0, f64::max);
    let top = [1.0, 2.0, 5.0, 10.0, 20.0, 50.0]
        .into_iter()
        .find(|&top| highest <= top)
        .unwrap_or(100.0);
    let line = |name, style, cycles, context| Line {
        name,
        style,
        cycles,
        context,
    };
    html.push_str("<div class=\"two\">");
    for (mate, name) in ["R1", "R2"].into_iter().enumerate() {
        put!(html, "<section class=\"card\"><h3>{name}</h3>");
        let mut cpg = vec![line("CpG", "stroke=\"var(--blue)\"", before, 0)];
        let mut key = vec![("CpG", BLUE)];
        if excluded {
            cpg.push(line(
                "CpG, final calls",
                "stroke=\"var(--ink)\" stroke-dasharray=\"4 3\"",
                &data.final_support,
                0,
            ));
            key.push(("CpG, final calls", "var(--ink)"));
        }
        legend(html, &key);
        let title = format!("{name} CpG methylation by sequencing cycle");
        cycle_plot(html, mate, &title, 170.0, 100.0, &cpg);
        legend(html, &[("CHG", ORANGE), ("CHH", AQUA)]);
        let title = format!("{name} CHG and CHH methylation by sequencing cycle");
        let other = [
            line("CHG", "stroke=\"var(--orange)\"", before, 1),
            line("CHH", "stroke=\"var(--aqua)\"", before, 2),
        ];
        cycle_plot(html, mate, &title, 90.0, top, &other);
        html.push_str("</section>");
    }
    html.push_str("</div><details class=\"after\"><summary>M-bias as a table</summary>");
    let rows: Vec<_> = before
        .iter()
        .map(|(cycle, evidence)| {
            let mut row = vec![cycle.to_string()];
            for mate in [0, 1] {
                for context in 0..3 {
                    let (methylated, total) = calls(evidence, mate, context);
                    row.push(percent(methylated, total, 1));
                }
            }
            row
        })
        .collect();
    let head = [
        "Cycle", "R1 CpG", "R1 CHG", "R1 CHH", "R2 CpG", "R2 CHG", "R2 CHH",
    ];
    number_table(html, &head, &rows);
    html.push_str("</details>");
}

/// The pairs that duplicate marking had to leave out, and why.
fn unchecked_pairs(keys: &MoleculeKeyCounts) -> Option<String> {
    let reasons: Vec<_> = [
        (keys.endpoint_unresolved, "with an uncertain fragment end"),
        (keys.equal_best, "with several equally good positions"),
        (keys.source_unresolved, "with an uncertain strand"),
        (keys.no_placement, "not mapped"),
    ]
    .into_iter()
    .filter(|&(pairs, _)| pairs > 0)
    .map(|(pairs, reason)| format!("{} {reason}", count(pairs)))
    .collect();
    (!reasons.is_empty())
        .then(|| format!("Pairs not checked for duplicates: {}.", reasons.join(", ")))
}

fn median(histogram: &BTreeMap<u64, u64>) -> Option<u64> {
    let total: u64 = histogram.range(1..).map(|(_, count)| count).sum();
    let mut seen = 0;
    histogram.range(1..).find_map(|(&key, count)| {
        seen += count;
        (seen * 2 >= total).then_some(key)
    })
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
    let kind = match mapping.methylation_directionality {
        Some(direction) => format!("Methylation library, {direction}"),
        None => "DNA library".to_owned(),
    };
    let title = match &labels.sample_label {
        Some(label) => escape_html(label),
        None => "Mapping report".to_owned(),
    };

    let mut html = format!(
        "<!doctype html><html lang=\"en\"><head><meta charset=\"utf-8\">\
         <meta name=\"viewport\" content=\"width=device-width,initial-scale=1\">\
         <title>{title} · CITLALI</title><style>{}</style></head><body><main>\
         <p class=\"eyebrow\">CITLALI {}</p><h1>{title}</h1><p class=\"soft\">{kind}",
        include_str!("style.css"),
        escape_html(run.citlali_version),
    );
    if let Some(library) = &labels.library_label {
        put!(html, " · {}", escape_html(library));
    }
    html.push_str("</p><dl class=\"stats\">");

    let pairs = mapping.fragments;
    let mut stats = vec![
        ("Read pairs", count(pairs), String::new()),
        (
            "Mapped",
            percent(mapping.mapped, pairs, 1),
            format!("{} pairs", count(mapping.mapped)),
        ),
    ];
    if let Some((molecules, _)) = grouped {
        let [duplicates, eligible] = [molecules.duplicates, molecules.eligible_fragments];
        stats.push((
            "Duplicates",
            percent(duplicates, eligible, 1),
            format!("{} of {} pairs", count(duplicates), count(eligible)),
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
    html.push_str("</dl>");

    html.push_str("<h2>Mapping and duplicates</h2><div class=\"two\"><section class=\"card\"><h3>Where the read pairs went</h3><div class=\"bar\" aria-hidden=\"true\">");
    let tied = mapping.equal_best_distinct_identity;
    let outcomes = [
        ("One best position", mapping.mapped - tied, BLUE),
        ("Several equally good positions", tied, ORANGE),
        ("Not mapped", mapping.unmapped, MUTE),
    ];
    for (_, value, color) in outcomes.iter().filter(|outcome| outcome.1 > 0) {
        put!(html, "<i style=\"flex:{value};background:{color}\"></i>");
    }
    html.push_str("</div>");
    let rows = outcomes.map(|(name, value, color)| {
        vec![
            format!("<i class=\"key\" style=\"background:{color}\"></i>{name}"),
            count(value),
            percent(value, pairs, 1),
        ]
    });
    number_table(&mut html, &["", "Pairs", "Share"], &rows);
    if grouped.is_some()
        && let Some(note) = unchecked_pairs(&mapping.counts.molecule_keys)
    {
        put!(html, "<p class=\"soft note\">{note}</p>");
    }
    html.push_str("</section>");
    if let Some((molecules, sizes)) = grouped {
        put!(
            html,
            "<section class=\"card\"><h3>Copies per molecule</h3><p class=\"soft\">{} pairs come from {} molecules.</p>",
            count(molecules.eligible_fragments),
            count(molecules.groups)
        );
        let title = "Molecules by number of read pairs";
        histogram(
            &mut html,
            sizes,
            title,
            "Read pairs per molecule",
            "molecules",
        );
        html.push_str("</section>");
    }
    html.push_str("</div>");

    if let Some(details) = details {
        html.push_str("<h2>Methylation</h2><div class=\"two\"><section class=\"card\"><h3>By context</h3><p class=\"soft\">Each molecule counts once at a cytosine.</p>");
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
                format!("<strong>{}</strong>", percent(calls.methylated, total, 2)),
                count(calls.methylated),
                count(calls.unmethylated),
                count(calls.callable_sites),
            ]
        });
        let head = ["", "Level", "Methylated", "Unmethylated", "Cytosines"];
        number_table(&mut html, &head, &rows);
        html.push_str(if contexts.cg.callable_sites == 0 {
            "<p class=\"soft note\">No CpG has a methylated or unmethylated call.</p>"
        } else {
            "<p class=\"soft note\">Where CHG and CHH are not methylated, as in most mammalian tissues, their level shows how much conversion was missed.</p>"
        });
        html.push_str("</section><section class=\"card\"><h3>Depth</h3><p class=\"soft\">Molecules per covered cytosine, all contexts.");
        if let Some(depth) = median(&details.site_depth_histogram) {
            put!(html, " Median {}.", count(depth));
        }
        html.push_str("</p>");
        let depths = &details.site_depth_histogram;
        histogram(
            &mut html,
            depths,
            "Cytosines by depth",
            "Molecules",
            "cytosines",
        );
        html.push_str("</section></div>");
    }
    if let Some(data) = &run.mbias
        && !data.pre_exclusion.is_empty()
    {
        let excluded = run.methylation_settings.is_some_and(|settings| {
            [settings.end_excluded_bases, settings.end_excluded_bases_3p] != [[0; 2]; 2]
        });
        mbias(&mut html, data, excluded);
    }

    html.push_str("<h2>Files</h2><section class=\"card\">");
    let artifact = run.artifact.as_deref();
    let saved = artifact.filter(|_| run.invocation == "run");
    let path = |report: &Option<super::CytosineReport>| report.as_ref().map(|r| r.path.clone());
    let pat = run.pat.as_ref();
    let files = [
        ("Alignments", run.bam.clone(), &run.bam_sha256),
        (
            "Alignment index",
            run.bam_index.clone(),
            &run.bam_index_sha256,
        ),
        ("CpG coverage", run.coverage.clone(), &run.coverage_sha256),
        (
            "CpG coverage, strands merged",
            path(&run.merged_coverage),
            &run.merged_coverage.as_ref().map(|r| r.sha256.clone()),
        ),
        (
            "All CpGs in the reference",
            path(&run.cpg_report),
            &run.cpg_report.as_ref().map(|r| r.sha256.clone()),
        ),
        (
            "CpG, CHG and CHH cytosines",
            path(&run.cx_report),
            &run.cx_report.as_ref().map(|r| r.sha256.clone()),
        ),
        (
            "CpG patterns of molecules",
            pat.map(|pat| pat.path.clone()),
            &pat.map(|pat| pat.sha256.clone()),
        ),
        (
            "CpG pattern index",
            pat.map(|pat| pat.index_path.clone()),
            &pat.map(|pat| pat.index_sha256.clone()),
        ),
        (
            "Fragments, for <code>citlali export</code>",
            saved.map(Path::to_owned),
            &None,
        ),
    ];
    let name = |path: &Path| escape_html(&path.file_name().unwrap_or_default().to_string_lossy());
    let mut rows = Vec::new();
    let mut digests = Vec::new();
    for (label, path, digest) in files {
        let Some(path) = path else { continue };
        let file = name(&path);
        rows.push((
            label.to_owned(),
            format!("<a href=\"{file}\"><code>{file}</code></a>"),
        ));
        if let Some(digest) = digest {
            digests.push((
                format!("<code>{file}</code>"),
                format!("<code>{digest}</code>"),
            ));
        }
    }
    rows.push((
        "All counts of this report".to_owned(),
        "<a href=\"citlali.json\"><code>citlali.json</code></a>".to_owned(),
    ));
    table(&mut html, &rows);

    html.push_str("</section><h2>Details</h2><details><summary>Settings</summary>");
    let mut rows = Vec::new();
    let mut add = |label: &str, value: String| rows.push((label.to_owned(), value));
    if run.invocation == "export" {
        add("Command", "citlali export".to_owned());
        if let Some(artifact) = artifact {
            add("Fragments", format!("<code>{}</code>", name(artifact)));
        }
        add(
            "Mapped with",
            format!("CITLALI {}", escape_html(&mapping.citlali_version)),
        );
    } else {
        add("Command", format!("citlali run {}", summary.mode));
    }
    let ends = &mapping.end_intervals;
    for (label, lengths, applies) in [
        ("Trimmed at the read start (5′)", ends.trim, true),
        ("Trimmed at the read end (3′)", ends.trim_3p, true),
        ("Ignored at the read start (5′)", ends.ignore, methylation),
        ("Ignored at the read end (3′)", ends.ignore_3p, methylation),
    ] {
        if applies {
            let [r1, r2] = lengths.0;
            add(label, format!("R1 {r1}, R2 {r2} bases"));
        }
    }
    if let Some(workers) = run.mapping_workers {
        add("Mapping threads", workers.to_string());
    }
    if let Some(memory) = &run.memory {
        let gib = memory.budget_bytes as f64 / f64::from(1 << 30);
        add("Memory budget", format!("{gib:.1} GiB"));
    }
    add(
        "Run time",
        format!("{:.1} s", run.wall_time_ms as f64 / 1000.0),
    );
    table(&mut html, &rows);

    html.push_str("</details><details><summary>Checksums</summary>");
    for (label, digest) in [
        ("Reads", &mapping.logical_input_identity),
        ("Reference", &mapping.reference_identity),
    ] {
        let digest = format!("<code>{}</code>", escape_html(digest));
        digests.insert(0, (label.to_owned(), digest));
    }
    table(&mut html, &digests);
    html.push_str("</details></main></body></html>");
    html
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn counts_stay_readable_at_any_size() {
        assert_eq!(count(0), "0");
        assert_eq!(count(1234567), "1,234,567");
        assert_eq!(short_count(999_999), "999,999");
        assert_eq!(short_count(2_500_000), "2.5M");
        assert_eq!(short_count(1_234_567_890), "1.2B");
    }
}
