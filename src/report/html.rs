//! The HTML report: a summary, the figures a user checks, and the output files.
//! Everything else is in the JSON report.
use super::{escape_html, PerContigReport, WorkflowSummary};
use crate::fragment_record::{MoleculeGroupingPolicy, MoleculeKeyCounts};
use crate::methylation::aggregation::{MbiasData, RawCycleEvidence};
use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap};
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

fn fragment_mapq(html: &mut String, scores: &[u64], mapped: u64) {
    if mapped == 0 {
        html.push_str("<p>Fragment MAPQ ≥ 20 unavailable (no mapped fragments).</p>");
        return;
    }
    let passing = scores[20..].iter().sum();
    let unit = if mapped == 1 { "fragment" } else { "fragments" };
    put!(
        html,
        "<p>Fragment MAPQ ≥ 20 in {} of {} mapped {unit}.</p>",
        percent(passing, mapped, 1),
        count(mapped)
    );
}

fn outer_5p_spans(html: &mut String, bins: &[u64]) {
    let total: u64 = bins.iter().sum();
    if total == 0 {
        return;
    }
    let mut seen = 0;
    for (index, &n) in bins.iter().enumerate() {
        seen += n;
        if seen < total.div_ceil(2) {
            continue;
        }
        let width = super::OUTER_5P_BIN_WIDTH as u64;
        let low = index as u64 * width + 1;
        let range = if index + 1 == bins.len() {
            format!("≥{}", count(low))
        } else {
            format!("{}–{}", count(low), count(low + width - 1))
        };
        let unit = if total == 1 { "pair" } else { "pairs" };
        put!(
            html,
            "<p>Estimated outer 5′ span for {} eligible non-overlapping {unit} (median bin {range} bp).</p>",
            count(total)
        );
        break;
    }
}

fn bisulfite_strands(html: &mut String, counts: super::BisulfiteStrandCounts) {
    html.push_str("<h2>Bisulfite strands</h2><section class=\"card\"><p class=\"soft\">Each mapped fragment counts once, before duplicate grouping. Percentages are shares of classified fragments.</p>");
    let strands = counts.classified();
    let total: u64 = strands.into_iter().sum();
    let mut row = vec!["Mapped fragments".to_owned()];
    row.extend(strands.map(|n| format!("{} ({})", count(n), percent(n, total, 1))));
    row.push(count(total));
    row.push(count(counts.unclassified));
    number_table(
        html,
        &["", "OT", "CTOT", "CTOB", "OB", "Classified", "Unclassified"],
        &[row],
    );
    html.push_str("<p class=\"soft note\">Classification requires one source with a MAPQ of at least 20. Split, tied and low-confidence placements are unclassified. Unmapped fragments are excluded. Compare the observed strands with your library protocol.</p></section>");
}

fn per_contig(html: &mut String, report: &PerContigReport, methylation: bool) {
    const ROW_LIMIT: usize = 40;
    let Some(first) = report.contigs.first() else {
        return;
    };
    let quantify = first.context_calls.is_some();
    let mut ranks = BinaryHeap::with_capacity(ROW_LIMIT);
    for (id, row) in report.contigs.iter().enumerate() {
        let rank = (Reverse(row.mapped_fragments), id);
        if ranks.len() < ROW_LIMIT {
            ranks.push(rank);
        } else if let Some(mut worst) = ranks.peek_mut()
            && rank < *worst
        {
            *worst = rank;
        }
    }
    html.push_str("<h2>Per-contig summary</h2><section class=\"card contigs\">");
    put!(
        html,
        "<p class=\"soft\">Showing {} of {} contigs, ranked by mapped fragments. <a href=\"citlali.json\">All counts in JSON</a>.</p>",
        count(ranks.len() as u64),
        count(report.contigs.len() as u64),
    );
    if report.multi_contig_fragments != 0 {
        put!(
            html,
            "<p class=\"soft\">Fragments mapped across more than one contig (not assigned to individual rows): {}.</p>",
            count(report.multi_contig_fragments),
        );
    }
    let rows: Vec<_> = ranks
        .into_sorted_vec()
        .into_iter()
        .map(|(_, id)| {
            let row = &report.contigs[id];
            let mut cells = vec![escape_html(&row.name), count(row.mapped_fragments)];
            if let Some(calls) = row.context_calls {
                for calls in [calls.cg, calls.chg, calls.chh] {
                    let m = calls.methylated;
                    let u = calls.unmethylated;
                    cells.push(format!(
                        "{} ({}/{})",
                        percent(m, m + u, 2),
                        count(m),
                        count(u)
                    ));
                }
            }
            cells
        })
        .collect();
    let headings = ["Contig", "Mapped fragments", "CG", "CHG", "CHH"];
    number_table(html, &headings[..if quantify { 5 } else { 2 }], &rows);
    if quantify {
        html.push_str("<p class=\"soft note\">Cells show the methylated fraction (methylated/unmethylated molecule calls).</p>");
    } else if methylation {
        html.push_str("<p class=\"soft note\">Methylation counts are not available because quantification did not run.</p>");
    }
    html.push_str("</section>");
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

/// Keep exact depths near ordinary peaks and wider bins for deep libraries.
fn histogram(
    html: &mut String,
    counts: &BTreeMap<u64, u64>,
    title: &str,
    x_title: &str,
    unit: &str,
) {
    let largest = counts
        .range(1..)
        .rev()
        .find_map(|(&depth, &weight)| (weight != 0).then_some(depth))
        .unwrap_or(1);
    // Nearest-rank p99 is ceil(0.99 * n) = n - floor(n / 100).
    let p99 = weighted_rank(counts, |n| n - n / 100).unwrap_or(1);
    // Keep a deep peak with enough mass even when the median is shallow.
    let focus = largest.min(
        median(counts)
            .unwrap_or(0)
            .saturating_mul(3)
            .max(30)
            .max(p99),
    );
    // Reserve one bin for the tail so it cannot swallow the last main bin.
    const MAX_COLUMNS: u64 = 100;
    let tail = u64::from(largest > focus);
    let width = round_up(focus.div_ceil(MAX_COLUMNS - tail));
    let regular = focus.div_ceil(width);
    let mut columns = vec![0_u64; (regular + tail) as usize];
    for (&key, &value) in counts.range(1..) {
        if value == 0 {
            continue;
        }
        let column = if key <= focus {
            key.div_ceil(width) - 1
        } else {
            regular
        };
        columns[column as usize] += value;
    }
    draw_columns(html, columns, title, x_title, unit, |key| {
        if key > regular {
            (focus + 1, largest, true)
        } else {
            let low = (key - 1) * width + 1;
            let high = low.saturating_add(width - 1).min(focus);
            (low, high, false)
        }
    });
}

fn draw_columns(
    html: &mut String,
    columns: Vec<u64>,
    title: &str,
    x_title: &str,
    unit: &str,
    bounds: impl Fn(u64) -> (u64, u64, bool),
) {
    let last = columns.len() as u64;
    let plot = 140.0;
    let top = round_up(columns.iter().copied().max().unwrap_or(0).max(2));
    let ticks = [0, top / 2, top].map(|tick| (tick as f64 / top as f64, short_count(tick)));
    start_plot(html, title, x_title, plot, &ticks);
    let step = (WIDTH - LEFT) / last as f64;
    let width = (step - 2.0).min(24.0);
    let every = round_up(last.div_ceil(12));
    let pooled_tail = bounds(last).2;
    for (key, value) in (1..=last).zip(columns) {
        let middle = LEFT + step * (key as f64 - 0.5);
        let (low, high, pooled) = bounds(key);
        let tick = format!("{low}{}", if pooled { "+" } else { "" });
        let label = if !pooled && high > low {
            format!("{low}–{high}")
        } else {
            tick.clone()
        };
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
        let labelled = (key - 1).is_multiple_of(every) && (!pooled_tail || last - key >= every);
        if labelled || pooled {
            x_label(html, middle, plot, &tick);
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

/// One end of one mate. Position 1 is the outermost base.
struct ReadEnd<'a> {
    mate: usize,
    name: &'static str,
    positions: &'a BTreeMap<u64, RawCycleEvidence>,
    /// Bases left out of methylation counting at this end.
    excluded: u64,
    /// The end is drawn at the right edge, so that a read runs from left to right.
    right: bool,
}

const MATES: [&str; 2] = ["R1", "R2"];
/// Name and colour, in the order of `RawCycleEvidence`.
const CONTEXTS: [(&str, &str); 3] = [("CpG", BLUE), ("CHG", ORANGE), ("CHH", AQUA)];

impl ReadEnd<'_> {
    fn calls(&self, position: u64, context: usize) -> (u64, u64) {
        self.positions
            .get(&position)
            .map_or((0, 0), |evidence| calls(evidence, self.mate, context))
    }

    /// Positions and their calls. Those with less than a quarter of the calls of
    /// the deepest one say little and are left out of the drawing.
    fn drawn(&self, context: usize) -> impl Iterator<Item = (u64, u64, u64)> + '_ {
        let all = move || {
            self.positions.keys().map(move |&position| {
                let (methylated, total) = self.calls(position, context);
                (position, methylated, total)
            })
        };
        let deepest = all().map(|(_, _, total)| total).max().unwrap_or(0);
        all().filter(move |&(_, _, total)| total > 0 && total >= deepest.div_ceil(4))
    }
}

/// Methylation by distance from a read end, up to `last` bases.
fn end_plot(html: &mut String, end: &ReadEnd, last: u64) {
    let plot = 170.0;
    let place = format!("the {} end of {}", end.name, MATES[end.mate]);
    let ticks = [0, 25, 50, 75, 100].map(|tick| (f64::from(tick) / 100.0, format!("{tick}%")));
    let title = format!("Methylation from {place}");
    let x_title = format!("Position from the {} end (bp)", end.name);
    start_plot(html, &title, &x_title, plot, &ticks);
    let step = (WIDTH - LEFT) / last as f64;
    let x = |position: u64| {
        let distance = step * (position as f64 - 0.5);
        if end.right {
            WIDTH - distance
        } else {
            LEFT + distance
        }
    };
    if end.excluded > 0 {
        let width = step * end.excluded.min(last) as f64;
        let left = if end.right { WIDTH - width } else { LEFT };
        put!(
            html,
            "<rect class=\"cut\" x=\"{left:.1}\" y=\"{TOP}\" width=\"{width:.1}\" height=\"{plot}\"/>"
        );
    }
    let every = round_up(last.div_ceil(8));
    x_label(html, x(1), plot, "1");
    for position in (1..=last / every)
        .map(|index| index * every)
        .filter(|&position| position > 1)
    {
        x_label(html, x(position), plot, &position.to_string());
    }
    // CpG is drawn last, on top.
    for (context, (_, color)) in CONTEXTS.into_iter().enumerate().rev() {
        let mut path = String::new();
        let mut previous: Option<u64> = None;
        let mut points = end.drawn(context).peekable();
        while let Some((position, methylated, total)) = points.next() {
            let share = methylated as f64 / total as f64;
            let (x, y) = (x(position), TOP + plot * (1.0 - share));
            let joined = previous.is_some_and(|bp| bp.checked_add(1) == Some(position));
            let joins_next = position.checked_add(1).is_some_and(|next| {
                points
                    .peek()
                    .is_some_and(|&(position, _, _)| position == next)
            });
            if !joined && !joins_next {
                // A move command alone does not draw an isolated observation.
                put!(
                    html,
                    "<circle cx=\"{x:.1}\" cy=\"{y:.1}\" r=\"2\" fill=\"{color}\"/>"
                );
            } else {
                put!(path, "{}{x:.1} {y:.1}", if joined { 'L' } else { 'M' });
            }
            previous = Some(position);
        }
        if !path.is_empty() {
            put!(html, "<path class=\"ln\" stroke=\"{color}\" d=\"{path}\"/>");
        }
    }
    for position in 1..=last {
        let mut label = format!("Base {position} from {place}");
        for (context, (name, _)) in CONTEXTS.into_iter().enumerate() {
            let (methylated, total) = end.calls(position, context);
            if total > 0 {
                put!(
                    label,
                    "\n{name}: {} ({} of {})",
                    percent(methylated, total, 1),
                    count(methylated),
                    count(total)
                );
            }
        }
        put!(
            html,
            "<rect class=\"hit\" x=\"{:.1}\" y=\"{TOP}\" width=\"{step:.1}\" height=\"{plot}\"><title>{label}</title></rect>",
            x(position) - step / 2.0
        );
    }
    html.push_str("</svg>");
}

fn mbias(html: &mut String, data: &MbiasData, five: [u64; 2], three: [u64; 2], single_end: bool) {
    let ends = [0, 1].map(|mate| {
        [
            ReadEnd {
                mate,
                name: "5′",
                positions: &data.pre_exclusion,
                excluded: five[mate],
                right: false,
            },
            ReadEnd {
                mate,
                name: "actual 3′",
                positions: &data.far_end,
                excluded: three[mate],
                right: true,
            },
        ]
    });
    let ends = &ends[..if single_end { 1 } else { 2 }];
    html.push_str("<h2 id=\"mbias\">M-bias</h2><p class=\"soft\">Methylation by distance from the ends of each read. The actual 3′ end is the last base of the fragment, before the adapter. Only reads that reach it count there.");
    if !single_end {
        html.push_str(" The other mate starts there, but its 5′ chart can include observations from reads whose mates stop inside the fragment.");
    }
    html.push_str(" Look for a stretch with a fairly steady methylation level further inside the same curve and compare the end with it. A sustained rise or fall near an end often points to library preparation bias. Before excluding bases, hover over the affected positions to check their methylated and total observation counts. The table shows percentages, including positions omitted from the plotted lines at low depth.");
    if !single_end {
        html.push_str(" <code>--ignore 0,10</code>, for example, leaves out the first 10 bases of R2 but keeps the bases that R1 reads at the same place. <code>--ignore 0,10 --ignore-3p 10,0 --end-3p fragment</code> leaves out both.");
    }
    if [five, three] != [[0; 2]; 2] {
        html.push_str(" Shaded bases were left out of the calls.");
    }
    html.push_str("</p>");
    let last = data
        .pre_exclusion
        .keys()
        .chain(data.far_end.keys())
        .max()
        .copied()
        .unwrap_or(1);
    legend(html, &CONTEXTS);
    html.push_str("<div class=\"two\">");
    for end in ends.iter().flatten() {
        let mate = MATES[end.mate];
        put!(
            html,
            "<section class=\"card\"><h3>{mate}, {} end</h3>",
            end.name
        );
        if end
            .positions
            .values()
            .all(|evidence| (0..3).all(|i| calls(evidence, end.mate, i).1 == 0))
        {
            html.push_str(
                "<p class=\"soft\">No qualifying observations at this end.</p></section>",
            );
            continue;
        }
        end_plot(html, end, last);
        html.push_str("</section>");
    }
    html.push_str("</div><details class=\"after\"><summary>M-bias as a table</summary>");
    let columns = || {
        ends.iter()
            .flatten()
            .flat_map(|end| [0, 1, 2].map(|context| (end, context)))
    };
    let mut head = vec!["Base".to_owned()];
    head.extend(columns().map(|(end, context)| {
        format!(
            "{} {}<br>{}",
            MATES[end.mate], end.name, CONTEXTS[context].0
        )
    }));
    let head: Vec<_> = head.iter().map(String::as_str).collect();
    let rows: Vec<_> = (1..=last)
        .map(|position| {
            let mut row = vec![position.to_string()];
            row.extend(columns().map(|(end, context)| {
                let (methylated, total) = end.calls(position, context);
                percent(methylated, total, 1)
            }));
            row
        })
        .collect();
    number_table(html, &head, &rows);
    html.push_str("</details>");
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

fn weighted_rank(histogram: &BTreeMap<u64, u64>, rank: impl FnOnce(u128) -> u128) -> Option<u64> {
    let total: u128 = histogram
        .range(1..)
        .map(|(_, &count)| u128::from(count))
        .sum();
    if total == 0 {
        return None;
    }
    let rank = rank(total);
    let mut seen = 0;
    histogram.range(1..).find_map(|(&key, &count)| {
        seen += u128::from(count);
        (seen >= rank).then_some(key)
    })
}

fn median(histogram: &BTreeMap<u64, u64>) -> Option<u64> {
    weighted_rank(histogram, |n| n.div_ceil(2))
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

    let (label, unit, column, heading) = if mapping.single_end {
        ("Reads", "reads", "Reads", "reads")
    } else {
        ("Read pairs", "pairs", "Pairs", "read pairs")
    };
    let pairs = mapping.fragments;
    let mut stats = vec![
        (label, count(pairs), String::new()),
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
    html.push_str("</dl>");

    put!(html, "<h2>Mapping and duplicates</h2><div class=\"two\"><section class=\"card\"><h3>Where the {heading} went</h3><div class=\"bar\" aria-hidden=\"true\">");
    let tied = mapping.counts.equal_best_distinct_identity;
    let outcomes = [
        ("Mapped without a detected tie", mapping.mapped - tied, BLUE),
        ("Mapped with placements tied for best", tied, ORANGE),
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
    number_table(&mut html, &["", column, "Share"], &rows);
    fragment_mapq(&mut html, &mapping.fragment_mapq, mapping.mapped);
    if let Some(bins) = &mapping.outer_5p_spans {
        outer_5p_spans(&mut html, bins);
    }
    if let Some((molecules, _)) = grouped
        && let Some(keys) = &molecules.key_counts
        && let Some(note) = unchecked_pairs(keys, column)
    {
        put!(html, "<p class=\"soft note\">{note}</p>");
    }
    html.push_str("</section>");
    if let Some((molecules, sizes)) = grouped {
        put!(
            html,
            "<section class=\"card\"><h3>Copies per molecule</h3><p class=\"soft\">{} {unit} come from {} molecules.</p>",
            count(molecules.eligible_fragments),
            count(molecules.groups)
        );
        let title = format!("Molecules by number of {heading}");
        histogram(
            &mut html,
            sizes,
            &title,
            &format!("{label} per molecule"),
            "molecules",
        );
        html.push_str("</section>");
    }
    html.push_str("</div>");

    let lengths = &mapping.fragment_lengths;
    html.push_str("<h2>Physical fragment length</h2><section class=\"card\">");
    if let Some(median) = lengths.median_bp {
        put!(
            &mut html,
            "<p>{} of {} mapped fragments have a resolved physical length. Median of this subset: {} bp.</p>",
            count(lengths.resolved),
            count(mapping.mapped),
            count(median)
        );
        if !mapping.single_end {
            html.push_str("<p class=\"soft note\">Pairs without a determined physical length are not included, so this distribution can favor shorter fragments.</p>");
        }
        let largest = *lengths.histogram.last_key_value().unwrap().0;
        // Unlike depth or family size, a whole size distribution can lie above 100 bp.
        let width = round_up(largest.div_ceil(60));
        let mut columns = vec![0_u64; (largest / width + 1) as usize];
        for (&bp, &n) in &lengths.histogram {
            columns[(bp / width) as usize] += n;
        }
        draw_columns(
            &mut html,
            columns,
            "Mapped fragments by physical length",
            "Physical fragment length (bp)",
            "fragments",
            |i| {
                let low = (i - 1) * width;
                (low, low.saturating_add(width - 1), false)
            },
        );
    } else {
        html.push_str("<p>No mapped fragments have a resolved physical length.</p>");
    }
    html.push_str("</section>");

    if mapping.methylation_directionality == Some("non-directional")
        && let Some(strands) = mapping.bisulfite_strands
    {
        bisulfite_strands(&mut html, strands);
    }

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
            ]
        });
        let head = ["", "Level", "Methylated", "Unmethylated"];
        number_table(&mut html, &head, &rows);
        html.push_str(if contexts.cg.methylated + contexts.cg.unmethylated == 0 {
            "<p class=\"soft note\">No CpG has a methylated or unmethylated call.</p>"
        } else {
            "<p class=\"soft note\">Where CHG and CHH are not methylated, as in most mammalian tissues, their level shows how much conversion was missed.</p>"
        });
        html.push_str("</section><section class=\"card\"><h3>Depth</h3><p class=\"soft\">Molecules per covered CpG cytosine. The two strands count separately.");
        if let Some(depth) = median(&details.site_depth_histogram) {
            put!(html, " Median {}.", count(depth));
        }
        html.push_str("</p>");
        let depths = &details.site_depth_histogram;
        histogram(
            &mut html,
            depths,
            "CpG cytosines by depth",
            "Molecules",
            "CpG cytosines",
        );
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
        put!(
            html,
            "<p class=\"soft note\">Share of the {} CpGs in the reference with a methylated or unmethylated call on this strand.</p>",
            count(coverage.reference_cpgs)
        );
        html.push_str("</section></div>");
    }
    if let Some(data) = &run.mbias
        && !data.pre_exclusion.is_empty()
    {
        let (five, three) = run
            .methylation_settings
            .map_or_else(Default::default, |settings| {
                (settings.end_excluded_bases, settings.end_excluded_bases_3p)
            });
        mbias(&mut html, data, five, three, mapping.single_end);
    }

    per_contig(&mut html, &run.per_contig, methylation);

    html.push_str("<h2>Files</h2><section class=\"card\">");
    let artifact = run.artifact.as_deref();
    let saved = artifact.filter(|_| run.invocation == "run");
    let path = |report: &Option<super::CytosineReport>| report.as_ref().map(|r| r.path.clone());
    let pat = run.pat.as_ref();
    let fragment_length_methylation = run.fragment_length_methylation.as_ref();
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
            "CpG calls by physical fragment length",
            fragment_length_methylation.map(|report| report.path.clone()),
            &fragment_length_methylation.map(|report| report.sha256.clone()),
        ),
        (
            "Reference CpGs including uncovered sites",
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
    let mut digests = vec![(
        "Reference".to_owned(),
        format!("<code>{}</code>", escape_html(&mapping.reference_identity)),
    )];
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
    if let Some(gap) = mapping.max_mate_gap {
        add("Maximum unsequenced mate gap", format!("{gap} bp"));
    }
    let read_ends = |[r1, r2]: [u32; 2]| {
        if mapping.single_end {
            format!("{r1} bases")
        } else {
            format!("R1 {r1}, R2 {r2} bases")
        }
    };
    let ends = &mapping.end_intervals;
    let export = run.invocation == "export";
    for (label, lengths, applies) in [
        ("Trimmed at the read start (5′)", ends.trim, true),
        ("Trimmed at the read end (3′)", ends.trim_3p, true),
        (
            if export {
                "Original ignore at the read start (5′)"
            } else {
                "Ignored at the read start (5′)"
            },
            ends.ignore,
            methylation,
        ),
        (
            if export {
                "Original ignore at the read end (3′)"
            } else {
                "Ignored at the read end (3′)"
            },
            ends.ignore_3p,
            methylation,
        ),
    ] {
        if applies {
            add(label, read_ends(lengths.0));
        }
    }
    let start = |end| super::three_prime_start(end).to_owned();
    if [ends.trim_3p, ends.ignore_3p] != [Default::default(); 2] {
        add("3′ lengths count from", start(ends.end_3p));
    }
    if export && let Some(settings) = run.methylation_settings {
        for (label, lengths) in [
            ("Applied ignore at the read start (5′)", settings.ignore),
            ("Applied ignore at the read end (3′)", settings.ignore_3p),
        ] {
            add(label, read_ends(lengths.0));
        }
        if settings.ignore_3p != Default::default() {
            add("Applied 3′ ignore counts from", start(settings.end_3p));
        }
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
    table(&mut html, &digests);
    html.push_str("</details></main></body></html>");
    html
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fragment_mapq_includes_twenty_and_uses_all_mapped_fragments() {
        let mut scores = [0; super::super::FRAGMENT_MAPQ_BINS];
        let mut html = String::new();
        fragment_mapq(&mut html, &scores, 0);
        assert!(html.contains("unavailable"));
        assert!(!html.contains('%'));

        html.clear();
        for q in [0, 19, 20, 60] {
            scores[q] = 1;
        }
        fragment_mapq(&mut html, &scores, 4);
        assert_eq!(
            html,
            "<p>Fragment MAPQ ≥ 20 in 50.0% of 4 mapped fragments.</p>"
        );
    }

    #[test]
    fn estimated_span_uses_lower_middle_bin_and_open_ended_overflow() {
        let mut bins = [0; super::super::OUTER_5P_BINS];
        let mut html = String::new();
        outer_5p_spans(&mut html, &bins);
        assert!(html.is_empty());

        bins[99] = 2;
        bins[100] = 2;
        outer_5p_spans(&mut html, &bins);
        assert!(html.contains("4 eligible non-overlapping pairs"));
        assert!(html.contains("median bin 991–1,000 bp"));

        html.clear();
        bins[100] += 1;
        outer_5p_spans(&mut html, &bins);
        assert!(html.contains("median bin ≥1,001 bp"));
    }

    #[test]
    fn contig_table_is_bounded_and_breaks_ties_in_reference_order() {
        let contigs = (0..41)
            .map(|id| super::super::ContigReport {
                name: format!("scaffold-{id}"),
                mapped_fragments: u64::from(id == 40),
                context_calls: None,
            })
            .collect();
        let mut html = String::new();
        per_contig(
            &mut html,
            &PerContigReport {
                contigs,
                multi_contig_fragments: 3,
            },
            false,
        );
        assert!(html.contains("Showing 40 of 41 contigs"));
        assert!(html.find("scaffold-40<").unwrap() < html.find("scaffold-0<").unwrap());
        assert!(html.contains("scaffold-38<"));
        assert!(!html.contains("scaffold-39<"));
        assert!(!html.contains(">CHG<"));
        assert!(!html.contains("quantification did not run"));
        html.clear();
        per_contig(
            &mut html,
            &PerContigReport {
                contigs: vec![super::super::ContigReport {
                    name: "lambda".into(),
                    mapped_fragments: 1,
                    context_calls: None,
                }],
                multi_contig_fragments: 0,
            },
            true,
        );
        assert!(html.contains("quantification did not run"));
    }

    #[test]
    fn deep_histogram_keeps_its_main_distribution_and_labels_the_tail() {
        let mut html = String::new();
        histogram(
            &mut html,
            &BTreeMap::from([(451, 70), (919, 50), (10_000, 1)]),
            "Depth",
            "Molecules",
            "cytosines",
        );
        assert!(html.contains("<title>441–460: 70 cytosines</title>"));
        assert!(html.contains("<title>901–920: 50 cytosines</title>"));
        assert!(html.contains("<title>1354+: 1 cytosines</title>"));
        assert!(html.contains(">1354+</text>"));
    }

    #[test]
    fn weighted_p99_keeps_a_deep_peak_distinct_from_its_tail() {
        let mut html = String::new();
        let counts = BTreeMap::from([(1, 4_900), (2, 4_900), (500, 199), (800, 1)]);
        assert_eq!(median(&counts), Some(2));
        assert_eq!(weighted_rank(&counts, |n| n - n / 100), Some(500));
        histogram(&mut html, &counts, "Depth", "Molecules", "cytosines");
        assert!(html.contains("<title>1–10: 9,800 cytosines</title>"));
        assert!(html.contains("<title>491–500: 199 cytosines</title>"));
        assert!(html.contains("<title>501+: 1 cytosines</title>"));
        assert!(html.contains(">501+</text>"));
        assert!(!html.contains("491+"));

        html.clear();
        histogram(
            &mut html,
            &BTreeMap::from([(1, 900), (507, 20), (509, 1), (10_000, 1)]),
            "Copies",
            "Pairs per molecule",
            "molecules",
        );
        assert!(html.contains("<title>501–507: 20 molecules</title>"));
        assert!(html.contains("<title>508+: 2 molecules</title>"));
        assert!(html.contains(">508+</text>"));
    }

    #[test]
    fn p99_pools_a_small_tail_and_does_not_extend_past_observed_values() {
        let rank = |n| n - n / 100;
        assert_eq!(
            weighted_rank(&BTreeMap::from([(1, 99), (500, 1)]), rank),
            Some(1)
        );
        assert_eq!(
            weighted_rank(&BTreeMap::from([(1, 98), (500, 2)]), rank),
            Some(500)
        );
        let mut html = String::new();
        histogram(
            &mut html,
            &BTreeMap::from([(1, 1_000), (500, 8), (10_000, 1)]),
            "Depth",
            "Molecules",
            "cytosines",
        );
        assert!(html.contains("<title>31+: 9 cytosines</title>"));
        assert!(!html.contains("<title>500"));
        html.clear();
        histogram(
            &mut html,
            &BTreeMap::from([(1, 10), (4, 1)]),
            "Copies",
            "Pairs per molecule",
            "molecules",
        );
        assert!(html.contains("<title>4: 1 molecules</title>"));
        let labels: Vec<_> = html
            .split("<text ")
            .filter(|text| text.starts_with('x') && text.contains("y=\"171\""))
            .map(|text| {
                text.split_once('>')
                    .unwrap()
                    .1
                    .split_once("</text>")
                    .unwrap()
                    .0
            })
            .collect();
        assert_eq!(labels, ["1", "2", "3", "4"]);
    }

    #[test]
    fn histogram_caps_bars_and_axis_ticks_with_a_tail() {
        let mut html = String::new();
        let mut counts: BTreeMap<_, _> = (1..=990).map(|depth| (depth, 1)).collect();
        counts.insert(1, 9_999);
        counts.insert(10_000, 1);
        histogram(&mut html, &counts, "Depth", "Molecules", "cytosines");
        assert!(html.matches("<path class=\"col\"").count() <= 100);
        assert!(html.matches("y=\"171\"").count() <= 13);
        assert!(html.contains("+</text>"));
    }

    #[test]
    fn column_labels_keep_even_intervals_and_leave_room_for_the_tail() {
        let mut html = String::new();
        draw_columns(&mut html, vec![1; 60], "Length", "bp", "fragments", |key| {
            let low = (key - 1) * 5;
            (low, low + 4, false)
        });
        let labels: Vec<_> = html
            .split("<text ")
            .filter_map(|text| {
                if !text.contains("y=\"171\"") {
                    return None;
                }
                text.split_once('>')?
                    .1
                    .split_once("</text>")
                    .map(|(label, _)| label)
            })
            .collect();
        assert_eq!(
            labels,
            ["0", "25", "50", "75", "100", "125", "150", "175", "200", "225", "250", "275"]
        );

        html.clear();
        draw_columns(
            &mut html,
            vec![1; 32],
            "Copies",
            "Copies",
            "molecules",
            |key| (key, key, key == 32),
        );
        assert!(html.contains(">26</text>"));
        assert!(!html.contains(">31</text>"));
        assert!(html.contains(">32+</text>"));
    }

    #[test]
    fn mbias_draws_isolated_points_without_connecting_over_low_depth() {
        let evidence = |methylated, unmethylated| {
            let mut bin = RawCycleEvidence::default();
            bin.r1[0].c2t_m = methylated;
            bin.r1[0].c2t_u = unmethylated;
            bin
        };
        let positions = BTreeMap::from([
            (1, evidence(2, 6)),
            (2, evidence(4, 4)),
            (3, evidence(1, 0)),
            (4, evidence(6, 2)),
        ]);
        let mut html = String::new();
        end_plot(
            &mut html,
            &ReadEnd {
                mate: 0,
                name: "5′",
                positions: &positions,
                excluded: 0,
                right: false,
            },
            4,
        );
        assert_eq!(html.matches("<circle ").count(), 1);
        let (_, line) = html
            .split_once("<path class=\"ln\" stroke=\"var(--blue)\" d=\"")
            .unwrap();
        let (coords, _) = line.split_once('"').unwrap();
        assert_eq!(coords.matches('M').count(), 1);
        assert_eq!(coords.matches('L').count(), 1);
        assert!(
            html.contains("CpG: 100.0% (1 of 1)"),
            "unplotted counts are still available"
        );
    }

    #[test]
    fn counts_stay_readable_at_any_size() {
        assert_eq!(count(0), "0");
        assert_eq!(count(1234567), "1,234,567");
        assert_eq!(short_count(999_999), "999,999");
        assert_eq!(short_count(2_500_000), "2.5M");
        assert_eq!(short_count(1_234_567_890), "1.2B");
    }
}
