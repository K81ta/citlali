//! Vector figures from the same integer counts written to the source tables.
use std::collections::BTreeMap;
use std::fmt::Write;

use super::{PlacementRow, Report, AXES};
use crate::fragment_record::MoleculeGroupingPolicy;

const BLUE: &str = "#10658c";
const ORANGE: &str = "#a64723";
const GREEN: &str = "#297252";
const CONTEXTS: [(&str, &str); 3] = [("CpG", BLUE), ("CHG", ORANGE), ("CHH", GREEN)];

fn svg(width: usize, height: usize, title: &str, caption: &str) -> String {
    format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="{width}" height="{height}" role="img"><title>{title}</title><desc>{caption}</desc><rect width="100%" height="100%" fill="white"/><g fill="#17282d" font-family="Arial,Helvetica,sans-serif" font-size="13"><text x="22" y="30" font-weight="bold" font-size="21">{title}</text><text x="22" y="54">{caption}</text>"##
    )
}

#[derive(Default)]
struct Frame {
    x: f64,
    y: f64,
    w: f64,
    h: f64,
}
impl Frame {
    fn label(&self, svg: &mut String, title: &str) {
        write!(
            svg,
            r#"<text x="{}" y="{}" font-weight="bold">{title}</text>"#,
            self.x,
            self.y - 10.
        )
        .unwrap();
    }

    fn axes(&self, svg: &mut String, x_min: u64, x_max: u64, y_min: &str, y_max: &str) {
        let Self { x, y, w, h } = *self;
        let (right, bottom) = (x + w, y + h);
        write!(svg, r##"<path d="M{x} {y}V{bottom}H{right}" fill="none" stroke="#72848b"/><g font-size="11" text-anchor="end"><text x="{}" y="{}">{y_max}</text><text x="{}" y="{bottom}">{y_min}</text></g><text x="{x}" y="{}" font-size="11">{x_min}</text>"##,x-4.,y+5.,x-4.,bottom+13.).unwrap();
        if x_max > x_min {
            write!(
                svg,
                r#"<text x="{right}" y="{}" font-size="11" text-anchor="end">{x_max}</text>"#,
                bottom + 13.
            )
            .unwrap();
        }
    }

    fn xy(&self, x: u64, y: f64, x_min: u64, x_max: u64, y_max: f64) -> (f64, f64) {
        (
            if x_max == x_min {
                self.x + self.w / 2.
            } else {
                self.x + self.w * (x - x_min) as f64 / (x_max - x_min) as f64
            },
            self.y + self.h - self.h * y / y_max,
        )
    }

    // A marker for every measured point. Connect only consecutive 1-bp observations;
    // missing rates and deliberately unmeasured positions remain visibly absent.
    fn points(
        &self,
        svg: &mut String,
        data: impl Iterator<Item = (u64, f64)>,
        range: (u64, u64),
        y_max: f64,
        color: &str,
    ) {
        let mut last = None;
        let mut lines = String::new();
        let mut dots = String::new();
        for (bp, v) in data {
            let (x, y) = self.xy(bp, v, range.0, range.1, y_max);
            write!(
                lines,
                "{}{x:.2} {y:.2}",
                if last.is_some_and(|p: u64| p.checked_add(1) == Some(bp)) {
                    "L"
                } else {
                    "M"
                }
            )
            .unwrap();
            // A short round-capped stroke is a portable SVG point.
            write!(dots, "M{x:.2} {y:.2}h0.01").unwrap();
            last = Some(bp);
        }
        write!(svg,r#"<path d="{lines}" fill="none" stroke="{color}" stroke-width="1.3"/><path d="{dots}" fill="none" stroke="{color}" stroke-width="2.6" stroke-linecap="round"/>"#).unwrap();
    }
}
fn trim_label(t: [u32; 4]) -> String {
    format!("5′ {},{}; 3′ {},{} bp (R1,R2)", t[0], t[1], t[2], t[3])
}
pub(super) fn diagnostic(p: &PlacementRow, paired: bool) -> String {
    let mut out = svg(
        900,
        820,
        "A. End-position methylation by context",
        &format!(
            "{} input {}. Trim: {}. Before additional ignore{}.",
            p.diagnostics.pairs,
            if paired { "pairs" } else { "reads" },
            if paired {
                trim_label(p.trim)
            } else {
                format!("5′ {}; 3′ {} bp", p.trim[0], p.trim[2])
            },
            if paired {
                "; separate mate observations"
            } else {
                ""
            }
        ),
    );
    let mut max_bp = 1;
    let mut max_n = [0; CONTEXTS.len()];
    for cycle in &p.diagnostics.cycles {
        if cycle.end == "raw-3p" {
            continue;
        }
        max_bp = max_bp.max(cycle.bp);
        for (maximum, [m, u]) in max_n.iter_mut().zip(cycle.methylation) {
            *maximum = (*maximum).max(m + u);
        }
    }
    for (r, (end, title)) in [
        ("5p", "5′ read start"),
        ("ordinary-3p", "3′ ordinary read end"),
        ("read-through-3p", "3′ read-through template boundary"),
    ]
    .into_iter()
    .enumerate()
    {
        for (col, mate) in ["R1", "R2"]
            .into_iter()
            .take(if paired { 2 } else { 1 })
            .enumerate()
        {
            let mut bins = p
                .diagnostics
                .cycles
                .iter()
                .filter(|c| c.end == end && c.mate == mate)
                .collect::<Vec<_>>();
            bins.sort_unstable_by_key(|c| c.bp);
            let rate = Frame {
                x: 61. + 435. * col as f64,
                y: 100. + 219. * r as f64,
                w: if paired { 355. } else { 755. },
                h: 86.,
            };
            rate.label(&mut out, &format!("{mate} • {title}"));
            rate.axes(&mut out, 1, max_bp, "0%", "100%");
            let counts = Frame {
                y: rate.y + 121.,
                h: 41.,
                ..rate
            };
            counts.axes(&mut out, 1, max_bp, "0", "max");
            // Draw CpG last so that a coincident curve cannot hide it.
            for (context, (_, color)) in CONTEXTS.into_iter().enumerate().rev() {
                if max_n[context] == 0 {
                    continue;
                }
                rate.points(
                    &mut out,
                    bins.iter().filter_map(|c| {
                        let [m, u] = c.methylation[context];
                        (m + u != 0).then(|| (c.bp, 100. * m as f64 / (m + u) as f64))
                    }),
                    (1, max_bp),
                    100.,
                    color,
                );
                counts.points(
                    &mut out,
                    bins.iter().filter_map(|c| {
                        let [m, u] = c.methylation[context];
                        (m + u != 0).then_some((c.bp, (m + u) as f64))
                    }),
                    (1, max_bp),
                    max_n[context] as f64,
                    color,
                );
            }
        }
    }
    // The bottom panel’s x-axis labels end at y=713.
    for (i, (label, color)) in CONTEXTS.into_iter().enumerate() {
        let x = 23 + 180 * i;
        let maximum = max_n[i];
        write!(
            out,
            r#"<text x="{x}" y="736" fill="{color}" font-weight="bold">{label} max n = {maximum}</text>"#
        )
        .unwrap();
    }
    out.push_str(r##"<text x="23" y="758" font-size="13">Distance from the specified end (bp); 1 = end base. Read-through uses a resolved template boundary.</text><text x="23" y="780" font-size="13">Upper: M/(M+U). Lower: M+U, scaled independently from 0 to each context's labelled maximum for this placement.</text><text x="23" y="802" font-size="13">Compare lower-panel heights only within a context and placement. No eligible observations = no point.</text></g></svg>"##);
    out
}

fn swatch(value: f64, max: f64) -> String {
    // Zero remains a light distinct swatch; white represents no measurement.
    let t = (value / max.max(1.)).clamp(0., 1.);
    format!(
        "#{:02x}{:02x}{:02x}",
        (223. - 203. * t) as u8,
        (239. - 148. * t) as u8,
        (244. - 117. * t) as u8
    )
}
fn length_heat(out: &mut String, frame: &Frame, points: &[(u32, [u64; 6])]) {
    let labels = ["&lt;50", "50–99", "100–149", "150–199", "200–299", "≥300"];
    let ceiling = points
        .iter()
        .flat_map(|(_, n)| n)
        .copied()
        .max()
        .unwrap_or(0);
    let cw = frame.w / points.len() as f64;
    let ch = frame.h / labels.len() as f64;
    frame.label(out, "Mapped fragment lengths (bp)");
    for (col, (trim, counts)) in points.iter().enumerate() {
        let x = frame.x + col as f64 * cw;
        for (row, (label, count)) in labels.iter().zip(*counts).enumerate() {
            let y = frame.y + (labels.len() - 1 - row) as f64 * ch;
            let paint = swatch(count as f64, ceiling as f64);
            write!(out,r#"<rect x="{x:.2}" y="{y:.2}" width="{cw:.2}" height="{ch:.2}" fill="{paint}"><title>trim {trim}; {label}: {count}</title></rect>"#).unwrap();
            if col == 0 {
                write!(
                    out,
                    r#"<text x="{}" y="{:.2}" font-size="10" text-anchor="end">{label}</text>"#,
                    frame.x - 3.,
                    y + 0.5 * ch + 3.
                )
                .unwrap();
            }
        }
        if points.len() <= 6 || col == 0 || col + 1 == points.len() {
            write!(
                out,
                r#"<text x="{:.2}" y="{}" font-size="10" text-anchor="middle">{trim}</text>"#,
                x + 0.5 * cw,
                frame.y + frame.h + 13.
            )
            .unwrap();
        }
    }
    write!(
        out,
        r#"<text x="{}" y="{}" font-size="11">trim (bp); color: 0–{ceiling}</text>"#,
        frame.x,
        frame.y + frame.h + 28.
    )
    .unwrap();
}

pub(super) fn comparison(r: &Report) -> Option<String> {
    let series = AXES
        .iter()
        .enumerate()
        .filter_map(|(axis, name)| {
            let points: Vec<_> = r.sweep.iter().filter(|s| s.axis == axis).collect();
            (points.len() > 1).then_some((axis, name, points))
        })
        .collect::<Vec<_>>();
    if series.is_empty() {
        return None;
    }
    let height = 135 + series.len() * 195;
    let mut out = svg(
        1150,
        height,
        "B. Placement and molecular quantification by trim",
        &format!(
            "{} input {}. Each series varies trim at one end, keeping ignore fixed.{}",
            r.actual_pairs,
            r.units(),
            if r.molecule_grouping == MoleculeGroupingPolicy::None {
                " Duplicate grouping off."
            } else {
                ""
            }
        ),
    );
    for (row, (axis, name, points)) in series.into_iter().enumerate() {
        let fixed = r.conditions[points[0].condition].setting;
        let range = (
            u64::from(points[0].trim),
            u64::from(points.last().unwrap().trim),
        );
        let other_trim = AXES
            .iter()
            .zip(fixed.trim)
            .enumerate()
            .filter(|(end, _)| *end != axis && (r.paired || end.is_multiple_of(2)))
            .map(|(_, (label, n))| format!("{label} {n}"))
            .collect::<Vec<_>>()
            .join(", ");
        let ignore = if r.paired {
            trim_label(fixed.ignore)
        } else {
            format!("5′ {}; 3′ {} bp", fixed.ignore[0], fixed.ignore[2])
        };
        let y = 112. + 195. * row as f64;
        write!(out,r#"<text x="22" y="{}" font-weight="bold" font-size="16">{name}</text><text x="105" y="{}" font-size="12">Other trim (bp): {other_trim} • Fixed ignore: {ignore}</text>"#,y-33.,y-33.).unwrap();
        let frame = Frame {
            x: 59.,
            y,
            w: 180.,
            h: 90.,
        };
        frame.label(
            &mut out,
            if r.paired {
                "Pair placement vs 0 bp trim"
            } else {
                "Read placement vs 0 bp trim"
            },
        );
        if range.0 == 0 {
            let mut changes = BTreeMap::from([(0, [0, 0, 0])]);
            for c in &r.comparisons {
                if c.axis == Some(axis)
                    && c.kind == "from_zero"
                    && let Some(d) = &c.placement
                {
                    changes.insert(
                        r.conditions[c.to].setting.trim[axis],
                        [d.gained, d.lost, d.moved],
                    );
                }
            }
            let ymax = changes
                .values()
                .flatten()
                .copied()
                .max()
                .unwrap_or(0)
                .max(1);
            frame.axes(&mut out, range.0, range.1, "0", &ymax.to_string());
            for (idx, color) in [BLUE, ORANGE, GREEN].into_iter().enumerate() {
                frame.points(
                    &mut out,
                    changes.iter().map(|(&k, v)| (k as u64, v[idx] as f64)),
                    range,
                    ymax as f64,
                    color,
                );
            }
            write!(
                out,
                r#"<text x="59" y="{}" font-size="11">trim (bp)</text>"#,
                y + 118.
            )
            .unwrap();
        } else {
            write!(
                out,
                r#"<text x="59" y="{}" font-size="11">0 bp was not measured.</text>"#,
                y + 24.
            )
            .unwrap();
        }
        let lengths: Vec<_> = points
            .iter()
            .map(|v| {
                let mut bins = [0u64; 6];
                let placement = r.conditions[v.condition].placement;
                for (k, n) in &r.placements[placement].diagnostics.lengths {
                    if let Ok(length) = k.parse::<u64>() {
                        bins[match length {
                            0..=49 => 0,
                            50..=99 => 1,
                            100..=149 => 2,
                            150..=199 => 3,
                            200..=299 => 4,
                            _ => 5,
                        }] += n;
                    }
                }
                (v.trim, bins)
            })
            .collect();
        length_heat(
            &mut out,
            &Frame {
                x: 337.,
                w: 177.,
                ..frame
            },
            &lengths,
        );
        let measured: Vec<_> = points
            .iter()
            .map(|p| {
                let c = &r.conditions[p.condition].counts;
                (
                    u64::from(p.trim),
                    c.methylated,
                    c.methylated + c.unmethylated,
                )
            })
            .collect();
        let label = match r.molecule_grouping {
            MoleculeGroupingPolicy::Coordinate => "Molecule",
            MoleculeGroupingPolicy::None => "Fragment",
        };
        let plot = Frame {
            x: 614.,
            w: 190.,
            ..frame
        };
        let ymax = measured
            .iter()
            .map(|&(_, _, n)| n)
            .max()
            .unwrap_or(0)
            .max(1);
        plot.label(&mut out, &format!("{label} CpG calls (M+U)"));
        plot.axes(&mut out, range.0, range.1, "0", &ymax.to_string());
        plot.points(
            &mut out,
            measured.iter().map(|&(t, _, n)| (t, n as f64)),
            range,
            ymax as f64,
            BLUE,
        );
        let plot = Frame {
            x: 909.,
            w: 190.,
            ..frame
        };
        plot.label(&mut out, &format!("{label} CpG methylated (%)"));
        plot.axes(&mut out, range.0, range.1, "0", "100");
        plot.points(
            &mut out,
            measured
                .iter()
                .filter(|&&(_, _, n)| n > 0)
                .map(|&(t, m, n)| (t, 100. * m as f64 / n as f64)),
            range,
            100.,
            BLUE,
        );
        for x in [614, 909] {
            write!(
                out,
                r#"<text x="{x}" y="{}" font-size="11">trim (bp)</text>"#,
                y + 118.
            )
            .unwrap();
        }
    }
    write!(out,r#"<text x="24" y="{}"><tspan fill="{BLUE}">● gained</tspan>  <tspan fill="{ORANGE}">● lost</tspan>  <tspan fill="{GREEN}">● moved</tspan> • Placement changes compared with 0 bp trim, where measured.</text><text x="24" y="{}">CpG panels show measured lengths only; zero CpG calls means no rate point. Unresolved fragment lengths are in the source tables.</text></g></svg>"#,height-36,height-15).unwrap();
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::workflow::calibrate::diagnostics::{DiagnosticCounts, DiagnosticCycle};

    #[test]
    fn diagnostic_count_axes_keep_small_contexts_visible() {
        let cycle = |bp, cg, chh| DiagnosticCycle {
            mate: "R1",
            end: "5p",
            bp,
            methylation: [cg, [0, 0], chh],
            ..Default::default()
        };
        let p = PlacementRow {
            trim: [0; 4],
            diagnostics: DiagnosticCounts {
                cycles: vec![
                    cycle(1, [2136, 6408], [33460, 100380]),
                    cycle(2, [3204, 1068], [50190, 16730]),
                    cycle(3, [0, 0], [0, 0]),
                ],
                ..Default::default()
            },
        };

        let svg = diagnostic(&p, true);
        assert!(svg.contains("CpG max n = 8544"));
        assert!(svg.contains("CHG max n = 0"));
        assert!(svg.contains(r##"y="736" fill="#297252" font-weight="bold">CHH max n = 133840"##));
        // Leave more than a text line between the last x tick and the legend,
        // and keep all footer lines inside the view box.
        assert!(svg.contains(r#"y="713" font-size="11" text-anchor="end">3<"#));
        assert!(svg.contains(r#"viewBox="0 0 900 820""#));
        assert!(svg.contains(r#"y="802" font-size="13">Compare lower-panel"#));
        assert!(svg.contains("scaled independently from 0 to each context's labelled maximum"));
        assert!(!svg.contains(r##"stroke="#a64723""##));
        // At >15× different maxima, the count curves still occupy the full
        // height and CpG is drawn last. The third position, with n=0, is absent.
        let count = |color| {
            format!(r#"<path d="M61.00 221.00L238.50 241.50" fill="none" stroke="{color}""#)
        };
        assert!(svg.find(&count(GREEN)).unwrap() < svg.find(&count(BLUE)).unwrap());
        // The upper axis still represents 25% and 75% in absolute units.
        assert!(
            svg.contains(r##"<path d="M61.00 164.50L238.50 121.50" fill="none" stroke="#10658c""##)
        );
    }
}
