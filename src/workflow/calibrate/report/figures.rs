//! Vector figures from the same integer counts written to the source tables.
use std::collections::{BTreeMap, BTreeSet};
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
struct Heat<'a> {
    title: &'a str,
    xs: &'a [u32],
    ys: &'a [u32],
    row_labels: Option<&'a [&'a str]>,
    values: BTreeMap<(u32, u32), f64>,
    ceiling: f64,
    unit: &'a str,
}
impl Heat<'_> {
    fn draw(&self, out: &mut String, frame: &Frame) {
        frame.label(out, self.title);
        if self.xs.is_empty() || self.ys.is_empty() {
            return;
        }
        let nx = self.xs.len() as f64;
        let ny = self.ys.len() as f64;
        let (cw, ch) = (frame.w / nx, frame.h / ny);
        write!(
            out,
            r##"<rect x="{}" y="{}" width="{}" height="{}" fill="white" stroke="#88999d"/>"##,
            frame.x, frame.y, frame.w, frame.h
        )
        .unwrap();
        for (col, &k) in self.xs.iter().enumerate() {
            for (row, &i) in self.ys.iter().enumerate() {
                let Some(&value) = self.values.get(&(k, i)) else {
                    continue;
                };
                let x = frame.x + col as f64 * cw;
                let y = frame.y + (self.ys.len() - 1 - row) as f64 * ch;
                let paint = swatch(value, self.ceiling);
                write!(out,r#"<rect x="{x:.2}" y="{y:.2}" width="{cw:.2}" height="{ch:.2}" fill="{paint}"><title>trim {k}; {}: {value:.2}{}</title></rect>"#,self.row_labels.map_or_else(||format!("ignore {i}"),|l|l[row].to_string()),self.unit).unwrap();
            }
        }
        for (i, x) in self.xs.iter().enumerate() {
            if nx > 6. && i != 0 && i + 1 != self.xs.len() {
                continue;
            }
            write!(
                out,
                r#"<text x="{:.2}" y="{}" font-size="10" text-anchor="middle">{x}</text>"#,
                frame.x + (i as f64 + 0.5) * cw,
                frame.y + frame.h + 13.
            )
            .unwrap();
        }
        for (i, y) in self.ys.iter().enumerate() {
            if self.row_labels.is_none() && ny > 5. && i != 0 && i + 1 != self.ys.len() {
                continue;
            }
            let text = self
                .row_labels
                .map_or_else(|| y.to_string(), |labels| labels[i].to_owned());
            write!(
                out,
                r#"<text x="{}" y="{:.2}" font-size="10" text-anchor="end">{text}</text>"#,
                frame.x - 3.,
                frame.y + (ny - i as f64 - 0.5) * ch + 3.
            )
            .unwrap();
        }
        write!(
            out,
            r#"<text x="{}" y="{}" font-size="11">trim (bp); color: 0–{:.0}{}</text>"#,
            frame.x,
            frame.y + frame.h + 28.,
            self.ceiling,
            self.unit
        )
        .unwrap();
    }
}
pub(super) fn comparison(r: &Report) -> String {
    let axes: Vec<_> = (0..4)
        .filter(|&a| r.sweep.iter().any(|s| s.axis == a))
        .collect();
    let h = 135 + axes.len() * 195;
    let mut out = svg(
        1150,
        h,
        "B. Placement and molecular quantification",
        &format!(
            "{} input {}. {}{}",
            r.actual_pairs,
            r.units(),
            if axes.is_empty() {
                "No range sweep requested. See the measured settings for individual results."
            } else {
                "Gains, losses and moves are measured against the same series at trim=0."
            },
            if r.molecule_grouping == MoleculeGroupingPolicy::None {
                " Duplicate grouping off."
            } else {
                ""
            }
        ),
    );
    for (row, &axis) in axes.iter().enumerate() {
        let s: Vec<_> = r.sweep.iter().filter(|s| s.axis == axis).collect();
        let xs: Vec<_> = s
            .iter()
            .map(|v| v.trim)
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        let ys: Vec<_> = s
            .iter()
            .map(|v| v.ignore)
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        let range = (u64::from(xs[0]), u64::from(*xs.last().unwrap()));
        let y = 112. + 195. * row as f64;
        write!(
            out,
            r#"<text x="22" y="{}" font-weight="bold" font-size="16">{}</text>"#,
            y - 33.,
            AXES[axis]
        )
        .unwrap();
        let fixed = r.conditions[s[0].condition].setting;
        let fixed_values = |vals: [u32; 4]| {
            vals.into_iter()
                .enumerate()
                .filter(|(end, _)| r.paired || end.is_multiple_of(2))
                .map(|(end, n)| {
                    if end == axis {
                        "·".into()
                    } else {
                        n.to_string()
                    }
                })
                .collect::<Vec<_>>()
                .join(",")
        };
        write!(out,r#"<text x="105" y="{}" font-size="12">Other ends fixed • trim [{}]; ignore [{}] • order: {}</text>"#,y-33.,fixed_values(fixed.trim),fixed_values(fixed.ignore),if r.paired {"R1 5′, R2 5′, R1 3′, R2 3′"} else {"R1 5′, R1 3′"}).unwrap();
        let mut changes = BTreeMap::new();
        if xs.contains(&0) {
            changes.insert(0, [0, 0, 0]);
        }
        for c in &r.comparisons {
            if c.axis == Some(axis)
                && c.along == "trim"
                && c.kind == "from_zero"
                && let Some(d) = &c.placement
            {
                changes.insert(
                    r.conditions[c.to].setting.trim[axis],
                    [d.gained, d.lost, d.moved],
                );
            }
        }
        let p = Frame {
            x: 59.,
            y,
            w: 180.,
            h: 90.,
        };
        let ymax = changes
            .values()
            .flatten()
            .copied()
            .max()
            .unwrap_or(0)
            .max(1);
        p.label(&mut out, "Pairs vs 0 bp trim");
        p.axes(&mut out, range.0, range.1, "0", &ymax.to_string());
        for (idx, color) in [BLUE, ORANGE, GREEN].into_iter().enumerate() {
            p.points(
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
        let mut lengths = BTreeMap::new();
        for v in &s {
            let key = r.conditions[v.condition].placement;
            if lengths.contains_key(&(v.trim, 0)) {
                continue;
            }
            let mut bins = [0u64; 6];
            for (k, n) in &r.placements[key].diagnostics.lengths {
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
            for (idx, value) in bins.into_iter().enumerate() {
                lengths.insert((v.trim, idx as u32), value as f64);
            }
        }
        let labels = ["&lt;50", "50–99", "100–149", "150–199", "200–299", "≥300"];
        let ceiling = lengths.values().copied().fold(0., f64::max);
        Heat {
            title: if r.paired {
                "Mapped pairs by length (bp)"
            } else {
                "Known lengths (bp)"
            },
            xs: &xs,
            ys: &[0, 1, 2, 3, 4, 5],
            row_labels: Some(&labels),
            values: lengths,
            ceiling,
            unit: "",
        }
        .draw(
            &mut out,
            &Frame {
                x: 337.,
                w: 177.,
                ..p
            },
        );
        let mut retained = BTreeMap::new();
        let mut rates = BTreeMap::new();
        for v in s {
            let c = &r.conditions[v.condition].counts;
            let n = c.methylated + c.unmethylated;
            retained.insert((v.trim, v.ignore), n as f64);
            if n > 0 {
                rates.insert((v.trim, v.ignore), 100. * c.methylated as f64 / n as f64);
            }
        }
        let ceiling = retained.values().copied().fold(0., f64::max);
        Heat {
            title: "Molecule CpG calls (M+U)",
            xs: &xs,
            ys: &ys,
            row_labels: None,
            values: retained,
            ceiling,
            unit: "",
        }
        .draw(
            &mut out,
            &Frame {
                x: 603.,
                w: 190.,
                ..p
            },
        );
        Heat {
            title: "Molecule CpG methylated (%)",
            xs: &xs,
            ys: &ys,
            row_labels: None,
            values: rates,
            ceiling: 100.,
            unit: "%",
        }
        .draw(
            &mut out,
            &Frame {
                x: 897.,
                w: 190.,
                ..p
            },
        );
    }
    write!(out,r#"<text x="24" y="{}"><tspan fill="{BLUE}">● gained</tspan>  <tspan fill="{ORANGE}">● lost</tspan>  <tspan fill="{GREEN}">● moved</tspan>  • Heatmaps: light = 0; dark = panel maximum; white = unmeasured/undefined.</text><text x="24" y="{}">Molecule panels: rows = additional ignore (bp). Only measured levels are shown. Unresolved fragment lengths are tabulated separately.</text></g></svg>"#,h-36,h-15).unwrap();
    out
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
