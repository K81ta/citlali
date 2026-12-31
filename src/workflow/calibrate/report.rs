//! Publication and browser views of calibration results. All fractions derive from the source counts.
use std::fmt;
use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use super::calls::CallDifference;
use super::diagnostics::{DiagnosticCounts, PlacementDelta};
use super::plan::{Condition, TrimPoint};
use super::Counts;
use crate::fragment_record::{End3p, MoleculeGroupingPolicy};
use crate::report::{escape_html, web};

const AXIS_KEYS: [&str; 4] = ["r1-5p", "r2-5p", "r1-3p", "r2-3p"];

#[derive(serde::Serialize)]
pub(super) struct Report<'a> {
    pub directionality: &'static str,
    pub adapter_mode: crate::fragment_record::SelectionMode,
    pub adapter_kit: Option<crate::fragment_record::AdapterKit>,
    pub paired: bool,
    pub end_3p: End3p,
    pub molecule_grouping: MoleculeGroupingPolicy,
    pub reference: String,
    pub requested_pairs: u64,
    pub actual_pairs: u64,
    pub prefix_id: String,
    pub conditions: Vec<ConditionRow<'a>>,
    pub sweep: Vec<TrimPoint>,
    pub placements: Vec<PlacementRow>,
    pub comparisons: Vec<Comparison>,
}
impl Report<'_> {
    fn units(&self) -> &'static str {
        if self.paired {
            "pairs"
        } else {
            "reads"
        }
    }
    fn unit_header(&self, paired_header: &str) -> String {
        if self.paired {
            paired_header.to_owned()
        } else {
            paired_header.replace("pairs", "reads")
        }
    }
}
pub(super) struct ConditionRow<'a> {
    pub common: &'a [String],
    pub paired: bool,
    pub setting: Condition,
    pub placement: usize,
    pub names: Vec<String>,
    pub counts: Counts,
}
#[derive(serde::Serialize)]
pub(super) struct PlacementRow {
    pub trim: [u32; 4],
    pub diagnostics: DiagnosticCounts,
}
#[derive(serde::Serialize)]
pub(super) struct Comparison {
    pub from: usize,
    pub to: usize,
    pub axis: Option<usize>,
    pub kind: &'static str,
    pub placement: Option<PlacementDelta>,
    pub molecular: CallDifference,
}
fn file(root: &Path, name: &str) -> std::io::Result<BufWriter<File>> {
    File::create_new(root.join(name)).map(BufWriter::new)
}
fn table(
    root: &Path,
    name: &str,
    header: &str,
    rows: impl FnOnce(&mut BufWriter<File>) -> std::io::Result<()>,
) -> std::io::Result<()> {
    let mut out = file(root, name)?;
    writeln!(out, "{header}")?;
    rows(&mut out)?;
    out.flush()?;
    out.get_ref().sync_all()
}
fn text_json<T: serde::Serialize + ?Sized>(s: &T) -> String {
    serde_json::to_string(s).expect("calibration report fields are strings and integers")
}
// The common command is borrowed once. Expand only the current row's
// four end settings, using the same representation for TSV and script data.
struct Arguments<'a>(&'a ConditionRow<'a>);
impl serde::Serialize for Arguments<'_> {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let local = self.0.setting.native_args(self.0.paired);
        serializer.collect_seq(self.0.common.iter().chain(&local))
    }
}
impl serde::Serialize for ConditionRow<'_> {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        use serde::ser::SerializeStruct;
        let mut row = serializer.serialize_struct("ConditionRow", 5)?;
        row.serialize_field("run_argv", &Arguments(self))?;
        row.serialize_field("setting", &self.setting)?;
        row.serialize_field("placement", &self.placement)?;
        row.serialize_field("names", &self.names)?;
        row.serialize_field("counts", &self.counts)?;
        row.end()
    }
}
fn end_values(k: [u32; 4]) -> String {
    format!("{}\t{}\t{}\t{}", k[0], k[1], k[2], k[3])
}
pub(super) fn write(root: &Path, r: &Report) -> Result<(), String> {
    write_files(root, r).map_err(|e| format!("write calibration report: {e}"))
}
fn write_files(root: &Path, r: &Report) -> std::io::Result<()> {
    table(root, "calibrate-metadata.tsv", "key\tvalue_json", |w| {
        for (key, value) in [
            ("citlali_version", text_json(env!("CARGO_PKG_VERSION"))),
            ("directionality", text_json(r.directionality)),
            ("adapter_kit", text_json(&r.adapter_kit)),
            ("reference_id", text_json(&r.reference)),
            (
                if r.paired {
                    "prefix_requested_pairs"
                } else {
                    "prefix_requested_reads"
                },
                r.requested_pairs.to_string(),
            ),
            (
                if r.paired {
                    "prefix_observed_pairs"
                } else {
                    "prefix_observed_reads"
                },
                r.actual_pairs.to_string(),
            ),
            ("prefix_id", text_json(&r.prefix_id)),
            (
                "input_selection",
                text_json(if r.paired {
                    "first consecutive paired FASTQ records"
                } else {
                    "first consecutive single-end FASTQ records"
                }),
            ),
            ("unique_placements", r.placements.len().to_string()),
            ("unique_conditions", r.conditions.len().to_string()),
            ("molecule_grouping", text_json(&r.molecule_grouping)),
            ("end_3p", text_json(&r.end_3p)),
        ] {
            writeln!(w, "{key}\t{value}")?;
        }
        Ok(())
    })?;
    table(root,"calibrate.tsv",&r.unit_header("condition\tplacement\tnames_json\ttrim_r1_5p\ttrim_r2_5p\ttrim_r1_3p\ttrim_r2_3p\tignore_r1_5p\tignore_r2_5p\tignore_r1_3p\tignore_r2_3p\tmapped_pairs\tcpg_m\tcpg_u\tcpg_no_call\tcpg_sites\trun_argv_json"),|w|{
        for (id, c) in r.conditions.iter().enumerate() {
            let n = &c.counts;
            write!(w, "{id}\t{}\t", c.placement)?;
            serde_json::to_writer(&mut *w, &c.names)?;
            write!(w, "\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t", end_values(c.setting.trim),
                end_values(c.setting.ignore), r.placements[c.placement].diagnostics.mapped,
                n.methylated, n.unmethylated, n.no_calls, n.sites)?;
            serde_json::to_writer(&mut *w, &Arguments(c))?;
            writeln!(w)?;
        }
        Ok(())
    })?;
    if !r.sweep.is_empty() {
        table(
            root,
            "calibrate-sweep.tsv",
            "axis\ttrim_bp\tcondition",
            |w| {
                for s in &r.sweep {
                    writeln!(w, "{}\t{}\t{}", AXIS_KEYS[s.axis], s.trim, s.condition)?;
                }
                Ok(())
            },
        )?;
    }
    table(
        root, "calibrate-placements.tsv",
        &r.unit_header("placement\ttrim_r1_5p\ttrim_r2_5p\ttrim_r1_3p\ttrim_r2_3p\tpairs\tmapped\tunmapped\tno_template_reads\tot\tctot\tctob\tob\tunclassified"),
        |w| {
            for (i, p) in r.placements.iter().enumerate() {
                let d = &p.diagnostics;
                let s = d.bisulfite_strands;
                writeln!(w, "{i}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", end_values(p.trim), d.pairs, d.mapped, d.unmapped, d.no_template_reads, s.ot, s.ctot, s.ctob, s.ob, s.unclassified)?;
            }
            Ok(())
        },
    )?;
    table(root,"calibrate-cycles.tsv","placement\tmate\tend\tdistance_bp\tcpg_m\tcpg_u\tcpg_called\tcompared\tnonconversion_mismatches\tclip_eligible\tclipped\traw_bases\tbase_a\tbase_c\tbase_g\tbase_t\tbase_other\tq_sum\tchg_m\tchg_u\tchg_called\tchh_m\tchh_u\tchh_called",|w|{
        for (i,p) in r.placements.iter().enumerate(){for c in &p.diagnostics.cycles{
            let [[cm,cu], [gm,gu], [hm,hu]] = c.methylation;
            writeln!(w,"{i}\t{}\t{}\t{}\t{cm}\t{cu}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{gm}\t{gu}\t{}\t{hm}\t{hu}\t{}",c.mate,c.end,c.bp,cm+cu,c.compared,c.mismatches,c.clip_eligible,c.clipped,c.raw_bases,c.bases[0],c.bases[1],c.bases[2],c.bases[3],c.bases[4],c.phred_sum,gm+gu,hm+hu)?;
        }}
        Ok(())
    })?;
    table(
        root,
        "calibrate-distributions.tsv",
        "placement\tmeasure\tcategory_json\tcount",
        |w| {
            for (i, p) in r.placements.iter().enumerate() {
                let d = &p.diagnostics;
                for row in d.lengths.rows() {
                    let (category, n) = row.map_err(std::io::Error::other)?;
                    writeln!(
                        w,
                        "{i}\tmapped_fragment_length_bp\t{}\t{n}",
                        text_json(&category)
                    )?;
                }
                for (category, n) in &d.boundary_support {
                    writeln!(w, "{i}\tboundary_support\t{}\t{n}", text_json(category))?;
                }
                for (category, n) in &d.contigs {
                    write!(w, "{i}\tcontig\t")?;
                    serde_json::to_writer(&mut *w, category)?;
                    writeln!(w, "\t{n}")?;
                }
            }
            Ok(())
        },
    )?;
    if !r.comparisons.is_empty() {
        let core="from_condition\tto_condition\taxis\tkind\tdelta_m\tdelta_u\tdelta_no_call\tdelta_sites\tgained_pairs\tlost_pairs\tmoved_pairs\tsame_anchor\tmixed_anchor\tunresolved\ttopology_changed\tboundary_changed_r1\tboundary_changed_r2\tmatched_groups\tleft_unmatched_groups\tright_unmatched_groups";
        let mut header = r.unit_header(core);
        for a in ["m", "u", "n"] {
            for b in ["m", "u", "n"] {
                write!(header, "\t{a}_to_{b}").unwrap();
            }
        }
        for field in ["lost", "gained", "left_unmatched", "right_unmatched"] {
            for call in ["m", "u", "n"] {
                write!(header, "\t{field}_{call}").unwrap();
            }
        }
        table(root, "calibrate-changes.tsv", &header, |w| {
            for c in &r.comparisons {
                let a = &r.conditions[c.from].counts;
                let b = &r.conditions[c.to].counts;
                let d = &c.molecular;
                write!(
                    w,
                    "{}\t{}\t{}\t{}",
                    c.from,
                    c.to,
                    c.axis.map_or("case", |i| AXIS_KEYS[i]),
                    c.kind
                )?;
                for delta in [
                    i128::from(b.methylated) - i128::from(a.methylated),
                    i128::from(b.unmethylated) - i128::from(a.unmethylated),
                    i128::from(b.no_calls) - i128::from(a.no_calls),
                    i128::from(b.sites) - i128::from(a.sites),
                ] {
                    write!(w, "\t{delta}")?;
                }
                if let Some(p) = &c.placement {
                    for n in [
                        p.gained,
                        p.lost,
                        p.moved,
                        p.same_anchor,
                        p.mixed_anchor,
                        p.unresolved,
                        p.topology_changed,
                        p.boundary_changed[0],
                        p.boundary_changed[1],
                    ] {
                        write!(w, "\t{n}")?;
                    }
                } else {
                    // Same placement reused: change counts are exactly zero. No
                    // pair-anchor classification was rerun against itself.
                    write!(w, "\t0\t0\t0\t\t\t\t0\t0\t0")?;
                }
                for n in [
                    d.matched_groups,
                    d.left_unmatched_groups,
                    d.right_unmatched_groups,
                ] {
                    write!(w, "\t{n}")?;
                }
                for values in d.transitions.iter().chain([
                    &d.lost_sites,
                    &d.gained_sites,
                    &d.left_unmatched_sites,
                    &d.right_unmatched_sites,
                ]) {
                    for count in values {
                        write!(w, "\t{count}")?;
                    }
                }
                writeln!(w)?;
            }
            Ok(())
        })?;
    }
    let mut out = file(root, "calibrate.html")?;
    write_html(&mut out, r)?;
    out.flush()?;
    out.get_ref().sync_all()
}

#[cfg(test)]
fn render(r: &Report) -> String {
    let mut bytes = Vec::new();
    write_html(&mut bytes, r).unwrap();
    String::from_utf8(bytes).unwrap()
}

fn write_html(out: &mut impl Write, r: &Report) -> std::io::Result<()> {
    web::write(
        out,
        TITLE,
        Body(r),
        r,
        concat!(
            include_str!("../../report/web/strands.js"),
            include_str!("report/calibrate.js")
        ),
    )
}

const TITLE: &str = "Methylation end calibration";
struct Setting<'a>(usize, &'a [String]);
impl fmt::Display for Setting<'_> {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(out, "C{}", self.0)?;
        for name in self.1 {
            write!(out, " · {}", escape_html(name))?;
        }
        Ok(())
    }
}

struct Body<'a>(&'a Report<'a>);
impl fmt::Display for Body<'_> {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        write_body(out, self.0)
    }
}

fn write_body(out: &mut fmt::Formatter<'_>, r: &Report) -> fmt::Result {
    use web::count;
    let layout = if r.paired { "Paired-end" } else { "Single-end" };
    let grouping = match r.molecule_grouping {
        MoleculeGroupingPolicy::Coordinate => "By fragment coordinates",
        MoleculeGroupingPolicy::None => "Off (fragments counted separately)",
    };
    let adapters = web::adapter_label(web::kit(r.adapter_kit, r.adapter_mode));
    let direction = if r.directionality == "pbat" {
        "PBAT"
    } else {
        r.directionality
    };
    let unit = match (r.paired, r.actual_pairs) {
        (true, 1) => "read pair",
        (false, 1) => "read",
        (true, _) => "read pairs",
        (false, _) => "reads",
    };
    let quantity = |n: usize, label: &str| {
        let suffix = if n == 1 { "" } else { "s" };
        format!("{} {label}{suffix}", count(n as u64))
    };
    let lengths = |[a, b, c, d]: [u32; 4]| {
        if r.paired {
            format!("{a},{b} / {c},{d}")
        } else {
            format!("{a} / {c}")
        }
    };
    write!(
        out,
        r#"<header id="overview" data-nav="Overview"><h1>{TITLE}</h1>
<p class="meta">{direction} · {layout} · {adapters} · first {} {unit} · {}, {} · CITLALI {}</p></header>
<section class="interactive" id="diagnostics" data-nav="Read ends"><div class="head"><h2>Read ends</h2></div></section>
<section id="settings" data-nav="Measured settings"><h2>Measured settings</h2><p class="note"></p>"#,
        count(r.actual_pairs),
        quantity(r.conditions.len(), "setting"),
        quantity(r.placements.len(), "placement"),
        env!("CARGO_PKG_VERSION")
    )?;
    let rows = r.conditions.iter().enumerate().map(|(i, c)| {
        let calls = c.counts.methylated + c.counts.unmethylated;
        (
            Setting(i, &c.names),
            [
                lengths(c.setting.trim),
                lengths(c.setting.ignore),
                count(r.placements[c.placement].diagnostics.mapped),
                count(calls),
                web::percent(c.counts.methylated, calls, 2),
            ],
        )
    });
    web::number_rows(
        out,
        &[
            "Setting",
            "Trim 5′ / 3′",
            "Ignore 5′ / 3′",
            "Mapped",
            "CpG calls",
            "Methylation",
        ],
        rows,
    )?;
    out.write_str(r#"</section><section class="interactive" id="compare" data-nav="Comparison"><div class="head"><h2>Comparison</h2></div></section>"#)?;
    if r.comparisons.iter().any(|c| c.axis.is_some()) {
        out.write_str(r#"<section class="interactive" id="effect" data-nav="Trimming"><div class="head"><h2>Effect of trimming</h2></div></section>"#)?;
    }
    out.write_str(r#"<section id="placements" data-nav="Placements"><h2>Placements</h2>"#)?;
    let rows = r.placements.iter().enumerate().map(|(i, p)| {
        let d = &p.diagnostics;
        let s = d.bisulfite_strands;
        (
            format!("P{i}"),
            [
                lengths(p.trim),
                count(d.mapped),
                count(d.unmapped),
                count(s.ot),
                count(s.ctot),
                count(s.ctob),
                count(s.ob),
                count(s.unclassified),
            ],
        )
    });
    web::number_rows(
        out,
        &[
            "Placement",
            "Trim 5′ / 3′",
            "Mapped",
            "Unmapped",
            "OT",
            "CTOT",
            "CTOB",
            "OB",
            "Unclassified",
        ],
        rows,
    )?;
    out.write_str(r#"</section><section id="files" data-nav="Files and settings"><h2>Files and settings</h2><div class="pair"><div><h3>Files</h3>"#)?;
    let mut html = String::new();
    let files: Vec<_> = [
        ("Measured settings", Some("calibrate.tsv")),
        ("Metadata", Some("calibrate-metadata.tsv")),
        ("Placements", Some("calibrate-placements.tsv")),
        ("Read ends", Some("calibrate-cycles.tsv")),
        ("Distributions", Some("calibrate-distributions.tsv")),
        (
            "Trimming",
            (!r.sweep.is_empty()).then_some("calibrate-sweep.tsv"),
        ),
        (
            "Changes",
            (!r.comparisons.is_empty()).then_some("calibrate-changes.tsv"),
        ),
    ]
    .into_iter()
    .filter_map(|(label, file)| {
        let file = file?;
        Some((
            label.to_owned(),
            format!(r#"<a href="{file}"><code>{file}</code></a>"#),
        ))
    })
    .collect();
    web::table(&mut html, &files);
    html.push_str("</div><div><h3>Settings</h3>");
    web::table(
        &mut html,
        &[
            (format!("Requested {}", r.units()), count(r.requested_pairs)),
            (
                "3′ lengths count from".into(),
                crate::report::three_prime_start(r.end_3p).into(),
            ),
            ("Duplicate grouping".into(), grouping.into()),
            (
                "Reference".into(),
                format!("<code>{}</code>", escape_html(&r.reference)),
            ),
            (
                "FASTQ prefix".into(),
                format!("<code>{}</code>", escape_html(&r.prefix_id)),
            ),
        ],
    );
    html.push_str("</div></div></section>");
    out.write_str(&html)
}

#[cfg(test)]
mod tests {
    use super::super::diagnostics::{DiagnosticCycle, FragmentLengths};
    use super::*;

    #[test]
    fn long_quoted_alias_is_escaped_in_place_and_propagates_write_errors() {
        struct Sink(usize);
        impl fmt::Write for Sink {
            fn write_str(&mut self, s: &str) -> fmt::Result {
                // No complete escaped copy should reach this sink.
                assert!(s.len() <= 6);
                self.0 = self.0.checked_sub(s.len()).ok_or(fmt::Error)?;
                Ok(())
            }
        }
        let names = ["\"".repeat(128 * 1024)];
        let size = "C0 · ".len() + names[0].len() * "&quot;".len();
        let mut exact = Sink(size);
        write!(exact, "{}", Setting(0, &names)).unwrap();
        assert_eq!(exact.0, 0);
        assert!(write!(Sink(size - 1), "{}", Setting(0, &names)).is_err());
        assert_eq!(
            Setting(2, &["α<&'\">β".into()]).to_string(),
            "C2 · α&lt;&amp;&#39;&quot;&gt;β"
        );
    }

    #[test]
    fn source_counts_and_offline_figures_share_measured_values() {
        let cases = vec!["</script><test>".to_owned()];
        let common = ["citlali".into(), "run".into(), "meth".into()];
        let mk = |t: u32, m, u, names| ConditionRow {
            common: &common,
            paired: true,
            setting: Condition {
                trim: [t, 0, 0, 0],
                ignore: [0; 4],
            },
            placement: if t == 0 { 0 } else { 1 },
            names,
            counts: Counts {
                methylated: m,
                unmethylated: u,
                no_calls: 0,
                sites: 1,
            },
        };
        let placement = |k, m, u| PlacementRow {
            trim: [k, 0, 0, 0],
            diagnostics: DiagnosticCounts {
                mapped: 2,
                pairs: 3,
                unmapped: 1,
                lengths: FragmentLengths {
                    known: {
                        let (_tmp, config, capacity, tracker) = crate::report::qc::test_config();
                        let mut lengths =
                            crate::report::qc::GroupSizes::new(&config, &capacity, &tracker)
                                .unwrap();
                        for length in [1000, 100, 100, 48, 48, 48] {
                            lengths.add(length).unwrap();
                        }
                        lengths.finish().unwrap()
                    },
                    separated: 4,
                    unresolved: 5,
                },
                cycles: vec![
                    DiagnosticCycle {
                        mate: "R1",
                        end: "read-through-3p",
                        bp: 1,
                        methylation: [[m, u], [0, 0], [0, 0]],
                        ..Default::default()
                    },
                    DiagnosticCycle {
                        mate: "R2",
                        end: "ordinary-3p",
                        bp: 1,
                        ..Default::default()
                    },
                ],
                ..Default::default()
            },
        };
        let mut r = Report {
            directionality: "directional",
            adapter_mode: crate::fragment_record::SelectionMode::None,
            adapter_kit: None,
            paired: true,
            end_3p: End3p::Read,
            molecule_grouping: MoleculeGroupingPolicy::Coordinate,
            reference: "ref&test".into(),
            requested_pairs: 4,
            actual_pairs: 3,
            prefix_id: "00".repeat(32),
            conditions: vec![mk(0, 1, 3, cases), mk(2, 3, 1, vec![])],
            placements: vec![placement(0, 1, 3), placement(2, 3, 1)],
            sweep: vec![
                TrimPoint {
                    axis: 0,
                    trim: 0,
                    condition: 0,
                },
                TrimPoint {
                    axis: 0,
                    trim: 2,
                    condition: 1,
                },
            ],
            comparisons: vec![Comparison {
                from: 0,
                to: 1,
                axis: Some(0),
                kind: "from_zero",
                placement: Some(PlacementDelta {
                    gained: 1,
                    lost: 1,
                    ..Default::default()
                }),
                molecular: CallDifference {
                    transitions: [[0, 0, 0], [1, 0, 0], [0, 0, 0]],
                    ..Default::default()
                },
            }],
        };
        let dir = tempfile::tempdir().unwrap();
        write(dir.path(), &r).unwrap();
        let read = |name| std::fs::read_to_string(dir.path().join(name)).unwrap();
        let rows = read("calibrate.tsv");
        let columns = |s: &str| s.split('\t').count();
        assert!(rows
            .lines()
            .all(|l| columns(l) == columns(rows.lines().next().unwrap())));
        let raw = read("calibrate-cycles.tsv");
        assert!(raw.contains("0\tR1\tread-through-3p\t1\t1\t3\t4\t"));
        let distributions = read("calibrate-distributions.tsv");
        assert_eq!(
            distributions
                .lines()
                .filter_map(|line| line.strip_prefix("0\tmapped_fragment_length_bp\t"))
                .collect::<Vec<_>>(),
            [
                "\"48\"\t3",
                "\"100\"\t2",
                "\"1000\"\t1",
                "\"separated\"\t4",
                "\"unresolved\"\t5"
            ]
        );
        let diffs = read("calibrate-changes.tsv");
        let mut diff_lines = diffs.lines();
        let head = diff_lines.next().unwrap().split('\t').collect::<Vec<_>>();
        let values = diff_lines.next().unwrap().split('\t').collect::<Vec<_>>();
        assert_eq!(head.len(), values.len());
        assert_eq!(
            values[head.iter().position(|n| *n == "u_to_m").unwrap()],
            "1"
        );
        assert_eq!(
            values[head.iter().position(|n| *n == "delta_m").unwrap()],
            "2"
        );
        let meta = read("calibrate-metadata.tsv");
        assert!(meta.contains("molecule_grouping\t\"coordinate\"\n"));
        let html = read("calibrate.html");
        assert_eq!(html, render(&r));
        assert!(!html.contains("</script><test>"));
        let data = web::check_document(&html);
        assert_eq!(data["conditions"][0]["names"][0], "</script><test>");
        for (i, line) in rows.lines().skip(1).enumerate() {
            let cells: Vec<_> = line.split('\t').collect();
            for (index, field) in [(2, "names"), (cells.len() - 1, "run_argv")] {
                let value: serde_json::Value = serde_json::from_str(cells[index]).unwrap();
                assert_eq!(value, data["conditions"][i][field]);
            }
        }
        assert_eq!(
            data["placements"][0]["diagnostics"]["cycles"][0]["methylation"][0][1],
            3
        );
        assert_eq!(data["comparisons"][0]["molecular"]["transitions"][1][0], 1);
        assert!(html.contains("Effect of trimming"));
        assert!(!dir.path().join("calibrate-diagnostic.svg").exists());
        assert!(!dir.path().join("calibrate-comparison.svg").exists());
        r.molecule_grouping = MoleculeGroupingPolicy::None;
        assert!(render(&r).contains("Off (fragments counted separately)"));
    }
}
