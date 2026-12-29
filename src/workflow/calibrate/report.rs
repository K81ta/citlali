//! Publication and browser views of calibration results. All fractions derive from the source counts.
use std::fmt::{Display, Write as _};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

use super::calls::CallDifference;
use super::diagnostics::{DiagnosticCounts, PlacementDelta};
use super::plan::{Condition, TrimPoint};
use super::Counts;
use crate::fragment_record::{End3p, MoleculeGroupingPolicy};
use crate::report::escape_html as escape;

mod figures;

const AXES: [&str; 4] = ["R1 5′", "R2 5′", "R1 3′", "R2 3′"];
const AXIS_KEYS: [&str; 4] = ["r1-5p", "r2-5p", "r1-3p", "r2-3p"];

pub(super) struct Report {
    pub directionality: &'static str,
    pub adapter_kit: Option<crate::fragment_record::AdapterKit>,
    pub paired: bool,
    pub end_3p: End3p,
    pub molecule_grouping: MoleculeGroupingPolicy,
    pub reference: String,
    pub requested_pairs: u64,
    pub actual_pairs: u64,
    pub prefix_id: [u8; 32],
    pub argv: Vec<String>,
    pub conditions: Vec<ConditionRow>,
    pub sweep: Vec<TrimPoint>,
    pub placements: Vec<PlacementRow>,
    pub comparisons: Vec<Comparison>,
}
impl Report {
    fn units(&self) -> &'static str {
        if self.paired {
            "pairs"
        } else {
            "reads"
        }
    }
    fn end_labels(&self, v: [u32; 4]) -> String {
        if self.paired {
            format!("{},{} / {},{}", v[0], v[1], v[2], v[3])
        } else {
            format!("{} / {}", v[0], v[2])
        }
    }
    fn placement_label(&self, v: [u32; 4]) -> String {
        if self.paired {
            format!("5′ {},{} / 3′ {},{}", v[0], v[1], v[2], v[3])
        } else {
            format!("5′ {} / 3′ {}", v[0], v[2])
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
pub(super) struct ConditionRow {
    pub setting: Condition,
    pub placement: usize,
    pub names: Vec<String>,
    pub counts: Counts,
}
pub(super) struct PlacementRow {
    pub trim: [u32; 4],
    pub diagnostics: DiagnosticCounts,
}
pub(super) struct Comparison {
    pub from: usize,
    pub to: usize,
    pub axis: Option<usize>,
    pub kind: &'static str,
    pub placement: Option<PlacementDelta>,
    pub molecular: CallDifference,
}
fn file(root: &Path, name: &str) -> std::io::Result<BufWriter<File>> {
    File::create(root.join(name)).map(BufWriter::new)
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
    out.flush()
}
fn text_json<T: serde::Serialize + ?Sized>(s: &T) -> String {
    serde_json::to_string(s).expect("calibration report fields are strings and integers")
}
fn arguments(common: &[String], condition: &Condition, paired: bool) -> Vec<String> {
    let mut args = common.to_vec();
    args.extend(condition.native_args(paired));
    args
}
fn end_values(k: [u32; 4]) -> String {
    format!("{}\t{}\t{}\t{}", k[0], k[1], k[2], k[3])
}
pub(super) fn write(root: &Path, r: &Report) -> Result<(), String> {
    write_files(root, r).map_err(|e| format!("write calibration report: {e}"))
}
fn write_files(root: &Path, r: &Report) -> std::io::Result<()> {
    let prefix_id = crate::runtime::digest::hex_lower(&r.prefix_id);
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
            ("prefix_id", text_json(&prefix_id)),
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
        for (id,c) in r.conditions.iter().enumerate(){
            let n=&c.counts;
            writeln!(w,"{id}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",c.placement,text_json(&c.names),end_values(c.setting.trim),end_values(c.setting.ignore),r.placements[c.placement].diagnostics.mapped,n.methylated,n.unmethylated,n.no_calls,n.sites,text_json(&arguments(&r.argv,&c.setting,r.paired)))?;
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
                for (category, n) in d.lengths.rows() {
                    writeln!(
                        w,
                        "{i}\tmapped_fragment_length_bp\t{}\t{n}",
                        text_json(&category)
                    )?;
                }
                for (m, counts) in [
                    ("boundary_support", &d.boundary_support),
                    ("contig", &d.contigs),
                ] {
                    for (category, n) in counts {
                        writeln!(w, "{i}\t{m}\t{}\t{n}", text_json(category))?;
                    }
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
    let default = r
        .placements
        .iter()
        .position(|p| p.trim == [0; 4])
        .unwrap_or(0);
    let diag = figures::diagnostic(&r.placements[default], r.paired);
    let compare = figures::comparison(r);
    fs::write(root.join("calibrate-diagnostic.svg"), &diag)?;
    if let Some(svg) = &compare {
        fs::write(root.join("calibrate-comparison.svg"), svg)?;
    }
    write_html(
        root,
        r,
        default,
        &diag,
        compare.as_deref().unwrap_or_default(),
    )
}

fn percent(n: u64, d: u64) -> String {
    if d == 0 {
        return String::new();
    }
    format!("{:.2}", 100. * n as f64 / d as f64)
}
fn cells(values: impl IntoIterator<Item = impl Display>) -> String {
    let mut row = String::from("<tr>");
    for v in values {
        write!(row, "<td>{}</td>", escape(&v.to_string())).unwrap();
    }
    row.push_str("</tr>");
    row
}

fn write_html(
    root: &Path,
    r: &Report,
    default: usize,
    diag: &str,
    comparison: &str,
) -> std::io::Result<()> {
    let mut w = file(root, "calibrate.html")?;
    let units = r.units();
    let unit = if r.paired { "pair" } else { "read" };
    let grouping_label = match r.molecule_grouping {
        MoleculeGroupingPolicy::Coordinate => "By fragment coordinates",
        MoleculeGroupingPolicy::None => "Off (fragments counted separately)",
    };
    w.write_all(include_bytes!("report/head.html"))?;
    writeln!(w,"<p>CITLALI {} · reference <code>{}</code><br>First {} {} FASTQ records ({} requested) · {} distinct placements · {} quantified settings · 3′ lengths count from {} · duplicate grouping: {}.</p>",escape(env!("CARGO_PKG_VERSION")),escape(&r.reference),r.actual_pairs,if r.paired {"paired"} else {"single-end"},r.requested_pairs,r.placements.len(),r.conditions.len(),crate::report::three_prime_start(r.end_3p),grouping_label)?;
    writeln!(
        w,
        "<p>{} FASTQ prefix identifier: <code>{}</code></p>",
        if r.paired { "Paired" } else { "Single-end" },
        crate::runtime::digest::hex_lower(&r.prefix_id)
    )?;
    write!(w, "<h2>End profiles before additional ignore</h2>")?;
    if r.placements.len() > 1 {
        write!(w,"<p>Choose two placements to compare. Values come from the same input {units}. The two profiles can include different mapped fragments.</p><div class=\"controls\"><label>Placement A <select id=\"a\">")?;
        for (i, p) in r.placements.iter().enumerate() {
            write!(
                w,
                "<option value=\"{i}\" {}>P{i}: {}</option>",
                if i == default { "selected" } else { "" },
                r.placement_label(p.trim)
            )?;
        }
        write!(w, "</select></label><label>Compare with <select id=\"b\"><option value=\"\">None</option>")?;
        for (i, p) in r.placements.iter().enumerate() {
            write!(
                w,
                "<option value=\"{i}\">P{i}: {}</option>",
                r.placement_label(p.trim)
            )?;
        }
        writeln!(w,"</select></label><button type=\"button\" id=\"save\">Save A as SVG</button></div><div id=\"charts\"><div id=\"chart-a\">{diag}</div><div id=\"chart-b\" hidden></div></div>")?;
        for (i, p) in r.placements.iter().enumerate() {
            if i == default {
                writeln!(w, "<template id=\"plot-{i}\">{diag}</template>")?;
            } else {
                writeln!(
                    w,
                    "<template id=\"plot-{i}\">{}</template>",
                    figures::diagnostic(p, r.paired)
                )?;
            }
        }
    } else {
        writeln!(w, "<div id=\"chart-a\">{diag}</div>")?;
    }
    let settings_note = match r.molecule_grouping {
        MoleculeGroupingPolicy::Coordinate => "Counts are molecule–CpG calls after grouping. Sites count distinct callable CpGs. A blank percentage means M+U = 0.",
        MoleculeGroupingPolicy::None => "Counts are fragment–CpG calls without duplicate grouping (overlapping mates still contribute one call per fragment). Sites count distinct callable CpGs. A blank percentage means M+U = 0.",
    };
    let settings_filter = if r.conditions.len() > 1 {
        r#"<label>Filter by case, ID or setting <input id="filter" type="search"></label>"#
    } else {
        ""
    };
    writeln!(w,"<h2>Placement and quantification</h2>{comparison}<h3>Measured settings</h3><p>{settings_note}</p>{settings_filter}<div class=\"scroll\"><table id=\"settings\"><thead><tr><th>Setting</th><th>Names</th><th>Placement</th><th>Trim 5′/3′</th><th>Ignore 5′/3′</th><th>Mapped {units}</th><th>M</th><th>U</th><th>NoCall</th><th>CpG sites</th><th>M (%)</th><th>Production arguments (JSON argv)</th></tr></thead><tbody>")?;
    for (i, c) in r.conditions.iter().enumerate() {
        let n = &c.counts;
        writeln!(
            w,
            "{}",
            cells([
                format!("C{i}"),
                c.names.join("; "),
                format!("P{}", c.placement),
                r.end_labels(c.setting.trim),
                r.end_labels(c.setting.ignore),
                r.placements[c.placement].diagnostics.mapped.to_string(),
                n.methylated.to_string(),
                n.unmethylated.to_string(),
                n.no_calls.to_string(),
                n.sites.to_string(),
                percent(n.methylated, n.methylated + n.unmethylated),
                text_json(&arguments(&r.argv, &c.setting, r.paired))
            ])
        )?;
    }
    w.write_all(b"</tbody></table></div>")?;
    w.write_all(
        include_str!("report/details.html")
            .replace(
                "<!-- R2 option -->",
                if r.paired { "<option>R2</option>" } else { "" },
            )
            .as_bytes(),
    )?;
    for (i, p) in r.placements.iter().enumerate() {
        let d = &p.diagnostics;
        // Compact numeric arrays are decoded only for the currently selected placement.
        write!(w, "<script type=\"application/json\" id=\"cycles-{i}\">[")?;
        for (j, c) in d.cycles.iter().enumerate() {
            if j > 0 {
                w.write_all(b",")?;
            }
            serde_json::to_writer(
                &mut w,
                &(
                    c.mate,
                    c.end,
                    c.bp,
                    c.methylation,
                    c.compared,
                    c.mismatches,
                    c.clip_eligible,
                    c.clipped,
                    c.raw_bases,
                    c.bases,
                    c.phred_sum,
                ),
            )?;
        }
        write!(w,"]</script><template id=\"physical-{i}\"><p>{} mapped · {} unmapped · {} reads without a template interval.</p><table><thead><tr><th>Measure</th><th>Category</th><th>Count</th></tr></thead><tbody>",d.mapped,d.unmapped,d.no_template_reads)?;
        let rows = d
            .boundary_support
            .iter()
            .map(|(key, &n)| ("Boundary support", key.clone(), n))
            .chain(
                d.lengths
                    .rows()
                    .map(|(key, n)| ("Fragment length (bp)", key, n)),
            )
            .chain(d.contigs.iter().map(|(key, &n)| ("Contig", key.clone(), n)));
        for (label, key, n) in rows {
            writeln!(w, "{}", cells([label.to_owned(), key, n.to_string()]))?;
        }
        writeln!(w, "</tbody></table></template>")?;
    }
    if !r.comparisons.is_empty() {
        let comparisons_note = match r.molecule_grouping {
        MoleculeGroupingPolicy::Coordinate => format!(
            "For each measured comparison: {unit} placement changes; molecule calls at matching group/locus identities; unmatched groups separately. N = NoCall. Complete counts are available in <code>calibrate-changes.tsv</code>."
        ),
        MoleculeGroupingPolicy::None => format!(
            "For each measured comparison: {unit} placement changes; fragment calls at matching fragment/locus identities without duplicate grouping (overlapping mates still contribute one call per fragment); unmatched fragments separately. N = NoCall. Complete counts are available in <code>calibrate-changes.tsv</code>."
        ),
    };
        write!(w,"<section id=\"comparison-controls\"><h3>Matched-input comparisons</h3><p>{comparisons_note}</p><div class=\"controls\"><label>Ending setting <input id=\"to-id\" type=\"number\" min=\"0\" value=\"0\"></label></div><div class=\"scroll\"><table id=\"diffs\"><thead><tr><th>From</th><th>To</th><th>End or case</th><th>Comparison</th><th>Gained {units}</th><th>Lost {units}</th><th>Moved {units}</th><th>M→U / U→M</th><th>M/U→N / N→M/U</th><th>Sites gained / lost in matched groups</th><th>Unmatched groups (from/to)</th></tr></thead><tbody>")?;
        for c in &r.comparisons {
            let p = c.placement.as_ref();
            let d = &c.molecular;
            let trans = &d.transitions;
            writeln!(
                w,
                "{}",
                cells([
                    format!("C{}", c.from),
                    format!("C{}", c.to),
                    c.axis.map_or("case", |i| AXES[i]).to_owned(),
                    c.kind.to_owned(),
                    p.map_or(0, |p| p.gained).to_string(),
                    p.map_or(0, |p| p.lost).to_string(),
                    p.map_or(0, |p| p.moved).to_string(),
                    format!("{} / {}", trans[0][1], trans[1][0]),
                    format!(
                        "{} / {}",
                        trans[0][2] + trans[1][2],
                        trans[2][0] + trans[2][1]
                    ),
                    format!(
                        "{} / {}",
                        d.gained_sites.iter().sum::<u64>(),
                        d.lost_sites.iter().sum::<u64>()
                    ),
                    format!("{} / {}", d.left_unmatched_groups, d.right_unmatched_groups)
                ])
            )?;
        }
        w.write_all(b"</tbody></table></div></section>")?;
    }
    w.write_all(include_bytes!("report/interact.html"))?;
    w.flush()
}

#[cfg(test)]
mod tests {
    use super::super::diagnostics::{DiagnosticCycle, FragmentLengths};
    use super::*;

    #[test]
    fn source_counts_and_offline_figures_share_measured_values() {
        let cases = vec!["</script><test>".to_owned()];
        let mk = |t: u32, m, u, names| ConditionRow {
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
                    known: [(1000, 1), (100, 2), (48, 3)].into(),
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
            adapter_kit: None,
            paired: true,
            end_3p: End3p::Read,
            molecule_grouping: MoleculeGroupingPolicy::Coordinate,
            reference: "ref&test".into(),
            requested_pairs: 4,
            actual_pairs: 3,
            prefix_id: [0; 32],
            argv: vec!["citlali".into(), "run".into(), "meth".into()],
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
        let read = |name| fs::read_to_string(dir.path().join(name)).unwrap();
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
        assert!(html.contains("duplicate grouping: By fragment coordinates."));
        assert!(html.contains("Counts are molecule–CpG calls after grouping."));
        let row = |category| {
            html.find(&format!("<td>Fragment length (bp)</td><td>{category}</td>"))
                .unwrap()
        };
        assert!(["48", "100", "1000", "separated", "unresolved"]
            .map(row)
            .windows(2)
            .all(|pair| pair[0] < pair[1]));
        assert!(!html.contains("</script><test>"));
        assert!(html.contains("&lt;/script&gt;&lt;test&gt;"));
        assert!(html.contains(&read("calibrate-diagnostic.svg")));
        let comparison = read("calibrate-comparison.svg");
        assert!(html.contains(&comparison));
        assert!(!comparison.contains("Duplicate grouping off."));
        assert!(comparison.contains("Fixed ignore: 5′ 0,0; 3′ 0,0 bp (R1,R2)"));
        assert!(comparison.contains("Molecule CpG methylated (%)"));
        assert!(comparison.contains(r#"d="M909.00 179.50M1099.00 134.50""#));
        assert!(!html.contains("NaN"));
        assert_eq!(percent(0, 0), "");

        r.molecule_grouping = MoleculeGroupingPolicy::None;
        let off_dir = tempfile::tempdir().unwrap();
        write(off_dir.path(), &r).unwrap();
        let read_off = |name| fs::read_to_string(off_dir.path().join(name)).unwrap();
        assert!(read_off("calibrate-metadata.tsv").contains("molecule_grouping\t\"none\"\n"));
        let html_off = read_off("calibrate.html");
        assert!(html_off.contains("duplicate grouping: Off (fragments counted separately)."));
        assert!(html_off.contains("Counts are fragment–CpG calls without duplicate grouping"));
        assert!(html_off.contains(
            "fragment calls at matching fragment/locus identities without duplicate grouping"
        ));
        let comparison_off = read_off("calibrate-comparison.svg");
        assert!(comparison_off.contains("Duplicate grouping off."));
    }
}
