//! Resolve public sweep coordinates to complete production conditions before opening FASTQs.
use std::{
    collections::{BTreeMap, BTreeSet},
    fs::File,
    io::{BufRead, BufReader, Read},
    path::Path,
    str::FromStr,
};

use crate::fragment_record::{End3p, EndLengthArg, EndLengths, FragmentEndIntervals};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, clap::ValueEnum)]
pub(crate) enum Axis {
    #[value(name = "r1-5p")]
    R1Five,
    #[value(name = "r2-5p")]
    R2Five,
    #[value(name = "r1-3p")]
    R1Three,
    #[value(name = "r2-3p")]
    R2Three,
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct SweepRange {
    first: u32,
    last: u32,
    step: u32,
}
impl FromStr for SweepRange {
    type Err = String;
    fn from_str(v: &str) -> Result<Self, String> {
        let mut fields = v.split(':');
        let mut next = || {
            fields
                .next()
                .and_then(|s| s.parse::<u32>().ok())
                .ok_or_else(|| "expected nonnegative START:END:STEP".to_owned())
        };
        let (first, last, step) = (next()?, next()?, next()?);
        if fields.next().is_some() || first > last || step == 0 {
            return Err("expected START <= END and STEP > 0".into());
        }
        Ok(Self { first, last, step })
    }
}
impl SweepRange {
    fn len(self) -> u64 {
        u64::from((self.last - self.first) / self.step) + 1
    }
    fn iter(self) -> impl Iterator<Item = u32> {
        (self.first..=self.last).step_by(self.step as usize)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Ord, PartialOrd, serde::Serialize)]
pub(super) struct Condition {
    pub trim: [u32; 4],
    pub ignore: [u32; 4],
}
impl From<FragmentEndIntervals> for Condition {
    fn from(ends: FragmentEndIntervals) -> Self {
        let [t1, t2] = ends.trim.0;
        let [t3, t4] = ends.trim_3p.0;
        let [i1, i2] = ends.ignore.0;
        let [i3, i4] = ends.ignore_3p.0;
        Self {
            trim: [t1, t2, t3, t4],
            ignore: [i1, i2, i3, i4],
        }
    }
}

impl Condition {
    pub(super) fn intervals(self, end_3p: End3p) -> FragmentEndIntervals {
        let [t1, t2, t3, t4] = self.trim;
        let [i1, i2, i3, i4] = self.ignore;
        FragmentEndIntervals {
            trim: EndLengths([t1, t2]),
            trim_3p: EndLengths([t3, t4]),
            ignore: EndLengths([i1, i2]),
            ignore_3p: EndLengths([i3, i4]),
            end_3p,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Edge {
    pub from: usize,
    pub to: usize,
    pub axis: Option<usize>,
    pub kind: &'static str,
}
#[derive(serde::Serialize)]
pub(super) struct TrimPoint {
    pub axis: usize,
    pub trim: u32,
    pub condition: usize,
}
pub(super) struct Plan {
    pub conditions: Vec<Condition>,
    pub names: Vec<Vec<String>>,
    pub groups: Vec<([u32; 4], Vec<usize>)>,
    pub placement: Vec<usize>,
    pub sweep: Vec<TrimPoint>,
    pub edges: Vec<Edge>,
}

impl Plan {
    pub fn new(
        base: Condition,
        ends: &[Axis],
        trim: Option<SweepRange>,
        cases: Option<&Path>,
        paired: bool,
        memory: u64,
    ) -> Result<Self, String> {
        if ends
            .iter()
            .enumerate()
            .any(|(i, axis)| ends[..i].contains(axis))
        {
            return Err("--ends repeats an end".into());
        }
        let points = trim
            .map_or(0, SweepRange::len)
            .saturating_mul(ends.len() as u64);
        // Each point can introduce a condition, a placement and two
        // comparisons. Bound the settings before expanding the sweep.
        let point_bytes = size_of::<TrimPoint>()
            + size_of::<Condition>()
            + size_of::<super::ConditionRow>()
            + size_of::<super::PlacementRow>()
            + 2 * (size_of::<Edge>() + size_of::<super::Comparison>());
        let max_points = memory / point_bytes as u64;
        if points > max_points {
            return Err(
                "trim sweep exceeds memory budget; narrow the range or select fewer ends".into(),
            );
        }
        let mut ids = BTreeMap::new();
        let mut conditions = Vec::new();
        let mut names = Vec::new();
        let mut add = |c| {
            *ids.entry(c).or_insert_with(|| {
                let id = conditions.len();
                conditions.push(c);
                names.push(Vec::new());
                id
            })
        };
        let mut sweep = Vec::new();
        if let Some(trim) = trim {
            for &axis in ends {
                let axis = axis as usize;
                for t in trim.iter() {
                    let mut c = base;
                    c.trim[axis] = t;
                    sweep.push(TrimPoint {
                        axis,
                        trim: t,
                        condition: add(c),
                    });
                }
            }
        }
        if sweep.is_empty() {
            add(base);
        }
        let mut aliases = vec![];
        if let Some(path) = cases {
            // Include the input line and the owned case names in the plan.
            let mut input =
                BufReader::new(File::open(path).map_err(|e| format!("{}: {e}", path.display()))?)
                    .take(memory / 8 + 1);
            let mut file = input.by_ref().lines();
            let header = file.next().transpose().map_err(|e| e.to_string())?;
            if header.as_deref() != Some("name\ttrim\tignore\ttrim-3p\tignore-3p") {
                return Err("candidate TSV header must be: name, trim, ignore, trim-3p, ignore-3p (tab-separated)".into());
            }
            for (line, row) in file.enumerate() {
                let mut row = row.map_err(|e| e.to_string())?;
                if points.saturating_add(line as u64) >= max_points {
                    return Err("calibration settings exceed memory budget".into());
                }
                let bad = |why: &str| format!("{}:{}: {why}", path.display(), line + 2);
                let invalid = || bad("expected one case name and four tab-separated settings");
                let mut fields = row.split('\t');
                let [Some(name), Some(t5), Some(i5), Some(t3), Some(i3)] =
                    std::array::from_fn::<_, 5, _>(|_| fields.next())
                else {
                    return Err(invalid());
                };
                if name.trim().is_empty() || fields.next().is_some() {
                    return Err(invalid());
                }
                let mut c = base;
                for (j, v) in [t5, i5, t3, i3].into_iter().enumerate() {
                    if v.is_empty() {
                        continue;
                    }
                    let n = v
                        .parse::<EndLengthArg>()
                        .and_then(|arg| arg.for_input(paired))
                        .map_err(bad)?;
                    let a = if j.is_multiple_of(2) {
                        &mut c.trim
                    } else {
                        &mut c.ignore
                    };
                    a[(j / 2) * 2..(j / 2) * 2 + 2].copy_from_slice(&n.0);
                }
                // Keep the line's allocation for the name. No copy of a
                // potentially large field is needed when the plan is built.
                row.truncate(name.len());
                aliases.push((add(c), row));
            }
            if input.limit() == 0 {
                return Err("candidate TSV exceeds calibration memory budget".into());
            }
            // Borrow the completed aliases for uniqueness checks instead
            // of keeping a second owned copy of every candidate name.
            let mut seen = BTreeSet::new();
            for (line, (_, name)) in aliases.iter().enumerate() {
                if !seen.insert(name.as_str()) {
                    return Err(format!(
                        "{}:{}: duplicate case name",
                        path.display(),
                        line + 2
                    ));
                }
            }
        }
        let base_id = (!aliases.is_empty()).then(|| add(base));
        let mut edges = Vec::new();
        for (id, name) in aliases {
            names[id].push(name);
            if let Some(from) = base_id
                && from != id
                && names[id].len() == 1
            {
                edges.push(Edge {
                    from,
                    to: id,
                    axis: None,
                    kind: "case",
                });
            }
        }
        for series in sweep.chunk_by(|a, b| a.axis == b.axis) {
            let zero = series.first().filter(|s| s.trim == 0);
            for (previous, next) in series.iter().zip(series.iter().skip(1)) {
                let mut add_edge = |from: &TrimPoint, kind| {
                    edges.push(Edge {
                        from: from.condition,
                        to: next.condition,
                        axis: Some(next.axis),
                        kind,
                    });
                };
                if let Some(zero) = zero {
                    add_edge(zero, "from_zero");
                }
                if previous.trim != 0 {
                    add_edge(previous, "adjacent");
                }
            }
        }
        // Group in first-use order so adjacent trim settings can release their
        // comparison files while the next axis runs. Named cases with the same
        // trim reuse the same placement.
        let mut groups: Vec<([u32; 4], Vec<usize>)> = Vec::new();
        let mut by_trim = BTreeMap::new();
        let mut placement = Vec::with_capacity(conditions.len());
        for (id, c) in conditions.iter().enumerate() {
            let g = *by_trim.entry(c.trim).or_insert_with(|| {
                let g = groups.len();
                groups.push((c.trim, Vec::new()));
                g
            });
            groups[g].1.push(id);
            placement.push(g);
        }
        Ok(Self {
            conditions,
            names,
            groups,
            placement,
            sweep,
            edges,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn alias_order_and_duplicate_line_numbers_survive_name_reuse() {
        let temp = tempfile::tempdir().unwrap();
        let file = temp.path().join("cases.tsv");
        let plan = |body: &str| {
            std::fs::write(
                &file,
                format!("name\ttrim\tignore\ttrim-3p\tignore-3p\n{body}"),
            )
            .unwrap();
            Plan::new(
                Condition::from(FragmentEndIntervals::default()),
                &[],
                None,
                Some(&file),
                true,
                1 << 20,
            )
        };
        let body = "z\t\t\t\t\nα\t1\t\t\t\na\t\t\t\t\n";
        let names = plan(body).unwrap().names;
        assert_eq!(names[0], ["z", "a"]);
        assert_eq!(names[1], ["α"]);
        for malformed in ["case\t\t\t", "case\t\t\t\t\t", " \t\t\t\t"] {
            let error = plan(malformed).err().unwrap();
            assert!(error.ends_with(":2: expected one case name and four tab-separated settings"));
        }
        let error = plan(&format!("{body}α\t\t\t\t\n")).err().unwrap();
        assert!(error.ends_with(":5: duplicate case name"));
    }

    #[test]
    fn trim_edges_use_the_previous_measured_point_without_repeating_zero() {
        let trim_edges = |range: &str, ends: &[Axis]| {
            let plan = Plan::new(
                Condition {
                    trim: [0; 4],
                    ignore: [0; 4],
                },
                ends,
                Some(range.parse().unwrap()),
                None,
                true,
                1_000_000,
            )
            .unwrap();
            plan.edges
                .iter()
                .map(|e| {
                    let axis = e.axis.unwrap();
                    (
                        axis,
                        plan.conditions[e.from].trim[axis],
                        plan.conditions[e.to].trim[axis],
                        e.kind,
                    )
                })
                .collect::<Vec<_>>()
        };

        assert_eq!(
            trim_edges("0:3:1", &[Axis::R1Five]),
            [
                (0, 0, 1, "from_zero"),
                (0, 0, 2, "from_zero"),
                (0, 1, 2, "adjacent"),
                (0, 0, 3, "from_zero"),
                (0, 2, 3, "adjacent"),
            ],
        );
        assert_eq!(
            trim_edges("0:10:5", &[Axis::R1Five, Axis::R2Five]),
            [
                (0, 0, 5, "from_zero"),
                (0, 0, 10, "from_zero"),
                (0, 5, 10, "adjacent"),
                (1, 0, 5, "from_zero"),
                (1, 0, 10, "from_zero"),
                (1, 5, 10, "adjacent"),
            ],
        );
        assert_eq!(
            trim_edges("6:12:2", &[Axis::R1Three]),
            [
                (2, 6, 8, "adjacent"),
                (2, 8, 10, "adjacent"),
                (2, 10, 12, "adjacent")
            ],
        );
    }

    #[test]
    fn independent_ends_share_only_identical_complete_settings() {
        let r = "0:15:1".parse().unwrap();
        let plan = Plan::new(
            Condition {
                trim: [0; 4],
                ignore: [2, 3, 4, 5],
            },
            &[Axis::R1Five, Axis::R2Five, Axis::R1Three, Axis::R2Three],
            Some(r),
            None,
            true,
            10_000_000,
        )
        .unwrap();
        assert_eq!(plan.groups.len(), 61);
        assert_eq!(plan.conditions.len(), 61);
        assert!(plan.conditions.iter().all(|c| c.ignore == [2, 3, 4, 5]));
        assert_eq!(plan.sweep.len(), 64);
    }
}
