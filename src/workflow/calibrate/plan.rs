//! Resolve public sweep coordinates to complete production conditions before opening FASTQs.
use std::{
    collections::{BTreeMap, BTreeSet},
    fs::File,
    io::{BufRead, BufReader},
    path::Path,
    str::FromStr,
};

use super::report::SweepPoint;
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
    fn single(value: u32) -> Self {
        Self {
            first: value,
            last: value,
            step: 1,
        }
    }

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
    pub(super) fn native_args(self, paired: bool) -> Vec<String> {
        let e = self.intervals(End3p::default());
        [
            ("--trim", e.trim),
            ("--ignore", e.ignore),
            ("--trim-3p", e.trim_3p),
            ("--ignore-3p", e.ignore_3p),
        ]
        .into_iter()
        .flat_map(|(flag, v)| {
            [
                flag.to_owned(),
                if paired {
                    v.to_string()
                } else {
                    v.0[0].to_string()
                },
            ]
        })
        .collect()
    }
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Edge {
    pub from: usize,
    pub to: usize,
    pub axis: Option<usize>,
    pub along: &'static str,
    pub kind: &'static str,
}
pub(super) struct Plan {
    pub conditions: Vec<Condition>,
    pub names: Vec<Vec<String>>,
    pub groups: Vec<([u32; 4], Vec<usize>)>,
    pub sweep: Vec<SweepPoint>,
    pub edges: Vec<Edge>,
}

impl Plan {
    pub fn new(
        base: Condition,
        ends: &[Axis],
        trim: Option<SweepRange>,
        ignore: Option<SweepRange>,
        cases: Option<&Path>,
        paired: bool,
        memory: u64,
    ) -> Result<Self, String> {
        if ends.iter().collect::<BTreeSet<_>>().len() != ends.len() {
            return Err("--ends repeats an end".into());
        }
        let ends = if trim.is_some() || ignore.is_some() {
            ends
        } else {
            &[]
        };
        let points = trim
            .map_or(1, SweepRange::len)
            .saturating_mul(ignore.map_or(1, SweepRange::len))
            .saturating_mul(ends.len() as u64);
        if points.saturating_mul(size_of::<SweepPoint>() as u64) > memory {
            return Err("sweep table exceeds memory budget; narrow the ranges or ends".into());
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
        if ends.is_empty() {
            add(base);
        }
        for &axis in ends {
            let axis = axis as usize;
            let trim = trim.unwrap_or_else(|| SweepRange::single(base.trim[axis]));
            let ignore = ignore.unwrap_or_else(|| SweepRange::single(base.ignore[axis]));
            for t in trim.iter() {
                for i in ignore.iter() {
                    let mut c = base;
                    c.trim[axis] = t;
                    c.ignore[axis] = i;
                    sweep.push(SweepPoint {
                        axis,
                        trim: t,
                        ignore: i,
                        condition: add(c),
                    });
                }
            }
        }
        let mut aliases = vec![];
        if let Some(path) = cases {
            let mut file =
                BufReader::new(File::open(path).map_err(|e| format!("{}: {e}", path.display()))?)
                    .lines();
            let header = file.next().transpose().map_err(|e| e.to_string())?;
            if header.as_deref() != Some("name\ttrim\tignore\ttrim-3p\tignore-3p") {
                return Err("candidate TSV header must be: name, trim, ignore, trim-3p, ignore-3p (tab-separated)".into());
            }
            let mut seen = BTreeSet::new();
            for (line, row) in file.enumerate() {
                let row = row.map_err(|e| e.to_string())?;
                let cols: Vec<_> = row.split('\t').collect();
                let bad = |why: &str| format!("{}:{}: {why}", path.display(), line + 2);
                if cols.len() != 5 || cols[0].trim().is_empty() {
                    return Err(bad(
                        "expected one case name and four tab-separated settings",
                    ));
                }
                if !seen.insert(cols[0].to_owned()) {
                    return Err(bad("duplicate case name"));
                }
                let mut c = base;
                for (j, v) in cols[1..].iter().enumerate() {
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
                aliases.push((add(c), cols[0].to_owned()));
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
                    along: "case",
                    kind: "case",
                });
            }
        }
        let grid: BTreeMap<_, _> = sweep
            .iter()
            .map(|s| ((s.axis, s.trim, s.ignore), s.condition))
            .collect();
        for s in &sweep {
            for (along, now) in [("trim", s.trim), ("ignore", s.ignore)] {
                if now == 0 {
                    continue;
                }
                for (kind, p) in [("from_zero", 0), ("adjacent", now - 1)] {
                    let k = if along == "trim" {
                        (s.axis, p, s.ignore)
                    } else {
                        (s.axis, s.trim, p)
                    };
                    if let Some(&from) = grid.get(&k) {
                        edges.push(Edge {
                            from,
                            to: s.condition,
                            axis: Some(s.axis),
                            along,
                            kind,
                        });
                    }
                }
            }
        }
        // Group in first-use order rather than lexicographic setting order: adjacent
        // sweep cells can release their comparison files while the next axis runs.
        let mut groups: Vec<([u32; 4], Vec<usize>)> = Vec::new();
        let mut by_trim = BTreeMap::new();
        for (id, c) in conditions.iter().enumerate() {
            let g = *by_trim.entry(c.trim).or_insert_with(|| {
                let g = groups.len();
                groups.push((c.trim, Vec::new()));
                g
            });
            groups[g].1.push(id);
        }
        Ok(Self {
            conditions,
            names,
            groups,
            sweep,
            edges,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn independent_ends_share_only_identical_complete_settings() {
        let r = "0:15:1".parse().unwrap();
        let plan = Plan::new(
            Condition {
                trim: [0; 4],
                ignore: [0; 4],
            },
            &[Axis::R1Five, Axis::R2Five, Axis::R1Three, Axis::R2Three],
            Some(r),
            Some(r),
            None,
            true,
            10_000_000,
        )
        .unwrap();
        assert_eq!(plan.groups.len(), 61);
        assert_eq!(plan.conditions.len(), 1021);
        assert_eq!(plan.sweep.len(), 1024);
    }
}
