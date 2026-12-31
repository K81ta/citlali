//! Join the suffix of one mate's path to the prefix of the other.
//! Each shared run must describe the same operation at the same reference
//! coordinates and imply the same fragment length, even across a split.
use super::emit::{self, Hypothesis};
use super::{Arm, GenomicOrientation};
use crate::fragment_record::{AlignedInterval, AlignedOp, AlignedSource};
use crate::input::ReadRole;

struct Runs<'a> {
    current: Option<AlignedInterval>,
    rest: std::slice::Iter<'a, AlignedInterval>,
    reverse: bool,
}

impl<'a> Runs<'a> {
    fn new(s: &'a AlignedSource, role: ReadRole) -> Self {
        let mut rest = s.intervals.iter();
        Self {
            current: rest.next().copied(),
            rest,
            reverse: s.orientation.reverses(role),
        }
    }

    fn take(&mut self, n: u32) -> AlignedInterval {
        let mut run = self.current.unwrap();
        if n == run.length {
            self.current = self.rest.next().copied();
        } else {
            let next = self.current.as_mut().unwrap();
            next.length -= n;
            if next.op != AlignedOp::Insertion {
                next.reference_start += u64::from(n);
            }
            for x in next.read_start.iter_mut().flatten() {
                if self.reverse {
                    *x -= n;
                } else {
                    *x += n;
                }
            }
            run.length = n;
        }
        run
    }
}

fn join_source(
    a: &AlignedSource,
    b: &AlignedSource,
    length: &mut Option<usize>,
) -> Option<AlignedSource> {
    if a.contig_id != b.contig_id || a.chemistry != b.chemistry || a.orientation != b.orientation {
        return None;
    }
    let start = a.intervals[0]
        .reference_start
        .max(b.intervals[0].reference_start);
    let end = a
        .intervals
        .last()?
        .reference_end()
        .min(b.intervals.last()?.reference_end());
    if start >= end {
        return None;
    }
    let mut x = Runs::new(a, ReadRole::R1);
    let mut y = Runs::new(b, ReadRole::R2);
    let mut intervals = Vec::with_capacity(a.intervals.len() + b.intervals.len() + 1);
    for runs in [&mut x, &mut y] {
        while let Some(r) = runs.current
            && r.reference_start < start
        {
            let n = if r.reference_end() > start {
                (start - r.reference_start) as u32
            } else {
                r.length
            };
            intervals.push(runs.take(n));
        }
    }
    let mut shared = false;
    while let (Some(l), Some(r)) = (x.current, y.current) {
        if l.reference_start != r.reference_start {
            return None;
        }
        let op = if l.is_match() && r.is_match() {
            shared = true;
            AlignedOp::Match {
                certain: l.is_certain() && r.is_certain(),
            }
        } else if l.op == r.op && l.length == r.length {
            l.op
        } else {
            return None;
        };
        let n = l.length.min(r.length);
        let read_start = [x.take(n).read_start[0], y.take(n).read_start[1]];
        if let [Some(i), Some(j)] = read_start {
            let observed = i as usize + j as usize + 1;
            if *length.get_or_insert(observed) != observed {
                return None;
            }
        }
        intervals.push(AlignedInterval {
            op,
            read_start,
            reference_start: l.reference_start,
            length: n,
        });
    }
    for runs in [x, y] {
        intervals.extend(runs.current);
        intervals.extend(runs.rest.copied());
    }
    shared.then(|| {
        emit::source(
            a.contig_id,
            Arm {
                orientation: a.orientation,
                chemistry: a.chemistry,
            },
            intervals,
        )
    })
}

// A partial arm or a repeated sequence must not wrap past a physical
// end or put two distinct junctions on the same observation.
fn ordered(sources: &[AlignedSource], length: usize) -> bool {
    let mut end = 0;
    for s in sources {
        let forward = s.orientation == GenomicOrientation::Forward;
        for i in 0..s.intervals.len() {
            let run = &s.intervals[if forward {
                i
            } else {
                s.intervals.len() - i - 1
            }];
            if run.op == AlignedOp::Deletion {
                continue;
            }
            let start = if let Some(r) = run.read_range(ReadRole::R1, !forward) {
                r.start as usize
            } else {
                let r = run.read_range(ReadRole::R2, forward).unwrap();
                let Some(start) = length.checked_sub(r.end as usize) else {
                    return false;
                };
                start
            };
            if start < end {
                return false;
            }
            end = start + run.length as usize;
        }
    }
    end <= length
}

/// Only intersecting intervals on the same oriented reference can
/// share observations. Do this before allocating a path in a product.
#[inline]
pub(super) fn possible(left: &Hypothesis, right: &Hypothesis) -> bool {
    let (a, b) = (&left.sources, &right.sources);
    let minimum = if a.len() > 1 && b.len() > 1 { 2 } else { 1 };
    (minimum..=a.len().min(b.len())).any(|k| {
        a[a.len() - k..].iter().zip(b).all(|(a, b)| {
            a.contig_id == b.contig_id
                && a.orientation == b.orientation
                && a.chemistry == b.chemistry
                && a.intervals[0].reference_start < b.intervals.last().unwrap().reference_end()
                && b.intervals[0].reference_start < a.intervals.last().unwrap().reference_end()
        })
    })
}

pub(super) fn merge(left: &Hypothesis, right: &Hypothesis) -> Option<(usize, Vec<AlignedSource>)> {
    let (a, b) = (&left.sources, &right.sources);
    // A shared terminal arm alone does not establish that the mates
    // cross the same junction. Require both flanks of every shared
    // breakpoint to end at the very same physical column.
    let minimum = if a.len() > 1 && b.len() > 1 { 2 } else { 1 };
    (minimum..=a.len().min(b.len())).rev().find_map(|shared| {
        let split = a.len() - shared;
        let mut length = None;
        let mut sources = Vec::new();
        for (index, (l, r)) in a[split..].iter().zip(b).enumerate() {
            let source = join_source(l, r, &mut length)?;
            let spans = |left: bool| {
                let run = if left == (source.orientation == GenomicOrientation::Forward) {
                    source.intervals.first().unwrap()
                } else {
                    source.intervals.last().unwrap()
                };
                run.is_match() && run.read_start.iter().all(Option::is_some)
            };
            if (index > 0 && !spans(true)) || (index + 1 < shared && !spans(false)) {
                return None;
            }
            // A junction in a private wing is outside the shared path.
            // Require a private run between that junction and the overlap.
            // Mere contact with one flank cannot identify a breakpoint.
            if shared == 1 && (a.len() > 1 || b.len() > 1) {
                let first = a.len() > 1;
                let flank = if first == (source.orientation == GenomicOrientation::Forward) {
                    source.intervals.first()?
                } else {
                    source.intervals.last()?
                };
                if !flank.is_match() || flank.read_start[usize::from(first)].is_some() {
                    return None;
                }
            }
            if sources.is_empty() {
                sources.extend_from_slice(&a[..split]);
            }
            sources.push(source);
        }
        sources.extend_from_slice(&b[shared..]);
        let length = length?;
        (length >= 20 && ordered(&sources, length)).then_some((length, sources))
    })
}
