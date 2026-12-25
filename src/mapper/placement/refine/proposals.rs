//! Seed-supported diagonals, including terminal affine continuations.
use super::*;

/// Domains are merged, sorted and disjoint within each mate and reference
/// route. An anchor belongs to at most one of those intervals.
fn seed_shifts(
    mapper: &Mapper<'_>,
    relation: &Relation,
    windows: &[PreparedWindow<'_>],
) -> Vec<Vec<isize>> {
    let mut shifts = vec![Vec::new(); windows.len()];
    let basic = mapper.profiles.relation(mapper.profiles.basic_key());
    for seed in &mapper.windows.anchors {
        let Some(first) =
            mapper
                .profiles
                .seed_position(&basic, relation, seed.physical.start, seed.raw_role)
        else {
            continue;
        };
        let mate = if relation.boundary.is_some() {
            seed.mate
        } else {
            0
        };
        let group = (mate, seed.contig_id, seed.orientation, seed.comparison);
        let index = windows.partition_point(|w| {
            (w.domain.group(), w.domain.end) < (group, seed.support_reference_end)
        });
        let Some(window) = windows.get(index) else {
            continue;
        };
        let domain = &window.domain;
        if domain.group() != group
            || seed.support_reference_start < domain.start
            || first >= mate_range(relation, mate).end
        {
            continue;
        }
        let reference = match domain.orientation {
            GenomicOrientation::Forward => seed.support_reference_start - domain.start,
            GenomicOrientation::Reverse => domain.end - seed.support_reference_end,
        };
        shifts[index].push(reference as isize - first as isize);
    }
    shifts
}

pub(super) fn terminal_shifts(
    mapper: &Mapper<'_>,
    prep: &PreparedRelation,
    windows: &[PreparedWindow<'_>],
) -> Vec<Vec<isize>> {
    let mut shifts = seed_shifts(mapper, &prep.relation, windows);
    let mut prefix = Vec::with_capacity(prep.relation.length + 1);
    let mut line = Vec::with_capacity(prep.relation.length);
    for (shifts, window) in shifts.iter_mut().zip(windows) {
        shifts.sort_unstable();
        shifts.dedup();
        extend(mapper, prep, window, shifts, &mut prefix, &mut line);
    }
    shifts
}

/// Best ungapped run ending at each possible gap start.
fn scan(prefix: &mut Vec<i64>, emissions: impl Iterator<Item = i64>) -> i64 {
    let (mut score, mut peak) = (0, 0);
    prefix.clear();
    prefix.push(0);
    prefix.extend(emissions.map(|s| {
        score = (score + s).max(0);
        peak = peak.max(score);
        score
    }));
    peak
}

/// Propose a terminal continuation of an already informative diagonal.
/// A gap can save a clip of the same cost, so the improvement must also
/// identify the signed displacement within the search corridor.
fn extend(
    mapper: &Mapper<'_>,
    prep: &PreparedRelation,
    window: &PreparedWindow<'_>,
    shifts: &mut Vec<isize>,
    prefix: &mut Vec<i64>,
    line: &mut Vec<i64>,
) {
    if shifts.is_empty() {
        return;
    }
    let seed_count = shifts.len();
    let span = mate_range(&prep.relation, window.domain.mate);
    // Search only the retained extent of the terminal continuation.
    let start = span.start.max(prep.interior.start);
    let end = span.end.min(prep.interior.end);
    if start >= end {
        return;
    }
    let length = end - start;
    let policy = mapper.policy;
    let route = prep.emissions(&window.domain);
    let upper = route.prefix[end].after(route.prefix[start]).score;
    let radius = SearchPolicy::CORRIDOR_SLACK.min(policy.competitive_gap());
    let bits = (2 * radius).next_power_of_two().ilog2();
    let displacement_cost = i64::from(bits) * crate::mapper::alignment_semantics::LN_TWO;
    let radius = radius as isize;
    for index in 0..seed_count {
        let shift = shifts[index];
        let emission = |q: usize, delta: isize| {
            let r = (q as isize + shift + delta) as usize;
            (r < window.classes.len()).then(|| route.rows[q][window.class(r)])
        };
        line.clear();
        for reverse in [false, true] {
            let peak = if reverse {
                scan(prefix, line.iter().rev().copied())
            } else {
                scan(
                    prefix,
                    (start..end).map(|q| {
                        // MIN resets any nonnegative run to zero outside the window.
                        let s = emission(q, 0).unwrap_or(i64::MIN);
                        line.push(s);
                        s
                    }),
                )
            };
            // The best ungapped run and the emission bound are the same
            // in either direction. Even a saved clip cannot beat this bound.
            let minimum = peak - policy.clip_cost(1) + displacement_cost;
            let ceiling = upper - Cost::from(policy.gap_open_cost);
            if peak <= mapper.floor || ceiling <= Cost::from(minimum) {
                break;
            }
            let threshold = minimum.max(prefix[length] + displacement_cost);
            if ceiling <= Cost::from(threshold) {
                continue;
            }
            let mut best = threshold;
            let initial = shifts.len();
            for delta in -radius..=radius {
                if delta == 0 {
                    continue;
                }
                let insert = (-delta).max(0) as usize;
                let offset = if reverse { -delta } else { delta };
                let cost = policy.gap_cost(delta.unsigned_abs());
                let mut tail = 0;
                let mut score = threshold;
                // Require support through the terminal base. Stop when
                // the terminal suffix no longer gives positive evidence.
                for i in (insert..length).rev() {
                    let q = if reverse { end - 1 - i } else { start + i };
                    let Some(s) = emission(q, offset) else {
                        break;
                    };
                    tail += s;
                    if tail <= 0 {
                        break;
                    }
                    let head = prefix[i - insert];
                    if head > mapper.floor {
                        score = score.max(head + tail - cost);
                    }
                }
                if score > best {
                    shifts.truncate(initial);
                    best = score;
                }
                if score == best && score > threshold {
                    shifts.push(shift + offset);
                }
            }
        }
    }
    if shifts.len() != seed_count {
        shifts.sort_unstable();
        shifts.dedup();
    }
}
