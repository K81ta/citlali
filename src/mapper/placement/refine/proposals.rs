//! Seed-supported diagonals, including terminal affine continuations.
use super::*;

pub(super) fn shifts(
    mapper: &Mapper<'_>,
    relation: &Relation,
    prepared: &PreparedWindow<'_>,
    verified: &mut [isize; 16],
) -> (Vec<isize>, usize) {
    let mut count = 0;
    let mut pending = mapper.windows.clip_shifts;
    let mut anchors = Vec::new();
    let domain = &prepared.domain;
    let basic = mapper.profiles.relation(mapper.profiles.basic_key());
    for seed in &mapper.windows.anchors {
        if seed.contig_id != domain.contig
            || seed.orientation != domain.orientation
            || seed.comparison != domain.comparison
            || seed.support_reference_start < domain.start
            || seed.support_reference_end > domain.end
        {
            continue;
        }
        let query = &seed.physical;
        if relation.boundary.is_some() && seed.mate != domain.mate {
            continue;
        }
        let Some(first) =
            mapper
                .profiles
                .seed_position(&basic, relation, query.start, seed.raw_role)
        else {
            continue;
        };
        let reference = match domain.orientation {
            GenomicOrientation::Forward => seed.support_reference_start - domain.start,
            GenomicOrientation::Reverse => domain.end - seed.support_reference_end,
        };
        if first < mate_range(relation, domain.mate).end {
            let diagonal = reference as isize - first as isize;
            anchors.push(diagonal);
            // Each arm contributes once per window, even with several surviving seeds.
            for entry in &mut pending {
                if let Some((key, shifts)) = *entry
                    && key == seed.diagonal()
                {
                    for delta in shifts.offsets() {
                        verified[count] = diagonal + delta;
                        count += 1;
                    }
                    *entry = None;
                }
            }
        }
    }
    anchors.sort_unstable();
    anchors.dedup();
    (anchors, count)
}

/// Propose a terminal continuation of an already informative diagonal.
/// A gap can save a clip of the same cost, so the improvement must also
/// identify the signed displacement within the search corridor.
pub(super) fn terminal_shifts(
    mapper: &Mapper<'_>,
    prep: &PreparedRelation,
    window: &PreparedWindow<'_>,
    prefix: &mut Vec<i64>,
) -> Vec<isize> {
    // At most two verified arms, each with eight possible displacements.
    let mut verified = [0; 16];
    let (mut shifts, count) = shifts(mapper, &prep.relation, window, &mut verified);
    if shifts.is_empty() {
        return shifts;
    }
    let seed_count = shifts.len();
    let span = mate_range(&prep.relation, window.domain.mate);
    // Search only the retained extent of the terminal continuation.
    let start = span.start.max(prep.interior.start);
    let end = span.end.min(prep.interior.end);
    if start >= end {
        return shifts;
    }
    let length = end - start;
    prefix.resize(length + 1, 0);
    let policy = mapper.policy;
    let route = prep.emissions(&window.domain);
    let upper = route.prefix[end].after(route.prefix[start]).score;
    let radius = SearchPolicy::CORRIDOR_SLACK.min(policy.competitive_gap());
    let bits = (2 * radius).next_power_of_two().ilog2();
    let displacement_cost = i64::from(bits) * crate::mapper::alignment_semantics::LN_TWO;
    // Search short terminal gaps. Seeded diagonals still span the full corridor.
    let radius = radius.min(4) as isize;
    for index in 0..seed_count {
        let shift = shifts[index];
        for reverse in [false, true] {
            let emission = |i: usize, delta: isize| {
                let q = if reverse { end - 1 - i } else { start + i };
                let r = (q as isize + shift + delta) as usize;
                (r < window.classes.len()).then(|| route.rows[q][window.class(r)])
            };
            // The head cannot exceed the best ungapped run, and opening
            // the gap costs at least the saved clip. No prefix scores are
            // needed unless a terminal run can pay for the displacement.
            if !(-radius..=radius).any(|delta| {
                if delta == 0 {
                    return false;
                }
                let mut tail = 0;
                for i in (0..length).rev() {
                    let Some(s) = emission(i, delta) else { break };
                    tail += s;
                    if tail <= 0 {
                        break;
                    }
                    if tail > displacement_cost {
                        return true;
                    }
                }
                false
            }) {
                continue;
            }
            // Best ungapped run ending at every possible gap start.
            let mut peak = 0;
            let mut score = 0;
            for (i, cell) in prefix[1..].iter_mut().enumerate() {
                score = emission(i, 0).map_or(0, |s| (score + s).max(0));
                *cell = score;
                peak = peak.max(score);
            }
            // The best ungapped run and the emission bound are the same
            // in either direction. Even a saved clip cannot beat this bound.
            let minimum = peak - policy.clip_cost(1) + displacement_cost;
            let ceiling = upper - policy.gap_open_cost as i64;
            if peak <= mapper.floor || ceiling <= minimum {
                break;
            }
            let threshold = minimum.max(prefix[length] + displacement_cost);
            if ceiling <= threshold {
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
                    let Some(s) = emission(i, offset) else {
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
    // Never use a clip continuation as the source of another extension.
    for &shift in &verified[..count] {
        if shift + (start as isize) < window.classes.len() as isize && shift + end as isize > 0 {
            shifts.push(shift);
        }
    }
    if shifts.len() != seed_count {
        shifts.sort_unstable();
        shifts.dedup();
    }
    shifts
}
