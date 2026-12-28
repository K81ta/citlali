//! Exact affine witness rescoring after sparse diagonal selection.
use super::*;
use crate::mapper::align::UNREACHABLE;
use crate::mapper::alignment_semantics::gap_band;

#[cfg(target_arch = "x86_64")]
mod simd;
#[cfg(all(test, target_arch = "x86_64"))]
mod tests;

#[derive(Default)]
pub(in crate::mapper::placement) struct RefinementScratch {
    previous: Vec<[i64; 3]>,
    current: Vec<[i64; 3]>,
}

impl RefinementScratch {
    pub(in crate::mapper::placement) fn bytes(width: usize) -> usize {
        2 * (width + 1) * size_of::<[i64; 3]>()
    }

    pub(in crate::mapper::placement) fn new(width: usize) -> Self {
        Self {
            previous: Vec::with_capacity(width + 1),
            current: Vec::with_capacity(width + 1),
        }
    }
}

/// The exact affine optimum of `rows` against `bases` reference classes in a
/// band of (insertions, deletions). Both ends of the path are matches.
pub(in crate::mapper::placement) fn affine_score(
    scratch: &mut RefinementScratch,
    rows: &[[i64; 5]],
    bases: usize,
    class: impl Fn(usize) -> usize,
    band: (usize, usize),
    policy: WholeFragmentScorePolicy,
) -> i64 {
    #[cfg(target_arch = "x86_64")]
    // Narrow bands cannot amortize vector setup and the horizontal scan.
    if band.0 + band.1 >= 8
        && let Some(score) = simd::score::<true>(scratch, rows, bases, &class, band, policy)
    {
        return score;
    }
    scalar_score(scratch, rows, bases, class, band, policy)
}

fn scalar_score(
    scratch: &mut RefinementScratch,
    rows: &[[i64; 5]],
    bases: usize,
    class: impl Fn(usize) -> usize,
    (ins, del): (usize, usize),
    policy: WholeFragmentScorePolicy,
) -> i64 {
    let (n, m) = (rows.len(), bases);
    let unreachable = [UNREACHABLE; 3];
    // Reset the active prefix before scoring, keeping the allocated rows
    // for the next span or competitor.
    scratch.previous.resize(m + 1, unreachable);
    scratch.current.resize(m + 1, unreachable);
    let mut last = scratch.previous.as_mut_slice();
    let mut row = scratch.current.as_mut_slice();
    last.fill(unreachable);
    row.fill(unreachable);
    last[0][0] = 0;
    let open = policy.gap_open_cost as i64;
    let extend = policy.gap_extend_cost as i64;
    for i in 1..n {
        let begin = i.saturating_sub(ins).max(1);
        let end = m.min(i + del);
        row[begin - 1] = unreachable;
        if end < m {
            row[end + 1] = unreachable;
        }
        let emission = &rows[i - 1];
        let mut left = unreachable;
        for ((cell, diagonal), (j, above)) in row[begin..=end]
            .iter_mut()
            .zip(&last[begin - 1..end])
            .zip((begin..=end).zip(&last[begin..=end]))
        {
            let matched = diagonal[0] + emission[class(j - 1)];
            let inserted = (above[0] - open).max(above[1] - extend);
            let deleted = (left[0] - open).max(left[2] - extend);
            // A successor uses the best score or extends the same gap.
            left = [matched.max(inserted).max(deleted), inserted, deleted];
            *cell = left;
        }
        std::mem::swap(&mut last, &mut row);
    }
    // The chosen span must end with a match. The final row's other states
    // cannot contribute to it.
    last[m - 1][0] + rows[n - 1][class(m - 1)]
}

/// Recompute the exact affine optimum inside one retained pair of spans.
/// The known path bounds the number of gaps. Both endpoints must be matches.
fn refine_span(
    scratch: &mut RefinementScratch,
    scores: &mut Vec<(Component, i64)>,
    component: &Component,
    prep: &PreparedRelation,
    window: &PreparedWindow<'_>,
    policy: WholeFragmentScorePolicy,
) -> i64 {
    let n = component.end - component.first;
    let span = component.span;
    let m = (span.end - span.start) as usize;
    let route = prep.emissions(&window.domain);
    let upper = route.upper(component);
    let (ins, del) = gap_band(
        n,
        m,
        upper,
        component.score,
        policy.gap_open_cost,
        policy.gap_extend_cost,
    );
    let start = match span.orientation {
        GenomicOrientation::Forward => span.start - window.domain.start,
        GenomicOrientation::Reverse => window.domain.end - span.end,
    } as usize;
    let emissions = &route.rows;
    if ins == 0 && del == 0 {
        return emissions[component.first..component.end]
            .iter()
            .enumerate()
            .map(|(i, row)| row[window.class(start + i)])
            .sum();
    }
    // Paths sharing a prefix, or a suffix after an exclusion, often
    // request the very same band. The score includes the band threshold.
    if let Some(&(_, score)) = scores.iter().find(|(c, _)| c == component) {
        return score;
    }
    let score = affine_score(
        scratch,
        &emissions[component.first..component.end],
        m,
        |r| window.class(start + r),
        (ins, del),
        policy,
    );
    if scores.len() < scores.capacity() {
        scores.push((*component, score));
    }
    score
}

fn covering_window<'a>(
    component: &Component,
    windows: &'a [PreparedWindow<'a>],
) -> Option<&'a PreparedWindow<'a>> {
    let span = component.span;
    windows.iter().find(|w| {
        let d = &w.domain;
        d.comparison == component.comparison
            && d.orientation == span.orientation
            && d.contig == span.contig
            && d.start <= span.start
            && d.end >= span.end
    })
}

/// Whether two adjacent components are collinear within one read, so that
/// their refinement could join them.
pub(super) fn linked(relation: &Relation, left: &Component, right: &Component) -> bool {
    left.span.contig == right.span.contig
        && left.comparison == right.comparison
        && left.span.orientation == right.span.orientation
        && !(relation.boundary).is_some_and(|b| left.end <= b && b <= right.first)
        // Coincidental matches can extend either flank of an insertion
        // into the other flank. The outer anchors remain collinear.
        && match left.span.orientation {
            GenomicOrientation::Forward => {
                left.span.start < right.span.start && left.span.end < right.span.end
            }
            GenomicOrientation::Reverse => {
                right.span.start < left.span.start && right.span.end < left.span.end
            }
        }
}

/// Even a pair of flanks on the same diagonal can conceal a compensating
/// insertion and deletion. Compare contiguous alignment against each
/// partition of a collinear run before interpreting its cuts as junctions.
pub(super) fn refine_path(
    scratch: &mut RefinementScratch,
    scores: &mut Vec<(Component, i64)>,
    path: &mut Ranked,
    prep: &PreparedRelation,
    windows: &[PreparedWindow<'_>],
    policy: WholeFragmentScorePolicy,
) -> i64 {
    let coarse = path.score;
    for component in &mut path.components {
        let window = covering_window(component, windows)
            .expect("a diagonal stays inside its prepared window");
        // An existing equal-length path whose deficit cannot fund even
        // the two opens needed to leave its diagonal is already optimal.
        if component.fixed_diagonal(
            prep.emissions(&window.domain).upper(component).score,
            policy,
        ) {
            continue;
        }
        let exact = refine_span(scratch, scores, component, prep, window, policy);
        path.score += exact - component.score;
        component.score = exact;
    }
    let restart = policy.segment_open_cost as i64;
    if !path
        .components
        .windows(2)
        .any(|v| linked(&prep.relation, &v[0], &v[1]))
    {
        return path.score - coarse;
    }

    // Each prefix remembers its best score improvement over the original
    // sparse chain, the last retained run and its predecessor.
    let mut best = Vec::<(i64, usize, Component)>::with_capacity(path.components.len());
    let mut gain = 0;
    for (j, &right) in path.components.iter().enumerate() {
        let mut choice = (gain, j, right);
        let mut separate = right.score;
        for i in (0..j).rev() {
            let left = path.components[i];
            if !linked(&prep.relation, &left, &path.components[i + 1]) {
                break;
            }
            separate += left.score - restart;
            let prefix = if i == 0 { 0 } else { best[i - 1].0 };
            let mut joined = Component {
                first: left.first,
                end: right.end,
                span: CanonicalSpan {
                    start: left.span.start.min(right.span.start),
                    end: left.span.end.max(right.span.end),
                    ..left.span
                },
                comparison: left.comparison,
                score: separate + choice.0 - prefix,
            };
            let Some(window) = covering_window(&joined, windows) else {
                break;
            };
            let n = joined.end - joined.first;
            let m = (joined.span.end - joined.span.start) as usize;
            let upper = prep.emissions(&window.domain).upper(&joined).score;
            if upper - policy.gap_cost(n.abs_diff(m)) <= joined.score {
                continue;
            }
            joined.score = refine_span(scratch, scores, &joined, prep, window, policy);
            let improved = prefix + joined.score - separate;
            if improved > choice.0 {
                choice = (improved, i, joined);
            }
        }
        gain = choice.0;
        best.push(choice);
    }
    if gain > 0 {
        path.score += gain;
        let mut end = best.len();
        path.components.clear();
        while end > 0 {
            let (_, first, component) = best[end - 1];
            path.components.push(component);
            end = first;
        }
        path.components.reverse();
    }
    path.score - coarse
}
