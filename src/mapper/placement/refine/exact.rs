//! Exact affine witness rescoring after sparse diagonal selection.
use super::*;
use crate::mapper::align::UNREACHABLE;
use crate::mapper::alignment_semantics::gap_band;

#[derive(Default)]
pub(in crate::mapper::placement) struct RefinementScratch {
    previous: Vec<[i64; 3]>,
    current: Vec<[i64; 3]>,
}

impl RefinementScratch {
    pub(in crate::mapper::placement) fn bytes(width: usize) -> usize {
        2 * width * size_of::<[i64; 3]>()
    }

    pub(in crate::mapper::placement) fn new(width: usize) -> Self {
        Self {
            previous: Vec::with_capacity(width),
            current: Vec::with_capacity(width),
        }
    }
}

/// The exact banded affine score if it reaches the floor; both ends must match.
pub(in crate::mapper::placement) fn affine_score(
    scratch: &mut RefinementScratch,
    rows: &[[i64; 5]],
    bases: usize,
    class: impl Fn(usize) -> usize,
    (ins, del): (usize, usize),
    (lower, mut remaining): (i64, i128),
    policy: WholeFragmentScorePolicy,
) -> i64 {
    const DEAD: [i64; 3] = [UNREACHABLE; 3];
    let (n, m) = (rows.len(), bases);
    if scratch.previous.len() < m {
        scratch.previous.resize(m, DEAD);
        scratch.current.resize(m, DEAD);
    }
    let mut last = scratch.previous.as_mut_slice();
    let mut row = scratch.current.as_mut_slice();
    last[0] = [0, UNREACHABLE, UNREACHABLE];
    let mut live = 0..1;
    let open = policy.gap_open_cost as i64;
    let extend = policy.gap_extend_cost as i64;
    for (index, emission) in rows[..n - 1].iter().enumerate() {
        let i = index + 1;
        remaining -= i128::from(emission.iter().copied().max().unwrap().max(0));
        let required = (i128::from(lower) - remaining).max(i128::from(UNREACHABLE)) as i64;
        // Leave the last base of each span for the required terminal match.
        let begin = i.saturating_sub(ins).max(1).max(live.start);
        let end = (m - 1).min(i + del);
        let prior = |j| if live.contains(&j) { last[j] } else { DEAD };
        let mut diagonal = prior(begin - 1);
        let mut left = DEAD;
        let mut next = 0..0;
        for j in begin..=end {
            if j > live.end && left == DEAD {
                break;
            }
            let above = prior(j);
            let matched = diagonal[0] + emission[class(j - 1)];
            let inserted = (above[0] - open).max(above[1] - extend);
            let deleted = (left[0] - open).max(left[2] - extend);
            diagonal = above;
            let best = matched.max(inserted).max(deleted);
            // To reach (n - 1, m - 1), this many net gap bases are unavoidable.
            // Allow either gap to extend: even choosing the wrong direction
            // here only makes the bound more optimistic.
            let away = (n - 1 - i).abs_diff(m - 1 - j) as i64;
            let reach = if away == 0 {
                best
            } else {
                (best - open).max(inserted.max(deleted) - extend) - (away - 1) * extend
            };
            left = if reach < required {
                DEAD
            } else {
                if next.is_empty() {
                    next.start = j;
                }
                next.end = j + 1;
                [best, inserted, deleted]
            };
            row[j] = left;
        }
        if next.is_empty() {
            return UNREACHABLE;
        }
        live = next;
        std::mem::swap(&mut last, &mut row);
    }
    if live.contains(&(m - 1)) {
        let score = last[m - 1][0] + rows[n - 1][class(m - 1)];
        if score >= lower {
            return score;
        }
    }
    UNREACHABLE
}

/// Recompute the exact affine optimum inside one retained pair of spans.
/// The known path bounds the number of gaps. Both endpoints must be matches.
fn refine_span(
    scratch: &mut RefinementScratch,
    scores: &mut Vec<(Component, i64)>,
    component: &Component,
    route: &RouteEmissions,
    window: &PreparedWindow<'_>,
    policy: WholeFragmentScorePolicy,
) -> i64 {
    let n = component.end - component.first;
    let span = component.span;
    let m = (span.end - span.start) as usize;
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
        (component.score, upper.score),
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
    background: &JunctionBackground,
) {
    for component in &mut path.components {
        let window = covering_window(component, windows)
            .expect("a diagonal stays inside its prepared window");
        // An existing equal-length path whose deficit cannot fund even
        // the two opens needed to leave its diagonal is already optimal.
        let route = prep.emissions(&window.domain);
        if component.fixed_diagonal(route.upper(component).score, policy) {
            continue;
        }
        let exact = refine_span(scratch, scores, component, route, window, policy);
        debug_assert!(
            exact >= component.score,
            "the sparse path attains its score"
        );
        path.score += exact - component.score;
        component.score = exact;
    }
    let restart = policy.segment_open_cost as i64;
    let linked = |left: &Component, right: &Component| {
        left.span.contig == right.span.contig
            && left.comparison == right.comparison
            && left.span.orientation == right.span.orientation
            && !prep
                .relation
                .boundary
                .is_some_and(|b| left.end <= b && b <= right.first)
            // Coincidental matches can extend either flank of an insertion
            // into the other flank. The outer anchors remain collinear.
            && match left.span.orientation {
                GenomicOrientation::Forward => left.span.start < right.span.start
                    && left.span.end < right.span.end,
                GenomicOrientation::Reverse => right.span.start < left.span.start
                    && right.span.end < left.span.end,
            }
    };
    if !path.components.windows(2).any(|v| linked(&v[0], &v[1])) {
        return;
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
            if !linked(&left, &path.components[i + 1]) {
                break;
            }
            separate +=
                left.score - restart + background.gain(left.end, path.components[i + 1].first);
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
            let route = prep.emissions(&window.domain);
            let upper = route.upper(&joined).score;
            if upper - Cost::from(policy.gap_cost(n.abs_diff(m))) <= Cost::from(joined.score) {
                continue;
            }
            joined.score = refine_span(scratch, scores, &joined, route, window, policy);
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
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mapper::align::MethConversion;
    use std::cell::Cell;

    fn policy(open: u64, extend: u64) -> WholeFragmentScorePolicy {
        WholeFragmentScorePolicy {
            gap_open_cost: open,
            gap_extend_cost: extend,
            substitution_cost: 17,
            segment_open_cost: 40,
        }
    }

    // Unpruned full matrix, with distinct match/insertion/deletion states.
    fn dense(
        rows: &[[i64; 5]],
        reference: &[u8],
        band: (usize, usize),
        p: WholeFragmentScorePolicy,
    ) -> i64 {
        let (n, m) = (rows.len(), reference.len());
        let (open, extend) = (p.gap_open_cost as i64, p.gap_extend_cost as i64);
        let mut matrix = vec![vec![[UNREACHABLE; 3]; m + 1]; n + 1];
        matrix[0][0][0] = 0;
        for i in 1..=n {
            for j in 1..=m {
                if i.saturating_sub(j) > band.0 || j.saturating_sub(i) > band.1 {
                    continue;
                }
                let [a, b, c] = matrix[i - 1][j - 1];
                let [ma, ia, da] = matrix[i - 1][j];
                let [ml, il, dl] = matrix[i][j - 1];
                matrix[i][j] = [
                    a.max(b).max(c) + rows[i - 1][usize::from(reference[j - 1])],
                    (ma.max(da) - open).max(ia - extend),
                    (ml.max(il) - open).max(dl - extend),
                ];
            }
        }
        matrix[n][m][0]
    }

    #[test]
    fn threshold_preserves_the_banded_optimum_including_ties() {
        let mut state = 241u32;
        let mut draw = |n| {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            ((state >> 12) as usize) % n
        };
        let mut scratch = RefinementScratch::default();
        for comparison in [
            ComparisonPolicy::Dna,
            ComparisonPolicy::Meth(MethConversion::C2T),
            ComparisonPolicy::Meth(MethConversion::G2A),
        ] {
            for _ in 0..256 {
                let (n, m) = (1 + draw(18), 1 + draw(18));
                let (open, extend) = (3 + draw(12), 1 + draw(3));
                let p = policy(open as u64, extend as u64);
                let band = (n.saturating_sub(m) + draw(n), m.saturating_sub(n) + draw(m));
                let rows: Vec<_> = (0..n)
                    .map(|_| {
                        let scores = std::array::from_fn(|_| draw(35) as i64 - 17);
                        b"ACGTN".map(|b| {
                            prepare_reference_base(b).score(scores, comparison, p.substitution_cost)
                        })
                    })
                    .collect();
                let reference: Vec<_> = (0..m).map(|_| draw(5) as u8).collect();
                let upper = rows
                    .iter()
                    .map(|r| i128::from(*r.iter().max().unwrap()))
                    .sum();
                let exact = dense(&rows, &reference, band, p);
                for floor in [exact.saturating_sub(1), exact, exact + 1, 0] {
                    // The dense sentinel is not a score on unreachable spans.
                    let floor = floor.max(-10_000);
                    assert_eq!(
                        affine_score(
                            &mut scratch,
                            &rows,
                            m,
                            |j| reference[j] as usize,
                            band,
                            (floor, upper),
                            p
                        ),
                        if exact >= floor { exact } else { UNREACHABLE },
                        "{comparison:?}, {n}x{m}, band {band:?}, floor {floor}"
                    );
                }
            }
        }
    }

    #[test]
    fn a_tight_floor_only_visits_the_diagonal_and_its_neighbors() {
        let n = 100;
        let rows = vec![[10; 5]; n];
        let class_calls = Cell::new(0);
        let class = |_| {
            class_calls.set(class_calls.get() + 1);
            0
        };
        let score = affine_score(
            &mut RefinementScratch::default(),
            &rows,
            n,
            class,
            (n, n),
            (1000, 1000),
            policy(6, 2),
        );
        assert_eq!(score, 1000);
        assert!(class_calls.get() <= 4 * n);
    }

    #[test]
    fn an_unreachable_merge_floor_does_not_poison_a_looser_cache_lookup() {
        let rows = vec![[4, -3, -3, -3, 0]; 5];
        let mut upper = EmissionUpper::default();
        let mut prefix = vec![upper];
        for row in &rows {
            upper.include(*row.iter().max().unwrap());
            prefix.push(upper);
        }
        let comparison = ComparisonPolicy::Dna;
        let orientation = GenomicOrientation::Forward;
        let route = RouteEmissions {
            key: (orientation, comparison),
            rows,
            prefix,
        };
        let window = PreparedWindow {
            domain: Domain {
                mate: 0,
                contig: 0,
                orientation,
                comparison,
                start: 0,
                end: 6,
            },
            classes: &[2; 6],
        };
        let mut joined = Component {
            first: 0,
            end: 5,
            span: window.domain.span(0, 6),
            comparison,
            score: 0,
        };
        let mut scores = Vec::with_capacity(2);
        let mut scratch = RefinementScratch::default();
        let p = policy(4, 2);
        let exact = dense(&route.rows, window.classes, (5, 6), p);
        assert!(exact < joined.score);
        assert_eq!(
            refine_span(&mut scratch, &mut scores, &joined, &route, &window, p),
            UNREACHABLE
        );
        joined.score = exact;
        assert_eq!(
            refine_span(&mut scratch, &mut scores, &joined, &route, &window, p),
            exact
        );
        assert_eq!(scores.len(), 2);
    }
}
