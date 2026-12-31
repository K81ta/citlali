//! Exact product ranking for both refinement and final capture.
use super::*;

pub(super) struct Pricing {
    pub(super) extra: [Vec<Hypothesis>; 2],
    pub(super) guards_a: Vec<bool>,
    pub(super) guards_b: Vec<bool>,
    pub(super) discordant: i32,
    pub(super) discarded: Option<Discarded>,
    pub(super) unresolved: Option<i32>,
    pub(super) withhold: [Vec<bool>; 2],
}

// A bounded selection can be folded in chunks. Only the row and column
// of the combined maximum require a separate exclusion in the losing tail.
fn combine(current: &mut Option<Discarded>, incoming: Option<Discarded>) {
    let Some(mut next) = incoming else {
        return;
    };
    let Some(top) = current.as_mut() else {
        *current = Some(next);
        return;
    };
    if next.best > top.best {
        std::mem::swap(top, &mut next);
    }
    let other = next.excluding(top.mates[0], top.mates[1]);
    for (bound, alt) in top.alternatives.iter_mut().zip(other) {
        *bound = (*bound).max(alt);
    }
}

impl Job<'_> {
    pub(super) fn merge(
        &self,
        left: &Hypothesis,
        right: &Hypothesis,
    ) -> Option<(usize, Vec<AlignedSource>)> {
        let (length, sources) = overlap::merge(left, right)?;
        let inferred = self.interpretation.with_reference_length(length);
        let mask = FragmentEvidenceView::new(self.raw, &inferred).mapping_mask();
        // A split seen by just one end must lie outside the other
        // end's available observations, even before alignment clips.
        if (left.sources.len() > 1) != (right.sources.len() > 1) {
            let role = if left.sources.len() > 1 {
                ReadRole::R2
            } else {
                ReadRole::R1
            };
            let other = if role == ReadRole::R2 { right } else { left };
            let end = other.sources[0]
                .read_ranges(role)
                .map(|(_, r)| r.end)
                .max()?;
            if end != mask.range(role).end {
                return None;
            }
        }
        // Respect fragment-relative end masks. A path crossing one
        // needs the independently masked consensus search instead.
        for role in ReadRole::ALL {
            let allowed = mask.range(role);
            if sources.iter().any(|s| {
                s.read_ranges(role)
                    .any(|(_, r)| r.start < allowed.start || r.end > allowed.end)
            }) {
                return None;
            }
        }
        Some((length, sources))
    }

    pub(super) fn price_pairs(
        &self,
        ctx: MapperRunContext<'_>,
        gap: u64,
        coextensive: bool,
        [a, b]: [&mut Choices; 2],
        paths: &mut Paths,
        pairs: &mut Vec<Pair>,
    ) -> Pricing {
        let reference = ctx.reference;
        let evidence = FragmentEvidenceView::new(self.raw, &self.interpretation);
        let discordant = -residual::global_split(ctx.mode, reference.base_count());
        let views = [
            ends(a, &self.parts[0], ReadRole::R1, reference),
            ends(b, &self.parts[1], ReadRole::R2, reference),
        ];
        let edges = [0, 1].map(|side| ordered_edges(&views, side));
        let guards = Guards::new(&views, ctx.mode, gap, [a, b], &edges);
        let keep = 2 * witnesses();
        let mut discarded = None;
        let mut unresolved = None;
        let mut boundary = None;
        pairs.clear();
        let mut push = |p: Pair| {
            pairs.push(p);
            if pairs.len() == 2 * keep {
                combine(&mut discarded, retain_pairs(pairs, keep));
            }
        };
        let mut seen = vec![false; witnesses() * witnesses()];
        let mut mark = |i: usize, j: usize| {
            if i < witnesses() && j < witnesses() {
                seen[i * witnesses() + j] = true;
            }
        };
        let p = [self.parts[0].perfect(), self.parts[1].perfect()];
        let score = |i: usize, j: usize| views[0][i].score + views[1][j].score;
        // A real intersection is considered before either guard is applied.
        // The start-event sweep visits each overlapping pair exactly once.
        let mut attempts = views.each_ref().map(|row| vec![0usize; row.len()]);
        let mut skipped = None;
        // Price the independent leaders first. The weakest legal disjoint
        // score pays the global opening. An overlap instead needs its
        // exact score before it can serve as an incumbent.
        let [l, r] = views.each_ref().map(|v| v[0]);
        let leaders_overlap =
            (l.split && r.split) || (l.group == r.group && l.lo < r.hi && r.lo < l.hi);
        let mut incumbent = paths.found.hits.first().map(|h| h.score);
        if !leaders_overlap {
            incumbent = incumbent.max(Some(score(0, 0) + discordant));
        }
        let mut overlap_pair = |i: usize, j: usize| {
            mark(i, j);
            let x = views[0][i];
            let y = views[1][j];
            // A shared mismatch or gap can be refunded once. The sum
            // of the two marginal scores is therefore not a safe cutoff.
            let upper = fragment::shared_bound(p, [x.score, y.score]);
            if attempts[0][i] == keep
                || attempts[1][j] == keep
                || ((i, j) != (0, 0) && incumbent.is_some_and(|s| upper <= s - STABLE))
            {
                skipped = skipped.max(Some(upper));
                return;
            }
            attempts[0][i] += 1;
            attempts[1][j] += 1;
            let l = x.resolve(a, &self.parts[0], reference);
            let r = y.resolve(b, &self.parts[1], reference);
            if overlap::possible(l.as_ref(), r.as_ref())
                && let Some((_, sources)) = self.merge(l.as_ref(), r.as_ref())
            {
                let exact = paths.shared_score(ctx, evidence, sources);
                incumbent = incumbent.max(Some(exact));
                push((Reverse(exact), i, j, PairKind::Shared));
            } else {
                let kind = guards.kind(x, y, gap, coextensive);
                let base = score(i, j);
                if guards.changes(x, y, gap, coextensive) {
                    boundary = boundary.max(Some(base));
                }
                push((
                    Reverse(
                        base + if kind == PairKind::Adjacent {
                            0
                        } else {
                            discordant
                        },
                    ),
                    i,
                    j,
                    kind,
                ));
            }
        };
        if leaders_overlap {
            overlap_pair(0, 0);
        }
        let mut events = Vec::new();
        for (side, row) in views.iter().enumerate() {
            for (idx, h) in row.iter().enumerate() {
                events.push((h.group, h.lo, true, side, idx));
                events.push((h.group, h.hi, false, side, idx));
            }
        }
        events.sort_unstable();
        let mut open = [BTreeSet::new(), BTreeSet::new()];
        for (_, _, start, side, id) in events {
            let h = views[side][id];
            let key = (Reverse(h.score), id);
            if !start {
                open[side].remove(&key);
                continue;
            }
            let mut other = open[1 - side].iter();
            for &(_, k) in other.by_ref().take(keep) {
                let (i, j) = if side == 0 { (id, k) } else { (k, id) };
                if (i, j) != (0, 0) && !(views[0][i].split && views[1][j].split) {
                    overlap_pair(i, j);
                }
            }
            if let Some(&(Reverse(next), _)) = other.next() {
                let u = if side == 0 {
                    [h.score, next]
                } else {
                    [next, h.score]
                };
                unresolved = unresolved.max(Some(fragment::shared_bound(p, u)));
            }
            open[side].insert(key);
        }
        let split_b: Vec<_> = views[1]
            .iter()
            .enumerate()
            .filter(|(_, h)| h.split)
            .collect();
        for (i, _) in views[0].iter().enumerate().filter(|(_, h)| h.split) {
            for &(j, _) in split_b.iter().take(keep) {
                if (i, j) != (0, 0) {
                    overlap_pair(i, j);
                }
            }
            if split_b.len() > keep {
                unresolved = Some(p[0] + p[1]);
            }
        }
        unresolved = unresolved.max(skipped);
        // A guard can only increase a nonnegative distance. The raw
        // window therefore includes the outer boundary for every state.
        if !coextensive {
            for reverse in [false, true] {
                let side = usize::from(reverse);
                let (left, right) = &edges[side];
                let mut window = BTreeSet::new();
                let (mut begin, mut end) = (0, 0);
                for &(group, e, row) in left {
                    let top = e.saturating_add(gap);
                    while end < right.len() && (right[end].0, right[end].1) <= (group, top) {
                        let k = right[end].2;
                        window.insert((Reverse(views[1 - side][k].score), k));
                        end += 1;
                    }
                    while begin < end && (right[begin].0, right[begin].1) < (group, e) {
                        let k = right[begin].2;
                        window.remove(&(Reverse(views[1 - side][k].score), k));
                        begin += 1;
                    }
                    // Two consecutive peeks give the exact row tail even
                    // when its best column is excluded by the winner.
                    for (rank, &(_, col)) in window.iter().take(keep + 2).enumerate() {
                        let (i, j) = if reverse { (col, row) } else { (row, col) };
                        let x = views[0][i];
                        let y = views[1][j];
                        if x.split && y.split {
                            continue;
                        }
                        mark(i, j);
                        let base = score(i, j);
                        let kind = guards.kind(x, y, gap, false);
                        if guards.changes(x, y, gap, false) {
                            boundary = boundary.max(Some(base));
                        }
                        if rank == keep
                            && window.len() > keep + 2
                            && (guards.primary != [false; 2] || guards.uncertain != [false; 2])
                        {
                            unresolved = unresolved.max(Some(base));
                        }
                        push((
                            Reverse(
                                base + if kind == PairKind::Adjacent {
                                    0
                                } else {
                                    discordant
                                },
                            ),
                            i,
                            j,
                            kind,
                        ));
                    }
                }
            }
        }
        // Only the unclassified top product can still be discordant.
        // Do not redo a merge, endpoint test or reference comparison.
        for (i, l) in views[0].iter().take(witnesses()).enumerate() {
            for (j, r) in views[1].iter().take(witnesses()).enumerate() {
                if !seen[i * witnesses() + j] {
                    push((
                        Reverse(fragment::disjoint(l.score, r.score, false, discordant)),
                        i,
                        j,
                        PairKind::Discordant,
                    ));
                }
            }
        }
        for m in 0..2 {
            if let Some(h) = views[m].get(witnesses()) {
                unresolved = unresolved.max(Some(h.score + views[1 - m][0].score + discordant));
            }
        }
        combine(&mut discarded, retain_pairs(pairs, keep));
        let (Reverse(best), li, ri, kind) = pairs[0];
        if let Some(upper) = boundary {
            // If the selected adjacent pair can lose the global opening,
            // compare every competing upper score to that lower winner.
            let loses = kind == PairKind::Adjacent
                && guards.changes(views[0][li], views[1][ri], gap, coextensive);
            let bound = if loses { best } else { upper.min(best) };
            unresolved = unresolved.max(Some(bound));
        }
        // Allocate paths only for retained indices and the two exclusion
        // keys. The other endpoints never need aligned intervals.
        let mut mapped = [BTreeMap::new(), BTreeMap::new()];
        // Materialization belongs to this pricing pass. A restart must
        // not consume traceback slots for these reconstructible copies.
        let choices = [a, b];
        let mut extra = [Vec::new(), Vec::new()];
        let mut assign = |side: usize, id: usize| {
            *mapped[side].entry(id).or_insert_with(|| {
                let h = views[side][id];
                let c = &choices[side];
                if let Some(index) = h.index {
                    return index;
                }
                let hit = h.build(&self.parts[side], reference);
                extra[side].push(hit);
                c.hits.len() + extra[side].len() - 1
            })
        };
        for (_, i, j, _) in pairs.iter_mut() {
            *i = assign(0, *i);
            *j = assign(1, *j);
        }
        if let Some(t) = &mut discarded {
            t.mates = [assign(0, t.mates[0]), assign(1, t.mates[1])];
        }
        let flags = |m: usize, role| {
            choices[m]
                .hits
                .iter()
                .chain(&extra[m])
                .map(|h| inner_clip(h, &self.parts[m], role))
                .collect::<Vec<_>>()
        };
        let [mut guards_a, mut guards_b] = [flags(0, ReadRole::R1), flags(1, ReadRole::R2)];
        let mut withhold = [guards_a.clone(), guards_b.clone()];
        for m in 0..2 {
            if !guards.uncertain[m] {
                withhold[m].fill(false);
            }
        }
        if !guards.primary[0] {
            guards_a.fill(false);
        }
        if !guards.primary[1] {
            guards_b.fill(false);
        }
        Pricing {
            extra,
            guards_a,
            guards_b,
            discordant,
            discarded,
            unresolved,
            withhold,
        }
    }
}

use std::collections::{BTreeMap, BTreeSet};
type Group = (u64, GenomicOrientation, u8);
type Event = (Group, u64, usize);

#[derive(Clone, Copy)]
struct End {
    group: Group,
    lo: u64,
    hi: u64,
    score: i32,
    inner: bool,
    split: bool,
    index: Option<usize>,
    projection: Option<Projection>,
}
enum Resolved<'a> {
    Cached(&'a Hypothesis),
    New(Hypothesis),
}
impl AsRef<Hypothesis> for Resolved<'_> {
    fn as_ref(&self) -> &Hypothesis {
        match self {
            Self::Cached(h) => h,
            Self::New(h) => h,
        }
    }
}
impl End {
    fn build(self, q: &Query, reference: &CanonicalReference) -> Hypothesis {
        let p = self.projection.unwrap();
        let lo = usize::from(p.trim.max(0) as u8);
        let hi = q.raw.len() - usize::from((-p.trim).max(0) as u8);
        let s = q
            .source(reference, p.arm, p.start as u64 + lo as u64, lo..hi, &[])
            .unwrap();
        Hypothesis::new(self.score, vec![s])
    }
    fn resolve<'a>(
        self,
        c: &'a Choices,
        q: &Query,
        reference: &CanonicalReference,
    ) -> Resolved<'a> {
        match self.index {
            Some(i) => Resolved::Cached(&c.hits[i]),
            None => Resolved::New(self.build(q, reference)),
        }
    }
}

fn ends(c: &Choices, q: &Query, role: ReadRole, reference: &CanonicalReference) -> Vec<End> {
    let mut row = Vec::with_capacity(c.hits.len() + c.projections.len());
    let mut known = BTreeSet::new();
    for (index, h) in c.hits.iter().enumerate() {
        let s = if role == ReadRole::R1 {
            h.sources.last().unwrap()
        } else {
            &h.sources[0]
        };
        let group = (s.contig_id, s.orientation, s.chemistry as u8);
        let lo = s.intervals[0].reference_start;
        let hi = s.intervals.last().unwrap().reference_end();
        if h.sources.len() == 1 && s.intervals.len() == 1 && s.intervals[0].is_match() {
            known.insert((group, lo, hi, s.intervals[0].read_start));
        }
        row.push(End {
            group,
            lo,
            hi,
            score: h.score,
            inner: inner_clip(h, q, role),
            split: h.sources.len() > 1,
            index: Some(index),
            projection: None,
        });
    }
    for &p in &c.projections {
        let left = usize::from(p.trim.max(0) as u8);
        let right = usize::from((-p.trim).max(0) as u8);
        let start = p.start as u64 + left as u64;
        let contigs = reference.contigs();
        let id = contigs.partition_point(|c| c.base_offset <= start) - 1;
        let lo = start - contigs[id].base_offset;
        let len = q.raw.len() - left - right;
        let hi = lo + len as u64;
        let group = (id as u64, p.arm.orientation, p.arm.chemistry as u8);
        let raw = q.raw[if p.arm.orientation == GenomicOrientation::Forward {
            left
        } else {
            q.raw.len() - 1 - left
        }];
        if !known.insert((group, lo, hi, raw)) {
            continue;
        }
        let inner = len >= 24
            && if p.arm.orientation.reverses(role) {
                left >= 3
            } else {
                right >= 3
            };
        row.push(End {
            group,
            lo,
            hi,
            score: i32::from(p.score),
            inner,
            split: false,
            index: None,
            projection: Some(p),
        });
    }
    row.sort_by_key(|h| {
        let contig = &reference.contigs()[h.group.0 as usize];
        (
            Reverse(h.score),
            contig.m5,
            h.lo,
            h.group.1,
            h.group.2,
            &contig.name,
            contig.base_length,
            h.hi,
        )
    });
    row
}

type Edges = (Vec<Event>, Vec<Event>);
fn ordered_edges(views: &[Vec<End>; 2], side: usize) -> Edges {
    let events = |m: usize| {
        let mut v = views[m]
            .iter()
            .enumerate()
            .filter(|(_, h)| usize::from(h.group.1 == GenomicOrientation::Reverse) == side)
            .map(|(i, h)| (h.group, if m == side { h.hi } else { h.lo }, i))
            .collect::<Vec<_>>();
        v.sort_unstable();
        v
    };
    (events(side), events(1 - side))
}

struct Guards {
    primary: [bool; 2],
    uncertain: [bool; 2],
    states: Vec<[bool; 2]>,
}
impl Guards {
    fn new(
        v: &[Vec<End>; 2],
        mode: AnalysisMode,
        gap: u64,
        c: [&Choices; 2],
        edges: &[Edges; 2],
    ) -> Self {
        let mut count = 0u128;
        for (side, (left, right)) in edges.iter().enumerate() {
            let leaders = |m: usize, list: &[Event]| {
                list.iter()
                    .copied()
                    .filter(|&(_, _, i)| v[m][i].score == v[m][0].score)
                    .collect::<Vec<_>>()
            };
            let left = leaders(side, left);
            let right = leaders(1 - side, right);
            let (mut lo, mut hi) = (0, 0);
            for (g, e, _) in left {
                while lo < right.len() && (right[lo].0, right[lo].1) < (g, e) {
                    lo += 1;
                }
                hi = hi.max(lo);
                while hi < right.len() && (right[hi].0, right[hi].1) <= (g, e.saturating_add(gap)) {
                    hi += 1;
                }
                count += (hi - lo) as u128;
            }
        }
        let leaders = v
            .each_ref()
            .map(|r| &r[..r.partition_point(|h| h.score == r[0].score)]);
        let all = count == leaders[0].len() as u128 * leaders[1].len() as u128;
        let any = count > 0;
        let clips = leaders.map(|r| [r.iter().any(|h| h.inner), r.iter().all(|h| h.inner)]);
        let mut states = Vec::new();
        for adjacent in [any, all] {
            for a in clips[0] {
                for b in clips[1] {
                    let d = mode != AnalysisMode::Dna && !adjacent;
                    let state = [d || b, d || a];
                    if !states.contains(&state) {
                        states.push(state);
                    }
                }
            }
        }
        if (0..2).any(|m| c[m].unseen.is_some_and(|u| u >= v[m][0].score)) {
            for p in [[false, false], [true, false], [false, true], [true, true]] {
                if !states.contains(&p) {
                    states.push(p);
                }
            }
        }
        let primary = states[0];
        let uncertain = [0, 1].map(|m| states.iter().any(|s| s[m] != primary[m]));
        Self {
            primary,
            uncertain,
            states,
        }
    }

    fn distance(x: End, y: End) -> i128 {
        if x.group.1 == GenomicOrientation::Forward {
            i128::from(y.lo) - i128::from(x.hi)
        } else {
            i128::from(x.lo) - i128::from(y.hi)
        }
    }
    fn legal(x: End, y: End, gap: u64, state: [bool; 2]) -> bool {
        let d = Self::distance(x, y)
            + 2 * (i128::from(x.inner && state[0]) + i128::from(y.inner && state[1]));
        x.group == y.group && (0..=i128::from(gap)).contains(&d)
    }
    fn kind(&self, x: End, y: End, gap: u64, coextensive: bool) -> PairKind {
        if !coextensive && Self::legal(x, y, gap, self.primary) {
            PairKind::Adjacent
        } else {
            PairKind::Discordant
        }
    }
    fn changes(&self, x: End, y: End, gap: u64, coextensive: bool) -> bool {
        if coextensive || self.states.len() == 1 || x.group != y.group {
            return false;
        }
        let d = Self::distance(x, y);
        if !(-4..=-1).contains(&d) && !(i128::from(gap) - 3..=i128::from(gap)).contains(&d) {
            return false;
        }
        self.states
            .iter()
            .any(|&s| Self::legal(x, y, gap, s) != Self::legal(x, y, gap, self.primary))
    }
}
#[cfg(test)]
#[test]
fn folding_product_tails_preserves_every_mate_exclusion() {
    let mut retained = Vec::new();
    let mut tail = None;
    let mut all = Vec::new();
    for i in 0..39 {
        for j in 0..35 {
            let kind = [PairKind::Discordant, PairKind::Adjacent, PairKind::Shared][(i + j) % 3];
            let p = (Reverse(((i * 19 + j * 37) % 67) as i32), i, j, kind);
            all.push(p);
            retained.push(p);
            if retained.len() == 64 {
                combine(&mut tail, retain_pairs(&mut retained, 32));
            }
        }
    }
    combine(&mut tail, retain_pairs(&mut retained, 32));
    let full = retain_pairs(&mut all, 32).unwrap();
    let actual = tail.unwrap();
    assert_eq!(all, retained);
    for i in 0..39 {
        for j in 0..35 {
            assert_eq!(actual.excluding(i, j), full.excluding(i, j));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::tests::{pair, TEMPLATE};
    use super::*;
    use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
    const ARM: Arm = Arm {
        orientation: GenomicOrientation::Forward,
        chemistry: ChemistryComparison::C2T,
    };

    fn end(lo: u64, inner: bool) -> End {
        End {
            group: (0, ARM.orientation, ARM.chemistry as u8),
            lo,
            hi: lo + 40,
            score: 80,
            inner,
            split: false,
            index: None,
            projection: None,
        }
    }

    #[test]
    fn tied_leaders_guard_the_same_boundaries_in_either_order() {
        let mut v = [
            vec![end(50, true), end(120, false)],
            vec![end(90, true), end(200, false)],
        ];
        for _ in 0..2 {
            let empty = Choices::default();
            let guards = Guards::new(
                &v,
                AnalysisMode::Meth,
                10,
                [&empty, &empty],
                &[0, 1].map(|m| ordered_edges(&v, m)),
            );
            assert_eq!(guards.primary, [true; 2]);
            assert_eq!(guards.uncertain, [true; 2]);
            for d in -6i64..=12 {
                let (x, y) = (end(50, true), end((90 + d) as u64, true));
                assert_eq!(
                    guards.changes(x, y, 10, false),
                    (-4..=-1).contains(&d) || (7..=10).contains(&d)
                );
                assert_eq!(
                    guards.kind(x, y, 10, false) == PairKind::Adjacent,
                    (-4..=6).contains(&d)
                );
                assert!(!guards.changes(x, y, 10, true));
            }
            for side in &mut v {
                side.reverse();
            }
        }
    }

    #[test]
    fn uncertain_inner_votes_do_not_move_displayed_intervals() {
        for role in ReadRole::ALL {
            let mut raw = [None; 2];
            raw[role.index()] = Some(if role == ReadRole::R2 { 39 } else { 0 });
            let mut sources = [emit::source(
                0,
                ARM,
                vec![AlignedInterval {
                    op: MATCH,
                    length: 40,
                    read_start: raw,
                    reference_start: 7,
                }],
            )];
            withhold_inner(&mut sources, role);
            assert_eq!(sources[0].reference_range(), 7..47);
            let withheld: Vec<_> = sources[0]
                .read_ranges(role)
                .filter(|(i, _)| !i.is_certain())
                .map(|(_, r)| r)
                .collect();
            assert_eq!(withheld.as_slice(), std::slice::from_ref(&(38..40)));
        }
    }

    #[test]
    fn late_concordant_projection_uses_cached_scores_across_fasta_orders() {
        for reversed in [false, true] {
            let dir = tempfile::tempdir().unwrap();
            let fasta = dir.path().join("ref.fa");
            let root = dir.path().join("ref");
            let mut genome = Vec::new();
            for i in 0..80 {
                let id = if reversed { 79 - i } else { i };
                genome.extend(format!(">copy{id:02}\n").bytes());
                genome.extend(TEMPLATE);
                genome.push(b'\n');
            }
            std::fs::write(&fasta, genome).unwrap();
            crate::reference::prepare_reference(&fasta, &root).unwrap();
            let reference = CanonicalReference::open(&root).unwrap();
            let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
            let ctx = MapperRunContext {
                mode: AnalysisMode::MethDirectional,
                reference: &reference,
                index: &[],
                interpreter,
            };
            let batch = pair(TEMPLATE, 75, &[]);
            let raw = batch.fragment(0).unwrap();
            let job = Job::new(raw, interpreter.interpret_meth(raw));
            let mut choices = [Choices::default(), Choices::default()];
            for c in reference.contigs() {
                let x = c.base_offset;
                choices[0]
                    .projections
                    .push(Projection::new(147, ARM, x as i64, 0));
                if c.name == "copy79" {
                    choices[1]
                        .projections
                        .push(Projection::new(149, ARM, (x + 85) as i64, 0));
                }
            }
            let mut pairs = Vec::new();
            let mut paths = Paths::default();
            let price = job.price_pairs(ctx, 10, false, choices.each_mut(), &mut paths, &mut pairs);
            assert_eq!(pairs[0].0 .0, 296);
            assert_eq!(pairs[0].3, PairKind::Adjacent);
            assert!(choices[0].hits.is_empty());
            let s = &price.extra[0][pairs[0].1].sources[0];
            assert_eq!(reference.contigs()[s.contig_id as usize].name, "copy79");
            assert!(paths.shared_scores.is_empty());
            assert!(price.extra[0].len() <= witnesses() + 1);
            assert_eq!(price.unresolved, Some(296 + price.discordant));
            let winner = price.extra[0]
                .iter()
                .min_by(|a, b| emit::compare(&reference, a, b))
                .unwrap();
            assert_eq!(
                reference.contigs()[winner.sources[0].contig_id as usize].name,
                "copy00"
            );
        }
    }
}
