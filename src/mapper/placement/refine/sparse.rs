//! Each line contains matches with a fixed reference minus query offset.
//! A gap changes that offset. A new source can start after the best
//! earlier endpoint, including after intervening non-genomic sequence.
use super::exact::{linked, refine_path, RefinementScratch};
use super::*;
use crate::mapper::align::UNREACHABLE;
use std::collections::VecDeque;

mod prune;

const NONE: usize = usize::MAX;
#[derive(Clone, Copy)]
struct Edge {
    line: usize,
    back: usize,
    cost: i64,
}

struct Line<'a> {
    window: &'a PreparedWindow<'a>,
    scores: &'a [[i64; 5]],
    shift: isize,
    incoming: Vec<Edge>,
}

impl Line<'_> {
    /// Coordinate of q=0 along the molecule, increasing on both strands.
    fn origin(&self) -> i128 {
        let d = &self.window.domain;
        let start = match d.orientation {
            GenomicOrientation::Forward => i128::from(d.start),
            GenomicOrientation::Reverse => -i128::from(d.end),
        };
        start + self.shift as i128
    }

    fn route(&self) -> (GenomicOrientation, ComparisonPolicy) {
        (
            self.window.domain.orientation,
            self.window.domain.comparison,
        )
    }

    fn ends_on(&self, old: &Component) -> bool {
        let d = &self.window.domain;
        if old.span.orientation != d.orientation
            || old.span.contig != d.contig
            || old.comparison != d.comparison
        {
            return false;
        }
        let end = match d.orientation {
            GenomicOrientation::Forward => i128::from(old.span.end),
            GenomicOrientation::Reverse => -i128::from(old.span.start),
        };
        self.origin() == end - old.end as i128
    }
}

#[derive(Clone, Copy)]
struct Path {
    score: i64,
    /// Score at entry into this source, including any change of source.
    before: i64,
    first: usize,
    start: usize,
    parent: usize,
    tied_start: usize,
}

impl Path {
    const EMPTY: Self = Self {
        score: UNREACHABLE,
        before: 0,
        first: 0,
        start: 0,
        parent: NONE,
        tied_start: NONE,
    };

    fn choose(&mut self, other: &Self, score: i64) {
        if score > self.score {
            *self = *other;
            self.score = score;
        } else if score == self.score
            && other.first == self.first
            && other.parent == self.parent
            && other.start != self.start
        {
            // Two affine starts can merge at the very same diagonal and
            // endpoint. Keep a second identity without duplicating CIGARs.
            self.tied_start = if other.start < self.start {
                let previous_start = self.start;
                *self = *other;
                self.score = score;
                previous_start
            } else {
                other.start
            };
        }
    }
}

#[derive(Clone, Copy)]
struct End {
    path: Path,
    line: usize,
    q: usize,
    r: usize,
    score: i64,
}

impl End {
    const EMPTY: Self = Self {
        path: Path::EMPTY,
        line: 0,
        q: 0,
        r: 0,
        score: UNREACHABLE,
    };
}

fn trace(
    mut end: End,
    lines: &[Line<'_>],
    previous: &[End],
    relation: RelationKey,
    out: &mut Vec<Ranked>,
    length: usize,
) {
    let score = end.score;
    let mut components = Vec::with_capacity(length);
    let mut tie = None;
    loop {
        let d = &lines[end.line].window.domain;
        let path = end.path;
        if path.tied_start != NONE {
            tie = Some((components.len(), d.span(path.tied_start, end.r + 1)));
        }
        components.push(Component {
            first: path.first,
            end: end.q + 1,
            span: d.span(path.start, end.r + 1),
            comparison: d.comparison,
            score: path.score - path.before,
        });
        if path.parent == NONE {
            break;
        }
        end = previous[path.parent];
    }
    components.reverse();
    if let Some((reverse_index, span)) = tie {
        let mut alternate = components.clone();
        let index = alternate.len() - 1 - reverse_index;
        alternate[index].span = span;
        out.push(Ranked {
            score,
            relation,
            components: alternate,
        });
    }
    out.push(Ranked {
        score,
        relation,
        components,
    });
}

/// Offset from a query position on `right` to the last one on `left` that
/// lies before it on the molecule, if the lines can belong to one source.
fn mate_offset(left: &Line<'_>, right: &Line<'_>, length: usize, max_gap: i128) -> Option<i128> {
    let (l, r) = (&left.window.domain, &right.window.domain);
    if l.contig != r.contig || l.orientation != r.orientation || l.comparison != r.comparison {
        return None;
    }
    let delta = right.origin() - left.origin() - 1;
    (length as i128 + delta > 0 && delta < max_gap).then_some(delta)
}

/// For an unread middle, a compatible end of R1 may precede its highest
/// scoring end. Sweep the admissible coordinate interval once per pair of
/// diagonals, keeping the best *compatible* prefix for each R2 start.
fn mate_joins(
    lines: &[Line<'_>],
    left: usize,
    previous: &[End],
    cut: usize,
    length: usize,
    max_mate_gap: u64,
) -> Vec<usize> {
    let max_gap = i128::from(max_mate_gap);
    let mut joins = vec![NONE; (lines.len() - left) * (length - cut)];
    let mut active = VecDeque::<usize>::with_capacity(cut);
    for (j, right) in lines[left..].iter().enumerate() {
        for (i, first) in lines[..left].iter().enumerate() {
            let Some(delta) = mate_offset(first, right, length, max_gap) else {
                continue;
            };
            let mut next = 0;
            active.clear();
            for q in cut..length {
                let last = q as i128 + delta;
                let earliest = last - max_gap;
                while next < cut && next as i128 <= last {
                    let pos = next * left + i;
                    next += 1;
                    let incoming = previous[pos].score;
                    if incoming == UNREACHABLE {
                        continue;
                    }
                    while active
                        .back()
                        .is_some_and(|&p| previous[p].score <= incoming)
                    {
                        active.pop_back();
                    }
                    active.push_back(pos);
                }
                while active
                    .front()
                    .is_some_and(|&p| (previous[p].q as i128) < earliest)
                {
                    active.pop_front();
                }
                if let Some(&p) = active.front() {
                    let best = &mut joins[(q - cut) * (lines.len() - left) + j];
                    if *best == NONE || previous[p].score > previous[*best].score {
                        *best = p;
                    }
                }
            }
        }
    }
    joins
}

struct Lattice<'a> {
    lines: Vec<Line<'a>>,
    rows: usize,
    left: usize,
    relation: &'a Relation,
    policy: WholeFragmentScorePolicy,
}

impl<'a> Lattice<'a> {
    fn new(
        prepared: &'a PreparedRelation,
        windows: &'a [PreparedWindow<'a>],
        diagonals: &[Vec<isize>],
        policy: WholeFragmentScorePolicy,
    ) -> Self {
        let stride = diagonals.iter().map(Vec::len).sum();
        let mut lines = Vec::with_capacity(stride);
        let mut rows = 2;
        let max_gap = policy.competitive_gap();
        for (window, shifts) in windows.iter().zip(diagonals) {
            let base = lines.len();
            let scores = &prepared.emissions(&window.domain).rows;
            for &shift in shifts {
                let mut incoming = Vec::with_capacity(shifts.len().saturating_sub(1));
                for (i, &from) in shifts.iter().enumerate() {
                    let gap = shift.abs_diff(from);
                    if gap == 0 || gap > max_gap {
                        continue;
                    }
                    let advance = 1 + if from > shift { gap } else { 0 };
                    if advance >= prepared.relation.length {
                        continue;
                    }
                    rows = rows.max(advance + 1);
                    incoming.push(Edge {
                        line: base + i,
                        back: advance * stride,
                        cost: policy.gap_cost(gap),
                    });
                }
                lines.push(Line {
                    window,
                    scores,
                    shift,
                    incoming,
                });
            }
        }
        let left = lines.partition_point(|l| l.window.domain.mate == 0);
        Self {
            lines,
            rows,
            left,
            relation: &prepared.relation,
            policy,
        }
    }

    /// The best paths, and what is known about others that were left out.
    fn paths(
        &self,
        mapper: &Mapper<'_>,
        excluded: Option<&Component>,
        memory: &mut MemoryAccount,
        base: usize,
    ) -> Result<(Vec<Ranked>, Option<CoarseDrop>), MapperError> {
        let max_mate_gap = mapper.windows.max_mate_gap;
        let r = self.relation;
        let policy = self.policy;
        let restart = policy.segment_open_cost as i64;
        let stride = self.lines.len();
        let grid_len = stride * self.rows;
        let mut grid = vec![Path::EMPTY; grid_len];
        let mut ends = vec![End::EMPTY; stride];
        let cut = r.boundary.unwrap_or(r.length);
        let paired = 0 < self.left && self.left < stride;
        let left_cells = if paired { self.left * cut } else { 0 };
        let mut previous = Vec::with_capacity(left_cells + r.length + stride);
        previous.resize(left_cells, End::EMPTY);
        let mut joins = Vec::new();
        let mut unlinked = NONE;
        // Each end yields one path and at most one tied start.
        let mut out = Vec::with_capacity(2 * stride);
        let mut components = 0;
        let banned: Vec<_> = self
            .lines
            .iter()
            .map(|l| excluded.filter(|c| l.ends_on(c)))
            .collect();
        for (range, indices) in [(0..cut, 0..self.left), (cut..r.length, self.left..stride)] {
            if indices.is_empty() {
                continue;
            }
            if range.start > 0 && paired {
                joins = mate_joins(
                    &self.lines,
                    self.left,
                    &previous,
                    cut,
                    r.length,
                    max_mate_gap,
                );
            }
            let mut peak = NONE;
            let mut offset = (range.start % self.rows) * stride;
            let mut available_back = 0;
            for q in range.clone() {
                let previous_offset = if offset == 0 { grid_len } else { offset } - stride;
                let clip = policy.clip_cost(q - range.start);
                let end_clip = policy.clip_cost(range.end - q - 1);
                let mut before = -clip - policy.clip_cost(range.start);
                let mut parent = NONE;
                if unlinked != NONE && previous[unlinked].score - restart - clip > before {
                    parent = unlinked;
                    before = previous[parent].score - restart - clip;
                }
                // Only completed rows can supply a new source. Skipping
                // between its predecessor and q represents the junction insert.
                if peak != NONE && previous[peak].score - restart > before {
                    parent = peak;
                    before = previous[parent].score - restart;
                }
                let mut row = End::EMPTY;
                for i in indices.clone() {
                    let line = &self.lines[i];
                    let col = (q as isize + line.shift) as usize;
                    if col >= line.window.classes.len() {
                        grid[offset + i] = Path::EMPTY;
                        continue;
                    }
                    let mut start_score = before;
                    let mut start_parent = parent;
                    if !joins.is_empty() {
                        let j = joins[(q - cut) * (stride - self.left) + i - self.left];
                        if j != NONE && previous[j].score - clip > start_score {
                            start_score = previous[j].score - clip;
                            start_parent = j;
                        }
                    }
                    // A continuation starts in an earlier row and therefore
                    // cannot tie the restart at the same first observation.
                    let continuation = &grid[previous_offset + i];
                    let mut path = if q > range.start && continuation.score > start_score {
                        *continuation
                    } else {
                        Path {
                            score: start_score,
                            before: start_score,
                            first: q,
                            start: col,
                            parent: start_parent,
                            tied_start: NONE,
                        }
                    };
                    if q > range.start {
                        for edge in &line.incoming {
                            if edge.back > available_back {
                                continue;
                            }
                            // The edge travels fewer than one full rotation.
                            let from = if offset < edge.back {
                                offset + grid_len
                            } else {
                                offset
                            } - edge.back;
                            let next = &grid[from + edge.line];
                            path.choose(next, next.score - edge.cost);
                        }
                    }
                    if path.score == UNREACHABLE {
                        grid[offset + i] = Path::EMPTY;
                        continue;
                    }
                    path.score += line.scores[q][line.window.class(col)];
                    grid[offset + i] = path;
                    // Shifting the cut within the same source is a local
                    // boundary ambiguity. Seek a different genomic assignment.
                    if banned[i].is_some_and(|c| c.first <= q && path.first < c.end) {
                        continue;
                    }
                    let mut end = End {
                        path,
                        line: i,
                        q,
                        r: col,
                        score: path.score,
                    };
                    if end.score > row.score {
                        row = end;
                    }
                    end.score -= end_clip;
                    if paired && range.start == 0 {
                        previous[q * self.left + i] = end;
                    }
                    if end.score >= ends[i].score {
                        ends[i] = end;
                    }
                }
                if row.score != UNREACHABLE && (peak == NONE || row.score > previous[peak].score) {
                    peak = previous.len();
                    previous.push(row);
                }
                offset += stride;
                if offset == grid_len {
                    offset = 0;
                }
                available_back += stride;
            }
            for i in indices {
                let mut end = ends[i];
                if end.score == UNREACHABLE {
                    continue;
                }
                if paired
                    && i < self.left
                    && (unlinked == NONE || end.score > previous[unlinked].score)
                {
                    unlinked = previous.len();
                    previous.push(end);
                }
                end.score -= policy.clip_cost(r.length - range.end);
                // Count before allocating, including a possible second identity.
                let mut path = end.path;
                let mut length = 1;
                let mut tied = path.tied_start != NONE;
                while path.parent != NONE {
                    path = previous[path.parent].path;
                    length += 1;
                    tied |= path.tied_start != NONE;
                }
                components += length * if tied { 2 } else { 1 };
                let bytes = base + components * size_of::<Component>();
                if bytes > memory.accounted_bytes {
                    memory.ensure(bytes)?;
                }
                trace(end, &self.lines, &previous, r.identity, &mut out, length);
            }
        }
        let dropped = CoarseDrop::rank(mapper, &mut out);
        Ok((out, dropped))
    }
}

/// Paths that were left out before their refinement.
struct CoarseDrop {
    /// The best path at that time.
    leader: Ranked,
    /// Those of its sources that one of them could change, by index.
    changed: u64,
    /// Whether it has more sources than can be told apart.
    all: bool,
}

impl CoarseDrop {
    fn rank(mapper: &Mapper<'_>, paths: &mut Vec<Ranked>) -> Option<Self> {
        let mut changed = 0_u64;
        let mut all = false;
        let omitted = mapper.rank_witnesses_with(paths, |relation, leader, groups, path| {
            all |= groups.len() > u64::BITS as usize;
            for (index, group) in groups.iter().enumerate().take(u64::BITS as usize) {
                let source = &leader.components[group.clone()];
                if changed & (1 << index) == 0
                    && (!mapper.keeps_assignment(relation, source, path)
                        || can_merge_into(relation, source, path))
                {
                    changed |= 1 << index;
                }
            }
        });
        omitted.map(|_| Self {
            leader: paths[0].clone(),
            changed,
            all,
        })
    }

    /// What this means for the ranked paths after their refinement, which can
    /// change the best path or prefer another.
    fn overflow(&self, refined: &[Ranked]) -> Overflow {
        let leads = (refined.first()).is_some_and(|p| p.cmp_identity(&self.leader).is_eq());
        Overflow {
            coarse_all: self.all || !leads,
            coarse_changed: self.changed,
            ..Overflow::default()
        }
    }
}

/// Whether the refinement could join components of a path of this relation
/// where they could take in a piece of the source.
fn can_merge_into(relation: &Relation, source: &[Component], path: &Ranked) -> bool {
    let second = |c: &Component| relation.boundary.is_some_and(|b| b <= c.first);
    path.components.windows(2).any(|pair| {
        linked(relation, &pair[0], &pair[1])
            && source.iter().any(|c| {
                c.span.contig == pair[0].span.contig
                    && c.span.orientation == pair[0].span.orientation
                    && c.comparison == pair[0].comparison
                    && second(c) == second(&pair[0])
            })
    })
}

/// What the memory for a set of diagonals depends on.
struct Size {
    lines: usize,
    /// Lines of the first mate.
    left: usize,
    edges: usize,
}

impl Size {
    fn new(windows: &[PreparedWindow<'_>], diagonals: &[Vec<isize>]) -> Self {
        let lines = |mate: Option<u8>| {
            (windows.iter().zip(diagonals))
                .filter(|(w, _)| mate.is_none_or(|mate| w.domain.mate == mate))
                .map(|(_, v)| v.len())
                .sum()
        };
        Self {
            lines: lines(None),
            left: lines(Some(0)),
            edges: (diagonals.iter())
                .map(|v| v.len() * v.len().saturating_sub(1))
                .sum(),
        }
    }

    fn lattice_bytes(&self) -> usize {
        self.lines * size_of::<Line>() + self.edges * size_of::<Edge>()
    }

    /// Two identities per line, initially with one component per mate.
    /// Traceback increases the reservation for more fragmented paths.
    fn witness_bytes(&self) -> usize {
        2 * self.lines * (size_of::<Ranked>() + 2 * size_of::<Component>())
    }

    /// Search for the paths through the lines and refine them.
    fn paths_bytes(&self, prep: &PreparedRelation, policy: WholeFragmentScorePolicy) -> usize {
        let (count, n) = (self.lines, prep.relation.length);
        let cut = (prep.relation.boundary).filter(|_| 0 < self.left && self.left < count);
        let joins = cut.map_or(0, |cut| {
            ((count - self.left) * (n - cut) + cut) * size_of::<usize>()
        });
        count
            * (size_of::<End>()
                + size_of::<Option<&Component>>()
                + (2 + policy.competitive_gap().min(n)) * size_of::<Path>())
            + (self.left * cut.unwrap_or(0) + n + count) * size_of::<End>()
            + joins
            // Refinement table, coarse leader and exclusion primary.
            + n * (size_of::<(i64, usize, Component)>() + 2 * size_of::<Component>())
            + 2 * count * size_of::<Ranked>()
    }
}

/// The ranked witnesses of one relation, and the domains that were left out.
#[derive(Default)]
pub(in crate::mapper::placement) struct Solution {
    pub paths: Vec<Ranked>,
    pub overflow: Overflow,
    pub unsolved: Unsolved,
    pub credit: Option<MemoryCredit>,
}

impl Solution {
    fn funded(
        memory: &mut MemoryAccount,
        paths: Vec<Ranked>,
        overflow: Overflow,
        unsolved: Unsolved,
    ) -> Self {
        let bytes = witness_bytes(&paths) + unsolved.bytes();
        let credit = memory
            .split_off_bytes(bytes)
            .expect("search reserved the returned witnesses and omitted competitors");
        Self {
            paths,
            overflow,
            unsolved,
            credit: Some(credit),
        }
    }
}

pub(in crate::mapper::placement) fn solve(
    mapper: &Mapper<'_>,
    prep: &PreparedRelation,
    windows: &[PreparedWindow<'_>],
    diagonals: &[Vec<isize>],
) -> Result<Solution, MapperError> {
    let count: usize = diagonals.iter().map(Vec::len).sum();
    if count == 0 {
        return Ok(Solution::default());
    }
    let n = prep.relation.length;
    let mut memory =
        MemoryAccount::new(&mapper.memory.budget, mapper.memory.progress_reserve_bytes);
    let width = windows.iter().map(|w| w.classes.len()).max().unwrap_or(0);
    let size = Size::new(windows, diagonals);
    // Shared by all searches of this relation.
    let shared = RefinementScratch::bytes(width) + 2 * count * size_of::<(Component, i64)>();
    let search = |size: &Size| size.lattice_bytes() + size.paths_bytes(prep, mapper.policy);
    let full = shared + search(&size) + 4 * count * size_of::<Component>();
    let base = shared + size.lattice_bytes();
    // A discordant overlap can become concordant when just one mate
    // changes. The joint row permutation in the light passes cannot
    // bound that gain, so keep every domain for the exact search.
    let estimated = prune::applies(windows.len(), n)
        && (mapper.windows.mode == crate::mapper::model::AnalysisMode::Dna
            || !mapper.profiles.conflicting_states(&prep.relation));
    let passes = if estimated {
        base + size.estimate_bytes(prep, windows.len())
    } else {
        0
    };
    memory.ensure(full.max(passes))?;
    let all = Lattice::new(prep, windows, diagonals, mapper.policy);
    let estimate = estimated
        .then(|| all.estimate(diagonals.len(), mapper.windows.max_mate_gap))
        .flatten();
    let mut scores = Vec::with_capacity(2 * count);
    let mut scratch = RefinementScratch::new(width);
    let mut evaluate = |lattice: &Lattice<'_>,
                        excluded: Option<&Component>,
                        memory: &mut MemoryAccount,
                        bytes: usize| {
        let (mut paths, dropped) = lattice.paths(mapper, excluded, memory, bytes)?;
        let mut max_gain = 0_i64;
        for p in &mut paths {
            max_gain = max_gain.max(refine_path(
                &mut scratch,
                &mut scores,
                p,
                prep,
                windows,
                mapper.policy,
            ));
        }
        let checked_score = mapper.rank_witnesses(&mut paths);
        let overflow = Overflow {
            checked_score,
            ..dropped.map_or_else(Overflow::default, |dropped| dropped.overflow(&paths))
        };
        Ok::<_, MapperError>((paths, overflow, max_gain))
    };
    let mut witnesses = |lattice: &Lattice<'_>, memory: &mut MemoryAccount, bytes: usize| {
        let (mut paths, mut overflow, mut max_gain) = evaluate(lattice, None, memory, bytes)?;
        if let Some(primary) = paths.first().filter(|p| p.components.len() > 1).cloned() {
            // At a source change only one prefix survives. Exclude its exit
            // diagonal from the join, leaving cells reachable on the way to
            // other endpoints. Competitors may start on the same diagonal.
            for c in &primary.components[..primary.components.len() - 1] {
                // Excluding the only line across the entire first mate
                // leaves at most the second mate's emission bound.
                if lattice.lines.len() == 2
                    && lattice.left == 1
                    && c.first == 0
                    && Some(c.end) == prep.relation.boundary
                {
                    let left = prep.emissions(&lattice.lines[0].window.domain).upper(c);
                    let upper = prep.interior_upper - left.score - mapper.policy.clip_cost(c.end);
                    if mapper.negligible(primary.score, upper) {
                        continue;
                    }
                }
                // Earlier exclusions may have retained extra source competitors.
                // Allow the old and new path buffers to coexist during the merge.
                let retained = witness_bytes(&paths);
                let merge = (paths.len() + 2 * lattice.lines.len()) * size_of::<Ranked>();
                let next = bytes + retained + merge;
                memory.ensure(memory.accounted_bytes.max(next))?;
                let (other_paths, other_overflow, other_gain) =
                    evaluate(lattice, Some(c), memory, next)?;
                max_gain = max_gain.max(other_gain);
                mapper.merge_witnesses(
                    (&mut paths, &mut overflow),
                    (other_paths, other_overflow),
                    0,
                );
            }
        }
        Ok::<_, MapperError>((paths, overflow, max_gain))
    };
    if let Some(mut estimate) = estimate {
        let mut best = estimate.best;
        while let Some(pruned) = estimate.prune(mapper, diagonals, best) {
            // The passes can run again next to the witnesses of the search.
            let kept = Size::new(windows, &pruned.diagonals);
            let again = passes + kept.lattice_bytes();
            let bytes = base + estimate.bytes(&pruned) + search(&kept);
            memory.ensure(full.max(again + kept.witness_bytes()).max(bytes))?;
            let lattice = Lattice::new(prep, windows, &pruned.diagonals, mapper.policy);
            let (paths, overflow, max_gain) = witnesses(&lattice, &mut memory, bytes)?;
            memory.ensure(memory.accounted_bytes.max(again + witness_bytes(&paths)))?;
            let Some(first) = paths.first() else { break };
            let sources = first.components.iter();
            all.relax(
                &mut estimate,
                sources.map(|c| (c.span.orientation, c.comparison)),
            );
            let bound = estimate.bound(&pruned);
            // The estimate bounds coarse paths, before exact refinement.
            let coarse_first = first.score.saturating_sub(max_gain);
            if mapper.negligible(coarse_first, bound) {
                let unsolved = estimate.unsolved(&pruned, bound);
                return Ok(Solution::funded(&mut memory, paths, overflow, unsolved));
            }
            // Other domains can come close if the solution has retained cytosines.
            // Keep the domains that could compete with it.
            let next_best = best.min(coarse_first);
            if next_best == best {
                break;
            }
            best = next_best;
        }
    }
    let (paths, overflow, _) = witnesses(&all, &mut memory, shared + search(&size))?;
    Ok(Solution::funded(
        &mut memory,
        paths,
        overflow,
        Unsolved::default(),
    ))
}
