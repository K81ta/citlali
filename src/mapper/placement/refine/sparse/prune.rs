//! Leave out domains that cannot come near the best placement. The best score
//! of a path through each line follows from two passes without traceback.
use super::*;
use crate::mapper::align::MethConversion;

/// Scores in units of 2^-16 nats. Narrow integers let the rows vectorize.
type Score = i32;
const SHIFT: u32 = 16;
/// Outside a window. No sum over an accepted length makes up for this.
const OUTSIDE: Score = -(1 << 29);
const MAX_LENGTH: usize = 1 << 12;
/// The exact lattice handles a few domains as fast as it would drop them.
const MIN_DOMAINS: usize = 3;

/// Whether the domains are compared by their estimates first.
fn applies(domains: usize, n: usize) -> bool {
    #[cfg(test)]
    if tests::DISABLED.get() {
        return false;
    }
    domains >= MIN_DOMAINS && n <= MAX_LENGTH
}

impl Size {
    /// The passes and what they leave behind. A vector that grows can take
    /// three times its length while it moves.
    pub(super) fn estimate_bytes(
        &self,
        mapper: &Mapper<'_>,
        prep: &PreparedRelation,
        domains: usize,
    ) -> usize {
        let n = prep.relation.length;
        let (left, right) = (self.left, self.lines - self.left);
        let cut = prep.relation.boundary.unwrap_or(n);
        // Emissions, a forward pass, a backward pass, which then holds the
        // values of each observation, and its exits.
        4 * (left * cut + right * (n - cut) + n) * size_of::<Score>()
            + self.edges * size_of::<Step>()
            + 3 * left * right * size_of::<Join>()
            + self.lines
                * (2 * size_of::<Score>()
                    + 2 * size_of::<i64>()
                    + size_of::<isize>()
                    + 3 * size_of::<usize>())
            + domains * (size_of::<Vec<isize>>() + 3 * size_of::<std::ops::Range<usize>>())
            + 3 * Unsolved::room(0, domains)
            + Unsolved::room(mapper.profiles.raw_length(), 0)
    }
}

/// Costs are rounded down and rewards up, so that no path is underrated.
fn narrow(cost: i64) -> Score {
    (cost >> SHIFT) as Score
}

fn reward(score: i64) -> Score {
    -narrow(-score)
}

fn widen(score: Score) -> i64 {
    i64::from(score) << SHIFT
}

/// The conversion of the fragment strand that aligns on this route.
fn fragment_conversion(
    (orientation, comparison): (GenomicOrientation, ComparisonPolicy),
) -> Option<MethConversion> {
    let ComparisonPolicy::Meth(conversion) = comparison else {
        return None;
    };
    let forward = orientation == GenomicOrientation::Forward;
    Some(if forward == (conversion == MethConversion::C2T) {
        MethConversion::C2T
    } else {
        MethConversion::G2A
    })
}

/// For each emission class, the class that would score the same if the
/// methylated cytosines of the fragment had been read as unmethylated.
fn other_state(conversions: &[MethConversion], orientation: GenomicOrientation) -> [usize; 5] {
    let forward = orientation == GenomicOrientation::Forward;
    let mut classes = [0, 1, 2, 3, 4];
    for &conversion in conversions {
        if forward == (conversion == MethConversion::C2T) {
            classes[3] = 1;
        } else {
            classes[0] = 2;
        }
    }
    classes
}

pub(super) struct Pruned {
    /// The dropped domains have none.
    pub diagonals: Vec<Vec<isize>>,
    /// The lines of each dropped domain.
    dropped: Vec<std::ops::Range<usize>>,
}

struct Step {
    to: usize,
    from: usize,
    advance: usize,
    cost: Score,
}

/// The lines of one mate over its observations.
struct Half<'a> {
    lines: usize,
    length: usize,
    first: usize,
    emissions: Vec<Score>,
    steps: Vec<Step>,
    clip: Score,
    restart: Score,
    /// Periodic inserts that can score more than others.
    periods: &'a [periodic::Period],
}

/// Best scores of the paths that end on each line, by observation, in the
/// direction of a pass.
#[derive(Default)]
struct Pass {
    rows: Vec<Score>,
    maxima: Vec<Score>,
}

/// What a pass over one mate leaves for the other.
struct Entry {
    start: Score,
    /// Best path that left each line of the mate, up to each observation.
    exits: Vec<Score>,
    lines: usize,
    length: usize,
}

/// Lines of the two mates that can belong to one source, and the offset
/// between them on the molecule.
#[derive(Clone, Copy)]
struct Join {
    lines: [usize; 2],
    offset: i128,
}

impl Half<'_> {
    /// Cost of leaving out the observations before, or after, the k-th.
    fn clip(&self, k: usize) -> Score {
        if k == 0 {
            0
        } else {
            self.clip
        }
    }

    fn pass(&self, reverse: bool, entry: Option<&Entry>, joins: &[Join]) -> Pass {
        let (n, width) = (self.length, self.lines);
        let first = entry.map_or(0, |entry| entry.start);
        let mut rows = vec![0; n * width];
        let mut maxima = Vec::with_capacity(n);
        let mut peak = OUTSIDE;
        let mut inserts = vec![OUTSIDE; self.periods.len()];
        for k in 0..n {
            let q = if reverse { n - 1 - k } else { k };
            let mut start = (first - self.clip(k)).max(peak - self.restart);
            for (period, best) in self.periods.iter().zip(&mut inserts) {
                let length = period.length;
                if k <= 2 * length {
                    break;
                }
                // An insert from s to e scores prefix[e] - prefix[s + length].
                let prefix = |i: usize| period.prefix[self.first + i];
                let (before, after) = if reverse {
                    (prefix(q + 1 + 2 * length), -prefix(q + 1 + length))
                } else {
                    (-prefix(q - length), prefix(q))
                };
                *best = (*best).max(maxima[k - 2 * length - 1] + reward(before));
                start = start.max(*best + reward(after) - narrow(period.open) - self.restart);
            }
            let (done, rest) = rows.split_at_mut(k * width);
            let row = &mut rest[..width];
            if k == 0 {
                row.fill(start);
            } else {
                for (cell, &previous) in row.iter_mut().zip(&done[(k - 1) * width..]) {
                    *cell = previous.max(start);
                }
            }
            for step in self.steps.iter().filter(|s| s.advance <= k) {
                let (to, from) = if reverse {
                    (step.from, step.to)
                } else {
                    (step.to, step.from)
                };
                let score = done[(k - step.advance) * width + from] - step.cost;
                row[to] = row[to].max(score);
            }
            if let Some(entry) = entry {
                for join in joins {
                    let [mut from, mut to] = join.lines;
                    if reverse {
                        std::mem::swap(&mut from, &mut to);
                    }
                    // Overlapping mates cannot both keep the bases they share.
                    let last = (entry.length + k) as i128 + join.offset;
                    if last >= 0 {
                        let last = last.min(entry.length as i128 - 1) as usize;
                        let score = entry.exits[last * entry.lines + from] - self.clip(k);
                        row[to] = row[to].max(score);
                    }
                }
            }
            let mut best = OUTSIDE;
            for (cell, &emission) in row.iter_mut().zip(&self.emissions[q * width..]) {
                *cell += emission;
                best = best.max(*cell);
            }
            peak = peak.max(best);
            maxima.push(best);
        }
        Pass { rows, maxima }
    }

    /// How the other mate can continue the paths of a pass.
    fn leave(&self, pass: &Pass, joins: &[Join]) -> Option<Entry> {
        let n = self.length;
        let best = (pass.maxima.iter().enumerate())
            .map(|(k, &score)| score - self.clip(n - 1 - k))
            .max()?;
        let mut exits = Vec::new();
        if !joins.is_empty() {
            exits.reserve_exact(n * self.lines);
            let mut row = vec![OUTSIDE; self.lines];
            for (k, cells) in pass.rows.chunks_exact(self.lines).enumerate() {
                let clip = self.clip(n - 1 - k);
                for (exit, &cell) in row.iter_mut().zip(cells) {
                    *exit = (*exit).max(cell - clip);
                }
                exits.extend_from_slice(&row);
            }
        }
        Some(Entry {
            start: (best - self.restart).max(-self.clip),
            exits,
            lines: self.lines,
            length: n,
        })
    }
}

/// Best scores of the complete paths through the lines.
#[derive(Default)]
struct Through {
    lines: Vec<i64>,
    /// The same by observation, for each mate and from its last one backward.
    rows: [Vec<Score>; 2],
}

/// What the light passes know about the lines of a lattice.
pub(super) struct Estimate<'a> {
    /// Best score of a complete path through each line. A cytosine that was
    /// read as methylated matches either state here. If the CpGs of the source
    /// had been read as unmethylated, the source would keep its score, but a
    /// copy with TpG would gain. No copy that then comes close may be dropped.
    through: Through,
    /// Score of the best path that ends on the line, as the read is.
    ending: Vec<i64>,
    pub best: i64,
    /// The conversions whose states `through` allows for.
    conversions: Vec<MethConversion>,
    halves: [Half<'a>; 2],
    joins: Vec<Join>,
    forward: [Pass; 2],
}

fn forward(halves: &[Half<'_>; 2], joins: &[Join]) -> [Pass; 2] {
    let [left, right] = halves;
    let first = left.pass(false, None, &[]);
    let second = right.pass(false, left.leave(&first, joins).as_ref(), joins);
    [first, second]
}

fn through(halves: &[Half<'_>; 2], forward: &[Pass; 2], joins: &[Join]) -> Through {
    let [left, right] = halves;
    let last = right.pass(true, None, &[]);
    let first = left.pass(true, right.leave(&last, joins).as_ref(), joins);
    let mut rows = [first.rows, last.rows];
    let mut lines = Vec::with_capacity(left.lines + right.lines);
    for ((half, forward), rows) in halves.iter().zip(forward).zip(&mut rows) {
        let width = half.lines;
        let mut total = vec![OUTSIDE; width];
        for k in 0..half.length {
            let row = &forward.rows[k * width..][..width];
            let rest = &mut rows[(half.length - 1 - k) * width..][..width];
            let emissions = &half.emissions[k * width..][..width];
            for i in 0..width {
                rest[i] += row[i] - emissions[i];
                total[i] = total[i].max(rest[i]);
            }
        }
        lines.extend(total.into_iter().map(widen));
    }
    Through { lines, rows }
}

/// Best score of the complete paths that end on each line.
fn ending(halves: &[Half<'_>; 2], forward: &[Pass; 2]) -> Vec<i64> {
    let mut ending = Vec::with_capacity(halves.iter().map(|half| half.lines).sum());
    for (mate, half) in halves.iter().enumerate() {
        // A path that ends in R1 leaves R2 unaligned.
        let unread = if mate == 0 { halves[1].length } else { 0 };
        let mut end = vec![OUTSIDE; half.lines];
        for (k, row) in forward[mate]
            .rows
            .chunks_exact(half.lines.max(1))
            .enumerate()
        {
            let clip = half.clip(half.length - 1 - k) + half.clip(unread);
            for (end, &score) in end.iter_mut().zip(row) {
                *end = (*end).max(score - clip);
            }
        }
        ending.extend(end.into_iter().map(widen));
    }
    ending
}

impl<'a> Estimate<'a> {
    fn new(halves: [Half<'a>; 2], joins: Vec<Join>) -> Self {
        let forward = forward(&halves, &joins);
        let ending = ending(&halves, &forward);
        Self {
            through: Through::default(),
            best: ending.iter().copied().max().unwrap_or(UNREACHABLE),
            ending,
            conversions: Vec::new(),
            halves,
            joins,
            forward,
        }
    }
}

impl Lattice<'_> {
    fn half<'a>(
        &self,
        conversions: &[MethConversion],
        lines: std::ops::Range<usize>,
        range: std::ops::Range<usize>,
        periods: &'a [periodic::Period],
    ) -> Half<'a> {
        let policy = self.policy;
        let width = lines.len();
        let mut emissions = vec![OUTSIDE; width * range.len()];
        let edges = self.lines[lines.clone()].iter().map(|l| l.incoming.len());
        let mut steps = Vec::with_capacity(edges.sum());
        for (i, line) in self.lines[lines.clone()].iter().enumerate() {
            let classes = line.window.classes;
            let orientation = line.window.domain.orientation;
            let other = other_state(conversions, orientation);
            let emission = |row: &[i64; 5], class: u8| {
                let class = usize::from(class);
                reward(row[class].max(row[other[class]]))
            };
            // The observations for which the line lies inside the window.
            let end = classes.len().saturating_add_signed(-line.shift);
            let end = end.min(range.end);
            let first = range.start.max((-line.shift).max(0) as usize).min(end);
            if first < end {
                let col = first.wrapping_add_signed(line.shift);
                let cells = (emissions.iter_mut())
                    .skip((first - range.start) * width + i)
                    .step_by(width)
                    .zip(&line.scores[first..end]);
                match orientation {
                    GenomicOrientation::Forward => cells
                        .zip(&classes[col..])
                        .for_each(|((cell, row), &c)| *cell = emission(row, c)),
                    GenomicOrientation::Reverse => cells
                        .zip(classes[..classes.len() - col].iter().rev())
                        .for_each(|((cell, row), &c)| *cell = emission(row, c)),
                }
            }
            steps.extend(line.incoming.iter().map(|edge| Step {
                to: i,
                from: edge.line - lines.start,
                advance: edge.back / self.lines.len(),
                cost: narrow(edge.cost),
            }));
        }
        Half {
            lines: width,
            length: range.len(),
            first: range.start,
            emissions,
            steps,
            clip: narrow(policy.clip_cost(1)),
            restart: narrow(policy.segment_open_cost as i64),
            periods,
        }
    }

    /// `None` if there is nothing to gain from dropping domains.
    pub(super) fn estimate<'a>(
        &self,
        domains: usize,
        max_mate_gap: u64,
        periods: &'a [periodic::Period],
    ) -> Option<Estimate<'a>> {
        let n = self.relation.length;
        if !applies(domains, n) {
            return None;
        }
        let (left, right) = self.lines.split_at(self.left);
        let mut joins = Vec::new();
        for (i, first) in left.iter().enumerate() {
            joins.extend(right.iter().enumerate().filter_map(|(j, second)| {
                let offset = mate_offset(first, second, n, i128::from(max_mate_gap))?;
                let lines = [i, j];
                Some(Join { lines, offset })
            }));
        }
        let mut estimate = Estimate::new(self.halves(&[], periods), joins);
        let source = (0..self.lines.len()).max_by_key(|&line| estimate.ending[line])?;
        self.relax(&mut estimate, std::iter::once(self.lines[source].route()));
        Some(estimate)
    }

    fn halves<'a>(
        &self,
        conversions: &[MethConversion],
        periods: &'a [periodic::Period],
    ) -> [Half<'a>; 2] {
        let n = self.relation.length;
        let cut = self.relation.boundary.unwrap_or(n);
        [
            self.half(conversions, 0..self.left, 0..cut, periods),
            self.half(conversions, self.left..self.lines.len(), cut..n, periods),
        ]
    }

    /// Find the best paths through each line, and allow for the methylated
    /// CpGs of the sources on these routes.
    pub(super) fn relax(
        &self,
        estimate: &mut Estimate<'_>,
        sources: impl Iterator<Item = (GenomicOrientation, ComparisonPolicy)>,
    ) {
        let mut methylated = false;
        for (orientation, comparison) in sources {
            let Some(conversion) = fragment_conversion((orientation, comparison)) else {
                continue;
            };
            if estimate.conversions.contains(&conversion) {
                continue;
            }
            estimate.conversions.push(conversion);
            let other = other_state(&[conversion], orientation);
            let line = (self.lines.iter())
                .find(|line| line.route() == (orientation, comparison))
                .expect("a source lies on a line");
            methylated |=
                (line.scores.iter()).any(|row| (0..5).any(|class| row[other[class]] > row[class]));
        }
        if methylated {
            estimate.through = Through::default();
            estimate.release();
            let halves = self.halves(&estimate.conversions, estimate.halves[0].periods);
            let forward = forward(&halves, &estimate.joins);
            estimate.through = through(&halves, &forward, &estimate.joins);
        } else if estimate.through.lines.is_empty() {
            estimate.through = through(&estimate.halves, &estimate.forward, &estimate.joins);
            estimate.release();
        }
    }

    /// The dropped domains as competitors.
    pub(super) fn unsolved(
        &self,
        mapper: &Mapper<'_>,
        estimate: &Estimate<'_>,
        pruned: &Pruned,
    ) -> Unsolved {
        let endings = (pruned.dropped.iter())
            .filter_map(|lines| estimate.ending[lines.clone()].iter().max().copied())
            .collect();
        let mut explaining = vec![UNREACHABLE; mapper.profiles.raw_length()];
        let mut first = 0;
        for (half, rows) in estimate.halves.iter().zip(&estimate.through.rows) {
            let width = half.lines;
            let local = |line: usize| (line.checked_sub(first)).filter(|&i| i < width);
            let dropped: Vec<_> = (pruned.dropped.iter().cloned().flatten())
                .filter_map(local)
                .collect();
            for k in 0..half.length {
                let row = &rows[(half.length - 1 - k) * width..][..width];
                let inside = |line: &Line<'_>| {
                    let col = (half.first + k).checked_add_signed(line.shift);
                    col.is_some_and(|col| col < line.window.classes.len())
                };
                let best = (dropped.iter())
                    .filter(|&&i| inside(&self.lines[first + i]))
                    .map(|&i| widen(row[i]))
                    .max();
                for raw in mapper.profiles.raw_indices(self.relation, half.first + k) {
                    explaining[raw] = explaining[raw].max(best.unwrap_or(UNREACHABLE));
                }
            }
            first += width;
        }
        Unsolved {
            endings,
            explaining,
        }
    }
}

impl Estimate<'_> {
    /// Free what only the passes need.
    fn release(&mut self) {
        for half in &mut self.halves {
            half.emissions = Vec::new();
            half.steps = Vec::new();
        }
        self.forward = Default::default();
    }

    /// What stays during the search of the domains that are left.
    pub(super) fn bytes(&self, pruned: &Pruned) -> usize {
        let rows: usize = self.through.rows.iter().map(Vec::capacity).sum();
        let shifts: usize = pruned.diagonals.iter().map(Vec::capacity).sum();
        rows * size_of::<Score>()
            + (self.through.lines.capacity() + self.ending.capacity()) * size_of::<i64>()
            + self.joins.capacity() * size_of::<Join>()
            + shifts * size_of::<isize>()
            + pruned.diagonals.capacity() * size_of::<Vec<isize>>()
            + pruned.dropped.capacity() * size_of::<std::ops::Range<usize>>()
    }

    /// Best score of the paths through the dropped domains.
    pub(super) fn bound(&self, pruned: &Pruned) -> i64 {
        (pruned.dropped.iter().cloned().flatten())
            .map(|line| self.through.lines[line])
            .max()
            .expect("a dropped line")
    }

    /// Drop every domain whose best path is too far behind the best score to
    /// change the result. `None` if all of them are needed.
    ///
    /// Refinement can improve all paths of a relation far beyond this
    /// estimate, so they are only compared with each other.
    pub(super) fn prune(
        &self,
        mapper: &Mapper<'_>,
        diagonals: &[Vec<isize>],
        best: i64,
    ) -> Option<Pruned> {
        let mut dropped = Vec::new();
        let mut end = 0;
        let diagonals = (diagonals.iter())
            .map(|shifts| {
                let lines = end..end + shifts.len();
                end = lines.end;
                let value = self.through.lines[lines.clone()].iter().max().copied();
                if value.is_none_or(|value| !mapper.negligible(best, value)) {
                    return shifts.clone();
                }
                dropped.push(lines);
                Vec::new()
            })
            .collect();
        (!dropped.is_empty()).then_some(Pruned { diagonals, dropped })
    }
}

#[cfg(test)]
mod tests;
