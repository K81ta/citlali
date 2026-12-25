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
    if !prunes() {
        return false;
    }
    domains >= MIN_DOMAINS && n <= MAX_LENGTH
}

/// Whether a test lets the search drop anything.
#[cfg(test)]
pub(in crate::mapper::placement) fn prunes() -> bool {
    !tests::DISABLED.get()
}

impl Size {
    /// The passes and what they leave behind. A vector that grows can take
    /// three times its length while it moves.
    pub(super) fn estimate_bytes(&self, prep: &PreparedRelation, domains: usize) -> usize {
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
                    + size_of::<i64>()
                    + size_of::<isize>()
                    + 3 * size_of::<usize>())
            + domains * (size_of::<Vec<isize>>() + 3 * size_of::<std::ops::Range<usize>>())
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
    /// Whether the best score of this relation alone would have kept one.
    pub by_rival: bool,
}

struct Step {
    to: usize,
    from: usize,
    advance: usize,
    cost: Score,
}

/// The lines of one mate over its observations.
struct Half {
    lines: usize,
    length: usize,
    emissions: Vec<Score>,
    steps: Vec<Step>,
    clip: Score,
    restart: Score,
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

impl Half {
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
        for k in 0..n {
            let q = if reverse { n - 1 - k } else { k };
            let start = (first - self.clip(k)).max(peak - self.restart);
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

/// What the light passes know about the lines of a lattice.
pub(super) struct Estimate {
    /// Best score of a complete path through each line. A cytosine that was
    /// read as methylated matches either state here. If the CpGs of the source
    /// had been read as unmethylated, the source would keep its score, but a
    /// copy with TpG would gain. No copy that then comes close may be dropped.
    through: Vec<i64>,
    pub best: i64,
    /// Best score of the earlier relations, on the scale of this one.
    rival: Option<i64>,
    /// What a path can gain over them, see `PreparedRelation`.
    state_gain: i64,
    /// The conversions whose states `through` allows for.
    conversions: Vec<MethConversion>,
    halves: [Half; 2],
    joins: Vec<Join>,
    forward: [Pass; 2],
}

fn forward(halves: &[Half; 2], joins: &[Join]) -> [Pass; 2] {
    let [left, right] = halves;
    let first = left.pass(false, None, &[]);
    let second = right.pass(false, left.leave(&first, joins).as_ref(), joins);
    [first, second]
}

/// Best score of the complete paths through each line.
fn through(halves: &[Half; 2], forward: &[Pass; 2], joins: &[Join]) -> Vec<i64> {
    let [left, right] = halves;
    let last = right.pass(true, None, &[]);
    let first = left.pass(true, right.leave(&last, joins).as_ref(), joins);
    let mut lines = Vec::with_capacity(left.lines + right.lines);
    for ((half, forward), rows) in halves.iter().zip(forward).zip([first.rows, last.rows]) {
        let width = half.lines;
        let mut total = vec![OUTSIDE; width];
        for k in 0..half.length {
            let row = &forward.rows[k * width..][..width];
            let rest = &rows[(half.length - 1 - k) * width..][..width];
            let emissions = &half.emissions[k * width..][..width];
            for i in 0..width {
                total[i] = total[i].max(row[i] + rest[i] - emissions[i]);
            }
        }
        lines.extend(total.into_iter().map(widen));
    }
    lines
}

/// The line on which the best complete path ends, and its score.
fn best_end(halves: &[Half; 2], forward: &[Pass; 2]) -> Option<(usize, i64)> {
    let mut ending = Vec::with_capacity(halves.iter().map(|half| half.lines).sum());
    for (mate, half) in halves.iter().enumerate() {
        // A path that ends in R1 leaves R2 unaligned.
        let unread = if mate == 0 { halves[1].length } else { 0 };
        let first = ending.len();
        ending.resize(first + half.lines, OUTSIDE);
        let rows = forward[mate].rows.chunks_exact(half.lines.max(1));
        for (k, row) in rows.enumerate() {
            let clip = half.clip(half.length - 1 - k) + half.clip(unread);
            for (end, &score) in ending[first..].iter_mut().zip(row) {
                *end = (*end).max(score - clip);
            }
        }
    }
    let best = ending
        .into_iter()
        .enumerate()
        .max_by_key(|&(_, score)| score);
    best.map(|(line, score)| (line, widen(score)))
}

impl Estimate {
    /// The estimate, and the line on which the best path ends.
    fn new(halves: [Half; 2], joins: Vec<Join>) -> Option<(Self, usize)> {
        let forward = forward(&halves, &joins);
        let (line, best) = best_end(&halves, &forward)?;
        let estimate = Self {
            through: Vec::new(),
            best,
            rival: None,
            state_gain: 0,
            conversions: Vec::new(),
            halves,
            joins,
            forward,
        };
        Some((estimate, line))
    }
}

impl Lattice<'_> {
    fn half(
        &self,
        conversions: &[MethConversion],
        lines: std::ops::Range<usize>,
        range: std::ops::Range<usize>,
    ) -> Half {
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
            let col = first.wrapping_add_signed(line.shift);
            let cells = (emissions.iter_mut())
                .skip((first.max(range.start) - range.start) * width + i)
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
            emissions,
            steps,
            clip: narrow(policy.clip_cost(1)),
            restart: narrow(policy.segment_open_cost as i64),
        }
    }

    /// `None` if there is nothing to gain from dropping domains. `rival` is the
    /// best score of the earlier relations before refinement.
    pub(super) fn estimate(
        &self,
        domains: usize,
        max_mate_gap: u64,
        prep: &PreparedRelation,
        rival: Option<i64>,
    ) -> Option<Estimate> {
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
        let (mut estimate, source) = Estimate::new(self.halves(&[]), joins)?;
        estimate.rival = rival;
        estimate.state_gain = prep.state_gain;
        // The sources of another relation can have either conversion, also one
        // that no domain of this relation has.
        let own = fragment_conversion(self.lines[source].route());
        let others = rival.map_or(&[][..], |_| &prep.conversions);
        self.relax(&mut estimate, own.into_iter().chain(others.iter().copied()));
        Some(estimate)
    }

    fn halves(&self, conversions: &[MethConversion]) -> [Half; 2] {
        let n = self.relation.length;
        let cut = self.relation.boundary.unwrap_or(n);
        [
            self.half(conversions, 0..self.left, 0..cut),
            self.half(conversions, self.left..self.lines.len(), cut..n),
        ]
    }

    /// Find the best paths through each line, and allow for the methylated
    /// CpGs of sources with these conversions of the fragment strand.
    pub(super) fn relax(
        &self,
        estimate: &mut Estimate,
        conversions: impl Iterator<Item = MethConversion>,
    ) {
        let mut methylated = false;
        for conversion in conversions {
            if estimate.conversions.contains(&conversion) {
                continue;
            }
            estimate.conversions.push(conversion);
            // Any route tells whether the read has such a cytosine.
            let line = &self.lines[0];
            let other = other_state(&[conversion], line.window.domain.orientation);
            methylated |=
                (line.scores.iter()).any(|row| (0..5).any(|class| row[other[class]] > row[class]));
        }
        if methylated {
            estimate.through = Vec::new();
            estimate.release();
            let halves = self.halves(&estimate.conversions);
            let forward = forward(&halves, &estimate.joins);
            estimate.through = through(&halves, &forward, &estimate.joins);
        } else if estimate.through.is_empty() {
            estimate.through = through(&estimate.halves, &estimate.forward, &estimate.joins);
            estimate.release();
        }
    }
}

impl Estimate {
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
        let shifts: usize = pruned.diagonals.iter().map(Vec::capacity).sum();
        self.through.capacity() * size_of::<i64>()
            + self.joins.capacity() * size_of::<Join>()
            + shifts * size_of::<isize>()
            + pruned.diagonals.capacity() * size_of::<Vec<isize>>()
            + pruned.dropped.capacity() * size_of::<std::ops::Range<usize>>()
    }

    /// Whether every path is too far behind the earlier relations.
    pub(super) fn hopeless(&self, mapper: &Mapper<'_>) -> bool {
        let best = self.through.iter().max();
        let hopeless = best.is_some_and(|&best| self.outdone(mapper, best));
        #[cfg(test)]
        if hopeless {
            tests::HOPELESS.set(tests::HOPELESS.get() + 1);
        }
        hopeless
    }

    /// Whether a path with this score is too far behind the earlier relations.
    fn outdone(&self, mapper: &Mapper<'_>, score: i64) -> bool {
        (self.rival).is_some_and(|rival| mapper.outdone_with_state(rival, score, self.state_gain))
    }

    /// Whether the dropped domains stay too far behind now that the best score
    /// is known.
    pub(super) fn confirms(&self, mapper: &Mapper<'_>, pruned: &mut Pruned, best: i64) -> bool {
        let confirmed = pruned.dropped.iter().all(|lines| {
            let score = self.through[lines.clone()].iter().max();
            score.is_none_or(|&score| {
                let own = mapper.negligible(best, score);
                pruned.by_rival |= !own;
                own || self.outdone(mapper, score)
            })
        });
        #[cfg(test)]
        if confirmed {
            tests::DROPPED.set(tests::DROPPED.get() + pruned.dropped.len());
        }
        confirmed
    }

    /// Drop every domain whose best path is too far behind the best score to
    /// change the result. `None` if all of them are needed.
    ///
    /// Refinement can improve all paths far beyond this estimate, so they are
    /// only compared with each other and with estimates of other relations.
    pub(super) fn prune(
        &self,
        mapper: &Mapper<'_>,
        diagonals: &[Vec<isize>],
        best: i64,
    ) -> Option<Pruned> {
        let mut dropped = Vec::new();
        let mut by_rival = false;
        let mut end = 0;
        let diagonals = (diagonals.iter())
            .map(|shifts| {
                let lines = end..end + shifts.len();
                end = lines.end;
                let value = self.through[lines.clone()].iter().max().copied();
                let own = value.is_some_and(|value| mapper.negligible(best, value));
                if !own && !value.is_some_and(|value| self.outdone(mapper, value)) {
                    return shifts.clone();
                }
                by_rival |= !own;
                dropped.push(lines);
                Vec::new()
            })
            .collect();
        (!dropped.is_empty()).then_some(Pruned {
            diagonals,
            dropped,
            by_rival,
        })
    }
}

#[cfg(test)]
mod tests;
