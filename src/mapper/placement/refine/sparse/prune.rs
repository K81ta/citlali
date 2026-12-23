//! Leave out domains that cannot come near the best placement. The best score
//! of a path through each line follows from two passes without traceback.
use super::*;
use crate::mapper::mapq::SearchDiagnostics;

/// Scores in units of 2^-16 nats. Narrow integers let the rows vectorize.
type Score = i32;
const SHIFT: u32 = 16;
/// Outside a window. No sum over an accepted length makes up for this.
const OUTSIDE: Score = -(1 << 29);
const MAX_LENGTH: usize = 1 << 12;
/// The exact lattice handles a few domains as fast as it would drop them.
const MIN_DOMAINS: usize = 3;

/// Includes the lattice of the domains that are left.
pub(super) fn workspace_bytes(lines: usize, edges: usize, n: usize) -> usize {
    if n > MAX_LENGTH {
        return 0;
    }
    // Emissions, a pass in both directions, and its exits.
    4 * lines * n * size_of::<Score>()
        + 4 * n * size_of::<Score>()
        + edges * (size_of::<Edge>() + size_of::<Step>())
        + lines * lines / 2 * size_of::<Join>()
        + lines
            * (2 * size_of::<Line>()
                + 2 * size_of::<Score>()
                + size_of::<Unsolved>()
                + 2 * size_of::<i64>()
                + size_of::<usize>()
                + size_of::<isize>()
                + size_of::<Vec<isize>>())
}

fn narrow(score: i64) -> Score {
    (score >> SHIFT) as Score
}

pub(super) struct Pruned {
    /// The dropped domains have none.
    pub diagonals: Vec<Vec<isize>>,
    lines: Vec<usize>,
    /// Before refinement, no path through a dropped line scores more than this.
    pub bound: i64,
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
struct Pass {
    rows: Vec<Score>,
    /// Best score before a source that does not join the other mate.
    starts: Vec<Score>,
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
        let mut starts = Vec::with_capacity(n);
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
                let prefix = |i: usize| narrow(period.prefix[self.first + i]);
                let (before, after) = if reverse {
                    (prefix(q + 1 + 2 * length), -prefix(q + 1 + length))
                } else {
                    (-prefix(q - length), prefix(q))
                };
                *best = (*best).max(maxima[k - 2 * length - 1] + before);
                start = start.max(*best + after - narrow(period.open) - self.restart);
            }
            starts.push(start);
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
        Pass {
            rows,
            starts,
            maxima,
        }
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

    /// The first observation on the line that the best path ends on.
    fn first_use(&self, pass: &Pass, mut line: usize) -> usize {
        let at = |k: usize, line: usize| pass.rows[k * self.lines + line];
        let mut k = (0..self.length)
            .max_by_key(|&k| at(k, line) - self.clip(self.length - 1 - k))
            .expect("a nonempty mate");
        while k > 0 {
            let before = at(k, line) - self.emissions[k * self.lines + line];
            if before == pass.starts[k] {
                break;
            }
            if at(k - 1, line) == before {
                k -= 1;
                continue;
            }
            let step = self.steps.iter().find(|s| {
                s.to == line && s.advance <= k && at(k - s.advance, s.from) - s.cost == before
            });
            let Some(step) = step else { break };
            k -= step.advance;
            line = step.from;
        }
        self.first + k
    }
}

/// What the light passes know about the lines of a lattice.
pub(super) struct Estimate<'a> {
    /// Best score of a complete path through each line.
    through: Vec<i64>,
    /// Score of the best path that ends on the line.
    ending: Vec<i64>,
    pub best: i64,
    halves: [Half<'a>; 2],
    forward: [Pass; 2],
}

impl<'a> Estimate<'a> {
    fn new(halves: [Half<'a>; 2], joins: &[Join]) -> Self {
        let [left, right] = &halves;
        let first = left.pass(false, None, &[]);
        let second = right.pass(false, left.leave(&first, joins).as_ref(), joins);
        let forward = [first, second];
        let last = right.pass(true, None, &[]);
        let backward = [
            left.pass(true, right.leave(&last, joins).as_ref(), joins),
            last,
        ];
        let mut through = Vec::new();
        let mut ending = Vec::new();
        for (mate, half) in halves.iter().enumerate() {
            let (n, width) = (half.length, half.lines);
            // A path that ends in R1 leaves R2 unaligned.
            let unread = if mate == 0 { halves[1].length } else { 0 };
            let mut total = vec![OUTSIDE; width];
            let mut end = vec![OUTSIDE; width];
            for k in 0..n {
                let row = &forward[mate].rows[k * width..][..width];
                let rest = &backward[mate].rows[(n - 1 - k) * width..][..width];
                let emissions = &half.emissions[k * width..][..width];
                let clip = half.clip(n - 1 - k) + half.clip(unread);
                for i in 0..width {
                    total[i] = total[i].max(row[i] - emissions[i] + rest[i]);
                    end[i] = end[i].max(row[i] - clip);
                }
            }
            let wide = |score| i64::from(score) << SHIFT;
            through.extend(total.into_iter().map(wide));
            ending.extend(end.into_iter().map(wide));
        }
        Self {
            best: through.iter().copied().max().unwrap_or(UNREACHABLE),
            through,
            ending,
            halves,
            forward,
        }
    }
}

impl Lattice<'_> {
    fn half<'a>(
        &self,
        lines: std::ops::Range<usize>,
        range: std::ops::Range<usize>,
        periods: &'a [periodic::Period],
    ) -> Half<'a> {
        let policy = self.policy;
        let width = lines.len();
        let mut emissions = vec![OUTSIDE; width * range.len()];
        let mut steps = Vec::new();
        for (i, line) in self.lines[lines.clone()].iter().enumerate() {
            let classes = line.window.classes;
            // The observations for which the line lies inside the window.
            let end = classes.len().saturating_add_signed(-line.shift);
            let end = end.min(range.end);
            let first = range.start.max((-line.shift).max(0) as usize).min(end);
            let col = first.wrapping_add_signed(line.shift);
            let cells = (emissions.iter_mut())
                .skip((first.max(range.start) - range.start) * width + i)
                .step_by(width)
                .zip(&line.scores[first..end]);
            match line.window.domain.orientation {
                GenomicOrientation::Forward => cells
                    .zip(&classes[col..])
                    .for_each(|((cell, row), &c)| *cell = narrow(row[usize::from(c)])),
                GenomicOrientation::Reverse => cells
                    .zip(classes[..classes.len() - col].iter().rev())
                    .for_each(|((cell, row), &c)| *cell = narrow(row[usize::from(c)])),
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
        #[cfg(test)]
        if tests::DISABLED.get() {
            return None;
        }
        if domains < MIN_DOMAINS || self.relation.length > MAX_LENGTH {
            return None;
        }
        let n = self.relation.length;
        let cut = self.relation.boundary.unwrap_or(n);
        let (left, right) = self.lines.split_at(self.left);
        let mut joins = Vec::new();
        for (i, first) in left.iter().enumerate() {
            joins.extend(right.iter().enumerate().filter_map(|(j, second)| {
                let offset = mate_offset(first, second, n, i128::from(max_mate_gap))?;
                let lines = [i, j];
                Some(Join { lines, offset })
            }));
        }
        let halves = [
            self.half(0..self.left, 0..cut, periods),
            self.half(self.left..self.lines.len(), cut..n, periods),
        ];
        Some(Estimate::new(halves, &joins))
    }

    /// Each dropped line, as the competitor that would end on it.
    pub(super) fn unsolved(
        &self,
        mapper: &Mapper<'_>,
        estimate: &Estimate<'_>,
        pruned: Pruned,
    ) -> Vec<Unsolved> {
        let mut lines = pruned.lines;
        let score = |line: usize| estimate.ending[line];
        lines.sort_unstable_by_key(|&line| std::cmp::Reverse(score(line)));
        if let Some(&last) = lines.get(SearchPolicy::witnesses() - 1) {
            lines.retain(|&line| score(line) >= score(last));
        }
        (lines.into_iter())
            .map(|line| {
                let mate = usize::from(line >= self.left);
                let q = estimate.halves[mate]
                    .first_use(&estimate.forward[mate], line - mate * self.left);
                Unsolved {
                    score: score(line),
                    first: mapper.profiles.molecule_order(self.relation, q),
                }
            })
            .collect()
    }
}

impl Estimate<'_> {
    /// Drop every domain whose best path is too far behind the best score to
    /// change the result. `None` if all of them are needed.
    ///
    /// Refinement can improve all paths of a relation far beyond this
    /// estimate, so they are only compared with each other.
    pub(super) fn prune(
        &self,
        search: &SearchDiagnostics,
        diagonals: &[Vec<isize>],
        best: i64,
    ) -> Option<Pruned> {
        let mut bound = None;
        let mut dropped = Vec::new();
        let mut end = 0;
        let diagonals = (diagonals.iter())
            .map(|shifts| {
                let lines = end..end + shifts.len();
                end = lines.end;
                let value = self.through[lines.clone()].iter().max().copied();
                if value.is_none_or(|value| !search.negligible(margin_phred(best, value))) {
                    return shifts.clone();
                }
                bound = bound.max(value);
                dropped.extend(lines);
                Vec::new()
            })
            .collect();
        bound.map(|bound| Pruned {
            diagonals,
            lines: dropped,
            bound,
        })
    }
}

#[cfg(test)]
mod tests;
