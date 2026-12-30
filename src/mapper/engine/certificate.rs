use super::keys::{Key, Status};
use super::MAX_BASES;

// Centered open syncmers have a minimum start spacing of four bases.
pub(super) const MAX_KEYS: usize = MAX_BASES / 4;
const _: () = assert!(MAX_KEYS <= u128::BITS as usize);

#[derive(Default, Clone, Copy)]
struct Interval {
    predecessor: u8,
    min_edit_cost: u8,
}

pub(crate) struct Schedule {
    intervals: [Interval; MAX_KEYS],
    prefix: [u16; MAX_KEYS + 1],
}
const _: () = assert!(MAX_KEYS * u8::MAX as usize <= u16::MAX as usize);

impl Default for Schedule {
    fn default() -> Self {
        Self {
            intervals: [Interval::default(); MAX_KEYS],
            prefix: [0; MAX_KEYS + 1],
        }
    }
}

impl Schedule {
    /// Starts and dependency ends advance together for extracted keys.
    /// Thus one cursor supplies each predecessor, including dependencies
    /// ending at this start. Also handle synthetic keys ordered by end only.
    pub(crate) fn prepare(&mut self, keys: &[Key], penalties: Option<&[u8]>) {
        debug_assert!(keys.is_sorted_by_key(|k| k.dependency_end()));
        self.prefix[..=keys.len()].fill(0);
        let mut previous = 0;
        for (item, key) in self.intervals[..keys.len()].iter_mut().zip(keys) {
            while previous > 0 && keys[previous - 1].dependency_end() > key.start() {
                previous -= 1;
            }
            while previous < keys.len() && keys[previous].dependency_end() <= key.start() {
                previous += 1;
            }
            item.predecessor = previous as u8;
            item.min_edit_cost = penalties.map_or(key.min_quality, |p| {
                *p[key.start()..key.dependency_end()].iter().min().unwrap()
            });
        }
    }

    /// A ring inserts at most one newly completed interval per step.
    /// A capped run proves nothing. A zero-hit key contributes exactly
    /// as much as a fully visited one. Only later prefixes can change.
    pub(crate) fn update(&mut self, keys: &[Key], index: usize, model: Model) -> i32 {
        if keys
            .get(index)
            .is_some_and(|k| matches!(k.status, Status::ExaminedComplete | Status::BrokenZeroHits))
        {
            self.recompute(keys, index, model);
        }
        i32::from(self.prefix[keys.len()])
    }

    fn recompute(&mut self, keys: &[Key], start: usize, model: Model) {
        // Cap the weights before maximizing. A gap or breakpoint can
        // disrupt a key for its opening cost. Extending across a whole
        // intervening key forfeits at least 17 matches.
        let cap = model.min_open_cost.min(2 * 17) as u16;
        for (i, k) in keys.iter().enumerate().skip(start) {
            let mut best = self.prefix[i];
            if matches!(k.status, Status::ExaminedComplete | Status::BrokenZeroHits) {
                let item = self.intervals[i];
                let prior = self.prefix[usize::from(item.predecessor)];
                let cost = u16::from(item.min_edit_cost);
                // Touching keys can share one insertion opening. Two
                // lost matches and an extension cost six more. A third
                // key would require crossing an entire intervening key.
                let mut separated = usize::from(item.predecessor);
                while separated > 0 && keys[separated - 1].dependency_end() == k.start() {
                    separated -= 1;
                }
                let paired = self.prefix[separated] + cap + 6;
                best = best.max((prior + cost.min(cap)).min(paired));
            }
            if i == start && start != 0 && self.prefix[i + 1] == best {
                break;
            }
            self.prefix[i + 1] = best;
        }
    }

    #[cfg(test)]
    pub(crate) fn losses(&mut self, keys: &[Key], model: Model) -> (i32, i32) {
        self.recompute(keys, 0, model);
        let mut edits = [0u16; MAX_KEYS + 1];
        for (i, key) in keys.iter().enumerate() {
            edits[i + 1] = edits[i];
            if matches!(
                key.status,
                Status::ExaminedComplete | Status::BrokenZeroHits
            ) {
                let item = self.intervals[i];
                edits[i + 1] = edits[i]
                    .max(edits[usize::from(item.predecessor)] + u16::from(item.min_edit_cost));
            }
        }
        let edits = edits[keys.len()];
        let gapped = self.prefix[keys.len()];
        assert!(gapped <= edits);
        (i32::from(edits), i32::from(gapped))
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Model {
    pub(crate) perfect_score: i32,
    pub(crate) max_mate_bonus: u32,
    /// A proven lower bound on the cheapest gap, clip or split. Use zero
    /// when no positive opening cost is guaranteed.
    pub(crate) min_open_cost: u32,
    pub(crate) threshold: u32,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Certificate {
    pub(crate) gapped_or_split: i64,
    pub(crate) certified: bool,
}

impl Model {
    /// Observed scores are lower bounds for the winner and upper bounds
    /// for competitors. No mate evidence is assumed for the winner.
    pub(crate) fn decide(
        self,
        gapped_cost: i32,
        best: Option<i32>,
        runner_up: Option<i32>,
        unexplained_high_q: bool,
        overflow: bool,
    ) -> Certificate {
        let bonus = i64::from(self.max_mate_bonus);
        let maximum = i64::from(self.perfect_score) + bonus;
        // Capping each weight and allowing shared openings can only
        // lower the loss relative to substitutions alone.
        let gapped_or_split = maximum - if overflow { 0 } else { i64::from(gapped_cost) };
        let second = runner_up.map_or(i64::MIN, |s| i64::from(s) + bonus);
        let competitor = second.max(gapped_or_split);
        let certified = !unexplained_high_q
            && !overflow
            && best.is_some_and(|score| i64::from(score) - competitor >= i64::from(self.threshold));
        Certificate {
            gapped_or_split,
            certified,
        }
    }
}

#[cfg(test)]
pub(super) fn disruption_cost(keys: &[Key], span: std::ops::Range<usize>, penalties: &[u8]) -> i32 {
    use super::fragment::{Column, Profile};
    Profile::marginal(
        &mut [Column::default(); MAX_BASES],
        penalties.iter().map(|&p| p.min(8)),
        i32::MAX,
    )
    .disruption(keys, span, 0)
}
