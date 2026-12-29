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

pub(crate) struct Schedule([Interval; MAX_KEYS]);

impl Default for Schedule {
    fn default() -> Self {
        Self([Interval::default(); MAX_KEYS])
    }
}

impl Schedule {
    /// Prepare once in O(read length + key count). Keys are sorted by
    /// dependency end. The prefix count at each start is exactly p[i],
    /// including keys ending at that start. Each span is at most 34 bp.
    pub(crate) fn prepare(&mut self, keys: &[Key], penalties: &[u8]) {
        debug_assert!(keys.is_sorted_by_key(|k| k.dependency_end()));
        let mut prefix = [0u8; MAX_BASES + 1];
        for (i, key) in keys.iter().enumerate() {
            prefix[key.dependency_end()] = (i + 1) as u8;
        }
        for i in 1..=penalties.len() {
            prefix[i] = prefix[i].max(prefix[i - 1]);
        }
        for (item, key) in self.0[..keys.len()].iter_mut().zip(keys) {
            item.predecessor = prefix[key.start()];
            item.min_edit_cost = *penalties[key.start()..key.dependency_end()]
                .iter()
                .min()
                .unwrap();
        }
    }

    /// Empty runs cannot seed a candidate, but they prove an edit on
    /// every diagonal. Pending and capped runs carry no weight.
    fn disjoint_cost(&self, keys: &[Key], cap: u8) -> i32 {
        let mut dp = [0; MAX_KEYS + 1];
        for (i, key) in keys.iter().enumerate() {
            let interval = self.0[i];
            dp[i + 1] = if matches!(
                key.status,
                Status::ExaminedComplete | Status::BrokenZeroHits
            ) {
                dp[i].max(
                    dp[usize::from(interval.predecessor)]
                        + i32::from(interval.min_edit_cost.min(cap)),
                )
            } else {
                dp[i]
            };
        }
        dp[keys.len()]
    }

    /// A substitution, gap opening or breakpoint can disrupt one of a set
    /// of disjoint keys. Extending across a whole intervening key forfeits
    /// at least 17 matches. Cap the weights *before* maximizing, since the
    /// maximizing set can differ between the two scoring models.
    pub(crate) fn losses(&self, keys: &[Key], model: Model) -> (i32, i32) {
        let cap = model.min_open_cost.min(2 * 17) as u8;
        let edits = self.disjoint_cost(keys, u8::MAX);
        let gapped = if self.0[..keys.len()].iter().all(|i| i.min_edit_cost <= cap) {
            edits
        } else {
            self.disjoint_cost(keys, cap)
        };
        (edits, gapped)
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
    pub(crate) ungapped: i64,
    pub(crate) gapped_or_split: i64,
    pub(crate) certified: bool,
}

impl Model {
    /// Observed scores are lower bounds for the winner and upper bounds
    /// for competitors. No mate evidence is assumed for the winner.
    pub(crate) fn decide(
        self,
        (disjoint_cost, gapped_cost): (i32, i32),
        best: Option<i32>,
        runner_up: Option<i32>,
        unexplained_high_q: bool,
        overflow: bool,
    ) -> Certificate {
        let bonus = i64::from(self.max_mate_bonus);
        let maximum = i64::from(self.perfect_score) + bonus;
        let ungapped = maximum
            - if overflow {
                0
            } else {
                i64::from(disjoint_cost)
            };
        let gapped_or_split = maximum - if overflow { 0 } else { i64::from(gapped_cost) };
        let second = runner_up.map_or(i64::MIN, |s| i64::from(s) + bonus);
        let competitor = second.max(ungapped).max(gapped_or_split);
        let certified = !unexplained_high_q
            && !overflow
            && best.is_some_and(|score| i64::from(score) - competitor >= i64::from(self.threshold));
        Certificate {
            ungapped,
            gapped_or_split,
            certified,
        }
    }
}

// The packing bound charges the cheapest base in each disjoint
// interval. Overlapping keys need not share that cheap base. Compute
// the minimum cost of hitting every examined key: the first edit is
// in the earliest-ending key, then only keys starting after it remain.
pub(super) fn disruption_cost(keys: &[Key], span: std::ops::Range<usize>, penalties: &[u8]) -> i32 {
    disruption_cost_excluding(keys, span, penalties, 0)
}

pub(super) fn disruption_cost_excluding(
    keys: &[Key],
    span: std::ops::Range<usize>,
    penalties: &[u8],
    excluded: u128,
) -> i32 {
    let mut loss = [0; MAX_KEYS + 1];
    for (i, key) in keys.iter().enumerate().rev() {
        if !matches!(
            key.status,
            Status::BrokenZeroHits | Status::ExaminedComplete
        ) || excluded & (1 << i) != 0
            || key.start() < span.start
            || key.dependency_end() > span.end
        {
            loss[i] = loss[i + 1];
            continue;
        }
        let mut next = i + 1;
        let mut best = i32::MAX;
        for (x, &penalty) in penalties
            .iter()
            .enumerate()
            .take(key.dependency_end())
            .skip(key.start())
        {
            while next < keys.len() && keys[next].start() <= x {
                next += 1;
            }
            best = best.min(i32::from(penalty.min(8)) + loss[next]);
        }
        loss[i] = best;
    }
    loss[0]
}
