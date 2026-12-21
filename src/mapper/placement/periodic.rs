//! Compare a proposed genomic source or junction with a short motif. The
//! first copy carries no gain over an insert of independent unknown bases.
use super::*;
use crate::mapper::alignment_semantics::LN_TWO;
use std::ops::Range;

// Limit the literal two-bit motif to the cost of specifying an origin.
// The observation must contain at least two copies.
fn max_period(floor: i64, n: usize) -> usize {
    ((floor.max(0) / (2 * LN_TWO)) as usize).min(n / 2)
}

fn period_cost(length: usize) -> i64 {
    // Elias gamma code for a positive period.
    i64::from(2 * length.ilog2() + 1) * LN_TWO
}

impl Mapper<'_> {
    fn observed_base(&self, relation: &Relation, q: usize) -> (usize, i64) {
        let (base, support) = self
            .profiles
            .likelihood(relation, q, GenomicOrientation::Forward)
            .into_iter()
            .enumerate()
            .max_by_key(|&(_, s)| s)
            .unwrap();
        (base, support.clamp(0, 2 * LN_TWO))
    }

    fn period_scores<'a>(
        &self,
        calls: &'a [(usize, i64)],
        length: usize,
    ) -> impl Iterator<Item = i64> + 'a {
        let mismatch = self.policy.substitution_cost as i64;
        calls
            .iter()
            .zip(&calls[length..])
            .map(move |(&(predicted, support), &(called, reward))| {
                if support == 0 || reward == 0 {
                    0
                } else if predicted == called {
                    reward
                } else {
                    reward - mismatch
                }
            })
    }

    /// Bound how much of the source the raw sequence alone can explain.
    /// Unique flanks on either mate still support a genomic origin.
    pub(super) fn periodic_competitor(
        &self,
        relation: &Relation,
        components: &[Component],
    ) -> bool {
        let mut alternative = 0;
        let mut aligned = 0;
        for c in components {
            aligned += c.score;
            let calls: Vec<_> = (c.first..c.end)
                .map(|q| self.observed_base(relation, q))
                .collect();
            let mut best = 0;
            for length in 1..=max_period(self.floor, calls.len()) {
                let gain = self.period_scores(&calls, length).sum::<i64>() - period_cost(length);
                best = best.max(gain);
            }
            alternative += best;
        }
        alternative > 0 && aligned - alternative <= self.floor
    }
}

pub(super) struct JunctionBackground {
    first: usize,
    pub(super) periods: Vec<Period>,
}

pub(super) struct Period {
    pub(super) length: usize,
    pub(super) prefix: Vec<i64>,
    pub(super) open: i64,
}

impl JunctionBackground {
    pub(super) fn workspace_bytes(floor: i64, n: usize) -> usize {
        let periods = max_period(floor, n);
        n * size_of::<(usize, i64)>() + periods * (size_of::<Period>() + (n + 1) * size_of::<i64>())
    }

    pub(super) fn new(
        mapper: &Mapper<'_>,
        relation: &Relation,
        range: Range<usize>,
        comparison: ComparisonPolicy,
    ) -> Self {
        let n = range.len();
        let first = range.start;
        let max_period = max_period(mapper.floor, n);
        if max_period == 0 {
            return Self {
                first,
                periods: Vec::new(),
            };
        }
        // A copied observed base earns at most the information of a
        // collapsed letter in WGBS, independent of the flanks' chemistry.
        let limit = if comparison == ComparisonPolicy::Dna {
            2 * LN_TWO
        } else {
            LN_TWO
        };
        let calls: Vec<_> = range
            .map(|q| {
                let (called, reward) = mapper.observed_base(relation, q);
                (called, reward.min(limit))
            })
            .collect();
        let mut periods = Vec::with_capacity(max_period);
        let mut prefix = Vec::new();
        for length in 1..=max_period {
            let open = mapper.policy.clip_cost(1) + period_cost(length);
            prefix.clear();
            prefix.reserve_exact(n + 1);
            prefix.resize(length + 1, 0);
            let mut score = 0;
            for delta in mapper.period_scores(&calls, length) {
                score += delta;
                prefix.push(score);
            }
            // An uninformative period cannot outrank the uniform insert
            // at any legal pair of endpoints.
            let mut minimum = i64::MAX;
            let can_win = (2 * length..=n).any(|end| {
                minimum = minimum.min(prefix[end - length]);
                prefix[end] - minimum > open
            });
            if can_win {
                periods.push(Period {
                    length,
                    prefix: std::mem::take(&mut prefix),
                    open,
                });
            }
        }
        Self { first, periods }
    }

    pub(super) fn explained(&self, path: &Ranked, relation: &Relation) -> i64 {
        path.components
            .windows(2)
            .filter(|pair| relation.observed_junction(pair[0].end, pair[1].first))
            .map(|pair| self.gain(pair[0].end, pair[1].first))
            .sum()
    }

    pub(super) fn gain(&self, start: usize, end: usize) -> i64 {
        self.periods
            .iter()
            .take_while(|p| end - start >= 2 * p.length)
            .fold(0, |best, p| {
                best.max(
                    p.prefix[end - self.first] - p.prefix[start - self.first + p.length] - p.open,
                )
            })
    }
}
