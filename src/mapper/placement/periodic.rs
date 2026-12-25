//! Compare a proposed genomic source with a short motif. The first copy
//! carries no gain over a sequence of independent unknown bases.
use super::*;
use crate::mapper::alignment_semantics::LN_TWO;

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
