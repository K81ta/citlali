//! Only the ordered consumer observes winners, including those without calls.
use super::{ContigTotals, CytosineContext};
use crate::methylation::non_conversion::{
    NonConversionContext, NonConversionFilter, NonConversionRate,
};
use serde::Serialize;

#[derive(Debug, Clone, Serialize)]
pub struct NonConversion {
    pub evaluated_representatives: u64,
    pub pre_filter: PreFilter,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub applied_filter: Option<AppliedFilter>,
}

#[derive(Debug, Clone, Serialize)]
pub struct PreFilter {
    pub min_retained: u64,
    pub min_rate: NonConversionRate,
    pub ch: Indicator,
    pub cpy: Indicator,
}

#[derive(Debug, Clone, Default, Serialize)]
pub struct Indicator {
    pub meeting_rule: u64,
    pub fraction: Option<f64>,
    pub insufficient_callable_sites: u64,
    pub retention_histogram: [u64; 20],
}

#[derive(Debug, Clone, Serialize)]
pub struct AppliedFilter {
    #[serde(flatten)]
    pub rule: NonConversionFilter,
    pub excluded_representatives: u64,
    pub fraction: Option<f64>,
    pub removed_calls: RemovedCalls,
}

#[derive(Debug, Clone, Default, Serialize)]
pub struct RemovedCalls {
    pub cg: Calls,
    pub chg: Calls,
    pub chh: Calls,
}

#[derive(Debug, Clone, Copy, Default, Serialize)]
pub struct Calls {
    pub methylated: u64,
    pub unmethylated: u64,
}

const OVERFLOW: &str = "non-conversion count overflow";

impl Calls {
    fn add(&mut self, [m, u, _]: [u32; 3]) -> Result<(), String> {
        self.methylated = self.methylated.checked_add(m.into()).ok_or(OVERFLOW)?;
        self.unmethylated = self.unmethylated.checked_add(u.into()).ok_or(OVERFLOW)?;
        Ok(())
    }

    fn total(self) -> u64 {
        // Within one representative, the reducer bounds all calls by u32::MAX.
        self.methylated + self.unmethylated
    }
}

impl Indicator {
    fn observe(&mut self, calls: Calls) {
        let fixed = NonConversionFilter::default();
        let n = calls.total();
        if n < fixed.min_retained.get() {
            self.insufficient_callable_sites += 1;
            return;
        }
        let m = calls.methylated;
        // The reducer bounds calls per representative: m <= n <= u32::MAX.
        debug_assert!(m <= u64::MAX / 20);
        let bin = ((m * 20) / n).min(19) as usize;
        self.retention_histogram[bin] += 1;
        self.meeting_rule += u64::from(fixed.matches(m, n));
    }
}

impl NonConversion {
    pub(crate) fn new(filter: Option<NonConversionFilter>) -> Self {
        let fixed = NonConversionFilter::default();
        Self {
            evaluated_representatives: 0,
            pre_filter: PreFilter {
                min_retained: fixed.min_retained.get(),
                min_rate: fixed.min_rate,
                ch: Indicator::default(),
                cpy: Indicator::default(),
            },
            applied_filter: filter.map(|rule| AppliedFilter {
                rule,
                excluded_representatives: 0,
                fraction: None,
                removed_calls: RemovedCalls::default(),
            }),
        }
    }

    pub(super) fn exclude(&mut self, totals: &[ContigTotals]) -> Result<bool, String> {
        use CytosineContext::{Cg, Chg, Chh};
        // Each remaining representative counter increases by at most one here.
        self.evaluated_representatives = self
            .evaluated_representatives
            .checked_add(1)
            .ok_or(OVERFLOW)?;
        let (mut ch, mut cpy) = (Calls::default(), Calls::default());
        for total in totals {
            ch.add(total.contexts[Chg as usize])?;
            ch.add(total.contexts[Chh as usize])?;
            cpy.methylated += u64::from(total.cpy[0]);
            cpy.unmethylated += u64::from(total.cpy[1]);
        }
        self.pre_filter.ch.observe(ch);
        self.pre_filter.cpy.observe(cpy);
        let Some(filter) = &mut self.applied_filter else {
            return Ok(false);
        };
        let calls = match filter.rule.context {
            NonConversionContext::Ch => ch,
            NonConversionContext::Cpy => cpy,
        };
        if !filter.rule.matches(calls.methylated, calls.total()) {
            return Ok(false);
        }
        filter.excluded_representatives += 1;
        let removed = &mut filter.removed_calls;
        for total in totals {
            removed.cg.add(total.contexts[Cg as usize])?;
            removed.chg.add(total.contexts[Chg as usize])?;
            removed.chh.add(total.contexts[Chh as usize])?;
        }
        Ok(true)
    }

    pub(super) fn finish(mut self) -> Self {
        let n = self.evaluated_representatives;
        let share = |count| (n != 0).then(|| count as f64 / n as f64);
        for indicator in [&mut self.pre_filter.ch, &mut self.pre_filter.cpy] {
            indicator.fraction = share(indicator.meeting_rule);
        }
        if let Some(filter) = &mut self.applied_filter {
            filter.fraction = share(filter.excluded_representatives);
        }
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn independent_rules_pool_contigs_and_include_empty_winners() {
        let part = |contig, m, u, cpy| ContigTotals {
            contig,
            contexts: [[1, 0, 0], [m, 0, 0], [0, u, 1], [9, 0, 0]],
            cpy,
        };
        let a = [part(0, 3, 0, [0, 0]), part(1, 2, 5, [0, 5])];
        let b = [part(0, 5, 6, [5, 0])];
        let c = [part(0, 4, 0, [4, 0])];
        let default = NonConversionFilter::default();
        let cpy = NonConversionFilter {
            context: NonConversionContext::Cpy,
            min_rate: "70%".parse().unwrap(),
            ..default
        };
        for (rule, expected) in [
            (None, [false; 4]),
            (Some(default), [true, false, false, false]),
            (Some(cpy), [false, true, false, false]),
            (
                Some(NonConversionFilter {
                    min_retained: 4.try_into().unwrap(),
                    min_rate: "1".parse().unwrap(),
                    ..cpy
                }),
                [false, true, true, false],
            ),
        ] {
            let mut qc = NonConversion::new(rule);
            assert_eq!(
                [&a[..], &b, &c, &[]].map(|t| qc.exclude(t).unwrap()),
                expected
            );
            let qc = qc.finish();
            for indicator in [&qc.pre_filter.ch, &qc.pre_filter.cpy] {
                assert_eq!(indicator.fraction, Some(0.25));
                assert_eq!(indicator.insufficient_callable_sites, 2);
            }
            assert_eq!(qc.pre_filter.ch.retention_histogram[10], 1);
            assert_eq!(qc.pre_filter.ch.retention_histogram[9], 1);
            assert_eq!(qc.pre_filter.cpy.retention_histogram[0], 1);
            assert_eq!(qc.pre_filter.cpy.retention_histogram[19], 1);
            if let Some(filter) = qc.applied_filter {
                assert_eq!(
                    filter.removed_calls.chh.unmethylated,
                    if expected[0] { 5 } else { 6 }
                );
            }
        }
    }

    #[test]
    fn missing_and_zero_fractions_are_distinct() {
        let mut qc = NonConversion::new(Some(Default::default()));
        assert_eq!(qc.clone().finish().applied_filter.unwrap().fraction, None);
        assert!(!qc.exclude(&[]).unwrap());
        assert_eq!(
            qc.clone().finish().applied_filter.unwrap().fraction,
            Some(0.0)
        );
        qc.evaluated_representatives = u64::MAX;
        assert!(qc.exclude(&[]).is_err());
        let mut calls = Calls {
            methylated: u64::MAX,
            unmethylated: 0,
        };
        assert!(calls.add([1, 0, 0]).is_err());
    }
}
