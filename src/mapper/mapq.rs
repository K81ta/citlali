//! Mapping confidence from the score margins of a selected placement.

use crate::fragment_record::MIN_CORRESPONDENCE_QUALITY;

/// Highest reportable MAPQ.
const MAX_MAPQ: u8 = 60;

// Convert fixed-point natural-log scores to Phred units.
pub(crate) fn margin_phred(best: i64, competing: i64) -> i128 {
    ((i128::from(best) - i128::from(competing)) * 4343) / (1000_i128 << 32)
}

/// The evidence that sets the MAPQ of a fragment or of one of its sources.
/// Only the resulting values are saved.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "diagnostics", derive(serde::Serialize))]
pub(crate) struct MapqEvidence {
    pub best_score: i64,
    /// The best placement that changes the fragment or this source.
    pub best_competitor_score: Option<i64>,
    /// Additional placements may compete with the selected identity.
    pub unresolved_competitor: bool,
    /// Support in Phred, before the non-tie minimum and competitor limits.
    pub support_cap: u8,
    /// Number of M columns in the deterministic representative.
    #[cfg(any(test, feature = "diagnostics"))]
    pub aligned_atoms: u64,
    /// Deduplicated retained competing identity witnesses; a lower bound on
    /// alternatives. This count and the next one serve the diagnostic trace.
    #[cfg(any(test, feature = "diagnostics"))]
    pub observed_competitors: u64,
    #[cfg(any(test, feature = "diagnostics"))]
    pub physical_atoms: u64,
}

impl MapqEvidence {
    pub fn new(best_score: i64, best_competitor_score: Option<i64>, support_cap: u8) -> Self {
        Self {
            best_score,
            best_competitor_score,
            support_cap,
            #[cfg(any(test, feature = "diagnostics"))]
            observed_competitors: u64::from(best_competitor_score.is_some()),
            ..Self::default()
        }
    }

    /// Convert a retained score margin into a conservative estimate, without
    /// claiming empirical calibration or an exhaustive search.
    pub(crate) fn mapq(self, tied: bool) -> u8 {
        if tied {
            return 0;
        }
        let support = i128::from(self.support_cap).max(1);
        let margin = self
            .best_competitor_score
            .map_or(support, |score| margin_phred(self.best_score, score));
        let cap = i128::from(if self.unresolved_competitor {
            MIN_CORRESPONDENCE_QUALITY - 1
        } else {
            MAX_MAPQ
        });
        margin.clamp(1, support.min(cap)) as u8
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn margin_handles_the_full_score_range() {
        let expected = i128::from(u64::MAX) * 4343 / (1000_i128 << 32);
        assert_eq!(margin_phred(i64::MAX, i64::MIN), expected);
        assert_eq!(margin_phred(i64::MIN, i64::MAX), -expected);
    }

    #[test]
    fn mapq_follows_the_score_margin_and_unresolved_cap() {
        const NAT: i64 = 1 << 32;
        let evidence = MapqEvidence::new(100 * NAT, Some(98 * NAT), 40);
        assert_eq!(evidence.mapq(false), 8);
        assert_eq!(evidence.mapq(true), 0);
        let repeat = MapqEvidence {
            best_competitor_score: Some(60 * NAT),
            ..evidence
        };
        let unresolved = MapqEvidence {
            unresolved_competitor: true,
            ..repeat
        };
        for (nats, expected) in [(4, 17), (6, 26), (7, 30), (10, 43), (40, 60)] {
            let margin = MapqEvidence::new(100 * NAT, Some((100 - nats) * NAT), 80);
            assert_eq!(margin.mapq(false), expected);
        }
        assert_eq!(unresolved.mapq(false), 19);
        assert_eq!(unresolved.mapq(true), 0);
    }

    #[test]
    fn no_runner_uses_aligned_support_and_the_unresolved_cap() {
        for cap in [0, 1, 17, 21, 60, 80] {
            let mut evidence = MapqEvidence::new(100, None, cap);
            assert_eq!(evidence.mapq(false), cap.clamp(1, 60));
            evidence.unresolved_competitor = true;
            assert_eq!(evidence.mapq(false), cap.clamp(1, 19));
            assert_eq!(evidence.mapq(true), 0);
        }
    }
}
