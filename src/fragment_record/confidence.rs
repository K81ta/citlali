//! Mapping confidence and placement evidence stored in fragment artifacts.

pub(crate) const MIN_CORRESPONDENCE_QUALITY: u8 = 20;

/// Highest MAPQ. It is reached when no competitor comes closer than this.
const MAX_MAPQ: u8 = 60;

/// Allowance for competitors that a limited search may have left unexamined,
/// equal to a tenfold higher error probability. A single substitution then no
/// longer supports a placement when another copy may have gone unseen.
const LIMITED_SEARCH_PENALTY: i128 = 10;

// Convert fixed-point natural-log scores to Phred units.
pub(crate) fn margin_phred(best: i64, competing: i64) -> i128 {
    ((i128::from(best) - i128::from(competing)) * 4343) / (1000_i128 << 32)
}

fn allowance(limited: bool) -> i128 {
    if limited {
        LIMITED_SEARCH_PENALTY
    } else {
        0
    }
}

/// Whether a competitor is so far behind, in Phred units, that its exact
/// score no longer changes the MAPQ.
pub(crate) fn negligible(margin: i128, limited: bool) -> bool {
    margin - allowance(limited) >= i128::from(MAX_MAPQ)
}

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct SearchDiagnostics {
    pub seed_occurrences: u64,
    pub retained_anchors: u64,
    pub genomic_candidates: u64,
    pub anchor_budget_reached: bool,
    pub unlocated_occurrences: u64,
    /// R1/R2/shared, then forward/reverse, then DNA/C2T/G2A.
    pub route_anchors: [u64; 18],
}

impl SearchDiagnostics {
    pub(crate) fn limited(&self) -> bool {
        self.anchor_budget_reached || self.unlocated_occurrences > 0
    }

    fn allowance(&self) -> i128 {
        allowance(self.limited())
    }

    /// Whether a competitor is far enough behind, in Phred units, to accept
    /// the correspondences of the selected placement.
    pub(crate) fn sufficient(&self, margin: i128) -> bool {
        margin - self.allowance() >= i128::from(MIN_CORRESPONDENCE_QUALITY)
    }

    /// Add the search of the same reads under another physical relation.
    pub(crate) fn absorb(&mut self, other: Self) {
        self.seed_occurrences += other.seed_occurrences;
        self.retained_anchors += other.retained_anchors;
        self.genomic_candidates += other.genomic_candidates;
        self.anchor_budget_reached |= other.anchor_budget_reached;
        self.unlocated_occurrences += other.unlocated_occurrences;
        for (mine, theirs) in self.route_anchors.iter_mut().zip(other.route_anchors) {
            *mine += theirs;
        }
    }

    /// Take over what another search left unexamined.
    pub(crate) fn limit_as(&mut self, other: &Self) {
        self.anchor_budget_reached = other.anchor_budget_reached;
        self.unlocated_occurrences = other.unlocated_occurrences;
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct MapqEvidence {
    pub best_score: i64,
    pub best_competitor_score: Option<i64>,
    pub competitor_absent_censored: bool,
    /// Additional placements may compete with the selected identity.
    pub unresolved_competitor: bool,
    /// Deduplicated retained competing identity witnesses; a lower bound on alternatives.
    pub observed_competitors: u64,
    /// Selected identity plus retained competing witnesses with the same best score.
    pub equal_best_candidates: u64,
    pub physical_atoms: u64,
    /// Number of M columns in the deterministic representative.
    pub aligned_atoms: u64,
    pub seed_supported_atoms: u64,
    pub genomic_sources: u64,
}

impl MapqEvidence {
    pub fn new(best_score: i64, best_competitor_score: Option<i64>) -> Self {
        Self {
            best_score,
            best_competitor_score,
            competitor_absent_censored: best_competitor_score.is_none(),
            unresolved_competitor: false,
            observed_competitors: u64::from(best_competitor_score.is_some()),
            equal_best_candidates: 1,
            physical_atoms: 0,
            aligned_atoms: 0,
            seed_supported_atoms: 0,
            genomic_sources: 0,
        }
    }

    /// Include the score of a competitor that was seen but not solved.
    pub(crate) fn bound_competitor(&mut self, score: i64) {
        self.best_competitor_score = self.best_competitor_score.max(Some(score));
        self.competitor_absent_censored = false;
    }

    /// Convert a retained score margin into a conservative estimate, without
    /// claiming empirical calibration or an exhaustive search.
    pub(crate) fn mapq(self, search: SearchDiagnostics, tied: bool) -> u8 {
        if tied {
            return 0;
        }
        let support = i128::from(self.aligned_atoms.min(self.seed_supported_atoms)).max(1);
        let margin = self
            .best_competitor_score
            .map_or(support, |score| margin_phred(self.best_score, score));
        let (margin, cap) = if self.unresolved_competitor {
            (margin, 19)
        } else if self.competitor_absent_censored {
            (margin, if search.limited() { 20 } else { 30 })
        } else {
            (margin - search.allowance(), i128::from(MAX_MAPQ))
        };
        margin.clamp(1, support.min(cap)) as u8
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mapq_follows_the_score_margin_and_search_limits() {
        const NAT: i64 = 1 << 32;
        let search = SearchDiagnostics::default();
        let mut evidence = MapqEvidence::new(100 * NAT, Some(98 * NAT));
        evidence.aligned_atoms = 60;
        evidence.seed_supported_atoms = 40;
        assert_eq!(evidence.mapq(search, false), 8);
        assert_eq!(evidence.mapq(search, true), 0);
        let repeat_search = SearchDiagnostics {
            anchor_budget_reached: true,
            unlocated_occurrences: 300,
            ..search
        };
        let repeat = MapqEvidence {
            best_competitor_score: Some(60 * NAT),
            ..evidence
        };
        let unresolved = MapqEvidence {
            unresolved_competitor: true,
            ..repeat
        };
        let limited = |best_competitor_score, support| {
            let evidence = MapqEvidence {
                best_competitor_score,
                competitor_absent_censored: best_competitor_score.is_none(),
                aligned_atoms: support,
                seed_supported_atoms: support,
                ..evidence
            };
            evidence.mapq(repeat_search, false)
        };
        // Margins of 4, 6, 7 and 10 nats are 17, 26, 30 and 43 Phred. One
        // substitution does not reach the correspondence threshold.
        assert_eq!(limited(Some(96 * NAT), 80), 7);
        assert_eq!(limited(Some(94 * NAT), 80), 16);
        assert_eq!(limited(Some(93 * NAT), 80), 20);
        assert_eq!(limited(Some(90 * NAT), 80), 33);
        assert_eq!(limited(Some(60 * NAT), 80), 60);
        assert_eq!(limited(Some(60 * NAT), 40), 40);
        assert_eq!(limited(None, 80), 20);
        assert_eq!(unresolved.mapq(repeat_search, false), 19);
        assert_eq!(unresolved.mapq(repeat_search, true), 0);
        for (search, accepted) in [(search, 20), (repeat_search, 30)] {
            assert!(!search.sufficient(accepted - 1));
            assert!(search.sufficient(accepted));
        }
        for (margin, unlimited, limited) in [
            (59, false, false),
            (60, true, false),
            (69, true, false),
            (70, true, true),
        ] {
            assert_eq!(negligible(margin, false), unlimited);
            assert_eq!(negligible(margin, true), limited);
        }
    }

    #[test]
    fn the_better_of_a_solved_and_an_unsolved_competitor_counts() {
        for (solved, unsolved, best) in [(None, 5, 5), (Some(3), 5, 5), (Some(7), 5, 7)] {
            let mut evidence = MapqEvidence::new(100, solved);
            evidence.bound_competitor(unsolved);
            assert_eq!(evidence.best_competitor_score, Some(best));
            assert!(!evidence.competitor_absent_censored);
        }
    }
}
