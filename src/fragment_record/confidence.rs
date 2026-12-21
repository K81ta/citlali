//! Mapping confidence and placement evidence stored in fragment artifacts.

use super::MappingState;

pub(crate) const MIN_CORRESPONDENCE_QUALITY: u8 = 20;

/// Allowance for competitors that a limited search may have left unexamined,
/// equal to a tenfold higher error probability.
const LIMITED_SEARCH_PENALTY: i128 = 10;

// Convert fixed-point natural-log scores to Phred units.
pub(crate) fn margin_phred(best: i64, competing: i64) -> i128 {
    ((i128::from(best) - i128::from(competing)) * 4343) / (1000_i128 << 32)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum MapqStatus {
    NotApplicable,
    Calibrated(u8),
    Uncalibrated,
}

impl MapqStatus {
    pub const fn for_mapping_state(state: MappingState) -> Self {
        match state {
            MappingState::Mapped => Self::Uncalibrated,
            MappingState::Unmapped => Self::NotApplicable,
        }
    }

    pub(crate) fn projected(
        self,
        evidence: Option<MapqEvidence>,
        search: SearchDiagnostics,
        tied: bool,
    ) -> Option<u8> {
        if tied {
            return Some(0);
        }
        match self {
            Self::Calibrated(q @ 1..=254) => Some(q),
            Self::Uncalibrated => evidence.map(|evidence| evidence.estimated(search)),
            _ => None,
        }
    }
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

    /// Convert a retained score margin into a conservative estimate, without
    /// claiming empirical calibration or an exhaustive search.
    fn estimated(self, search: SearchDiagnostics) -> u8 {
        let support = i128::from(self.aligned_atoms.min(self.seed_supported_atoms)).max(1);
        let margin = self
            .best_competitor_score
            .map_or(support, |score| margin_phred(self.best_score, score));
        let (margin, cap) = if self.unresolved_competitor {
            (margin, 19)
        } else if self.competitor_absent_censored {
            (margin, if search.limited() { 20 } else { 30 })
        } else if search.limited() {
            // The allowance ranks accepted placements. It does not change
            // which placements reach the correspondence threshold.
            let threshold = i128::from(MIN_CORRESPONDENCE_QUALITY);
            let discounted = (margin - LIMITED_SEARCH_PENALTY).max(margin.min(threshold));
            (discounted, 60)
        } else {
            (margin, 60)
        };
        margin.clamp(1, support.min(cap)) as u8
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numeric_projection_preserves_calibration_limits_and_distinct_ties() {
        const NAT: i64 = 1 << 32;
        let search = SearchDiagnostics::default();
        let mut evidence = MapqEvidence::new(100 * NAT, Some(98 * NAT));
        evidence.aligned_atoms = 60;
        evidence.seed_supported_atoms = 40;
        let project = |status: MapqStatus, tied| status.projected(Some(evidence), search, tied);
        assert_eq!(project(MapqStatus::Uncalibrated, false), Some(8));
        assert_eq!(project(MapqStatus::Uncalibrated, true), Some(0));
        assert_eq!(project(MapqStatus::Calibrated(30), false), Some(30));
        assert_eq!(project(MapqStatus::Calibrated(255), false), None);
        assert_eq!(
            MapqStatus::Uncalibrated.projected(None, search, false),
            None
        );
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
            MapqStatus::Uncalibrated.projected(Some(evidence), repeat_search, false)
        };
        // Margins of 4, 6, 10 and 40 nats are 17, 26, 43 and 173 Phred.
        assert_eq!(limited(Some(96 * NAT), 80), Some(17));
        assert_eq!(limited(Some(94 * NAT), 80), Some(20));
        assert_eq!(limited(Some(90 * NAT), 80), Some(33));
        assert_eq!(limited(Some(60 * NAT), 80), Some(60));
        assert_eq!(limited(Some(60 * NAT), 40), Some(40));
        assert_eq!(limited(None, 80), Some(20));
        assert_eq!(
            MapqStatus::Uncalibrated.projected(Some(unresolved), repeat_search, false),
            Some(19)
        );
        assert_eq!(
            MapqStatus::Uncalibrated.projected(Some(unresolved), repeat_search, true),
            Some(0)
        );
    }
}
