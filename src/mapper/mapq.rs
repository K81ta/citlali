//! Mapping confidence from the score margins of a selected placement.

use std::ops::Range;

use crate::fragment_record::{
    BaseAcceptance, ChemistryComparison, RawTemplateRead, MIN_CORRESPONDENCE_QUALITY,
};
use crate::input::ReadRole;

/// Highest reportable MAPQ.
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

/// Whether the score margin supports accepting the selected correspondences.
pub(crate) fn sufficient(margin: i128, limited: bool) -> bool {
    margin - allowance(limited) >= i128::from(MIN_CORRESPONDENCE_QUALITY)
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
    #[cfg(any(test, feature = "diagnostics"))]
    /// For a general-search fragment, the source that sets its support cap.
    pub source_score: Option<i64>,
    #[cfg(any(test, feature = "diagnostics"))]
    pub validity_floor: Option<i64>,
    /// Number of M columns in the deterministic representative.
    #[cfg(any(test, feature = "diagnostics"))]
    pub aligned_atoms: u64,
    #[cfg(any(test, feature = "diagnostics"))]
    pub seed_supported_atoms: u64,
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

    /// Tier 1 limits support by aligned columns, including on a retry.
    #[cfg(test)]
    pub fn tier1(best: i64, competing: i64, atoms: u64, _rivals: usize) -> Self {
        let cap = atoms.min(u64::from(MAX_MAPQ)) as u8;
        Self {
            #[cfg(any(test, feature = "diagnostics"))]
            aligned_atoms: atoms,
            #[cfg(any(test, feature = "diagnostics"))]
            physical_atoms: atoms,
            #[cfg(any(test, feature = "diagnostics"))]
            seed_supported_atoms: atoms,
            #[cfg(any(test, feature = "diagnostics"))]
            observed_competitors: _rivals as u64,
            ..Self::new(best, Some(competing), cap)
        }
    }

    /// Compare whole placements for competition, but charge the validity
    /// floor once against the aligned pieces of the selected source alone.
    pub fn for_source(best_score: i64, source_score: i64, floor: i64) -> Self {
        let cap = margin_phred(source_score, floor).clamp(0, i128::from(MAX_MAPQ)) as u8;
        Self {
            #[cfg(any(test, feature = "diagnostics"))]
            source_score: Some(source_score),
            #[cfg(any(test, feature = "diagnostics"))]
            validity_floor: Some(floor),
            ..Self::new(best_score, None, cap)
        }
    }

    /// Include the score of a competitor that was seen but not solved.
    pub(crate) fn bound_competitor(&mut self, score: i64) {
        self.best_competitor_score = self.best_competitor_score.max(Some(score));
    }

    /// Convert a retained score margin into a conservative estimate, without
    /// claiming empirical calibration or an exhaustive search.
    pub(crate) fn mapq(self, search_limited: bool, tied: bool) -> u8 {
        if tied {
            return 0;
        }
        let support = i128::from(self.support_cap).max(1);
        let margin = self.best_competitor_score.map_or(support, |score| {
            margin_phred(self.best_score, score) - allowance(search_limited)
        });
        let cap = i128::from(if self.unresolved_competitor {
            MIN_CORRESPONDENCE_QUALITY - 1
        } else {
            MAX_MAPQ
        });
        margin.clamp(1, support.min(cap)) as u8
    }
}

/// Exact first/last aligned endpoints and assigned query evidence of a source.
/// Internal affine tracebacks do not change this assignment.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct ComponentAssignmentPiece {
    pub reference_range: Range<u64>,
    /// The part in which every close competitor places each base at the same
    /// coordinate. Absent if there is no such part, if one of them may have
    /// been left out, or if the fragment has no close competitor at all.
    pub shared_reference_range: Option<Range<u64>>,
    /// The bases of R1 and R2 in the piece.
    pub raw_intervals: [Option<Range<usize>>; 2],
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct ComponentAssignment {
    pub chemistry: ChemistryComparison,
    pub pieces: Vec<ComponentAssignmentPiece>,
}

impl ComponentAssignment {
    /// The parts that every close competitor aligns alike.
    fn shared_ranges(&self) -> impl Iterator<Item = Range<u64>> {
        (self.pieces.iter()).filter_map(|piece| piece.shared_reference_range.clone())
    }

    pub(crate) fn has_shared_coordinates(&self) -> bool {
        self.shared_ranges().next().is_some()
    }
}

/// One source of the selected placement. Its evidence compares the whole
/// objective with that of the best placement that changes the source.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct ComponentConfidence {
    pub assignment: ComponentAssignment,
    pub evidence: MapqEvidence,
}

/// The facts of a whole fragment that the confidence of its sources needs.
#[derive(Clone, Copy)]
pub(crate) struct FragmentConfidence<'a> {
    /// Whether another placement has the same score.
    pub tied: bool,
    pub search_limited: bool,
    pub evidence: MapqEvidence,
    pub reads: [Option<&'a RawTemplateRead>; 2],
}

impl FragmentConfidence<'_> {
    pub(crate) fn mapq(self) -> u8 {
        self.evidence.mapq(self.search_limited, self.tied)
    }

    /// Whether a competitor of equal score changes this source.
    pub(crate) fn source_tied(self, source: &ComponentConfidence) -> bool {
        self.tied && source.evidence.best_competitor_score == Some(source.evidence.best_score)
    }

    /// The MAPQ of one genomic source. Competitors that keep at least half of
    /// the bases of each of its mates in place do not count, so a tie elsewhere
    /// in the fragment or a shifted junction does not lower it.
    pub(crate) fn source_mapq(self, source: &ComponentConfidence) -> u8 {
        let quality = (source.evidence).mapq(self.search_limited, self.source_tied(source));
        if self.other_copies_may_be_unseen(&source.assignment) {
            return quality.min(MIN_CORRESPONDENCE_QUALITY - 1);
        }
        quality
    }

    /// With truncated search, a short piece of a tied fragment may only look
    /// fixed because the other copies of its seed were never located.
    fn other_copies_may_be_unseen(self, assignment: &ComponentAssignment) -> bool {
        self.tied && self.search_limited && !self.covers_template_read(assignment)
    }

    fn covers_template_read(self, assignment: &ComponentAssignment) -> bool {
        assignment.pieces.iter().any(|piece| {
            ReadRole::ALL.into_iter().any(|role| {
                let raw = &piece.raw_intervals[role.index()];
                let (Some(raw), Some(read)) = (raw, self.reads[role.index()]) else {
                    return false;
                };
                raw.start == 0 && raw.end as u64 == read.template_end
            })
        })
    }

    /// Whether another placement of the fragment is too close to be excluded.
    fn has_close_competitor(self) -> bool {
        self.tied
            || self.evidence.best_competitor_score.is_some_and(|score| {
                !sufficient(
                    margin_phred(self.evidence.best_score, score),
                    self.search_limited,
                )
            })
    }

    /// The rule for the bases of a source that has enough support. A high
    /// MAPQ is not enough: it admits competitors at the same locus that move
    /// some of the bases.
    pub(crate) fn acceptance(self, source: &ComponentConfidence) -> Option<BaseAcceptance> {
        if source.evidence.unresolved_competitor
            || source.evidence.support_cap < MIN_CORRESPONDENCE_QUALITY
            || self.other_copies_may_be_unseen(&source.assignment)
        {
            return None;
        }
        if !self.has_close_competitor() {
            return Some(BaseAcceptance::Unrivaled);
        }
        let shared: Vec<_> = source.assignment.shared_ranges().collect();
        (!shared.is_empty()).then_some(BaseAcceptance::Shared(shared))
    }
}

#[cfg(test)]
#[allow(clippy::single_range_in_vec_init)] // `Shared` holds ranges.
mod tests {
    use super::*;

    #[test]
    fn margin_handles_the_full_score_range() {
        let expected = i128::from(u64::MAX) * 4343 / (1000_i128 << 32);
        assert_eq!(margin_phred(i64::MAX, i64::MIN), expected);
        assert_eq!(margin_phred(i64::MIN, i64::MAX), -expected);
    }

    #[test]
    fn mapq_follows_the_score_margin_and_search_limits() {
        const NAT: i64 = 1 << 32;
        let evidence = MapqEvidence::new(100 * NAT, Some(98 * NAT), 40);
        assert_eq!(evidence.mapq(false, false), 8);
        assert_eq!(evidence.mapq(false, true), 0);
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
                support_cap: support,
                ..evidence
            };
            evidence.mapq(true, false)
        };
        // Margins of 4, 6, 7 and 10 nats are 17, 26, 30 and 43 Phred. One
        // substitution does not reach the correspondence threshold.
        assert_eq!(limited(Some(96 * NAT), 80), 7);
        assert_eq!(limited(Some(94 * NAT), 80), 16);
        assert_eq!(limited(Some(93 * NAT), 80), 20);
        assert_eq!(limited(Some(90 * NAT), 80), 33);
        assert_eq!(limited(Some(60 * NAT), 80), 60);
        assert_eq!(limited(Some(60 * NAT), 40), 40);
        assert_eq!(limited(None, 80), 60);
        assert_eq!(unresolved.mapq(true, false), 19);
        assert_eq!(unresolved.mapq(true, true), 0);
        for (limited, accepted) in [(false, 20), (true, 30)] {
            assert!(!sufficient(accepted - 1, limited));
            assert!(sufficient(accepted, limited));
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
    fn an_unresolved_competitor_does_not_bypass_the_limited_search_penalty() {
        const NAT: i64 = 1 << 32;
        // These score gaps give margins of 21 and 35 Phred, respectively.
        for (score_gap, unflagged, flagged) in [(5 * NAT, 11, 11), (81 * NAT / 10, 25, 19)] {
            let mut evidence = MapqEvidence::new(100 * NAT, Some(100 * NAT - score_gap), 60);
            assert_eq!(evidence.mapq(true, false), unflagged);
            evidence.unresolved_competitor = true;
            assert_eq!(evidence.mapq(true, false), flagged);
        }
    }

    #[test]
    fn without_a_competitor_score_only_support_and_an_unresolved_competitor_limit_mapq() {
        let floor = 24 << 32;
        for (nats, expected) in [(-1, 1), (0, 1), (4, 17), (5, 21), (14, 60)] {
            let mut evidence = MapqEvidence::for_source(100 << 32, floor + (nats << 32), floor);
            for limited in [false, true] {
                evidence.unresolved_competitor = false;
                assert_eq!(evidence.mapq(limited, false), expected);
                evidence.unresolved_competitor = true;
                assert_eq!(evidence.mapq(limited, false), expected.min(19));
            }
        }
    }

    #[test]
    fn the_better_of_a_solved_and_an_unsolved_competitor_counts() {
        for (solved, unsolved, best) in [(None, 5, 5), (Some(3), 5, 5), (Some(7), 5, 7)] {
            let mut evidence = MapqEvidence::new(100, solved, 60);
            evidence.bound_competitor(unsolved);
            assert_eq!(evidence.best_competitor_score, Some(best));
        }
    }

    fn read(length: usize) -> RawTemplateRead {
        RawTemplateRead {
            sequence: vec![b'A'; length],
            quality: vec![b'I'; length],
            template_end: length as u64,
        }
    }

    /// A source that holds these bases of R1 at the same coordinates.
    fn source(raw: Range<usize>, shared: Option<Range<u64>>) -> ComponentConfidence {
        let evidence = MapqEvidence::new(1 << 32, None, 40);
        ComponentConfidence {
            assignment: ComponentAssignment {
                chemistry: ChemistryComparison::C2T,
                pieces: vec![ComponentAssignmentPiece {
                    reference_range: raw.start as u64..raw.end as u64,
                    shared_reference_range: shared,
                    raw_intervals: [Some(raw), None],
                }],
            },
            evidence,
        }
    }

    #[test]
    fn close_competitors_admit_only_the_shared_bases_of_each_source() {
        let read = read(100);
        let fragment = |competitor, tied, search_limited| FragmentConfidence {
            tied,
            search_limited,
            evidence: MapqEvidence::new(1 << 32, competitor, 60),
            reads: [Some(&read), None],
        };
        let unique = source(0..50, None);
        let part = source(0..50, Some(20..22));
        let shared = Some(BaseAcceptance::Shared(vec![20..22]));
        for (competitor, tied, limited, whole, some) in [
            (None, false, false, Some(BaseAcceptance::Unrivaled), None),
            // One nat is 4 Phred.
            (Some(0), false, false, None, Some(&shared)),
            (Some(1 << 32), true, false, None, Some(&shared)),
            // 21 Phred suffice, but not after a limited search.
            (
                Some(-4 << 32),
                false,
                false,
                Some(BaseAcceptance::Unrivaled),
                None,
            ),
            (Some(-4 << 32), false, true, None, Some(&shared)),
        ] {
            let fragment = fragment(competitor, tied, limited);
            // The source keeps its MAPQ in all cases.
            assert_eq!(fragment.source_mapq(&unique), 40);
            assert_eq!(fragment.acceptance(&unique), whole);
            assert_eq!(&fragment.acceptance(&part), some.unwrap_or(&whole));
        }

        // Every base of a source is refused if the source itself is in doubt.
        let tied = fragment(Some(1 << 32), true, false);
        let limited = fragment(Some(1 << 32), true, true);
        assert_eq!(limited.acceptance(&part), None);
        assert_eq!(limited.source_mapq(&part), 19);
        let whole = source(0..100, Some(20..22));
        assert_eq!(limited.acceptance(&whole), shared);
        assert_eq!(limited.source_mapq(&whole), 40);
        let mut doubtful = part.clone();
        doubtful.evidence.unresolved_competitor = true;
        assert_eq!(tied.acceptance(&doubtful), None);
        let mut doubtful = part.clone();
        doubtful.evidence = MapqEvidence::for_source(1 << 32, 9 << 31, 0);
        assert_eq!(tied.acceptance(&doubtful), None);
        doubtful.evidence = MapqEvidence::for_source(1 << 32, 19 << 30, 0);
        doubtful.evidence.bound_competitor(1 << 32);
        assert_eq!(tied.source_mapq(&doubtful), 0);
        assert_eq!(tied.acceptance(&doubtful), shared);
    }

    #[test]
    fn a_tie_lowers_only_the_sources_that_it_changes() {
        let read = read(50);
        let fragment = FragmentConfidence {
            tied: true,
            search_limited: false,
            evidence: MapqEvidence::new(1 << 32, Some(1 << 32), 60),
            reads: [Some(&read), None],
        };
        let kept = source(0..50, None);
        let mut changed = kept.clone();
        changed.evidence.bound_competitor(1 << 32);
        assert_eq!(fragment.mapq(), 0);
        assert_eq!(
            [&kept, &changed].map(|s| fragment.source_tied(s)),
            [false, true]
        );
        assert_eq!([&kept, &changed].map(|s| fragment.source_mapq(s)), [40, 0]);
    }
}
