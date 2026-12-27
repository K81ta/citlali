//! Numerical policies used by one production mapping run.

use crate::mapper::model::AnalysisMode;
use crate::mapper::score::WholeFragmentScorePolicy;

/// The limit itself. Only the benchmark's enlarged arm ever scales it.
#[cfg(not(feature = "diagnostics"))]
pub(crate) const fn scaled(limit: usize, _factor: usize) -> usize {
    limit
}
#[cfg(feature = "diagnostics")]
pub(crate) use crate::diagnostics::scaled;

/// Deterministic finite candidate and local extension limits. Reaching a limit
/// completes this policy; it is not an execution failure or a completeness proof.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct SearchPolicy {
    pub(crate) max_mate_gap: u64,
    pub(crate) validity_floor: ValidityFloorPolicy,
}

impl Default for SearchPolicy {
    fn default() -> Self {
        Self {
            max_mate_gap: Self::DEFAULT_MAX_MATE_GAP,
            validity_floor: ValidityFloorPolicy::default(),
        }
    }
}
#[cfg(test)]
thread_local! {
    pub(super) static TEST_PRIMARY_ANCHORS: std::cell::Cell<usize> = const {
        std::cell::Cell::new(SearchPolicy::PRIMARY_ANCHORS)
    };
}

impl SearchPolicy {
    /// Postings sampled when flank narrowing still exceeds the full search limit.
    pub(crate) const COMMON_SAMPLE: usize = 64;
    pub(crate) const PRIMARY_ANCHORS: usize = 24;
    /// Anchored loci of each mate beside which the other is searched.
    pub(crate) const LOCAL_LOCI: usize = 2;
    /// Placements of the other mate retained beside one locus.
    pub(crate) const LOCAL_COPIES: usize = 2;
    /// A wider allowed gap does not widen the search beside an anchor.
    pub(crate) const MAX_LOCAL_GAP: u64 = 4096;
    /// Maximum reference gap between aligned inner ends of a separated same-source pair.
    pub(crate) const DEFAULT_MAX_MATE_GAP: u64 = 1000;
    pub(crate) const MIN_SEED: usize = 8;
    pub(crate) const CORRIDOR_SLACK: usize = 24;
    /// Maximum number of ranked distinct placement witnesses retained at once.
    pub(crate) const WITNESSES: usize = 16;
    pub(crate) fn primary_anchors() -> usize {
        #[cfg(test)]
        let limit = TEST_PRIMARY_ANCHORS.get();
        #[cfg(not(test))]
        let limit = Self::PRIMARY_ANCHORS;
        scaled(limit, 4)
    }
    pub(crate) fn local_anchors() -> usize {
        2 * Self::local_loci() * Self::LOCAL_COPIES
    }
    pub(crate) fn local_loci() -> usize {
        scaled(Self::LOCAL_LOCI, 4)
    }
    pub(crate) fn anchors() -> usize {
        Self::primary_anchors() + Self::local_anchors()
    }
    pub(crate) fn witnesses() -> usize {
        scaled(Self::WITNESSES, 4)
    }
    /// Maximum loss of physical overlap agreement to consider a nearby length.
    pub(crate) const OVERLAP_DROP: i64 = 6 * (1_i64 << 32);
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ValidityFloorPolicy(i64);

impl Default for ValidityFloorPolicy {
    fn default() -> Self {
        Self(4 << 32)
    }
}

impl ValidityFloorPolicy {
    pub fn score(self) -> i64 {
        self.0
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ProductionMappingPolicy {
    pub score: WholeFragmentScorePolicy,
    pub validity_floor: ValidityFloorPolicy,
}

impl ProductionMappingPolicy {
    pub fn for_reference(mode: AnalysisMode, bases: u64) -> Self {
        // Information needed to specify one orientation and genomic
        // position. Chemistry is accounted for in the per-base emissions.
        let strands = if mode == AnalysisMode::Meth { 2 } else { 1 };
        let bits = u64::from(u64::BITS - bases.saturating_sub(1).leading_zeros()) + strands;
        let evidence = bits * crate::mapper::alignment_semantics::LN_TWO as u64;
        let validity_floor =
            ValidityFloorPolicy((evidence as i64).max(ValidityFloorPolicy::default().score()));
        let gap_open_cost = 7 << 32;
        // Four-letter matches carry more evidence per base. A stronger
        // prior here limits incidental short matches on DNA fragments.
        let junction_cost = if mode == AnalysisMode::Dna {
            2 << 32
        } else {
            crate::mapper::alignment_semantics::LN_TWO as u64
        };
        Self {
            score: WholeFragmentScorePolicy {
                substitution_cost: 5 << 32,
                gap_open_cost,
                // With the extra-source cost below, a gap of several
                // dozen bases can still explain two collinear flanks.
                gap_extend_cost: 1 << 30,
                // An extra outer source saves a terminal clip.
                segment_open_cost: (evidence + gap_open_cost).max(12 << 32) + junction_cost,
            },
            validity_floor,
        }
    }
}
