//! Vocabulary of the mapper, and its search/route methods on the result types
//! owned by `fragment_record`.

pub use crate::fragment_record::{AnalysisMode, GenomicOrientation};
use crate::mapper::align::{ComparisonPolicy, MethConversion};

/// Semantic event emitted by final alignment.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum BaseEvent {
    Exact,
    ChemistryConsistent,
    OtherSubstitution,
    Insertion,
    Deletion,
    Unresolved,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum FragmentRelation {
    SingleEnd,
    Overlap { r2_start_r1_index: usize },
    Separated,
}

/// How two neighboring sources of a fragment meet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum SegmentTransitionKind {
    ObservedSplit,
    /// The junction lies in the unread part between separated mates.
    UnobservedTransition,
}

impl AnalysisMode {
    pub const fn comparisons(self) -> &'static [ComparisonPolicy] {
        match self {
            Self::Dna => &[ComparisonPolicy::Dna],
            Self::Meth | Self::MethDirectional | Self::MethPbat => &[
                ComparisonPolicy::Meth(MethConversion::C2T),
                ComparisonPolicy::Meth(MethConversion::G2A),
            ],
        }
    }

    pub const fn allows(
        self,
        comparison: ComparisonPolicy,
        orientation: GenomicOrientation,
    ) -> bool {
        match self {
            Self::Dna => matches!(comparison, ComparisonPolicy::Dna),
            Self::Meth => matches!(
                comparison,
                ComparisonPolicy::Meth(MethConversion::C2T)
                    | ComparisonPolicy::Meth(MethConversion::G2A)
            ),
            Self::MethDirectional => matches!(
                (comparison, orientation),
                (
                    ComparisonPolicy::Meth(MethConversion::C2T),
                    GenomicOrientation::Forward
                ) | (
                    ComparisonPolicy::Meth(MethConversion::G2A),
                    GenomicOrientation::Reverse
                )
            ),
            Self::MethPbat => matches!(
                (comparison, orientation),
                (
                    ComparisonPolicy::Meth(MethConversion::G2A),
                    GenomicOrientation::Forward
                ) | (
                    ComparisonPolicy::Meth(MethConversion::C2T),
                    GenomicOrientation::Reverse
                )
            ),
        }
    }
}
