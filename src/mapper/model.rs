//! Mapper-specific search/route methods on result vocabulary types owned by `fragment_record`.

pub use crate::fragment_record::{AnalysisMode, GenomicOrientation, MappingState};
use crate::mapper::align::{ComparisonPolicy, MethConversion};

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
