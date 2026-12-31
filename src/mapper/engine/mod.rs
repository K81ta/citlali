//! Seed and score in physical fragment order. Only measured placements compete.
pub(crate) mod pipeline;
pub(crate) mod stats;

pub(crate) mod banded_sw;
pub(crate) mod corridor;
pub(crate) mod emit;
mod fragment;
pub(crate) mod keys;
mod overlap;
pub(crate) mod residual;
pub(crate) mod verify;

use super::model::GenomicOrientation;
use crate::fragment_record::ChemistryComparison;
use crate::search::SearchSpace;

const MAX_BASES: usize = 384;
// A perfect projected column earns two units. Apply the same minimum
// to seed extensions, affine paths and the common span of ambiguous hits.
const MIN_PLACEMENT_SCORE: i32 = 24;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Arm {
    pub(crate) orientation: GenomicOrientation,
    pub(crate) chemistry: ChemistryComparison,
}

impl Arm {
    /// The original read conversion (XR) is unchanged when a split
    /// reverses strand and reference conversion together. DNA has one group.
    fn original_conversion(self) -> ChemistryComparison {
        use ChemistryComparison::*;
        match (self.orientation, self.chemistry) {
            (GenomicOrientation::Reverse, C2T) => G2A,
            (GenomicOrientation::Reverse, G2A) => C2T,
            (_, c) => c,
        }
    }

    fn space(self) -> SearchSpace {
        self.chemistry.search_space()
    }
}
impl ChemistryComparison {
    pub(crate) fn search_space(self) -> SearchSpace {
        match self {
            ChemistryComparison::Dna => SearchSpace::Dna,
            ChemistryComparison::C2T => SearchSpace::C2t,
            ChemistryComparison::G2A => SearchSpace::G2a,
        }
    }
}

/// Caller-supplied integer penalty for each decoded Phred value.
pub(crate) type Penalties = [u8; 256];

#[cfg(test)]
mod tests;

#[cfg(test)]
mod regression;
