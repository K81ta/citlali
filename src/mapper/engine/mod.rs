//! Certified-margin DNA and bisulfite mapping. Each arm searches one oriented alphabet.
//! The pipeline compares them in physical fragment order before assigning confidence.
pub(crate) mod pipeline;
pub(crate) mod stats;

pub(crate) mod banded_sw;
pub(crate) mod candidates;
pub(crate) mod certificate;
pub(crate) mod corridor;
pub(crate) mod emit;
mod fragment;
pub(crate) mod keys;
mod overlap;
pub(crate) mod residual;
pub(crate) mod ring;
pub(crate) mod verify;

use super::model::GenomicOrientation;
use crate::fragment_record::ChemistryComparison;
use crate::search::SearchSpace;

const MAX_BASES: usize = 384;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Arm {
    pub(crate) orientation: GenomicOrientation,
    pub(crate) chemistry: ChemistryComparison,
}

impl Arm {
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

/// Caller-supplied integer penalty for each decoded Phred value. The
/// verifier and the certificate must use precisely the same units.
pub(crate) type Penalties = [u8; 256];

#[cfg(test)]
mod tests;

#[cfg(test)]
mod regression;
