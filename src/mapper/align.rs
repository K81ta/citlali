//! Shared alignment evidence, scoring policy, and semantic event types.
//!
//! Final detailed alignment is owned by the ExactMapper Finalizer and compares
//! raw observations with canonical bases under the selected chemistry policy.

pub use crate::fragment_record::BaseEvent;

pub(crate) const UNREACHABLE: i64 = i64::MIN / 4;

/// Explicit orientation of one raw base relative to the physical-query order.
///
/// The alignment layer never infers this from an R1/R2 label.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ObservationOrientation {
    AsObserved,
    ReverseComplement,
}

/// One raw observation contributing to one physical nucleotide.
///
/// `phred` is decoded Phred quality; quality-encoding detection is outside this
/// layer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RawBaseObservation {
    pub raw_base: u8,
    pub phred: u8,
    pub orientation: ObservationOrientation,
}

impl RawBaseObservation {
    pub const fn new(raw_base: u8, phred: u8, orientation: ObservationOrientation) -> Self {
        Self {
            raw_base,
            phred,
            orientation,
        }
    }
}

/// WGBS-like chemistry direction used by final base comparison.
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, serde::Serialize, serde::Deserialize,
)]
pub enum MethConversion {
    C2T,
    G2A,
}

/// Base-comparison table selected by the mapper state.
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, serde::Serialize, serde::Deserialize,
)]
pub enum ComparisonPolicy {
    Dna,
    Meth(MethConversion),
}

/// Complete scoring/comparison policy for one alignment call.
///
/// Base emissions use the versioned Q0..Q93 physical-nucleotide likelihood table.
/// A gap of length `L >= 1` costs `gap_open_cost + (L - 1) * gap_extend_cost`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AlignmentPolicy {
    pub substitution_cost: u64,
    pub comparison: ComparisonPolicy,
    pub gap_open_cost: u64,
    pub gap_extend_cost: u64,
}
