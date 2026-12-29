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
