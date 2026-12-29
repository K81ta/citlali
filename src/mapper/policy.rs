//! Numerical policies used by one production mapping run.

/// The limit itself. Only the benchmark's enlarged arm ever scales it.
#[cfg(not(feature = "diagnostics"))]
pub(crate) const fn scaled(limit: usize, _factor: usize) -> usize {
    limit
}
#[cfg(feature = "diagnostics")]
pub(crate) use crate::diagnostics::scaled;

/// Search no farther than this in a local rescue beside a mapped mate.
pub(crate) const MAX_LOCAL_GAP: u64 = 4096;
/// Default reference gap between aligned inner ends of a separated pair.
pub(crate) const DEFAULT_MAX_MATE_GAP: u64 = 1000;
