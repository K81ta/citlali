//! Canonical cytosine context used by FragmentRecord methylation evidence.

pub(crate) mod context;
pub mod non_conversion;

#[derive(
    Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, serde::Serialize, serde::Deserialize,
)]
pub enum CytosineContext {
    Cg,
    Chg,
    Chh,
    Unresolved,
}

pub mod aggregation;
