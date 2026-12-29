pub mod align;
mod alignment_semantics;
mod discovery;
mod emission_table;
pub(crate) mod engine;
mod error;
pub(crate) mod evidence;
pub(crate) mod finalizer;
pub mod mapq;
pub mod model;
pub(crate) mod placement;
pub mod policy;
pub(crate) mod production;
pub mod runtime;
pub mod score;
// Keep the previous search as a differential oracle for its contract tests.
#[cfg(test)]
mod tier1;
