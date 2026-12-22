//! Core crate for CITLALI — Context-Informed Template-Level Aligner.
//!
//! Modules cover FASTQ input, fragment interpretation, mapping,
//! FragmentRecord persistence, reference preparation, output generation, and runtime resources.

pub mod cli;
#[cfg(feature = "diagnostics")]
pub mod diagnostics;
mod fragment;
pub mod fragment_record;
pub mod input;
mod mapper;
mod methylation;
mod molecule;
mod output;
pub mod reference;
mod report;
pub mod runtime;
pub mod search;
pub mod workflow;

/// Returns the package version compiled into this build.
pub fn version() -> &'static str {
    env!("CARGO_PKG_VERSION")
}
