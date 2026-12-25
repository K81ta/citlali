//! Standard-format output for owned FragmentRecord streams.

pub mod bam;
pub(crate) mod bgzf;
pub(crate) use bam::{BamConsumer, BamOutputConfig};
pub(crate) use bam::{BamProjectedRecord, BamProjector, DuplicateState, DuplicateStates};
