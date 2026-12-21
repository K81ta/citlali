//! Standard-format output for owned FragmentRecord streams.

pub mod bam;
pub(crate) use bam::{BamConsumer, BamOutputConfig};
pub(crate) use bam::{BamDuplicateState, BamProjectedRecord};
