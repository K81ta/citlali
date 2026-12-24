mod build;
mod contigs;
mod contract;
mod cpg_rank;
mod error;
mod packing;
mod prepare;
mod resource;
mod runtime;

pub(crate) use contract::{component_id, ComponentRole};
pub(crate) use cpg_rank::{CpgScan, RANK_BLOCK};
pub(crate) use packing::{
    base_code, decode_base, occupied, packed_base_at, packed_word, BASE_CODE_T,
};

pub use crate::runtime::budget::MemoryBudgetSource;
pub use contigs::ContigRecord;
pub use contract::{load_manifest, Manifest, ARTIFACT_FORMAT_VERSION};
pub use error::{ReferenceError, Result};
pub use prepare::{
    prepare_reference, prepare_reference_with_components, prepare_reference_with_resources,
    PrepareComponents, PrepareOutcome,
};
pub use resource::{PrepareResourceRequest, ResourcePlanSummary};
pub use runtime::CanonicalReference;

#[cfg(test)]
pub(crate) mod test_support {
    pub(crate) use super::prepare::test_support::prepare_reference_base;
}
