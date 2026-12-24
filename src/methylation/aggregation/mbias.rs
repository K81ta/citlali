use std::collections::BTreeMap;

use crate::fragment_record::RawObservationKey;
use crate::methylation::{context::Conversion, CytosineContext};
use crate::runtime::memory::{MemoryAccount, MemoryBudget};

use super::molecule::{EvidenceDirection, RawCycleEvidence};

/// Optional, observation-level cycle summaries for the selected sample.
#[derive(Debug, Clone, Default, serde::Serialize)]
pub struct MbiasData {
    pub pre_exclusion: BTreeMap<u64, RawCycleEvidence>,
    pub final_support: BTreeMap<u64, RawCycleEvidence>,
    /// The reads of `pre_exclusion` that reach the far end of their fragment,
    /// where the other mate starts, by distance from it. Key 1 is the last base.
    pub far_end: BTreeMap<u64, RawCycleEvidence>,
}

pub(super) struct MbiasAccumulator {
    pub(super) data: MbiasData,
    memory: MemoryAccount,
}

impl MbiasAccumulator {
    pub(super) fn new(memory: &MemoryBudget, reserve: usize) -> Self {
        Self {
            data: MbiasData::default(),
            memory: MemoryAccount::new(memory, reserve),
        }
    }

    pub(super) fn observe(
        &mut self,
        final_support: bool,
        raw: RawObservationKey,
        context: CytosineContext,
        chemistry: Conversion,
        direction: EvidenceDirection,
    ) -> Result<(), String> {
        if context == CytosineContext::Unresolved {
            return Ok(());
        }
        let cycle = raw.raw_offset + 1;
        // Every chosen final support was also seen before exclusion.
        // Reserve its possible second bin now, ahead of the sort/finish phase.
        if !final_support && !self.data.pre_exclusion.contains_key(&cycle) {
            self.reserve(2 * 1024)?;
        }
        debug_assert!(!final_support || self.data.pre_exclusion.contains_key(&cycle));
        let table = if final_support {
            &mut self.data.final_support
        } else {
            &mut self.data.pre_exclusion
        };
        super::molecule::add_cycle_evidence(table, raw, context, chemistry, direction);
        Ok(())
    }

    /// `position` has the distance from the far end of the fragment as its offset.
    pub(super) fn observe_far_end(
        &mut self,
        position: RawObservationKey,
        context: CytosineContext,
        chemistry: Conversion,
        direction: EvidenceDirection,
    ) -> Result<(), String> {
        if context == CytosineContext::Unresolved {
            return Ok(());
        }
        if !self.data.far_end.contains_key(&(position.raw_offset + 1)) {
            self.reserve(1024)?;
        }
        let table = &mut self.data.far_end;
        super::molecule::add_cycle_evidence(table, position, context, chemistry, direction);
        Ok(())
    }

    /// Adds what another accumulator observed. It has no final support yet.
    pub(super) fn append(&mut self, block: Self) -> Result<(), String> {
        debug_assert!(block.data.final_support.is_empty());
        for (cycle, counts) in block.data.pre_exclusion {
            if !self.data.pre_exclusion.contains_key(&cycle) {
                self.reserve(2 * 1024)?;
            }
            self.data
                .pre_exclusion
                .entry(cycle)
                .or_default()
                .add(counts);
        }
        for (cycle, counts) in block.data.far_end {
            if !self.data.far_end.contains_key(&cycle) {
                self.reserve(1024)?;
            }
            self.data.far_end.entry(cycle).or_default().add(counts);
        }
        Ok(())
    }

    pub(super) fn into_data(self) -> MbiasData {
        self.data
    }

    fn reserve(&mut self, bytes: usize) -> Result<(), String> {
        // Charge insertions conservatively, including spare slots of B-tree
        // nodes. Repeated observations in the same bin allocate nothing.
        self.memory
            .ensure(self.memory.accounted_bytes.saturating_add(bytes))
            .map_err(|error| error.to_string())
    }
}
