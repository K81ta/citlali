use std::collections::BTreeMap;

use crate::fragment_record::RawObservationKey;
use crate::methylation::{context::Conversion, CytosineContext};
use crate::runtime::memory::{btree_bytes, MemoryAccount, MemoryBudget};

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
    /// Only the ordered consumer will need a second bin for final support.
    reserve_final_support: bool,
}

impl MbiasAccumulator {
    pub(super) fn new(memory: &MemoryBudget) -> Self {
        Self {
            reserve_final_support: true,
            ..Self::for_preparation(memory, 0)
        }
    }

    pub(super) fn for_preparation(memory: &MemoryBudget, reserve: usize) -> Self {
        Self {
            data: MbiasData::default(),
            memory: MemoryAccount::new(memory, reserve),
            reserve_final_support: false,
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
        if !final_support && !self.data.pre_exclusion.contains_key(&cycle) {
            self.reserve_bin(self.data.pre_exclusion.len(), 2 * 1024)?;
        }
        debug_assert!(
            !final_support
                || (self.reserve_final_support && self.data.pre_exclusion.contains_key(&cycle))
        );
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
            self.reserve_bin(self.data.far_end.len(), 1024)?;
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
                self.reserve_bin(self.data.pre_exclusion.len(), 2 * 1024)?;
            }
            self.data
                .pre_exclusion
                .entry(cycle)
                .or_default()
                .add(counts);
        }
        for (cycle, counts) in block.data.far_end {
            if !self.data.far_end.contains_key(&cycle) {
                self.reserve_bin(self.data.far_end.len(), 1024)?;
            }
            self.data.far_end.entry(cycle).or_default().add(counts);
        }
        Ok(())
    }

    pub(super) fn into_data(self) -> MbiasData {
        self.data
    }

    fn reserve_bin(&mut self, entries: usize, consumer_bytes: usize) -> Result<(), String> {
        // The consumer reserves its possible final-support bin before sorting.
        // Forks only have the pre-exclusion and far-end trees: charge each one's
        // growth, including its first, mostly empty B-tree node.
        let bytes = if self.reserve_final_support {
            consumer_bytes
        } else {
            let tree = btree_bytes::<u64, RawCycleEvidence>;
            tree(entries.saturating_add(1)).saturating_sub(tree(entries))
        };
        self.memory
            .ensure(self.memory.accounted_bytes.saturating_add(bytes))
            .map_err(|error| error.to_string())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::input::ReadRole;

    #[test]
    fn preparation_only_accounts_for_bins_it_fills() {
        let memory = MemoryBudget::new(16 * 1024).unwrap();
        let raw = RawObservationKey {
            role: ReadRole::R1,
            raw_offset: 0,
        };
        let observe = |counts: &mut MbiasAccumulator, final_support| {
            counts
                .observe(
                    final_support,
                    raw,
                    CytosineContext::Cg,
                    Conversion::C2T,
                    EvidenceDirection::Methylated,
                )
                .unwrap()
        };
        let mut chunk = MbiasAccumulator::for_preparation(&memory, 1024);
        observe(&mut chunk, false);
        observe(&mut chunk, false);
        let node = btree_bytes::<u64, RawCycleEvidence>(1);
        assert_eq!(memory.snapshot().current_bytes, node);
        chunk
            .observe_far_end(
                raw,
                CytosineContext::Cg,
                Conversion::C2T,
                EvidenceDirection::Methylated,
            )
            .unwrap();
        assert_eq!(memory.snapshot().current_bytes, 2 * node);
        let mut total = MbiasAccumulator::new(&memory);
        total.append(chunk).unwrap();
        // The consumer keeps credit for the two observed bins and their
        // possible final support even after the fork has been dropped.
        assert_eq!(memory.snapshot().current_bytes, 3 * 1024);
        observe(&mut total, true);
        assert_eq!(memory.snapshot().current_bytes, 3 * 1024);
        assert_eq!(total.data.pre_exclusion[&1].r1[0].c2t_m, 2);
        assert_eq!(total.data.final_support[&1].r1[0].c2t_m, 1);
        assert_eq!(total.data.far_end[&1].r1[0].c2t_m, 1);
        drop(total);
        assert_eq!(memory.snapshot().current_bytes, 0);
    }
}
