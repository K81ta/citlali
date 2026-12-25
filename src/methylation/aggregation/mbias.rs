use std::collections::BTreeMap;

use crate::fragment_record::RawObservationKey;
use crate::methylation::{context::Conversion, CytosineContext};
use crate::runtime::memory::{btree_bytes, MemoryAccount, MemoryBudget};

use super::molecule::{EvidenceDirection, RawCycleEvidence};

/// Optional, observation-level cycle summaries for the selected sample.
#[derive(Debug, Clone, Default, serde::Serialize)]
pub struct MbiasData {
    pub pre_exclusion: BTreeMap<u64, RawCycleEvidence>,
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
        raw: RawObservationKey,
        context: CytosineContext,
        chemistry: Conversion,
        direction: EvidenceDirection,
    ) -> Result<(), String> {
        if context == CytosineContext::Unresolved {
            return Ok(());
        }
        let cycle = raw.raw_offset + 1;
        if !self.data.pre_exclusion.contains_key(&cycle) {
            self.reserve_bin(self.data.pre_exclusion.len())?;
        }
        super::molecule::add_cycle_evidence(
            &mut self.data.pre_exclusion,
            raw,
            context,
            chemistry,
            direction,
        );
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
            self.reserve_bin(self.data.far_end.len())?;
        }
        let table = &mut self.data.far_end;
        super::molecule::add_cycle_evidence(table, position, context, chemistry, direction);
        Ok(())
    }

    /// Adds another accumulator’s observations.
    pub(super) fn append(&mut self, block: Self) -> Result<(), String> {
        for (cycle, counts) in block.data.pre_exclusion {
            if !self.data.pre_exclusion.contains_key(&cycle) {
                self.reserve_bin(self.data.pre_exclusion.len())?;
            }
            self.data
                .pre_exclusion
                .entry(cycle)
                .or_default()
                .add(counts);
        }
        for (cycle, counts) in block.data.far_end {
            if !self.data.far_end.contains_key(&cycle) {
                self.reserve_bin(self.data.far_end.len())?;
            }
            self.data.far_end.entry(cycle).or_default().add(counts);
        }
        Ok(())
    }

    pub(super) fn into_data(self) -> MbiasData {
        self.data
    }

    fn reserve_bin(&mut self, entries: usize) -> Result<(), String> {
        // Charge B-tree growth, including its first, partly empty node.
        let tree = btree_bytes::<u64, RawCycleEvidence>;
        let bytes = tree(entries.saturating_add(1)).saturating_sub(tree(entries));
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
    fn accounts_only_for_the_two_observed_trees() {
        let memory = MemoryBudget::new(16 * 1024).unwrap();
        let raw = RawObservationKey {
            role: ReadRole::R1,
            raw_offset: 0,
        };
        let observe = |counts: &mut MbiasAccumulator| {
            counts
                .observe(
                    raw,
                    CytosineContext::Cg,
                    Conversion::C2T,
                    EvidenceDirection::Methylated,
                )
                .unwrap()
        };
        let mut chunk = MbiasAccumulator::new(&memory, 1024);
        observe(&mut chunk);
        observe(&mut chunk);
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
        let mut total = MbiasAccumulator::new(&memory, 0);
        total.append(chunk).unwrap();
        assert_eq!(memory.snapshot().current_bytes, 2 * node);
        assert_eq!(total.data.pre_exclusion[&1].r1[0].c2t_m, 2);
        assert_eq!(total.data.far_end[&1].r1[0].c2t_m, 1);
        drop(total);
        assert_eq!(memory.snapshot().current_bytes, 0);
    }
}
