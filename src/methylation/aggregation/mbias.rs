use std::collections::BTreeMap;

use crate::fragment_record::RawObservationKey;
use crate::input::ReadRole;
use crate::methylation::{context::Conversion, CytosineContext};
use crate::runtime::memory::{btree_bytes, MemoryAccount, MemoryBudget, MemoryError};

use super::molecule::{EvidenceDirection, RawCycleEvidence};

/// Optional, observation-level cycle summaries for the selected sample.
#[derive(Debug, Clone, Default, serde::Serialize)]
pub struct MbiasData {
    pub pre_exclusion: BTreeMap<u64, RawCycleEvidence>,
    /// The reads of `pre_exclusion` that reach the far end of their fragment,
    /// where the other mate starts, by distance from it. Key 1 is the last base.
    pub far_end: BTreeMap<u64, RawCycleEvidence>,
}

const DENSE: usize = 512;

struct Cycles {
    // One-based indices keep holes cheap even for a long first observation.
    slots: [u16; DENSE],
    bins: Vec<RawCycleEvidence>,
    overflow: BTreeMap<u64, RawCycleEvidence>,
}

impl Cycles {
    fn new() -> Self {
        Self {
            slots: [0; DENSE],
            bins: Vec::new(),
            overflow: BTreeMap::new(),
        }
    }

    fn reserve(memory: &mut MemoryAccount, entries: usize) -> Result<(), MemoryError> {
        // Reserve the eventual report tree. Its node allowance also covers
        // the growing vector (at most twice the number of occupied slots).
        let tree = btree_bytes::<u64, RawCycleEvidence>;
        let extra = tree(entries + 1) - tree(entries);
        memory.ensure(memory.accounted_bytes.saturating_add(extra))
    }

    fn bin(
        &mut self,
        offset: usize,
        memory: &mut MemoryAccount,
    ) -> Result<&mut RawCycleEvidence, MemoryError> {
        let slot = &mut self.slots[offset];
        if *slot == 0 {
            Self::reserve(memory, self.bins.len())?;
            self.bins.push(RawCycleEvidence::default());
            *slot = self.bins.len() as u16;
        }
        Ok(&mut self.bins[usize::from(*slot) - 1])
    }

    fn observe(
        &mut self,
        raw: RawObservationKey,
        context: CytosineContext,
        chemistry: Conversion,
        direction: EvidenceDirection,
        memory: &mut MemoryAccount,
    ) -> Result<(), MemoryError> {
        let index = match context {
            CytosineContext::Cg => 0,
            CytosineContext::Chg => 1,
            CytosineContext::Chh => 2,
            CytosineContext::Unresolved => return Ok(()),
        };
        if raw.raw_offset >= DENSE as u64 {
            if !self.overflow.contains_key(&(raw.raw_offset + 1)) {
                Self::reserve(memory, self.overflow.len())?;
            }
            super::molecule::add_cycle_evidence(
                &mut self.overflow,
                raw,
                context,
                chemistry,
                direction,
            );
            return Ok(());
        }
        let bin = self.bin(raw.raw_offset as usize, memory)?;
        let counts = match raw.role {
            ReadRole::R1 => &mut bin.r1[index],
            ReadRole::R2 => &mut bin.r2[index],
        };
        match (chemistry, direction) {
            (Conversion::C2T, EvidenceDirection::Methylated) => counts.c2t_m += 1,
            (Conversion::C2T, EvidenceDirection::Unmethylated) => counts.c2t_u += 1,
            (Conversion::G2A, EvidenceDirection::Methylated) => counts.g2a_m += 1,
            (Conversion::G2A, EvidenceDirection::Unmethylated) => counts.g2a_u += 1,
        }
        Ok(())
    }

    fn dense(&self) -> impl Iterator<Item = (usize, RawCycleEvidence)> + '_ {
        self.slots
            .iter()
            .enumerate()
            .filter(|(_, slot)| **slot != 0)
            .map(|(offset, &slot)| (offset, self.bins[usize::from(slot) - 1]))
    }

    fn append(&mut self, other: Self, memory: &mut MemoryAccount) -> Result<(), MemoryError> {
        for (offset, counts) in other.dense() {
            self.bin(offset, memory)?.add(counts);
        }
        for (cycle, counts) in other.overflow {
            let entries = self.overflow.len();
            let entry = self.overflow.entry(cycle);
            if matches!(entry, std::collections::btree_map::Entry::Vacant(_)) {
                Self::reserve(memory, entries)?;
            }
            entry.or_default().add(counts);
        }
        Ok(())
    }

    fn into_map(mut self) -> BTreeMap<u64, RawCycleEvidence> {
        let mut table = std::mem::take(&mut self.overflow);
        table.extend(
            self.dense()
                .map(|(offset, counts)| (offset as u64 + 1, counts)),
        );
        table
    }
}

pub(super) struct MbiasAccumulator {
    pre_exclusion: Cycles,
    far_end: Cycles,
    memory: MemoryAccount,
}

impl MbiasAccumulator {
    pub(super) fn new(memory: &MemoryBudget, reserve: usize) -> Self {
        Self {
            pre_exclusion: Cycles::new(),
            far_end: Cycles::new(),
            memory: MemoryAccount::new(memory, reserve),
        }
    }

    pub(super) fn observe(
        &mut self,
        raw: RawObservationKey,
        context: CytosineContext,
        chemistry: Conversion,
        direction: EvidenceDirection,
    ) -> Result<(), MemoryError> {
        self.pre_exclusion
            .observe(raw, context, chemistry, direction, &mut self.memory)
    }

    /// `position` has the distance from the far end of the fragment as its offset.
    pub(super) fn observe_far_end(
        &mut self,
        position: RawObservationKey,
        context: CytosineContext,
        chemistry: Conversion,
        direction: EvidenceDirection,
    ) -> Result<(), MemoryError> {
        self.far_end
            .observe(position, context, chemistry, direction, &mut self.memory)
    }

    pub(super) fn append(&mut self, block: Self) -> Result<(), MemoryError> {
        self.pre_exclusion
            .append(block.pre_exclusion, &mut self.memory)?;
        self.far_end.append(block.far_end, &mut self.memory)
    }

    pub(super) fn into_data(self) -> MbiasData {
        MbiasData {
            pre_exclusion: self.pre_exclusion.into_map(),
            far_end: self.far_end.into_map(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cycle_admission_preserves_the_resource_error() {
        let memory = MemoryBudget::new(4096).unwrap();
        let occupied = memory.reserve_now(memory.limit_bytes()).unwrap();
        let mut counts = MbiasAccumulator::new(&memory, 0);
        let key = RawObservationKey {
            role: ReadRole::R1,
            raw_offset: 0,
        };
        let observe = |counts: &mut MbiasAccumulator| {
            counts.observe(
                key,
                CytosineContext::Cg,
                Conversion::C2T,
                EvidenceDirection::Methylated,
            )
        };
        assert!(matches!(
            observe(&mut counts),
            Err(MemoryError::MemoryUnavailable { .. })
        ));
        assert!(matches!(
            counts.observe_far_end(
                key,
                CytosineContext::Cg,
                Conversion::C2T,
                EvidenceDirection::Methylated
            ),
            Err(MemoryError::MemoryUnavailable { .. })
        ));
        drop(occupied);
        observe(&mut counts).unwrap();
        assert_eq!(counts.into_data().pre_exclusion[&1].r1[0].c2t_m, 1);
    }

    #[test]
    fn failed_chunk_admission_does_not_count_either_end_twice() {
        let node = btree_bytes::<u64, RawCycleEvidence>(1);
        let memory = MemoryBudget::new(4 * node).unwrap();
        let mut total = MbiasAccumulator::new(&memory, 0);
        let prepare = || {
            let mut chunk = MbiasAccumulator::new(&memory, 0);
            let key = RawObservationKey {
                role: ReadRole::R1,
                raw_offset: 0,
            };
            chunk.observe(
                key,
                CytosineContext::Cg,
                Conversion::C2T,
                EvidenceDirection::Methylated,
            )?;
            chunk.observe_far_end(
                key,
                CytosineContext::Cg,
                Conversion::C2T,
                EvidenceDirection::Methylated,
            )?;
            Ok::<_, MemoryError>(chunk)
        };
        // A worker can count one end before running out of memory. Only
        // the complete retry is joined to the live accumulator.
        let held = memory.reserve_now(3 * node).unwrap();
        assert!(matches!(
            prepare(),
            Err(MemoryError::MemoryUnavailable { .. })
        ));
        assert_eq!(memory.snapshot().current_bytes, held.bytes());
        drop(held);
        total.append(prepare().unwrap()).unwrap();
        let data = total.into_data();
        assert_eq!(data.pre_exclusion[&1].r1[0].c2t_m, 1);
        assert_eq!(data.far_end[&1].r1[0].c2t_m, 1);
    }

    #[test]
    fn sparse_cycles_and_overflow_serialize_like_ordered_maps() {
        let memory = MemoryBudget::new(1024 * 1024).unwrap();
        let mut total = MbiasAccumulator::new(&memory, 0);
        let mut expected = MbiasData::default();
        for role in ReadRole::ALL {
            let mut chunk = MbiasAccumulator::new(&memory, 0);
            for raw_offset in [511, 1, 512, 4095, 2, 0, 511, 1, 512] {
                let raw = RawObservationKey { role, raw_offset };
                for context in [
                    CytosineContext::Cg,
                    CytosineContext::Chg,
                    CytosineContext::Chh,
                    CytosineContext::Unresolved,
                ] {
                    for chem in [Conversion::C2T, Conversion::G2A] {
                        for direction in [
                            EvidenceDirection::Methylated,
                            EvidenceDirection::Unmethylated,
                        ] {
                            chunk.observe(raw, context, chem, direction).unwrap();
                            super::super::molecule::add_cycle_evidence(
                                &mut expected.pre_exclusion,
                                raw,
                                context,
                                chem,
                                direction,
                            );
                        }
                    }
                }
            }
            total.append(chunk).unwrap();
        }
        assert_eq!(
            serde_json::to_vec(&total.into_data()).unwrap(),
            serde_json::to_vec(&expected).unwrap()
        );
    }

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
        let data = total.into_data();
        assert_eq!(data.pre_exclusion[&1].r1[0].c2t_m, 2);
        assert_eq!(data.far_end[&1].r1[0].c2t_m, 1);
        assert_eq!(memory.snapshot().current_bytes, 0);
    }
}
