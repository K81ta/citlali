use std::collections::BTreeMap;

use crate::fragment_record::{ObservationAnnotation, RawObservationKey};
use crate::input::ReadRole;
use crate::methylation::{context::Conversion, CytosineContext};
use crate::runtime::memory::{MemoryAccount, MemoryBudget};

use super::molecule::{EvidenceDirection, RawCycleEvidence};

/// Optional, observation-level cycle summaries for the selected sample.
#[derive(Debug, Clone, Default, serde::Serialize)]
pub struct MbiasData {
    pub pre_exclusion: BTreeMap<u64, RawCycleEvidence>,
    pub final_support: BTreeMap<u64, RawCycleEvidence>,
    /// Counts keyed by (mate, zero-based raw start, exclusive raw end).
    pub primer_intervals: Vec<MbiasPrimerInterval>,
}

#[derive(Debug, Clone, Copy, serde::Serialize)]
pub struct MbiasPrimerInterval {
    pub mate: ReadRole,
    pub start: u64,
    pub end: u64,
    pub annotations: u64,
}

pub(super) struct MbiasAccumulator {
    pub(super) data: MbiasData,
    memory: MemoryAccount,
    primer_intervals: BTreeMap<(ReadRole, u64, u64), u64>,
}

impl MbiasAccumulator {
    pub(super) fn new(memory: &MemoryBudget) -> Self {
        Self {
            data: MbiasData::default(),
            memory: MemoryAccount::new(memory, 0),
            primer_intervals: BTreeMap::new(),
        }
    }

    pub(super) fn primer(&mut self, annotation: &ObservationAnnotation) -> Result<(), String> {
        let key = (annotation.role, annotation.raw_start, annotation.raw_end);
        if !self.primer_intervals.contains_key(&key) {
            self.reserve(256)?;
        }
        *self.primer_intervals.entry(key).or_default() += 1;
        Ok(())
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

    pub(super) fn into_data(mut self) -> MbiasData {
        // Each interval charged 256 bytes; its eventual vector entry fits
        // inside that charge, including while the tree is being consumed.
        self.data.primer_intervals = std::mem::take(&mut self.primer_intervals)
            .into_iter()
            .map(|((mate, start, end), annotations)| MbiasPrimerInterval {
                mate,
                start,
                end,
                annotations,
            })
            .collect();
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
