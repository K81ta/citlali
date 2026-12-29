//! Worker-side discovery and mapping with memory admission.

use super::*;
use crate::fragment::OverlapScratch;
use crate::mapper::engine::{
    pipeline::{Job, Pipeline},
    ring::RING_SLOTS,
    stats::{Counts, Events, Stats},
};

#[derive(Default)]
pub(super) struct WorkerScratch {
    overlap: OverlapScratch,
    projection: ProjectionScratch,
    pipeline: Option<Box<Pipeline>>,
    memory: Option<MemoryAccount>,
}

/// The methylation evidence API takes an owned record. Keep its five byte
/// buffers here, independently of the BAM encoder's orientation buffers.
#[derive(Default)]
pub(crate) struct ProjectionScratch {
    pub(crate) bam: crate::output::bam::BamProjectionScratch,
    pub(crate) bytes: [Vec<u8>; 5],
}

impl ProjectionScratch {
    fn capacity(&self) -> usize {
        self.bam.heap_bytes() + self.bytes.iter().map(Vec::capacity).sum::<usize>()
    }
}

const FIXED: usize = 768 * 1024;
const PER_SLOT: usize = 40 * 1024;
const ORDINARY_SCRATCH: usize = 32 * 1024;

impl WorkerScratch {
    fn admit(&mut self, workers: &MappingWorkers<'_>, slots: usize) -> Result<(), RuntimeError> {
        let credit = self.memory.get_or_insert_with(|| {
            MemoryAccount::new(workers.memory, workers.progress_reserve_bytes)
        });
        credit.ensure_at_least(FIXED + slots * PER_SLOT + ORDINARY_SCRATCH)?;
        self.pipeline.get_or_insert_with(Box::default);
        Ok(())
    }
}

pub(super) struct MappingWorkers<'a> {
    pub(super) context: MapperRunContext<'a>,
    pub(super) config: RuntimeConfig,
    pub(super) progress_reserve_bytes: usize,
    pub(super) memory: &'a MemoryBudget,
    pub(super) mapper_stats: Option<Stats>,
    pub(super) cancelled: &'a AtomicBool,
}

impl MappingWorkers<'_> {
    pub(super) fn map_batch(
        &self,
        batch: &InputBatch,
        scratch: &mut WorkerScratch,
        mut emit: impl FnMut(
            CapturedFragmentRecord<&[u8]>,
            &mut ProjectionScratch,
        ) -> Result<(), RuntimeError>,
    ) -> Result<(), RuntimeError> {
        if batch.is_empty() {
            return Ok(());
        }
        let share = self
            .config
            .memory_budget_bytes
            .saturating_sub(self.progress_reserve_bytes)
            / self.config.worker_count;
        let fitting = share.saturating_sub(FIXED + 512 * 1024) / PER_SLOT;
        let slots = batch.len().min(RING_SLOTS).min(fitting.max(1));
        scratch.admit(self, slots)?;
        let fixed = FIXED + slots * PER_SLOT;
        let credit = scratch
            .memory
            .get_or_insert_with(|| MemoryAccount::new(self.memory, self.progress_reserve_bytes));
        let workspace = batch
            .fragments()
            .map(FragmentInterpreter::workspace_bytes)
            .max()
            .unwrap_or(0);
        credit.ensure_at_least(
            fixed + workspace.max(scratch.overlap.capacity_bytes()) + scratch.projection.capacity(),
        )?;
        let mut counts = Counts::default();
        for begin in (0..batch.len()).step_by(slots) {
            let range = begin..batch.len().min(begin + slots);
            crate::runtime::cancel::check().map_err(|_| RuntimeError::Cancelled)?;
            let mut jobs = Vec::with_capacity(range.len());
            {
                let mapper = scratch.pipeline.as_mut().unwrap();
                for i in range {
                    let raw = batch.fragment(i).unwrap();
                    let interpretation = if self.context.mode == AnalysisMode::Dna {
                        self.context
                            .interpreter
                            .interpret_with_scratch(raw, &mut scratch.overlap)
                    } else {
                        self.context
                            .interpreter
                            .interpret_meth_with_scratch(raw, &mut scratch.overlap)
                    };
                    jobs.push(Job::new(raw, interpretation));
                }
                mapper.search(&mut jobs, self.context);
            }
            for job in jobs {
                if self.cancelled.load(Ordering::Acquire) {
                    return Err(RuntimeError::Cancelled);
                }
                let mut flags = Events::default();
                #[cfg(feature = "diagnostics")]
                let ordinal = job.ordinal();
                #[cfg(feature = "diagnostics")]
                crate::diagnostics::begin_mapping();
                let record = scratch.pipeline.as_mut().unwrap().finish(
                    job,
                    self.context,
                    self.config.search_policy.max_mate_gap,
                    &mut flags,
                );
                #[cfg(feature = "diagnostics")]
                crate::diagnostics::finish_mapping(ordinal);
                if self.mapper_stats.is_some() {
                    counts.add(flags);
                }
                let transient = fixed
                    + scratch.overlap.capacity_bytes()
                    + record.as_record().alignment_bytes()
                    + record.as_record().read_storage_bytes();
                let credit = scratch.memory.as_mut().unwrap();
                credit.ensure_at_least(transient + scratch.projection.capacity())?;
                emit(record, &mut scratch.projection)?;
                credit.ensure_at_least(
                    fixed + scratch.overlap.capacity_bytes() + scratch.projection.capacity(),
                )?;
            }
        }
        if let Some(stats) = &self.mapper_stats {
            stats.record(counts);
        }
        Ok(())
    }
}

pub(super) struct MappedFragmentWork {
    pub(super) record: CapturedFragmentRecord,
    pub(super) _record_memory: MemoryAccount,
}
