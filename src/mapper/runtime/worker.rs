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
const ORDINARY_SCRATCH: usize = 32 * 1024;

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
        let mut slot = 0;
        let mut finish = 0;
        let mut overlap = scratch.overlap.capacity_bytes();
        let mut projection = ORDINARY_SCRATCH;
        for raw in batch.fragments() {
            let bases = raw.reads().map(|r| r.sequence().len()).sum::<usize>();
            let (live, work) = Pipeline::workspace_bytes(
                self.context.mode,
                bases,
                raw.reads().len(),
                self.config.max_mate_gap,
            );
            slot = slot.max(live);
            finish = finish.max(work);
            overlap = overlap.max(FragmentInterpreter::workspace_bytes(raw));
            // Sequence/quality in both orientations, reference, MD and
            // CIGAR buffers, plus the owned methylation evidence copy.
            projection = projection.max(
                bases
                    .saturating_mul(16)
                    .saturating_add(raw.r1().identity().len().saturating_mul(2)),
            );
        }
        // The ring and corridor keep their allocations across batches.
        let retained = scratch.pipeline.as_ref().map_or(0, |p| p.retained_bytes());
        let fixed = FIXED
            .max(retained)
            .saturating_add(overlap)
            .saturating_add(scratch.projection.capacity().max(projection));
        let fitting =
            share.saturating_sub(fixed.saturating_add(finish).saturating_add(512 * 1024)) / slot;
        let slots = batch.len().min(RING_SLOTS).min(fitting.max(1));
        let live = slots.saturating_mul(slot);
        let credit = scratch
            .memory
            .get_or_insert_with(|| MemoryAccount::new(self.memory, self.progress_reserve_bytes));
        credit.ensure_at_least(fixed.saturating_add(live).saturating_add(finish))?;
        let mapper = scratch.pipeline.get_or_insert_with(Box::default);
        let mut counts = Counts::default();
        for begin in (0..batch.len()).step_by(slots) {
            let range = begin..batch.len().min(begin + slots);
            crate::runtime::cancel::check().map_err(|_| RuntimeError::Cancelled)?;
            let mut jobs = Vec::with_capacity(range.len());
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
            for job in jobs {
                if self.cancelled.load(Ordering::Acquire) {
                    return Err(RuntimeError::Cancelled);
                }
                let mut flags = Events::default();
                #[cfg(feature = "diagnostics")]
                let ordinal = job.ordinal();
                #[cfg(feature = "diagnostics")]
                crate::diagnostics::begin_mapping();
                let record = mapper.finish(job, self.context, self.config.max_mate_gap, &mut flags);
                #[cfg(feature = "diagnostics")]
                crate::diagnostics::finish_mapping(ordinal);
                if self.mapper_stats.is_some() {
                    counts.add(flags);
                }
                let mapped = record.as_record();
                let transient = live
                    .saturating_add(scratch.overlap.capacity_bytes())
                    .saturating_add(mapper.retained_bytes())
                    .saturating_add(mapped.alignment_bytes());
                // Admit growth before handing the record to either sink.
                // A gapped alignment can also expand MD, MC and SA tags.
                let growth = mapped
                    .read_storage_bytes()
                    .saturating_mul(8)
                    .saturating_add(mapped.alignment_bytes().saturating_mul(4));
                credit.ensure_at_least(
                    transient
                        .saturating_add(scratch.projection.capacity())
                        .saturating_add(growth),
                )?;
                emit(record, &mut scratch.projection)?;
                credit.ensure_at_least(transient.saturating_add(scratch.projection.capacity()))?;
            }
        }
        if let Some(stats) = &self.mapper_stats {
            stats.record(counts);
        }
        Ok(())
    }
}
