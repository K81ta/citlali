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
    resident: usize,
    memory: Option<MemoryAccount>,
}

#[derive(Default)]
pub(crate) struct ProjectionScratch {
    bam: Option<crate::output::bam::BamProjectionScratch>,
}

impl ProjectionScratch {
    pub(crate) fn bam(&mut self) -> &mut crate::output::bam::BamProjectionScratch {
        self.bam.get_or_insert_default()
    }

    pub(crate) fn capacity(&self) -> usize {
        self.bam.as_ref().map_or(0, |bam| bam.heap_bytes())
    }
}

const ORDINARY_SCRATCH: usize = 32 * 1024;

pub(super) struct MappingWorkers<'a> {
    pub(super) bam_enabled: bool,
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
        let mut resident = scratch.resident;
        let mut overlap = scratch.overlap.capacity_bytes();
        let mut projection = if self.bam_enabled {
            ORDINARY_SCRATCH
        } else {
            0
        };
        for raw in batch.fragments() {
            let bases = raw.reads().map(|r| r.sequence().len()).sum::<usize>();
            let (live, retained, work) = Pipeline::workspace_bytes(
                self.context.mode,
                bases,
                raw.reads().len(),
                self.config.max_mate_gap,
                self.context.reference.base_count(),
            );
            resident = resident.max(retained);
            slot = slot.max(live);
            finish = finish.max(work);
            overlap = overlap.max(FragmentInterpreter::workspace_bytes(raw));
            if self.bam_enabled {
                // Sequence/quality in both orientations, reference, MD and
                // CIGAR buffers.
                projection = projection.max(
                    bases
                        .saturating_mul(16)
                        .saturating_add(raw.r1().identity().len().saturating_mul(2)),
                );
            }
        }
        // Retained capacities survive a switch from paired to single
        // reads. Charge them alongside the new batch's transient work.
        projection = projection.max(scratch.projection.capacity());
        let fixed = resident.saturating_add(overlap).saturating_add(projection);
        let fitting =
            share.saturating_sub(fixed.saturating_add(finish).saturating_add(512 * 1024)) / slot;
        let slots = batch.len().min(RING_SLOTS).min(fitting.max(1));
        let live = slots.saturating_mul(slot);
        let credit = scratch
            .memory
            .get_or_insert_with(|| MemoryAccount::new(self.memory, self.progress_reserve_bytes));
        let mut reserved = fixed.saturating_add(live).saturating_add(finish);
        credit.ensure_at_least(reserved)?;
        #[cfg(test)]
        super::tests::admission::credit(credit.accounted_bytes);
        scratch.resident = resident;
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
            mapper
                .search(&mut jobs, self.context)
                .map_err(|e| RuntimeError::Mapper(e.to_string()))?;
            for job in jobs {
                if self.cancelled.load(Ordering::Acquire) {
                    return Err(RuntimeError::Cancelled);
                }
                let mut flags = Events::default();
                let record = {
                    #[cfg(feature = "diagnostics")]
                    let _trace = crate::diagnostics::begin_mapping(job.ordinal());
                    mapper
                        .finish(job, self.context, self.config.max_mate_gap, &mut flags)
                        .map_err(|e| RuntimeError::Mapper(e.to_string()))?
                };
                if self.mapper_stats.is_some() {
                    counts.add(flags);
                }
                if !self.bam_enabled {
                    emit(record, &mut scratch.projection)?;
                    debug_assert_eq!(scratch.projection.capacity(), 0);
                    continue;
                }
                // Pre-admit exceptional SA tag growth on split records with
                // unusually long contig names before emission allocates them.
                let sources = &record.as_record().sources;
                let prior = credit.accounted_bytes;
                if sources.len() > 1 {
                    let per_sa: usize = sources
                        .iter()
                        .map(|s| {
                            self.context
                                .reference
                                .contig_by_internal_id(s.contig_id)
                                .map_or(0, |c| c.name.len())
                                .saturating_add(32)
                        })
                        .fold(0usize, usize::saturating_add);
                    let sa_est = per_sa.saturating_mul(sources.len().saturating_mul(2));
                    credit.ensure_at_least(
                        reserved.saturating_add(sa_est.saturating_sub(projection)),
                    )?;
                    #[cfg(test)]
                    super::tests::admission::credit(credit.accounted_bytes);
                }
                // Settle the same account before propagating an emission
                // error. Retained buffers stay charged throughout.
                let emitted = emit(record, &mut scratch.projection);
                let capacity = scratch.projection.capacity();
                if capacity > projection || credit.accounted_bytes > prior {
                    reserved = reserved.saturating_add(capacity.saturating_sub(projection));
                    projection = projection.max(capacity);
                    credit.ensure(reserved.max(prior))?;
                    #[cfg(test)]
                    super::tests::admission::credit(credit.accounted_bytes);
                }
                emitted?;
            }
        }
        debug_assert!(mapper.retained_bytes() <= resident);
        if let Some(stats) = &self.mapper_stats {
            stats.record(counts);
        }
        Ok(())
    }
}
