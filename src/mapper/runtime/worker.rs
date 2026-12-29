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
        projection = projection.max(scratch.projection.capacity());
        let fixed = FIXED
            .max(retained)
            .saturating_add(overlap)
            .saturating_add(projection);
        let fitting =
            share.saturating_sub(fixed.saturating_add(finish).saturating_add(512 * 1024)) / slot;
        let slots = batch.len().min(RING_SLOTS).min(fitting.max(1));
        let live = slots.saturating_mul(slot);
        let credit = scratch
            .memory
            .get_or_insert_with(|| MemoryAccount::new(self.memory, self.progress_reserve_bytes));
        let mut reserved = fixed.saturating_add(live).saturating_add(finish);
        credit.ensure_at_least(reserved)?;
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
                #[cfg(feature = "diagnostics")]
                let ordinal = job.ordinal();
                #[cfg(feature = "diagnostics")]
                crate::diagnostics::begin_mapping();
                let record = mapper
                    .finish(job, self.context, self.config.max_mate_gap, &mut flags)
                    .map_err(|e| RuntimeError::Mapper(e.to_string()))?;
                #[cfg(feature = "diagnostics")]
                crate::diagnostics::finish_mapping(ordinal);
                if self.mapper_stats.is_some() {
                    counts.add(flags);
                }
                // Pre-admit exceptional SA tag growth on split records with
                // unusually long contig names before emission allocates them.
                let sources = &record.as_record().sources;
                let sa_guard = if sources.len() > 1 {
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
                    if sa_est > projection {
                        let extra = sa_est - projection;
                        match credit
                            .budget
                            .try_acquire_now(extra, credit.progress_reserve_bytes)?
                        {
                            Some(guard) => Some(guard),
                            None => {
                                let snapshot = credit.budget.snapshot();
                                return Err(MemoryError::MemoryUnavailable {
                                    requested_bytes: extra,
                                    reserved_progress_bytes: credit.progress_reserve_bytes,
                                    current_bytes: snapshot.current_bytes,
                                    limit_bytes: snapshot.limit_bytes,
                                }
                                .into());
                            }
                        }
                    } else {
                        None
                    }
                } else {
                    None
                };
                emit(record, &mut scratch.projection)?;
                drop(sa_guard);
                let capacity = scratch.projection.capacity();
                if capacity > projection {
                    reserved = reserved.saturating_add(capacity - projection);
                    credit.ensure_at_least(reserved)?;
                    projection = capacity;
                }
            }
        }
        if let Some(stats) = &self.mapper_stats {
            stats.record(counts);
        }
        Ok(())
    }
}
