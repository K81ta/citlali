//! Worker-side discovery and mapping within a fixed workspace.

use super::*;
use crate::fragment::OverlapScratch;
use crate::mapper::engine::{
    pipeline::{Job, Pipeline, BATCH_SLOTS},
    stats::{Counts, Events, Stats},
};

#[derive(Default)]
pub(super) struct WorkerScratch {
    overlap: OverlapScratch,
    pipeline: Option<Box<Pipeline>>,
    resident: usize,
    pub(super) peak: usize,
}

pub(super) struct MappingWorkers<'a> {
    pub(super) context: MapperRunContext<'a>,
    pub(super) config: RuntimeConfig,
    pub(super) capacity: Capacity,
    pub(super) mapper_stats: Option<&'a Stats>,
    pub(super) cancelled: &'a AtomicBool,
}

pub(super) struct Workspace {
    resident: usize,
    fixed: usize,
    slot: usize,
}

impl MappingWorkers<'_> {
    pub(super) fn workspace(&self, batch: &InputBatch, scratch: &WorkerScratch) -> Workspace {
        let mut slot = 0;
        let mut finish = 0;
        let mut resident = scratch.resident;
        let mut overlap = scratch.overlap.capacity_bytes();
        let mut previous = None;
        for raw in batch.fragments() {
            // Overlap depends on each end's length. The pipeline bound
            // depends only on their sum and count for a fixed run context.
            overlap = overlap.max(FragmentInterpreter::workspace_bytes(raw));
            let reads = raw.reads();
            let mates = reads.len();
            let bases = reads.map(|r| r.sequence().len()).sum::<usize>();
            if previous == Some((bases, mates)) {
                continue;
            }
            previous = Some((bases, mates));
            let (live, retained, work) = Pipeline::workspace_bytes(
                self.context.mode,
                bases,
                mates,
                self.config.max_mate_gap,
                self.context.reference.base_count(),
            );
            resident = resident.max(retained);
            slot = slot.max(live);
            finish = finish.max(work);
        }
        Workspace {
            resident,
            fixed: resident.saturating_add(overlap).saturating_add(finish),
            slot,
        }
    }

    pub(super) fn fits(&self, space: &Workspace) -> bool {
        space.fixed.saturating_add(space.slot) <= self.capacity.limit_bytes()
    }

    pub(super) fn map_batch(
        &self,
        batch: &InputBatch,
        scratch: &mut WorkerScratch,
        emit: impl FnMut(CapturedFragmentRecord<&[u8]>) -> Result<(), RuntimeError>,
    ) -> Result<(), RuntimeError> {
        let mut space = self.workspace(batch, scratch);
        if !self.fits(&space) && scratch.pipeline.is_some() {
            *scratch = WorkerScratch::default();
            space = self.workspace(batch, scratch);
        }
        self.map_planned(batch, scratch, space, emit)
    }

    pub(super) fn map_planned(
        &self,
        batch: &InputBatch,
        scratch: &mut WorkerScratch,
        space: Workspace,
        mut emit: impl FnMut(CapturedFragmentRecord<&[u8]>) -> Result<(), RuntimeError>,
    ) -> Result<(), RuntimeError> {
        let Some(first) = batch.fragment(0) else {
            return Ok(());
        };
        if self.cancelled.load(Ordering::Acquire) {
            return Err(RuntimeError::Cancelled);
        }
        let Workspace {
            resident,
            fixed,
            slot,
        } = space;
        let fitting = self.capacity.limit_bytes().saturating_sub(fixed) / slot;
        if fitting == 0 {
            return Err(RuntimeError::MemoryRequestTooLarge {
                ordinal: first.ordinal(),
                requested_bytes: fixed.saturating_add(slot),
                limit_bytes: self.capacity.limit_bytes(),
            });
        }
        let slots = batch.len().min(BATCH_SLOTS).min(fitting);
        scratch.peak = scratch.peak.max(fixed + slots * slot);
        #[cfg(test)]
        super::tests::admission::workspace(scratch.peak);
        scratch.resident = resident;
        let mapper = scratch.pipeline.get_or_insert_with(Box::default);
        let mut counts = Counts::default();
        let mut jobs = Vec::new();
        jobs.try_reserve_exact(slots)
            .map_err(|e| RuntimeError::Mapper(format!("cannot allocate mapping jobs: {e}")))?;
        let mut fragments = batch.fragments();
        while fragments.len() != 0 {
            crate::runtime::cancel::check().map_err(|_| RuntimeError::Cancelled)?;
            for raw in fragments.by_ref().take(slots) {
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
            for job in jobs.drain(..) {
                if self.cancelled.load(Ordering::Acquire) {
                    return Err(RuntimeError::Cancelled);
                }
                let mut flags = Events::new(self.mapper_stats.is_some());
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
                emit(record)?;
            }
        }
        debug_assert!(mapper.retained_bytes() <= resident);
        if let Some(stats) = &self.mapper_stats {
            stats.record(counts);
        }
        Ok(())
    }
}
