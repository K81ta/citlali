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

pub(super) struct MappingWorkers<'a> {
    pub(super) context: MapperRunContext<'a>,
    pub(super) config: RuntimeConfig,
    pub(super) capacity: Capacity,
    pub(super) mapper_stats: Option<&'a Stats>,
    pub(super) cancelled: &'a AtomicBool,
}

struct Workspace {
    resident: usize,
    fixed: usize,
    slot: usize,
}

impl MappingWorkers<'_> {
    fn workspace(&self, batch: &InputBatch, scratch: &WorkerScratch) -> Workspace {
        let mut slot = 0;
        let mut finish = 0;
        let mut resident = scratch.resident;
        let mut overlap = scratch.overlap.capacity_bytes();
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
        }
        Workspace {
            resident,
            fixed: resident.saturating_add(overlap).saturating_add(finish),
            slot,
        }
    }

    pub(super) fn fits(&self, batch: &InputBatch, scratch: &WorkerScratch) -> bool {
        let space = self.workspace(batch, scratch);
        space.fixed.saturating_add(space.slot) <= self.capacity.limit_bytes()
    }

    pub(super) fn map_batch(
        &self,
        batch: &InputBatch,
        scratch: &mut WorkerScratch,
        mut emit: impl FnMut(CapturedFragmentRecord<&[u8]>) -> Result<(), RuntimeError>,
    ) -> Result<(), RuntimeError> {
        if batch.is_empty() {
            return Ok(());
        }
        if self.cancelled.load(Ordering::Acquire) {
            return Err(RuntimeError::Cancelled);
        }
        let Workspace {
            resident,
            fixed,
            slot,
        } = self.workspace(batch, scratch);
        let fitting = self.capacity.limit_bytes().saturating_sub(fixed) / slot;
        if fitting == 0 {
            return Err(RuntimeError::MemoryRequestTooLarge {
                ordinal: batch.fragment(0).unwrap().ordinal(),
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
