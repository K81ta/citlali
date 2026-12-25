//! Prepare each mapped fragment on its mapping worker, but publish only in input
//! order. Serial runs bypass the chunk representation entirely.
use crate::fragment_record::artifact::{ArtifactWriter, EncodedRecords};
use crate::fragment_record::{CapturedFragmentRecord, MappingSummary, RunSemanticCatalog};
use crate::input::FastqInput;
use crate::mapper::runtime::{
    run_ordered, ChunkPreparation, MapperRunContext, OrderedSink, RuntimeConfig, RuntimeError,
    RuntimeStats,
};
use crate::methylation::aggregation::EvidenceBuilder;
use crate::runtime::memory::{vec_bytes, MemoryAccount};

use super::{DownstreamConsumers, PreparedRecord, Preparer};

pub(super) struct RunOutput<'a> {
    pub(super) downstream: DownstreamConsumers<'a>,
    pub(super) archive: Option<ArtifactWriter>,
    pub(super) tally: MappingSummary,
    pub(super) catalog: &'a RunSemanticCatalog,
}

struct RunPreparation<'a> {
    preparer: Preparer<'a>,
    meth: Option<EvidenceBuilder<'a>>,
    catalog: &'a RunSemanticCatalog,
    save: bool,
}

/// Neither the original records nor their coordinate arrays travel to the caller.
/// The credit follows all the owned rows and frame bytes through reordering.
struct PreparedChunk<'a> {
    first: u64,
    tally: MappingSummary,
    records: Vec<PreparedRecord>,
    rows_bytes: usize,
    frames: EncodedRecords,
    meth: Option<EvidenceBuilder<'a>>,
    strands: Option<crate::report::BisulfiteStrandReport>,
    credit: MemoryAccount,
}

impl<'a> ChunkPreparation for RunPreparation<'a> {
    type Chunk = Box<PreparedChunk<'a>>;

    fn start(
        &self,
        first: u64,
        len: usize,
        mut credit: MemoryAccount,
    ) -> Result<Self::Chunk, RuntimeError> {
        let mut records = Vec::new();
        let fixed = size_of::<PreparedChunk<'_>>();
        credit.ensure(fixed.saturating_add(len.saturating_mul(size_of::<PreparedRecord>())))?;
        records
            .try_reserve_exact(len)
            .map_err(|e| RuntimeError::Sink(e.to_string()))?;
        credit.ensure(fixed + vec_bytes(&records))?;
        Ok(Box::new(PreparedChunk {
            first,
            tally: MappingSummary::default(),
            records,
            rows_bytes: 0,
            frames: EncodedRecords::default(),
            meth: self
                .meth
                .as_ref()
                .map(|m| m.fork_with_reserve(&credit.budget, credit.progress_reserve_bytes)),
            strands: self.preparer.strand_tally(),
            credit,
        }))
    }

    fn add(
        &self,
        chunk: &mut Self::Chunk,
        captured: CapturedFragmentRecord,
        mapped_credit: MemoryAccount,
    ) -> Result<(), RuntimeError> {
        let record = captured.as_record();
        debug_assert_eq!(record.ordinal, chunk.first + chunk.tally.fragments);
        record
            .validate_catalog(self.catalog)
            .map_err(RuntimeError::Sink)?;
        let fixed = size_of::<PreparedChunk<'_>>() + vec_bytes(&chunk.records);
        if self.save {
            chunk
                .frames
                .push(record, &mut chunk.credit, fixed + chunk.rows_bytes)
                .map_err(|e| RuntimeError::Sink(e.to_string()))?;
        }
        let key = chunk
            .tally
            .push(record, self.catalog)
            .map_err(|e| RuntimeError::Sink(e.to_string()))?;
        let prepared = self
            .preparer
            .prepare(record, key, chunk.meth.as_mut(), chunk.strands.as_mut())
            .map_err(RuntimeError::Sink)?;
        chunk.rows_bytes = chunk.rows_bytes.saturating_add(prepared.rows.heap_bytes());
        let required = fixed
            .saturating_add(chunk.rows_bytes)
            .saturating_add(chunk.frames.capacity());
        // The projected rows coexist with the mapped record here. Admit their
        // actual capacities before releasing either record or credit; never wait
        // while holding an out-of-order chunk needed by the ordered consumer.
        chunk.credit.ensure(required)?;
        drop(captured);
        drop(mapped_credit);
        chunk.records.push(prepared);
        Ok(())
    }
}

impl RunOutput<'_> {
    pub(super) fn map(
        &mut self,
        sources: Vec<FastqInput>,
        context: MapperRunContext<'_>,
        config: RuntimeConfig,
    ) -> Result<RuntimeStats, RuntimeError> {
        let preparation = RunPreparation {
            preparer: self.downstream.preparer(),
            // An empty settings template. Only the worker forks accumulate counts.
            meth: self.downstream.meth.as_ref().map(|m| m.fork_builder()),
            catalog: self.catalog,
            save: self.archive.is_some(),
        };
        run_ordered(sources, context, config, &preparation, self)
    }
}

impl<'a> OrderedSink<Box<PreparedChunk<'a>>> for RunOutput<'a> {
    fn one(&mut self, captured: CapturedFragmentRecord) -> Result<(), String> {
        let record = captured.as_record();
        let key = match &mut self.archive {
            Some(writer) => writer.push_captured(&captured)?,
            None => self
                .tally
                .push(record, self.catalog)
                .map_err(|e| e.to_string())?,
        };
        self.downstream.push(record, key)
    }

    fn chunk(&mut self, chunk: Box<PreparedChunk<'a>>) -> Result<(), String> {
        let PreparedChunk {
            first,
            tally,
            records,
            frames,
            meth,
            strands,
            credit: _credit,
            ..
        } = *chunk;
        match &mut self.archive {
            Some(writer) => writer.push_chunk(first, &frames, tally)?,
            None => self.tally.append(tally).map_err(|e| e.to_string())?,
        }
        self.downstream.push_batch(records, meth, strands)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment_record::{AnalysisMode, LibraryMetadata};
    use crate::runtime::memory::MemoryBudget;

    #[test]
    fn queued_record_slots_hold_credit_until_the_chunk_is_dropped() {
        let catalog = RunSemanticCatalog::new(
            "test",
            AnalysisMode::Dna,
            LibraryMetadata::new(false, Default::default()),
        )
        .unwrap();
        let prepare = RunPreparation {
            preparer: Preparer {
                grouping: Default::default(),
                bam: None,
                count_strands: false,
            },
            meth: None,
            catalog: &catalog,
            save: false,
        };
        let required = size_of::<PreparedChunk<'_>>() + 3 * size_of::<PreparedRecord>();
        let budget = MemoryBudget::new(required).unwrap();
        let start = || prepare.start(0, 3, MemoryAccount::new(&budget, 0));
        let waiting = start().unwrap();
        assert_eq!(budget.snapshot().current_bytes, required);
        assert!(start().is_err());
        drop(waiting);
        assert_eq!(budget.snapshot().current_bytes, 0);
        drop(start().unwrap());
    }
}
