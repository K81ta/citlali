use super::{ProjectionScratch, RuntimeError};
use crate::fragment_record::CapturedFragmentRecord;
use crate::runtime::memory::{vec_bytes, MemoryAccount};

/// Single-worker runs stream records directly to their consumer.
pub(crate) trait OrderedSink<T> {
    fn one(
        &mut self,
        record: CapturedFragmentRecord<&[u8]>,
        _scratch: &mut ProjectionScratch,
    ) -> Result<(), String>;
    fn chunk(&mut self, chunk: T) -> Result<(), String>;
}

/// The worker owns a chunk exclusively from its first mapped record to delivery.
pub(crate) trait ChunkPreparation: Sync {
    type Chunk: Send;

    fn bam_enabled(&self) -> bool;

    fn start(
        &self,
        first: u64,
        len: usize,
        credit: MemoryAccount,
    ) -> Result<Self::Chunk, RuntimeError>;
    fn add(
        &self,
        chunk: &mut Self::Chunk,
        captured: CapturedFragmentRecord<&[u8]>,
        scratch: &mut ProjectionScratch,
    ) -> Result<(), RuntimeError>;
}

/// Calibration needs the unchanged records for subsequent policy comparisons.
pub(super) struct KeepRecords;
struct MappedFragmentWork {
    record: CapturedFragmentRecord,
    _record_memory: MemoryAccount,
}
pub(super) struct CapturedChunk {
    records: Vec<MappedFragmentWork>,
    _storage: MemoryAccount,
}

impl ChunkPreparation for KeepRecords {
    type Chunk = CapturedChunk;

    fn bam_enabled(&self) -> bool {
        false
    }

    fn start(
        &self,
        _first: u64,
        len: usize,
        mut credit: MemoryAccount,
    ) -> Result<Self::Chunk, RuntimeError> {
        credit.ensure(len.saturating_mul(size_of::<MappedFragmentWork>()))?;
        let mut records = Vec::new();
        records
            .try_reserve_exact(len)
            .map_err(|e| RuntimeError::Mapper(format!("cannot allocate mapping chunk: {e}")))?;
        credit.ensure(vec_bytes(&records))?;
        Ok(CapturedChunk {
            records,
            _storage: credit,
        })
    }
    fn add(
        &self,
        chunk: &mut Self::Chunk,
        record: CapturedFragmentRecord<&[u8]>,
        _scratch: &mut ProjectionScratch,
    ) -> Result<(), RuntimeError> {
        let record = record.into_owned();
        let mut record_memory = MemoryAccount::new(
            &chunk._storage.budget,
            chunk._storage.progress_reserve_bytes,
        );
        record_memory.ensure(record.as_record().owned_heap_bytes())?;
        chunk.records.push(MappedFragmentWork {
            record,
            _record_memory: record_memory,
        });
        Ok(())
    }
}

impl<F: FnMut(CapturedFragmentRecord) -> Result<(), String>> OrderedSink<CapturedChunk> for F {
    fn one(
        &mut self,
        record: CapturedFragmentRecord<&[u8]>,
        _scratch: &mut ProjectionScratch,
    ) -> Result<(), String> {
        self(record.into_owned())
    }

    fn chunk(&mut self, chunk: CapturedChunk) -> Result<(), String> {
        for mapped in chunk.records {
            // The captured record retains its credit through the callback.
            self(mapped.record)?;
        }
        Ok(())
    }
}
