//! Prepares the records of archive blocks and pushes them in input order.
//!
//! The caller reads and checks the blocks. With more than one thread, workers
//! prepare them ahead in memory of their own. The caller prepares a block itself
//! if there are no workers, or if a worker could not finish it, for a defect or
//! for lack of memory. It uses the memory of the sorts for that, so it takes only
//! the block whose turn it is, and pushes it in small parts.
use std::collections::VecDeque;
use std::sync::Arc;
use std::thread;

use crossbeam_channel::{bounded, Receiver, Sender, TryRecvError};

use super::{DownstreamConsumers, PreparedRecord, Preparer};
use crate::fragment_record::artifact::{
    AdmittedFragmentRecord, ArtifactMetadata, ArtifactReader, BlockRecords, StoredBlock,
};
use crate::methylation::aggregation::EvidenceBuilder;
use crate::runtime::memory::{vec_bytes, MemoryAccount, MemoryBudget};

const STACK_BYTES: usize = 1024 * 1024;
/// Read ahead for each thread besides the caller.
const BLOCKS_PER_WORKER: usize = 2;
/// Room for a block of 1 MiB, one decoded record and the rows of all its records.
/// WGBS pairs need 7 to 10 MiB.
const BLOCK_BYTES: usize = 16 * 1024 * 1024;
const WORKER_BYTES: usize = STACK_BYTES + BLOCKS_PER_WORKER * BLOCK_BYTES;
/// The caller prepares about this many bytes of rows at once. Larger parts only
/// leave the processor caches.
const PART_BYTES: usize = 16 * 1024;

struct Context<'a> {
    metadata: Arc<ArtifactMetadata>,
    preparer: Preparer<'a>,
    /// Copied for each block of a worker.
    meth: Option<EvidenceBuilder<'a>>,
    /// Apart from the memory of the sorts, so that neither can starve the other.
    worker_memory: MemoryBudget,
}

type Prepared<'a> = (Part, Option<EvidenceBuilder<'a>>);

struct Job<'a> {
    block: StoredBlock,
    done: Sender<Result<Prepared<'a>, StoredBlock>>,
}

/// The next records of a block, with the memory of their rows.
struct Part {
    records: Vec<PreparedRecord>,
    states: [u64; 2],
    /// The last record if others may follow in the block. It holds its memory
    /// during the push, so that the sorts leave room for decoding the next one.
    held: Option<AdmittedFragmentRecord>,
    _credit: MemoryAccount,
}

impl<'a> Context<'a> {
    /// Prepares records until the block ends, or until their rows exceed `limit`
    /// or leave less than `reserve` of the memory free. The record that does so is
    /// still included, so that every part makes progress.
    fn prepare(
        &self,
        block: &mut BlockRecords,
        mut meth: Option<&mut EvidenceBuilder<'_>>,
        memory: &MemoryBudget,
        limit: usize,
        reserve: usize,
    ) -> Result<Part, String> {
        let mut credit = MemoryAccount::new(memory, reserve);
        let mut scratch = crate::output::bam::BamProjectionScratch::default();
        let (mut states, mut held) = ([0; 2], None);
        let (mut records, mut rows_bytes) = (Vec::new(), 0);
        while let Some(record) = block.next(&self.metadata, memory)? {
            record.state().tally(&mut states);
            let prepared = self.preparer.prepare(&record, &mut scratch)?;
            let rows = self
                .preparer
                .grouping
                .prepare(&record, meth.as_deref_mut().map(|m| || m.prepare(&record)))?;
            let prepared = prepared.with_grouping(rows);
            rows_bytes += prepared.rows.heap_bytes();
            records.push(prepared);
            let bytes = rows_bytes + vec_bytes(&records);
            let needed = bytes + scratch.heap_bytes();
            if let Err(error) = credit.ensure(needed) {
                if reserve == 0 || needed > memory.limit_bytes() {
                    return Err(error.to_string());
                }
                // Spend the progress reserve when room remains; otherwise emit
                // the single record so the caller's sorters can spill and advance.
                let _ = credit.ensure_strict(needed);
                held = Some(record);
                break;
            }
            if bytes > limit {
                held = Some(record);
                break;
            }
        }
        Ok(Part {
            records,
            states,
            held,
            _credit: credit,
        })
    }

    fn run(&self, Job { block, done }: Job<'a>) {
        // Only the caller needs the stored payload again. Release its bytes and
        // their credit before handing off a success.
        let result = self.prepare_whole(&block).ok_or(block);
        // Nobody waits after an error of the caller.
        let _ = done.send(result);
    }

    /// The whole block, or nothing. The caller finds the cause again.
    fn prepare_whole(&self, block: &StoredBlock) -> Option<Prepared<'a>> {
        let memory = &self.worker_memory;
        let mut meth = self.meth.as_ref().map(|meth| meth.fork(memory));
        let mut records = block.decode(memory).ok()?;
        let part = self
            .prepare(&mut records, meth.as_mut(), memory, usize::MAX, 0)
            .ok()?;
        part.held.is_none().then_some((part, meth))
    }
}

/// None if the caller prepares all blocks itself.
fn worker_count(threads: usize, memory_bytes: usize) -> usize {
    // Diagnostics expect the records in input order.
    if cfg!(feature = "diagnostics") {
        return 0;
    }
    // The sorts of this stage fill up to three quarters of the memory. Take half
    // of the rest at most.
    threads
        .saturating_sub(1)
        .min(memory_bytes / 8 / WORKER_BYTES)
}

/// Pushes the records of all blocks. Only the trailer is left to read.
pub(super) fn blocks<'a>(
    reader: &mut ArtifactReader,
    downstream: &mut DownstreamConsumers<'a>,
    memory: &MemoryBudget,
    threads: usize,
) -> Result<(), String> {
    let worker_count = worker_count(threads, memory.limit_bytes());
    let _credit = memory
        .reserve_now(worker_count * WORKER_BYTES)
        .map_err(|error| error.to_string())?;
    // Without workers, the caller takes one block after the other.
    let ahead = (worker_count * BLOCKS_PER_WORKER).max(1);
    let context = &Context {
        metadata: reader.metadata().clone(),
        preparer: downstream.preparer(),
        meth: downstream.meth.as_ref().map(|meth| meth.fork_builder()),
        worker_memory: MemoryBudget::new(ahead * BLOCK_BYTES).map_err(|error| error.to_string())?,
    };
    let (jobs, queue) = bounded(ahead);
    thread::scope(|scope| {
        // Moved here to be dropped on every return, which ends the threads.
        let jobs = jobs;
        for _ in 0..worker_count {
            let queue: Receiver<Job> = queue.clone();
            thread::Builder::new()
                .name("citlali-export".into())
                .stack_size(STACK_BYTES)
                .spawn_scoped(scope, move || queue.iter().for_each(|job| context.run(job)))
                .map_err(|error| format!("start export thread: {error}"))?;
        }
        let mut waiting = VecDeque::new();
        // How reading ended. An error counts only after the blocks before it.
        let mut end = None;
        loop {
            while end.is_none() && waiting.len() < ahead {
                match reader.next_block() {
                    Ok(Some(block)) => {
                        let (done, result) = bounded(1);
                        waiting.push_back(result);
                        if worker_count == 0 {
                            // The caller finds it unprepared, right below.
                            done.send(Err(block)).expect("the receiver waits");
                        } else {
                            jobs.send(Job { block, done }).expect("the queue is open");
                        }
                    }
                    Ok(None) => end = Some(Ok(())),
                    Err(error) => end = Some(Err(error)),
                }
            }
            let Some(result) = waiting.front() else {
                return Ok(end.expect("no block is left")?);
            };
            let done = match result.try_recv() {
                Err(TryRecvError::Empty) => {
                    // Help instead of waiting while a block is still queued.
                    if let Ok(job) = queue.try_recv() {
                        context.run(job);
                        continue;
                    }
                    result.recv().ok()
                }
                done => done.ok(),
            };
            let prepared = done.ok_or("export thread stopped")?;
            waiting.pop_front();
            match prepared {
                Ok((part, meth)) => {
                    reader.tally_block(part.states);
                    downstream.push_batch(part.records, meth)?;
                }
                Err(block) => {
                    let mut records = block.decode(memory)?;
                    drop(block);
                    // While the sorts need more than half of the memory, a part
                    // is a single record.
                    let reserve = memory.limit_bytes() / 2;
                    loop {
                        let meth = downstream.meth.as_mut().map(|meth| meth.builder());
                        let part =
                            context.prepare(&mut records, meth, memory, PART_BYTES, reserve)?;
                        let last = part.held.is_none();
                        reader.tally_block(part.states);
                        downstream.push_batch(part.records, None)?;
                        if last {
                            break;
                        }
                    }
                }
            }
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn one_thread_or_little_memory_starts_no_workers() {
        assert_eq!(worker_count(0, usize::MAX), 0);
        assert_eq!(worker_count(1, usize::MAX), 0);
        assert_eq!(worker_count(8, 3 << 20), 0);
        assert_eq!(worker_count(8, 8 * WORKER_BYTES - 1), 0);
        let some = |count| {
            if cfg!(feature = "diagnostics") {
                0
            } else {
                count
            }
        };
        assert_eq!(worker_count(8, 8 * WORKER_BYTES), some(1));
        assert_eq!(worker_count(2, usize::MAX), some(1));
        assert_eq!(worker_count(8, usize::MAX), some(7));
    }
}
