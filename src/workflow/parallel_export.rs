//! Decodes archive blocks and prepares their records on several threads.
//!
//! The caller reads and checks the blocks and pushes the prepared records in
//! input order. If a block cannot be prepared, for a defect or for lack of
//! memory, the caller handles its records one by one, as with one thread.
use std::collections::VecDeque;
use std::sync::Arc;
use std::thread;

use crossbeam_channel::{bounded, Receiver, Sender, TryRecvError};

use super::{DownstreamConsumers, PreparedRecord, Preparer};
use crate::fragment_record::artifact::{ArtifactMetadata, ArtifactReader, StoredBlock};
use crate::fragment_record::MoleculeGroupingPolicy;
use crate::methylation::aggregation::EvidenceBuilder;
use crate::runtime::memory::{vec_bytes, MemoryAccount, MemoryBudget};

const STACK_BYTES: usize = 1024 * 1024;
/// Read ahead for each thread besides the caller.
const BLOCKS_PER_WORKER: usize = 2;
/// Room for a block of 1 MiB, one decoded record and the rows of all its records.
/// WGBS pairs need about 6 MiB.
const BLOCK_BYTES: usize = 16 * 1024 * 1024;

struct Context<'a> {
    metadata: Arc<ArtifactMetadata>,
    policy: MoleculeGroupingPolicy,
    preparer: Preparer<'a>,
    meth: Option<EvidenceBuilder<'a>>,
    /// Apart from the memory of the sorts, so that neither can starve the other.
    memory: MemoryBudget,
}

struct PreparedBlock<'a> {
    records: Vec<PreparedRecord>,
    states: [u64; 2],
    meth: Option<EvidenceBuilder<'a>>,
    strands: Option<crate::report::BisulfiteStrandReport>,
    _credit: MemoryAccount,
}

struct Job<'a> {
    block: StoredBlock,
    done: Sender<Result<PreparedBlock<'a>, StoredBlock>>,
}

impl<'a> Context<'a> {
    fn run(&self, Job { block, done }: Job<'a>) {
        // Only a serial retry needs the stored payload. Release its
        // bytes and parent-budget credit before handing off a success.
        let result = self.prepare(&block).map_err(|_| block);
        // Nobody waits after an error of the caller.
        let _ = done.send(result);
    }

    fn prepare(&self, block: &StoredBlock) -> Result<PreparedBlock<'a>, String> {
        let mut credit = MemoryAccount::new(&self.memory, 0);
        let mut states = [0; 2];
        let mut meth = self.meth.as_ref().map(|meth| meth.fork(&self.memory));
        let mut strands = self.preparer.strand_tally();
        let mut decoded = block.decode(&self.memory)?;
        let (mut records, mut rows_bytes) = (Vec::new(), 0);
        while let Some((record, _scratch)) = decoded.next(&self.metadata, &self.memory)? {
            record.state.tally(&mut states);
            let key = record.molecule_key(self.policy);
            let prepared = self
                .preparer
                .prepare(&record, key, meth.as_mut(), strands.as_mut())?;
            rows_bytes += prepared.rows.heap_bytes();
            records.push(prepared);
            credit
                .ensure(rows_bytes + vec_bytes(&records))
                .map_err(|error| error.to_string())?;
        }
        Ok(PreparedBlock {
            records,
            states,
            meth,
            strands,
            _credit: credit,
        })
    }
}

/// Consumes all blocks if there is more than one thread and enough memory.
pub(super) fn blocks(
    reader: &mut ArtifactReader,
    downstream: &mut DownstreamConsumers<'_>,
    policy: MoleculeGroupingPolicy,
    memory: &MemoryBudget,
    threads: usize,
) -> Result<(), String> {
    // The sorts of this stage fill up to three quarters of the memory. Take half
    // of the rest at most.
    let worker_bytes = STACK_BYTES + BLOCKS_PER_WORKER * BLOCK_BYTES;
    let workers = threads
        .saturating_sub(1)
        .min(memory.limit_bytes() / 8 / worker_bytes);
    // Diagnostics expect the records in input order.
    if workers == 0 || cfg!(feature = "diagnostics") {
        return Ok(());
    }
    let _credit = memory
        .reserve_now(workers * worker_bytes)
        .map_err(|error| error.to_string())?;
    let ahead = workers * BLOCKS_PER_WORKER;
    let context = &Context {
        metadata: reader.metadata().clone(),
        policy,
        preparer: downstream.preparer(),
        meth: downstream
            .meth
            .as_mut()
            .map(|meth| meth.builder().fork(memory)),
        memory: MemoryBudget::new(ahead * BLOCK_BYTES).map_err(|error| error.to_string())?,
    };
    let (jobs, queue) = bounded(ahead);
    thread::scope(|scope| {
        // Moved here to be dropped on every return, which ends the threads.
        let jobs = jobs;
        for _ in 0..workers {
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
                        jobs.send(Job { block, done }).expect("the queue is open");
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
                Ok(prepared) => {
                    reader.tally_block(prepared.states);
                    downstream.push_batch(prepared.records, prepared.meth, prepared.strands)?;
                }
                Err(block) => {
                    reader.start_block(block)?;
                    while let Some((record, key)) = reader.next_in_block(policy)? {
                        downstream.push(&record, key)?;
                    }
                }
            }
        }
    })
}
