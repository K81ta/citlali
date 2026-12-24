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
use crate::fragment_record::artifact::{
    add_input_identity, ArtifactMetadata, ArtifactReader, MappingTally, StoredBlock,
};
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
    rekey: Option<MoleculeGroupingPolicy>,
    preparer: Preparer<'a>,
    meth: Option<EvidenceBuilder<'a>>,
    /// Apart from the memory of the sorts, so that neither can starve the other.
    memory: MemoryBudget,
}

struct PreparedBlock<'a> {
    records: Vec<PreparedRecord>,
    tally: MappingTally,
    /// For the digest of the input, which only the caller can continue.
    input: Vec<u8>,
    meth: Option<EvidenceBuilder<'a>>,
    _credit: MemoryAccount,
}

struct Job<'a> {
    block: StoredBlock,
    done: Sender<(StoredBlock, Result<PreparedBlock<'a>, String>)>,
}

impl<'a> Context<'a> {
    fn run(&self, Job { block, done }: Job<'a>) {
        let prepared = self.prepare(&block);
        // Nobody waits after an error of the caller.
        let _ = done.send((block, prepared));
    }

    fn prepare(&self, block: &StoredBlock) -> Result<PreparedBlock<'a>, String> {
        let mut credit = MemoryAccount::new(&self.memory, 0);
        let mut tally = MappingTally::new();
        let mut meth = self.meth.as_ref().map(|meth| meth.fork(&self.memory));
        let mut decoded = block.decode(&self.memory)?;
        let (mut records, mut rows_bytes) = (Vec::new(), 0);
        let mut input = Vec::new();
        while let Some((record, _scratch)) = decoded.next(&self.metadata, &self.memory)? {
            let key = tally
                .count(&record, &self.metadata.catalog)
                .map_err(|error| error.to_string())?;
            add_input_identity(&record, |bytes| input.extend_from_slice(bytes));
            let key = self.rekey.map_or(key, |policy| record.molecule_key(policy));
            let prepared = self.preparer.prepare(&record, key, meth.as_mut())?;
            rows_bytes += prepared.rows.heap_bytes();
            records.push(prepared);
            credit
                .ensure(rows_bytes + vec_bytes(&records) + vec_bytes(&input))
                .map_err(|error| error.to_string())?;
        }
        Ok(PreparedBlock {
            records,
            tally,
            input,
            meth,
            _credit: credit,
        })
    }
}

/// Consumes all blocks if there is more than one thread and enough memory.
pub(super) fn blocks(
    reader: &mut ArtifactReader,
    downstream: &mut DownstreamConsumers<'_>,
    rekey: Option<MoleculeGroupingPolicy>,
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
        rekey,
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
            let (block, prepared) = done.ok_or("export thread stopped")?;
            waiting.pop_front();
            let Ok(prepared) = prepared else {
                reader.start_block(block)?;
                while let Some((record, key)) = reader.next_in_block(rekey)? {
                    downstream.push(&record, key)?;
                }
                continue;
            };
            reader.tally_block(prepared.tally, &prepared.input)?;
            if let (Some(meth), Some(counts)) = (&mut downstream.meth, prepared.meth) {
                meth.builder().join(counts)?;
            }
            for record in prepared.records {
                downstream.push_prepared(record)?;
            }
        }
    })
}
