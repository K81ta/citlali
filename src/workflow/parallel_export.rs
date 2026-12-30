//! Prepares the records of archive blocks and pushes them in input order.
//!
//! The caller reads and checks the blocks. With more than one thread, workers
//! prepare them ahead in memory of their own. The caller prepares a block itself
//! if there are no workers or a worker ran out of memory. It shares memory
//! with the sorts, so it takes only the block whose turn it is and pushes it
//! in small parts.
use std::collections::VecDeque;
use std::sync::Arc;
use std::thread;

use crossbeam_channel::{bounded, Receiver, Sender, TryRecvError};

use super::{DownstreamConsumers, PreparedRecord, Preparer};
use crate::fragment_record::artifact::{
    AdmittedFragmentRecord, ArtifactError, ArtifactMetadata, ArtifactReader, BlockRecords,
    StoredBlock,
};
use crate::methylation::aggregation::EvidenceBuilder;
use crate::runtime::memory::{vec_bytes, MemoryAccount, MemoryBudget, MemoryError};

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

type WorkerWork<'a> = (Part, Option<EvidenceBuilder<'a>>);
type Prepared<'a> = Box<WorkerWork<'a>>;

enum WorkerOutcome<'a> {
    Prepared(Prepared<'a>),
    Retry(StoredBlock),
    Fatal(String),
}

enum Destination<'b, 'a> {
    Worker(Option<&'b mut EvidenceBuilder<'a>>),
    Caller(&'b mut ArtifactReader, &'b mut DownstreamConsumers<'a>),
}

impl Destination<'_, '_> {
    fn credit(
        &self,
        memory: &MemoryBudget,
    ) -> Result<(MemoryAccount, usize, usize), ArtifactError> {
        // A queued box owns space for the optional builder even for BAM alone.
        let (fixed, reserve) = match self {
            Self::Worker(_) => (size_of::<WorkerWork>(), 0),
            Self::Caller(..) => (0, memory.limit_bytes() / 2),
        };
        let mut credit = MemoryAccount::new(memory, reserve);
        credit.ensure(fixed).map_err(ArtifactError::Resource)?;
        Ok((credit, fixed, reserve))
    }
}

struct Job<'a> {
    block: StoredBlock,
    done: Sender<WorkerOutcome<'a>>,
}

/// The next records of a block, with the memory of their rows.
struct Part {
    read_qc: crate::report::ReadQc,
    records: Vec<PreparedRecord>,
    states: [u64; 2],
    /// The last record if others may follow in the block. It holds its memory
    /// during the push, so that the sorts leave room for decoding the next one.
    held: Option<AdmittedFragmentRecord>,
    _credit: MemoryAccount,
}

impl<'a> Context<'a> {
    /// Workers prepare a whole block or discard their private counts. The caller
    /// updates the live counts once and emits small parts in order.
    fn prepare(
        &self,
        block: &mut BlockRecords,
        mut destination: Destination<'_, 'a>,
        memory: &MemoryBudget,
    ) -> Result<Part, ArtifactError> {
        let (mut credit, fixed, reserve) = destination.credit(memory)?;
        let mut read_qc = crate::report::ReadQc::default();
        let mut scratch = super::ProjectionScratch::default();
        let (mut states, mut held) = ([0; 2], None);
        let (mut records, mut rows_bytes) = (Vec::new(), 0);
        while let Some(record) = block.next(&self.metadata, memory)? {
            let meth = match &mut destination {
                Destination::Worker(meth) => {
                    read_qc
                        .observe(
                            &record,
                            &mut credit,
                            fixed + rows_bytes + vec_bytes(&records) + scratch.capacity(),
                        )
                        .map_err(ArtifactError::Resource)?;
                    meth.as_deref_mut()
                }
                Destination::Caller(_, downstream) => {
                    // A longer read can need cycles while the sorters hold the
                    // shorter reads. Observation reserves both mates before counting.
                    let observe = |downstream: &mut DownstreamConsumers<'_>| {
                        downstream
                            .read_qc
                            .observe(&record, &mut downstream.read_credit, 0)
                    };
                    match observe(downstream) {
                        Err(MemoryError::MemoryUnavailable { .. }) => {
                            downstream.spill_sorters()?;
                            observe(downstream)
                        }
                        result => result,
                    }
                    .map_err(ArtifactError::Resource)?;
                    downstream.meth.as_mut().map(|m| m.builder())
                }
            };
            let prepared = self.preparer.prepare(&record, meth, &mut scratch)?;
            let row_bytes = prepared.rows.heap_bytes();
            let previous_capacity = records.capacity();
            records.reserve(1);
            let bytes = rows_bytes + row_bytes + vec_bytes(&records);
            let needed = fixed + bytes + scratch.capacity() + read_qc.heap_bytes();
            let finish = if let Err(error) = credit.ensure(needed) {
                let Destination::Caller(reader, downstream) = &mut destination else {
                    return Err(ArtifactError::Resource(error));
                };
                if reserve == 0
                    || needed > memory.limit_bytes()
                    || !matches!(
                        error,
                        MemoryError::MemoryUnavailable { .. }
                            | MemoryError::MemoryRequestTooLarge { .. }
                    )
                {
                    return Err(ArtifactError::Resource(error));
                }
                match credit.ensure_strict(needed) {
                    Ok(()) => {}
                    Err(MemoryError::MemoryUnavailable { .. }) => {
                        // The live builder already counted this record. Flush only
                        // the admitted prefix, then charge the pending row once.
                        records.shrink_to(previous_capacity);
                        if !records.is_empty() {
                            debug_assert!(
                                credit.accounted_bytes >= rows_bytes + vec_bytes(&records)
                            );
                            reader.tally_block(states);
                            downstream.push_batch(records, None)?;
                            states = [0; 2];
                        }
                        drop(credit);
                        downstream.spill_sorters()?;
                        records = Vec::with_capacity(1);
                        credit = MemoryAccount::new(memory, 0);
                        credit
                            .ensure_strict(row_bytes + vec_bytes(&records) + scratch.capacity())
                            .map_err(ArtifactError::Resource)?;
                    }
                    Err(error) => return Err(ArtifactError::Resource(error)),
                }
                true
            } else {
                reserve != 0 && bytes > PART_BYTES
            };
            record.state().tally(&mut states);
            records.push(prepared);
            if finish {
                held = Some(record);
                break;
            }
            rows_bytes += row_bytes;
        }
        debug_assert_eq!(
            credit.accounted_bytes,
            fixed
                + vec_bytes(&records)
                + records
                    .iter()
                    .map(|record| record.rows.heap_bytes())
                    .sum::<usize>()
                + scratch.capacity()
                + read_qc.heap_bytes()
        );
        Ok(Part {
            read_qc,
            records,
            states,
            held,
            _credit: credit,
        })
    }

    fn run(&self, Job { block, done }: Job<'a>) {
        let result = match self.prepare_whole(&block) {
            Ok(prepared) => WorkerOutcome::Prepared(prepared),
            Err(ArtifactError::Invalid(message)) => WorkerOutcome::Fatal(message),
            Err(ArtifactError::Resource(MemoryError::Cancelled)) => {
                WorkerOutcome::Fatal(MemoryError::Cancelled.to_string())
            }
            Err(ArtifactError::Resource(_)) => WorkerOutcome::Retry(block),
        };
        // Nobody waits after an error of the caller.
        let _ = done.send(result);
    }

    fn prepare_whole(&self, block: &StoredBlock) -> Result<Prepared<'a>, ArtifactError> {
        let memory = &self.worker_memory;
        let mut meth = self.meth.as_ref().map(|meth| meth.fork(memory));
        let mut records = block.decode(memory)?;
        let part = self.prepare(&mut records, Destination::Worker(meth.as_mut()), memory)?;
        Ok(Box::new((part, meth)))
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
                            done.send(WorkerOutcome::Retry(block))
                                .expect("the receiver waits");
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
                WorkerOutcome::Fatal(message) => return Err(message),
                WorkerOutcome::Prepared(prepared) => {
                    let (part, meth) = *prepared;
                    reader.tally_block(part.states);
                    downstream
                        .read_qc
                        .merge(part.read_qc, &mut downstream.read_credit)
                        .map_err(|e| e.to_string())?;
                    downstream.push_batch(part.records, meth)?;
                }
                WorkerOutcome::Retry(block) => {
                    let mut records = match block.decode(memory) {
                        Err(ArtifactError::Resource(MemoryError::MemoryUnavailable { .. })) => {
                            downstream.spill_sorters()?;
                            block.decode(memory)?
                        }
                        result => result?,
                    };
                    drop(block);
                    loop {
                        let part = context.prepare(
                            &mut records,
                            Destination::Caller(reader, downstream),
                            memory,
                        )?;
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
    fn queued_credit_includes_the_optional_builder_and_is_released_on_retry() {
        use super::super::{
            BismarkCoverageConfig, CanonicalReference, MolecularMethylationConsumer,
        };
        use crate::fragment_record::End3p;
        use crate::runtime::external_sort::{ExternalSortConfig, SpillDiskTracker};

        let temp = tempfile::tempdir().unwrap();
        let fasta = temp.path().join("ref.fa");
        let root = temp.path().join("ref");
        std::fs::write(&fasta, ">c\nACGT\n").unwrap();
        crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let memory = MemoryBudget::new(64 << 20).unwrap();
        let spill = SpillDiskTracker::new();
        let sort = ExternalSortConfig {
            temp_root: temp.path().join("sort"),
            run_budget_divisor: 8,
            merge_fan_in: 8,
        };
        let mut consumer = MolecularMethylationConsumer::new(
            &reference,
            BismarkCoverageConfig::cpg(None),
            Default::default(),
            End3p::Read,
            &sort,
            &memory,
            &spill,
        )
        .unwrap();
        let bytes = size_of::<WorkerWork>();
        let worker = MemoryBudget::new(bytes).unwrap();
        for builder in [None, Some(consumer.builder())] {
            let destination = Destination::Worker(builder);
            let (credit, fixed, reserve) = destination.credit(&worker).unwrap();
            assert_eq!((fixed, reserve), (bytes, 0));
            assert_eq!(worker.snapshot().current_bytes, bytes);
            assert!(destination.credit(&worker).is_err());
            drop(credit);
            assert_eq!(worker.snapshot().current_bytes, 0);
        }
    }

    #[test]
    fn retry_counts_each_read_once_and_spills_for_the_longer_read() {
        use super::super::{
            command::external_sort_config, make_consumers, AnalysisMode, ArtifactWriter, BamInput,
            CanonicalReference, FragmentRecord, OutputKind, ResolvedProducts, RunSemanticCatalog,
            SpillDiskTracker, WorkflowOutputConfig,
        };
        use crate::fragment_record::{
            AlignedInterval, AlignedOp, AlignedSource, BaseAcceptance, ChemistryComparison,
            GenomicOrientation, LibraryMetadata, RawTemplateRead,
        };

        // All reads share one block. The worker can prepare the short prefix,
        // but the final read's QC alone exceeds its entire block budget.
        const CYCLE: usize = size_of::<[u64; 7]>();
        const LONG: usize = (BLOCKS_PER_WORKER * BLOCK_BYTES / CYCLE + 1).next_multiple_of(1024);
        const SHORT: usize = LONG / 4;
        const PREFIX: usize = 20;
        let temp = tempfile::tempdir().unwrap();
        let dir = temp.path();
        let fasta = dir.join("ref.fa");
        let root = dir.join("ref");
        std::fs::write(&fasta, ">c\nACGT\n").unwrap();
        crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let catalog = RunSemanticCatalog::new(
            reference.reference_id(),
            AnalysisMode::MethDirectional,
            LibraryMetadata::new(false, Default::default()),
        )
        .unwrap();
        let memory = MemoryBudget::new(8 * WORKER_BYTES).unwrap();
        let path = dir.join("reads.citlali-fragments");
        let metadata = ArtifactMetadata::new(&catalog, &reference, &memory).unwrap();
        let mut writer = ArtifactWriter::create(&path, &metadata, 8 << 20, &memory).unwrap();
        for ordinal in 0..=PREFIX {
            let len = if ordinal == PREFIX { LONG } else { SHORT };
            let mut sequence = vec![b'A'; len];
            sequence[..4].copy_from_slice(b"ACGT");
            let mut record = FragmentRecord {
                ordinal: ordinal as u64,
                qname: format!("read{ordinal}").into_bytes(),
                r1: RawTemplateRead {
                    sequence,
                    quality: vec![b'I'; len],
                    template_end: 4,
                },
                r2: None,
                physical: Default::default(),
                equal_best_distinct_identity: false,
                search_limited: false,
                mapq: 60,
                sources: vec![AlignedSource {
                    contig_id: 0,
                    orientation: GenomicOrientation::Forward,
                    chemistry: ChemistryComparison::C2T,
                    mapq: 60,
                    tied: false,
                    state_dependent: false,
                    has_shared_coordinates: false,
                    acceptance: Some(BaseAcceptance::Unrivaled),
                    intervals: vec![AlignedInterval {
                        op: AlignedOp::Match { certain: true },
                        length: 4,
                        read_start: [Some(0), None],
                        reference_start: 0,
                    }],
                }],
            };
            record.physical.fragment_length = Some(4);
            writer.push(&record).unwrap();
        }
        let expected = writer.complete().unwrap();
        let spill = SpillDiskTracker::new();
        let config = WorkflowOutputConfig {
            root: dir.to_owned(),
            temp_root: dir.to_owned(),
            bam_sort: external_sort_config(dir.join("bam-sort")),
            meth_sort: external_sort_config(dir.join("meth-sort")),
            compression_level: 1,
            output_threads: 1,
            memory_bytes: memory.limit_bytes(),
            outputs: super::super::OutputRequest {
                mbias_report: true,
                ..Default::default()
            },
            save_fragments: false,
        };
        let products = ResolvedProducts {
            config: &config,
            kinds: [OutputKind::Bam, OutputKind::Coverage]
                .into_iter()
                .collect(),
        };
        let mut downstream = make_consumers(
            &reference,
            &catalog,
            &products,
            BamInput::Archive,
            &memory,
            &spill,
        )
        .unwrap();

        // Confirm that a worker counts a prefix before returning the original
        // block and releasing all of its private read QC, M-bias and rows.
        let open = || ArtifactReader::open(&path, &reference, &memory).unwrap();
        {
            let mut reader = open();
            let context = Context {
                metadata: reader.metadata().clone(),
                preparer: downstream.preparer(),
                meth: downstream.meth.as_ref().map(|meth| meth.fork_builder()),
                worker_memory: MemoryBudget::new(BLOCKS_PER_WORKER * BLOCK_BYTES).unwrap(),
            };
            let block = reader.next_block().unwrap().unwrap();
            assert!(reader.next_block().unwrap().is_none());
            let (done, result) = bounded(1);
            context.run(Job { block, done });
            assert!(matches!(result.recv().unwrap(), WorkerOutcome::Retry(_)));
            let usage = context.worker_memory.snapshot();
            assert!(usage.peak_bytes >= CYCLE * SHORT);
            assert_eq!(usage.current_bytes, 0);
        }

        // Packed bases and qualities occupy 5 bytes per 4 bases. After
        // decoding the long read, its QC fits only if the sorter releases
        // the prefix (at least 1.5 bytes per base of BAM sequence and quality).
        let mut reader = open();
        let columns = (PREFIX * SHORT + LONG) * 5 / 4;
        let room = columns + (CYCLE + 2) * LONG + 6 * LONG;
        let workers = worker_count(2, memory.limit_bytes());
        assert_eq!(workers, usize::from(!cfg!(feature = "diagnostics")));
        let pressure = memory
            .reserve_now(
                memory.limit_bytes()
                    - memory.snapshot().current_bytes
                    - workers * WORKER_BYTES
                    - room,
            )
            .unwrap();
        blocks(&mut reader, &mut downstream, &memory, 2).unwrap();
        assert!(spill.high_water_bytes() > 0);
        drop(pressure);
        assert_eq!(reader.finish().unwrap(), expected);
        let n = PREFIX as u64 + 1;
        assert_eq!(expected.fragments, n);
        let cycles = &downstream.read_qc.r1.raw_bases;
        assert_eq!(cycles.len(), LONG);
        assert!(cycles[..SHORT].iter().all(|&v| v == n));
        assert!(cycles[SHORT..].iter().all(|&v| v == 1));
        assert_eq!(downstream.fragment_qc.mapq[60], n);
        assert_eq!(downstream.fragment_qc.resolved[&4], n);
        assert_eq!(
            downstream.contigs.finish(None).contigs[0].mapped_fragments,
            n
        );
        let metrics = downstream.meth.unwrap().finish().unwrap();
        assert_eq!(metrics.details.context_calls.cg.methylated, n);
        let mbias = metrics.mbias.unwrap();
        assert_eq!(mbias.pre_exclusion[&2].r1[0].c2t_m, n);
        assert_eq!(mbias.far_end[&3].r1[0].c2t_m, n);
        let bam = downstream
            .bam
            .unwrap()
            .finish_with_threads(1, Default::default())
            .unwrap();
        assert_eq!((bam.records, bam.mapped_records), (n, n));
        let mut reader = noodles_bam::io::reader::Builder
            .build_from_path(bam.path)
            .unwrap();
        reader.read_header().unwrap();
        let names = reader
            .records()
            .map(|row| row.unwrap().name().unwrap().to_string());
        assert!(names.eq((0..n).map(|ordinal| format!("read{ordinal}"))));
    }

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
