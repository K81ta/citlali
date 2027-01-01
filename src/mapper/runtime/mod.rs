//! Bounded mapping execution over the shared runtime resource layer.

use std::error::Error;
use std::fmt;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex};

use crossbeam_channel as channel;
use std::thread;

use crate::fragment::FragmentInterpreter;
use crate::fragment_record::CapturedFragmentRecord;
use crate::input::{BatchMode, FastqInput, InputBatch, InputError, InputReader};
use crate::mapper::model::AnalysisMode;
use crate::reference::CanonicalReference;
use crate::runtime::memory::{Capacity, MemoryError};
use crate::search::SearchIndex;

mod preparation;
mod worker;
use preparation::Delivery;
pub(crate) use worker::ProjectionScratch;
use worker::{MappingWorkers, WorkerScratch};

pub(crate) const THREAD_STACK_BYTES: usize = 1024 * 1024;
const SCHEDULER_BYTES: usize = 256 * 1024;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct RuntimeConfig {
    pub worker_count: usize,
    pub input_batch_byte_target: usize,
    pub memory_budget_bytes: usize,
    pub max_mate_gap: u64,
}

#[derive(Clone, Copy)]
pub(crate) struct MapperRunContext<'a> {
    pub interpreter: FragmentInterpreter<'a>,
    pub mode: AnalysisMode,
    pub reference: &'a CanonicalReference,
    pub index: &'a [SearchIndex],
}

fn validate_run_context(context: MapperRunContext<'_>) -> Result<(), RuntimeError> {
    let expected_reference_id = context.reference.reference_id();
    for &comparison in context.mode.comparisons() {
        let space = crate::mapper::record::chemistry_comparison(comparison).search_space();
        if !context.index.iter().any(|index| index.space() == space) {
            return Err(RuntimeError::Mapper(format!(
                "missing {space:?} index for canonical reference {expected_reference_id}"
            )));
        }
    }
    Ok(())
}

fn active_workers(config: RuntimeConfig) -> Result<usize, RuntimeError> {
    if config.worker_count == 0 {
        return Err(RuntimeError::Configuration(
            "worker count must be greater than zero".to_owned(),
        ));
    }
    if !(1..=crate::input::MAX_BATCH_OWNED_BYTES).contains(&config.input_batch_byte_target) {
        return Err(RuntimeError::Configuration(
            "invalid mapping chunk byte target".to_owned(),
        ));
    }
    if config.memory_budget_bytes <= SCHEDULER_BYTES {
        return Err(RuntimeError::Configuration(
            "memory budget cannot hold the mapping scheduler".to_owned(),
        ));
    }
    // Small configurations stream one record at a time on the caller thread.
    if config.memory_budget_bytes < PARALLEL_MEMORY_FLOOR {
        return Ok(1);
    }
    let available = thread::available_parallelism().map_or(1, usize::from);
    Ok(config
        .worker_count
        .min(available)
        .min(config.memory_budget_bytes / (4 << 20)))
}

pub(crate) const CHUNK_BYTES: usize = 24 * 1024;
pub(crate) const PARALLEL_MEMORY_FLOOR: usize = 32 * 1024 * 1024;
pub(crate) const CHUNKS_PER_WORKER: usize = 4;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct MappingMemory {
    pub(crate) limit_bytes: usize,
    pub(crate) current_bytes: usize,
    /// Upper envelope of observed worker workspace and result slot sizes.
    /// Excludes the parser, prefix cache and scheduler.
    pub(crate) peak_bytes: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct RuntimeStats {
    pub(crate) memory: MappingMemory,
    pub(crate) active_worker_count: usize,
}

pub(crate) struct MappingInput {
    pub(crate) reader: InputReader,
    cancelled: Arc<AtomicBool>,
    config: RuntimeConfig,
    window: Arc<ChunkWindow>,
    solo: Capacity,
    worker: Capacity,
    result: Capacity,
}

pub(crate) fn open_captured_input(
    sources: Vec<FastqInput>,
    mut config: RuntimeConfig,
) -> Result<MappingInput, RuntimeError> {
    config.worker_count = active_workers(config)?;
    let window = Arc::new(ChunkWindow::for_workers(config.worker_count)?);
    // Worker stacks are already excluded by production::runtime_config.
    // The bounded channel also needs one panic notification per worker.
    let messages = window
        .limit
        .checked_add(config.worker_count)
        .ok_or(RuntimeError::CounterOverflow("result channel"))?;
    let pending = window
        .limit
        .checked_mul(size_of::<Option<ChunkResult<Delivery>>>())
        .ok_or(RuntimeError::CounterOverflow("pending results"))?;
    let caches = config
        .worker_count
        .checked_mul(size_of::<Mutex<WorkerCache>>())
        .ok_or(RuntimeError::CounterOverflow("worker caches"))?;
    let scheduler = messages
        .checked_mul(size_of::<ChunkMessage<Delivery>>() + 4 * size_of::<usize>())
        .and_then(|n| n.checked_add(pending))
        .and_then(|n| n.checked_add(caches))
        .and_then(|n| n.checked_add(SCHEDULER_BYTES))
        .ok_or(RuntimeError::CounterOverflow("scheduler"))?;
    let available = config
        .memory_budget_bytes
        .checked_sub(scheduler)
        .ok_or_else(|| {
            RuntimeError::Configuration("insufficient space for mapping scheduler".into())
        })?;
    // Parser growth can overlap the old allocation. A second stream is
    // open during replay, and an isolated input and its owned copy coexist.
    let fragment = (available / 32).min(128 << 20);
    let replay = (available / 16).min(16 << 20);
    let usable = available - replay - 6 * fragment;
    let per_worker = usable / config.worker_count;
    let result = Capacity::new(per_worker / 2 / CHUNKS_PER_WORKER)?;
    // Each slot holds both the fixed record fields and the alignment paths.
    // Bound read-ahead even when the caller supplies a much larger target.
    // Use four interval widths per input byte as a sizing heuristic.
    // capture checks actual capacities before copying any borrowed bytes.
    let ratio = 4 * size_of::<crate::fragment_record::AlignedInterval>();
    let target = config
        .input_batch_byte_target
        .min((result.limit_bytes() / ratio).max(1));
    config.input_batch_byte_target = target;
    // During growth a normal input arena and its replacement may coexist.
    let input = 4 * target;
    let solo = Capacity::new(usable.saturating_sub(input))?;
    let worker =
        Capacity::new(per_worker.saturating_sub(input + CHUNKS_PER_WORKER * result.limit_bytes()))?;
    let cancelled = Arc::new(AtomicBool::new(false));
    let reader = InputReader::with_limits(sources, target, fragment, replay, cancelled.clone())?;
    Ok(MappingInput {
        reader,
        cancelled,
        config,
        window,
        solo,
        worker,
        result,
    })
}

pub(crate) fn run_captured_records(
    sources: Vec<FastqInput>,
    context: MapperRunContext<'_>,
    config: RuntimeConfig,
    sink: impl FnMut(CapturedFragmentRecord) -> Result<(), String>,
) -> Result<RuntimeStats, RuntimeError> {
    run_captured_input(open_captured_input(sources, config)?, context, sink)
}

pub(crate) fn run_captured_input(
    input: MappingInput,
    context: MapperRunContext<'_>,
    mut sink: impl FnMut(CapturedFragmentRecord) -> Result<(), String>,
) -> Result<RuntimeStats, RuntimeError> {
    validate_run_context(context)?;
    let MappingInput {
        mut reader,
        cancelled,
        config,
        window,
        solo,
        worker,
        result,
    } = input;
    let stats = crate::mapper::engine::stats::Stats::enabled();
    let workers = MappingWorkers {
        context,
        config,
        capacity: solo,
        mapper_stats: stats.as_ref(),
        cancelled: &cancelled,
    };
    let mut peak = 0;
    if config.worker_count == 1 {
        let mut scratch = WorkerScratch::default();
        let mut recycled = InputBatch::default();
        loop {
            let (batch, error, _) = reader.refill_mapping_batch(recycled, BatchMode::Serial);
            if !workers.fits(&batch, &scratch) {
                scratch = WorkerScratch::default();
            }
            workers.map_batch(&batch, &mut scratch, |record| {
                sink(record.into_owned()).map_err(RuntimeError::Sink)
            })?;
            peak = peak.max(scratch.peak + batch.capacity_bytes());
            if let Some(error) = error {
                return Err(error.into());
            }
            if batch.is_empty() {
                break;
            }
            if batch.owned_bytes() > config.input_batch_byte_target {
                scratch = WorkerScratch::default();
            }
            recycled = batch;
        }
        drop(reader);
    } else {
        let parallel = MappingWorkers {
            capacity: worker,
            ..workers
        };
        let slots = ParallelSlots {
            worker_peak: AtomicUsize::new(0),
            result_peak: AtomicUsize::new(0),
            result,
        };
        run_parallel(
            ChunkReader {
                reader,
                next: 0,
                done: false,
                exclusive: false,
                max_parallel_bases: parallel_query_limit(worker, context.mode),
            },
            &parallel,
            &window,
            &slots,
            &mut |delivery| {
                match delivery {
                    Delivery::Records(records) => {
                        for record in records {
                            sink(record).map_err(RuntimeError::Sink)?;
                        }
                    }
                    Delivery::Exclusive(batch) => {
                        let mut scratch = WorkerScratch::default();
                        workers.map_batch(&batch, &mut scratch, |record| {
                            sink(record.into_owned()).map_err(RuntimeError::Sink)
                        })?;
                        peak = peak.max(scratch.peak + batch.capacity_bytes());
                    }
                }
                Ok(())
            },
        )?;
        peak = peak.max(
            slots.worker_peak.load(Ordering::Relaxed) * config.worker_count
                + slots.result_peak.load(Ordering::Relaxed) * window.limit,
        );
    }
    debug_assert_eq!(Arc::strong_count(&cancelled), 1);
    if let Some(stats) = &workers.mapper_stats {
        stats.report();
    }
    Ok(RuntimeStats {
        memory: MappingMemory {
            current_bytes: 0,
            peak_bytes: peak,
            limit_bytes: config.memory_budget_bytes,
        },
        active_worker_count: config.worker_count,
    })
}

struct ParallelSlots {
    worker_peak: AtomicUsize,
    result_peak: AtomicUsize,
    result: Capacity,
}

fn parallel_query_limit(worker: Capacity, mode: AnalysisMode) -> usize {
    // Isolate long queries before batching. The exact workspace check also
    // considers retained scratch, mate count and the configured gap.
    let arms = if mode == AnalysisMode::Meth { 4 } else { 2 };
    let per_base = crate::mapper::policy::scaled(16, 4)
        * arms
        * size_of::<crate::fragment_record::AlignedInterval>();
    worker.limit_bytes() / per_base
}

/// The reader assigns consecutive chunk numbers. An issued chunk occupies its
/// slot until its last record has been delivered, not merely until it is mapped.
struct ChunkWindow {
    limit: usize,
    delivered: Mutex<u64>,
    changed: Condvar,
    #[cfg(test)]
    on_wait: Option<channel::Sender<u64>>,
}

impl ChunkWindow {
    fn for_workers(workers: usize) -> Result<Self, RuntimeError> {
        let limit = if workers == 1 {
            0
        } else {
            workers
                .checked_mul(CHUNKS_PER_WORKER)
                .ok_or(RuntimeError::CounterOverflow("chunk window"))?
        };
        Ok(Self::new(limit))
    }

    fn new(limit: usize) -> Self {
        Self {
            limit,
            delivered: Mutex::new(0),
            changed: Condvar::new(),
            #[cfg(test)]
            on_wait: None,
        }
    }

    fn wait(&self, issued: u64, drain: bool, cancelled: &AtomicBool) -> bool {
        let mut head = self.delivered.lock().expect("chunk window poisoned");
        let allowance = if drain { 1 } else { self.limit as u64 };
        while !cancelled.load(Ordering::Acquire) {
            if issued - *head < allowance {
                return true;
            }
            #[cfg(test)]
            if let Some(observer) = &self.on_wait {
                let _ = observer.try_send(issued);
            }
            head = self.changed.wait(head).expect("chunk window poisoned");
        }
        false
    }

    fn delivered(&self, count: u64) {
        *self.delivered.lock().expect("chunk window poisoned") = count;
        self.changed.notify_all();
    }

    fn stop(&self, cancelled: &AtomicBool) {
        let _head = self
            .delivered
            .lock()
            .unwrap_or_else(|poison| poison.into_inner());
        cancelled.store(true, Ordering::Release);
        self.changed.notify_all();
    }
}

struct ChunkReader {
    reader: InputReader,
    next: u64,
    done: bool,
    exclusive: bool,
    max_parallel_bases: usize,
}

impl ChunkReader {
    fn next(
        &mut self,
        window: &ChunkWindow,
        workers: &MappingWorkers<'_>,
        cache: &mut WorkerCache,
        peers: &[Mutex<WorkerCache>],
        worker: usize,
    ) -> Option<(u64, InputBatch, Option<InputError>)> {
        let cancelled = workers.cancelled;
        if self.done || !window.wait(self.next, self.exclusive, cancelled) {
            return None;
        }
        self.exclusive = false;
        let (mut batch, mut error, deferred) = self.reader.refill_mapping_batch(
            std::mem::take(&mut cache.batch),
            BatchMode::ReadAhead {
                max_bases: self.max_parallel_bases,
            },
        );
        if deferred || !workers.fits(&batch, &cache.scratch) {
            // A long fragment is still in parser scratch. An ordinary batch
            // may also require more workspace than a single worker owns.
            if !window.wait(self.next, true, cancelled) {
                return None;
            }
            // The reader lock excludes new work. Every earlier worker dropped
            // its cache guard before publishing, so the drained slot can use
            // the full budget, even after a long run of ordinary chunks.
            *cache = WorkerCache::default();
            for (id, peer) in peers.iter().enumerate() {
                if id != worker {
                    *peer.lock().expect("worker cache poisoned") = WorkerCache::default();
                }
            }
            if deferred {
                drop(batch);
                (batch, error, _) = self.reader.next_mapping_batch(BatchMode::OneFragment);
            }
            self.exclusive = true;
        }
        self.done = batch.is_empty() || error.is_some();
        if batch.is_empty() && error.is_none() {
            return None;
        }
        let index = self.next;
        self.next += 1;
        Some((index, batch, error))
    }
}

struct ChunkResult<T> {
    output: Option<T>,
    error: Option<RuntimeError>,
}

enum ChunkMessage<T> {
    Mapped(u64, ChunkResult<T>),
    Panic,
}

#[derive(Default)]
struct WorkerCache {
    batch: InputBatch,
    scratch: WorkerScratch,
}

fn map_chunks(
    worker: usize,
    caches: &[Mutex<WorkerCache>],
    reader: &Mutex<ChunkReader>,
    workers: &MappingWorkers<'_>,
    window: &ChunkWindow,
    results: &channel::Sender<ChunkMessage<Delivery>>,
    slots: &ParallelSlots,
) {
    loop {
        let mut input = reader.lock().expect("chunk reader mutex poisoned");
        let mut cache = caches[worker].lock().expect("worker cache poisoned");
        let Some((index, batch, parse_error)) =
            input.next(window, workers, &mut cache, caches, worker)
        else {
            break;
        };
        let exclusive = input.exclusive;
        drop(input);
        let output = if exclusive {
            Ok(Delivery::Exclusive(batch))
        } else {
            let mapped = preparation::capture(
                workers,
                &batch,
                &mut cache.scratch,
                slots.result,
                &slots.result_peak,
            );
            slots.worker_peak.fetch_max(
                cache.scratch.peak + batch.capacity_bytes(),
                Ordering::Relaxed,
            );
            cache.batch = batch;
            mapped
        };
        let (output, error) = match output {
            Ok(delivery) => (Some(delivery), parse_error.map(RuntimeError::from)),
            Err(error) => (None, Some(error)),
        };
        drop(cache);
        let result = ChunkResult { output, error };
        let terminal = result.error.is_some();
        if results.send(ChunkMessage::Mapped(index, result)).is_err() || terminal {
            break;
        }
    }
}

struct StopWorkers<'a, 'ctx> {
    window: &'a ChunkWindow,
    workers: &'a MappingWorkers<'ctx>,
}

impl Drop for StopWorkers<'_, '_> {
    fn drop(&mut self) {
        self.window.stop(self.workers.cancelled);
    }
}

fn run_parallel(
    reader: ChunkReader,
    workers: &MappingWorkers<'_>,
    window: &ChunkWindow,
    slots: &ParallelSlots,
    sink: &mut impl FnMut(Delivery) -> Result<(), RuntimeError>,
) -> Result<(), RuntimeError> {
    let worker_count = workers.config.worker_count;
    let reader = Mutex::new(reader);
    let caches = &Vec::from_iter((0..worker_count).map(|_| Mutex::new(WorkerCache::default())));
    // At most one message per numbered chunk (plus one panic per worker).
    // The window's head advances only once its chunk has been delivered.
    let (result_tx, result_rx) = channel::bounded(window.limit + worker_count);
    thread::scope(|scope| {
        // A consumer can unwind as well as return an error. Wake both sets
        // of waiters before the scope tries to join the workers.
        let _stop = StopWorkers { window, workers };
        // Do not allow any worker to open an input until all have started.
        let start = reader.lock().expect("chunk reader mutex poisoned");
        for worker in 0..worker_count {
            let (sender, reader) = (result_tx.clone(), &reader);
            if let Err(source) = thread::Builder::new()
                .stack_size(THREAD_STACK_BYTES)
                .spawn_scoped(scope, move || {
                    if std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                        map_chunks(worker, caches, reader, workers, window, &sender, slots)
                    }))
                    .is_err()
                    {
                        let _ = sender.send(ChunkMessage::Panic);
                    }
                })
            {
                // Mark stop before releasing the startup reader guard. A
                // sibling must not enter a blocking open after a spawn error.
                drop(_stop);
                return Err(RuntimeError::ThreadSpawn {
                    role: "mapping worker",
                    source,
                });
            }
        }
        drop(start);
        drop(result_tx);
        let result = receive_chunks(&result_rx, window, sink);
        drop(result_rx);
        result
    })
}

fn receive_chunks<T>(
    results: &channel::Receiver<ChunkMessage<T>>,
    window: &ChunkWindow,
    sink: &mut impl FnMut(T) -> Result<(), RuntimeError>,
) -> Result<(), RuntimeError> {
    // The reader never issues an ID a full window beyond the delivery
    // head, so no two live chunks share a slot, including at wraparound.
    let slot = |id: u64| (id % window.limit as u64) as usize;
    let mut pending: Vec<_> = (0..window.limit).map(|_| None).collect();
    let mut next = 0;
    while let Ok(message) = results.recv() {
        let ChunkMessage::Mapped(index, mut chunk) = message else {
            return Err(RuntimeError::WorkerPanic);
        };
        if index != next {
            if index < next
                || index - next >= window.limit as u64
                || pending[slot(index)].replace(chunk).is_some()
            {
                return Err(RuntimeError::WorkerPanic);
            }
            continue;
        }
        loop {
            if let Some(out) = chunk.output {
                sink(out)?;
            }
            if let Some(error) = chunk.error {
                return Err(error);
            }
            next += 1;
            window.delivered(next);
            let Some(waiting) = pending[slot(next)].take() else {
                break;
            };
            chunk = waiting;
        }
    }
    if pending.iter().all(Option::is_none) {
        Ok(())
    } else {
        Err(RuntimeError::WorkerPanic)
    }
}

#[derive(Debug)]
pub(crate) enum RuntimeError {
    Configuration(String),
    Input(InputError),
    Mapper(String),
    Sink(String),
    MemoryRequestTooLarge {
        ordinal: u64,
        requested_bytes: usize,
        limit_bytes: usize,
    },
    Capacity(MemoryError),
    InputBatchTooLargeForRuntime {
        batch_bytes: usize,
        maximum_admissible_bytes: usize,
    },
    CounterOverflow(&'static str),
    ThreadSpawn {
        role: &'static str,
        source: std::io::Error,
    },
    WorkerPanic,
    Cancelled,
}

impl fmt::Display for RuntimeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Configuration(message) => write!(f, "invalid runtime configuration: {message}"),
            Self::Input(error) => write!(f, "input error: {error}"),
            Self::Mapper(message) => write!(f, "mapper error: {message}"),
            Self::Sink(message) => write!(f, "FragmentRecord sink error: {message}"),
            Self::MemoryRequestTooLarge {ordinal, requested_bytes, limit_bytes} => write!(f,
                "mapping fragment {ordinal} requires {requested_bytes} workspace bytes, limit {limit_bytes}"),
            Self::Capacity(error) => write!(f, "mapping capacity: {error}"),
            Self::InputBatchTooLargeForRuntime {
                batch_bytes,
                maximum_admissible_bytes,
            } => write!(
                f,
                "input batch requires {batch_bytes} accounted bytes but this runtime can admit at most {maximum_admissible_bytes} bytes at once"
            ),
            Self::CounterOverflow(name) => write!(f, "runtime {name} overflow"),
            Self::ThreadSpawn { role, source } => write!(f, "could not start {role} thread: {source}"),
            Self::WorkerPanic => write!(f, "mapping worker panicked"),
            Self::Cancelled => write!(f, "runtime operation cancelled"),
        }
    }
}

impl Error for RuntimeError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            Self::Input(error) => Some(error),
            Self::Capacity(error) => Some(error),
            Self::ThreadSpawn { source, .. } => Some(source),
            _ => None,
        }
    }
}

impl From<InputError> for RuntimeError {
    fn from(value: InputError) -> Self {
        match value {
            InputError::Cancelled => Self::Cancelled,
            InputError::ManagedBufferLimit {
                requested_bytes,
                maximum_bytes,
            } => Self::InputBatchTooLargeForRuntime {
                batch_bytes: requested_bytes,
                maximum_admissible_bytes: maximum_bytes,
            },
            other => Self::Input(other),
        }
    }
}

impl From<MemoryError> for RuntimeError {
    fn from(value: MemoryError) -> Self {
        Self::Capacity(value)
    }
}

#[cfg(test)]
mod tests {
    pub(super) mod admission;

    use super::{run_captured_records, MapperRunContext, RuntimeConfig, RuntimeError};
    use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
    use crate::fragment_record::{AnalysisMode, FragmentRecord};
    use crate::input::FastqInput;
    use crate::reference::{prepare_reference, CanonicalReference};
    use crate::search::SearchIndex;
    use std::fs;

    pub(super) fn config(memory_budget_bytes: usize) -> RuntimeConfig {
        RuntimeConfig {
            worker_count: 1,
            input_batch_byte_target: 128,
            memory_budget_bytes,

            max_mate_gap: crate::mapper::policy::DEFAULT_MAX_MATE_GAP,
        }
    }

    fn random_bases(mut state: u64) -> impl FnMut(usize) -> Vec<u8> {
        move |n| {
            (0..n)
                .map(|_| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                    b"ACGT"[(state >> 62) as usize]
                })
                .collect()
        }
    }

    fn reverse_complement(bases: &[u8]) -> Vec<u8> {
        let complement = |b: &u8| b"TGCA"[b"ACGT".iter().position(|x| x == b).unwrap()];
        bases.iter().rev().map(complement).collect()
    }

    /// Maps DNA pairs against one contig.
    struct Pairs {
        dir: tempfile::TempDir,
        reference: CanonicalReference,
        index: SearchIndex,
    }

    impl Pairs {
        fn new(genome: &[u8]) -> Self {
            let dir = tempfile::tempdir().unwrap();
            let fasta = dir.path().join("reference.fa");
            let artifact = dir.path().join("reference.ref");
            fs::write(&fasta, [b">chr1\n", genome, b"\n"].concat()).unwrap();
            prepare_reference(&fasta, &artifact).unwrap();
            let reference = CanonicalReference::open(&artifact).unwrap();
            let space = crate::search::SearchSpace::Dna;
            let index = SearchIndex::open(&artifact, space, &reference).unwrap();
            Self {
                dir,
                reference,
                index,
            }
        }

        /// The record, and the peak of the memory that has to be free again.
        fn run(
            &self,
            r1: &[u8],
            r2: &[u8],
            budget: usize,
        ) -> Result<(FragmentRecord, usize), RuntimeError> {
            let [r1, r2] = [(r1, "r1.fq"), (r2, "r2.fq")].map(|(bases, name)| {
                let path = self.dir.path().join(name);
                let quality = vec![b'I'; bases.len()];
                fs::write(&path, [b"@f\n", bases, b"\n+\n", &quality, b"\n"].concat()).unwrap();
                path
            });
            let source = FastqInput::paired(r1, r2);
            let context = MapperRunContext {
                interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
                mode: AnalysisMode::Dna,
                reference: &self.reference,
                index: std::slice::from_ref(&self.index),
            };
            let mut runtime = config(budget);
            runtime.input_batch_byte_target = 4096;
            let mut records = Vec::new();
            let stats = run_captured_records(vec![source], context, runtime, |record| {
                records.push(record.into_record());
                Ok::<(), String>(())
            })?;
            assert_eq!(stats.memory.current_bytes, 0);
            assert!(stats.memory.peak_bytes <= stats.memory.limit_bytes);
            Ok((records.remove(0), stats.memory.peak_bytes))
        }
    }

    #[test]
    fn reporting_information_floor_rejects_uninformative_reads_in_all_modes() {
        use crate::fragment_record::MappingState;
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("reference.fa");
        let artifact = dir.path().join("reference.ref");
        let reads = dir.path().join("reads.fq");
        let informative = "GTAGTTCACTAGCGGATCCTGTCGCAGTACGTTGCTACGATGCCA";
        // A fully retained read cannot identify a conversion in the
        // non-directional assay. Give it a non-CpG conversion as well.
        let converted = informative.replacen("CA", "TA", 1);
        fs::write(&fasta, format!(">chr1\nCCCCNNACGTACGTNN{informative}\n")).unwrap();
        fs::write(
            &reads,
            format!(
                "@short\nACGTACGT\n+\n!!!!!!!!\n@informative\n{informative}\n+\n{0}\n@converted\n{converted}\n+\n{0}\n",
                "I".repeat(informative.len())
            ),
        )
        .unwrap();
        prepare_reference(&fasta, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let indexes: Vec<_> = crate::search::SearchSpace::ALL
            .into_iter()
            .map(|space| SearchIndex::open(&artifact, space, &reference).unwrap())
            .collect();
        for mode in [
            AnalysisMode::Dna,
            AnalysisMode::Meth,
            AnalysisMode::MethDirectional,
            AnalysisMode::MethPbat,
        ] {
            let context = MapperRunContext {
                interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
                mode,
                reference: &reference,
                index: &indexes,
            };
            let runtime = config(16 * 1024 * 1024);
            let mut records = Vec::new();
            run_captured_records(
                vec![FastqInput::single(reads.clone())],
                context,
                runtime,
                |record| {
                    records.push(record.into_record());
                    Ok::<(), String>(())
                },
            )
            .unwrap();
            assert_eq!(records[0].qname, b"short");
            assert_eq!(records[0].r1.sequence, b"ACGTACGT");
            assert_eq!(records[0].r1.quality, b"!!!!!!!!");
            assert_eq!(records[0].state(), MappingState::Unmapped);
            assert!(!records[0].search_limited);
            assert_eq!(records[1].qname, b"informative");
            if mode == AnalysisMode::Meth {
                assert_eq!(records[1].state(), MappingState::Unmapped);
                assert_eq!(records[2].state(), MappingState::Mapped);
            } else {
                assert_eq!(records[1].state(), MappingState::Mapped);
            }
        }
    }

    #[test]
    fn completed_semantic_is_stable_across_memory_budgets() {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("reference.fa");
        let artifact = dir.path().join("reference.ref");
        let reads = dir.path().join("reads.fq");
        fs::write(&fasta, b">chr1\nCCAACACCAACCCC\n").unwrap();
        prepare_reference(&fasta, &artifact).unwrap();
        fs::write(&reads, b"@fragment\nAACACCAA\n+\nIIIIIIII\n").unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let index =
            SearchIndex::open(&artifact, crate::search::SearchSpace::Dna, &reference).unwrap();
        let context = MapperRunContext {
            interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
            mode: AnalysisMode::Dna,
            reference: &reference,
            index: std::slice::from_ref(&index),
        };
        let source = || FastqInput::single(reads.clone());

        let mut small = Vec::new();
        let small_stats =
            run_captured_records(vec![source()], context, config(2 * 1024 * 1024), |record| {
                small.push(record.into_record());
                Ok::<(), String>(())
            })
            .unwrap();
        let mut large = Vec::new();
        let mut large_config = config(16 * 1024 * 1024);
        large_config.worker_count = 2;
        large_config.input_batch_byte_target = 256;
        let large_stats = run_captured_records(vec![source()], context, large_config, |record| {
            large.push(record.into_record());
            Ok::<(), String>(())
        })
        .unwrap();

        assert_eq!(small, large);
        for (memory, workers) in [(2_usize << 20, 8), (8_usize << 30, 1), (16_usize << 30, 1)] {
            let mut records = Vec::new();
            let mut runtime = config(memory);
            runtime.worker_count = workers;
            let stats = run_captured_records(vec![source()], context, runtime, |record| {
                records.push(record.into_record());
                Ok::<(), String>(())
            })
            .unwrap();
            assert_eq!(small, records);
            assert_eq!(stats.memory.current_bytes, 0);
        }
        assert_eq!(small_stats.memory.current_bytes, 0);
        assert_eq!(large_stats.memory.current_bytes, 0);
        assert!(small_stats.memory.peak_bytes <= small_stats.memory.limit_bytes);
        assert!(large_stats.memory.peak_bytes <= large_stats.memory.limit_bytes);
    }

    #[test]
    fn a_questioned_overlap_competes_with_the_separated_mates() {
        let mut random = random_bases(70);
        // The inner ends of two separated mates are copies of one repeat.
        let repeat = random(30);
        let genome = [
            random(400),
            repeat.clone(),
            random(150),
            repeat.clone(),
            random(400),
        ]
        .concat();
        let pairs = Pairs::new(&genome);
        let run = |r1: &[u8], r2: &[u8], budget| pairs.run(r1, r2, budget);
        let budget = 16 << 20;

        // R1 ends in the first copy and R2 in the second.
        let r1 = &genome[350..430];
        let r2 = reverse_complement(&genome[580..660]);
        let (record, peak) = run(r1, &r2, budget).unwrap();
        assert_eq!(record.physical.fragment_length, None);
        assert_eq!(record.sources.len(), 1);
        assert_eq!(record.sources[0].reference_range(), 350..660);

        // The second search is charged with the first one still held.
        // A budget without room for both beside the scheduler's reserve fails.
        // The fixed input partition also covers parser growth and replay.
        let enough = peak * 4 / 3 + super::SCHEDULER_BYTES + (64 << 10);
        assert_eq!(run(r1, &r2, enough).unwrap().0, record);
        assert!(run(r1, &r2, peak - 1).is_err());

        // Both geometries fit the budget, even with three substitutions.
        let mut r1 = genome[700..780].to_vec();
        for i in [5, 20, 35] {
            r1[i] = reverse_complement(&r1[i..=i])[0];
        }
        let r2 = reverse_complement(&genome[740..820]);
        let (record, _) = run(&r1, &r2, budget).unwrap();
        assert_eq!(record.sources[0].reference_range(), 700..820);
        assert_eq!(record.physical.fragment_length, Some(120));
        assert!(!record.search_limited);

        // A retained ambiguity is also tested against both geometries.
        r1[50] = b'N';
        let (record, _) = run(&r1, &r2, budget).unwrap();
        assert_eq!(record.sources[0].reference_range(), 700..820);
        assert_eq!(record.physical.fragment_length, Some(120));
        assert!(!record.search_limited);
    }

    fn has_seed(index: &SearchIndex, bases: &[u8]) -> bool {
        use crate::search::meth::{for_each_key, symbol};
        let mut found = false;
        let symbols: Vec<_> = bases.iter().map(|&b| symbol(index.space(), b)).collect();
        for_each_key(index.space(), &symbols, symbols.len(), |key| {
            let bits = key.permuted;
            found |= !index
                .isolate_tag_range(index.bucket_range(bits), index.tag(bits))
                .is_empty();
        });
        found
    }

    #[test]
    fn copies_of_a_rescued_mate_in_one_corridor_are_not_confident() {
        const MATE_WORD: usize = 8;
        let mut random = random_bases(71);
        let filler = random(1_100_000);
        let mate = random(35);
        let r1 = random(90);
        for copies in [1, 2, 3, 6] {
            let mut genome = [&filler[..], &r1].concat();
            for _ in 0..copies {
                genome.extend(random(150));
                genome.extend(&mate);
            }
            genome.extend(random(100));
            let pairs = Pairs::new(&genome);
            let with_errors = |bases: &[u8], distance: usize| {
                let mut bases = bases.to_vec();
                for i in (distance - 1..bases.len()).step_by(distance) {
                    bases[i] = reverse_complement(&bases[i..=i])[0];
                }
                bases
            };
            let mut read = with_errors(&r1, 15);
            let r2 = with_errors(&mate, MATE_WORD + 1);
            // Neither orientation of the original read pair has a place
            // to start. Even this small reference must not be scanned.
            for seq in [&read, &r2] {
                assert!(!has_seed(&pairs.index, seq));
                assert!(!has_seed(&pairs.index, &reverse_complement(seq)));
            }
            let (unsupported, _) = pairs
                .run(&read, &reverse_complement(&r2), 64 << 20)
                .unwrap();
            assert_eq!(
                unsupported.state(),
                crate::fragment_record::MappingState::Unmapped
            );
            assert!(unsupported.sources.is_empty());
            // Restore only the beginning of R1. R2 must still be found
            // through the indexed partner and compete against every copy.
            read[..45].copy_from_slice(&r1[..45]);
            assert!(has_seed(&pairs.index, &read));
            let (record, _) = pairs
                .run(&read, &reverse_complement(&r2), 64 << 20)
                .unwrap();
            let start = (filler.len() + 90 + 150) as u64;
            let source = &record.sources[0];
            let range = source.reference_range();
            assert_eq!(range.start, filler.len() as u64);
            let mapq = source.mapq;
            if copies == 1 {
                assert!(range.end >= start + 30);
                assert!(mapq >= 20);
            } else {
                assert_eq!(range.end, filler.len() as u64 + 89);
                assert!(source
                    .mate_alignments(crate::input::ReadRole::R2)
                    .next()
                    .is_none());
                assert!(record.equal_best_distinct_identity);
                assert_eq!(mapq, 0);
            }
        }
    }

    #[test]
    fn small_and_medium_reads_release_their_managed_memory() {
        for (label, reference_bases, read_bases) in [
            ("small", "CCAACACCAACCCC", "AACACCAA"),
            (
                "medium",
                "TTGACCGTACGATTCGATGCTACCGTATGCAACCTG",
                "ACCGTACGATTCGATGCTACCGTA",
            ),
        ] {
            let dir = tempfile::tempdir().unwrap();
            let fasta = dir.path().join(format!("{label}.fa"));
            let artifact = dir.path().join(format!("{label}.ref"));
            let reads = dir.path().join(format!("{label}.fq"));
            fs::write(&fasta, format!(">chr1\n{reference_bases}\n")).unwrap();
            prepare_reference(&fasta, &artifact).unwrap();
            fs::write(
                &reads,
                format!(
                    "@fragment\n{read_bases}\n+\n{}\n",
                    "I".repeat(read_bases.len())
                ),
            )
            .unwrap();
            let reference = CanonicalReference::open(&artifact).unwrap();
            let index =
                SearchIndex::open(&artifact, crate::search::SearchSpace::Dna, &reference).unwrap();
            let context = MapperRunContext {
                interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
                mode: AnalysisMode::Dna,
                reference: &reference,
                index: std::slice::from_ref(&index),
            };
            let source = FastqInput::single(reads);
            let stats =
                run_captured_records(vec![source], context, config(16 * 1024 * 1024), |_| {
                    Ok::<(), String>(())
                })
                .unwrap();
            assert!(stats.memory.peak_bytes > 0, "{label}");
            assert!(
                stats.memory.peak_bytes <= stats.memory.limit_bytes,
                "{label}"
            );
            assert_eq!(stats.memory.current_bytes, 0, "{label}");
        }
    }

    #[test]
    fn record_admission_failure_is_explicit() {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("reference.fa");
        let artifact = dir.path().join("reference.ref");
        let reads = dir.path().join("reads.fq");
        fs::write(&fasta, b">chr1\nCCAACACCAACCCC\n").unwrap();
        prepare_reference(&fasta, &artifact).unwrap();
        fs::write(&reads, b"@fragment\nAACACCAA\n+\nIIIIIIII\n").unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let index =
            SearchIndex::open(&artifact, crate::search::SearchSpace::Dna, &reference).unwrap();
        let context = MapperRunContext {
            interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
            mode: AnalysisMode::Dna,
            reference: &reference,
            index: std::slice::from_ref(&index),
        };
        let source = FastqInput::single(reads);
        let error = run_captured_records(vec![source], context, config(320 * 1024), |_| {
            Ok::<(), String>(())
        })
        .unwrap_err();
        assert!(matches!(
            error,
            RuntimeError::MemoryRequestTooLarge { .. } | RuntimeError::Configuration(_)
        ));
    }

    #[test]
    fn a_sink_error_stops_workers_and_a_backpressured_input() {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("reference.fa");
        let artifact = dir.path().join("reference.ref");
        let reads = dir.path().join("reads.fq");
        fs::write(&fasta, b">chr1\nCCAACACCAACCCC\n").unwrap();
        prepare_reference(&fasta, &artifact).unwrap();
        fs::write(&reads, b"@fragment\nAACACCAA\n+\nIIIIIIII\n".repeat(128)).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let index =
            SearchIndex::open(&artifact, crate::search::SearchSpace::Dna, &reference).unwrap();
        let context = MapperRunContext {
            interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
            mode: AnalysisMode::Dna,
            reference: &reference,
            index: std::slice::from_ref(&index),
        };
        for worker_count in [1, 4] {
            let mut runtime = config(64 << 20);
            runtime.input_batch_byte_target = 1;
            runtime.worker_count = worker_count;
            let source = FastqInput::single(reads.clone());
            let mut emitted = 0;
            let error = run_captured_records(vec![source], context, runtime, |_| {
                emitted += 1;
                if emitted == 3 {
                    return Err("write failed".to_owned());
                }
                Ok(())
            })
            .unwrap_err();
            assert!(matches!(error, RuntimeError::Sink(message) if message == "write failed"));
            assert_eq!(emitted, 3);
        }
    }

    #[test]
    fn sink_panic_wakes_a_full_window() {
        if super::thread::available_parallelism().map_or(1, usize::from) < 2 {
            return;
        }
        let window = super::ChunkWindow::new(1);
        let stop = super::AtomicBool::new(false);
        let memory = super::Capacity::new(64 << 20).unwrap();
        let pairs = Pairs::new(b"CCAACACCAACCCC");
        let workers = super::MappingWorkers {
            context: MapperRunContext {
                interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
                mode: AnalysisMode::Dna,
                reference: &pairs.reference,
                index: std::slice::from_ref(&pairs.index),
            },
            config: config(64 << 20),
            capacity: memory,
            mapper_stats: None,
            cancelled: &stop,
        };
        let panic = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            super::thread::scope(|scope| {
                let _stop = super::StopWorkers {
                    window: &window,
                    workers: &workers,
                };
                let (entered, ready) = super::channel::bounded(0);
                let (waiting_window, stopped) = (&window, &stop);
                scope.spawn(move || {
                    entered.send(()).unwrap();
                    assert!(!waiting_window.wait(1, false, stopped));
                });
                ready.recv().unwrap();
                panic!("sink panic");
            });
        }));
        assert!(panic.is_err());
        assert!(stop.load(super::Ordering::Acquire));
    }

    #[test]
    fn parse_failure_is_ordered_after_the_valid_prefix_and_earlier_sink_failure() {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("reference.fa");
        let artifact = dir.path().join("reference.ref");
        let reads = dir.path().join("reads.fq");
        fs::write(&fasta, b">chr1\nCCAACACCAACCCC\n").unwrap();
        prepare_reference(&fasta, &artifact).unwrap();
        let mut input = b"@fragment\nAACACCAA\n+\nIIIIIIII\n".repeat(16);
        input.extend_from_slice(b"@broken\nAACACCAA\n+\nII\n");
        fs::write(&reads, input).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let index =
            SearchIndex::open(&artifact, crate::search::SearchSpace::Dna, &reference).unwrap();
        let context = MapperRunContext {
            interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
            mode: AnalysisMode::Dna,
            reference: &reference,
            index: std::slice::from_ref(&index),
        };
        for worker_count in [1, 4] {
            let mut runtime = config(64 << 20);
            // Multiple chunks, with valid records in the malformed chunk too.
            runtime.input_batch_byte_target = 272;
            runtime.worker_count = worker_count;
            let source = || FastqInput::single(reads.clone());
            let mut ordinals = Vec::new();
            let error = run_captured_records(vec![source()], context, runtime, |record| {
                ordinals.push(record.as_record().ordinal);
                Ok(())
            })
            .unwrap_err();
            assert!(
                matches!(error, RuntimeError::Input(_)),
                "{worker_count}: {error}"
            );
            assert_eq!(ordinals, (0..16).collect::<Vec<_>>());
            let error = run_captured_records(vec![source()], context, runtime, |record| {
                if record.as_record().ordinal == 3 {
                    Err("sink failed earlier".into())
                } else {
                    Ok(())
                }
            })
            .unwrap_err();
            assert!(matches!(error, RuntimeError::Sink(_)));
        }
    }

    #[test]
    fn parallel_mapping_preserves_fragment_records() {
        let dir = tempfile::tempdir().unwrap();
        let artifact = dir.path().join("reference.ref");
        let fasta = dir.path().join("reference.fa");
        let mut random = random_bases(778);
        let left = String::from_utf8(random(60)).unwrap();
        let right = String::from_utf8(random(60)).unwrap();
        let split = format!("{left}{right}");
        fs::write(
            &fasta,
            format!(">one\nCCAACACCCCCCTTGCGCTGA\n>repeat\nACGTACACGT\n>query-only\nCCCCCCCCCC\n>split-left\nTGGACCGGTATGTATTTACTAAACTAATCTC\n>split-right\nGATTACCATTCGAGCTCAATTTCAGTATA\n>left\n{left}\n>right\n{right}\n"),
        ).unwrap();
        prepare_reference(&fasta, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let indexes: Vec<_> = crate::search::SearchSpace::ALL
            .into_iter()
            .map(|space| SearchIndex::open(&artifact, space, &reference).unwrap())
            .collect();
        let dna = indexes
            .iter()
            .find(|idx| idx.space() == crate::search::SearchSpace::Dna)
            .unwrap();
        for piece in [&left, &right] {
            assert!(has_seed(dna, piece.as_bytes()));
        }
        let r1 = dir.path().join("r1.fq");
        let r2 = dir.path().join("r2.fq");
        let mut first = String::new();
        let mut second = String::new();
        // Put repeat-heavy work first and cheap records behind it, across chunks.
        for (ordinal, sequence) in [
            "ACGTAC",
            "NNNNNN",
            "AACACC",
            "TGCGAG",
            "AACACC",
            "CTTGCG",
            "ACGTAC",
            "AACACC",
            "TACTGA",
            "NNNNNN",
            "TGCGAG",
            "AACACC",
            "CCCCCCCCCC",
            "G",
            "TGGACCGGTATGTATGATTACCATTCGAGC",
            &left,
            "G",
            &split,
        ]
        .iter()
        .enumerate()
        {
            first.push_str(&format!(
                "@fragment{ordinal}/1\n{sequence}\n+\n{}\n",
                "I".repeat(sequence.len())
            ));
            let mate = if matches!(ordinal, 12 | 15) {
                "C".to_owned()
            } else if ordinal == 13 {
                "GGGGGGGGGG".to_owned()
            } else if ordinal == 16 {
                String::from_utf8(reverse_complement(right.as_bytes())).unwrap()
            } else if ordinal % 4 == 3 {
                "AACACC".to_owned()
            } else {
                sequence
                    .bytes()
                    .rev()
                    .map(crate::output::complement_base)
                    .map(char::from)
                    .collect::<String>()
            };
            if (12..15).contains(&ordinal) {
                for bases in [sequence.as_bytes(), mate.as_bytes()] {
                    assert!(!has_seed(dna, bases));
                    assert!(!has_seed(dna, &reverse_complement(bases)));
                }
            }
            second.push_str(&format!(
                "@fragment{ordinal}/2\n{mate}\n+\n{}\n",
                "I".repeat(mate.len())
            ));
        }
        fs::write(&r1, first).unwrap();
        fs::write(&r2, second).unwrap();
        // Exercise multiple input batches and work items in each route family.
        for (mode, paired) in [
            (AnalysisMode::Dna, false),
            (AnalysisMode::Dna, true),
            (AnalysisMode::Meth, true),
            (AnalysisMode::MethDirectional, true),
            (AnalysisMode::MethPbat, true),
        ] {
            let context = MapperRunContext {
                interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
                mode,
                reference: &reference,
                index: &indexes,
            };
            let mut expected = None;
            for (memory, workers, batch) in [
                (4 << 20, 1, 1),
                (4 << 20, 8, 4096),
                (32 << 20, 2, 128),
                (32 << 20, 8, 128),
            ] {
                let mut runtime = config(memory);

                runtime.worker_count = workers;

                runtime.input_batch_byte_target = batch;
                let source = if paired {
                    FastqInput::paired(r1.clone(), r2.clone())
                } else {
                    FastqInput::single(r1.clone())
                };
                let mut records = Vec::new();
                let stats = run_captured_records(vec![source], context, runtime, |record| {
                    records.push(record.into_record());
                    Ok::<(), String>(())
                })
                .unwrap();
                assert_eq!(records.len(), 18);
                if mode == AnalysisMode::Dna {
                    use crate::fragment_record::MappingState;
                    // Original tiny or mosaic inputs have no index support.
                    for record in &records[12..15] {
                        assert_eq!(record.state(), MappingState::Unmapped);
                        assert!(record.sources.is_empty());
                    }
                    if paired {
                        for (record, id) in records[15..17].iter().zip([5, 6]) {
                            assert_eq!(record.state(), MappingState::Mapped);
                            assert_eq!(record.sources.len(), 1);
                            assert_eq!(record.sources[0].contig_id, id);
                            assert!(matches!(
                                record.molecule_key(
                                    crate::fragment_record::MoleculeGroupingPolicy::None
                                ),
                                crate::fragment_record::MoleculeKeyDerivability::Unavailable(_)
                            ));
                        }
                    }
                    assert_eq!(records[17].state(), MappingState::Mapped);
                    assert_eq!(records[17].sources.len(), 2);
                    assert_eq!(records[17].sources[0].contig_id, 5);
                    assert_eq!(records[17].sources[1].contig_id, 6);
                }
                assert_eq!(stats.memory.current_bytes, 0);
                assert!(stats.memory.peak_bytes <= memory);
                assert!(records
                    .iter()
                    .enumerate()
                    .all(|(ordinal, record)| record.ordinal == ordinal as u64));
                if let Some(expected) = &expected {
                    assert_eq!(
                        &records, expected,
                        "{mode:?} paired={paired} workers={workers} batch={batch}"
                    );
                } else {
                    expected = Some(records);
                }
            }
        }
    }

    #[test]
    fn long_queries_must_fit_before_interpretation_or_search() {
        let pairs = Pairs::new(&random_bases(752)(512));
        let paths = ["r1", "r2"].map(|name| pairs.dir.path().join(name));
        for path in &paths {
            std::fs::write(
                path,
                format!("@long\n{}\n+\n{}\n", "A".repeat(65536), "I".repeat(65536)),
            )
            .unwrap();
        }
        for input in [
            FastqInput::single(&paths[0]),
            FastqInput::paired(&paths[0], &paths[1]),
        ] {
            let batch = super::InputReader::new(vec![input], 1 << 20)
                .unwrap()
                .next_batch()
                .unwrap()
                .unwrap();
            // Enough for the fixed worker, overlap scratch and raw bytes,
            // but not the query's two raw offsets per physical column.
            let memory = super::Capacity::new(2 << 20).unwrap();
            let workers = super::MappingWorkers {
                context: MapperRunContext {
                    interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
                    mode: AnalysisMode::Dna,
                    reference: &pairs.reference,
                    index: std::slice::from_ref(&pairs.index),
                },
                config: config(memory.limit_bytes()),
                capacity: memory,
                mapper_stats: None,
                cancelled: &super::AtomicBool::new(false),
            };
            let mut scratch = super::WorkerScratch::default();
            let err = workers
                .map_batch(&batch, &mut scratch, |_| panic!("unadmitted projection"))
                .unwrap_err();
            assert!(matches!(err, RuntimeError::MemoryRequestTooLarge { .. }));
            assert_eq!(scratch.peak, 0);
        }
    }

    #[test]
    fn ordinary_batches_reuse_their_workspace_and_borrow_the_input() {
        let genome = random_bases(77)(512);
        let pairs = Pairs::new(&genome);
        let reads = ["r1", "r2"].map(|name| pairs.dir.path().join(name));
        let mate = reverse_complement(&genome[120..220]);
        for (path, bases) in reads.iter().zip([&genome[60..160], &mate]) {
            let record = [b"@f\n".as_slice(), bases, b"\n+\n", &[b'I'; 100], b"\n"].concat();
            fs::write(path, record.repeat(32)).unwrap();
        }
        let source = FastqInput::paired(&reads[0], &reads[1]);
        let one = super::InputReader::new(vec![source.clone()], 1)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap()
            .owned_bytes();
        let memory = super::Capacity::new(32 << 20).unwrap();
        let stop = std::sync::Arc::new(super::AtomicBool::new(false));
        let mut reader = super::InputReader::with_limits(
            vec![source],
            16 * one,
            memory.limit_bytes(),
            0,
            stop.clone(),
        )
        .unwrap();
        let workers = super::MappingWorkers {
            context: MapperRunContext {
                interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
                mode: AnalysisMode::Dna,
                reference: &pairs.reference,
                index: std::slice::from_ref(&pairs.index),
            },
            config: RuntimeConfig {
                input_batch_byte_target: 16 * one,
                ..config(memory.limit_bytes())
            },
            capacity: memory,
            mapper_stats: None,
            cancelled: &stop,
        };
        let mut batch = super::InputBatch::default();
        let mut scratch = super::WorkerScratch::default();
        let mut arena = None;
        let mut peak = None;
        for round in 0..2 {
            let (refilled, error, deferred) =
                reader.refill_mapping_batch(batch, super::BatchMode::Serial);
            assert!(error.is_none() && !deferred);
            batch = refilled;
            assert_eq!(batch.len(), 16);
            let address = batch.fragment(0).unwrap().r1().sequence().as_ptr();
            assert_eq!(*arena.get_or_insert(address), address);
            let mut delivered = 0;
            workers
                .map_batch(&batch, &mut scratch, |mapped| {
                    let record = mapped.as_record();
                    let raw = batch.fragment(delivered).unwrap();
                    assert_eq!(record.ordinal, (round * 16 + delivered) as u64);
                    assert!(std::ptr::eq(record.qname, raw.r1().identity()));
                    for read in raw.reads() {
                        let view = record.raw_read(read.role()).unwrap();
                        assert!(std::ptr::eq(view.sequence, read.sequence()));
                        assert!(std::ptr::eq(view.quality, read.quality()));
                    }
                    delivered += 1;
                    Ok(())
                })
                .unwrap();
            assert_eq!(delivered, batch.len());
            assert_eq!(*peak.get_or_insert(scratch.peak), scratch.peak);
            assert!(scratch.peak <= memory.limit_bytes());
        }
    }

    #[test]
    fn ordered_slots_wrap_across_delayed_heads() {
        let window = super::ChunkWindow::new(3);
        let (tx, rx) = super::channel::unbounded();
        for id in [2, 1, 0, 5, 3, 4, 7, 8, 6] {
            tx.send(super::ChunkMessage::Mapped(
                id,
                super::ChunkResult {
                    output: Some(id),
                    error: None,
                },
            ))
            .ok()
            .unwrap();
        }
        drop(tx);
        let mut seen = Vec::new();
        super::receive_chunks(&rx, &window, &mut |id| {
            seen.push(id);
            Ok(())
        })
        .unwrap();
        assert_eq!(seen, (0..9).collect::<Vec<_>>());
    }

    #[test]
    fn delayed_head_holds_the_window_until_ordered_delivery() {
        let owner = std::sync::Arc::new(());
        let window = super::ChunkWindow::new(4);
        let (result_tx, result_rx) = super::channel::unbounded();
        // The head cannot finish until all three later results are waiting.
        for ordinal in [3, 1, 2, 0] {
            let slot = owner.clone();
            result_tx
                .send(super::ChunkMessage::Mapped(
                    ordinal,
                    super::ChunkResult {
                        output: Some((ordinal, slot)),
                        error: None,
                    },
                ))
                .ok()
                .unwrap();
        }
        drop(result_tx);
        let mut observed = Vec::new();
        super::receive_chunks(&result_rx, &window, &mut |(ordinal, _slot)| {
            assert_eq!(*window.delivered.lock().unwrap(), observed.len() as u64);
            assert_eq!(std::sync::Arc::strong_count(&owner) - 1, 4 - observed.len());
            observed.push(ordinal);
            Ok(())
        })
        .unwrap();
        assert_eq!(observed, [0, 1, 2, 3]);
        assert_eq!(*window.delivered.lock().unwrap(), 4);
        assert_eq!(std::sync::Arc::strong_count(&owner) - 1, 0);
    }

    #[test]
    fn a_stalled_first_delivery_bounds_fastq_chunk_read_ahead() {
        check_stalled_window(false);
    }

    #[test]
    fn an_ordered_write_failure_stops_a_full_mapping_window() {
        check_stalled_window(true);
    }

    fn check_stalled_window(fail_write: bool) {
        use std::io::Write;

        const WORKERS: usize = 2;
        const RECORDS: u64 = 25;
        let pairs = Pairs::new(b"CCAACACCAACCCC");
        let path = pairs.dir.path().join("reads.fq");
        fs::write(
            &path,
            b"@read\nAACACC\n+\nIIIIII\n".repeat(RECORDS as usize),
        )
        .unwrap();
        // Each identical input record occupies exactly one non-exclusive chunk.
        let mut read_only = fail_write.then(|| fs::File::open(&path).unwrap());
        let mut write_error = None;
        let source = FastqInput::single(path);
        let chunk_bytes = super::InputReader::new(vec![source.clone()], 1)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap()
            .owned_bytes();
        let config = RuntimeConfig {
            worker_count: WORKERS,
            input_batch_byte_target: chunk_bytes,
            ..config(64 << 20)
        };
        let context = MapperRunContext {
            interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
            mode: AnalysisMode::Dna,
            reference: &pairs.reference,
            index: std::slice::from_ref(&pairs.index),
        };
        let (on_wait, blocked) = super::channel::bounded(1);
        let mut input = super::open_captured_input(vec![source], config).unwrap();
        // Exercise the parallel reader even on a single CPU. Production
        // caps the worker count and disables the window on that host.
        input.config.worker_count = WORKERS;
        let mut window = super::ChunkWindow::for_workers(WORKERS).unwrap();
        window.on_wait = Some(on_wait);
        input.window = std::sync::Arc::new(window);
        let window = input.window.clone();
        let mut ordinals = Vec::new();
        let result = super::run_captured_input(
            input,
            context,
            &mut |record: crate::fragment_record::CapturedFragmentRecord| {
                if ordinals.is_empty() {
                    // Keep the head in the sink until the actual FASTQ reader tries
                    // to read another chunk. A timeout is a failure, not evidence
                    // that the reader stopped.
                    let issued = blocked
                        .recv_timeout(std::time::Duration::from_secs(10))
                        .expect("FASTQ reader did not stop at the window");
                    assert_eq!(issued, 4 * WORKERS as u64);
                    assert_eq!(*window.delivered.lock().unwrap(), 0);
                    if let Some(file) = &mut read_only {
                        let message = file.write_all(b"x").unwrap_err().to_string();
                        write_error = Some(message.clone());
                        return Err(message);
                    }
                }
                ordinals.push(record.as_record().ordinal);
                Ok(())
            },
        );
        if fail_write {
            let RuntimeError::Sink(message) = result.unwrap_err() else {
                panic!("expected the ordered write error");
            };
            assert_eq!(Some(message), write_error);
            assert!(ordinals.is_empty());
            assert_eq!(*window.delivered.lock().unwrap(), 0);
        } else {
            let stats = result.unwrap();
            assert_eq!(stats.active_worker_count, WORKERS);
            assert_eq!(ordinals, (0..RECORDS).collect::<Vec<_>>());
            assert_eq!(*window.delivered.lock().unwrap(), RECORDS);
            assert_eq!(stats.memory.current_bytes, 0);
        }
    }

    #[test]
    fn large_query_is_isolated_below_the_input_chunk_size() {
        let worker = super::Capacity::new(2 << 20).unwrap();
        let expensive_bases = 4000;
        let limit = super::parallel_query_limit(worker, AnalysisMode::Dna);
        assert!(
            limit >= 2 * 151,
            "ordinary pairs should use read-ahead: {limit}"
        );
        assert!(
            limit < expensive_bases && expensive_bases * 2 + 128 < super::CHUNK_BYTES,
            "the query should require isolation within a chunk: {limit}"
        );

        let worker = super::Capacity::new(5 << 20).unwrap();
        for mode in [
            AnalysisMode::Meth,
            AnalysisMode::MethDirectional,
            AnalysisMode::MethPbat,
        ] {
            let limit = super::parallel_query_limit(worker, mode);
            assert!(
                limit >= 2 * 151,
                "ordinary {mode:?} pairs should use read-ahead: {limit}"
            );
        }
    }

    #[test]
    fn a_drained_head_streams_once_before_issuing_the_next_batch() {
        let pairs = Pairs::new(b"CCAACACCAACCCC");
        let path = pairs.dir.path().join("mixed.fq");
        let long = "N".repeat(256);
        fs::write(
            &path,
            format!(
                "@large\n{long}\n+\n{}\n@a\nACGT\n+\nIIII\n@b\nACGT\n+\nIIII\n",
                "I".repeat(long.len())
            ),
        )
        .unwrap();
        let context = MapperRunContext {
            interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
            mode: AnalysisMode::Dna,
            reference: &pairs.reference,
            index: std::slice::from_ref(&pairs.index),
        };
        for fail in [false, true] {
            let mut input = super::open_captured_input(
                vec![FastqInput::single(&path)],
                RuntimeConfig {
                    worker_count: 2,
                    input_batch_byte_target: 64,
                    ..config(64 << 20)
                },
            )
            .unwrap();
            input
                .reader
                .sample_prefix(2, pairs.dir.path(), |_| {})
                .unwrap();
            // Force a workspace overflow also for the small second batch.
            input.worker = super::Capacity::new(1).unwrap();
            let window = input.window.clone();
            let mut seen = Vec::new();
            let result = super::run_captured_input(input, context, |record| {
                let ordinal = record.as_record().ordinal;
                if window.limit > 0 {
                    assert_eq!(*window.delivered.lock().unwrap(), ordinal);
                }
                seen.push(ordinal);
                if fail && ordinal == 1 {
                    Err("stop at second".into())
                } else {
                    Ok(())
                }
            });
            if fail {
                assert!(matches!(result, Err(RuntimeError::Sink(ref s)) if s == "stop at second"));
                assert_eq!(seen, [0, 1]);
            } else {
                result.unwrap();
                assert_eq!(seen, [0, 1, 2]);
            }
        }
    }

    #[test]
    fn a_fragment_larger_than_the_chunk_target_is_not_split() {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("reference.fa");
        let artifact = dir.path().join("reference.ref");
        let reads = dir.path().join("reads.fq");
        fs::write(&fasta, b">chr1\nC\n").unwrap();
        let bases = super::CHUNK_BYTES;
        fs::write(
            &reads,
            format!(
                "@start\nN\n+\nI\n@large\n{}\n+\n{}\n@end\nN\n+\nI\n",
                "N".repeat(bases),
                "I".repeat(bases)
            ),
        )
        .unwrap();
        prepare_reference(&fasta, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let index =
            SearchIndex::open(&artifact, crate::search::SearchSpace::Dna, &reference).unwrap();
        let context = MapperRunContext {
            interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
            mode: AnalysisMode::Dna,
            reference: &reference,
            index: std::slice::from_ref(&index),
        };
        for worker_count in [1, 4] {
            let mut runtime = config(64 << 20);
            runtime.worker_count = worker_count;
            runtime.input_batch_byte_target = super::CHUNK_BYTES;
            let mut observed = Vec::new();
            let stats = run_captured_records(
                vec![FastqInput::single(&reads)],
                context,
                runtime,
                |record| {
                    observed.push((
                        record.as_record().ordinal,
                        record.as_record().r1.sequence.len(),
                    ));
                    Ok(())
                },
            )
            .unwrap();
            assert_eq!(stats.memory.current_bytes, 0);
            assert_eq!(observed, [(0, 1), (1, bases), (2, 1)]);
        }
    }
}
