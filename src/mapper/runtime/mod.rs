//! Bounded mapping execution over the shared runtime resource layer.

use std::collections::{BTreeMap, BTreeSet};
use std::error::Error;
use std::fmt;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Condvar, Mutex};

use crossbeam_channel as channel;
use std::thread;
use std::time::Duration;

use crate::fragment::FragmentInterpreter;
use crate::fragment_record::CapturedFragmentRecord;
use crate::input::{IdentifiedInputSource, InputBatch, InputError, InputReader, InputSource};
use crate::mapper::model::AnalysisMode;
use crate::mapper::policy::SearchPolicy;
use crate::mapper::score::WholeFragmentScorePolicy;
use crate::reference::CanonicalReference;
use crate::runtime::memory::{MemoryAccount, MemoryBudget, MemoryBudgetSnapshot, MemoryError};
use crate::search::SearchIndex;

mod worker;
use worker::{DiscoveryAdmission, MappingWorkers};

pub(crate) const THREAD_STACK_BYTES: usize = 1024 * 1024;
const SCHEDULER_PROGRESS_RESERVE_BYTES: usize = 256 * 1024;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum RunStages {
    Serial,
    Pipelined,
}

impl RunStages {
    pub(crate) fn for_threads(threads: usize) -> Self {
        match threads {
            1 => Self::Serial,
            _ => Self::Pipelined,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct RuntimeConfig {
    pub stages: RunStages,
    pub worker_count: usize,
    pub input_batch_byte_target: usize,
    pub memory_budget_bytes: usize,
    pub work_queue_item_limit: usize,
    pub work_queue_byte_limit: usize,
    pub result_queue_item_limit: usize,
    pub result_queue_byte_limit: usize,

    pub score_policy: WholeFragmentScorePolicy,
    pub search_policy: SearchPolicy,
}

#[derive(Clone, Copy)]
pub(crate) struct MapperRunContext<'a> {
    pub scratch_dir: &'a std::path::Path,
    pub interpreter: FragmentInterpreter<'a>,
    pub mode: AnalysisMode,
    pub reference: &'a CanonicalReference,
    pub index: &'a [SearchIndex],
}

fn validate_run_context(context: MapperRunContext<'_>) -> Result<(), RuntimeError> {
    let expected_reference_id = context.reference.reference_id();
    let expected_digest = context.reference.reference_digest();
    for &comparison in context.mode.comparisons() {
        let space = crate::mapper::discovery::search_space(comparison);
        if !context
            .index
            .iter()
            .any(|index| index.space() == space && index.reference_digest() == expected_digest)
        {
            return Err(RuntimeError::Mapper(format!(
                "missing {space:?} index for canonical reference {expected_reference_id}"
            )));
        }
    }
    Ok(())
}

#[derive(Debug, Clone, Copy)]
struct ValidatedConfig {
    active_workers: usize,
    progress_reserve_bytes: usize,
}

fn validate_config(config: RuntimeConfig) -> Result<ValidatedConfig, RuntimeError> {
    if config.worker_count == 0 {
        return Err(RuntimeError::Configuration(
            "worker count must be greater than zero".to_owned(),
        ));
    }
    if config.input_batch_byte_target == 0 {
        return Err(RuntimeError::Configuration(
            "input batch byte target must be greater than zero".to_owned(),
        ));
    }
    if config.work_queue_item_limit == 0
        || config.work_queue_byte_limit == 0
        || config.result_queue_item_limit == 0
        || config.result_queue_byte_limit == 0
    {
        return Err(RuntimeError::Configuration(
            "runtime queue limits must be greater than zero".to_owned(),
        ));
    }
    if config.memory_budget_bytes == 0 {
        return Err(RuntimeError::Configuration(
            "memory budget must be greater than zero".to_owned(),
        ));
    }
    config
        .score_policy
        .validate()
        .map_err(|message| RuntimeError::Configuration(message.to_owned()))?;

    // sync_channel allocates every slot on construction. Account for its
    // sequence counter as well as the message before asking std to allocate.
    let queue_bytes = config
        .work_queue_item_limit
        .checked_mul(size_of::<(usize, WorkItem)>())
        .and_then(|work| {
            config
                .result_queue_item_limit
                .checked_mul(size_of::<(usize, RuntimeMessage)>())
                .and_then(|result| work.checked_add(result))
        })
        .ok_or(RuntimeError::CounterOverflow("channel storage"))?;
    let progress_reserve_bytes = SCHEDULER_PROGRESS_RESERVE_BYTES
        .checked_add(queue_bytes)
        .ok_or(RuntimeError::CounterOverflow("scheduler reservation"))?;
    if progress_reserve_bytes >= config.memory_budget_bytes {
        return Err(RuntimeError::Configuration(
            "memory budget must exceed durable sink and scheduler progress reservation".to_owned(),
        ));
    }
    let available = std::thread::available_parallelism().map_or(1, usize::from);
    let active_workers = config.worker_count.min(available);
    Ok(ValidatedConfig {
        active_workers,
        progress_reserve_bytes,
    })
}

const FRAGMENTS_PER_ITEM: usize = 8;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct RuntimeStats {
    pub(crate) memory: MemoryBudgetSnapshot,
    pub(crate) active_worker_count: usize,
}

struct BatchLease {
    batch: InputBatch,
    _work_bytes: CapacityCredit,
}

struct WorkItem {
    batch: Arc<BatchLease>,
    start: usize,
    end: usize,
    in_flight: CapacityCredit,
    queued_item: CapacityCredit,
}

pub(crate) fn run_captured_records(
    sources: Vec<IdentifiedInputSource>,
    context: MapperRunContext<'_>,
    config: RuntimeConfig,
    mut sink: impl FnMut(CapturedFragmentRecord) -> Result<(), String>,
) -> Result<RuntimeStats, RuntimeError> {
    let mut source_ids = BTreeSet::new();
    let mut inputs = Vec::with_capacity(sources.len());
    for source in sources {
        if !source_ids.insert(source.source_id()) {
            return Err(RuntimeError::Configuration(
                "duplicate source identity".to_owned(),
            ));
        }
        inputs.push(source.into_input_source());
    }
    run_mapper_inner(inputs, context, config, &mut sink)
}

fn run_mapper_inner(
    sources: Vec<InputSource>,
    context: MapperRunContext<'_>,
    config: RuntimeConfig,
    sink: &mut impl FnMut(CapturedFragmentRecord) -> Result<(), String>,
) -> Result<RuntimeStats, RuntimeError> {
    validate_run_context(context)?;
    let validated = validate_config(config)?;
    let memory = MemoryBudget::new(config.memory_budget_bytes)?;
    let work_item_gate = CapacityGate::new(config.work_queue_item_limit, "work queue item limit")?;
    let work_byte_gate = CapacityGate::new(config.work_queue_byte_limit, "work queue byte limit")?;
    let result_item_gate =
        CapacityGate::new(config.result_queue_item_limit, "result queue item limit")?;
    let result_byte_gate =
        CapacityGate::new(config.result_queue_byte_limit, "result queue byte limit")?;
    let in_flight_limit = config
        .work_queue_item_limit
        .saturating_mul(FRAGMENTS_PER_ITEM)
        .max(FRAGMENTS_PER_ITEM);
    let in_flight_gate = CapacityGate::new(in_flight_limit, "in-flight fragment limit")?;
    let cancelled = Arc::new(AtomicBool::new(false));

    let maximum_admissible_input = config
        .memory_budget_bytes
        .checked_sub(validated.progress_reserve_bytes)
        .ok_or_else(|| {
            RuntimeError::Configuration(
                "memory budget cannot preserve sink, input, and scheduler progress".to_owned(),
            )
        })?;

    let workers = MappingWorkers {
        context,
        config,
        progress_reserve_bytes: validated.progress_reserve_bytes,
        memory: &memory,
        discovery_admission: DiscoveryAdmission::new(),
        result_byte_gate: &result_byte_gate,
        result_item_gate: &result_item_gate,
        cancelled: &cancelled,
    };
    if config.stages == RunStages::Serial {
        map_input(
            sources,
            &workers,
            maximum_admissible_input,
            &cancelled,
            |fragment, scratch| {
                if let Some(mut mapped) = workers.map_record(fragment, scratch)? {
                    mapped
                        .record_memory
                        .ensure(mapped.record.as_record().owned_heap_bytes())?;
                    sink(mapped.record).map_err(RuntimeError::Sink)?;
                }
                Ok(())
            },
        )?;
        let snapshot = memory.snapshot();
        debug_assert_eq!(snapshot.current_bytes, 0);
        return Ok(RuntimeStats {
            memory: snapshot,
            active_worker_count: 1,
        });
    }
    let (work_tx, work_rx) = channel::bounded::<WorkItem>(config.work_queue_item_limit);
    let (result_tx, result_rx) = channel::bounded::<RuntimeMessage>(config.result_queue_item_limit);

    let mut delivery = OrderedDelivery::default();
    let mut first_error: Option<RuntimeError> = None;

    thread::scope(|scope| {
        let producer_result_tx = result_tx.clone();
        let producer_work_rx = work_rx.clone();
        let workers = &workers;
        let (input_memory, input_bytes, input_items, input_in_flight, input_cancelled) = (
            &memory,
            &work_byte_gate,
            &work_item_gate,
            &in_flight_gate,
            &cancelled,
        );
        // Only the input producer owns the work sender. Its exit wakes every
        // idle worker, including on a parse error or cancellation.
        let producer_handle = thread::Builder::new()
            .stack_size(THREAD_STACK_BYTES)
            .spawn_scoped(scope, move || {
                let errors = producer_result_tx;
                if let Err(error) = producer_loop(
                    sources,
                    config,
                    maximum_admissible_input,
                    validated.progress_reserve_bytes,
                    input_memory,
                    input_bytes,
                    input_items,
                    input_in_flight,
                    input_cancelled,
                    work_tx,
                    &producer_work_rx,
                    &errors,
                    workers,
                ) {
                    send_runtime_error(&errors, input_cancelled, error);
                }
            })
            .map_err(|source| RuntimeError::ThreadSpawn {
                role: "input producer",
                source,
            })?;

        let separate_workers = validated.active_workers - 1;
        let mut worker_handles = Vec::with_capacity(separate_workers);
        for _ in 0..separate_workers {
            let worker_rx = work_rx.clone();
            let worker_result_tx = result_tx.clone();
            let started = thread::Builder::new()
                .stack_size(THREAD_STACK_BYTES)
                .spawn_scoped(scope, || workers.run(worker_rx, worker_result_tx));
            match started {
                Ok(handle) => worker_handles.push(handle),
                Err(source) => {
                    cancelled.store(true, Ordering::Release);
                    drop(result_rx);
                    return Err(RuntimeError::ThreadSpawn {
                        role: "mapping worker",
                        source,
                    });
                }
            }
        }
        drop(result_tx);

        let mut handle = |message: RuntimeMessage| {
            let outcome = match message {
                RuntimeMessage::Error(error) => Err(error),
                RuntimeMessage::Mapped(envelope) if first_error.is_none() => {
                    delivery.accept(envelope, sink)
                }
                RuntimeMessage::Mapped(_) => Ok(()),
            };
            if let Err(error) = outcome {
                first_error.get_or_insert(error);
                cancelled.store(true, Ordering::Release);
            }
        };
        let mut scratch =
            crate::mapper::finalizer::FinalizerScratch::in_dir(workers.context.scratch_dir);
        let no_work = channel::never();
        let no_results = channel::never();
        let mut work = &work_rx;
        let mut results = &result_rx;
        let (mut work_open, mut results_open) = (true, true);
        while work_open || results_open {
            let item = channel::select_biased! {
                recv(results) -> message => {
                    match message {
                        Ok(message) => handle(message),
                        Err(_) => {
                            results_open = false;
                            results = &no_results;
                        }
                    }
                    continue;
                },
                recv(work) -> item => {
                    match item {
                        Ok(item) => item,
                        Err(_) => {
                            work_open = false;
                            work = &no_work;
                            continue;
                        }
                    }
                },
            };
            let WorkItem {
                batch,
                start,
                end,
                mut in_flight,
                queued_item,
            } = item;
            drop(queued_item);
            for index in start..end {
                // Only the caller can publish results. Check for them between
                // fragments, not just when an entire work group finishes.
                while let Ok(message) = results.try_recv() {
                    handle(message);
                }
                if cancelled.load(Ordering::Acquire) {
                    break;
                }
                let credit = in_flight
                    .split_off(1)
                    .expect("each group owns its fragment credits");
                match workers.map_envelope(
                    batch.batch.fragment(index).unwrap(),
                    credit,
                    &mut scratch,
                ) {
                    Ok(Some((envelope, _))) => handle(RuntimeMessage::Mapped(Box::new(envelope))),
                    Ok(None) => {}
                    Err(error) => handle(RuntimeMessage::Error(error)),
                }
            }
        }

        if producer_handle.join().is_err() && first_error.is_none() {
            first_error = Some(RuntimeError::ProducerPanic);
            cancelled.store(true, Ordering::Release);
        }
        for handle in worker_handles {
            if handle.join().is_err() && first_error.is_none() {
                first_error = Some(RuntimeError::WorkerPanic);
                cancelled.store(true, Ordering::Release);
            }
        }
        Ok(())
    })?;

    if let Some(error) = first_error {
        return Err(error);
    }

    let memory_snapshot = memory.snapshot();
    debug_assert_eq!(memory_snapshot.current_bytes, 0);
    Ok(RuntimeStats {
        memory: memory_snapshot,
        active_worker_count: validated.active_workers + 1,
    })
}

// The serial configuration uses the same admitted batches and mapper.
fn map_input(
    sources: Vec<InputSource>,
    workers: &MappingWorkers<'_>,
    maximum_admissible_input: usize,
    cancelled: &Arc<AtomicBool>,
    mut map: impl FnMut(
        crate::input::FragmentView<'_>,
        &mut crate::mapper::finalizer::FinalizerScratch,
    ) -> Result<(), RuntimeError>,
) -> Result<(), RuntimeError> {
    let mut reader = InputReader::with_memory(
        sources,
        workers.config.input_batch_byte_target,
        workers.memory.clone(),
        workers.progress_reserve_bytes,
        maximum_admissible_input,
        cancelled.clone(),
    )?;
    while !cancelled.load(Ordering::Acquire) {
        let Some(batch) = reader.next_batch()? else {
            break;
        };
        // Drop scratch before admitting another batch on this thread.
        let mut scratch =
            crate::mapper::finalizer::FinalizerScratch::in_dir(workers.context.scratch_dir);
        for fragment in batch.fragments() {
            if cancelled.load(Ordering::Acquire) {
                return Ok(());
            }
            map(fragment, &mut scratch)?;
        }
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn producer_loop(
    sources: Vec<InputSource>,
    config: RuntimeConfig,
    maximum_admissible_input: usize,
    progress_reserve_bytes: usize,
    memory: &MemoryBudget,
    work_byte_gate: &Arc<CapacityGate>,
    work_item_gate: &Arc<CapacityGate>,
    in_flight_gate: &Arc<CapacityGate>,
    cancelled: &Arc<AtomicBool>,
    work_tx: channel::Sender<WorkItem>,
    work_rx: &channel::Receiver<WorkItem>,
    result_tx: &channel::Sender<RuntimeMessage>,
    workers: &MappingWorkers<'_>,
) -> Result<(), RuntimeError> {
    let mut reader = InputReader::with_memory(
        sources,
        config.input_batch_byte_target,
        memory.clone(),
        progress_reserve_bytes,
        maximum_admissible_input,
        cancelled.clone(),
    )?;
    let mut scratch =
        crate::mapper::finalizer::FinalizerScratch::in_dir(workers.context.scratch_dir);
    while !cancelled.load(Ordering::Acquire) {
        let Some(batch) = reader.next_batch()? else {
            break;
        };
        let batch_bytes = batch.owned_bytes();
        let Some(work_bytes) = work_byte_gate.acquire(batch_bytes, true, cancelled)? else {
            break;
        };
        let batch_len = batch.len();
        let batch = Arc::new(BatchLease {
            batch,
            _work_bytes: work_bytes,
        });
        for start in (0..batch_len).step_by(FRAGMENTS_PER_ITEM) {
            let end = (start + FRAGMENTS_PER_ITEM).min(batch_len);
            // At the existing in-flight limit, consume already-admitted work
            // rather than leaving this thread idle. The caller drains results.
            let in_flight = loop {
                if cancelled.load(Ordering::Acquire) {
                    return Ok(());
                }
                if let Some(credit) = in_flight_gate.try_acquire(end - start)? {
                    break credit;
                }
                if let Ok(item) = work_rx.try_recv() {
                    workers.process_item(item, result_tx, &mut scratch)?;
                } else if let Some(credit) =
                    in_flight_gate.acquire(end - start, false, cancelled)?
                {
                    break credit;
                } else {
                    return Ok(());
                }
            };
            let Some(queued_item) = work_item_gate.acquire(1, false, cancelled)? else {
                return Ok(());
            };
            let item = WorkItem {
                batch: batch.clone(),
                start,
                end,
                in_flight,
                queued_item,
            };
            if work_tx.send(item).is_err() {
                return Ok(());
            }
        }
    }
    drop(work_tx);
    // EOF also frees the reader to help with the last batch.
    while !cancelled.load(Ordering::Acquire) {
        let Ok(item) = work_rx.recv() else {
            break;
        };
        workers.process_item(item, result_tx, &mut scratch)?;
    }
    Ok(())
}

struct ResultEnvelope {
    record: CapturedFragmentRecord,
    _record_memory: MemoryAccount,
    _in_flight: CapacityCredit,
    queued_bytes: Option<CapacityCredit>,
    queued_item: Option<CapacityCredit>,
}

enum RuntimeMessage {
    Mapped(Box<ResultEnvelope>),
    Error(RuntimeError),
}

#[derive(Default)]
struct OrderedDelivery {
    reorder: BTreeMap<u64, Box<ResultEnvelope>>,
    next_ordinal: u64,
}

impl OrderedDelivery {
    fn accept(
        &mut self,
        mut envelope: Box<ResultEnvelope>,
        sink: &mut impl FnMut(CapturedFragmentRecord) -> Result<(), String>,
    ) -> Result<(), RuntimeError> {
        // Channel credit ends at receipt. Keep the fragment's memory and
        // in-flight credit until delivery, including during reordering.
        drop(envelope.queued_item.take());
        drop(envelope.queued_bytes.take());
        let ordinal = envelope.record.as_record().global_ordinal;
        if ordinal != self.next_ordinal {
            self.reorder.insert(ordinal, envelope);
            return Ok(());
        }
        loop {
            sink(envelope.record).map_err(RuntimeError::Sink)?;
            self.next_ordinal += 1;
            let Some(next) = self.reorder.remove(&self.next_ordinal) else {
                return Ok(());
            };
            envelope = next;
        }
    }
}

fn send_runtime_error<E>(
    result_tx: &channel::Sender<RuntimeMessage>,
    cancelled: &AtomicBool,
    error: E,
) where
    E: Into<RuntimeError>,
{
    cancelled.store(true, Ordering::Release);
    let _ = result_tx.send(RuntimeMessage::Error(error.into()));
}

const CANCEL_POLL: Duration = Duration::from_millis(10);

struct CapacityGate {
    limit: usize,
    current: Mutex<usize>,
    changed: Condvar,
}

impl CapacityGate {
    fn new(limit: usize, label: &'static str) -> Result<Arc<Self>, RuntimeError> {
        if limit == 0 {
            return Err(RuntimeError::Configuration(format!(
                "{label} must be greater than zero"
            )));
        }
        Ok(Arc::new(Self {
            limit,
            current: Mutex::new(0),
            changed: Condvar::new(),
        }))
    }

    fn acquire(
        self: &Arc<Self>,
        units: usize,
        allow_single_oversize: bool,
        cancelled: &AtomicBool,
    ) -> Result<Option<CapacityCredit>, RuntimeError> {
        if units == 0 {
            return Ok(Some(CapacityCredit {
                gate: self.clone(),
                units: 0,
            }));
        }
        if units > self.limit && !allow_single_oversize {
            return Ok(None);
        }
        let mut state = self.current.lock().expect("capacity gate mutex poisoned");
        loop {
            if cancelled.load(Ordering::Acquire) {
                return Ok(None);
            }
            if Self::admissible(*state, self.limit, units, allow_single_oversize) {
                return Self::take(self, state, units).map(Some);
            }
            let (next, _) = self
                .changed
                .wait_timeout(state, CANCEL_POLL)
                .expect("capacity gate mutex poisoned");
            state = next;
        }
    }

    fn try_acquire(self: &Arc<Self>, units: usize) -> Result<Option<CapacityCredit>, RuntimeError> {
        let state = self.current.lock().expect("capacity gate mutex poisoned");
        if Self::admissible(*state, self.limit, units, false) {
            return Self::take(self, state, units).map(Some);
        }
        Ok(None)
    }

    fn admissible(current: usize, limit: usize, units: usize, allow_single_oversize: bool) -> bool {
        if units > limit {
            allow_single_oversize && current == 0
        } else {
            current
                .checked_add(units)
                .is_some_and(|value| value <= limit)
        }
    }

    fn take(
        this: &Arc<Self>,
        mut state: std::sync::MutexGuard<'_, usize>,
        units: usize,
    ) -> Result<CapacityCredit, RuntimeError> {
        *state = state
            .checked_add(units)
            .ok_or(RuntimeError::CounterOverflow("queue capacity"))?;
        Ok(CapacityCredit {
            gate: this.clone(),
            units,
        })
    }

    fn release(&self, units: usize) {
        if units == 0 {
            return;
        }
        let mut state = self.current.lock().expect("capacity gate mutex poisoned");
        debug_assert!(*state >= units);
        *state -= units;
        self.changed.notify_all();
    }
}

struct CapacityCredit {
    gate: Arc<CapacityGate>,
    units: usize,
}

impl CapacityCredit {
    fn split_off(&mut self, units: usize) -> Option<Self> {
        if units > self.units {
            return None;
        }
        self.units -= units;
        Some(Self {
            gate: self.gate.clone(),
            units,
        })
    }
}

impl Drop for CapacityCredit {
    fn drop(&mut self) {
        self.gate.release(self.units);
    }
}
#[derive(Debug)]
pub(crate) enum RuntimeError {
    Configuration(String),
    Input(InputError),
    Mapper(String),
    Sink(String),
    MemoryRequestTooLarge {
        requested_bytes: usize,
        reserved_progress_bytes: usize,
        limit_bytes: usize,
    },
    FragmentMemoryUnavailable {
        component: &'static str,
        requested_bytes: usize,
        reserved_progress_bytes: usize,
        current_bytes: usize,
        limit_bytes: usize,
    },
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
    ProducerPanic,
    Cancelled,
}

impl fmt::Display for RuntimeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Configuration(message) => write!(f, "invalid runtime configuration: {message}"),
            Self::Input(error) => write!(f, "input error: {error}"),
            Self::Mapper(message) => write!(f, "mapper error: {message}"),
            Self::Sink(message) => write!(f, "FragmentRecord sink error: {message}"),
            Self::MemoryRequestTooLarge {
                requested_bytes,
                reserved_progress_bytes,
                limit_bytes,
            } => write!(
                f,
                "memory request of {requested_bytes} bytes with {reserved_progress_bytes} bytes reserved for progress exceeds the {limit_bytes}-byte budget"
            ),
            Self::FragmentMemoryUnavailable {
                component,
                requested_bytes,
                reserved_progress_bytes,
                current_bytes,
                limit_bytes,
            } => write!(
                f,
                "fragment {component} requires {requested_bytes} additional accounted bytes while {current_bytes} bytes are live and {reserved_progress_bytes} bytes are reserved for runtime progress under the {limit_bytes}-byte budget"
            ),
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
            Self::ProducerPanic => write!(f, "input producer panicked"),
            Self::Cancelled => write!(f, "runtime operation cancelled"),
        }
    }
}

impl Error for RuntimeError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            Self::Input(error) => Some(error),
            Self::ThreadSpawn { source, .. } => Some(source),
            _ => None,
        }
    }
}

impl From<InputError> for RuntimeError {
    fn from(value: InputError) -> Self {
        match value {
            InputError::Memory(error) => error.into(),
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

impl RuntimeError {
    fn memory_at(value: MemoryError, component: &'static str) -> Self {
        match value {
            MemoryError::Configuration(message) => Self::Configuration(message),
            MemoryError::MemoryRequestTooLarge {
                requested_bytes,
                reserved_progress_bytes,
                limit_bytes,
            } => Self::MemoryRequestTooLarge {
                requested_bytes,
                reserved_progress_bytes,
                limit_bytes,
            },
            MemoryError::MemoryUnavailable {
                requested_bytes,
                reserved_progress_bytes,
                current_bytes,
                limit_bytes,
            } => Self::FragmentMemoryUnavailable {
                component,
                requested_bytes,
                reserved_progress_bytes,
                current_bytes,
                limit_bytes,
            },
            MemoryError::CounterOverflow(name) => Self::CounterOverflow(name),
            MemoryError::Cancelled => Self::Cancelled,
        }
    }
}

impl From<MemoryError> for RuntimeError {
    fn from(value: MemoryError) -> Self {
        Self::memory_at(value, "mapper working storage")
    }
}

impl From<crate::mapper::error::MapperError> for RuntimeError {
    fn from(value: crate::mapper::error::MapperError) -> Self {
        match value {
            crate::mapper::error::MapperError::Memory(error) => error.into(),
            other => Self::Mapper(other.to_string()),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{run_captured_records, MapperRunContext, RuntimeConfig, RuntimeError};
    use crate::fragment::{AdapterProfile, FragmentInterpreter};
    use crate::fragment_record::{AnalysisMode, FragmentRecord};
    use crate::input::{InputSource, LibraryId, SampleId, SampleLibraryAssignment};
    use crate::mapper::score::WholeFragmentScorePolicy;
    use crate::reference::{prepare_reference, CanonicalReference};
    use crate::search::SearchIndex;
    use std::fs;

    pub(super) fn config(memory_budget_bytes: usize) -> RuntimeConfig {
        RuntimeConfig {
            stages: super::RunStages::Pipelined,
            worker_count: 1,
            input_batch_byte_target: 128,
            memory_budget_bytes,
            work_queue_item_limit: 1,
            work_queue_byte_limit: 64 * 1024,
            result_queue_item_limit: 1,
            result_queue_byte_limit: 128 * 1024,

            score_policy: WholeFragmentScorePolicy {
                substitution_cost: 4 * (1_u64 << 32),
                gap_open_cost: 5 * (1_u64 << 32),
                gap_extend_cost: 1_u64 << 32,
                segment_open_cost: 4 * (1_u64 << 32),
            },
            search_policy: Default::default(),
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
            let index = SearchIndex::open(&artifact, space, reference.reference_id()).unwrap();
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
            let source = InputSource::paired(1, r1, r2).with_sample_library(
                SampleLibraryAssignment::new(SampleId::new(1), LibraryId::new(1)),
            );
            let context = MapperRunContext {
                scratch_dir: self.dir.path(),
                interpreter: FragmentInterpreter::new(AdapterProfile::none()),
                mode: AnalysisMode::Dna,
                reference: &self.reference,
                index: std::slice::from_ref(&self.index),
            };
            let mut runtime = config(budget);
            runtime.input_batch_byte_target = 4096;
            let policy = crate::mapper::policy::ProductionMappingPolicy::for_reference(
                AnalysisMode::Dna,
                self.reference.contigs()[0].base_length,
            );
            runtime.score_policy = policy.score;
            runtime.search_policy.validity_floor = policy.validity_floor;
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
        use crate::mapper::policy::ProductionMappingPolicy;
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("reference.fa");
        let artifact = dir.path().join("reference.ref");
        let reads = dir.path().join("reads.fq");
        fs::write(&fasta, b">chr1\nCCCCNNACGTACGT\n").unwrap();
        fs::write(
            &reads,
            b"@short\nACGTACGT\n+\n!!!!!!!!\n@informative\nACGTACGT\n+\nIIIIIIII\n",
        )
        .unwrap();
        prepare_reference(&fasta, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let indexes: Vec<_> = crate::search::SearchSpace::ALL
            .into_iter()
            .map(|space| SearchIndex::open(&artifact, space, reference.reference_id()).unwrap())
            .collect();
        for mode in [
            AnalysisMode::Dna,
            AnalysisMode::Meth,
            AnalysisMode::MethDirectional,
            AnalysisMode::MethPbat,
        ] {
            let context = MapperRunContext {
                scratch_dir: dir.path(),
                interpreter: FragmentInterpreter::new(AdapterProfile::none()),
                mode,
                reference: &reference,
                index: &indexes,
            };
            let mut runtime = config(16 * 1024 * 1024);
            let policy =
                ProductionMappingPolicy::for_reference(mode, reference.contigs()[0].base_length);
            runtime.score_policy = policy.score;
            runtime.search_policy.validity_floor = policy.validity_floor;
            let mut records = Vec::new();
            run_captured_records(
                vec![InputSource::single(1, reads.clone()).with_sample_library(
                    SampleLibraryAssignment::new(SampleId::new(1), LibraryId::new(1)),
                )],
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
            assert_eq!(records[0].state, MappingState::Unmapped);
            assert_eq!(records[0].search, Default::default());
            assert!(records[0].mapq_evidence.is_none());
            assert_eq!(records[1].qname, b"informative");
            assert_eq!(records[1].state, MappingState::Mapped);
            assert!(records[1].mapq_evidence.is_some());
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
        let index = SearchIndex::open(
            &artifact,
            crate::search::SearchSpace::Dna,
            reference.reference_id(),
        )
        .unwrap();
        let context = MapperRunContext {
            scratch_dir: dir.path(),
            interpreter: FragmentInterpreter::new(AdapterProfile::none()),
            mode: AnalysisMode::Dna,
            reference: &reference,
            index: std::slice::from_ref(&index),
        };
        let source = || {
            InputSource::single(1, reads.clone()).with_sample_library(SampleLibraryAssignment::new(
                SampleId::new(1),
                LibraryId::new(1),
            ))
        };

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
        large_config.work_queue_item_limit = 4;
        large_config.result_queue_item_limit = 4;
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
        use crate::fragment_record::FragmentRelation;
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
        let placement = record.representative.as_ref().unwrap();
        assert_eq!(placement.relation, FragmentRelation::Separated);
        assert_eq!(placement.segments.len(), 1);
        assert_eq!(placement.segments[0].reference_range, 350..660);
        // The overlap remains as a competitor for the confidence.
        assert!(record.mapq_evidence.unwrap().observed_competitors > 0);

        // The second search is charged with the first one still held.
        // A budget without room for both beside the scheduler's reserve fails.
        let enough = peak + super::SCHEDULER_PROGRESS_RESERVE_BYTES + (64 << 10);
        assert_eq!(run(r1, &r2, enough).unwrap().0, record);
        assert!(run(r1, &r2, peak - 1).is_err());

        // A true overlap that is questioned for its errors is confirmed.
        let mut r1 = genome[700..780].to_vec();
        for i in [5, 20, 35] {
            r1[i] = reverse_complement(&r1[i..=i])[0];
        }
        let r2 = reverse_complement(&genome[740..820]);
        let (record, _) = run(&r1, &r2, budget).unwrap();
        let placement = record.representative.as_ref().unwrap();
        assert_eq!(
            placement.relation,
            FragmentRelation::Overlap {
                r2_start_r1_index: 40
            }
        );
        assert_eq!(placement.segments[0].reference_range, 700..820);
        assert_eq!(record.physical.fragment_length, Some(120));
        assert!(!record.search.limited());
    }

    #[test]
    fn copies_of_a_rescued_mate_in_one_corridor_are_not_confident() {
        const MATE_WORD: usize = 8;
        let mut random = random_bases(71);
        // Filler makes the indexed words longer than those of the corridor.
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
            // Every indexed word of the mate has an error. The words of the other
            // read are too short to search for words with an error as well.
            assert!(pairs.index.key_len() > MATE_WORD);
            let with_errors = |bases: &[u8], distance: usize| {
                let mut bases = bases.to_vec();
                for i in (distance - 1..bases.len()).step_by(distance) {
                    bases[i] = reverse_complement(&bases[i..=i])[0];
                }
                bases
            };
            let read = with_errors(&r1, 15);
            let r2 = with_errors(&mate, MATE_WORD + 1);
            let (record, _) = pairs
                .run(&read, &reverse_complement(&r2), 64 << 20)
                .unwrap();
            let start = (filler.len() + 90 + 150) as u64;
            let placement = record.representative.as_ref().unwrap();
            let segment = &placement.segments[0];
            assert_eq!(segment.reference_range.start, filler.len() as u64);
            assert!(segment.reference_range.end >= start + 30);
            let mapq = record.projected_mapq(None).unwrap();
            if copies == 1 {
                assert!(mapq >= 20);
            } else {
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
            let index = SearchIndex::open(
                &artifact,
                crate::search::SearchSpace::Dna,
                reference.reference_id(),
            )
            .unwrap();
            let context = MapperRunContext {
                scratch_dir: dir.path(),
                interpreter: FragmentInterpreter::new(AdapterProfile::none()),
                mode: AnalysisMode::Dna,
                reference: &reference,
                index: std::slice::from_ref(&index),
            };
            let source = InputSource::single(10, reads).with_sample_library(
                SampleLibraryAssignment::new(SampleId::new(1), LibraryId::new(1)),
            );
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
        let index = SearchIndex::open(
            &artifact,
            crate::search::SearchSpace::Dna,
            reference.reference_id(),
        )
        .unwrap();
        let context = MapperRunContext {
            scratch_dir: dir.path(),
            interpreter: FragmentInterpreter::new(AdapterProfile::none()),
            mode: AnalysisMode::Dna,
            reference: &reference,
            index: std::slice::from_ref(&index),
        };
        let source = InputSource::single(2, reads).with_sample_library(
            SampleLibraryAssignment::new(SampleId::new(1), LibraryId::new(1)),
        );
        let error = run_captured_records(vec![source], context, config(320 * 1024), |_| {
            Ok::<(), String>(())
        })
        .unwrap_err();
        assert!(matches!(
            error,
            RuntimeError::FragmentMemoryUnavailable { .. }
                | RuntimeError::MemoryRequestTooLarge { .. }
                | RuntimeError::Configuration(_)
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
        let index = SearchIndex::open(
            &artifact,
            crate::search::SearchSpace::Dna,
            reference.reference_id(),
        )
        .unwrap();
        let context = MapperRunContext {
            scratch_dir: dir.path(),
            interpreter: FragmentInterpreter::new(AdapterProfile::none()),
            mode: AnalysisMode::Dna,
            reference: &reference,
            index: std::slice::from_ref(&index),
        };
        for (stages, worker_count) in [
            (super::RunStages::Serial, 1),
            (super::RunStages::Pipelined, 1),
            (super::RunStages::Pipelined, 4),
        ] {
            let mut runtime = config(16 << 20);
            runtime.stages = stages;
            runtime.worker_count = worker_count;
            let source = InputSource::single(1, reads.clone()).with_sample_library(
                SampleLibraryAssignment::new(SampleId::new(1), LibraryId::new(1)),
            );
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
    fn a_late_fastq_error_stops_each_stage_layout() {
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
        let index = SearchIndex::open(
            &artifact,
            crate::search::SearchSpace::Dna,
            reference.reference_id(),
        )
        .unwrap();
        let context = MapperRunContext {
            scratch_dir: dir.path(),
            interpreter: FragmentInterpreter::new(AdapterProfile::none()),
            mode: AnalysisMode::Dna,
            reference: &reference,
            index: std::slice::from_ref(&index),
        };
        for (stages, worker_count) in [
            (super::RunStages::Serial, 1),
            (super::RunStages::Pipelined, 1),
            (super::RunStages::Pipelined, 4),
        ] {
            let mut runtime = config(4 << 20);
            runtime.stages = stages;
            runtime.input_batch_byte_target = 1;
            runtime.worker_count = worker_count;
            let source = InputSource::single(1, reads.clone()).with_sample_library(
                SampleLibraryAssignment::new(SampleId::new(1), LibraryId::new(1)),
            );
            let error =
                run_captured_records(vec![source], context, runtime, |_| Ok(())).unwrap_err();
            assert!(
                matches!(error, RuntimeError::Input(_)),
                "{stages:?}: {error}"
            );
        }
    }

    #[test]
    fn parallel_mapping_preserves_fragment_records() {
        let dir = tempfile::tempdir().unwrap();
        let artifact = dir.path().join("reference.ref");
        let fasta = dir.path().join("reference.fa");
        fs::write(
        &fasta,
        b">one\nCCAACACCCCCCTTGCGCTGA\n>repeat\nACGTACACGT\n>query-only\nCCCCCCCCCC\n>split-left\nTGGACCGGTATGTATTTACTAAACTAATCTC\n>split-right\nGATTACCATTCGAGCTCAATTTCAGTATA\n",
    )
    .unwrap();
        prepare_reference(&fasta, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let indexes: Vec<_> = crate::search::SearchSpace::ALL
            .into_iter()
            .map(|space| SearchIndex::open(&artifact, space, reference.reference_id()).unwrap())
            .collect();
        let r1 = dir.path().join("r1.fq");
        let r2 = dir.path().join("r2.fq");
        let mut first = String::new();
        let mut second = String::new();
        // Put repeat-heavy work first and cheap records behind it. With a one-item
        // result queue this exercises ordered progress when later fragments finish first.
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
        ]
        .iter()
        .enumerate()
        {
            first.push_str(&format!(
                "@fragment{ordinal}/1\n{sequence}\n+\n{}\n",
                "I".repeat(sequence.len())
            ));
            let mate = if ordinal == 12 {
                "C".to_owned()
            } else if ordinal == 13 {
                "GGGGGGGGGG".to_owned()
            } else if ordinal % 4 == 3 {
                "AACACC".to_owned()
            } else {
                sequence
                    .bytes()
                    .rev()
                    .map(|base| match base {
                        b'A' => 'T',
                        b'C' => 'G',
                        b'G' => 'C',
                        b'T' => 'A',
                        _ => 'N',
                    })
                    .collect::<String>()
            };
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
                scratch_dir: dir.path(),
                interpreter: FragmentInterpreter::new(AdapterProfile::none()),
                mode,
                reference: &reference,
                index: &indexes,
            };
            let mut expected = None;
            for (stages, memory, workers, batch) in [
                (super::RunStages::Serial, 4 << 20, 1, 1),
                (super::RunStages::Pipelined, 4 << 20, 1, 1),
                (super::RunStages::Pipelined, 4 << 20, 1, 4096),
                (super::RunStages::Pipelined, 32 << 20, 2, 4096),
                (super::RunStages::Pipelined, 32 << 20, 4, 4096),
            ] {
                let mut runtime = config(memory);
                runtime.stages = stages;
                runtime.worker_count = workers;
                runtime.result_queue_byte_limit = 256 * 1024;
                runtime.input_batch_byte_target = batch;
                let source = if paired {
                    InputSource::paired(1, r1.clone(), r2.clone())
                } else {
                    InputSource::single(1, r1.clone())
                };
                let source = source.with_sample_library(SampleLibraryAssignment::new(
                    SampleId::new(1),
                    LibraryId::new(1),
                ));
                let mut records = Vec::new();
                let stats = run_captured_records(vec![source], context, runtime, |record| {
                    records.push(record.into_record());
                    Ok::<(), String>(())
                })
                .unwrap();
                assert_eq!(records.len(), 15);
                if mode == AnalysisMode::Dna && paired {
                    for record in &records[12..14] {
                        assert_eq!(record.state, crate::fragment_record::MappingState::Mapped);
                        assert!(matches!(
                            record
                                .molecule_key(crate::fragment_record::MoleculeGroupingPolicy::None),
                            crate::fragment_record::MoleculeKeyDerivability::Unavailable(_)
                        ));
                        let common = record.all_best.as_ref().unwrap();
                        assert_eq!(
                            common.raw_reference.len(),
                            record.r1.sequence.len() + record.r2.as_ref().unwrap().sequence.len()
                        );
                    }
                }
                if mode == AnalysisMode::Dna && paired {
                    assert_eq!(
                        records[14].state,
                        crate::fragment_record::MappingState::Mapped
                    );
                    assert_eq!(
                        records[14].representative.as_ref().unwrap().segments.len(),
                        2
                    );
                }
                assert_eq!(stats.memory.current_bytes, 0);
                assert!(stats.memory.peak_bytes <= memory);
                assert!(records
                    .iter()
                    .enumerate()
                    .all(|(ordinal, record)| record.global_ordinal == ordinal as u64));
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
    fn delayed_heads_drain_in_order_and_release_credits_after_the_sink() {
        let (template, _) = Pairs::new(b"CCAACACCAACCCC")
            .run(b"AACACC", b"GGTGTT", 16 << 20)
            .unwrap();
        let memory = super::MemoryBudget::new(3).unwrap();
        let in_flight = super::CapacityGate::new(3, "in flight").unwrap();
        let queue = super::CapacityGate::new(1, "queued").unwrap();
        let mut delivery = super::OrderedDelivery::default();
        let mut emitted = 0;
        // Reuse the same three credits over successive admission windows.
        for start in (0..24).step_by(3) {
            for ordinal in [start + 2, start + 1, start] {
                let mut record = template.clone();
                record.global_ordinal = ordinal;
                let mut account = super::MemoryAccount::new(&memory, 0);
                account.ensure(1).unwrap();
                let envelope = super::ResultEnvelope {
                    record: crate::fragment_record::CapturedFragmentRecord::from_mapper(record),
                    _record_memory: account,
                    _in_flight: in_flight.try_acquire(1).unwrap().unwrap(),
                    queued_bytes: Some(queue.try_acquire(1).unwrap().unwrap()),
                    queued_item: None,
                };
                delivery
                    .accept(Box::new(envelope), &mut |record| {
                        assert_eq!(record.as_record().global_ordinal, emitted);
                        assert_eq!(
                            memory.snapshot().current_bytes,
                            (start + 3 - emitted) as usize
                        );
                        assert_eq!(
                            *in_flight.current.lock().unwrap(),
                            memory.snapshot().current_bytes
                        );
                        emitted += 1;
                        Ok(())
                    })
                    .unwrap();
                assert!(queue.try_acquire(1).unwrap().is_some());
                assert_eq!(emitted, if ordinal == start { start + 3 } else { start });
            }
            assert_eq!(memory.snapshot().current_bytes, 0);
            assert!(in_flight.try_acquire(3).unwrap().is_some());
        }
    }

    #[test]
    fn records_larger_than_the_result_queue_are_delivered_in_order() {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("reference.fa");
        let artifact = dir.path().join("reference.ref");
        let reads = dir.path().join("reads.fq");
        fs::write(&fasta, b">chr1\nC\n").unwrap();
        fs::write(&reads, b"@fragment\nC\n+\nI\n".repeat(64)).unwrap();
        prepare_reference(&fasta, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let index = SearchIndex::open(
            &artifact,
            crate::search::SearchSpace::Dna,
            reference.reference_id(),
        )
        .unwrap();
        let context = MapperRunContext {
            scratch_dir: dir.path(),
            interpreter: FragmentInterpreter::new(AdapterProfile::none()),
            mode: AnalysisMode::Dna,
            reference: &reference,
            index: std::slice::from_ref(&index),
        };
        for (stages, workers) in [
            (super::RunStages::Pipelined, 1),
            (super::RunStages::Pipelined, 4),
            (super::RunStages::Serial, 1),
        ] {
            let mut runtime = config(16 * 1024 * 1024);
            runtime.stages = stages;
            runtime.worker_count = workers;
            runtime.result_queue_byte_limit = 64;
            let mut emitted = 0;
            let outcome = run_captured_records(
                vec![InputSource::single(1, reads.clone()).with_sample_library(
                    SampleLibraryAssignment::new(SampleId::new(1), LibraryId::new(1)),
                )],
                context,
                runtime,
                |record| {
                    assert_eq!(record.as_record().global_ordinal, emitted);
                    emitted += 1;
                    Ok::<(), String>(())
                },
            );
            assert_eq!(outcome.unwrap().memory.current_bytes, 0);
            assert_eq!(emitted, 64);
        }
    }

    #[test]
    fn an_oversize_result_exclusively_occupies_the_queue_byte_budget() {
        use std::sync::atomic::AtomicBool;

        let gate = super::CapacityGate::new(64, "result queue byte limit").unwrap();
        let cancelled = AtomicBool::new(false);
        let oversize = gate.acquire(65, true, &cancelled).unwrap().unwrap();
        assert!(gate.try_acquire(1).unwrap().is_none());
        drop(oversize);
        assert!(gate.try_acquire(64).unwrap().is_some());
    }
}
