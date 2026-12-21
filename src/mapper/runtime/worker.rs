//! Worker-side discovery and mapping with memory and queue admission.

use super::*;
use crate::fragment::{FragmentEvidenceView, RawProvenanceInterval};
use crate::fragment_record::ObservationAnnotation;
use crate::input::FragmentView;
use crate::mapper::finalizer::{finalize_fragment, FinalizerScratch};
use crate::mapper::mapq::MapqStatus;
use crate::mapper::placement::{
    admit_candidate_discovery, discover_candidate_windows_admitted, CandidateWindows, Mapper,
};
use crate::runtime::memory::MemoryCredit;

/// Only successfully admitted transient discoveries can wake a waiting worker.
/// The lease ends before placement, so releasing it never depends on delivery.
pub(super) struct DiscoveryAdmission {
    active: Mutex<usize>,
    released: Condvar,
}

impl DiscoveryAdmission {
    pub(super) fn new() -> Self {
        Self {
            active: Mutex::new(0),
            released: Condvar::new(),
        }
    }

    fn admit<'a>(
        &'a self,
        evidence: FragmentEvidenceView<'_, '_>,
        mode: crate::mapper::model::AnalysisMode,
        memory: &MemoryBudget,
        progress_reserve_bytes: usize,
        cancelled: &AtomicBool,
    ) -> Result<Option<(MemoryCredit, DiscoveryLease<'a>)>, RuntimeError> {
        let mut active = self
            .active
            .lock()
            .expect("discovery admission mutex poisoned");
        loop {
            if cancelled.load(Ordering::Acquire) {
                return Ok(None);
            }
            match admit_candidate_discovery(evidence, mode, memory, progress_reserve_bytes) {
                Ok(credit) => {
                    *active += 1;
                    return Ok(Some((credit, DiscoveryLease(self))));
                }
                Err(MemoryError::MemoryUnavailable { .. }) if *active > 0 => {
                    // A peer holds search scratch and can release it without
                    // needing a queue or mapping resource from this worker.
                    let (next, _) = self
                        .released
                        .wait_timeout(active, std::time::Duration::from_millis(10))
                        .expect("discovery admission mutex poisoned");
                    active = next;
                }
                Err(error) => return Err(RuntimeError::memory_at(error, "candidate discovery")),
            }
        }
    }
}

struct DiscoveryLease<'a>(&'a DiscoveryAdmission);

impl Drop for DiscoveryLease<'_> {
    fn drop(&mut self) {
        let mut active = self
            .0
            .active
            .lock()
            .expect("discovery admission mutex poisoned");
        *active -= 1;
        self.0.released.notify_all();
    }
}

pub(super) struct MappingWorkers<'a> {
    pub(super) context: MapperRunContext<'a>,
    pub(super) config: RuntimeConfig,
    pub(super) progress_reserve_bytes: usize,
    pub(super) memory: &'a MemoryBudget,
    pub(super) discovery_admission: DiscoveryAdmission,
    pub(super) result_byte_gate: &'a Arc<CapacityGate>,
    pub(super) result_item_gate: &'a Arc<CapacityGate>,
    pub(super) cancelled: &'a AtomicBool,
}

impl MappingWorkers<'_> {
    pub(super) fn run(
        &self,
        work_rx: Arc<Mutex<mpsc::Receiver<WorkItem>>>,
        result_tx: mpsc::SyncSender<RuntimeMessage>,
    ) {
        let mut scratch = FinalizerScratch::new();
        while !self.cancelled.load(Ordering::Acquire) {
            let Ok(WorkItem {
                batch,
                start,
                end,
                mut in_flight,
                queued_item,
            }) = work_rx.lock().expect("work receiver mutex poisoned").recv()
            else {
                break;
            };
            drop(queued_item);
            for index in start..end {
                if self.cancelled.load(Ordering::Acquire) {
                    return;
                }
                let fragment_credit = in_flight
                    .split_off(1)
                    .expect("each group owns its fragment credits");
                if let Err(error) = self.process_fragment(
                    batch.batch.fragment(index).unwrap(),
                    fragment_credit,
                    &result_tx,
                    &mut scratch,
                ) {
                    send_runtime_error(&result_tx, self.cancelled, error);
                    return;
                }
            }
        }
    }

    fn process_fragment(
        &self,
        fragment: FragmentView<'_>,
        in_flight: CapacityCredit,
        result_tx: &mpsc::SyncSender<RuntimeMessage>,
        scratch: &mut FinalizerScratch,
    ) -> Result<(), RuntimeError> {
        let annotation_capacity = self.context.interpreter.primer_intervals().len();
        let metadata_bytes = 512usize.saturating_add(
            annotation_capacity.saturating_mul(std::mem::size_of::<RawProvenanceInterval>()),
        );
        let mut metadata = MemoryAccount::new(self.memory, self.progress_reserve_bytes);
        metadata.ensure(metadata_bytes)?;
        let interpretation = {
            let mut workspace = MemoryAccount::new(self.memory, self.progress_reserve_bytes);
            workspace.ensure(crate::fragment::FragmentInterpreter::workspace_bytes(
                fragment,
                annotation_capacity,
            ))?;
            self.context
                .interpreter
                .interpret(fragment, Vec::new())
                .map_err(RuntimeError::Mapper)?
        };
        let evidence = FragmentEvidenceView::new(fragment, &interpretation);
        let Some((credit, lease)) = self.discovery_admission.admit(
            evidence,
            self.context.mode,
            self.memory,
            self.progress_reserve_bytes,
            self.cancelled,
        )?
        else {
            return Ok(());
        };
        let incumbent = discover_candidate_windows_admitted(
            evidence,
            self.context.reference,
            self.context.index,
            self.context.mode,
            self.config.validity_floor_policy,
            credit,
        )?;
        drop(lease);
        let mapped = map_fragment(
            evidence,
            incumbent,
            self.context,
            self.config,
            scratch,
            self.memory,
            self.progress_reserve_bytes,
        )?;

        let mut record_memory = mapped.record_memory;
        let record = mapped.record;
        drop(interpretation);
        drop(metadata);
        // Capture scratch has been released. Charge the retained record and its
        // envelope, including its share of ordered delivery storage.
        let record_bytes = record.as_record().owned_heap_bytes()
            + std::mem::size_of::<ResultEnvelope>()
            + crate::runtime::memory::btree_bytes::<u64, Box<ResultEnvelope>>(1);
        record_memory.ensure(record_bytes)?;
        if record_bytes > self.config.result_queue_byte_limit {
            return Err(RuntimeError::ResultTooLarge {
                result_bytes: record_bytes,
                result_queue_byte_limit: self.config.result_queue_byte_limit,
            });
        }
        let Some(result_bytes_credit) =
            self.result_byte_gate
                .acquire(record_bytes, false, self.cancelled)?
        else {
            return Ok(());
        };
        let Some(queued_item) = self.result_item_gate.acquire(1, false, self.cancelled)? else {
            return Ok(());
        };
        let envelope = ResultEnvelope {
            record,
            _record_memory: record_memory,
            queued_bytes: Some(result_bytes_credit),
            queued_item: Some(queued_item),
            _in_flight: in_flight,
        };
        if result_tx
            .send(RuntimeMessage::Mapped(Box::new(envelope)))
            .is_err()
        {
            self.cancelled.store(true, Ordering::Release);
        }
        Ok(())
    }
}

struct MappedFragmentWork {
    record: CapturedFragmentRecord,
    record_memory: MemoryAccount,
}

#[allow(clippy::too_many_arguments)]
fn map_fragment(
    evidence: FragmentEvidenceView<'_, '_>,
    incumbent: CandidateWindows,
    context: MapperRunContext<'_>,
    config: RuntimeConfig,
    scratch: &mut FinalizerScratch,
    memory: &MemoryBudget,
    progress_reserve_bytes: usize,
) -> Result<MappedFragmentWork, RuntimeError> {
    let policy = config.score_policy;
    let mut mapper = Mapper::new(
        incumbent,
        evidence,
        context.reference,
        policy,
        config.validity_floor_policy.score(),
        memory,
        progress_reserve_bytes,
    )
    .map_err(RuntimeError::from)?;

    let placement = mapper.map()?;
    drop(mapper);
    let mapq_status = MapqStatus::for_mapping_state(placement.state());
    let mapq_evidence = placement.mapq_evidence;
    let record_bytes = record_memory_upper_bound(evidence)?;
    let record_memory = memory
        .try_acquire_now(record_bytes, progress_reserve_bytes)?
        .ok_or_else(|| {
            let snapshot = memory.snapshot();
            RuntimeError::FragmentMemoryUnavailable {
                component: "finalized fragment and FragmentRecord",
                requested_bytes: record_bytes,
                reserved_progress_bytes: progress_reserve_bytes,
                current_bytes: snapshot.current_bytes,
                limit_bytes: snapshot.limit_bytes,
            }
        })?;
    scratch.admit_for(&placement, memory, progress_reserve_bytes)?;
    let finalized = finalize_fragment(
        evidence,
        placement,
        context.reference,
        policy,
        mapq_status,
        mapq_evidence,
        scratch,
    );
    scratch.retain_capacity_credit()?;
    let (record, common_memory) = finalized?;
    let mut record_memory_account = MemoryAccount::new(memory, progress_reserve_bytes);
    record_memory_account.absorb(record_memory);
    if let Some(mut common_memory) = common_memory
        && let Some(credit) = common_memory.split_off_bytes(common_memory.accounted_bytes)
    {
        record_memory_account.absorb(credit);
    }
    Ok(MappedFragmentWork {
        record,
        record_memory: record_memory_account,
    })
}

fn record_memory_upper_bound(
    evidence: FragmentEvidenceView<'_, '_>,
) -> Result<usize, RuntimeError> {
    let mut raw_bytes = 0usize;
    for read in evidence.raw().reads() {
        raw_bytes = raw_bytes
            .checked_add(read.sequence().len())
            .and_then(|n| n.checked_add(read.quality().len()))
            .ok_or(RuntimeError::CounterOverflow(
                "owned raw observation byte estimate",
            ))?;
    }
    raw_bytes
        .checked_mul(48)
        .and_then(|n| {
            evidence
                .annotations()
                .len()
                // Reference-supported raw overlap can add one terminal
                // Technical annotation per mate before owned capture.
                .checked_add(2)
                .and_then(|count| count.checked_mul(std::mem::size_of::<ObservationAnnotation>()))
                .and_then(|annotations| n.checked_add(annotations))
        })
        .and_then(|n| {
            // A source has at least one assigned atom. Even one source per
            // observation needs only its confidence, one endpoint piece and
            // bounded Vec growth for two raw roles.
            evidence
                .template_observation_count()
                .checked_mul(
                    std::mem::size_of::<crate::fragment_record::ComponentConfidence>()
                        + std::mem::size_of::<crate::fragment_record::ComponentAssignmentPiece>()
                        + 4 * std::mem::size_of::<crate::fragment_record::ComponentRawInterval>(),
                )
                .and_then(|components| n.checked_add(components))
        })
        .and_then(|n| n.checked_add(evidence.raw().r1().identity().len()))
        .and_then(|n| n.checked_add(64 * 1024))
        .ok_or(RuntimeError::CounterOverflow("owned record byte estimate"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment::AdapterProfile;
    use crate::mapper::placement::discover_candidate_windows;
    use crate::reference::prepare_reference;
    use crate::search::SearchSpace;

    #[test]
    fn placement_failure_precedes_record_admission_under_contention() {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("ref.fa");
        let artifact = dir.path().join("ref");
        let reads = dir.path().join("read.fq");
        std::fs::write(&fasta, b">chr1\nCCAACACCAACCCC\n").unwrap();
        std::fs::write(&reads, b"@fragment\nAACACCAA\n+\nIIIIIIII\n").unwrap();
        prepare_reference(&fasta, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let index =
            SearchIndex::open(&artifact, SearchSpace::Dna, reference.reference_id()).unwrap();
        let context = MapperRunContext {
            interpreter: FragmentInterpreter::new(AdapterProfile::none()),
            mode: AnalysisMode::Dna,
            reference: &reference,
            index: std::slice::from_ref(&index),
        };
        let batch = InputReader::new(vec![InputSource::single(1, reads)], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = context.interpreter.interpret(raw, Vec::new()).unwrap();
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        let memory = MemoryBudget::new(1 << 20).unwrap();
        let windows = discover_candidate_windows(
            evidence,
            &reference,
            context.index,
            context.mode,
            &memory,
            0,
        )
        .unwrap();

        // Another worker keeps its credit after discovery. There is room for the
        // mapper's small read profile, but not placement scratch or a record.
        let available = memory.limit_bytes() - memory.snapshot().current_bytes;
        let _peer = memory.reserve_now(available - 4096).unwrap();
        let result = map_fragment(
            evidence,
            windows,
            context,
            super::super::tests::config(memory.limit_bytes()),
            &mut FinalizerScratch::new(),
            &memory,
            0,
        );
        assert!(
            matches!(
                result,
                Err(RuntimeError::FragmentMemoryUnavailable {
                    component: "mapper working storage",
                    ..
                })
            ),
            "unexpected error: {:?}",
            result.err()
        );
    }
}
