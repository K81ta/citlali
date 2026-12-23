//! Worker-side discovery and mapping with memory and queue admission.

use super::*;
use crate::fragment::FragmentEvidenceView;
use crate::fragment_record::ObservationAnnotation;
use crate::input::FragmentView;
use crate::mapper::discovery::{
    admit_candidate_discovery, discover_candidate_windows_admitted, CandidateWindows,
};
use crate::mapper::evidence::can_exceed_floor;
use crate::mapper::finalizer::{finalize_fragment, FinalizerScratch};
use crate::mapper::placement::{Mapper, MappingResult};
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
        max_mate_gap: u64,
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
            match admit_candidate_discovery(
                evidence,
                mode,
                max_mate_gap,
                memory,
                progress_reserve_bytes,
            ) {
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
        work_rx: channel::Receiver<WorkItem>,
        result_tx: channel::Sender<RuntimeMessage>,
    ) {
        let mut scratch = FinalizerScratch::new();
        while !self.cancelled.load(Ordering::Acquire) {
            let Ok(item) = work_rx.recv() else {
                break;
            };
            if let Err(error) = self.process_item(item, &result_tx, &mut scratch) {
                send_runtime_error(&result_tx, self.cancelled, error);
                return;
            }
        }
    }

    pub(super) fn process_item(
        &self,
        item: WorkItem,
        result_tx: &channel::Sender<RuntimeMessage>,
        scratch: &mut FinalizerScratch,
    ) -> Result<(), RuntimeError> {
        let WorkItem {
            batch,
            start,
            end,
            mut in_flight,
            queued_item,
        } = item;
        drop(queued_item);
        for index in start..end {
            if self.cancelled.load(Ordering::Acquire) {
                break;
            }
            let credit = in_flight
                .split_off(1)
                .expect("each group owns its fragment credits");
            self.process_fragment(
                batch.batch.fragment(index).unwrap(),
                credit,
                result_tx,
                scratch,
            )?;
        }
        Ok(())
    }

    /// Search one interpretation of the fragment ends. `None` if the run was
    /// cancelled while waiting for memory.
    fn discover(
        &self,
        evidence: FragmentEvidenceView<'_, '_>,
    ) -> Result<Option<CandidateWindows>, RuntimeError> {
        let Some((credit, _lease)) = self.discovery_admission.admit(
            evidence,
            self.context.mode,
            self.config.search_policy.max_mate_gap,
            self.memory,
            self.progress_reserve_bytes,
            self.cancelled,
        )?
        else {
            return Ok(None);
        };
        Ok(Some(discover_candidate_windows_admitted(
            evidence,
            self.context.reference,
            self.context.index,
            self.context.mode,
            self.config.search_policy,
            credit,
        )?))
    }

    pub(super) fn process_fragment(
        &self,
        fragment: FragmentView<'_>,
        in_flight: CapacityCredit,
        result_tx: &channel::Sender<RuntimeMessage>,
        scratch: &mut FinalizerScratch,
    ) -> Result<(), RuntimeError> {
        let Some((mut envelope, record_bytes)) = self.map_envelope(fragment, in_flight, scratch)?
        else {
            return Ok(());
        };
        let Some(result_bytes_credit) =
            self.result_byte_gate
                .acquire(record_bytes, false, self.cancelled)?
        else {
            return Ok(());
        };
        let Some(queued_item) = self.result_item_gate.acquire(1, false, self.cancelled)? else {
            return Ok(());
        };
        envelope.queued_bytes = Some(result_bytes_credit);
        envelope.queued_item = Some(queued_item);
        if result_tx
            .send(RuntimeMessage::Mapped(Box::new(envelope)))
            .is_err()
        {
            self.cancelled.store(true, Ordering::Release);
        }
        Ok(())
    }

    pub(super) fn map_envelope(
        &self,
        fragment: FragmentView<'_>,
        in_flight: CapacityCredit,
        scratch: &mut FinalizerScratch,
    ) -> Result<Option<(ResultEnvelope, usize)>, RuntimeError> {
        let Some(mut mapped) = self.map_record(fragment, scratch)? else {
            return Ok(None);
        };
        let record_bytes = Self::delivery_bytes(&mapped.record);
        mapped.record_memory.ensure(record_bytes)?;
        // Apply the per-record limit before choosing how the result reaches the
        // sink, so scheduling decisions cannot change admission.
        if record_bytes > self.config.result_queue_byte_limit {
            return Err(RuntimeError::ResultTooLarge {
                result_bytes: record_bytes,
                result_queue_byte_limit: self.config.result_queue_byte_limit,
            });
        }
        Ok(Some((
            ResultEnvelope {
                record: mapped.record,
                _record_memory: mapped.record_memory,
                _in_flight: in_flight,
                queued_bytes: None,
                queued_item: None,
            },
            record_bytes,
        )))
    }

    fn delivery_bytes(record: &CapturedFragmentRecord) -> usize {
        record.as_record().owned_heap_bytes()
            + std::mem::size_of::<ResultEnvelope>()
            + crate::runtime::memory::btree_bytes::<u64, Box<ResultEnvelope>>(1)
    }

    pub(super) fn map_record(
        &self,
        fragment: FragmentView<'_>,
        scratch: &mut FinalizerScratch,
    ) -> Result<Option<MappedFragmentWork>, RuntimeError> {
        #[cfg(feature = "diagnostics")]
        crate::diagnostics::begin_mapping();
        let mut metadata = MemoryAccount::new(self.memory, self.progress_reserve_bytes);
        metadata.ensure(512)?;
        let interpretation = {
            let mut workspace = MemoryAccount::new(self.memory, self.progress_reserve_bytes);
            workspace.ensure(crate::fragment::FragmentInterpreter::workspace_bytes(
                fragment,
            ))?;
            self.context
                .interpreter
                .interpret(fragment)
                .map_err(RuntimeError::Mapper)?
        };
        let evidence = FragmentEvidenceView::new(fragment, &interpretation);
        let candidates =
            if can_exceed_floor(evidence, self.config.search_policy.validity_floor.score()) {
                let Some(windows) = self.discover(evidence)? else {
                    return Ok(None);
                };
                Some(windows)
            } else {
                None
            };
        // A homologous stretch at both inner ends also looks like an overlap.
        let separated = interpretation.without_direct_overlap();
        let separated = separated
            .as_ref()
            .map(|open| FragmentEvidenceView::new(fragment, open));
        let mapped = match map_fragment(
            evidence,
            candidates,
            separated,
            |evidence| self.discover(evidence),
            self.context,
            self.config,
            scratch,
            self.memory,
            self.progress_reserve_bytes,
        ) {
            Err(RuntimeError::Cancelled) => return Ok(None),
            mapped => mapped?,
        };

        #[cfg(feature = "diagnostics")]
        crate::diagnostics::finish_mapping(evidence.global_ordinal());
        Ok(Some(mapped))
    }
}

pub(super) struct MappedFragmentWork {
    pub(super) record: CapturedFragmentRecord,
    pub(super) record_memory: MemoryAccount,
}

#[allow(clippy::too_many_arguments)]
fn map_fragment<'a, 'i>(
    mut evidence: FragmentEvidenceView<'a, 'i>,
    candidates: Option<CandidateWindows>,
    separated: Option<FragmentEvidenceView<'a, 'i>>,
    discover: impl Fn(FragmentEvidenceView<'_, '_>) -> Result<Option<CandidateWindows>, RuntimeError>,
    context: MapperRunContext<'_>,
    config: RuntimeConfig,
    scratch: &mut FinalizerScratch,
    memory: &MemoryBudget,
    progress_reserve_bytes: usize,
) -> Result<MappedFragmentWork, RuntimeError> {
    let policy = config.score_policy;
    let prepare = |evidence, windows| {
        Mapper::new(
            windows,
            evidence,
            context.reference,
            policy,
            config.search_policy.validity_floor.score(),
            memory,
            progress_reserve_bytes,
        )
    };
    let placement =
        if let Some(windows) = candidates {
            let mut mapper = prepare(evidence, windows)?;
            let mut found = mapper.search()?;
            match separated {
                Some(open) if !mapper.settled(&found) => {
                    #[cfg(feature = "diagnostics")]
                    crate::diagnostics::separated_fallback();
                    let overlap = mapper.question(found)?;
                    let Some(windows) = discover(open)? else {
                        return Err(RuntimeError::Cancelled);
                    };
                    let mut mapper = prepare(open, windows)?;
                    found = mapper.search()?;
                    mapper.compete(&mut found, overlap)?;
                    let result = mapper.conclude(found)?;
                    // A confirmed overlap keeps its raw evidence.
                    if result.best.as_ref().is_some_and(|best| {
                        best.physical_overlap_length != evidence.physical_overlap()
                    }) {
                        evidence = open;
                    }
                    result
                }
                _ => mapper.conclude(found)?,
            }
        } else {
            MappingResult::unmapped(Default::default())
        };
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
    let finalized = finalize_fragment(evidence, placement, context.reference, policy, scratch);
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
                // annotation per mate before owned capture.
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
        let interpretation = context.interpreter.interpret(raw).unwrap();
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
            Some(windows),
            None,
            |_| unreachable!("no direct overlap"),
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
