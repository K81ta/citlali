//! Worker-side discovery and mapping with memory and queue admission.

use super::*;
use crate::fragment::FragmentEvidenceView;
use crate::fragment_record::ObservationAnnotation;
use crate::input::FragmentView;
use crate::mapper::discovery::{
    admit_candidate_discovery, discover_candidate_windows_admitted, CandidateWindows, Search,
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
        reserve: impl Fn() -> Result<MemoryCredit, MemoryError>,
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
            match reserve() {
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

    /// Search one interpretation of the fragment ends. `None` if the run was
    /// cancelled while waiting for memory.
    fn discover(
        &self,
        evidence: FragmentEvidenceView<'_, '_>,
        search: Search<'_>,
    ) -> Result<Option<CandidateWindows>, RuntimeError> {
        let reserve = || {
            admit_candidate_discovery(
                evidence,
                search,
                self.context.mode,
                self.config.search_policy.max_mate_gap,
                self.memory,
                self.progress_reserve_bytes,
            )
        };
        let Some((credit, _lease)) = self.discovery_admission.admit(reserve, self.cancelled)?
        else {
            return Ok(None);
        };
        Ok(Some(discover_candidate_windows_admitted(
            evidence,
            search,
            self.context.reference,
            self.context.index,
            self.context.mode,
            self.config.search_policy,
            credit,
        )?))
    }

    fn process_fragment(
        &self,
        fragment: FragmentView<'_>,
        in_flight: CapacityCredit,
        result_tx: &mpsc::SyncSender<RuntimeMessage>,
        scratch: &mut FinalizerScratch,
    ) -> Result<(), RuntimeError> {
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
                let Some(windows) = self.discover(evidence, Search::Complete)? else {
                    return Ok(());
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
            |evidence, search| self.discover(evidence, search),
            self.context,
            self.config,
            scratch,
            self.memory,
            self.progress_reserve_bytes,
        ) {
            Err(RuntimeError::Cancelled) => return Ok(()),
            mapped => mapped?,
        };

        #[cfg(feature = "diagnostics")]
        crate::diagnostics::finish_mapping(evidence.global_ordinal());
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
fn map_fragment<'a, 'i>(
    mut evidence: FragmentEvidenceView<'a, 'i>,
    candidates: Option<CandidateWindows>,
    separated: Option<FragmentEvidenceView<'a, 'i>>,
    discover: impl Fn(
        FragmentEvidenceView<'_, '_>,
        Search<'_>,
    ) -> Result<Option<CandidateWindows>, RuntimeError>,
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
            let found = mapper.search()?;
            match separated {
                Some(open) if !mapper.settled(&found) => {
                    #[cfg(feature = "diagnostics")]
                    crate::diagnostics::separated_fallback();
                    let probable = mapper.nearly_settled(&found);
                    let overlap = mapper.question(found)?;
                    let search = |search| {
                        let windows = discover(open, search)?.ok_or(RuntimeError::Cancelled)?;
                        let mut mapper = prepare(open, windows)?;
                        let found = mapper.search()?;
                        Ok::<_, RuntimeError>((mapper, found))
                    };
                    let mut unchallenged = None;
                    let mut challengers = None;
                    if probable {
                        let (mapper, found) = search(overlap.challenge(evidence))?;
                        if overlap.holds_against(&found) {
                            unchallenged = Some((mapper, found));
                        } else {
                            challengers = Some(mapper.challengers(found)?);
                        }
                    }
                    let (mut mapper, mut found) = match unchallenged {
                        Some(result) => result,
                        None => search(Search::Complete)?,
                    };
                    if let Some(challengers) = challengers {
                        mapper.admit_challengers(&mut found, challengers)?;
                    }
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

    fn random(seed: u64, n: usize) -> Vec<u8> {
        let mut state = seed;
        (0..n)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(state >> 62) as usize]
            })
            .collect()
    }

    fn reverse_complement(bases: &[u8]) -> Vec<u8> {
        let complement = |b: &u8| b"TGCA"[b"ACGT".iter().position(|x| x == b).unwrap()];
        bases.iter().rev().map(complement).collect()
    }

    /// Map one pair as DNA. The record, and which searches of the separated
    /// mates followed the one of the overlap.
    fn map_overlap(
        genome: &[u8],
        r1: &[u8],
        r2: &[u8],
    ) -> (crate::fragment_record::FragmentRecord, Vec<&'static str>) {
        map_overlap_with(genome, r1, r2, |_, _| ())
    }

    /// The same after a change to what each search found. The search of the
    /// overlap is named "overlap".
    fn map_overlap_with(
        genome: &[u8],
        r1: &[u8],
        r2: &[u8],
        change: impl Fn(&str, &mut CandidateWindows),
    ) -> (crate::fragment_record::FragmentRecord, Vec<&'static str>) {
        let dir = tempfile::tempdir().unwrap();
        let (fasta, artifact) = (dir.path().join("ref.fa"), dir.path().join("ref"));
        std::fs::write(&fasta, [b">chr1\n", genome, b"\n"].concat()).unwrap();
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
        let paths = ["r1.fq", "r2.fq"].map(|name| dir.path().join(name));
        for (path, read) in paths.iter().zip([r1, r2]) {
            let quality = vec![b'I'; read.len()];
            std::fs::write(path, [b"@f\n", read, b"\n+\n", &quality, b"\n"].concat()).unwrap();
        }
        let [first, second] = paths;
        let batch = InputReader::new(vec![InputSource::paired(1, first, second)], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = context.interpreter.interpret(raw).unwrap();
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        let open = interpretation
            .without_direct_overlap()
            .expect("a raw overlap without adapter");
        let open = FragmentEvidenceView::new(raw, &open);
        let memory = MemoryBudget::new(64 << 20).unwrap();
        // A second source costs as much as in a mammalian genome.
        let policy = crate::mapper::policy::ProductionMappingPolicy::for_reference(
            context.mode,
            3_000_000_000,
        );
        let mut config = super::super::tests::config(memory.limit_bytes());
        config.score_policy = policy.score;
        config.search_policy.validity_floor = policy.validity_floor;
        let searches = std::cell::RefCell::new(Vec::new());
        let discover = |evidence: FragmentEvidenceView<'_, '_>, search: Search<'_>| {
            let gap = config.search_policy.max_mate_gap;
            let credit =
                admit_candidate_discovery(evidence, search, context.mode, gap, &memory, 0)?;
            Ok::<_, RuntimeError>(Some(discover_candidate_windows_admitted(
                evidence,
                search,
                &reference,
                context.index,
                context.mode,
                config.search_policy,
                credit,
            )?))
        };
        let mut windows = discover(evidence, Search::Complete).unwrap();
        change("overlap", windows.as_mut().unwrap());
        let mapped = map_fragment(
            evidence,
            windows,
            Some(open),
            |evidence, search| {
                let name = match search {
                    Search::Complete => "complete",
                    Search::Challenge { .. } => "challenge",
                };
                searches.borrow_mut().push(name);
                let mut windows = discover(evidence, search)?;
                change(name, windows.as_mut().unwrap());
                Ok(windows)
            },
            context,
            config,
            &mut FinalizerScratch::new(),
            &memory,
            0,
        )
        .unwrap();
        (mapped.record.into_record(), searches.into_inner())
    }

    #[test]
    fn a_nearly_perfect_overlap_is_confirmed_without_a_second_complete_search() {
        let genome = random(301, 3000);
        let template = &genome[1000..1100];
        let mate = reverse_complement(&template[20..]);
        for (clipped, substitutions, expected) in [
            (0, 0, &[][..]),
            (0, 2, &["challenge"]),
            (12, 0, &["challenge"]),
            (13, 0, &["complete"]),
            (0, 4, &["complete"]),
        ] {
            let mut template = template.to_vec();
            let changed = (0..clipped).chain((0..substitutions).map(|i| 25 + 10 * i));
            for i in changed {
                template[i] = reverse_complement(&template[i..=i])[0];
            }
            let mut r2 = mate.clone();
            if substitutions > 0 {
                r2 = reverse_complement(&template[20..]);
            }
            let (record, searches) = map_overlap(&genome, &template[..80], &r2);
            assert_eq!(
                searches, expected,
                "{clipped} clipped, {substitutions} changed"
            );
            assert_eq!(
                record.representative.as_ref().map(|p| p.relation),
                Some(crate::fragment_record::FragmentRelation::Overlap {
                    r2_start_r1_index: 20
                })
            );
        }
    }

    /// A long fragment whose two ends share a repeat, so the reads look like
    /// a shorter fragment whose last bases, this many, do not match.
    fn repeat_at_both_ends(tail: usize) -> (Vec<u8>, Vec<u8>, Vec<u8>) {
        let repeat = random(302, 60);
        let genome = [
            random(303, 400),
            repeat.clone(),
            random(304, 300),
            repeat.clone(),
            random(305, 400),
        ]
        .concat();
        let r1 = genome[360..460].to_vec();
        let r2 = reverse_complement(&genome[760..820 + tail]);
        (genome, r1, r2)
    }

    #[test]
    fn a_challenger_that_the_complete_search_misses_still_competes() {
        let (genome, r1, r2) = repeat_at_both_ends(8);
        let (both, _) = map_overlap(&genome, &r1, &r2);
        let (only_challenge, searches) = map_overlap_with(&genome, &r1, &r2, |search, windows| {
            if search == "complete" {
                windows.anchors.clear();
            }
        });
        assert_eq!(searches, ["challenge", "complete"]);
        assert_eq!(
            only_challenge.representative.as_ref().map(|p| p.relation),
            Some(crate::fragment_record::FragmentRelation::Separated)
        );
        // Found by both searches, it is still one placement and not a tie.
        assert_eq!(both.representative, only_challenge.representative);
        assert_eq!(
            both.projected_mapq(None),
            only_challenge.projected_mapq(None)
        );
        assert!(both.projected_mapq(None) > Some(0));
    }

    #[test]
    fn a_limited_search_does_not_confirm_a_probable_overlap() {
        let mut between = 0;
        // Substitutions in the second copy let the overlap lead by a little.
        for (tail, substitutions) in (1..=6).flat_map(|t| (1..=4).map(move |s| (t, s))) {
            let (mut genome, r1, r2) = repeat_at_both_ends(tail);
            for i in 0..substitutions {
                let base = &mut genome[765 + 6 * i];
                *base = reverse_complement(&[*base])[0];
            }
            let searches = |limited: &str| {
                map_overlap_with(&genome, &r1, &r2, |search, windows| {
                    windows.diagnostics.anchor_budget_reached |= search == limited;
                })
                .1
            };
            if searches("none") != ["challenge"] {
                continue;
            }
            // A search for a challenge that was cut off confirms nothing.
            assert_eq!(searches("challenge"), ["challenge", "complete"]);
            // A limited overlap search may have missed a closer competitor,
            // so a lead between 20 and 30 is not enough.
            between += usize::from(searches("overlap") == ["challenge", "complete"]);
        }
        assert!(between > 0);
    }

    #[test]
    fn a_challenged_overlap_is_searched_completely_and_can_lose() {
        let (genome, r1, r2) = repeat_at_both_ends(8);
        let (record, searches) = map_overlap(&genome, &r1, &r2);
        assert_eq!(searches, ["challenge", "complete"]);
        assert_eq!(
            record.representative.as_ref().map(|p| p.relation),
            Some(crate::fragment_record::FragmentRelation::Separated)
        );
    }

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
            |_, _| unreachable!("no direct overlap"),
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
