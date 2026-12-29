//! Worker-side discovery and mapping with memory admission.

use super::*;
use crate::fragment::{FragmentEvidenceView, OverlapScratch};
use crate::fragment_record::{AlignedInterval, AlignedSource};
use crate::input::FragmentView;
use crate::mapper::discovery::{
    admit_candidate_discovery, discover_candidate_windows_admitted, CandidateWindows,
};
use crate::mapper::evidence::can_exceed_floor;
use crate::mapper::finalizer::{finalize_fragment, FinalizerScratch};
use crate::mapper::placement::{Mapper, MappingResult};
use crate::mapper::proto_meth::{
    pipeline::{Job, Pipeline},
    ring::RING_SLOTS,
    stats::{Counts, Events, Stats},
};
use crate::runtime::memory::MemoryCredit;

#[derive(Default)]
pub(super) struct WorkerScratch {
    finalizer: FinalizerScratch,
    overlap: OverlapScratch,
    projection: ProjectionScratch,
    pipeline: Option<Box<Pipeline>>,
    memory: Option<MemoryAccount>,
}

/// The methylation evidence API takes an owned record. Keep its five byte
/// buffers here, independently of the BAM encoder's orientation buffers.
#[derive(Default)]
pub(crate) struct ProjectionScratch {
    pub(crate) bam: crate::output::bam::BamProjectionScratch,
    pub(crate) bytes: [Vec<u8>; 5],
}

impl ProjectionScratch {
    fn capacity(&self) -> usize {
        self.bam.heap_bytes() + self.bytes.iter().map(Vec::capacity).sum::<usize>()
    }
}

const FIXED: usize = 768 * 1024;
const PER_SLOT: usize = 40 * 1024;
const ORDINARY_SCRATCH: usize = 32 * 1024;

impl WorkerScratch {
    fn admit(&mut self, workers: &MappingWorkers<'_>, slots: usize) -> Result<(), RuntimeError> {
        let credit = self.memory.get_or_insert_with(|| {
            MemoryAccount::new(workers.memory, workers.progress_reserve_bytes)
        });
        credit.ensure_at_least(FIXED + slots * PER_SLOT + ORDINARY_SCRATCH)?;
        self.pipeline.get_or_insert_with(Box::default);
        Ok(())
    }
}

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

    pub(super) fn wake_waiters(&self) {
        // Synchronize with a worker entering the wait after checking stop.
        let _active = self
            .active
            .lock()
            .unwrap_or_else(|poison| poison.into_inner());
        self.released.notify_all();
    }

    fn admit<'a>(
        &'a self,
        evidence: FragmentEvidenceView<'_, '_>,
        workers: &MappingWorkers<'_>,
    ) -> Result<Option<(MemoryCredit, DiscoveryLease<'a>)>, RuntimeError> {
        let mut active = self
            .active
            .lock()
            .expect("discovery admission mutex poisoned");
        loop {
            if workers.cancelled.load(Ordering::Acquire) {
                return Ok(None);
            }
            match admit_candidate_discovery(
                evidence,
                workers.context.mode,
                workers.config.search_policy.max_mate_gap,
                None,
                workers.memory,
                workers.progress_reserve_bytes,
            ) {
                Ok(credit) => {
                    *active += 1;
                    return Ok(Some((credit, DiscoveryLease(self))));
                }
                Err(MemoryError::MemoryUnavailable { .. }) if *active > 0 => {
                    // A peer holds search scratch and can release it without
                    // needing a queue or mapping resource from this worker.
                    active = self
                        .released
                        .wait(active)
                        .expect("discovery admission mutex poisoned");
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
    pub(super) proto_stats: Option<Stats>,
    pub(super) cancelled: &'a AtomicBool,
}

impl MappingWorkers<'_> {
    pub(super) fn map_batch(
        &self,
        batch: &InputBatch,
        scratch: &mut WorkerScratch,
        mut emit: impl FnMut(
            CapturedFragmentRecord<&[u8]>,
            &mut ProjectionScratch,
        ) -> Result<(), RuntimeError>,
    ) -> Result<(), RuntimeError> {
        if batch.is_empty() {
            return Ok(());
        }
        let share = self
            .config
            .memory_budget_bytes
            .saturating_sub(self.progress_reserve_bytes)
            / self.config.worker_count;
        let fitting = share.saturating_sub(FIXED + 512 * 1024) / PER_SLOT;
        let slots = batch.len().min(RING_SLOTS).min(fitting.max(1));
        #[cfg(feature = "diagnostics")]
        let override_search = crate::diagnostics::overrides_search();
        #[cfg(not(feature = "diagnostics"))]
        let override_search = false;
        // The ring and the ordinary transient record share a worker-local
        // reservation. Only a larger batch or an exceptional read can grow it.
        if !override_search {
            // Charge only slots with live jobs. Keep the high-water credit
            // when a later batch is shorter, including the last partial batch.
            scratch.admit(self, slots)?;
        }
        let fixed = if override_search {
            0
        } else {
            FIXED + slots * PER_SLOT
        };
        let credit = scratch
            .memory
            .get_or_insert_with(|| MemoryAccount::new(self.memory, self.progress_reserve_bytes));
        let workspace = batch
            .fragments()
            .map(FragmentInterpreter::workspace_bytes)
            .max()
            .unwrap_or(0);
        credit.ensure_at_least(
            fixed + workspace.max(scratch.overlap.capacity_bytes()) + scratch.projection.capacity(),
        )?;
        let mut counts = Counts::default();
        for begin in (0..batch.len()).step_by(slots) {
            let range = begin..batch.len().min(begin + slots);
            crate::runtime::cancel::check().map_err(|_| RuntimeError::Cancelled)?;
            let mut jobs = Vec::with_capacity(range.len());
            if !override_search {
                let mapper = scratch.pipeline.as_mut().unwrap();
                for i in range.clone() {
                    let raw = batch.fragment(i).unwrap();
                    let interpretation = if self.context.mode == AnalysisMode::Dna {
                        self.context
                            .interpreter
                            .interpret_with_scratch(raw, &mut scratch.overlap)
                    } else {
                        self.context
                            .interpreter
                            .interpret_meth_with_scratch(raw, &mut scratch.overlap)
                    };
                    jobs.push(Job::new(raw, interpretation));
                }
                mapper.search(&mut jobs, self.context);
            }
            let mut jobs = jobs.into_iter();
            for i in range {
                if self.cancelled.load(Ordering::Acquire) {
                    return Err(RuntimeError::Cancelled);
                }
                let raw = batch.fragment(i).unwrap();
                let mut flags = Events::default();
                let proto = if !override_search {
                    let mapper = scratch.pipeline.as_mut().unwrap();
                    #[cfg(feature = "diagnostics")]
                    crate::diagnostics::begin_mapping();
                    mapper.finish(
                        jobs.next().unwrap(),
                        self.context,
                        self.config.search_policy.max_mate_gap,
                        &mut flags,
                    )
                } else {
                    None
                };
                let _fallback_credit;
                let record = if let Some(record) = proto {
                    #[cfg(feature = "diagnostics")]
                    crate::diagnostics::finish_mapping(raw.ordinal());
                    record
                } else {
                    flags.fallback = true;
                    let mapped = self
                        .map_record(raw, scratch)?
                        .ok_or(RuntimeError::Cancelled)?;
                    _fallback_credit = mapped.record_memory;
                    mapped.record.reborrow(raw)
                };
                if self.proto_stats.is_some() {
                    flags.split = record.as_record().sources.len() > 1;
                    counts.add(flags);
                }
                let transient = fixed
                    + scratch.overlap.capacity_bytes()
                    + record.as_record().alignment_bytes()
                    + record.as_record().read_storage_bytes();
                let credit = scratch.memory.as_mut().unwrap();
                credit.ensure_at_least(transient + scratch.projection.capacity())?;
                emit(record, &mut scratch.projection)?;
                credit.ensure_at_least(
                    fixed + scratch.overlap.capacity_bytes() + scratch.projection.capacity(),
                )?;
            }
        }
        if let Some(stats) = &self.proto_stats {
            stats.record(counts);
        }
        Ok(())
    }

    /// Search one interpretation of the fragment ends. `None` if the run was
    /// cancelled while waiting for memory.
    fn discover(
        &self,
        evidence: FragmentEvidenceView<'_, '_>,
    ) -> Result<Option<CandidateWindows>, RuntimeError> {
        let Some((credit, _lease)) = self.discovery_admission.admit(evidence, self)? else {
            return Ok(None);
        };
        Ok(Some(discover_candidate_windows_admitted(
            evidence,
            self.context.reference,
            self.context.index,
            self.context.mode,
            self.config.search_policy,
            credit,
            None,
        )?))
    }

    fn map_record(
        &self,
        fragment: FragmentView<'_>,
        scratch: &mut WorkerScratch,
    ) -> Result<Option<MappedFragmentWork>, RuntimeError> {
        crate::runtime::cancel::check().map_err(|_| RuntimeError::Cancelled)?;
        #[cfg(feature = "diagnostics")]
        crate::diagnostics::begin_mapping();
        let mut metadata = MemoryAccount::new(self.memory, self.progress_reserve_bytes);
        metadata.ensure(512)?;
        let interpretation = {
            let mut workspace = MemoryAccount::new(self.memory, self.progress_reserve_bytes);
            workspace.ensure(crate::fragment::FragmentInterpreter::workspace_bytes(
                fragment,
            ))?;
            self.context.interpreter.interpret(fragment)
        };
        let mut evidence = FragmentEvidenceView::new(fragment, &interpretation);
        // A homologous stretch at both ends can look like an overlap.
        let separated = interpretation.without_direct_overlap();
        let mut separated = separated
            .as_ref()
            .map(|open| FragmentEvidenceView::new(fragment, open));
        let floor = self.config.search_policy.validity_floor.score();
        let mut can_search = can_exceed_floor(evidence, floor);
        if !can_search
            && let Some(open) = separated
                .take()
                .filter(|open| can_exceed_floor(*open, floor))
        {
            // The clipped overlap cannot place the fragment, but the raw
            // mates still have enough evidence to try a separated placement.
            #[cfg(feature = "diagnostics")]
            crate::diagnostics::separated_fallback();
            evidence = open;
            can_search = true;
        }
        let candidates = if can_search {
            let Some(windows) = self.discover(evidence)? else {
                return Ok(None);
            };
            Some(windows)
        } else {
            None
        };
        let mapped = match map_fragment(
            evidence,
            candidates,
            separated,
            |evidence| self.discover(evidence),
            self.context,
            self.config,
            &mut scratch.finalizer,
            self.memory,
            self.progress_reserve_bytes,
        ) {
            Err(RuntimeError::Cancelled) => return Ok(None),
            mapped => mapped?,
        };

        #[cfg(feature = "diagnostics")]
        crate::diagnostics::finish_mapping(evidence.ordinal());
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
            if separated.is_some() {
                // The limits of the second search are not known yet.
                mapper.expect_limit();
            }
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
                    if overlap.limited() {
                        mapper.expect_limit();
                    }
                    found = mapper.search()?;
                    mapper.compete(&mut found, overlap)?;
                    let result = mapper.conclude(found, scratch)?;
                    // A confirmed overlap keeps its raw evidence.
                    if result.best.as_ref().is_some_and(|best| {
                        best.physical_overlap_length != evidence.physical_overlap()
                    }) {
                        evidence = open;
                    }
                    result
                }
                _ => mapper.conclude(found, scratch)?,
            }
        } else {
            MappingResult::unmapped(false)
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
    let record = finalized?;
    let mut record_memory_account = MemoryAccount::new(memory, progress_reserve_bytes);
    record_memory_account.absorb(record_memory);
    Ok(MappedFragmentWork {
        record,
        record_memory: record_memory_account,
    })
}

fn record_memory_upper_bound(
    evidence: FragmentEvidenceView<'_, '_>,
) -> Result<usize, RuntimeError> {
    let read_bytes = |sum: usize, read: crate::input::ReadView<'_>| {
        sum.checked_add(read.sequence().len())?
            .checked_add(read.quality().len())
    };
    // Two alignment columns at most for each observation: itself and one run
    // of deleted bases next to it. Each can begin an interval, and vectors can
    // hold twice their contents while they grow. A source has at least one
    // observation and one shared range.
    const PER_OBSERVATION: usize = 6 * size_of::<AlignedInterval>()
        + size_of::<AlignedSource>()
        + 4 * size_of::<std::ops::Range<u64>>();
    (evidence.raw().reads())
        .try_fold(0, read_bytes)
        .and_then(|n| {
            let observations = evidence.template_observation_count();
            n.checked_add(observations.checked_mul(PER_OBSERVATION)?)
        })
        .and_then(|n| n.checked_add(evidence.raw().r1().identity().len()))
        .and_then(|n| n.checked_add(64 * 1024))
        .ok_or(RuntimeError::CounterOverflow("owned record byte estimate"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment::adapters::MateAdapter;
    use crate::mapper::placement::discover_candidate_windows;
    use crate::mapper::policy::ProductionMappingPolicy;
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
        let index = SearchIndex::open(&artifact, SearchSpace::Dna, &reference).unwrap();
        let context = MapperRunContext {
            interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
            mode: AnalysisMode::Dna,
            reference: &reference,
            index: std::slice::from_ref(&index),
        };
        let batch = InputReader::new(vec![FastqInput::single(reads)], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = context.interpreter.interpret(raw);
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

    fn random_bases(state: &mut u64, n: usize) -> Vec<u8> {
        let mut next = || {
            *state = (*state)
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            b"ACGT"[(*state >> 33) as usize % 4]
        };
        (0..n).map(|_| next()).collect()
    }

    fn complement(base: u8) -> u8 {
        b"TGCA"[b"ACGT".iter().position(|&b| b == base).unwrap()]
    }

    /// Map a pair on a reference with a second copy that differs at the given
    /// positions of R1. `limited` tells which of the searches of the overlap
    /// and of the separated mates reports that it left something unexamined.
    /// Returns the margin of the competitor, the number of solved ones, and
    /// the MAPQ.
    fn map_near_copy(
        [locus, r1, r2]: [&[u8]; 3],
        differences: &[(usize, u8)],
        limited: [bool; 2],
        separate: bool,
    ) -> (i128, u64, u8) {
        let mut state = 5;
        let mut copy = locus.to_vec();
        let mut quality = vec![b'I'; r1.len()];
        for &(at, phred) in differences {
            copy[at] = complement(copy[at]);
            quality[at] = b'!' + phred;
        }
        // Domains are dropped only if there are at least three.
        let mut distant = copy.clone();
        for at in [12, 30, 48] {
            distant[at] = complement(distant[at]);
        }
        let mut bases = random_bases(&mut state, 1500);
        for copy in [locus, &copy, &distant] {
            bases.extend(copy);
            bases.extend(random_bases(&mut state, 1500));
        }
        let dir = tempfile::tempdir().unwrap();
        let path = |name: &str| dir.path().join(name);
        std::fs::write(path("ref.fa"), [b">chr1\n", &bases[..], b"\n"].concat()).unwrap();
        let record = |bases: &[u8], quality: &[u8]| {
            [b"@fragment\n", bases, b"\n+\n", quality, b"\n"].concat()
        };
        std::fs::write(path("1.fq"), record(r1, &quality)).unwrap();
        std::fs::write(path("2.fq"), record(r2, &vec![b'I'; r2.len()])).unwrap();
        prepare_reference(&path("ref.fa"), &path("ref")).unwrap();
        let reference = CanonicalReference::open(&path("ref")).unwrap();
        let index = SearchIndex::open(&path("ref"), SearchSpace::Dna, &reference).unwrap();
        let context = MapperRunContext {
            interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
            mode: AnalysisMode::Dna,
            reference: &reference,
            index: std::slice::from_ref(&index),
        };
        let source = FastqInput::paired(path("1.fq"), path("2.fq"));
        let batch = InputReader::new(vec![source], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = context.interpreter.interpret(raw);
        let open = interpretation.without_direct_overlap().unwrap();
        let memory = MemoryBudget::new(64 << 20).unwrap();
        let discover = |evidence: FragmentEvidenceView<'_, '_>, limited: bool| {
            let (index, mode) = (context.index, context.mode);
            let mut windows =
                discover_candidate_windows(evidence, &reference, index, mode, &memory, 0).unwrap();
            assert!(!windows.search_limited);
            windows.search_limited = limited;
            windows
        };
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        let mut config = super::super::tests::config(memory.limit_bytes());
        config.score_policy =
            ProductionMappingPolicy::for_reference(context.mode, bases.len() as u64).score;
        let searched_apart = std::cell::Cell::new(false);
        let mapped = map_fragment(
            evidence,
            Some(discover(evidence, limited[0])),
            Some(FragmentEvidenceView::new(raw, &open)),
            |evidence| {
                searched_apart.set(true);
                Ok(Some(discover(evidence, limited[1])))
            },
            context,
            config,
            &mut FinalizerScratch::new(),
            &memory,
            0,
        )
        .unwrap();
        assert_eq!(searched_apart.get(), separate);
        let record = mapped.record.as_record();
        assert_eq!(record.physical.fragment_length.is_none(), separate);
        if separate {
            let ranges = || record.sources.iter().map(|source| source.reference_range());
            assert_eq!(ranges().next().unwrap().start, 1500);
            assert_eq!(ranges().next_back().unwrap().end, 1500 + locus.len() as u64);
        }
        let [source] = &mapped.record.evidence().sources[..] else {
            panic!("one source expected");
        };
        let evidence = source.evidence;
        let second = evidence.best_competitor_score.unwrap();
        (
            crate::mapper::mapq::margin_phred(evidence.best_score, second),
            evidence.observed_competitors,
            evidence.mapq(record.search_limited, record.equal_best_distinct_identity),
        )
    }

    fn reverse_complement(bases: &[u8]) -> Vec<u8> {
        bases.iter().rev().map(|&b| complement(b)).collect()
    }

    /// Qualities at the differences that put the other copy so many Phred
    /// behind.
    const MARGINS: [(i128, [(usize, u8); 4]); 3] = [
        (60, [(20, 40), (40, 40), (55, 13), (62, 0)]),
        (69, [(20, 40), (40, 40), (55, 40), (62, 3)]),
        (70, [(20, 40), (40, 40), (55, 16), (62, 4)]),
    ];

    #[test]
    fn a_limit_of_either_search_counts_for_both() {
        // A repeat at both inner ends looks like an overlap of the mates.
        let mut state = 7;
        let [left, repeat, middle, right] = [70, 40, 60, 70].map(|n| random_bases(&mut state, n));
        let locus = [&left[..], &repeat, &middle, &repeat, &right].concat();
        let r2 = reverse_complement(&locus[locus.len() - 110..]);
        let solved = MARGINS.map(|(margin, differences)| {
            let map =
                |limited| map_near_copy([&locus, &locus[..110], &r2], &differences, limited, true);
            let expected = map([true, true]);
            assert_eq!((expected.0, i128::from(expected.2)), (margin, margin - 10));
            assert_eq!(map([true, false]), expected, "margin {margin}");
            assert_eq!(map([false, true]), expected, "margin {margin}");
            expected.1
        });
        // Retained witness counts need not change when the margin reaches the MAPQ cap.
        assert!(solved.iter().all(|&count| count > 0));
        assert_eq!(solved[0], solved[1]);
    }

    #[test]
    fn homologous_ends_shorter_than_the_reads_are_recovered_by_separate_search() {
        // Both outer ends of the fragment start with the same genomic copy
        // in fragment order. Treating the copies as one overlap clips 15
        // bases of genuine template from each read.
        let mut state = 41;
        let repeat = random_bases(&mut state, 65);
        let middle = random_bases(&mut state, 110);
        let locus = [&repeat[..], &middle, &repeat].concat();
        let r2 = reverse_complement(&locus[locus.len() - 80..]);
        map_near_copy([&locus, &locus[..80], &r2], &MARGINS[0].1, [false; 2], true);
    }

    #[test]
    fn a_trimmed_overlap_below_the_mapping_floor_only_falls_back_without_adapter_support() {
        use crate::fragment_record::PhysicalResolution;

        const READ_LENGTH: usize = 80;
        let mut seed = 41;
        let repeat = random_bases(&mut seed, 12);
        let inner = random_bases(&mut seed, 220);
        let locus = [repeat.as_slice(), &inner, &repeat].concat();
        let r1 = &locus[..READ_LENGTH];
        let r2 = reverse_complement(&locus[locus.len() - READ_LENGTH..]);
        let mut bases = random_bases(&mut seed, 1500);
        let start = bases.len();
        bases.extend(&locus);
        bases.extend(random_bases(&mut seed, 1500));

        let dir = tempfile::tempdir().unwrap();
        let path = |name: &str| dir.path().join(name);
        std::fs::write(path("ref.fa"), [b">chr1\n", &bases[..], b"\n"].concat()).unwrap();
        let record = |read: &[u8]| {
            [
                b"@fragment\n",
                read,
                b"\n+\n",
                &vec![b'I'; read.len()],
                b"\n",
            ]
            .concat()
        };
        std::fs::write(path("1.fq"), record(r1)).unwrap();
        std::fs::write(path("2.fq"), record(&r2)).unwrap();
        prepare_reference(&path("ref.fa"), &path("ref")).unwrap();
        let reference = CanonicalReference::open(&path("ref")).unwrap();
        let index = SearchIndex::open(&path("ref"), SearchSpace::Dna, &reference).unwrap();
        let batch = InputReader::new(vec![FastqInput::paired(path("1.fq"), path("2.fq"))], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();
        let memory = MemoryBudget::new(64 << 20).unwrap();
        let policy = ProductionMappingPolicy::for_reference(AnalysisMode::Dna, bases.len() as u64);
        let mut config = super::super::tests::config(memory.limit_bytes());
        config.score_policy = policy.score;
        config.search_policy.validity_floor = policy.validity_floor;

        for (adapter, trim, direct, found) in [
            (MateAdapter::None, 10, true, true),
            (MateAdapter::None, 12, true, true), // no retained overlap bases
            (MateAdapter::None, 80, true, false), // neither interpretation can place it
            (MateAdapter::Sequence(&r1[repeat.len()..]), 10, false, false),
        ] {
            let interpreter = FragmentInterpreter::new([adapter, MateAdapter::None])
                .with_primer_lengths([trim; 2]);
            let interpretation = interpreter.interpret(raw);
            let evidence = FragmentEvidenceView::new(raw, &interpretation);
            assert_eq!(evidence.physical_overlap(), Some(repeat.len()));
            assert_eq!(interpretation.without_direct_overlap().is_some(), direct);
            assert!(!can_exceed_floor(evidence, policy.validity_floor.score()));
            let workers = MappingWorkers {
                context: MapperRunContext {
                    interpreter,
                    mode: AnalysisMode::Dna,
                    reference: &reference,
                    index: std::slice::from_ref(&index),
                },
                config,
                memory: &memory,
                progress_reserve_bytes: 0,
                proto_stats: None,
                discovery_admission: DiscoveryAdmission::new(),
                cancelled: &AtomicBool::new(false),
            };
            let mapped = workers
                .map_record(raw, &mut WorkerScratch::default())
                .unwrap()
                .unwrap();
            let record = mapped.record.as_record();
            if found {
                let mut retained = [0; 2];
                for (raw, reference) in record.sources.iter().flat_map(|s| s.columns()) {
                    let Some(reference) = reference else {
                        continue;
                    };
                    for mate in [0, 1] {
                        let Some(raw) = raw[mate].filter(|&raw| raw >= u64::from(trim)) else {
                            continue;
                        };
                        let expected = match mate {
                            0 => start as u64 + raw,
                            _ => (start + locus.len() - 1) as u64 - raw,
                        };
                        assert_eq!(reference, expected, "mate {mate}, {raw}");
                        retained[mate] += 1;
                    }
                }
                assert_eq!(retained, [READ_LENGTH - trim as usize; 2]);
                assert_eq!(record.physical.fragment_length, None);
            } else {
                assert!(record.sources.is_empty());
                assert_eq!(record.physical.fragment_length, Some(repeat.len() as u64));
                assert_eq!(
                    record.physical.resolution,
                    if direct {
                        PhysicalResolution::DirectOverlap
                    } else {
                        PhysicalResolution::AdapterSupported
                    }
                );
            }
        }
    }

    /// Whether an overlap of two mates needs no second search, after the first
    /// bases of R1 were trimmed.
    fn is_settled(reference: &[u8], reads: [&[u8]; 2], trim: u32) -> bool {
        let dir = tempfile::tempdir().unwrap();
        let path = |name: &str| dir.path().join(name);
        std::fs::write(path("ref.fa"), [b">chr1\n", reference, b"\n"].concat()).unwrap();
        for (name, read) in ["1.fq", "2.fq"].into_iter().zip(reads) {
            let record = [
                b"@fragment\n",
                read,
                b"\n+\n",
                &vec![b'I'; read.len()],
                b"\n",
            ];
            std::fs::write(path(name), record.concat()).unwrap();
        }
        prepare_reference(&path("ref.fa"), &path("ref")).unwrap();
        let reference = CanonicalReference::open(&path("ref")).unwrap();
        let index = SearchIndex::open(&path("ref"), SearchSpace::Dna, &reference).unwrap();
        let batch = InputReader::new(vec![FastqInput::paired(path("1.fq"), path("2.fq"))], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
            .with_primer_lengths([trim, 0])
            .interpret(raw);
        assert!(interpretation.without_direct_overlap().is_some());
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        let memory = MemoryBudget::new(64 << 20).unwrap();
        let mode = AnalysisMode::Dna;
        let bases = reference.contigs().iter().map(|c| c.base_length).sum();
        let policy = ProductionMappingPolicy::for_reference(mode, bases);
        let windows = discover_candidate_windows(
            evidence,
            &reference,
            std::slice::from_ref(&index),
            mode,
            &memory,
            0,
        )
        .unwrap();
        let mut mapper = Mapper::new(
            windows,
            evidence,
            &reference,
            policy.score,
            policy.validity_floor.score(),
            &memory,
            0,
        )
        .unwrap();
        let found = mapper.search().unwrap();
        mapper.settled(&found)
    }

    /// A fragment of 180 bases in a longer reference.
    fn embedded_fragment() -> (Vec<u8>, Vec<u8>) {
        let mut state = 23;
        let [before, fragment, after] = [600, 180, 600].map(|n| random_bases(&mut state, n));
        ([&before[..], &fragment, &after].concat(), fragment)
    }

    /// The mates of a fragment, with these numbers of bases.
    fn mates(fragment: &[u8], [r1, r2]: [usize; 2]) -> [Vec<u8>; 2] {
        let r2 = &fragment[fragment.len() - r2..];
        [fragment[..r1].to_vec(), reverse_complement(r2)]
    }

    fn settled_pair(reference: &[u8], fragment: &[u8], lengths: [usize; 2], trim: u32) -> bool {
        let [r1, r2] = mates(fragment, lengths);
        is_settled(reference, [&r1, &r2], trim)
    }

    fn unalign(bases: &mut [u8]) {
        for base in bases {
            *base = complement(*base);
        }
    }

    #[test]
    fn an_unaligned_end_needs_enough_aligned_bases_of_its_own_mate() {
        // The mates share 60 bases, and each has read another 60 alone.
        let (reference, fragment) = embedded_fragment();
        for (aligned, settled) in [(60, true), (12, true), (11, false), (0, false)] {
            let unaligned = 60 - aligned;
            let mut start = fragment.clone();
            unalign(&mut start[..unaligned]);
            let mut end = fragment.clone();
            unalign(&mut end[180 - unaligned..]);
            for changed in [start, end] {
                let found = settled_pair(&reference, &changed, [120; 2], 0);
                assert_eq!(found, settled, "{aligned} aligned bases");
            }
        }
    }

    #[test]
    fn an_unaligned_end_of_a_mate_without_own_bases_is_no_reason() {
        let (reference, mut fragment) = embedded_fragment();
        unalign(&mut fragment[..20]);
        assert!(settled_pair(&reference, &fragment, [180; 2], 0));
        assert!(settled_pair(&reference, &fragment, [120, 180], 0));
        // Here R1 alone has read the unaligned bases.
        unalign(&mut fragment[20..55]);
        assert!(!settled_pair(&reference, &fragment, [180, 120], 0));
    }

    #[test]
    fn trimmed_bases_do_not_question_or_support_an_overlap() {
        let (reference, mut fragment) = embedded_fragment();
        unalign(&mut fragment[..50]);
        assert!(!settled_pair(&reference, &fragment, [120; 2], 0));
        // Leave enough mismatches to clip the retained end. A single
        // substitution can stay aligned and no longer triggers a retry.
        assert!(!settled_pair(&reference, &fragment, [120; 2], 47));
        assert!(settled_pair(&reference, &fragment, [120; 2], 49));
        assert!(settled_pair(&reference, &fragment, [120; 2], 50));
        // R1 keeps no base that R2 has not read.
        unalign(&mut fragment[50..65]);
        assert!(!settled_pair(&reference, &fragment, [120; 2], 59));
        assert!(settled_pair(&reference, &fragment, [120; 2], 60));
    }

    #[test]
    fn only_a_clear_ungapped_placement_can_settle_an_imperfect_match() {
        let (reference, mut fragment) = embedded_fragment();
        unalign(&mut fragment[..5]);
        let settled =
            |reference: &[u8], fragment: &[u8]| settled_pair(reference, fragment, [120; 2], 0);
        assert!(settled(&reference, &fragment));

        let mut mismatch = fragment.clone();
        unalign(&mut mismatch[90..91]);
        assert!(settled(&reference, &mismatch));

        let gap = [&fragment[..88], &fragment[91..]].concat();
        assert!(!settled(&reference, &gap));

        assert!(!settled(&reference.repeat(2), &fragment));

        // 40 bases from elsewhere leave R1 20 aligned bases of its own.
        let split = [&reference[100..140], &fragment[40..]].concat();
        assert!(!settled(&reference, &split));
    }

    #[test]
    fn a_short_mate_at_a_false_overlap_is_recovered_by_separate_search() {
        // R2 has read only five bases beyond the repeat that looks shared.
        let mut state = 7;
        let [left, repeat, middle, right] = [70, 60, 60, 5].map(|n| random_bases(&mut state, n));
        let locus = [&left[..], &repeat, &middle, &repeat, &right].concat();
        let r2 = reverse_complement(&locus[locus.len() - 65..]);
        let r1 = &locus[..130];
        map_near_copy([&locus, r1, &r2], &MARGINS[0].1, [false; 2], true);
    }

    #[test]
    fn an_overlap_allows_for_the_limits_of_a_later_search() {
        let mut state = 7;
        let locus = random_bases(&mut state, 180);
        let r2 = reverse_complement(&locus[70..]);
        for (margin, differences) in MARGINS {
            let (found, solved, mapq) = map_near_copy(
                [&locus, &locus[..110], &r2],
                &differences,
                [false; 2],
                false,
            );
            assert_eq!((found, mapq), (margin, 60));
            assert_eq!(solved, u64::from(margin < 70), "margin {margin}");
        }
    }
}
