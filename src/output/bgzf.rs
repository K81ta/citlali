//! Shared BGZF writer wrapper, deferred virtual-position indexing, and
//! memory/thread budgeting for parallel output compression.

use std::collections::VecDeque;
use std::io::{self, Write};
use std::num::NonZeroUsize;

use noodles_bgzf::{
    self as bgzf,
    io::{multithreaded_writer::LogicalPosition, writer::CompressionLevel},
    VirtualPosition,
};
use noodles_csi::binning_index::index::reference_sequence::bin::Chunk;

use crate::runtime::memory::{MemoryBudget, MemoryCredit};

/// Maximum background compression workers for a single BGZF writer.
pub(crate) const MAX_BGZF_WORKERS: usize = 16;

/// noodles uses thread::spawn for the writer and workers. Budget the usual
/// 2 MiB stack plus thread, channel and allocator overhead for each.
const THREAD_BYTES: usize = (2048 + 64) * 1024;
/// A recycled pair can retain its destination even while staging input.
/// zlib-rs compress_bound(65536) is 73737 bytes. Allow Vec growth up to
/// twice that bound when a short, flushed block precedes a full one.
const BUFFER_PAIR_BYTES: usize = (64 + 2 * 73) * 1024;
/// zlib-rs 0.6 uses 368 KiB of tables and buffers plus state and alignment.
/// noodles keeps the original encoder alive during a level-0 retry.
const DEFLATE_STATE_BYTES: usize = 448 * 1024;
type PendingEntry<Ctx> = (
    Ctx,
    LogicalPosition,
    LogicalPosition,
    Option<VirtualPosition>,
);

// noodles-bgzf 0.55 publishes each block size before recycling its buffer.
// Of 2w submitted blocks plus staging, the oldest block's start is known.
// Unresolved ends thus span at most 2w blocks, plus one crossing record.
// PAT always has three tabs, a newline and two numbers (at least six bytes),
// and BAM records are longer. Allow another drain interval per stream.
// Reserve once to avoid geometric growth and transient reallocation peaks.
const INDEX_SLOTS_PER_WORKER: usize =
    2 * (64_usize * 1024).div_ceil(6) + 1 + PENDING_DRAIN_INTERVAL;
// BAM has the larger context. Check the actual layout at queue construction.
const INDEXED_QUEUE_PER_WORKER_BYTES: usize = INDEX_SLOTS_PER_WORKER
    * size_of::<PendingEntry<Option<(usize, noodles_core::Position, noodles_core::Position, bool)>>>(
    );

/// Position returned by [`BgzfWriter::position`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum BgzfPosition {
    Virtual(VirtualPosition),
    Logical(LogicalPosition),
}

/// A BGZF writer that uses zero extra threads for single-threaded budgets and
/// `noodles-bgzf`'s [`bgzf::io::MultithreadedWriter`] when extra workers are admitted.
pub(crate) enum BgzfWriter<W>
where
    W: Write + Send + 'static,
{
    Single(bgzf::io::Writer<W>),
    Multi(bgzf::io::MultithreadedWriter<W>),
}

impl<W> BgzfWriter<W>
where
    W: Write + Send + 'static,
{
    /// Creates a BGZF writer with `worker_count` background compression workers.
    ///
    /// When `worker_count == 0`, uses single-threaded [`bgzf::io::Writer`] and
    /// spawns zero extra threads.
    pub(crate) fn new(
        inner: W,
        compression_level: u32,
        worker_count: usize,
        track_positions: bool,
    ) -> io::Result<Self> {
        let level = u8::try_from(compression_level)
            .ok()
            .and_then(CompressionLevel::new)
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "compression_level must be in 0..=9",
                )
            })?;
        match NonZeroUsize::new(worker_count) {
            None => Ok(Self::Single(
                bgzf::io::writer::Builder::default()
                    .set_compression_level(level)
                    .build_from_writer(inner),
            )),
            Some(workers) => Ok(Self::Multi(
                bgzf::io::multithreaded_writer::Builder::default()
                    .set_compression_level(level)
                    .set_worker_count(workers)
                    .track_positions(track_positions)
                    .build_from_writer(inner),
            )),
        }
    }

    pub(crate) fn position(&self) -> BgzfPosition {
        match self {
            Self::Single(writer) => BgzfPosition::Virtual(writer.virtual_position()),
            Self::Multi(writer) => BgzfPosition::Logical(writer.logical_position()),
        }
    }

    pub(crate) fn resolve_virtual_position(
        &mut self,
        position: LogicalPosition,
    ) -> Option<VirtualPosition> {
        match self {
            Self::Single(_) => None,
            Self::Multi(writer) => writer.resolve_virtual_position(position),
        }
    }

    pub(crate) fn try_finish(&mut self) -> io::Result<()> {
        match self {
            Self::Single(writer) => writer.try_finish(),
            Self::Multi(writer) => writer.try_finish(),
        }
    }

    pub(crate) fn finish(self) -> io::Result<W> {
        match self {
            Self::Single(writer) => writer.finish(),
            Self::Multi(writer) => writer.finish(),
        }
    }

    pub(crate) fn into_inner(self) -> W {
        match self {
            Self::Single(writer) => writer.into_inner(),
            Self::Multi(writer) => writer.into_inner(),
        }
    }

    #[cfg(test)]
    pub(crate) fn is_multithreaded(&self) -> bool {
        matches!(self, Self::Multi(_))
    }
}

impl<W> Write for BgzfWriter<W>
where
    W: Write + Send + 'static,
{
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            Self::Single(writer) => writer.write(buf),
            Self::Multi(writer) => writer.write(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Single(writer) => writer.flush(),
            Self::Multi(writer) => writer.flush(),
        }
    }
}

const PENDING_DRAIN_INTERVAL: usize = 256;

/// Deferred virtual-position queue for indexed BGZF streams (BAM and PAT).
///
/// `noodles_bgzf`'s `PositionResolver::resolve(pos)` drains cached block sizes
/// up to `pos.block_id()`, discarding earlier block IDs. Therefore this queue
/// always resolves `start` before `end` on the front entry, caches `start` if
/// `end` is not yet written, and pops only once both resolve.
pub(crate) struct PendingIndexQueue<Ctx> {
    entries: VecDeque<PendingEntry<Ctx>>,
    pushes_since_drain: usize,
}

impl<Ctx> PendingIndexQueue<Ctx> {
    pub(crate) fn new(workers: usize) -> io::Result<Self> {
        let mut entries = VecDeque::new();
        entries
            .try_reserve_exact(workers * INDEX_SLOTS_PER_WORKER)
            .map_err(io::Error::other)?;
        if entries.capacity() * size_of::<PendingEntry<Ctx>>()
            > workers * INDEXED_QUEUE_PER_WORKER_BYTES
        {
            return Err(io::Error::other("index queue exceeds BGZF reservation"));
        }
        Ok(Self {
            entries,
            pushes_since_drain: 0,
        })
    }

    pub(crate) fn push<W, E>(
        &mut self,
        writer: &mut BgzfWriter<W>,
        ctx: Ctx,
        start: BgzfPosition,
        end: BgzfPosition,
        mut on_resolved: impl FnMut(Ctx, Chunk) -> Result<(), E>,
        on_full: impl FnOnce() -> E,
    ) -> Result<(), E>
    where
        W: Write + Send + 'static,
    {
        match (start, end) {
            (BgzfPosition::Virtual(start_vp), BgzfPosition::Virtual(end_vp)) => {
                on_resolved(ctx, Chunk::new(start_vp, end_vp))
            }
            (BgzfPosition::Logical(start_lp), BgzfPosition::Logical(end_lp)) => {
                if self.entries.len() == self.entries.capacity() {
                    self.drain_ready(writer, &mut on_resolved)?;
                    if self.entries.len() == self.entries.capacity() {
                        return Err(on_full());
                    }
                }
                self.entries.push_back((ctx, start_lp, end_lp, None));
                self.pushes_since_drain += 1;
                if self.pushes_since_drain >= PENDING_DRAIN_INTERVAL {
                    self.pushes_since_drain = 0;
                    self.drain_ready(writer, on_resolved)?;
                }
                Ok(())
            }
            _ => unreachable!("start and end positions must come from the same BgzfWriter"),
        }
    }

    pub(crate) fn drain_ready<W, E>(
        &mut self,
        writer: &mut BgzfWriter<W>,
        mut on_resolved: impl FnMut(Ctx, Chunk) -> Result<(), E>,
    ) -> Result<(), E>
    where
        W: Write + Send + 'static,
    {
        while let Some(front) = self.entries.front_mut() {
            let start_vp = match front.3 {
                Some(vp) => vp,
                None => match writer.resolve_virtual_position(front.1) {
                    Some(vp) => {
                        front.3 = Some(vp);
                        vp
                    }
                    None => break,
                },
            };
            let Some(end_vp) = writer.resolve_virtual_position(front.2) else {
                break;
            };
            let (ctx, _, _, _) = self.entries.pop_front().expect("front entry exists");
            on_resolved(ctx, Chunk::new(start_vp, end_vp))?;
        }
        Ok(())
    }

    /// Drains all remaining entries after `writer.try_finish()` has completed.
    pub(crate) fn drain_all<W, E>(
        &mut self,
        writer: &mut BgzfWriter<W>,
        on_resolved: impl FnMut(Ctx, Chunk) -> Result<(), E>,
        on_unresolved: impl FnOnce() -> E,
    ) -> Result<(), E>
    where
        W: Write + Send + 'static,
    {
        self.drain_ready(writer, on_resolved)?;
        if !self.entries.is_empty() {
            return Err(on_unresolved());
        }
        Ok(())
    }
}

/// Converts the background thread budget of one BGZF stream into a worker count.
/// The caller is already accounted for. Parallel compression needs one
/// dedicated writer thread in addition to its compression workers.
pub(crate) fn workers_for_background_threads(background_threads: usize) -> usize {
    background_threads.saturating_sub(1).min(MAX_BGZF_WORKERS)
}

/// Explicit memory estimate for a multithreaded BGZF writer with `worker_count`
/// compression workers (plus 1 writer thread). Returns `0` for `worker_count == 0`.
pub(crate) fn multithreaded_worker_memory_bytes(worker_count: usize, indexed: bool) -> usize {
    if worker_count == 0 {
        return 0;
    }
    // Two in-flight pairs per worker and one staging pair per stream.
    let writer = THREAD_BYTES + BUFFER_PAIR_BYTES;
    let per_worker = THREAD_BYTES
        + 2 * BUFFER_PAIR_BYTES
        + 2 * DEFLATE_STATE_BYTES
        + if indexed {
            INDEXED_QUEUE_PER_WORKER_BYTES
        } else {
            0
        };
    writer.saturating_add(worker_count.saturating_mul(per_worker))
}

/// Scales `desired_workers` down gracefully (all the way to `0` = single-threaded)
/// so parallel compression never fails `MemoryBudget` admission under tight `--mem`.
pub(crate) fn acquire_worker_memory(
    budget: &MemoryBudget,
    desired_workers: usize,
    indexed: bool,
    headroom_bytes: usize,
) -> (usize, Option<MemoryCredit>) {
    let limit = budget.limit_bytes();
    for workers in (1..=desired_workers).rev() {
        let bytes = multithreaded_worker_memory_bytes(workers, indexed);
        if bytes
            .checked_add(headroom_bytes)
            .is_none_or(|total| total > limit)
        {
            continue;
        }
        if let Ok(Some(credit)) = budget.try_acquire_now(bytes, headroom_bytes) {
            return (workers, Some(credit));
        }
    }
    (0, None)
}

/// Reserves one thread for the shared caller, then partitions the background
/// threads among `[cx_report, cpg_report, coverage, merged_coverage]`.
///
/// Inactive tables receive `0`. An active table assigned `1` uses the shared
/// caller only. An assignment of `b >= 2` spawns `b - 1` workers and one writer.
pub(crate) fn partition_table_threads(total_budget: usize, active: [bool; 4]) -> [usize; 4] {
    let background_threads = total_budget.saturating_sub(1);
    let mut budgets = [0_usize; 4];
    let mut active_indices = Vec::with_capacity(4);
    for (i, is_active) in active.into_iter().enumerate() {
        if is_active {
            budgets[i] = 1;
            active_indices.push(i);
        }
    }
    if active_indices.is_empty() || background_threads < 2 {
        return budgets;
    }
    let max_per_table = MAX_BGZF_WORKERS + 1;
    if active_indices.len() == 1 {
        budgets[active_indices[0]] = background_threads.min(max_per_table);
        return budgets;
    }

    let mut remaining = background_threads;

    // Prioritize cx_report (index 0): give it up to 4 threads before funding
    // secondary tables so the largest table does not become the bottleneck.
    if active[0] && remaining >= 2 {
        let grant = remaining.min(4);
        budgets[0] = grant;
        remaining -= grant;
    }

    // Grant 2 threads (1 worker + 1 writer) to remaining active tables in priority order.
    for &idx in &active_indices {
        if budgets[idx] >= 2 {
            continue;
        }
        if remaining >= 2 {
            budgets[idx] = 2;
            remaining -= 2;
        }
    }

    // Distribute any leftover threads to already-multithreaded tables in priority order.
    while remaining > 0 {
        let mut progressed = false;
        for &idx in &active_indices {
            if remaining == 0 {
                break;
            }
            if budgets[idx] >= 2 && budgets[idx] < max_per_table {
                budgets[idx] += 1;
                remaining -= 1;
                progressed = true;
            }
        }
        if !progressed {
            break;
        }
    }

    budgets
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn budget_to_workers_and_memory_downscaling() {
        assert_eq!(workers_for_background_threads(0), 0);
        assert_eq!(workers_for_background_threads(1), 0);
        assert_eq!(workers_for_background_threads(2), 1);
        assert_eq!(workers_for_background_threads(100), MAX_BGZF_WORKERS);

        // BAM, PAT and a lone table have the same budget after reserving the caller.
        for (total, expected_workers) in [(1, 0), (2, 0), (4, 2), (8, 6)] {
            let table_background = partition_table_threads(total, [false, true, false, false])[1];
            for budget in [total - 1, table_background] {
                let workers = workers_for_background_threads(budget);
                assert_eq!(workers, expected_workers);
                let writer = usize::from(workers > 0);
                assert!(1 + workers + writer <= total);
            }
        }

        // Tight budget smaller than 1 worker gracefully scales to 0 (Single) without error.
        let tiny = MemoryBudget::new(512 * 1024).unwrap();
        let (workers, credit) = acquire_worker_memory(&tiny, 4, true, 0);
        assert_eq!(workers, 0);
        assert!(credit.is_none());
        assert_eq!(tiny.snapshot().current_bytes, 0);

        // Budget fitting 2 workers but not 4 scales down to 2 and accounts for memory cleanly.
        let two_worker_bytes = multithreaded_worker_memory_bytes(2, true);
        let four_worker_bytes = multithreaded_worker_memory_bytes(4, true);
        assert!(two_worker_bytes < four_worker_bytes);
        let medium = MemoryBudget::new(two_worker_bytes + 64 * 1024).unwrap();
        let (workers, credit) = acquire_worker_memory(&medium, 4, true, 0);
        assert_eq!(workers, 2);
        let credit = credit.expect("admitted 2 workers");
        assert_eq!(credit.bytes(), two_worker_bytes);
        assert_eq!(medium.snapshot().current_bytes, two_worker_bytes);
        assert!(medium.snapshot().peak_bytes <= medium.limit_bytes());
        drop(credit);
        assert_eq!(medium.snapshot().current_bytes, 0);

        // Single-threaded writer spawns zero extra threads.
        let single = BgzfWriter::new(Vec::new(), 6, 0, true).unwrap();
        assert!(!single.is_multithreaded());
        let multi = BgzfWriter::new(Vec::new(), 6, 1, true).unwrap();
        assert!(multi.is_multithreaded());
    }

    #[test]
    fn admission_preserves_headroom_or_falls_back_to_serial() {
        let headroom = 4096;
        for indexed in [false, true] {
            let one = multithreaded_worker_memory_bytes(1, indexed);
            // Two stacks, three src/dst pairs and two simultaneous deflaters.
            assert!(one >= 4 * 1024 * 1024 + 3 * (65536 + 73737) + 2 * 368 * 1024);
            let budget = MemoryBudget::new(one + headroom).unwrap();
            let (workers, credit) = acquire_worker_memory(&budget, 2, indexed, headroom);
            assert_eq!(workers, 1);
            assert_eq!(credit.unwrap().bytes(), one);
            assert_eq!(budget.snapshot().current_bytes, 0);

            let (workers, credit) = acquire_worker_memory(&budget, 2, indexed, headroom + 1);
            assert_eq!(workers, 0);
            assert!(credit.is_none());
            let writer = BgzfWriter::new(Vec::new(), 6, workers, indexed).unwrap();
            assert!(!writer.is_multithreaded());
            assert_eq!(budget.snapshot().current_bytes, 0);
        }
    }

    #[test]
    fn incompressible_full_blocks_match_level_zero_and_round_trip() {
        use std::io::Read;

        // Fill whole noodles blocks, excluding header, trailer and stored-block overhead.
        let mut state = 1_u32;
        let input: Vec<_> = (0..6 * (65536 - 18 - 8 - 15))
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 17;
                state ^= state << 5;
                state as u8
            })
            .collect();
        let encode = |level, workers| {
            let mut writer = BgzfWriter::new(Vec::new(), level, workers, false).unwrap();
            writer.write_all(&input).unwrap();
            writer.finish().unwrap()
        };
        let stored = encode(0, 0);
        for workers in [0, 1, 2] {
            let compressed = encode(6, workers);
            assert!(compressed == stored);
            let mut decoded = Vec::new();
            bgzf::io::Reader::new(&compressed[..])
                .read_to_end(&mut decoded)
                .unwrap();
            assert!(decoded == input);
        }
    }

    #[test]
    fn table_thread_partitioning_respects_cap_and_priority() {
        let spawned = |budgets: [usize; 4]| -> usize {
            budgets
                .into_iter()
                .map(|budget| {
                    let workers = workers_for_background_threads(budget);
                    workers + usize::from(workers > 0)
                })
                .sum()
        };

        for total in [1, 2, 3, 4, 6, 8, 12, 16] {
            for mask in 1_u8..16 {
                let active = [mask & 1 != 0, mask & 2 != 0, mask & 4 != 0, mask & 8 != 0];
                let budgets = partition_table_threads(total, active);
                assert!(
                    spawned(budgets) < total,
                    "total={total}, active={active:?}, budgets={budgets:?}"
                );
                for i in 0..4 {
                    if !active[i] {
                        assert_eq!(budgets[i], 0);
                    } else {
                        assert!(budgets[i] >= 1);
                    }
                }
            }
        }

        // Verify expected priority allocations when all 4 tables are active.
        assert_eq!(partition_table_threads(1, [true; 4]), [1, 1, 1, 1]);
        assert_eq!(partition_table_threads(2, [true; 4]), [1, 1, 1, 1]);
        assert_eq!(partition_table_threads(4, [true; 4]), [3, 1, 1, 1]);
        assert_eq!(partition_table_threads(8, [true; 4]), [5, 2, 1, 1]);
    }

    #[test]
    fn dense_pat_queue_stays_within_credit_while_first_block_is_delayed() {
        use noodles_core::Position;
        use std::sync::mpsc;

        struct DelayedSink(Option<mpsc::Receiver<()>>);
        impl Write for DelayedSink {
            fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
                if let Some(start) = self.0.take() {
                    start
                        .recv_timeout(std::time::Duration::from_secs(10))
                        .map_err(io::Error::other)?;
                }
                Ok(buf.len())
            }

            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }

        let budget = MemoryBudget::new(multithreaded_worker_memory_bytes(1, true)).unwrap();
        let (workers, credit) = acquire_worker_memory(&budget, 1, true, 0);
        assert_eq!(workers, 1);
        let credit = credit.unwrap();
        let (release, wait) = mpsc::channel();
        let mut writer = BgzfWriter::new(DelayedSink(Some(wait)), 1, workers, true).unwrap();
        let mut queue = PendingIndexQueue::<(usize, Position)>::new(workers).unwrap();
        let mut resolved = 0;
        let mut record = |_, _| {
            resolved += 1;
            Ok::<_, ()>(())
        };
        // Fill both in-flight buffers and most of staging without a recycle.
        for _ in 0..24_000 {
            let start = writer.position();
            writer.write_all(b"1\t1\tC\t1\n").unwrap();
            let end = writer.position();
            queue
                .push(
                    &mut writer,
                    (0, Position::MIN),
                    start,
                    end,
                    &mut record,
                    || (),
                )
                .unwrap();
        }
        let pending = queue.entries.len();
        let entry_bytes = size_of::<PendingEntry<(usize, Position)>>();
        let allocated = queue.entries.capacity() * entry_bytes;
        release.send(()).unwrap();
        assert!(pending * entry_bytes > 256 * 1024);
        assert!(allocated + multithreaded_worker_memory_bytes(workers, false) <= credit.bytes());
        assert!(credit.bytes() <= budget.limit_bytes());
        writer.try_finish().unwrap();
        queue.drain_all(&mut writer, record, || ()).unwrap();
        assert_eq!(resolved, 24_000);
    }

    #[test]
    fn pending_index_queue_matches_single_threaded_across_block_boundaries() {
        // Write enough records to cross multiple 64 KiB BGZF blocks, including records
        // that straddle block boundaries so `start` resolves before `end`.
        let records: Vec<Vec<u8>> = (0..4000)
            .map(|i| format!("record-{i:06}-{}\n", "ACGT".repeat(16)).into_bytes())
            .collect();

        let run = |workers: usize| -> (Vec<u8>, Vec<(usize, Chunk)>) {
            let mut writer = BgzfWriter::new(Vec::new(), 6, workers, true).unwrap();
            let mut queue = PendingIndexQueue::new(workers).unwrap();
            let mut chunks = Vec::new();
            for (idx, payload) in records.iter().enumerate() {
                let start = writer.position();
                writer.write_all(payload).unwrap();
                let end = writer.position();
                queue
                    .push(
                        &mut writer,
                        idx,
                        start,
                        end,
                        |id, chunk| {
                            chunks.push((id, chunk));
                            Ok::<(), ()>(())
                        },
                        || (),
                    )
                    .unwrap();
            }
            writer.try_finish().unwrap();
            queue
                .drain_all(
                    &mut writer,
                    |id, chunk| {
                        chunks.push((id, chunk));
                        Ok::<(), ()>(())
                    },
                    || (),
                )
                .unwrap();
            (writer.into_inner(), chunks)
        };

        let (single_bytes, single_chunks) = run(0);
        for workers in [1, 2, 4] {
            let (multi_bytes, multi_chunks) = run(workers);
            assert_eq!(
                multi_bytes, single_bytes,
                "bytes differ for workers={workers}"
            );
            assert_eq!(
                multi_chunks, single_chunks,
                "chunks differ for workers={workers}"
            );
        }
    }
}
