//! Byte-bounded external merge sort for post-mapping pipelines.
//!
//! The sorter owns ordering, temporary spill lifecycle, run-level integrity
//! checks, and memory/spill accounting. Consumer-specific grouping, BAM
//! projection, and methylation semantics stay outside this module.

use std::cmp::Ordering;
use std::collections::{BinaryHeap, TryReserveError};
use std::error::Error;
use std::fmt;
use std::fs::{self, File};
use std::io::{self, Read, Write};
use std::marker::PhantomData;
use std::mem::size_of;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering as AtomicOrdering};

use crc32fast::Hasher;
use postcard::{ser_flavors::Flavor, Error as EncodeError};
use rayon::prelude::ParallelSliceMut;
use serde::Serialize;
use tempfile::{Builder, TempDir};

use crate::runtime::memory::{MemoryAccount, MemoryBudget, MemoryCredit, MemoryError};

const PARALLEL_RUN_RECORDS: usize = 4096;
const FRAME_HEADER_BYTES: usize = 20;
const FRAME_TRAILER_BYTES: usize = 4;
const COPY_BUFFER_BYTES: usize = 16 * 1024;
const BLOCK_BYTES: usize = 128 * 1024;
const BLOCK_HEADER: usize = 16;
const ADAPTIVE_FAN_IN: usize = 64;
/// A merge may use this part of the files that the process may open. The rest
/// is for the reference, the outputs and the merges and spills of other sorts.
const OPEN_FILES_DIVISOR: u64 = 4;

/// Tracks live and peak bytes held by completed external-sort spill files.
#[derive(Debug, Default)]
pub struct SpillDiskTracker {
    current_bytes: AtomicU64,
    high_water_bytes: AtomicU64,
}

impl SpillDiskTracker {
    pub const fn new() -> Self {
        Self {
            current_bytes: AtomicU64::new(0),
            high_water_bytes: AtomicU64::new(0),
        }
    }

    pub(crate) fn add_bytes(&self, bytes: u64) {
        let previous = self.current_bytes.fetch_add(bytes, AtomicOrdering::Relaxed);
        self.high_water_bytes
            .fetch_max(previous.saturating_add(bytes), AtomicOrdering::Relaxed);
    }

    pub(crate) fn remove_bytes(&self, bytes: u64) {
        let previous = self.current_bytes.fetch_sub(bytes, AtomicOrdering::Relaxed);
        debug_assert!(previous >= bytes);
    }

    pub fn high_water_bytes(&self) -> u64 {
        self.high_water_bytes.load(AtomicOrdering::Relaxed)
    }
}

/// Consumer adapter for ordering and spill payload encoding.
///
/// Keys are compared lexicographically. Equal key/tie pairs are ordered by the
/// stable source ordinal assigned by this sorter.
pub trait SortRecordCodec<R> {
    fn encode_sort_key(&self, record: &R, output: &mut SortEncoder<'_>) -> Result<(), EncodeError>;
    fn encode_tie_key(
        &self,
        _record: &R,
        _output: &mut SortEncoder<'_>,
    ) -> Result<(), EncodeError> {
        Ok(())
    }
    fn encode_record(&self, record: &R, output: &mut SortEncoder<'_>) -> Result<(), EncodeError>;
    /// Use the sort key in place of a separate encoded record.
    ///
    /// When true, the sorter skips `encode_record` and passes the key to
    /// `decode_record`. The key must describe the entire record.
    fn record_is_sort_key(&self) -> bool {
        false
    }
    /// Owned decoding for `finish`. Codecs that need more than the payload
    /// can instead use `finish_borrowed` and decode directly in the sink.
    fn decode_record(&self, _encoded: &[u8]) -> Result<R, String> {
        Err("this codec requires finish_borrowed".to_owned())
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ExternalSortConfig {
    pub temp_root: PathBuf,
    pub run_budget_divisor: usize,
    /// Maximum width, or 64 for automatic sizing by memory and file limits.
    pub merge_fan_in: usize,
}

#[derive(Debug)]
pub enum ExternalSortError {
    Cancelled,
    Configuration(String),
    Codec(String),
    Sink(String),
    Memory(MemoryError),
    Allocation(TryReserveError),
    Io {
        operation: &'static str,
        path: PathBuf,
        source: io::Error,
    },
    CorruptSpill {
        path: PathBuf,
        detail: String,
    },
    CounterOverflow(&'static str),
}

impl fmt::Display for ExternalSortError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Cancelled => f.write_str("external sort cancelled"),
            Self::Configuration(message) => {
                write!(f, "invalid external-sort configuration: {message}")
            }
            Self::Codec(message) => write!(f, "external-sort codec error: {message}"),
            Self::Sink(message) => write!(f, "external-sort sink error: {message}"),
            Self::Memory(error) => write!(f, "external-sort memory error: {error}"),
            Self::Allocation(error) => write!(f, "allocate external-sort buffer: {error}"),
            Self::Io {
                operation,
                path,
                source,
            } => write!(
                f,
                "external-sort {operation} failed for {}: {source}",
                path.display()
            ),
            Self::CorruptSpill { path, detail } => write!(
                f,
                "external-sort spill {} is invalid: {detail}",
                path.display()
            ),
            Self::CounterOverflow(name) => write!(f, "external-sort {name} overflow"),
        }
    }
}

impl Error for ExternalSortError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            Self::Memory(error) => Some(error),
            Self::Allocation(error) => Some(error),
            Self::Io { source, .. } => Some(source),
            _ => None,
        }
    }
}

impl From<MemoryError> for ExternalSortError {
    fn from(value: MemoryError) -> Self {
        Self::Memory(value)
    }
}

struct BufferedRecord {
    ordinal: u64,
    start: usize,
    key_end: usize,
    tie_end: usize,
    end: usize,
}

impl BufferedRecord {
    fn key<'a>(&self, buffer: &'a [u8]) -> &'a [u8] {
        &buffer[self.start..self.key_end]
    }

    fn tie<'a>(&self, buffer: &'a [u8]) -> &'a [u8] {
        &buffer[self.key_end..self.tie_end]
    }

    fn payload<'a>(&self, buffer: &'a [u8]) -> &'a [u8] {
        &buffer[self.tie_end..self.end]
    }
}

struct RunBuffer {
    data: Vec<u8>,
    records: Vec<BufferedRecord>,
    credit: MemoryAccount,
}

fn sort_run<T: Send>(
    records: &mut [T],
    budget: &MemoryBudget,
    compare: impl Fn(&T, &T) -> Ordering + Send + Sync,
) {
    if records.len() >= PARALLEL_RUN_RECORDS
        && let Some(pool) = budget.sort_pool()
    {
        pool.install(|| records.par_sort_unstable_by(compare));
    } else {
        records.sort_unstable_by(compare);
    }
}

impl RunBuffer {
    fn new(memory_budget: &MemoryBudget) -> Self {
        Self {
            data: Vec::new(),
            records: Vec::new(),
            credit: MemoryAccount::new(memory_budget, 0),
        }
    }

    fn sort(&mut self) {
        let data = &self.data;
        // The source ordinal breaks all ties, so sorting needs no stability buffer.
        sort_run(&mut self.records, &self.credit.budget, |left, right| {
            compare_order(
                left.key(data),
                left.tie(data),
                left.ordinal,
                right.key(data),
                right.tie(data),
                right.ordinal,
            )
        });
    }

    fn append<R>(
        &mut self,
        codec: &impl SortRecordCodec<R>,
        record: &R,
        ordinal: u64,
        limit: usize,
    ) -> Result<(), BufferError> {
        if self.records.len() == self.records.capacity() {
            grow_buffer(&mut self.records, 1, &mut self.credit, limit)?;
        }
        let start = self.data.len();
        let mut output = SortEncoder {
            data: &mut self.data,
            credit: &mut self.credit,
            limit,
            failure: None,
        };
        let encoded: Result<_, EncodeError> = (|| {
            codec.encode_sort_key(record, &mut output)?;
            let key_end = output.data.len();
            codec.encode_tie_key(record, &mut output)?;
            let tie_end = output.data.len();
            if !codec.record_is_sort_key() {
                codec.encode_record(record, &mut output)?;
            }
            Ok(BufferedRecord {
                ordinal,
                start,
                key_end,
                tie_end,
                end: output.data.len(),
            })
        })();
        match encoded {
            Ok(record) => {
                self.records.push(record);
                Ok(())
            }
            Err(error) => {
                let failure = output.failure.unwrap_or_else(|| {
                    BufferError::Fatal(ExternalSortError::Codec(error.to_string()))
                });
                self.data.truncate(start);
                Err(failure)
            }
        }
    }
}

enum BufferError {
    Full { required_bytes: usize },
    Fatal(ExternalSortError),
}

#[cold]
fn grow_buffer<T>(
    buffer: &mut Vec<T>,
    additional: usize,
    credit: &mut MemoryAccount,
    limit: usize,
) -> Result<(), BufferError> {
    let required = buffer.len().saturating_add(additional);
    let capacity = buffer.capacity();
    let old_bytes = credit.accounted_bytes;
    let required_bytes =
        old_bytes.saturating_add((required - capacity).saturating_mul(size_of::<T>()));
    if required_bytes > limit {
        return Err(BufferError::Full { required_bytes });
    }

    // Grow geometrically on large runs, limiting slack as the run fills.
    let spare = (capacity / 2).min((limit / 16) / size_of::<T>());
    let preferred = required_bytes
        .saturating_add(spare * size_of::<T>())
        .min(limit);
    let preferred = old_bytes + (preferred - old_bytes) / size_of::<T>() * size_of::<T>();
    match credit.ensure(preferred) {
        Ok(()) => {}
        Err(MemoryError::MemoryUnavailable { .. }) if preferred != required_bytes => {
            credit
                .ensure(required_bytes)
                .map_err(|error| BufferError::Fatal(error.into()))?;
        }
        Err(error) => return Err(BufferError::Fatal(error.into())),
    }
    let added = (credit.accounted_bytes - old_bytes) / size_of::<T>();
    if let Err(error) = buffer.try_reserve_exact(capacity + added - buffer.len()) {
        credit
            .ensure(old_bytes)
            .expect("decreasing a credit cannot fail");
        return Err(BufferError::Fatal(ExternalSortError::Allocation(error)));
    }
    Ok(())
}

/// Writes the key, tie key, and payload directly into the admitted run storage.
pub struct SortEncoder<'a> {
    data: &'a mut Vec<u8>,
    credit: &'a mut MemoryAccount,
    limit: usize,
    failure: Option<BufferError>,
}

impl SortEncoder<'_> {
    #[inline]
    pub fn extend(&mut self, bytes: &[u8]) -> Result<(), EncodeError> {
        if bytes.len() > self.data.capacity() - self.data.len() {
            self.grow(bytes.len())?;
        }
        self.data.extend_from_slice(bytes);
        Ok(())
    }

    #[inline]
    pub fn push(&mut self, byte: u8) -> Result<(), EncodeError> {
        if self.data.len() == self.data.capacity() {
            self.grow(1)?;
        }
        self.data.push(byte);
        Ok(())
    }

    #[cold]
    fn grow(&mut self, additional: usize) -> Result<(), EncodeError> {
        grow_buffer(self.data, additional, self.credit, self.limit).map_err(|error| {
            self.failure = Some(error);
            EncodeError::SerializeBufferFull
        })
    }

    pub fn postcard(&mut self, record: &impl Serialize) -> Result<(), EncodeError> {
        postcard::serialize_with_flavor(record, self)
    }
}

impl Flavor for &mut SortEncoder<'_> {
    type Output = ();

    #[inline]
    fn try_extend(&mut self, bytes: &[u8]) -> Result<(), EncodeError> {
        self.extend(bytes)
    }

    #[inline]
    fn try_push(&mut self, byte: u8) -> Result<(), EncodeError> {
        self.push(byte)
    }

    fn finalize(self) -> Result<(), EncodeError> {
        Ok(())
    }
}

#[derive(Clone)]
struct RunMeta {
    path: PathBuf,
    record_count: u64,
    byte_len: u64,
    max_head_bytes: usize,
    max_payload_bytes: usize,
    max_body_bytes: usize,
    max_block: usize,
    max_compressed: usize,
}

struct Workspace<'a> {
    dir: Option<TempDir>,
    path: PathBuf,
    tracker: &'a SpillDiskTracker,
    live_bytes: u64,
}

impl<'a> Workspace<'a> {
    fn create(root: &Path, tracker: &'a SpillDiskTracker) -> Result<Self, ExternalSortError> {
        fs::create_dir_all(root).map_err(|source| io_error("create temp root", root, source))?;
        let dir = Builder::new()
            .prefix("citlali-sort-")
            .tempdir_in(root)
            .map_err(|source| io_error("create temp workspace", root, source))?;
        let path = dir.path().to_path_buf();
        Ok(Self {
            dir: Some(dir),
            path,
            tracker,
            live_bytes: 0,
        })
    }

    fn run_path(&self, generation: u32, index: u64) -> PathBuf {
        self.path.join(format!("g{generation:04}-r{index:08}.run"))
    }

    fn register(&mut self, bytes: u64) {
        self.live_bytes += bytes;
        self.tracker.add_bytes(bytes);
    }

    fn remove(&mut self, run: &RunMeta) -> Result<(), ExternalSortError> {
        fs::remove_file(&run.path).map_err(|source| io_error("remove spill", &run.path, source))?;
        debug_assert!(self.live_bytes >= run.byte_len);
        self.live_bytes -= run.byte_len;
        self.tracker.remove_bytes(run.byte_len);
        Ok(())
    }
}

impl Drop for Workspace<'_> {
    fn drop(&mut self) {
        if let Some(dir) = self.dir.take() {
            let _ = dir.close();
        }
        if self.live_bytes != 0 {
            self.tracker.remove_bytes(self.live_bytes);
            self.live_bytes = 0;
        }
    }
}

// The block count is the number of record starts, so a continuation of a
// large row can have zero starts. Equal lengths denote a verbatim block.
// One-shot frames never need a history window beyond the caller's output.
fn compression_bytes() -> usize {
    // SAFETY: Scalar size queries only. The unknown-size estimate bounds
    // level 1 compression for every input up to and including a full block.
    unsafe { zstd_safe::zstd_sys::ZSTD_estimateCCtxSize(1) }
}

fn decompression_bytes() -> usize {
    // SAFETY: This size query has no arguments.
    unsafe { zstd_safe::zstd_sys::ZSTD_estimateDCtxSize() }
}

struct Compressor {
    context: zstd_safe::CCtx<'static>,
    encoded: Vec<u8>,
}

struct BlockWriter {
    raw: Vec<u8>,
    starts: u32,
    compressor: Option<Compressor>,
    direct_limit: usize,
    _credit: MemoryCredit,
}

impl BlockWriter {
    fn new(budget: &MemoryBudget, reserve: usize) -> Result<Self, ExternalSortError> {
        let free = available_bytes(budget).saturating_sub(reserve);
        let encoded = zstd_safe::compress_bound(BLOCK_BYTES);
        let full = BLOCK_BYTES + encoded + compression_bytes();
        let direct_limit = (budget.limit_bytes() / 64).clamp(1, BLOCK_BYTES);
        let credit = if full <= free {
            budget.try_acquire_now(full, reserve)?
        } else {
            None
        };
        let (capacity, compressor, credit) = if let Some(credit) = credit {
            (
                BLOCK_BYTES,
                Some(Compressor {
                    context: zstd_safe::CCtx::create(),
                    encoded: vec![0; encoded],
                }),
                credit,
            )
        } else {
            // Even a run filling the entire budget must be spillable. With
            // no spare credit, write borrowed slices directly as raw blocks.
            let credit = budget
                .try_acquire_now(direct_limit.min(free), reserve)?
                .unwrap_or(budget.reserve_now(0)?);
            (credit.bytes(), None, credit)
        };
        Ok(Self {
            raw: Vec::with_capacity(capacity),
            starts: 0,
            compressor,
            direct_limit,
            _credit: credit,
        })
    }
}

struct SpillWriter {
    meta: RunMeta,
    file: File,
    block: BlockWriter,
}

impl SpillWriter {
    fn create(
        path: PathBuf,
        budget: &MemoryBudget,
        reserve: usize,
    ) -> Result<Self, ExternalSortError> {
        let file = File::create(&path).map_err(|source| io_error("create spill", &path, source))?;
        Ok(Self {
            meta: RunMeta {
                path,
                record_count: 0,
                byte_len: 0,
                max_head_bytes: 0,
                max_payload_bytes: 0,
                max_body_bytes: 0,
                max_block: 0,
                max_compressed: 0,
            },
            file,
            block: BlockWriter::new(budget, reserve)?,
        })
    }

    fn store(
        file: &mut File,
        meta: &mut RunMeta,
        raw: &[u8],
        stored: &[u8],
        starts: u32,
    ) -> Result<(), ExternalSortError> {
        let mut header = [0; BLOCK_HEADER];
        header[..4].copy_from_slice(&(stored.len() as u32).to_le_bytes());
        header[4..8].copy_from_slice(&(raw.len() as u32).to_le_bytes());
        header[8..12].copy_from_slice(&starts.to_le_bytes());
        let mut crc = Hasher::new();
        crc.update(&header[..12]);
        crc.update(raw);
        header[12..].copy_from_slice(&crc.finalize().to_le_bytes());
        file.write_all(&header)
            .and_then(|()| file.write_all(stored))
            .map_err(|source| io_error("write spill", &meta.path, source))?;
        meta.byte_len += (BLOCK_HEADER + stored.len()) as u64;
        meta.max_block = meta.max_block.max(raw.len());
        if stored.len() < raw.len() {
            meta.max_compressed = meta.max_compressed.max(stored.len());
        }
        Ok(())
    }

    fn flush_block(&mut self) -> Result<(), ExternalSortError> {
        let block = &mut self.block;
        if block.raw.is_empty() {
            return Ok(());
        }
        let raw = block.raw.as_slice();
        let mut stored = raw;
        if let Some(codec) = &mut block.compressor {
            let len = codec
                .context
                .compress(&mut codec.encoded[..], raw, 1)
                .map_err(|code| ExternalSortError::Codec(zstd_safe::get_error_name(code).into()))?;
            if len < raw.len() {
                stored = &codec.encoded[..len];
            }
        }
        Self::store(&mut self.file, &mut self.meta, raw, stored, block.starts)?;
        block.raw.clear();
        block.starts = 0;
        Ok(())
    }

    fn write_piece(&mut self, mut bytes: &[u8], mut starts: u32) -> Result<(), ExternalSortError> {
        while !bytes.is_empty() {
            if self.block.raw.capacity() == 0 {
                let (chunk, rest) = bytes.split_at(bytes.len().min(self.block.direct_limit));
                Self::store(&mut self.file, &mut self.meta, chunk, chunk, starts)?;
                bytes = rest;
            } else {
                if self.block.raw.len() == self.block.raw.capacity() {
                    self.flush_block()?;
                }
                let block = &mut self.block;
                let take = bytes.len().min(block.raw.capacity() - block.raw.len());
                block.raw.extend_from_slice(&bytes[..take]);
                block.starts += starts;
                bytes = &bytes[take..];
            }
            starts = 0;
        }
        Ok(())
    }

    fn write_hashed(&mut self, hasher: &mut Hasher, bytes: &[u8]) -> Result<(), ExternalSortError> {
        self.write_piece(bytes, 0)?;
        hasher.update(bytes);
        Ok(())
    }

    fn write_header(
        &mut self,
        hasher: &mut Hasher,
        key: &[u8],
        tie: &[u8],
        payload_len: usize,
        ordinal: u64,
    ) -> Result<(), ExternalSortError> {
        let key_len = u32::try_from(key.len())
            .map_err(|_| ExternalSortError::CounterOverflow("key length"))?;
        let tie_len = u32::try_from(tie.len())
            .map_err(|_| ExternalSortError::CounterOverflow("tie length"))?;
        let payload_len_u32 = u32::try_from(payload_len)
            .map_err(|_| ExternalSortError::CounterOverflow("payload length"))?;
        let mut header = [0_u8; FRAME_HEADER_BYTES];
        header[0..4].copy_from_slice(&key_len.to_le_bytes());
        header[4..8].copy_from_slice(&tie_len.to_le_bytes());
        header[8..12].copy_from_slice(&payload_len_u32.to_le_bytes());
        header[12..20].copy_from_slice(&ordinal.to_le_bytes());
        self.write_piece(&header, 1)?;
        hasher.update(&header);
        self.write_hashed(hasher, key)?;
        self.write_hashed(hasher, tie)
    }

    fn record_written(&mut self, key_len: usize, tie_len: usize, payload_len: usize) {
        self.meta.record_count += 1;
        self.meta.max_head_bytes = self
            .meta
            .max_head_bytes
            .max(head_memory_bytes(key_len, tie_len));
        self.meta.max_payload_bytes = self.meta.max_payload_bytes.max(payload_len);
        self.meta.max_body_bytes = self
            .meta
            .max_body_bytes
            .max(key_len + tie_len + payload_len);
    }

    fn write_record(
        &mut self,
        key: &[u8],
        tie: &[u8],
        ordinal: u64,
        payload: &[u8],
    ) -> Result<(), ExternalSortError> {
        let mut hasher = Hasher::new();
        self.write_header(&mut hasher, key, tie, payload.len(), ordinal)?;
        self.write_hashed(&mut hasher, payload)?;
        self.write_piece(&hasher.finalize().to_le_bytes(), 0)?;
        self.record_written(key.len(), tie.len(), payload.len());
        Ok(())
    }

    fn write_from_reader(
        &mut self,
        node: &HeapNode,
        reader: &mut SpillReader,
        decoder: &mut Decoder,
        buffer: &mut [u8; COPY_BUFFER_BYTES],
    ) -> Result<(), ExternalSortError> {
        let mut hasher = Hasher::new();
        self.write_header(
            &mut hasher,
            node.key(),
            node.tie(),
            node.frame.payload_len,
            node.frame.ordinal,
        )?;
        let mut remaining = node.frame.payload_len;
        while remaining != 0 {
            let take = remaining.min(buffer.len());
            reader.read_payload_chunk(decoder, &mut buffer[..take])?;
            self.write_hashed(&mut hasher, &buffer[..take])?;
            remaining -= take;
        }
        reader.verify_record_crc(decoder)?;
        self.write_piece(&hasher.finalize().to_le_bytes(), 0)?;
        self.record_written(node.key().len(), node.tie().len(), node.frame.payload_len);
        Ok(())
    }

    fn finish(mut self) -> Result<RunMeta, ExternalSortError> {
        self.flush_block()?;
        Ok(self.meta)
    }
}

#[derive(Default)]
struct Frame {
    key_len: usize,
    head_len: usize,
    ordinal: u64,
    payload_len: usize,
}

// Exact-width slots keep the charge independent of the allocator. Owned
// sinks can use every byte outside the live rows. Borrowed sinks share one
// pre-admitted payload slot across the merge.
struct RowBytes {
    data: Box<[u8]>,
    credit: MemoryAccount,
}

impl RowBytes {
    fn new(budget: &MemoryBudget) -> Self {
        Self {
            data: Box::default(),
            credit: MemoryAccount::new(budget, 0),
        }
    }

    fn resize(&mut self, len: usize, overhead: usize) -> Result<(), ExternalSortError> {
        if self.data.len() != len {
            self.data = Box::default();
            self.credit.ensure(overhead + len)?;
            let mut bytes = Vec::new();
            bytes
                .try_reserve_exact(len)
                .map_err(ExternalSortError::Allocation)?;
            bytes.resize(len, 0);
            self.data = bytes.into_boxed_slice();
        } else {
            self.credit.ensure(overhead + len)?;
        }
        Ok(())
    }
}

// All readers advance on one thread. Only the decoded block is per run.
// The input scratch and single decompressor are lent to the active reader.
struct Decoder {
    context: Option<zstd_safe::DCtx<'static>>,
    encoded: Vec<u8>,
    _credit: MemoryCredit,
}

impl Decoder {
    fn new(runs: &[RunMeta], budget: &MemoryBudget) -> Result<Self, ExternalSortError> {
        let plan = MergeCost::for_runs(runs);
        let credit = budget.reserve_now(plan.buffers())?;
        Ok(Self {
            context: (plan.compressed != 0).then(zstd_safe::DCtx::create),
            encoded: vec![0; plan.compressed],
            _credit: credit,
        })
    }
}

struct SpillReader {
    meta: RunMeta,
    file: File,
    block: Vec<u8>,
    position: usize,
    starts: u32,
    record_hasher: Hasher,
    records_read: u64,
    bytes_read: u64,
    pending_payload: usize,
    pending_crc: bool,
}

impl SpillReader {
    fn open(meta: RunMeta) -> Result<Self, ExternalSortError> {
        let file =
            File::open(&meta.path).map_err(|source| io_error("open spill", &meta.path, source))?;
        Ok(Self {
            block: Vec::with_capacity(meta.max_block),
            meta,
            file,
            position: 0,
            starts: 0,
            record_hasher: Hasher::new(),
            records_read: 0,
            bytes_read: 0,
            pending_payload: 0,
            pending_crc: false,
        })
    }

    fn refill(&mut self, decoder: &mut Decoder) -> Result<(), ExternalSortError> {
        if self.position < self.block.len() {
            return Ok(());
        }
        let path = &self.meta.path;
        if self.starts != 0 {
            return Err(corrupt(path, "block record count mismatch"));
        }
        let read_error = |source: io::Error| {
            if source.kind() == io::ErrorKind::UnexpectedEof {
                corrupt(path, "truncated block")
            } else {
                io_error("read spill", path, source)
            }
        };
        let mut header = [0; BLOCK_HEADER];
        self.file.read_exact(&mut header).map_err(read_error)?;
        let stored = u32::from_le_bytes(header[..4].try_into().unwrap()) as usize;
        let decoded = u32::from_le_bytes(header[4..8].try_into().unwrap()) as usize;
        let starts = u32::from_le_bytes(header[8..12].try_into().unwrap());
        let checksum = u32::from_le_bytes(header[12..].try_into().unwrap());
        if stored == 0
            || stored > decoded
            || decoded > self.meta.max_block
            || (stored < decoded && stored > self.meta.max_compressed)
            || starts as usize > decoded
            || u64::from(starts) > self.meta.record_count - self.records_read
            || (BLOCK_HEADER + stored) as u64 > self.meta.byte_len - self.bytes_read
        {
            return Err(corrupt(path, "invalid block lengths or record count"));
        }
        self.block.resize(decoded, 0);
        if stored == decoded {
            self.file.read_exact(&mut self.block).map_err(read_error)?;
        } else {
            let input = &mut decoder.encoded[..stored];
            self.file.read_exact(input).map_err(read_error)?;
            let context = decoder.context.as_mut().expect("compressed run admitted");
            if context.decompress(&mut self.block[..], input) != Ok(decoded) {
                return Err(corrupt(path, "invalid compressed block"));
            }
        }
        let mut crc = Hasher::new();
        crc.update(&header[..12]);
        crc.update(&self.block);
        if crc.finalize() != checksum {
            return Err(corrupt(path, "block checksum mismatch"));
        }
        self.bytes_read += (BLOCK_HEADER + stored) as u64;
        self.starts = starts;
        self.position = 0;
        Ok(())
    }

    fn read_exact_raw(
        &mut self,
        decoder: &mut Decoder,
        mut output: &mut [u8],
    ) -> Result<(), ExternalSortError> {
        while !output.is_empty() {
            self.refill(decoder)?;
            let n = output.len().min(self.block.len() - self.position);
            output[..n].copy_from_slice(&self.block[self.position..self.position + n]);
            self.position += n;
            output = &mut output[n..];
        }
        Ok(())
    }

    fn read_exact_hashed(
        &mut self,
        decoder: &mut Decoder,
        output: &mut [u8],
    ) -> Result<(), ExternalSortError> {
        self.read_exact_raw(decoder, output)?;
        self.record_hasher.update(output);
        Ok(())
    }

    fn verify_complete(&mut self) -> Result<(), ExternalSortError> {
        debug_assert_eq!(self.records_read, self.meta.record_count);
        let mut trailing = [0_u8; 1];
        match self.file.read(&mut trailing) {
            Ok(0) => {}
            Ok(_) => return Err(corrupt(&self.meta.path, "trailing bytes after spill end")),
            Err(source) => return Err(io_error("check spill EOF", &self.meta.path, source)),
        }
        if self.bytes_read != self.meta.byte_len
            || self.position != self.block.len()
            || self.starts != 0
        {
            return Err(corrupt(&self.meta.path, "spill byte count mismatch"));
        }
        Ok(())
    }

    fn next_frame(&mut self, decoder: &mut Decoder) -> Result<Option<Frame>, ExternalSortError> {
        crate::runtime::cancel::check().map_err(|_| ExternalSortError::Cancelled)?;
        debug_assert_eq!(self.pending_payload, 0);
        debug_assert!(!self.pending_crc);
        if self.records_read == self.meta.record_count {
            self.verify_complete()?;
            return Ok(None);
        }

        self.record_hasher = Hasher::new();
        let mut header = [0_u8; FRAME_HEADER_BYTES];
        self.refill(decoder)?;
        self.starts = self
            .starts
            .checked_sub(1)
            .ok_or_else(|| corrupt(&self.meta.path, "missing record start"))?;
        self.read_exact_hashed(decoder, &mut header)?;
        let key_len_raw = u32::from_le_bytes(header[0..4].try_into().unwrap());
        let tie_len_raw = u32::from_le_bytes(header[4..8].try_into().unwrap());
        let payload_len_raw = u32::from_le_bytes(header[8..12].try_into().unwrap());
        let ordinal = u64::from_le_bytes(header[12..20].try_into().unwrap());
        const {
            assert!(size_of::<usize>() >= size_of::<u32>());
        }
        let key_len = key_len_raw as usize;
        let tie_len = tie_len_raw as usize;
        let payload_len = payload_len_raw as usize;
        let head_bytes = size_of::<HeapNode>()
            .checked_add(key_len)
            .and_then(|bytes| bytes.checked_add(tie_len))
            .ok_or_else(|| corrupt(&self.meta.path, "record head size overflow"))?;
        if head_bytes > self.meta.max_head_bytes {
            return Err(corrupt(&self.meta.path, "record head exceeds run maximum"));
        }
        if payload_len > self.meta.max_payload_bytes
            || (key_len + tie_len)
                .checked_add(payload_len)
                .is_none_or(|len| len > self.meta.max_body_bytes)
        {
            return Err(corrupt(
                &self.meta.path,
                "record payload exceeds run maximum",
            ));
        }
        self.records_read += 1;
        self.pending_payload = payload_len;
        self.pending_crc = true;
        Ok(Some(Frame {
            key_len,
            head_len: key_len + tie_len,
            payload_len,
            ordinal,
        }))
    }

    fn refill_head(
        &mut self,
        decoder: &mut Decoder,
        node: &mut HeapNode,
    ) -> Result<bool, ExternalSortError> {
        let Some(frame) = self.next_frame(decoder)? else {
            return Ok(false);
        };
        node.bytes.resize(frame.head_len, size_of::<HeapNode>())?;
        self.read_exact_hashed(decoder, &mut node.bytes.data)?;
        node.frame = frame;
        Ok(true)
    }

    fn read_payload_chunk(
        &mut self,
        decoder: &mut Decoder,
        output: &mut [u8],
    ) -> Result<(), ExternalSortError> {
        debug_assert!(output.len() <= self.pending_payload);
        self.read_exact_hashed(decoder, output)?;
        self.pending_payload -= output.len();
        Ok(())
    }

    fn verify_record_crc(&mut self, decoder: &mut Decoder) -> Result<(), ExternalSortError> {
        debug_assert_eq!(self.pending_payload, 0);
        debug_assert!(self.pending_crc);
        let mut crc_bytes = [0_u8; FRAME_TRAILER_BYTES];
        self.read_exact_raw(decoder, &mut crc_bytes)?;
        self.pending_crc = false;
        let expected = u32::from_le_bytes(crc_bytes);
        let actual = std::mem::replace(&mut self.record_hasher, Hasher::new()).finalize();
        if actual != expected {
            return Err(corrupt(&self.meta.path, "record checksum mismatch"));
        }
        Ok(())
    }

    fn read_payload(
        &mut self,
        decoder: &mut Decoder,
        bytes: &mut [u8],
    ) -> Result<(), ExternalSortError> {
        self.read_payload_chunk(decoder, bytes)?;
        self.verify_record_crc(decoder)
    }
}

struct HeapNode {
    run_index: usize,
    frame: Frame,
    bytes: RowBytes,
}

impl HeapNode {
    fn key(&self) -> &[u8] {
        &self.bytes.data[..self.frame.key_len]
    }
    fn tie(&self) -> &[u8] {
        &self.bytes.data[self.frame.key_len..]
    }
}

impl PartialEq for HeapNode {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for HeapNode {}

impl PartialOrd for HeapNode {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for HeapNode {
    fn cmp(&self, other: &Self) -> Ordering {
        compare_order(
            other.key(),
            other.tie(),
            other.frame.ordinal,
            self.key(),
            self.tie(),
            self.frame.ordinal,
        )
    }
}

pub struct ExternalSorter<'a, R, C> {
    config: ExternalSortConfig,
    memory_budget: &'a MemoryBudget,
    workspace: Workspace<'a>,
    input_records: u64,
    next_run_index: u64,
    runs: Vec<RunMeta>,
    buffer: RunBuffer,
    codec: C,
    record: PhantomData<fn(R)>,
}

impl<'a, R, C> ExternalSorter<'a, R, C>
where
    C: SortRecordCodec<R>,
{
    pub fn new(
        codec: C,
        config: &ExternalSortConfig,
        memory_budget: &'a MemoryBudget,
        spill_tracker: &'a SpillDiskTracker,
    ) -> Result<Self, ExternalSortError> {
        validate_config(config)?;
        let workspace = Workspace::create(&config.temp_root, spill_tracker)?;
        Ok(Self {
            config: config.clone(),
            memory_budget,
            workspace,
            input_records: 0,
            next_run_index: 0,
            runs: Vec::new(),
            buffer: RunBuffer::new(memory_budget),
            codec,
            record: PhantomData,
        })
    }

    pub fn push(&mut self, record: R) -> Result<(), ExternalSortError> {
        let budget = self.memory_budget.limit_bytes();
        let target = (budget / self.config.run_budget_divisor).max(1);
        let result = self.append(&record, target);
        drop(record);
        result?;
        if self.buffer.credit.accounted_bytes > target {
            self.spill()?;
        }
        Ok(())
    }

    fn append(&mut self, record: &R, target: usize) -> Result<(), ExternalSortError> {
        let ordinal = self.input_records;
        let limit = self.memory_budget.limit_bytes();
        let mut result = self.buffer.append(
            &self.codec,
            record,
            ordinal,
            if self.buffer.records.is_empty() {
                limit
            } else {
                target
            },
        );
        if !self.buffer.records.is_empty()
            && matches!(
                result,
                Err(BufferError::Full { .. })
                    | Err(BufferError::Fatal(ExternalSortError::Memory(
                        MemoryError::MemoryUnavailable { .. },
                    )))
            )
        {
            self.spill()?;
            result = self.buffer.append(&self.codec, record, ordinal, limit);
        }

        match result {
            Ok(()) => {
                self.input_records += 1;
                Ok(())
            }
            Err(BufferError::Full { required_bytes }) => {
                self.buffer = RunBuffer::new(self.memory_budget);
                Err(MemoryError::MemoryRequestTooLarge {
                    requested_bytes: required_bytes,
                    reserved_progress_bytes: 0,
                    limit_bytes: self.memory_budget.limit_bytes(),
                }
                .into())
            }
            Err(BufferError::Fatal(error)) => {
                if self.buffer.records.is_empty() {
                    self.buffer = RunBuffer::new(self.memory_budget);
                }
                Err(error)
            }
        }
    }

    fn next_run_path(&mut self, generation: u32) -> PathBuf {
        let index = self.next_run_index;
        self.next_run_index += 1;
        self.workspace.run_path(generation, index)
    }

    pub(crate) fn spill(&mut self) -> Result<(), ExternalSortError> {
        if self.buffer.records.is_empty() {
            return Ok(());
        }
        self.buffer.sort();
        let path = self.next_run_path(0);
        let mut writer = SpillWriter::create(path, self.memory_budget, 0)?;
        let data = &self.buffer.data;
        for record in &self.buffer.records {
            crate::runtime::cancel::check().map_err(|_| ExternalSortError::Cancelled)?;
            writer.write_record(
                record.key(data),
                record.tie(data),
                record.ordinal,
                record.payload(data),
            )?;
        }
        let run = writer.finish()?;
        self.workspace.register(run.byte_len);
        self.runs.push(run);
        self.buffer = RunBuffer::new(self.memory_budget);
        Ok(())
    }

    fn merge_width(&self) -> usize {
        merge_width(self.config.merge_fan_in, open_file_limit())
    }

    pub(crate) fn is_in_memory(&self) -> bool {
        self.runs.is_empty()
    }

    /// Estimates the memory headroom needed for a spilled `finish()` pass so
    /// optional sink workers scale down instead of starving external merging.
    pub(crate) fn spilled_finish_headroom_bytes(&self) -> usize {
        if self.is_in_memory() {
            return 0;
        }
        let cost = MergeCost::for_runs(&self.runs);
        let width = self.runs.len().min(self.merge_width());
        let worst = self
            .runs
            .iter()
            .map(|run| run.max_head_bytes.saturating_add(run.max_block))
            .max()
            .unwrap();
        let shared = cost.buffers() - cost.blocks;
        worst
            .saturating_mul(width)
            .saturating_add(shared)
            .saturating_add(cost.payload)
    }

    pub(crate) fn reserve_for_sink(
        &mut self,
        bytes: usize,
    ) -> Result<MemoryCredit, ExternalSortError> {
        // A partial run already on disk needs the remaining buffer to join it.
        // Otherwise, retain the in-memory run when it fits alongside the sink.
        if self.is_in_memory()
            && let Some(credit) = self.memory_budget.try_acquire_now(bytes, 0)?
        {
            return Ok(credit);
        }
        self.spill()?;
        Ok(self.memory_budget.reserve_now(bytes)?)
    }

    #[cfg(test)]
    fn spill_buffer(&mut self) -> Result<(), ExternalSortError> {
        self.spill()
    }

    pub fn finish(
        mut self,
        mut on_record: impl FnMut(R) -> Result<(), String>,
    ) -> Result<(), ExternalSortError> {
        let mode = if self.codec.record_is_sort_key() {
            ReadMode::Key
        } else {
            ReadMode::Payload
        };
        self.finish_with(mode, |codec, key, _, payload| {
            let bytes = if mode == ReadMode::Key { key } else { payload };
            let record = codec
                .decode_record(bytes)
                .map_err(ExternalSortError::Codec)?;
            on_record(record).map_err(ExternalSortError::Sink)
        })
    }

    /// Visit the original key, tie key and payload without constructing an
    /// owned record. Slices live only for the call. A key-only codec has an
    /// empty payload. Spilled rows are checked before the sink sees them.
    pub fn finish_borrowed(
        mut self,
        mut on_record: impl FnMut(&[u8], &[u8], &[u8]) -> Result<(), String>,
    ) -> Result<(), ExternalSortError> {
        self.finish_with(ReadMode::Parts, |_, key, tie, payload| {
            on_record(key, tie, payload).map_err(ExternalSortError::Sink)
        })
    }

    fn finish_with(
        &mut self,
        mode: ReadMode,
        mut consume: impl FnMut(&C, &[u8], &[u8], &[u8]) -> Result<(), ExternalSortError>,
    ) -> Result<(), ExternalSortError> {
        if self.is_in_memory() {
            self.buffer.sort();
            let data = &self.buffer.data;
            for row in &self.buffer.records {
                crate::runtime::cancel::check().map_err(|_| ExternalSortError::Cancelled)?;
                consume(&self.codec, row.key(data), row.tie(data), row.payload(data))?;
            }
            return Ok(());
        }

        self.spill()?;
        let available = available_bytes(self.memory_budget);
        let mut generation = 1_u32;
        let fan_in = self.merge_width();
        while self.runs.len() > 1 && !can_merge_to_sink(&self.runs, fan_in, available) {
            let current = std::mem::take(&mut self.runs);
            self.runs = merge_pass(
                current,
                fan_in,
                self.memory_budget,
                &mut self.workspace,
                &mut self.next_run_index,
                generation,
            )?;
            generation += 1;
        }

        let mut emit =
            |key: &[u8], tie: &[u8], payload: &[u8]| consume(&self.codec, key, tie, payload);
        let output_records = match self.runs.as_slice() {
            [] => 0,
            [run] => drain_one(run, mode, &mut emit, self.memory_budget)?,
            runs => merge_to_sink(runs, mode, &mut emit, self.memory_budget)?,
        };
        for run in &self.runs {
            self.workspace.remove(run)?;
        }
        debug_assert_eq!(output_records, self.input_records);
        Ok(())
    }
}

fn validate_config(config: &ExternalSortConfig) -> Result<(), ExternalSortError> {
    if config.run_budget_divisor == 0 {
        return Err(ExternalSortError::Configuration(
            "run_budget_divisor must be greater than zero".to_owned(),
        ));
    }
    if config.merge_fan_in < 2 {
        return Err(ExternalSortError::Configuration(
            "merge_fan_in must be at least two".to_owned(),
        ));
    }
    Ok(())
}

/// The default permits wider merges when memory and descriptors are plentiful.
/// Smaller configured widths remain useful for constrained consumers.
fn merge_width(configured: usize, open_files: Option<u64>) -> usize {
    let by_files = open_files.map_or(usize::MAX, |files| {
        usize::try_from(files / OPEN_FILES_DIVISOR).unwrap_or(usize::MAX)
    });
    let cap = if configured == ADAPTIVE_FAN_IN {
        usize::MAX
    } else {
        configured
    };
    cap.min(by_files).max(2)
}

/// The number of files that this process may have open, if there is a limit.
fn open_file_limit() -> Option<u64> {
    #[cfg(unix)]
    return rustix::process::getrlimit(rustix::process::Resource::Nofile).current;
    #[cfg(not(unix))]
    None
}

#[derive(Default, Clone, Copy)]
struct MergeCost {
    blocks: usize,
    compressed: usize,
    heads: usize,
    payload: usize,
}

impl MergeCost {
    fn for_runs(runs: &[RunMeta]) -> Self {
        runs.iter().fold(Self::default(), Self::add)
    }

    fn add(self, run: &RunMeta) -> Self {
        Self {
            blocks: self.blocks.saturating_add(run.max_block),
            compressed: self.compressed.max(run.max_compressed),
            heads: self.heads.saturating_add(run.max_head_bytes),
            payload: self.payload.max(run.max_payload_bytes),
        }
    }

    fn buffers(self) -> usize {
        if self.compressed == 0 {
            self.blocks
        } else {
            self.blocks
                .saturating_add(self.compressed)
                .saturating_add(decompression_bytes())
        }
    }

    fn intermediate(self) -> usize {
        self.buffers().saturating_add(self.heads)
    }

    fn sink(self) -> usize {
        self.intermediate().saturating_add(self.payload)
    }
}

fn can_merge_to_sink(runs: &[RunMeta], fan_in: usize, memory_limit: usize) -> bool {
    runs.len() <= fan_in && MergeCost::for_runs(runs).sink() <= memory_limit
}

fn merge_pass(
    runs: Vec<RunMeta>,
    fan_in: usize,
    memory_budget: &MemoryBudget,
    workspace: &mut Workspace<'_>,
    next_run_index: &mut u64,
    generation: u32,
) -> Result<Vec<RunMeta>, ExternalSortError> {
    let available = available_bytes(memory_budget);
    let mut next = Vec::new();
    let mut start = 0;
    // If only the descriptor limit prevents the final merge, combine just
    // enough inputs to reach it. Carry the rest unchanged to the next pass.
    let mut reductions = if runs.len() > fan_in && MergeCost::for_runs(&runs).sink() <= available {
        runs.len() - fan_in
    } else {
        runs.len() - 1
    };
    while start < runs.len() {
        let mut cost = MergeCost::default();
        let mut end = start;
        while end < runs.len() && end - start < fan_in.min(reductions + 1) {
            cost = cost.add(&runs[end]);
            if cost.intermediate() > available {
                break;
            }
            end += 1;
        }
        if end <= start + 1 {
            next.push(runs[start].clone());
            start += 1;
        } else {
            let group = &runs[start..end];
            next.push(merge_to_run(
                group,
                memory_budget,
                workspace,
                next_run_index,
                generation,
            )?);
            for run in group {
                workspace.remove(run)?;
            }
            reductions -= group.len() - 1;
            start = end;
        }
    }
    if next.len() == runs.len() {
        return Err(ExternalSortError::Configuration(
            "memory budget cannot admit two spill readers".to_owned(),
        ));
    }
    Ok(next)
}

fn merge_to_run(
    runs: &[RunMeta],
    memory_budget: &MemoryBudget,
    workspace: &mut Workspace<'_>,
    next_run_index: &mut u64,
    generation: u32,
) -> Result<RunMeta, ExternalSortError> {
    let mut decoder = Decoder::new(runs, memory_budget)?;
    let index = *next_run_index;
    *next_run_index += 1;
    let path = workspace.run_path(generation, index);
    let mut writer = SpillWriter::create(path, memory_budget, MergeCost::for_runs(runs).heads)?;
    let mut readers = open_readers(runs)?;
    let mut copy_buffer = [0_u8; COPY_BUFFER_BYTES];
    merge_heads(
        &mut readers,
        &mut decoder,
        memory_budget,
        |node, reader, decoder| {
            // The spill-to-spill copy needs the key and tie bytes to stay live.
            writer.write_from_reader(node, reader, decoder, &mut copy_buffer)
        },
    )?;
    let output = writer.finish()?;
    debug_assert_eq!(
        output.record_count,
        runs.iter().map(|run| run.record_count).sum::<u64>()
    );
    workspace.register(output.byte_len);
    Ok(output)
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum ReadMode {
    Key,
    Payload,
    Parts,
}

fn merge_to_sink(
    runs: &[RunMeta],
    mode: ReadMode,
    emit: &mut impl FnMut(&[u8], &[u8], &[u8]) -> Result<(), ExternalSortError>,
    memory_budget: &MemoryBudget,
) -> Result<u64, ExternalSortError> {
    let mut decoder = Decoder::new(runs, memory_budget)?;
    let mut readers = open_readers(runs)?;
    // The merge plan admits all heads and one maximum payload. Borrowed
    // sinks keep the winning head live and reuse this slot across all runs.
    let mut payload = RowBytes::new(memory_budget);
    if mode == ReadMode::Parts {
        payload.resize(
            runs.iter().map(|r| r.max_payload_bytes).max().unwrap_or(0),
            0,
        )?;
    }
    merge_heads(
        &mut readers,
        &mut decoder,
        memory_budget,
        |node, reader, decoder| {
            match mode {
                ReadMode::Key => {
                    reader.verify_record_crc(decoder)?;
                    emit(node.key(), &[], &[])
                }
                ReadMode::Payload => {
                    // Let owned sinks reserve everything outside the exact payload
                    // and the remaining heap heads, even after a large outlier.
                    node.bytes.resize(node.frame.payload_len, 0)?;
                    reader.read_payload(decoder, &mut node.bytes.data)?;
                    emit(&[], &[], &node.bytes.data)
                }
                ReadMode::Parts => {
                    let bytes = &mut payload.data[..node.frame.payload_len];
                    reader.read_payload(decoder, bytes)?;
                    emit(node.key(), node.tie(), bytes)
                }
            }
        },
    )
}

fn drain_one(
    run: &RunMeta,
    mode: ReadMode,
    emit: &mut impl FnMut(&[u8], &[u8], &[u8]) -> Result<(), ExternalSortError>,
    memory_budget: &MemoryBudget,
) -> Result<u64, ExternalSortError> {
    let mut decoder = Decoder::new(std::slice::from_ref(run), memory_budget)?;
    let mut reader = SpillReader::open(run.clone())?;
    let mut output_records = 0_u64;
    let mut row = RowBytes::new(memory_budget);
    if mode == ReadMode::Parts {
        row.resize(run.max_body_bytes, 0)?;
    }
    while let Some(frame) = reader.next_frame(&mut decoder)? {
        if mode != ReadMode::Parts {
            row.resize(frame.head_len.max(frame.payload_len), 0)?;
        }
        reader.read_exact_hashed(&mut decoder, &mut row.data[..frame.head_len])?;
        if mode == ReadMode::Payload {
            // Overwrite the head to preserve the tight max(head, payload) drain.
            row.resize(frame.payload_len, 0)?;
            reader.read_payload(&mut decoder, &mut row.data)?;
            emit(&[], &[], &row.data)?;
        } else {
            let (head, tail) = row.data.split_at_mut(frame.head_len);
            let payload = &mut tail[..frame.payload_len];
            reader.read_payload(&mut decoder, payload)?;
            let (key, tie) = head.split_at(frame.key_len);
            emit(key, tie, payload)?;
        }
        output_records += 1;
    }
    Ok(output_records)
}

fn merge_heads(
    readers: &mut [SpillReader],
    decoder: &mut Decoder,
    memory_budget: &MemoryBudget,
    mut emit: impl FnMut(&mut HeapNode, &mut SpillReader, &mut Decoder) -> Result<(), ExternalSortError>,
) -> Result<u64, ExternalSortError> {
    let mut heap = BinaryHeap::with_capacity(readers.len());
    for (run_index, reader) in readers.iter_mut().enumerate() {
        let mut node = HeapNode {
            run_index,
            frame: Frame::default(),
            bytes: RowBytes::new(memory_budget),
        };
        if reader.refill_head(decoder, &mut node)? {
            heap.push(node);
        }
    }
    let mut count = 0;
    while let Some(mut node) = heap.pop() {
        let reader = &mut readers[node.run_index];
        emit(&mut node, reader, decoder)?;
        count += 1;
        if reader.refill_head(decoder, &mut node)? {
            heap.push(node);
        }
    }
    Ok(count)
}

fn available_bytes(memory_budget: &MemoryBudget) -> usize {
    let snapshot = memory_budget.snapshot();
    snapshot.limit_bytes.saturating_sub(snapshot.current_bytes)
}

fn open_readers(runs: &[RunMeta]) -> Result<Vec<SpillReader>, ExternalSortError> {
    runs.iter()
        .map(|run| SpillReader::open(run.clone()))
        .collect()
}

fn head_memory_bytes(key_len: usize, tie_len: usize) -> usize {
    size_of::<HeapNode>()
        .saturating_add(key_len)
        .saturating_add(tie_len)
}

fn compare_order(
    left_key: &[u8],
    left_tie: &[u8],
    left_ordinal: u64,
    right_key: &[u8],
    right_tie: &[u8],
    right_ordinal: u64,
) -> Ordering {
    left_key
        .cmp(right_key)
        .then_with(|| left_tie.cmp(right_tie))
        .then_with(|| left_ordinal.cmp(&right_ordinal))
}

fn io_error(operation: &'static str, path: &Path, source: io::Error) -> ExternalSortError {
    ExternalSortError::Io {
        operation,
        path: path.to_path_buf(),
        source,
    }
}

fn corrupt(path: &Path, detail: &str) -> ExternalSortError {
    ExternalSortError::CorruptSpill {
        path: path.to_path_buf(),
        detail: detail.to_owned(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[derive(Clone, Debug, PartialEq, Eq)]
    struct TestRecord {
        key: u32,
        tie: u32,
        payload: Vec<u8>,
    }

    struct TestCodec;

    impl SortRecordCodec<TestRecord> for TestCodec {
        fn encode_sort_key(
            &self,
            record: &TestRecord,
            output: &mut SortEncoder<'_>,
        ) -> Result<(), EncodeError> {
            output.extend(&record.key.to_be_bytes())
        }

        fn encode_tie_key(
            &self,
            record: &TestRecord,
            output: &mut SortEncoder<'_>,
        ) -> Result<(), EncodeError> {
            output.extend(&record.tie.to_be_bytes())
        }

        fn encode_record(
            &self,
            record: &TestRecord,
            output: &mut SortEncoder<'_>,
        ) -> Result<(), EncodeError> {
            output.extend(&record.key.to_le_bytes())?;
            output.extend(&record.tie.to_le_bytes())?;
            let len =
                u32::try_from(record.payload.len()).map_err(|_| EncodeError::SerdeSerCustom)?;
            output.extend(&len.to_le_bytes())?;
            output.extend(&record.payload)
        }

        fn decode_record(&self, encoded: &[u8]) -> Result<TestRecord, String> {
            if encoded.len() < 12 {
                return Err("short record".to_owned());
            }
            let key = u32::from_le_bytes(encoded[0..4].try_into().unwrap());
            let tie = u32::from_le_bytes(encoded[4..8].try_into().unwrap());
            let len = u32::from_le_bytes(encoded[8..12].try_into().unwrap()) as usize;
            if encoded.len() != 12 + len {
                return Err("payload length mismatch".to_owned());
            }
            Ok(TestRecord {
                key,
                tie,
                payload: encoded[12..].to_vec(),
            })
        }
    }

    fn record(key: u32, tie: u32) -> TestRecord {
        TestRecord {
            key,
            tie,
            payload: vec![b'x'; 7],
        }
    }

    fn run_sort(
        records: Vec<TestRecord>,
        divisor: usize,
        fan_in: usize,
        memory: usize,
    ) -> (Vec<TestRecord>, SpillDiskTracker, MemoryBudget) {
        let root = tempfile::tempdir().unwrap();
        let config = ExternalSortConfig {
            temp_root: root.path().to_path_buf(),
            run_budget_divisor: divisor,
            merge_fan_in: fan_in,
        };
        let budget = MemoryBudget::new(memory).unwrap();
        let tracker = SpillDiskTracker::new();
        let mut sorter = ExternalSorter::new(TestCodec, &config, &budget, &tracker).unwrap();
        for item in records {
            sorter.push(item).unwrap();
        }
        let mut output = Vec::new();
        sorter
            .finish(|item| {
                output.push(item);
                Ok(())
            })
            .unwrap();
        assert_eq!(tracker.current_bytes.load(AtomicOrdering::Relaxed), 0);
        assert_eq!(budget.snapshot().current_bytes, 0);
        assert!(fs::read_dir(root.path()).unwrap().next().is_none());
        (output, tracker, budget)
    }

    fn read_and_verify(meta: RunMeta) -> Result<Vec<Vec<u8>>, ExternalSortError> {
        let budget = MemoryBudget::new(4096).unwrap();
        let mut payloads = Vec::new();
        drain_one(
            &meta,
            ReadMode::Payload,
            &mut |_, _, payload| {
                payloads.push(payload.to_vec());
                Ok(())
            },
            &budget,
        )?;
        Ok(payloads)
    }

    #[test]
    fn compressed_blocks_bound_large_records_and_share_one_decoder() {
        let root = tempfile::tempdir().unwrap();
        let budget = MemoryBudget::new(8 << 20).unwrap();
        let mut runs = Vec::new();
        for index in 0..4 {
            let mut writer =
                SpillWriter::create(root.path().join(index.to_string()), &budget, 0).unwrap();
            let compressor = writer.block.compressor.as_ref().unwrap();
            assert_eq!(
                budget.snapshot().current_bytes,
                BLOCK_BYTES + compressor.encoded.capacity() + compression_bytes()
            );
            writer
                .write_record(b"k", b"", index, &vec![42; 3 * BLOCK_BYTES])
                .unwrap();
            assert!(
                writer.block.compressor.as_ref().unwrap().context.sizeof() <= compression_bytes()
            );
            let run = writer.finish().unwrap();
            assert_eq!(run.max_block, BLOCK_BYTES);
            assert!(run.max_compressed > 0 && run.byte_len < 1024);
            runs.push(run);
        }
        let bytes = 4 * BLOCK_BYTES
            + runs.iter().map(|r| r.max_compressed).max().unwrap()
            + decompression_bytes();
        assert_eq!(MergeCost::for_runs(&runs).buffers(), bytes);
        assert!(Decoder::new(&runs, &MemoryBudget::new(bytes - 1).unwrap()).is_err());
        let exact = MemoryBudget::new(bytes).unwrap();
        let decoder = Decoder::new(&runs, &exact).unwrap();
        assert_eq!(exact.snapshot().current_bytes, bytes);
        drop(decoder);
        assert_eq!(exact.snapshot().current_bytes, 0);
        let mut count = 0;
        merge_to_sink(
            &runs,
            ReadMode::Parts,
            &mut |key, tie, payload| {
                assert_eq!((key, tie), (b"k".as_slice(), b"".as_slice()));
                assert_eq!(payload, vec![42; 3 * BLOCK_BYTES]);
                count += 1;
                Ok(())
            },
            &budget,
        )
        .unwrap();
        assert_eq!(count, 4);
        assert_eq!(budget.snapshot().current_bytes, 0);
    }

    #[test]
    fn raw_and_compressed_blocks_reject_damage_before_delivery() {
        let root = tempfile::tempdir().unwrap();
        let budget = MemoryBudget::new(8 << 20).unwrap();
        let mut state = 1_u64;
        let noise: Vec<u8> = (0..BLOCK_BYTES * 2)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                state as u8
            })
            .collect();
        for (payload, compressible) in [(noise, false), (vec![7; BLOCK_BYTES * 2], true)] {
            let mut writer = SpillWriter::create(root.path().join("blocks"), &budget, 0).unwrap();
            writer
                .write_record(b"key", b"tie", u64::MAX, &payload)
                .unwrap();
            let meta = writer.finish().unwrap();
            let original = fs::read(&meta.path).unwrap();
            let stored = u32::from_le_bytes(original[..4].try_into().unwrap()) as usize;
            assert_eq!(stored < BLOCK_BYTES, compressible);
            let drain = || {
                drain_one(
                    &meta,
                    ReadMode::Parts,
                    &mut |key, tie, bytes| {
                        assert_eq!(
                            (key, tie, bytes),
                            (b"key".as_slice(), b"tie".as_slice(), payload.as_slice())
                        );
                        Ok(())
                    },
                    &budget,
                )
            };
            assert_eq!(drain().unwrap(), 1);
            for offset in [0, 4, 8, 12, BLOCK_HEADER + stored / 2] {
                let mut damaged = original.clone();
                damaged[offset] ^= 1;
                fs::write(&meta.path, damaged).unwrap();
                assert!(matches!(
                    drain(),
                    Err(ExternalSortError::CorruptSpill { .. })
                ));
            }
            fs::write(&meta.path, &original[..BLOCK_HEADER + stored]).unwrap();
            assert!(matches!(
                drain(),
                Err(ExternalSortError::CorruptSpill { .. })
            ));
            assert_eq!(budget.snapshot().current_bytes, 0);
        }
    }

    #[test]
    fn large_runs_use_bounded_workers_and_preserve_ordinal_ties() {
        let rows: Vec<_> = (0..65536_u64)
            .map(|id| {
                let bits = id.wrapping_mul(0x9e37_79b9_7f4a_7c15);
                ([(bits >> 56) as u8], [(bits >> 52) as u8 & 3], id)
            })
            .collect();
        for (threads, bytes, len, parallel) in [
            (1, 128 << 20, rows.len(), false),
            (2, 1 << 20, rows.len(), false),
            (2, 128 << 20, PARALLEL_RUN_RECORDS - 1, false),
            (2, 128 << 20, rows.len(), true),
        ] {
            let budget = MemoryBudget::with_sort_threads(bytes, threads).unwrap();
            let mut expected = rows[..len].to_vec();
            expected.sort_unstable();
            for reverse in [false, true] {
                let mut run = rows[..len].to_vec();
                if reverse {
                    run.reverse();
                }
                let seen = AtomicU64::new(0);
                sort_run(&mut run, &budget, |a, b| {
                    if let Some(worker) = rayon::current_thread_index() {
                        assert_eq!(rayon::current_num_threads(), threads);
                        assert!(worker < threads);
                        seen.fetch_or(1 << worker, AtomicOrdering::Relaxed);
                    }
                    compare_order(&a.0, &a.1, a.2, &b.0, &b.1, b.2)
                });
                // Rayon may let a single worker finish before any work is stolen.
                assert_eq!(seen.into_inner() != 0, parallel);
                assert_eq!(budget.snapshot().current_bytes > 0, parallel);
                assert_eq!(run, expected);
            }
        }
    }

    #[test]
    fn borrowed_parts_are_identical_across_spill_boundaries() {
        let mut records: Vec<_> = (0..41_u8)
            .map(|id| TestRecord {
                key: (id % 3).into(),
                tie: (id % 2).into(),
                payload: vec![id; usize::from(id)],
            })
            .collect();
        let sort = |chunk: usize| {
            let root = tempfile::tempdir().unwrap();
            let config = ExternalSortConfig {
                temp_root: root.path().to_owned(),
                run_budget_divisor: 1,
                merge_fan_in: 2,
            };
            let memory = MemoryBudget::new(16384).unwrap();
            let tracker = SpillDiskTracker::new();
            let mut sorter = ExternalSorter::new(TestCodec, &config, &memory, &tracker).unwrap();
            for (index, row) in records.iter().enumerate() {
                sorter.push(row.clone()).unwrap();
                if (index + 1) % chunk == 0 {
                    sorter.spill_buffer().unwrap();
                }
            }
            assert_eq!(sorter.runs.len(), records.len() / chunk);
            let mut output = Vec::new();
            sorter
                .finish_borrowed(|key, tie, payload| {
                    output.push((key.to_vec(), tie.to_vec(), payload.to_vec()));
                    Ok(())
                })
                .unwrap();
            assert_eq!(memory.snapshot().current_bytes, 0);
            assert_eq!(tracker.current_bytes.load(AtomicOrdering::Relaxed), 0);
            output
        };
        let arena = sort(usize::MAX);
        assert_eq!(arena, sort(records.len()));
        assert_eq!(arena, sort(3));
        records.sort_by_key(|r| (r.key, r.tie));
        for ((key, tie, payload), expected) in arena.into_iter().zip(records) {
            assert_eq!(key, expected.key.to_be_bytes());
            assert_eq!(tie, expected.tie.to_be_bytes());
            assert_eq!(TestCodec.decode_record(&payload).unwrap(), expected);
        }
    }

    #[test]
    fn empty_single_sorted_and_reverse_streams() {
        let (empty, tracker, _) = run_sort(Vec::new(), 2, 4, 4096);
        assert!(empty.is_empty());
        assert_eq!(tracker.high_water_bytes(), 0);

        let one = record(7, 3);
        let (output, tracker, _) = run_sort(vec![one.clone()], 2, 4, 4096);
        assert_eq!(output, vec![one]);
        assert_eq!(tracker.high_water_bytes(), 0);

        let sorted = (0..30).map(|value| record(value, 0)).collect::<Vec<_>>();
        let (output, _, _) = run_sort(sorted.clone(), 16, 3, 4096);
        assert_eq!(output, sorted);
        let mut reverse = sorted.clone();
        reverse.reverse();
        let (output, _, _) = run_sort(reverse, 16, 3, 4096);
        assert_eq!(output, sorted);
    }

    #[test]
    fn duplicate_and_equal_keys_use_tie_then_source_ordinal() {
        let records = (0..100)
            .map(|index| TestRecord {
                key: 4,
                tie: index % 5,
                payload: vec![index as u8],
            })
            .collect::<Vec<_>>();
        let mut expected = records.clone();
        expected.sort_by_key(|item| item.tie);
        let (output, tracker, _) = run_sort(records, 32, 2, 4096);
        assert_eq!(output, expected);
        assert!(tracker.high_water_bytes() > 0);

        let equal = (0..100)
            .map(|index| TestRecord {
                key: 1,
                tie: 1,
                payload: vec![index as u8],
            })
            .collect::<Vec<_>>();
        let (output, _, _) = run_sort(equal.clone(), 32, 2, 4096);
        assert_eq!(output, equal);
    }

    #[test]
    fn sorts_record_keys_without_storing_a_payload() {
        struct KeyCodec;
        impl SortRecordCodec<u32> for KeyCodec {
            fn encode_sort_key(
                &self,
                key: &u32,
                out: &mut SortEncoder<'_>,
            ) -> Result<(), EncodeError> {
                out.extend(&key.to_be_bytes())
            }

            fn encode_record(&self, _: &u32, _: &mut SortEncoder<'_>) -> Result<(), EncodeError> {
                unreachable!("key-only rows must not encode a payload")
            }

            fn record_is_sort_key(&self) -> bool {
                true
            }

            fn decode_record(&self, bytes: &[u8]) -> Result<u32, String> {
                bytes
                    .try_into()
                    .map(u32::from_be_bytes)
                    .map_err(|_| "invalid key".to_owned())
            }
        }

        let root = tempfile::tempdir().unwrap();
        let config = ExternalSortConfig {
            temp_root: root.path().to_path_buf(),
            run_budget_divisor: 2,
            merge_fan_in: 2,
        };
        let budget = MemoryBudget::new(4096).unwrap();
        let input = [4, 3, 2, 2, 3, 1, 4, 1];
        for (run_len, expected_runs) in [(0, 0), (input.len(), 1), (1, input.len())] {
            let tracker = SpillDiskTracker::new();
            let mut sorter = ExternalSorter::new(KeyCodec, &config, &budget, &tracker).unwrap();
            for (i, key) in input.into_iter().enumerate() {
                sorter.push(key).unwrap();
                if run_len != 0 && (i + 1) % run_len == 0 {
                    sorter.spill_buffer().unwrap();
                }
            }
            assert_eq!(sorter.runs.len(), expected_runs);
            if expected_runs == 0 {
                assert!(sorter.is_in_memory());
                assert_eq!(sorter.buffer.data.len(), size_of::<u32>() * input.len());
            } else {
                assert!(sorter.runs.iter().all(|run| run.max_payload_bytes == 0));
                assert!(sorter
                    .runs
                    .iter()
                    .all(|run| run.byte_len > BLOCK_HEADER as u64));
            }
            let mut keys = Vec::new();
            sorter
                .finish(|key| {
                    keys.push(key);
                    Ok(())
                })
                .unwrap();
            assert_eq!(keys, [1, 1, 2, 2, 3, 3, 4, 4]);
            assert_eq!(budget.snapshot().current_bytes, 0);
        }
    }

    #[test]
    fn multi_pass_merge_and_resource_settings_preserve_output() {
        let records = (0_u32..300)
            .map(|index| TestRecord {
                key: (index * 37) % 19,
                tie: (index * 11) % 7,
                payload: index.to_le_bytes().to_vec(),
            })
            .collect::<Vec<_>>();
        let (small, small_tracker, small_budget) = run_sort(records.clone(), 16, 2, 2048);
        let (large, large_tracker, large_budget) = run_sort(records, 2, 16, 64 * 1024);
        assert_eq!(small, large);
        assert!(small_tracker.high_water_bytes() > 0);
        assert_eq!(large_tracker.high_water_bytes(), 0);
        assert!(small_budget.snapshot().peak_bytes <= small_budget.snapshot().limit_bytes);
        assert!(large_budget.snapshot().peak_bytes <= large_budget.snapshot().limit_bytes);
    }

    #[test]
    fn merge_width_follows_memory_and_open_files() {
        assert_eq!(merge_width(64, Some(1024)), 256);
        assert_eq!(merge_width(64, Some(100)), 25);
        assert_eq!(merge_width(64, Some(20)), 5);
        assert_eq!(merge_width(64, Some(8)), 2);
        assert_eq!(merge_width(3, None), 3);
    }

    #[test]
    fn merges_of_any_width_give_the_same_order_within_the_budget() {
        const RUNS: u32 = 100;
        let row = |i: u32| TestRecord {
            key: (i * 37) % 50,
            tie: i % 3,
            payload: i.to_le_bytes().to_vec(),
        };
        let mut expected: Vec<_> = (0..RUNS * 10).map(row).collect();
        expected.sort_by_key(|r| (r.key, r.tie));
        for merge_fan_in in [2, 8, 30, 64, 100] {
            let root = tempfile::tempdir().unwrap();
            let config = ExternalSortConfig {
                temp_root: root.path().to_path_buf(),
                run_budget_divisor: 4,
                merge_fan_in,
            };
            let budget = MemoryBudget::new(64 * 1024 * 1024).unwrap();
            let tracker = SpillDiskTracker::new();
            let mut sorter = ExternalSorter::new(TestCodec, &config, &budget, &tracker).unwrap();
            for i in 0..RUNS * 10 {
                sorter.push(row(i)).unwrap();
                if i % 10 == 9 {
                    sorter.spill_buffer().unwrap();
                }
            }
            assert_eq!(sorter.runs.len(), RUNS as usize);
            let width = sorter.merge_width().min(sorter.runs.len());
            if open_file_limit().is_none_or(|files| files >= 400) {
                assert_eq!(
                    width,
                    if merge_fan_in == ADAPTIVE_FAN_IN {
                        RUNS as usize
                    } else {
                        merge_fan_in
                    }
                );
            }
            assert!(!can_merge_to_sink(&sorter.runs, 100, 4096));
            let mut output = Vec::new();
            sorter
                .finish(|record| {
                    output.push(record);
                    Ok(())
                })
                .unwrap();
            assert_eq!(output, expected);
            assert!(budget.snapshot().peak_bytes <= budget.limit_bytes());
            assert_eq!(budget.snapshot().current_bytes, 0);
        }
    }

    #[test]
    fn variable_width_merge_releases_outliers_and_preserves_the_tight_drain() {
        let root = tempfile::tempdir().unwrap();
        let seed_run = |name: &str, ids: [u8; 2]| {
            let mut writer =
                SpillWriter::create(root.path().join(name), &MemoryBudget::new(1950).unwrap(), 0)
                    .unwrap();
            for id in ids {
                // The longest key and tie never coincide in one record.
                let key = vec![id; [700, 175, 1, 66][usize::from(id)]];
                let tie = vec![0; if id == 2 { 680 } else { 1 }];
                let payload = vec![id; [1900, 140, 130, 120][usize::from(id)]];
                writer
                    .write_record(&key, &tie, id.into(), &payload)
                    .unwrap();
            }
            writer.finish().unwrap()
        };
        let runs = [seed_run("even", [0, 2]), seed_run("odd", [1, 3])];
        let budget = MemoryBudget::new(1950).unwrap();
        assert!(runs[0].max_head_bytes + runs[0].max_payload_bytes > budget.limit_bytes());
        let check = |payload: &[u8]| {
            let id = payload[0];
            assert_eq!(payload.len(), [1900, 140, 130, 120][usize::from(id)]);
            assert!(payload.iter().all(|&byte| byte == id));
            id
        };
        // The callback can still reserve everything except the I/O buffers,
        // other live heap heads and its own exact payload.
        let reserve_remainder = |budget: &MemoryBudget, used: usize| {
            budget.reserve_now(budget.limit_bytes() - used).unwrap()
        };
        let single_io = runs[0].max_block;
        let mut ids = Vec::new();
        drain_one(
            &runs[0],
            ReadMode::Payload,
            &mut |_, _, p| {
                let _sink_credit = reserve_remainder(&budget, single_io + p.len());
                ids.push(check(p));
                Ok(())
            },
            &budget,
        )
        .unwrap();
        assert_eq!(ids, [0, 2]);

        // Too little space for all heap heads AND the sink payload: the
        // existing plan must still progress via an intermediate merged run.
        assert!(!can_merge_to_sink(&runs, 2, budget.limit_bytes()));
        let tracker = SpillDiskTracker::new();
        let mut workspace = Workspace::create(root.path(), &tracker).unwrap();
        let merged = merge_to_run(&runs, &budget, &mut workspace, &mut 0, 1).unwrap();
        ids.clear();
        drain_one(
            &merged,
            ReadMode::Payload,
            &mut |_, _, p| {
                ids.push(check(p));
                Ok(())
            },
            &budget,
        )
        .unwrap();
        assert_eq!(ids, [0, 1, 2, 3]);
        assert_eq!(budget.snapshot().current_bytes, 0);

        // At the normal direct-merge budget the large payload is released
        // before the last row, rather than carried through the entire merge.
        let budget = MemoryBudget::new(4096).unwrap();
        ids.clear();
        merge_to_sink(
            &runs,
            ReadMode::Payload,
            &mut |_, _, p| {
                let id = check(p);
                let other_head = match id {
                    0 => head_memory_bytes(175, 1),
                    1 => head_memory_bytes(1, 680),
                    2 => head_memory_bytes(66, 1),
                    3 => 0,
                    _ => unreachable!(),
                };
                let _sink_credit = reserve_remainder(
                    &budget,
                    MergeCost::for_runs(&runs).buffers() + other_head + p.len(),
                );
                ids.push(id);
                Ok(())
            },
            &budget,
        )
        .unwrap();
        assert_eq!(ids, [0, 1, 2, 3]);
        assert_eq!(budget.snapshot().current_bytes, 0);

        // When a sink stops, the popped node contains a payload, not keys.
        // It must not be compared with the remaining run while propagating Err.
        let error = merge_to_sink(
            &runs,
            ReadMode::Payload,
            &mut |_, _, p| {
                if p[0] == 1 {
                    Err(ExternalSortError::Sink("stop".into()))
                } else {
                    Ok(())
                }
            },
            &budget,
        )
        .unwrap_err();
        assert!(matches!(error, ExternalSortError::Sink(message) if message == "stop"));
        assert_eq!(budget.snapshot().current_bytes, 0);
    }

    #[test]
    fn oversized_record_and_exact_budget_make_progress() {
        let huge = TestRecord {
            key: 1,
            tie: 1,
            payload: vec![7; 16 * 1024],
        };
        let (output, tracker, budget) = run_sort(
            vec![record(2, 0), huge.clone(), record(0, 0)],
            64,
            2,
            32 * 1024,
        );
        assert_eq!(output, vec![record(0, 0), huge, record(2, 0)]);
        assert!(tracker.high_water_bytes() > 0);
        assert!(budget.snapshot().peak_bytes <= budget.snapshot().limit_bytes);
    }

    #[test]
    fn sink_reservation_spills_only_when_required() {
        let input = record(1, 2);
        for expect_spill in [false, true] {
            let root = tempfile::tempdir().unwrap();
            let budget = MemoryBudget::new(1024).unwrap();
            let tracker = SpillDiskTracker::new();
            let config = ExternalSortConfig {
                temp_root: root.path().to_path_buf(),
                run_budget_divisor: 1,
                merge_fan_in: 2,
            };
            let mut sorter = ExternalSorter::new(TestCodec, &config, &budget, &tracker).unwrap();
            for _ in 0..3 {
                sorter.push(input.clone()).unwrap();
            }
            let sink_bytes = available_bytes(&budget) + usize::from(expect_spill);
            let sink_credit = sorter.reserve_for_sink(sink_bytes).unwrap();
            assert_eq!(
                tracker.current_bytes.load(AtomicOrdering::Relaxed) > 0,
                expect_spill
            );
            let mut records = Vec::new();
            sorter
                .finish(|record| {
                    records.push(record);
                    Ok(())
                })
                .unwrap();
            assert_eq!(records, [input.clone(), input.clone(), input.clone()]);
            drop(sink_credit);
            assert_eq!(budget.snapshot().current_bytes, 0);
        }
    }

    #[test]
    fn over_budget_record_does_not_commit_partial_bytes() {
        let root = tempfile::tempdir().unwrap();
        let budget = MemoryBudget::new(1024).unwrap();
        let tracker = SpillDiskTracker::new();
        let config = ExternalSortConfig {
            temp_root: root.path().to_path_buf(),
            run_budget_divisor: 1,
            merge_fan_in: 2,
        };
        let mut sorter = ExternalSorter::new(TestCodec, &config, &budget, &tracker).unwrap();
        sorter.push(record(1, 2)).unwrap();
        let huge = TestRecord {
            payload: vec![7; 1024],
            ..record(1, 2)
        };
        assert!(matches!(
            sorter.push(huge),
            Err(ExternalSortError::Memory(
                MemoryError::MemoryRequestTooLarge { .. }
            ))
        ));
        assert_eq!(budget.snapshot().current_bytes, 0);
        sorter.push(record(0, 1)).unwrap();
        let mut output = Vec::new();
        sorter
            .finish(|record| {
                output.push(record);
                Ok(())
            })
            .unwrap();
        assert_eq!(output, [record(0, 1), record(1, 2)]);
        assert_eq!(budget.snapshot().current_bytes, 0);
        assert_eq!(tracker.current_bytes.load(AtomicOrdering::Relaxed), 0);
    }

    #[test]
    fn truncation_boundary_drop_trailing_bytes_and_bit_flip_are_detected() {
        let root = tempfile::tempdir().unwrap();
        let budget = MemoryBudget::new(4096).unwrap();
        let tracker = SpillDiskTracker::new();
        let config = ExternalSortConfig {
            temp_root: root.path().to_path_buf(),
            run_budget_divisor: 1,
            merge_fan_in: 2,
        };
        let mut sorter = ExternalSorter::new(TestCodec, &config, &budget, &tracker).unwrap();
        sorter.push(record(1, 2)).unwrap();
        sorter.push(record(2, 3)).unwrap();
        sorter.spill_buffer().unwrap();
        let meta = sorter.runs[0].clone();
        let original = fs::read(&meta.path).unwrap();
        assert_eq!(read_and_verify(meta.clone()).unwrap().len(), 2);

        // Mid-record truncation
        let truncated_path = root.path().join("truncated.run");
        fs::write(&truncated_path, &original[..original.len() - 3]).unwrap();
        assert!(matches!(
            read_and_verify(RunMeta {
                path: truncated_path,
                ..meta.clone()
            }),
            Err(ExternalSortError::CorruptSpill { .. })
        ));

        // Clean record-boundary truncation (1 full record dropped: bare EOF must fail)
        let boundary_path = root.path().join("boundary.run");
        fs::write(&boundary_path, &original[..original.len() / 2]).unwrap();
        assert!(matches!(
            read_and_verify(RunMeta {
                path: boundary_path,
                ..meta.clone()
            }),
            Err(ExternalSortError::CorruptSpill { .. })
        ));

        // Trailing bytes after expected record count
        let mut trailing = original.clone();
        trailing.push(0xAA);
        let trailing_path = root.path().join("trailing.run");
        fs::write(&trailing_path, trailing).unwrap();
        assert!(matches!(
            read_and_verify(RunMeta {
                path: trailing_path,
                ..meta.clone()
            }),
            Err(ExternalSortError::CorruptSpill { .. })
        ));

        // Single bit flip in payload (same length, same record count)
        let mut flipped = original;
        let payload_byte = FRAME_HEADER_BYTES + 4 + 4 + 12;
        flipped[payload_byte] ^= 1;
        let flipped_path = root.path().join("flipped.run");
        fs::write(&flipped_path, &flipped).unwrap();
        assert!(matches!(
            read_and_verify(RunMeta {
                path: flipped_path,
                ..meta.clone()
            }),
            Err(ExternalSortError::CorruptSpill { .. })
        ));

        // Bit-flipped payload in a single-run spill must fail before invoking the sink
        fs::write(&meta.path, flipped).unwrap();
        let mut sink_calls = 0_usize;
        let result = sorter.finish(|_record| {
            sink_calls += 1;
            Ok(())
        });
        assert!(matches!(
            result,
            Err(ExternalSortError::CorruptSpill { .. })
        ));
        assert_eq!(sink_calls, 0);
        assert_eq!(budget.snapshot().current_bytes, 0);
        assert_eq!(tracker.current_bytes.load(AtomicOrdering::Relaxed), 0);
    }

    #[test]
    fn failed_sink_cleans_temp_state_and_memory_credit() {
        let root = tempfile::tempdir().unwrap();
        let config = ExternalSortConfig {
            temp_root: root.path().to_path_buf(),
            run_budget_divisor: 32,
            merge_fan_in: 2,
        };
        let budget = MemoryBudget::new(4096).unwrap();
        let tracker = SpillDiskTracker::new();
        let mut sorter = ExternalSorter::new(TestCodec, &config, &budget, &tracker).unwrap();
        for value in (0..100).rev() {
            sorter.push(record(value, 0)).unwrap();
        }
        let mut count = 0;
        let result = sorter.finish(|_item| {
            count += 1;
            if count == 7 {
                Err("intentional sink failure".to_owned())
            } else {
                Ok(())
            }
        });
        assert!(matches!(result, Err(ExternalSortError::Sink(_))));
        assert_eq!(tracker.current_bytes.load(AtomicOrdering::Relaxed), 0);
        assert_eq!(budget.snapshot().current_bytes, 0);
        assert!(fs::read_dir(root.path()).unwrap().next().is_none());
    }
}
