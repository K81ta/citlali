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
use std::io::{self, Read, Seek, SeekFrom, Write};
use std::marker::PhantomData;
use std::mem::size_of;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering as AtomicOrdering};
use std::sync::{Arc, OnceLock};
use std::thread::{self, JoinHandle};

use crc32fast::Hasher;
use postcard::{ser_flavors::Flavor, Error as EncodeError};
use serde::Serialize;
use tempfile::{Builder, TempDir};

use crate::runtime::memory::{Capacity, MemoryError};

mod catalog;
use catalog::Catalog;

// Three u32 lengths and a u64 ordinal in postcard's unsigned varint format.
const MAX_FRAME_HEADER: usize = 3 * 5 + 10;
const BLOCK_BYTES: usize = 128 * 1024;
const BLOCK_HEADER: usize = 16;
const FALLBACK_OPEN_FILES_FAN_IN: usize = 256;
/// Two generation lists and one output segment.
const MERGE_OUTPUT_FILES: u64 = 3;

/// Tracks live and peak bytes held by external-sort spill files, including partially written segments.
#[derive(Debug, Default)]
pub struct SpillDiskTracker(OnceLock<Arc<SpillBytes>>);

#[derive(Debug, Default)]
struct SpillBytes {
    current: AtomicU64,
    high_water: AtomicU64,
}

impl SpillDiskTracker {
    pub const fn new() -> Self {
        Self(OnceLock::new())
    }

    fn counters(&self) -> &Arc<SpillBytes> {
        self.0.get_or_init(Arc::default)
    }

    fn shared(&self) -> Self {
        Self(OnceLock::from(self.counters().clone()))
    }

    pub(crate) fn add_bytes(&self, bytes: u64) {
        let counters = self.counters();
        let previous = counters.current.fetch_add(bytes, AtomicOrdering::Relaxed);
        counters
            .high_water
            .fetch_max(previous.saturating_add(bytes), AtomicOrdering::Relaxed);
    }

    pub(crate) fn remove_bytes(&self, bytes: u64) {
        let previous = self
            .counters()
            .current
            .fetch_sub(bytes, AtomicOrdering::Relaxed);
        debug_assert!(previous >= bytes);
    }

    #[cfg(test)]
    pub(crate) fn live_bytes(&self) -> u64 {
        self.counters().current.load(AtomicOrdering::Relaxed)
    }

    pub fn high_water_bytes(&self) -> u64 {
        self.counters().high_water.load(AtomicOrdering::Relaxed)
    }
}

/// Consumer adapter for ordering and spill payload encoding.
///
/// Keys are compared lexicographically. Equal key/tie pairs are ordered by the
/// stable source ordinal assigned by this sorter. Encoders must be deterministic:
/// one pass measures field lengths and the next writes the admitted row.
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
    /// Optional caller restriction on retained run bytes. One uses the
    /// entire dedicated workspace, subject to the spill writer bound.
    pub run_budget_divisor: usize,
    /// Strict maximum merge width (at least two). Use
    /// [Self::ADAPTIVE_MERGE_FAN_IN] for automatic memory and file limits.
    pub merge_fan_in: usize,
}

impl ExternalSortConfig {
    /// Production consumers already have disjoint capacities.
    pub fn dedicated(temp_root: PathBuf) -> Self {
        Self {
            temp_root,
            run_budget_divisor: 1,
            merge_fan_in: Self::ADAPTIVE_MERGE_FAN_IN,
        }
    }

    /// Size merges by available memory and open file limits.
    pub const ADAPTIVE_MERGE_FAN_IN: usize = usize::MAX;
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
    /// The first bytes of the key, padded with zeros. Most comparisons end
    /// here, without loading two rows from distant parts of the buffer.
    prefix: u128,
    ordinal: u64,
    start: usize,
    key: u32,
    tie: u32,
    payload: u32,
}

impl BufferedRecord {
    fn key<'a>(&self, buffer: &'a [u8]) -> &'a [u8] {
        &buffer[self.start..][..self.key as usize]
    }

    fn tie<'a>(&self, buffer: &'a [u8]) -> &'a [u8] {
        &buffer[self.start + self.key as usize..][..self.tie as usize]
    }

    fn payload<'a>(&self, buffer: &'a [u8]) -> &'a [u8] {
        &buffer[self.start + self.key as usize + self.tie as usize..][..self.payload as usize]
    }
}

fn key_prefix(key: &[u8]) -> u128 {
    let mut prefix = [0; size_of::<u128>()];
    let len = key.len().min(prefix.len());
    prefix[..len].copy_from_slice(&key[..len]);
    u128::from_be_bytes(prefix)
}

#[derive(Default)]
struct RunBuffer {
    data: Vec<u8>,
    records: Vec<BufferedRecord>,
}

impl RunBuffer {
    fn bytes(&self) -> usize {
        self.data.capacity() + self.records.capacity() * size_of::<BufferedRecord>()
    }

    fn sort(&mut self) {
        let data = &self.data;
        self.records.sort_unstable_by(|a, b| {
            a.prefix.cmp(&b.prefix).then_with(|| {
                compare_order(
                    a.key(data),
                    a.tie(data),
                    a.ordinal,
                    b.key(data),
                    b.tie(data),
                    b.ordinal,
                )
            })
        });
    }

    // Grow descriptors first, then data. Each reallocation overlaps only
    // its own old allocation. The spill writer starts after both have ended.
    fn growth(&self, len: usize, retained: usize, peak: usize) -> Option<(usize, usize)> {
        let row = size_of::<BufferedRecord>();
        let old_rows = self.records.capacity() * row;
        let old_data = self.data.capacity();
        let min_rows = old_rows.max((self.records.len() + 1).checked_mul(row)?);
        let min_data = old_data.max(self.data.len().checked_add(len)?);
        let mut rows = old_rows;
        if min_rows > old_rows {
            let mut limit = retained
                .checked_sub(min_data)?
                .min(peak.checked_sub(self.bytes())?);
            if min_data > old_data {
                limit = limit.min(peak.checked_sub(old_data)?.checked_sub(min_data)?);
            }
            let extra = (old_rows / 2).min(limit.checked_sub(min_rows)?);
            rows = min_rows + extra / row * row;
        }
        let mut data = old_data;
        if min_data > old_data {
            let limit = retained
                .min(peak.checked_sub(old_data)?)
                .checked_sub(rows)?;
            data = min_data + (self.data.len() / 2).min(limit.checked_sub(min_data)?);
        }
        Some((rows / row - self.records.len(), data - self.data.len()))
    }

    fn append<R>(
        &mut self,
        codec: &impl SortRecordCodec<R>,
        record: &R,
        ordinal: u64,
        lengths: [usize; 3],
        (rows, bytes): (usize, usize),
    ) -> Result<(), ExternalSortError> {
        let start = self.data.len();
        let [key, tie, len] = lengths;
        self.records
            .try_reserve_exact(rows)
            .map_err(ExternalSortError::Allocation)?;
        self.data
            .try_reserve_exact(bytes)
            .map_err(ExternalSortError::Allocation)?;
        let mut out = SortEncoder {
            data: Some(&mut self.data),
            len: 0,
            limit: len,
        };
        match out.encode(codec, record) {
            Ok(actual) if actual == lengths => (),
            result => {
                self.data.truncate(start);
                return Err(ExternalSortError::Codec(result.err().map_or_else(
                    || "inconsistent encoded row lengths".into(),
                    |e| e.to_string(),
                )));
            }
        }
        // `push` has checked that each field fits.
        self.records.push(BufferedRecord {
            prefix: key_prefix(&self.data[start..start + key]),
            ordinal,
            start,
            key: key as u32,
            tie: (tie - key) as u32,
            payload: (len - tie) as u32,
        });
        Ok(())
    }
}

/// The same deterministic codec measures the row and writes it directly
/// into admitted storage. Neither pass builds an intermediate byte vector.
pub struct SortEncoder<'a> {
    data: Option<&'a mut Vec<u8>>,
    len: usize,
    limit: usize,
}

impl SortEncoder<'_> {
    fn encode<R>(
        &mut self,
        codec: &impl SortRecordCodec<R>,
        record: &R,
    ) -> Result<[usize; 3], EncodeError> {
        codec.encode_sort_key(record, self)?;
        let key = self.len;
        codec.encode_tie_key(record, self)?;
        let tie = self.len;
        if !codec.record_is_sort_key() {
            codec.encode_record(record, self)?;
        }
        Ok([key, tie, self.len])
    }

    #[inline]
    pub fn extend(&mut self, bytes: &[u8]) -> Result<(), EncodeError> {
        if bytes.len() > self.limit - self.len {
            return Err(EncodeError::SerializeBufferFull);
        }
        self.len += bytes.len();
        if let Some(out) = &mut self.data {
            out.extend_from_slice(bytes);
        }
        Ok(())
    }

    #[inline]
    pub fn push(&mut self, byte: u8) -> Result<(), EncodeError> {
        self.extend(&[byte])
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

struct Workspace {
    dir: Option<TempDir>,
    path: PathBuf,
    tracker: SpillDiskTracker,
    live_bytes: AtomicU64,
    /// The sorter is gone, so a run in progress has no reader.
    abandoned: AtomicBool,
}

impl Workspace {
    fn create(root: &Path, tracker: &SpillDiskTracker) -> Result<Self, ExternalSortError> {
        fs::create_dir_all(root).map_err(|source| io_error("create temp root", root, source))?;
        let dir = Builder::new()
            .prefix("citlali-sort-")
            .tempdir_in(root)
            .map_err(|source| io_error("create temp workspace", root, source))?;
        let path = dir.path().to_path_buf();
        Ok(Self {
            dir: Some(dir),
            path,
            tracker: tracker.shared(),
            live_bytes: AtomicU64::new(0),
            abandoned: AtomicBool::new(false),
        })
    }

    fn run_path(&self, generation: u32, index: u64) -> PathBuf {
        self.path.join(format!("g{generation:04}-r{index:08}.run"))
    }

    fn register(&self, bytes: u64) {
        self.live_bytes.fetch_add(bytes, AtomicOrdering::Relaxed);
        self.tracker.add_bytes(bytes);
    }

    fn close(&mut self) -> Result<(), ExternalSortError> {
        if let Some(dir) = self.dir.take() {
            dir.close()
                .map_err(|e| io_error("remove temp workspace", &self.path, e))?;
            self.tracker
                .remove_bytes(std::mem::take(self.live_bytes.get_mut()));
        }
        Ok(())
    }

    fn remove(&self, path: &Path, bytes: u64) -> Result<(), ExternalSortError> {
        fs::remove_file(path).map_err(|source| io_error("remove spill", path, source))?;
        let previous = self.live_bytes.fetch_sub(bytes, AtomicOrdering::Relaxed);
        debug_assert!(previous >= bytes);
        self.tracker.remove_bytes(bytes);
        Ok(())
    }
}

impl Drop for Workspace {
    fn drop(&mut self) {
        let _ = self.close();
        let remaining = std::mem::take(self.live_bytes.get_mut());
        if remaining != 0 {
            self.tracker.remove_bytes(remaining);
        }
    }
}

const SEGMENT_BYTES: u64 = 16 << 20;

// Offset zero through EOF covers the whole completed segment. Advice is
// best effort. Durability errors, unlike cache hints, must abort the sort.
fn discard(_file: &File) {
    #[cfg(target_os = "linux")]
    let _ = rustix::fs::fadvise(_file, 0, None, rustix::fs::Advice::DontNeed);
}

fn sync_segment(mut file: File, path: &Path) -> Result<(), ExternalSortError> {
    file.flush()
        .and_then(|_| file.sync_data())
        .map_err(|e| io_error("sync spill", path, e))?;
    discard(&file);
    Ok(())
}

impl RunMeta {
    fn segment_path(&self, offset: u64) -> PathBuf {
        if offset < SEGMENT_BYTES {
            self.path.clone()
        } else {
            self.path
                .with_extension(format!("s{:08}.run", offset / SEGMENT_BYTES))
        }
    }
}

// A logical run is a sequence of fixed-size files. Even a block header can
// straddle a file boundary. Only the last file may be shorter.
struct Segments<'a> {
    file: Option<File>,
    workspace: &'a Workspace,
}

/// Check the next write on the actual scratch volume. Availability is a
/// snapshot, so short writes and ENOSPC still propagate from the write.
pub(crate) fn check_scratch_space(_file: &File, _needed: usize) -> io::Result<()> {
    #[cfg(unix)]
    {
        let stat = rustix::fs::fstatvfs(_file)?;
        let available = (stat.f_bavail as u64).saturating_mul(stat.f_frsize as u64);
        if available < _needed as u64 {
            return Err(io::Error::new(
                io::ErrorKind::StorageFull,
                format!("scratch write needs {_needed} bytes, {available} available"),
            ));
        }
    }
    Ok(())
}

impl Segments<'_> {
    fn write(&mut self, meta: &mut RunMeta, mut bytes: &[u8]) -> Result<(), ExternalSortError> {
        while !bytes.is_empty() {
            if self.file.is_none() {
                let path = meta.segment_path(meta.byte_len);
                self.file =
                    Some(File::create_new(&path).map_err(|e| io_error("create spill", &path, e))?);
            }
            let room = SEGMENT_BYTES - meta.byte_len % SEGMENT_BYTES;
            let n = bytes.len().min(room as usize);
            let file = self.file.as_mut().unwrap();
            check_scratch_space(file, n)
                .map_err(|e| io_error("check spill space", &meta.path, e))?;
            let n = match file.write(&bytes[..n]) {
                Ok(0) => {
                    return Err(io_error(
                        "write spill",
                        &meta.segment_path(meta.byte_len),
                        io::ErrorKind::WriteZero.into(),
                    ))
                }
                Ok(written) => written,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => {
                    return Err(io_error(
                        "write spill",
                        &meta.segment_path(meta.byte_len),
                        e,
                    ))
                }
            };
            self.workspace.register(n as u64);
            meta.byte_len = meta
                .byte_len
                .checked_add(n as u64)
                .ok_or(ExternalSortError::CounterOverflow("spill length"))?;
            if n as u64 == room {
                sync_segment(self.file.take().unwrap(), &meta.path)?;
            }
            bytes = &bytes[n..];
        }
        Ok(())
    }

    fn read(
        &mut self,
        meta: &RunMeta,
        offset: &mut u64,
        mut bytes: &mut [u8],
    ) -> Result<(), ExternalSortError> {
        if bytes.len() as u64 > meta.byte_len - *offset {
            return Err(corrupt(&meta.path, "truncated block"));
        }
        while !bytes.is_empty() {
            let start = *offset - *offset % SEGMENT_BYTES;
            let len = SEGMENT_BYTES.min(meta.byte_len - start);
            if self.file.is_none() {
                let path = meta.segment_path(start);
                let file = File::open(&path).map_err(|e| io_error("open spill", &path, e))?;
                if file
                    .metadata()
                    .map_err(|e| io_error("stat spill", &path, e))?
                    .len()
                    != len
                {
                    return Err(corrupt(&path, "spill segment size mismatch"));
                }
                self.file = Some(file);
            }
            let n = bytes.len().min((start + len - *offset) as usize);
            self.file
                .as_mut()
                .unwrap()
                .read_exact(&mut bytes[..n])
                .map_err(|e| {
                    if e.kind() == io::ErrorKind::UnexpectedEof {
                        corrupt(&meta.path, "truncated segment")
                    } else {
                        io_error("read spill", &meta.segment_path(start), e)
                    }
                })?;
            *offset += n as u64;
            if *offset == start + len {
                // Close before unlinking, including on platforms that prohibit
                // removing open files. The decoded block stays in memory.
                discard(self.file.as_ref().unwrap());
                self.file = None;
                self.workspace.remove(&meta.segment_path(start), len)?;
            }
            bytes = &mut bytes[n..];
        }
        Ok(())
    }
}

// The block count is the number of record starts, so a continuation of a
// large row can have zero starts. Equal lengths denote a verbatim block.
// One-shot frames never need a history window beyond the caller's output.
// Conservative native workspace allowances for the locked zstd build.
// Stable sizeof() checks below detect drift in the one-shot contexts.
const fn compression_bytes() -> usize {
    1 << 20
}
const fn decompression_bytes() -> usize {
    128 << 10
}
fn writer_bytes() -> usize {
    BLOCK_BYTES + zstd_safe::compress_bound(BLOCK_BYTES) + compression_bytes()
}

fn allows_compression(limit: usize) -> bool {
    3 * BLOCK_BYTES + decompression_bytes() <= limit / 8 && writer_bytes() < limit
}

fn reserved_vec<T>(capacity: usize) -> Result<Vec<T>, ExternalSortError> {
    let mut data = Vec::new();
    data.try_reserve_exact(capacity)
        .map_err(ExternalSortError::Allocation)?;
    Ok(data)
}

fn zeroed_bytes(len: usize) -> Result<Vec<u8>, ExternalSortError> {
    let mut data = reserved_vec(len)?;
    data.resize(len, 0);
    Ok(data)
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
}

impl BlockWriter {
    fn new(budget: &Capacity, used: usize, max_row: usize) -> Result<Self, ExternalSortError> {
        budget.check(used)?;
        let free = budget.limit_bytes() - used;
        let direct_limit = (budget.limit_bytes() / 64).clamp(1, BLOCK_BYTES);
        let (capacity, compressor) = if free >= writer_bytes()
            && allows_compression(budget.limit_bytes())
            && budget.limit_bytes().saturating_sub(max_row)
                >= 2 * BLOCK_BYTES + decompression_bytes()
        {
            (
                BLOCK_BYTES,
                Some(Compressor {
                    context: zstd_safe::CCtx::try_create().ok_or_else(|| {
                        ExternalSortError::Codec("cannot allocate compressor".into())
                    })?,
                    encoded: zeroed_bytes(zstd_safe::compress_bound(BLOCK_BYTES))?,
                }),
            )
        } else {
            (
                if free >= direct_limit {
                    direct_limit
                } else {
                    0
                },
                None,
            )
        };
        Ok(Self {
            raw: reserved_vec(capacity)?,
            starts: 0,
            compressor,
            direct_limit,
        })
    }
}

struct SpillWriter<'a> {
    meta: RunMeta,
    segments: Segments<'a>,
    block: BlockWriter,
}

impl<'a> SpillWriter<'a> {
    fn create(
        workspace: &'a Workspace,
        path: PathBuf,
        budget: &Capacity,
        max_row: usize,
        used: usize,
    ) -> Result<Self, ExternalSortError> {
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
            segments: Segments {
                file: None,
                workspace,
            },
            block: BlockWriter::new(budget, used, max_row)?,
        })
    }

    fn store(
        segments: &mut Segments<'_>,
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
        segments.write(meta, &header)?;
        segments.write(meta, stored)?;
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
            if codec.context.sizeof() > compression_bytes() {
                return Err(ExternalSortError::Configuration(
                    "zstd compression workspace exceeded".into(),
                ));
            }
            if len < raw.len() {
                stored = &codec.encoded[..len];
            }
        }
        Self::store(
            &mut self.segments,
            &mut self.meta,
            raw,
            stored,
            block.starts,
        )?;
        block.raw.clear();
        block.starts = 0;
        Ok(())
    }

    fn write_piece(&mut self, mut bytes: &[u8], mut starts: u32) -> Result<(), ExternalSortError> {
        while !bytes.is_empty() {
            if self.block.raw.capacity() == 0 {
                let (chunk, rest) = bytes.split_at(bytes.len().min(self.block.direct_limit));
                Self::store(&mut self.segments, &mut self.meta, chunk, chunk, starts)?;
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

    fn write_header(
        &mut self,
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
        let mut header = [0; MAX_FRAME_HEADER];
        let encoded =
            postcard::to_slice(&(key_len, tie_len, payload_len_u32, ordinal), &mut header)
                .map_err(|e| ExternalSortError::Codec(e.to_string()))?;
        self.write_piece(encoded, 1)?;
        self.write_piece(key, 0)?;
        self.write_piece(tie, 0)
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
        self.write_header(key, tie, payload.len(), ordinal)?;
        self.write_piece(payload, 0)?;
        self.record_written(key.len(), tie.len(), payload.len());
        Ok(())
    }

    fn write_from_reader(
        &mut self,
        node: &HeapNode,
        reader: &mut SpillReader,
        decoder: &mut Decoder,
    ) -> Result<(), ExternalSortError> {
        self.write_header(
            node.key(),
            node.tie(),
            node.frame.payload_len,
            node.frame.ordinal,
        )?;
        let mut remaining = node.frame.payload_len;
        while remaining != 0 {
            reader.refill(decoder)?;
            let take = remaining.min(reader.block.len() - reader.position);
            self.write_piece(&reader.block[reader.position..reader.position + take], 0)?;
            reader.position += take;
            remaining -= take;
        }
        self.record_written(node.key().len(), node.tie().len(), node.frame.payload_len);
        Ok(())
    }

    fn finish(mut self) -> Result<RunMeta, ExternalSortError> {
        self.flush_block()?;
        if let Some(file) = self.segments.file.take() {
            sync_segment(file, &self.meta.path)?;
        }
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

#[derive(Default)]
struct RowBytes {
    data: Box<[u8]>,
}

impl RowBytes {
    fn resize(&mut self, len: usize) -> Result<(), ExternalSortError> {
        if self.data.len() != len {
            self.data = Box::default();
            self.data = zeroed_bytes(len)?.into_boxed_slice();
        }
        Ok(())
    }
}

#[derive(Default)]
struct RawBlock {
    remaining: usize,
    checksum: u32,
    crc: Hasher,
    checked: bool,
}

// All readers advance on one thread. Only the decoded block is per run.
// The input scratch and single decompressor are lent to the active reader.
struct Decoder {
    stream: Option<RawBlock>,
    context: Option<zstd_safe::DCtx<'static>>,
    encoded: Vec<u8>,
}

impl Decoder {
    fn new(runs: &[RunMeta], budget: &Capacity) -> Result<Self, ExternalSortError> {
        Self::allocate(MergeCost::for_runs(runs), budget)
    }

    fn allocate(plan: MergeCost, budget: &Capacity) -> Result<Self, ExternalSortError> {
        budget.check(plan.buffers())?;
        let context =
            if plan.compressed == 0 {
                None
            } else {
                Some(zstd_safe::DCtx::try_create().ok_or_else(|| {
                    ExternalSortError::Codec("cannot allocate decompressor".into())
                })?)
            };
        if context
            .as_ref()
            .is_some_and(|ctx| ctx.sizeof() > decompression_bytes())
        {
            return Err(ExternalSortError::Configuration(
                "zstd decoder workspace exceeded".into(),
            ));
        }
        Ok(Self {
            stream: None,
            context,
            encoded: zeroed_bytes(plan.compressed)?,
        })
    }
}

struct SpillReader<'a> {
    meta: &'a RunMeta,
    segments: Segments<'a>,
    block: Vec<u8>,
    position: usize,
    starts: u32,
    records_read: u64,
    bytes_read: u64,
}

impl<'a> SpillReader<'a> {
    fn open_all(
        runs: &'a [RunMeta],
        workspace: &'a Workspace,
    ) -> Result<Vec<Self>, ExternalSortError> {
        let mut readers = reserved_vec(runs.len())?;
        for run in runs {
            readers.push(Self::open(run, workspace, run.max_block)?);
        }
        Ok(readers)
    }

    fn open(
        meta: &'a RunMeta,
        workspace: &'a Workspace,
        capacity: usize,
    ) -> Result<Self, ExternalSortError> {
        Ok(Self {
            block: reserved_vec(capacity)?,
            meta,
            segments: Segments {
                file: None,
                workspace,
            },
            position: 0,
            starts: 0,
            records_read: 0,
            bytes_read: 0,
        })
    }

    fn refill(&mut self, decoder: &mut Decoder) -> Result<(), ExternalSortError> {
        if self.position < self.block.len()
            || decoder
                .stream
                .as_ref()
                .is_some_and(|block| block.remaining != 0)
        {
            return Ok(());
        }
        let path = &self.meta.path;
        if self.starts != 0 {
            return Err(corrupt(path, "block record count mismatch"));
        }
        crate::runtime::cancel::check().map_err(|_| ExternalSortError::Cancelled)?;
        let mut header = [0; BLOCK_HEADER];
        self.segments
            .read(self.meta, &mut self.bytes_read, &mut header)?;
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
            || stored as u64 > self.meta.byte_len - self.bytes_read
        {
            return Err(corrupt(path, "invalid block lengths or record count"));
        }
        self.starts = starts;
        let mut crc = Hasher::new();
        crc.update(&header[..12]);
        if let Some(block) = &mut decoder.stream {
            // A raw run has max_compressed == 0, so the length checks
            // above also require stored == decoded.
            *block = RawBlock {
                remaining: stored,
                checksum,
                crc,
                checked: false,
            };
            return Ok(());
        }
        self.block.resize(decoded, 0);
        if stored == decoded {
            self.segments
                .read(self.meta, &mut self.bytes_read, &mut self.block)?;
        } else {
            let input = &mut decoder.encoded[..stored];
            self.segments.read(self.meta, &mut self.bytes_read, input)?;
            let context = decoder.context.as_mut().expect("compressed run admitted");
            if context.decompress(&mut self.block[..], input) != Ok(decoded) {
                return Err(corrupt(path, "invalid compressed block"));
            }
        }
        crc.update(&self.block);
        if crc.finalize() != checksum {
            return Err(corrupt(path, "block checksum mismatch"));
        }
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
            if let Some(block) = &mut decoder.stream {
                let n = output.len().min(block.remaining);
                self.segments
                    .read(self.meta, &mut self.bytes_read, &mut output[..n])?;
                block.crc.update(&output[..n]);
                block.remaining -= n;
                if block.remaining == 0 {
                    if std::mem::take(&mut block.crc).finalize() != block.checksum {
                        return Err(corrupt(&self.meta.path, "block checksum mismatch"));
                    }
                    if self.starts != 0 {
                        return Err(corrupt(&self.meta.path, "block record count mismatch"));
                    }
                }
                output = &mut output[n..];
                continue;
            }
            let n = output.len().min(self.block.len() - self.position);
            output[..n].copy_from_slice(&self.block[self.position..self.position + n]);
            self.position += n;
            output = &mut output[n..];
        }
        Ok(())
    }

    // Direct writes end a block at every record boundary. If the budget
    // shrank after a buffered raw spill, a block may instead span rows.
    // Check its unread suffix once before exposing the first such row,
    // without advancing the reader or reclaiming its segments.
    fn verify_row(&self, decoder: &mut Decoder) -> Result<(), ExternalSortError> {
        let Some(block) = &mut decoder.stream else {
            return Ok(());
        };
        if block.remaining == 0 || block.checked {
            return Ok(());
        }
        let mut crc = block.crc.clone();
        let mut offset = self.bytes_read;
        let mut left = block.remaining;
        let mut scratch = [0; 1024];
        while left != 0 {
            let path = self.meta.segment_path(offset);
            let start = offset % SEGMENT_BYTES;
            let mut file = File::open(&path).map_err(|e| io_error("open spill", &path, e))?;
            file.seek(SeekFrom::Start(start))
                .map_err(|e| io_error("seek spill", &path, e))?;
            let mut chunk = left.min((SEGMENT_BYTES - start) as usize);
            while chunk != 0 {
                let n = chunk.min(scratch.len());
                file.read_exact(&mut scratch[..n])
                    .map_err(|e| io_error("read spill", &path, e))?;
                crc.update(&scratch[..n]);
                chunk -= n;
                left -= n;
                offset += n as u64;
            }
        }
        if crc.finalize() != block.checksum || self.starts == 0 {
            return Err(corrupt(&self.meta.path, "invalid shared raw block"));
        }
        block.checked = true;
        Ok(())
    }

    fn verify_complete(&self) -> Result<(), ExternalSortError> {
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
        if self.records_read == self.meta.record_count {
            if decoder
                .stream
                .as_ref()
                .is_some_and(|block| block.remaining != 0)
            {
                return Err(corrupt(&self.meta.path, "incomplete raw block"));
            }
            self.verify_complete()?;
            return Ok(None);
        }

        self.refill(decoder)?;
        self.starts = self
            .starts
            .checked_sub(1)
            .ok_or_else(|| corrupt(&self.meta.path, "missing record start"))?;
        // Most headers can be decoded in place. Only a header crossing a
        // block boundary needs to be reassembled, one bounded byte at a time.
        type Header = (u32, u32, u32, u64);
        let remaining = &self.block[self.position..];
        let (key_len, tie_len, payload_len, ordinal) =
            if let Ok((header, rest)) = postcard::take_from_bytes::<Header>(remaining) {
                self.position = self.block.len() - rest.len();
                header
            } else {
                let mut bytes = [0; MAX_FRAME_HEADER];
                let mut ends = 0;
                for byte in &mut bytes {
                    self.read_exact_raw(decoder, std::slice::from_mut(byte))?;
                    ends += usize::from(*byte < 128);
                    if ends == 4 {
                        break;
                    }
                }
                postcard::from_bytes::<Header>(&bytes)
                    .map_err(|_| corrupt(&self.meta.path, "invalid record header"))?
            };
        let (key_len, tie_len, payload_len) =
            (key_len as usize, tie_len as usize, payload_len as usize);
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
        node.bytes.resize(frame.head_len)?;
        self.read_exact_raw(decoder, &mut node.bytes.data)?;
        node.frame = frame;
        Ok(true)
    }
}

/// Sorts one buffer and writes it as a run. Nothing here depends on the codec.
fn write_run(
    mut buffer: RunBuffer,
    workspace: &Workspace,
    path: PathBuf,
    capacity: &Capacity,
) -> Result<RunMeta, ExternalSortError> {
    buffer.sort();
    let mut writer =
        SpillWriter::create(workspace, path, capacity, buffer.data.len(), buffer.bytes())?;
    let data = &buffer.data;
    for record in &buffer.records {
        crate::runtime::cancel::check().map_err(|_| ExternalSortError::Cancelled)?;
        if workspace.abandoned.load(AtomicOrdering::Relaxed) {
            return Err(ExternalSortError::Cancelled);
        }
        writer.write_record(
            record.key(data),
            record.tie(data),
            record.ordinal,
            record.payload(data),
        )?;
    }
    writer.finish()
}

/// The single run that a sorter writes while it takes further records.
struct Writing {
    run: JoinHandle<Result<RunMeta, ExternalSortError>>,
    // Includes the worker stack and compressor until join.
    bytes: usize,
}

const WRITER_STACK: usize = 512 << 10;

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
    run_bytes: usize,
    merge_fan_in: usize,
    capacity: Capacity,
    background: bool,
    writing: Option<Writing>,
    workspace: Arc<Workspace>,
    input_records: u64,
    next_run_index: u64,
    runs: Catalog,
    buffer: RunBuffer,
    codec: C,
    // Keep the public borrowing contract while the worker owns a counter handle.
    tracker: PhantomData<&'a SpillDiskTracker>,
    record: PhantomData<fn(R)>,
}

impl<R, C> Drop for ExternalSorter<'_, R, C> {
    fn drop(&mut self) {
        if let Some(writing) = self.writing.take() {
            self.workspace
                .abandoned
                .store(true, AtomicOrdering::Relaxed);
            // The owner is already exiting, possibly unwinding.
            let _ = writing.run.join();
        }
    }
}

impl<'a, R, C> ExternalSorter<'a, R, C>
where
    C: SortRecordCodec<R>,
{
    pub fn new(
        codec: C,
        config: &ExternalSortConfig,
        capacity: &Capacity,
        spill_tracker: &'a SpillDiskTracker,
    ) -> Result<Self, ExternalSortError> {
        validate_config(config)?;
        let workspace = Arc::new(Workspace::create(&config.temp_root, spill_tracker)?);
        // Runs and compression coexist when spilling. Merge readers are
        // admitted later against the remaining space including any tail.
        let limit = capacity.limit_bytes();
        let writer = if allows_compression(limit) {
            writer_bytes()
        } else {
            0
        };
        let run_bytes = (limit / config.run_budget_divisor)
            .max(1)
            .min(limit - writer);
        Ok(Self {
            run_bytes,
            merge_fan_in: config.merge_fan_in,
            capacity: *capacity,
            background: false,
            writing: None,
            workspace,
            input_records: 0,
            next_run_index: 0,
            runs: Catalog::default(),
            buffer: RunBuffer::default(),
            codec,
            tracker: PhantomData,
            record: PhantomData,
        })
    }

    /// Write full runs on a thread of their own, so that the caller can go on.
    /// Both buffers together stay within the capacity of the sorter.
    pub(crate) fn in_background(mut self, enabled: bool) -> Self {
        self.background = enabled;
        self
    }

    pub fn push(&mut self, record: R) -> Result<(), ExternalSortError> {
        let mut measure = SortEncoder {
            data: None,
            len: 0,
            limit: usize::MAX,
        };
        let lengths = measure
            .encode(&self.codec, &record)
            .map_err(|e| ExternalSortError::Codec(e.to_string()))?;
        let [key, tie, len] = lengths;
        if [key, tie - key, len - tie]
            .into_iter()
            .any(|n| u32::try_from(n).is_err())
        {
            return Err(ExternalSortError::CounterOverflow("encoded field length"));
        }
        let needed = len
            .checked_add(size_of::<BufferedRecord>())
            .ok_or(ExternalSortError::CounterOverflow("row size"))?;
        self.capacity.check(needed)?;
        let next = self
            .input_records
            .checked_add(1)
            .ok_or(ExternalSortError::CounterOverflow("record count"))?;
        let growth = loop {
            // The previous run keeps its share until the rest is used up.
            // Runs therefore end at the same records at any writing speed.
            let free =
                self.capacity.limit_bytes() - self.writing.as_ref().map_or(0, |run| run.bytes);
            if let Some(growth) = self.buffer.growth(len, self.run_bytes, free) {
                break growth;
            }
            if self.writing.is_some() {
                self.collect_run()?;
            } else if self.buffer.records.is_empty() {
                // A single row can fill the entire workspace. The writer
                // streams raw bytes if its compression buffers do not fit.
                break (1, len);
            } else {
                self.write_buffer(self.background, needed)?;
            }
        };
        self.buffer
            .append(&self.codec, &record, self.input_records, lengths, growth)?;
        self.input_records = next;
        drop(record);
        if needed > self.run_bytes {
            self.spill()?;
        }
        Ok(())
    }

    fn next_run_path(&mut self, generation: u32) -> Result<PathBuf, ExternalSortError> {
        let index = self.next_run_index;
        self.next_run_index = index
            .checked_add(1)
            .ok_or(ExternalSortError::CounterOverflow("run index"))?;
        Ok(self.workspace.run_path(generation, index))
    }

    /// Write all buffered records and wait for the completed run.
    pub(crate) fn spill(&mut self) -> Result<(), ExternalSortError> {
        self.collect_run()?;
        if self.buffer.records.is_empty() {
            return Ok(());
        }
        self.write_buffer(false, 0)
    }

    fn write_buffer(&mut self, background: bool, next_row: usize) -> Result<(), ExternalSortError> {
        debug_assert!(self.writing.is_none());
        let path = self.next_run_path(0)?;
        let buffer = std::mem::take(&mut self.buffer);
        let capacity = self.capacity;
        // If even the next row would block, write inline. The same bound
        // covers the smaller uncompressed writer on low-memory paths.
        let bytes = buffer.bytes().saturating_add(writer_bytes() + WRITER_STACK);
        if !background || bytes > capacity.limit_bytes() - next_row {
            let run = write_run(buffer, &self.workspace, path, &capacity)?;
            return self.runs.push(&self.workspace, run);
        }
        let workspace = self.workspace.clone();
        let run = thread::Builder::new()
            .name("sort-writer".into())
            .stack_size(WRITER_STACK)
            .spawn(move || write_run(buffer, &workspace, path, &capacity))
            .map_err(|e| io_error("start writer", &self.workspace.path, e))?;
        self.writing = Some(Writing { run, bytes });
        Ok(())
    }

    pub(crate) fn collect_run(&mut self) -> Result<(), ExternalSortError> {
        if let Some(writing) = self.writing.take() {
            let run = writing
                .run
                .join()
                .unwrap_or_else(|panic| std::panic::resume_unwind(panic))?;
            self.runs.push(&self.workspace, run)?;
        }
        Ok(())
    }

    fn merge_width(&self) -> usize {
        merge_width(self.merge_fan_in, open_file_limit())
    }

    pub(crate) fn is_in_memory(&self) -> bool {
        self.runs.is_empty() && self.writing.is_none()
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
        self.collect_run()?;
        // A run that could not be written took its rows with it. Its error
        // has been returned already, but must not turn into a partial result.
        if self.runs.records() + self.buffer.records.len() as u64 != self.input_records {
            return Err(corrupt(&self.workspace.path, "sort record count mismatch"));
        }
        if self.is_in_memory() {
            self.buffer.sort();
            let data = &self.buffer.data;
            for row in &self.buffer.records {
                crate::runtime::cancel::check().map_err(|_| ExternalSortError::Cancelled)?;
                consume(&self.codec, row.key(data), row.tie(data), row.payload(data))?;
            }
            return self.close();
        }

        let fan_in = self.merge_width();
        if !self.buffer.records.is_empty() {
            if self
                .runs
                .fits_sink(fan_in, self.capacity.limit_bytes() - self.buffer.bytes())
            {
                self.buffer.sort();
            } else {
                self.spill()?;
            }
        }
        let mut runs = std::mem::take(&mut self.runs);
        let mut emit =
            |key: &[u8], tie: &[u8], payload: &[u8]| consume(&self.codec, key, tie, payload);
        let count = loop {
            if runs.len() == 1 && self.buffer.records.is_empty() {
                let run = runs.single(&self.workspace)?;
                break drain_one(&self.workspace, &run, mode, &mut emit, &self.capacity)?;
            }
            if runs.fits_sink(fan_in, self.capacity.limit_bytes() - self.buffer.bytes()) {
                let group = runs.collect_group(&self.workspace)?;
                break merge_to_sink(
                    &self.workspace,
                    &self.buffer,
                    &group,
                    mode,
                    &mut emit,
                    &self.capacity,
                )?;
            }
            runs = runs.merge_pass(
                &self.workspace,
                fan_in,
                &self.capacity,
                &mut self.next_run_index,
            )?;
        };
        if count != self.input_records {
            return Err(corrupt(&self.workspace.path, "sort record count mismatch"));
        }
        self.close()
    }

    fn close(&mut self) -> Result<(), ExternalSortError> {
        Arc::get_mut(&mut self.workspace)
            .expect("the writer has been joined")
            .close()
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
    let by_files = open_files.map_or(FALLBACK_OPEN_FILES_FAN_IN, |files| {
        usize::try_from(files.saturating_sub(MERGE_OUTPUT_FILES)).unwrap_or(usize::MAX)
    });
    configured.min(by_files)
}

/// Remaining descriptors at merge entry, with a conservative fallback
/// when live descriptors cannot be enumerated.
fn open_file_limit() -> Option<u64> {
    #[cfg(unix)]
    {
        let limit = rustix::process::getrlimit(rustix::process::Resource::Nofile).current?;
        #[cfg(target_os = "linux")]
        if let Ok(entries) = fs::read_dir("/proc/self/fd") {
            // Exclude the directory descriptor opened by read_dir.
            return Some(limit.saturating_sub(entries.count().saturating_sub(1) as u64));
        }
        Some(limit / 4)
    }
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
        // Readers borrow metadata and paths from the active group.
        // A single-run drain uses stack storage instead.
        let reader = run
            .max_block
            .saturating_add(size_of::<SpillReader>())
            .saturating_add(size_of::<RunMeta>())
            .saturating_add(run.path.capacity());
        Self {
            blocks: self.blocks.saturating_add(reader),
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

fn merge_to_run(
    runs: &[RunMeta],
    memory_budget: &Capacity,
    workspace: &Workspace,
    next_run_index: &mut u64,
    generation: u32,
) -> Result<RunMeta, ExternalSortError> {
    let mut decoder = Decoder::new(runs, memory_budget)?;
    let index = *next_run_index;
    *next_run_index = index
        .checked_add(1)
        .ok_or(ExternalSortError::CounterOverflow("run index"))?;
    let path = workspace.run_path(generation, index);
    // An intermediate run must remain readable even if its largest row
    // fills the final drain. In that case force streamable raw blocks.
    let max_row = runs.iter().map(|run| run.max_body_bytes).max().unwrap_or(0);
    let mut writer = SpillWriter::create(
        workspace,
        path,
        memory_budget,
        max_row,
        MergeCost::for_runs(runs).intermediate(),
    )?;
    let mut readers = SpillReader::open_all(runs, workspace)?;
    merge_heads(&mut readers, &mut decoder, |node, reader, decoder| {
        // The spill-to-spill copy needs the key and tie bytes to stay live.
        writer.write_from_reader(node, reader, decoder)
    })?;
    let output = writer.finish()?;
    debug_assert_eq!(
        output.record_count,
        runs.iter().map(|run| run.record_count).sum::<u64>()
    );
    Ok(output)
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum ReadMode {
    Key,
    Payload,
    Parts,
}

fn merge_to_sink(
    workspace: &Workspace,
    tail: &RunBuffer,
    runs: &[RunMeta],
    mode: ReadMode,
    emit: &mut impl FnMut(&[u8], &[u8], &[u8]) -> Result<(), ExternalSortError>,
    memory_budget: &Capacity,
) -> Result<u64, ExternalSortError> {
    memory_budget.check(
        MergeCost::for_runs(runs)
            .sink()
            .saturating_add(tail.bytes()),
    )?;
    let mut decoder = Decoder::new(runs, memory_budget)?;
    let mut readers = SpillReader::open_all(runs, workspace)?;
    // The merge plan admits all heads and one maximum payload. Borrowed
    // sinks keep the winning head live and reuse this slot across all runs.
    let mut payload = RowBytes::default();
    if mode == ReadMode::Parts {
        payload.resize(runs.iter().map(|r| r.max_payload_bytes).max().unwrap_or(0))?;
    }
    let mut rows = tail.records.iter().peekable();
    let count = merge_heads(&mut readers, &mut decoder, |node, reader, decoder| {
        while let Some(row) = rows.next_if(|row| {
            compare_order(
                row.key(&tail.data),
                row.tie(&tail.data),
                row.ordinal,
                node.key(),
                node.tie(),
                node.frame.ordinal,
            )
            .is_lt()
        }) {
            crate::runtime::cancel::check().map_err(|_| ExternalSortError::Cancelled)?;
            emit(
                row.key(&tail.data),
                row.tie(&tail.data),
                row.payload(&tail.data),
            )?;
        }
        match mode {
            ReadMode::Key => emit(node.key(), &[], &[]),
            ReadMode::Payload => {
                // Replace the winning head with the exact owned payload.
                node.bytes.resize(node.frame.payload_len)?;
                reader.read_exact_raw(decoder, &mut node.bytes.data)?;
                emit(&[], &[], &node.bytes.data)
            }
            ReadMode::Parts => {
                let bytes = &mut payload.data[..node.frame.payload_len];
                reader.read_exact_raw(decoder, bytes)?;
                emit(node.key(), node.tie(), bytes)
            }
        }
    })?;
    for row in rows {
        crate::runtime::cancel::check().map_err(|_| ExternalSortError::Cancelled)?;
        emit(
            row.key(&tail.data),
            row.tie(&tail.data),
            row.payload(&tail.data),
        )?;
    }
    Ok(count + tail.records.len() as u64)
}

fn drain_one(
    workspace: &Workspace,
    run: &RunMeta,
    mode: ReadMode,
    emit: &mut impl FnMut(&[u8], &[u8], &[u8]) -> Result<(), ExternalSortError>,
    memory_budget: &Capacity,
) -> Result<u64, ExternalSortError> {
    // A direct spill can occupy almost the entire budget. Its raw blocks
    // can go straight into the row without a second allocation.
    let row_bytes = if mode == ReadMode::Payload {
        run.max_payload_bytes
    } else {
        run.max_body_bytes
    };
    let stream = run.max_compressed == 0
        && run.max_block.saturating_add(row_bytes) > memory_budget.limit_bytes();
    let capacity = if stream { 0 } else { run.max_block };
    let decode = if run.max_compressed > 0 {
        decompression_bytes()
    } else {
        0
    };
    memory_budget.check(
        row_bytes
            .saturating_add(capacity)
            .saturating_add(run.max_compressed)
            .saturating_add(decode),
    )?;
    let mut decoder = Decoder::allocate(
        MergeCost {
            blocks: capacity,
            compressed: run.max_compressed,
            ..MergeCost::default()
        },
        memory_budget,
    )?;
    if stream {
        decoder.stream = Some(RawBlock::default());
    }
    let mut reader = SpillReader::open(run, workspace, capacity)?;
    let mut output_records = 0_u64;
    let mut row = RowBytes::default();
    if mode == ReadMode::Parts {
        row.resize(run.max_body_bytes)?;
    }
    while let Some(frame) = reader.next_frame(&mut decoder)? {
        if mode == ReadMode::Payload {
            let mut skip = [0; 256];
            let mut remaining = frame.head_len;
            while remaining != 0 {
                let n = remaining.min(skip.len());
                reader.read_exact_raw(&mut decoder, &mut skip[..n])?;
                remaining -= n;
            }
            row.resize(frame.payload_len)?;
            reader.read_exact_raw(&mut decoder, &mut row.data)?;
            reader.verify_row(&mut decoder)?;
            emit(&[], &[], &row.data)?;
        } else {
            if mode == ReadMode::Key {
                row.resize(frame.head_len)?;
            }
            reader.read_exact_raw(&mut decoder, &mut row.data[..frame.head_len])?;
            let (head, tail) = row.data.split_at_mut(frame.head_len);
            let payload = &mut tail[..frame.payload_len];
            reader.read_exact_raw(&mut decoder, payload)?;
            reader.verify_row(&mut decoder)?;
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
    mut emit: impl FnMut(&mut HeapNode, &mut SpillReader, &mut Decoder) -> Result<(), ExternalSortError>,
) -> Result<u64, ExternalSortError> {
    let mut heap = BinaryHeap::new();
    heap.try_reserve_exact(readers.len())
        .map_err(ExternalSortError::Allocation)?;
    for (run_index, reader) in readers.iter_mut().enumerate() {
        let mut node = HeapNode {
            run_index,
            frame: Frame::default(),
            bytes: RowBytes::default(),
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
mod tests;
