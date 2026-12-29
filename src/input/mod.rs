use crate::runtime::memory::{MemoryAccount, MemoryBudget, MemoryError};
use std::fmt;
use std::io;
use std::mem::size_of;
use std::path::PathBuf;
use std::sync::atomic::AtomicBool;

mod fastq;
mod replay;
pub(crate) use self::fastq::{fastq_prefix, is_iupac_dna};
use self::fastq::{read_identity, SourceReader};
pub(crate) use self::fastq::{FragmentRecords, RawRecord};
use replay::PrefixReplayReader;

pub const MAX_BATCH_OWNED_BYTES: usize = u32::MAX as usize;
#[derive(
    Clone, Copy, Debug, Eq, Hash, Ord, PartialEq, PartialOrd, serde::Serialize, serde::Deserialize,
)]
#[repr(u8)]
pub enum ReadRole {
    R1,
    R2,
}

impl ReadRole {
    pub const ALL: [Self; 2] = [Self::R1, Self::R2];

    pub const fn index(self) -> usize {
        match self {
            Self::R1 => 0,
            Self::R2 => 1,
        }
    }
}

impl fmt::Display for ReadRole {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::R1 => "R1",
            Self::R2 => "R2",
        })
    }
}

/// The layout of one library: an ordered file list for each stream, or one path per stream for a lane.
#[derive(Clone, Debug)]
pub enum FastqInput<P = PathBuf> {
    Single(P),
    Paired { r1: P, r2: P },
    Interleaved(P),
}

impl<P> FastqInput<P> {
    pub fn is_paired(&self) -> bool {
        !matches!(self, Self::Single(_))
    }
}

impl FastqInput<Vec<PathBuf>> {
    /// Validate all paths before mapping, without opening a FIFO ahead of its turn.
    pub(crate) fn into_lanes(self) -> Result<Vec<FastqInput>, String> {
        let lanes: Vec<_> = match self {
            Self::Single(paths) => paths.into_iter().map(FastqInput::Single).collect(),
            Self::Interleaved(paths) => paths.into_iter().map(FastqInput::Interleaved).collect(),
            Self::Paired { r1, r2 } => {
                if r1.len() != r2.len() {
                    return Err(format!(
                        "FASTQ file counts differ: -1 has {}, -2 has {}; supply one R2 file for each R1 file",
                        r1.len(),
                        r2.len()
                    ));
                }
                r1.into_iter()
                    .zip(r2)
                    .map(|(r1, r2)| FastqInput::Paired { r1, r2 })
                    .collect()
            }
        };
        validate_lane_paths(&lanes).map_err(|e| e.to_string())?;
        Ok(lanes)
    }
}

// Check paths as supplied, not by inode. Open only regular files; opening a FIFO
// here could block a producer that expects the preceding lanes to be consumed.
fn validate_lane_paths(lanes: &[FastqInput]) -> Result<(), InputError> {
    if lanes.is_empty() {
        return Err(InputError::Message(
            "at least one FASTQ input is required".into(),
        ));
    }
    let mut seen = std::collections::HashSet::new();
    for lane in lanes {
        let (r1, r2) = match lane {
            FastqInput::Single(path) | FastqInput::Interleaved(path) => (path, None),
            FastqInput::Paired { r1, r2 } => (r1, Some(r2)),
        };
        for (role, path) in std::iter::once((ReadRole::R1, r1)).chain(r2.map(|p| (ReadRole::R2, p)))
        {
            if !seen.insert(path.as_os_str()) {
                return Err(InputError::Message(if path.as_os_str() == "-" {
                    "standard input (-) can be listed only once".into()
                } else {
                    format!(
                        "the same FASTQ file was listed more than once: {}",
                        path.display()
                    )
                }));
            }
            if path.as_os_str() != "-" {
                let file_error = |source| InputError::Io {
                    role,
                    path: path.to_owned(),
                    source,
                };
                let metadata = std::fs::metadata(path).map_err(file_error)?;
                if metadata.is_dir() {
                    return Err(InputError::Message(format!(
                        "{} is a directory, not a FASTQ file",
                        path.display()
                    )));
                }
                if metadata.is_file() {
                    std::fs::File::open(path).map_err(file_error)?;
                }
            }
        }
    }
    Ok(())
}

impl FastqInput {
    pub fn single(path: impl Into<PathBuf>) -> Self {
        Self::Single(path.into())
    }

    pub fn paired(r1: impl Into<PathBuf>, r2: impl Into<PathBuf>) -> Self {
        Self::Paired {
            r1: r1.into(),
            r2: r2.into(),
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct ByteSpan {
    offset: u32,
    len: u32,
}

impl ByteSpan {
    fn append(arena: &mut Vec<u8>, value: &[u8]) -> Self {
        // The complete fragment has already been admitted to the batch.
        debug_assert!(arena.len() <= MAX_BATCH_OWNED_BYTES);
        debug_assert!(value.len() <= MAX_BATCH_OWNED_BYTES - arena.len());
        let span = Self {
            offset: arena.len() as u32,
            len: value.len() as u32,
        };
        arena.extend_from_slice(value);
        span
    }

    fn get(self, arena: &[u8]) -> &[u8] {
        let start = self.offset as usize;
        let end = start + self.len as usize;
        debug_assert!(end <= arena.len());
        &arena[start..end]
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct ReadDescriptor {
    role: ReadRole,
    header: ByteSpan,
    sequence: ByteSpan,
    quality: ByteSpan,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct FragmentDescriptor {
    ordinal: u64,
    read_start: u32,
    read_len: u32,
}

#[derive(Default)]
pub struct InputBatch {
    raw: Vec<u8>,
    reads: Vec<ReadDescriptor>,
    fragments: Vec<FragmentDescriptor>,
    // Credit remains owned by the backing batch until the last consumer drops it.
    memory: Option<MemoryAccount>,
}

impl fmt::Debug for InputBatch {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("InputBatch")
            .field("fragments", &self.fragments.len())
            .field("logical_bytes", &self.owned_bytes())
            .field(
                "managed_capacity_bytes",
                &self.memory.as_ref().map(|a| a.accounted_bytes),
            )
            .finish()
    }
}

impl InputBatch {
    pub fn owned_bytes(&self) -> usize {
        self.raw.len()
            + self.reads.len() * size_of::<ReadDescriptor>()
            + self.fragments.len() * size_of::<FragmentDescriptor>()
    }

    pub fn len(&self) -> usize {
        self.fragments.len()
    }

    pub fn is_empty(&self) -> bool {
        self.fragments.is_empty()
    }

    pub fn fragment(&self, index: usize) -> Option<FragmentView<'_>> {
        (index < self.fragments.len()).then_some(FragmentView { batch: self, index })
    }

    pub fn fragments(&self) -> impl ExactSizeIterator<Item = FragmentView<'_>> + '_ {
        (0..self.fragments.len()).map(|index| FragmentView { batch: self, index })
    }
}

#[derive(Clone, Copy)]
pub struct FragmentView<'a> {
    batch: &'a InputBatch,
    index: usize,
}

impl<'a> FragmentView<'a> {
    pub fn descriptor(self) -> &'a FragmentDescriptor {
        &self.batch.fragments[self.index]
    }

    pub fn ordinal(self) -> u64 {
        self.descriptor().ordinal
    }

    pub fn reads(self) -> impl ExactSizeIterator<Item = ReadView<'a>> + 'a {
        let descriptor = *self.descriptor();
        let start = descriptor.read_start as usize;
        let end = start + descriptor.read_len as usize;
        (start..end).map(move |index| ReadView {
            batch: self.batch,
            index,
        })
    }

    pub fn read(self, role: ReadRole) -> Option<ReadView<'a>> {
        self.reads().find(|read| read.role() == role)
    }

    pub(crate) fn r1(self) -> ReadView<'a> {
        // Every source emits R1 first, and batches preserve that order.
        ReadView {
            batch: self.batch,
            index: self.descriptor().read_start as usize,
        }
    }
}

#[derive(Clone, Copy)]
pub struct ReadView<'a> {
    batch: &'a InputBatch,
    index: usize,
}

impl<'a> ReadView<'a> {
    pub fn descriptor(self) -> &'a ReadDescriptor {
        &self.batch.reads[self.index]
    }

    pub fn role(self) -> ReadRole {
        self.descriptor().role
    }

    pub fn header(self) -> &'a [u8] {
        self.descriptor().header.get(&self.batch.raw)
    }

    pub fn identity(self) -> &'a [u8] {
        read_identity(self.header()).0
    }

    pub fn sequence(self) -> &'a [u8] {
        self.descriptor().sequence.get(&self.batch.raw)
    }

    pub fn quality(self) -> &'a [u8] {
        self.descriptor().quality.get(&self.batch.raw)
    }
}

#[derive(Debug)]
pub enum InputError {
    Cancelled,
    Message(String),
    Io {
        role: ReadRole,
        path: PathBuf,
        source: io::Error,
    },
    InvalidFastq {
        path: PathBuf,
        record: u64,
        message: String,
    },
    ManagedBufferLimit {
        requested_bytes: usize,
        maximum_bytes: usize,
    },
    Memory(MemoryError),
}

impl fmt::Display for InputError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Cancelled => f.write_str("input cancelled"),
            Self::Message(message) => f.write_str(message),
            Self::Io {
                role,
                path,
                source,
            } => write!(
                f,
                "{role} {}: {source}",
                path.display()
            ),
            Self::InvalidFastq { path, record, message } => write!(f, "{}, record {record}: {message}", path.display()),
            Self::ManagedBufferLimit { requested_bytes, maximum_bytes } => write!(
                f,
                "input batch requires {requested_bytes} managed capacity bytes but the runtime can admit at most {maximum_bytes}"
            ),
            Self::Memory(error) => write!(f, "input buffer memory: {error}"),

        }
    }
}

impl std::error::Error for InputError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io { source, .. } => Some(source),
            Self::Memory(error) => Some(error),
            _ => None,
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum BatchMode {
    Serial,
    ReadAhead { max_bases: usize },
    OneFragment,
    Prefix { end: u64 },
}

pub struct InputReader {
    inputs: std::vec::IntoIter<FastqInput>,
    active: Option<SourceReader>,
    pending: bool,
    replay: Option<Box<PrefixReplayReader>>,
    fragment_limit: usize,
    memory: Option<InputMemory>,
    byte_target: usize,
    next_ordinal: u64,
}

struct InputMemory {
    budget: MemoryBudget,
    progress_reserve_bytes: usize,
    maximum_batch_capacity: usize,
    cancelled: std::sync::Arc<AtomicBool>,
}

impl InputReader {
    pub fn new(sources: Vec<FastqInput>, byte_target: usize) -> Result<Self, InputError> {
        validate_lane_paths(&sources)?;
        Self::from_lanes(sources, byte_target)
    }

    fn from_lanes(sources: Vec<FastqInput>, byte_target: usize) -> Result<Self, InputError> {
        if byte_target == 0 || byte_target > MAX_BATCH_OWNED_BYTES {
            return Err(InputError::Message(format!(
                "batch byte target must be in 1..={MAX_BATCH_OWNED_BYTES}"
            )));
        }
        Ok(Self {
            inputs: sources.into_iter(),
            active: None,
            pending: false,
            replay: None,
            fragment_limit: usize::MAX,
            memory: None,
            byte_target,
            next_ordinal: 0,
        })
    }

    pub(crate) fn with_memory(
        sources: Vec<FastqInput>,
        byte_target: usize,
        budget: MemoryBudget,
        progress_reserve_bytes: usize,
        maximum_batch_capacity: usize,
        cancelled: std::sync::Arc<AtomicBool>,
    ) -> Result<Self, InputError> {
        // The workflow has already checked every input path before opening the reference.
        let mut reader = Self::from_lanes(sources, byte_target)?;
        // Leave room for vector growth, copying the fragment to a batch, and
        // both descriptors. The physical record limit is shared by both mates.
        reader.fragment_limit = maximum_batch_capacity / 4;
        reader.byte_target = reader.byte_target.min(maximum_batch_capacity);
        reader.memory = Some(InputMemory {
            budget,
            progress_reserve_bytes,
            maximum_batch_capacity,
            cancelled,
        });
        Ok(reader)
    }

    pub fn next_batch(&mut self) -> Result<Option<InputBatch>, InputError> {
        let (batch, error, _) = self.next_mapping_batch(BatchMode::Serial);
        match error {
            Some(error) => Err(error),
            None => Ok((!batch.is_empty()).then_some(batch)),
        }
    }

    /// Keep successfully read fragments when a later record in this batch is
    /// malformed. The mapper delivers the valid prefix before the input error.
    ///
    /// A deferred fragment is still in parser scratch. When reading ahead,
    /// leave an oversized fragment there until the earlier chunks are delivered.
    pub(crate) fn next_mapping_batch(
        &mut self,
        mode: BatchMode,
    ) -> (InputBatch, Option<InputError>, bool) {
        self.refill_mapping_batch(InputBatch::default(), mode)
    }

    pub(crate) fn refill_mapping_batch(
        &mut self,
        mut batch: InputBatch,
        mode: BatchMode,
    ) -> (InputBatch, Option<InputError>, bool) {
        if let Some(prefix) = &mut self.replay
            && let Some(ready) = prefix.take_batch(mode, self.byte_target)
        {
            self.next_ordinal += ready.len() as u64;
            return (ready, None, false);
        }
        // No fragment view can survive the transfer back to the reader.
        // Retain both the three arenas and their capacity credit.
        if batch.owned_bytes() > self.byte_target {
            batch = InputBatch::default();
        }
        batch.raw.clear();
        batch.reads.clear();
        batch.fragments.clear();
        let (error, deferred) = match self.fill_batch(&mut batch, mode) {
            Ok(deferred) => (None, deferred),
            Err(error) => (Some(error), false),
        };
        (batch, error, deferred)
    }

    fn advance(&mut self) -> Result<bool, InputError> {
        if let Some(prefix) = &mut self.replay {
            if prefix.advance()? {
                return Ok(true);
            }
            self.replay = None;
        }
        loop {
            if self.active.is_none() {
                let Some(input) = self.inputs.next() else {
                    return Ok(false);
                };
                self.active = Some(SourceReader::open(input, self.fragment_limit)?);
            }
            if self.active.as_mut().unwrap().read_next_fragment()? {
                return Ok(true);
            }
            self.active = None;
        }
    }

    fn fill_batch(&mut self, batch: &mut InputBatch, mode: BatchMode) -> Result<bool, InputError> {
        loop {
            if self
                .memory
                .as_ref()
                .is_some_and(|m| m.cancelled.load(std::sync::atomic::Ordering::Acquire))
            {
                return Err(InputError::Cancelled);
            }
            // Advancing past the cutoff could block opening the next lane.
            if let BatchMode::Prefix { end } = mode
                && self.next_ordinal == end
            {
                return Ok(false);
            }
            if !self.pending && !self.advance()? {
                return Ok(false);
            }
            let records = match &self.replay {
                Some(prefix) => prefix.current_records(),
                None => self.active.as_ref().unwrap().current_records(),
            };
            let read_ahead = if let BatchMode::ReadAhead { max_bases } = mode {
                let bases = records.iter().map(|(_, r)| r.sequence.len()).sum::<usize>();
                if bases > max_bases {
                    self.pending = true;
                    return Ok(batch.is_empty());
                }
                true
            } else {
                false
            };
            if !batch.try_push(
                self.next_ordinal,
                &records,
                self.byte_target,
                self.memory.as_ref(),
                !read_ahead,
            )? {
                // The complete next fragment remains in the parser scratch.
                self.pending = true;
                return Ok(batch.is_empty());
            }
            self.pending = false;
            self.next_ordinal += 1;
            if self.replay.is_none() {
                self.active.as_mut().unwrap().release_oversized_scratch();
            }
            if mode == BatchMode::OneFragment || batch.owned_bytes() >= self.byte_target {
                return Ok(false);
            }
        }
    }
}

impl InputBatch {
    /// Admit all bytes and descriptors together, before growing any vector.
    /// A fragment larger than the target can form its own batch.
    fn try_push(
        &mut self,
        ordinal: u64,
        records: &FragmentRecords<'_>,
        target: usize,
        managed: Option<&InputMemory>,
        isolated: bool,
    ) -> Result<bool, InputError> {
        let raw_bytes = records
            .iter()
            .map(|(_, r)| r.header.len() + r.sequence.len() + r.quality.len())
            .sum::<usize>();
        let required = [
            self.raw.len().saturating_add(raw_bytes),
            self.reads.len() + 1 + usize::from(records.r2.is_some()),
            self.fragments.len() + 1,
        ];
        let bytes = |[raw, reads, fragments]: [usize; 3]| {
            raw.saturating_add(reads.saturating_mul(size_of::<ReadDescriptor>()))
                .saturating_add(fragments.saturating_mul(size_of::<FragmentDescriptor>()))
        };
        if bytes(required) > target && (!self.is_empty() || !isolated) {
            return Ok(false);
        }
        let current = [
            self.raw.capacity(),
            self.reads.capacity(),
            self.fragments.capacity(),
        ];
        if (0..3).any(|i| required[i] > current[i]) {
            let limit = managed.map_or(MAX_BATCH_OWNED_BYTES, |m| {
                m.maximum_batch_capacity.min(MAX_BATCH_OWNED_BYTES)
            });
            let minimum = std::array::from_fn(|i| required[i].max(current[i]));
            if bytes(minimum) > limit {
                return if self.is_empty() {
                    Err(InputError::ManagedBufferLimit {
                        requested_bytes: bytes(minimum),
                        maximum_bytes: limit,
                    })
                } else {
                    Ok(false)
                };
            }
            let mut capacity = std::array::from_fn(|i| {
                if required[i] <= current[i] {
                    current[i]
                } else {
                    required[i].max(current[i].saturating_mul(2))
                }
            });
            if bytes(capacity) > limit {
                capacity = minimum;
            }
            if let Some(m) = managed {
                let account = self
                    .memory
                    .get_or_insert_with(|| MemoryAccount::new(&m.budget, m.progress_reserve_bytes));
                // The shared reader must not block while holding its lock:
                // completed chunks can hold credits needed by this allocation.
                if let Err(error) = account.ensure(bytes(capacity)) {
                    if !matches!(error, MemoryError::MemoryUnavailable { .. }) {
                        return Err(InputError::Memory(error));
                    }
                    capacity = minimum;
                    if let Err(error) = account.ensure(bytes(minimum)) {
                        if (!self.fragments.is_empty() || !isolated)
                            && matches!(error, MemoryError::MemoryUnavailable { .. })
                        {
                            return Ok(false);
                        }
                        return Err(InputError::Memory(error));
                    }
                }
            }
            let allocation = |e: std::collections::TryReserveError| {
                InputError::Message(format!("cannot allocate FASTQ batch: {e}"))
            };
            self.raw
                .try_reserve_exact(capacity[0] - self.raw.len())
                .map_err(allocation)?;
            self.reads
                .try_reserve_exact(capacity[1] - self.reads.len())
                .map_err(allocation)?;
            self.fragments
                .try_reserve_exact(capacity[2] - self.fragments.len())
                .map_err(allocation)?;
        }
        let read_start = self.reads.len() as u32;
        for (role, record) in records.iter() {
            self.push_read(role, record);
        }
        self.fragments.push(FragmentDescriptor {
            ordinal,
            read_start,
            read_len: (self.reads.len() - read_start as usize) as u32,
        });
        Ok(true)
    }

    fn push_read(&mut self, role: ReadRole, record: RawRecord<'_>) {
        let header = ByteSpan::append(&mut self.raw, record.header);
        let sequence = ByteSpan::append(&mut self.raw, record.sequence);
        let quality = ByteSpan::append(&mut self.raw, record.quality);
        self.reads.push(ReadDescriptor {
            role,
            header,
            sequence,
            quality,
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use std::fs;
    use std::io::Write;
    use std::path::Path;

    fn write_plain(path: &Path, bytes: &[u8]) {
        fs::write(path, bytes).expect("write FASTQ");
    }

    fn gzip_bytes(bytes: &[u8]) -> Vec<u8> {
        let mut encoder = GzEncoder::new(Vec::new(), Compression::fast());
        encoder.write_all(bytes).expect("write gzip FASTQ");
        encoder.finish().expect("finish gzip FASTQ")
    }

    fn write_gzip(path: &Path, bytes: &[u8]) {
        fs::write(path, gzip_bytes(bytes)).expect("write gzip FASTQ");
    }

    fn collect(mut reader: InputReader) -> Result<Vec<InputBatch>, InputError> {
        let mut batches = Vec::new();
        while let Some(batch) = reader.next_batch()? {
            batches.push(batch);
        }
        Ok(batches)
    }

    fn single_fastq() -> &'static [u8] {
        b"@a\nACGTN\n+\nIIIII\n@b\nTGCA\n+\n####\n"
    }

    #[test]
    fn plain_and_gzip_se_round_trip_through_borrowed_views() {
        for gzip in [false, true] {
            let dir = tempfile::tempdir().unwrap();
            let path = dir.path().join(if gzip {
                "reads.fastq.gz"
            } else {
                "reads.fastq"
            });
            if gzip {
                write_gzip(&path, single_fastq());
            } else {
                write_plain(&path, single_fastq());
            }

            let batches =
                collect(InputReader::new(vec![FastqInput::single(path)], 4096).expect("reader"))
                    .expect("ingest");
            assert_eq!(batches.len(), 1);
            assert_eq!(batches[0].len(), 2);
            let first = batches[0].fragment(0).expect("first fragment");
            assert_eq!(first.ordinal(), 0);
            let read = first.read(ReadRole::R1).expect("R1");
            assert_eq!(read.header(), b"@a");
            assert_eq!(read.sequence(), b"ACGTN");
            assert_eq!(read.quality(), b"IIIII");
        }
    }

    #[test]
    fn concatenated_gzip_members_are_consumed_as_one_fastq_stream() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("reads.fastq.gz");
        let mut bytes = gzip_bytes(b"@a\nACGT\n+\nIIII\n");
        bytes.extend_from_slice(&gzip_bytes(b"@b\nTGCA\n+\nHHHH\n"));
        fs::write(&path, bytes).expect("write concatenated gzip FASTQ");

        let batches =
            collect(InputReader::new(vec![FastqInput::single(path)], 4096).expect("reader"))
                .expect("ingest");
        let fragments = batches
            .iter()
            .flat_map(|batch| batch.fragments())
            .collect::<Vec<_>>();
        assert_eq!(fragments.len(), 2);
        assert_eq!(fragments[0].read(ReadRole::R1).unwrap().header(), b"@a");
        assert_eq!(fragments[1].read(ReadRole::R1).unwrap().header(), b"@b");
    }

    #[test]
    fn truncated_gzip_stream_is_rejected() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("reads.fastq.gz");
        let payload = single_fastq().repeat(64);
        let mut bytes = gzip_bytes(&payload);
        bytes.truncate(bytes.len() / 2);
        fs::write(&path, bytes).expect("write truncated gzip FASTQ");

        let reader = InputReader::new(vec![FastqInput::single(path)], 4096).expect("reader");
        assert!(collect(reader).is_err());
    }

    #[test]
    fn corrupt_gzip_stream_is_rejected() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("reads.fastq.gz");
        let mut bytes = gzip_bytes(single_fastq());
        let last = bytes.len() - 1;
        bytes[last] ^= 0xff;
        fs::write(&path, bytes).expect("write corrupt gzip FASTQ");

        let reader = InputReader::new(vec![FastqInput::single(path)], 4096).expect("reader");
        assert!(collect(reader).is_err());
    }

    #[test]
    fn paired_plain_and_gzip_lockstep_preserves_roles() {
        for gzip in [false, true] {
            let dir = tempfile::tempdir().unwrap();
            let r1 = dir.path().join(if gzip { "r1.fq.gz" } else { "r1.fq" });
            let r2 = dir.path().join(if gzip { "r2.fq.gz" } else { "r2.fq" });
            let r1_bytes = b"@x/1\nACGT\n+\nIIII\n@y/1\nAAAAA\n+\nJJJJJ\n";
            let r2_bytes = b"@x/2\nTGCA\n+\nHHHH\n@y/2\nTTT\n+\nGGG\n";
            if gzip {
                write_gzip(&r1, r1_bytes);
                write_gzip(&r2, r2_bytes);
            } else {
                write_plain(&r1, r1_bytes);
                write_plain(&r2, r2_bytes);
            }

            let batches =
                collect(InputReader::new(vec![FastqInput::paired(r1, r2)], 4096).expect("reader"))
                    .expect("ingest");
            let fragments: Vec<_> = batches.iter().flat_map(|batch| batch.fragments()).collect();
            assert_eq!(fragments.len(), 2);
            assert_eq!(fragments[0].read(ReadRole::R1).unwrap().sequence(), b"ACGT");
            assert_eq!(fragments[0].read(ReadRole::R2).unwrap().sequence(), b"TGCA");
            assert_eq!(fragments[0].reads().len(), 2);
            assert_eq!(
                fragments[1].read(ReadRole::R1).unwrap().sequence(),
                b"AAAAA"
            );
            assert_eq!(fragments[1].read(ReadRole::R2).unwrap().sequence(), b"TTT");
        }
    }

    #[test]
    fn fastq_raw_header_bytes_and_crlf_survive_parser_boundary() {
        let dir = tempfile::tempdir().unwrap();
        let r1 = dir.path().join("r1.fq");
        let r2 = dir.path().join("r2.fq.gz");
        write_plain(
            &r1,
            b"@A00123:1:FC:1:1101:1000:1000/1 1:N:0:ATCACG\r\nAcGtN\r\n+\r\n!#%GI\r\n",
        );
        write_gzip(
            &r2,
            b"@A00123:1:FC:1:1101:1000:1000/2\t2:N:0:ATCACG\nTGCAN\n+\nIIIII\n",
        );

        let mut reader = InputReader::new(vec![FastqInput::paired(r1, r2)], 4096).unwrap();
        let batch = reader.next_batch().unwrap().unwrap();
        let fragment = batch.fragment(0).unwrap();
        let first = fragment.read(ReadRole::R1).unwrap();
        let second = fragment.read(ReadRole::R2).unwrap();

        assert_eq!(
            first.header(),
            b"@A00123:1:FC:1:1101:1000:1000/1 1:N:0:ATCACG"
        );
        assert_eq!(first.sequence(), b"AcGtN");
        assert_eq!(first.quality(), b"!#%GI");
        assert_eq!(
            second.header(),
            b"@A00123:1:FC:1:1101:1000:1000/2\t2:N:0:ATCACG"
        );
        assert_eq!(second.sequence(), b"TGCAN");
        assert!(reader.next_batch().unwrap().is_none());
    }

    #[test]
    fn reads_decorated_separator_and_final_quality_without_newline() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("last.fq");
        write_plain(&path, b"@last\r\nACn\r\n+last\r\nI!~");
        let batches =
            collect(InputReader::new(vec![FastqInput::single(path)], 512).unwrap()).unwrap();
        let r = batches[0].fragment(0).unwrap().r1();
        assert_eq!(
            (r.header(), r.sequence(), r.quality()),
            (&b"@last"[..], &b"ACn"[..], &b"I!~"[..])
        );
    }

    #[test]
    fn empty_paired_input_produces_no_fragments() {
        for gzip in [false, true] {
            let dir = tempfile::tempdir().unwrap();
            let r1 = dir.path().join(if gzip { "r1.fq.gz" } else { "r1.fq" });
            let r2 = dir.path().join(if gzip { "r2.fq.gz" } else { "r2.fq" });
            if gzip {
                write_gzip(&r1, b"");
                write_gzip(&r2, b"");
            } else {
                write_plain(&r1, b"");
                write_plain(&r2, b"");
            }
            let mut reader = InputReader::new(vec![FastqInput::paired(r1, r2)], 4096).unwrap();
            assert!(reader.next_batch().unwrap().is_none());
        }
    }

    #[test]
    fn fragment_ordinals_continue_across_files_and_batches() {
        let dir = tempfile::tempdir().unwrap();
        let lane1 = dir.path().join("lane1.fq");
        let lane2 = dir.path().join("lane2.fq");
        write_plain(&lane1, single_fastq());
        write_plain(&lane2, b"@c\nCCCC\n+\nIIII\n@d\nGGGG\n+\nJJJJ\n");
        let sources = vec![FastqInput::single(lane1), FastqInput::single(lane2)];

        let small = collect(InputReader::new(sources.clone(), 120).expect("small reader"))
            .expect("small batches");
        let large =
            collect(InputReader::new(sources, 8192).expect("large reader")).expect("large batches");
        assert!(small.len() > large.len());

        let project = |batches: &[InputBatch]| {
            batches
                .iter()
                .flat_map(|batch| batch.fragments())
                .map(|fragment| {
                    let read = fragment.read(ReadRole::R1).unwrap();
                    (
                        fragment.ordinal(),
                        read.header().to_vec(),
                        read.sequence().to_vec(),
                        read.quality().to_vec(),
                    )
                })
                .collect::<Vec<_>>()
        };
        assert_eq!(project(&small), project(&large));
        assert_eq!(project(&large)[2].0, 2);
    }

    #[test]
    fn final_batch_ownership_keeps_one_vec_arena_and_borrowed_sequence_slices() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("reads.fq");
        write_plain(&path, single_fastq());
        let batches = collect(InputReader::new(vec![FastqInput::single(path)], 4096).unwrap())
            .expect("ingest");
        let batch = &batches[0];
        let expected = batch.raw.len()
            + batch.reads.len() * size_of::<ReadDescriptor>()
            + batch.fragments.len() * size_of::<FragmentDescriptor>();
        assert_eq!(batch.owned_bytes(), expected);

        let arena_start = batch.raw.as_ptr() as usize;
        let arena_end = arena_start + batch.raw.len();
        for read in batch.fragments().flat_map(|fragment| fragment.reads()) {
            for bytes in [read.header(), read.sequence(), read.quality()] {
                let start = bytes.as_ptr() as usize;
                assert!(start >= arena_start);
                assert!(start + bytes.len() <= arena_end);
            }
        }
    }

    #[test]
    fn pending_fragment_is_not_reread_and_requires_no_next_batch_allocation() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("reads.fq");
        write_plain(
            &path,
            b"@a\nACGT\n+\nIIII\n@b\nTGCATGCATGCA\n+\nHHHHHHHHHHHH\n@c\nACG!\n+\nIIII\n",
        );
        // Admit the first fragment plus part of the second without depending on descriptor sizes.
        let target = size_of::<FragmentDescriptor>() + size_of::<ReadDescriptor>() + 16;
        let mut reader = InputReader::new(vec![FastqInput::single(path)], target).unwrap();
        let first = reader.next_batch().unwrap().unwrap();
        assert_eq!(first.len(), 1);
        assert!(reader.pending);
        let second = reader.next_batch().unwrap().unwrap();
        assert_eq!(second.fragment(0).unwrap().ordinal(), 1);
        assert_eq!(second.fragment(0).unwrap().r1().header(), b"@b");
        assert!(reader
            .next_batch()
            .unwrap_err()
            .to_string()
            .contains("invalid sequence byte"));
    }

    #[test]
    fn managed_capacity_follows_batch_until_last_owner_drops() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("reads.fq");
        write_plain(&path, b"@a\nACGT\n+\nIIII\n@b\nTGCA\n+\nHHHH\n");
        let budget = MemoryBudget::new(1024 * 1024).unwrap();
        let cancelled = std::sync::Arc::new(AtomicBool::new(false));
        let mut reader = InputReader::with_memory(
            vec![FastqInput::single(path)],
            60,
            budget.clone(),
            0,
            1024 * 1024,
            cancelled,
        )
        .unwrap();
        let first = reader.next_batch().unwrap().unwrap();
        let accounted_first = first.memory.as_ref().unwrap().accounted_bytes;
        assert!(accounted_first >= first.owned_bytes());
        assert_eq!(budget.snapshot().current_bytes, accounted_first);
        let second = reader.next_batch().unwrap().unwrap();
        let accounted_second = second.memory.as_ref().unwrap().accounted_bytes;
        assert_eq!(
            budget.snapshot().current_bytes,
            accounted_first + accounted_second
        );
        drop(reader);
        drop(first);
        assert_eq!(budget.snapshot().current_bytes, accounted_second);
        drop(second);
        assert_eq!(budget.snapshot().current_bytes, 0);
    }

    #[test]
    fn variable_length_batches_stay_within_a_small_budget() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("reads.fq");
        let mut f = fs::File::create(&path).unwrap();
        for i in 0..300 {
            let n = 1 + (37 * i % 140);
            writeln!(f, "@{i}\n{}\n+\n{}", "A".repeat(n), "I".repeat(n)).unwrap();
        }
        drop(f);
        let limit = 4096;
        let budget = MemoryBudget::new(limit).unwrap();
        let mut reader = InputReader::with_memory(
            vec![FastqInput::single(path)],
            limit,
            budget.clone(),
            0,
            limit,
            std::sync::Arc::new(AtomicBool::new(false)),
        )
        .unwrap();
        let mut count = 0;
        while let Some(batch) = reader.next_batch().unwrap() {
            let capacities = batch.raw.capacity()
                + batch.reads.capacity() * size_of::<ReadDescriptor>()
                + batch.fragments.capacity() * size_of::<FragmentDescriptor>();
            assert_eq!(budget.snapshot().current_bytes, capacities);
            for f in batch.fragments() {
                assert_eq!(f.ordinal(), count);
                count += 1;
            }
        }
        assert_eq!(count, 300);
        assert!(budget.snapshot().peak_bytes <= limit);
        assert_eq!(budget.snapshot().current_bytes, 0);
    }

    #[test]
    fn blocked_first_fragment_can_be_retried_without_rereading() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("reads.fq");
        write_plain(&path, b"@first\nACGT\n+\nIIII\n@second\nTGCA\n+\nHHHH\n");
        let limit = 8 * 1024;
        let budget = MemoryBudget::new(limit).unwrap();
        let held_by_an_earlier_chunk = budget.reserve_now(limit - 16).unwrap();
        let mut reader = InputReader::with_memory(
            vec![FastqInput::single(path)],
            1024,
            budget.clone(),
            0,
            limit,
            std::sync::Arc::new(AtomicBool::new(false)),
        )
        .unwrap();
        let (batch, error, deferred) = reader.next_mapping_batch(BatchMode::ReadAhead {
            max_bases: usize::MAX,
        });
        assert!(batch.is_empty() && error.is_none() && deferred);
        assert!(reader.pending);
        drop(held_by_an_earlier_chunk);
        let (batch, error, deferred) = reader.next_mapping_batch(BatchMode::OneFragment);
        assert!(error.is_none() && !deferred);
        assert_eq!(
            batch.len(),
            1,
            "nothing can share an isolated mapping batch"
        );
        assert_eq!(batch.fragment(0).unwrap().r1().header(), b"@first");
        assert_eq!(batch.fragment(0).unwrap().ordinal(), 0);
        drop(batch);
        let batch = reader.next_batch().unwrap().unwrap();
        assert_eq!(batch.fragment(0).unwrap().r1().header(), b"@second");
        assert_eq!(batch.fragment(0).unwrap().ordinal(), 1);
        drop(batch);
        assert_eq!(budget.snapshot().current_bytes, 0);
    }

    #[test]
    fn managed_fastq_read_budget_is_shared_by_mates_and_resets_between_fragments() {
        let dir = tempfile::tempdir().unwrap();
        let r1 = dir.path().join("r1.fq");
        let r2 = dir.path().join("r2.fq.gz");
        let r1_header = format!("@b/1 {}", "A".repeat(96 * 1024));
        let r2_header = format!("@b/2\t{}", "C".repeat(8 * 1024));
        let r1_record = format!("{r1_header}\r\nACGT\r\n+\r\nIIII\r\n");
        let r2_record = format!("{r2_header}\nTGCA\n+\nHHHH\n");
        write_plain(&r1, format!("@a/1\nACGT\n+\nIIII\n{r1_record}").as_bytes());
        write_gzip(&r2, format!("@a/2\nTGCA\n+\nHHHH\n{r2_record}").as_bytes());
        let reader = |read_budget| {
            let maximum_capacity = read_budget * 4;
            InputReader::with_memory(
                vec![FastqInput::paired(&r1, &r2)],
                1,
                MemoryBudget::new(maximum_capacity).unwrap(),
                0,
                maximum_capacity,
                std::sync::Arc::new(AtomicBool::new(false)),
            )
            .unwrap()
        };

        let mut exact = reader(r1_record.len() + r2_record.len());
        let first = exact.next_batch().unwrap().unwrap();
        assert_eq!(first.fragment(0).unwrap().r1().header(), b"@a/1");
        let second = exact.next_batch().unwrap().unwrap();
        let fragment = second.fragment(0).unwrap();
        assert_eq!(fragment.ordinal(), 1);
        assert_eq!(fragment.r1().header(), r1_header.as_bytes());
        assert_eq!(
            fragment.read(ReadRole::R2).unwrap().header(),
            r2_header.as_bytes()
        );
        assert!(exact.next_batch().unwrap().is_none());

        let remaining = r2_record.len() / 2;
        let mut limited = reader(r1_record.len() + remaining);
        assert!(limited.next_batch().unwrap().is_some());
        let error = limited.next_batch().unwrap_err().to_string();
        assert_eq!(
            error,
            format!(
                "{}, record 2: fragment exceeds the {}-byte FASTQ limit; check for missing line breaks",
                r2.display(),
                r1_record.len() + remaining
            )
        );
    }

    #[test]
    fn oversized_single_record_is_emitted_without_truncation() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("reads.fq");
        write_plain(&path, b"@x\nACGTACGT\n+\nIIIIIIII\n");
        let batches =
            collect(InputReader::new(vec![FastqInput::single(path)], 1).unwrap()).expect("ingest");
        assert_eq!(batches.len(), 1);
        assert!(batches[0].owned_bytes() > 1);
        assert_eq!(
            batches[0]
                .fragment(0)
                .unwrap()
                .read(ReadRole::R1)
                .unwrap()
                .sequence(),
            b"ACGTACGT"
        );
    }

    #[test]
    fn long_header_is_preserved() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("reads.fq");
        let header = format!("@read {}", "x".repeat(16_384));
        let fastq = format!("{header}\nACGT\n+\nIIII\n");
        write_plain(&path, fastq.as_bytes());
        let batches = collect(InputReader::new(vec![FastqInput::single(path)], 65_536).unwrap())
            .expect("ingest");
        assert_eq!(
            batches[0]
                .fragment(0)
                .unwrap()
                .read(ReadRole::R1)
                .unwrap()
                .header(),
            header.as_bytes()
        );
    }

    #[test]
    fn qname_length_boundary_strips_mate_suffix_and_ignores_comment() {
        let dir = tempfile::tempdir().unwrap();
        let max_qname = "a".repeat(254);

        let too_long = dir.path().join("too-long.fq");
        write_plain(
            &too_long,
            format!("@{}a\nACGT\n+\nIIII\n", max_qname).as_bytes(),
        );
        let error = InputReader::new(vec![FastqInput::single(&too_long)], 4096)
            .unwrap()
            .next_batch()
            .unwrap_err();
        assert!(matches!(error, InputError::InvalidFastq { .. }));

        let with_comment = dir.path().join("with-comment.fq");
        let comment = "c".repeat(320);
        write_plain(
            &with_comment,
            format!("@{max_qname} {comment}\nACGT\n+\nIIII\n").as_bytes(),
        );
        let batches =
            collect(InputReader::new(vec![FastqInput::single(&with_comment)], 4096).unwrap())
                .unwrap();
        assert_eq!(
            batches[0].fragment(0).unwrap().r1().identity(),
            max_qname.as_bytes()
        );

        let r1 = dir.path().join("r1.fq");
        let r2 = dir.path().join("r2.fq");
        write_plain(&r1, format!("@{max_qname}/1\nACGT\n+\nIIII\n").as_bytes());
        write_plain(&r2, format!("@{max_qname}/2\nTGCA\n+\nIIII\n").as_bytes());
        let batches =
            collect(InputReader::new(vec![FastqInput::paired(&r1, &r2)], 4096).unwrap()).unwrap();
        let fragment = batches[0].fragment(0).unwrap();
        assert_eq!(fragment.r1().identity(), max_qname.as_bytes());
        assert_eq!(
            fragment.read(ReadRole::R2).unwrap().identity(),
            max_qname.as_bytes()
        );
    }

    #[test]
    fn malformed_fastq_is_rejected_at_ingestion() {
        let long_qname = format!("@{}\nACGT\n+\nIIII\n", "x".repeat(255));
        let cases: &[(&str, &[u8], &str)] = &[
            ("missing-at", b"read0\nACGT\n+\nIIII\n", "header must start"),
            ("no-separator", b"@x\nACGT\n-\nIIII\n", "third FASTQ line"),
            ("bad-header-alone", b"bad\n", "header must start"),
            ("bad-separator-alone", b"@x\nACGT\n-\n", "third FASTQ line"),
            ("empty-qname", b"@ comment\nACGT\n+\nIIII\n", "read name"),
            ("long-qname", long_qname.as_bytes(), "read name"),
            ("nul-qname", b"@bad\0name\nACGT\n+\nIIII\n", "read name"),
            (
                "empty-with-quality",
                b"@x\n\n+\nI\n",
                "the sequence has 0 bases but the quality has 1",
            ),
            (
                "missing-empty-quality",
                b"@x\n\n+\n",
                "truncated four-line FASTQ record",
            ),
            ("invalid", b"@x\nACG!\n+\nIIII\n", "invalid sequence byte"),
            (
                "length",
                b"@x\nACGT\n+\nIII\n",
                "the sequence has 4 bases but the quality has 3",
            ),
            (
                "truncated",
                b"@x\nACGT\n+\n",
                "truncated four-line FASTQ record",
            ),
            (
                "bad-quality",
                b"@read0\nACGT\n+\nIII\x7f\n",
                "invalid Phred+33 quality byte",
            ),
        ];
        for (label, bytes, message) in cases {
            let dir = tempfile::tempdir().unwrap();
            let path = dir.path().join("reads.fq");
            write_plain(&path, bytes);
            let mut reader = InputReader::new(vec![FastqInput::single(path)], 4096).unwrap();
            let error = reader
                .next_batch()
                .expect_err(&format!("{label}: malformed input must fail"));
            assert!(
                matches!(error, InputError::InvalidFastq { .. }),
                "{label}: {error}"
            );
            assert!(
                error
                    .to_string()
                    .contains(&format!("reads.fq, record 1: {message}")),
                "{label}: {error}"
            );
        }
    }

    #[test]
    fn pe_length_and_identity_mismatches_are_rejected() {
        let dir = tempfile::tempdir().unwrap();
        let r1 = dir.path().join("r1.fq");
        let r2_short = dir.path().join("r2-short.fq");
        write_plain(&r1, b"@a/1\nACGT\n+\nIIII\n@b/1\nACGT\n+\nIIII\n");
        write_plain(&r2_short, b"@a/2\nTGCA\n+\nIIII\n");
        let mut reader = InputReader::new(vec![FastqInput::paired(&r1, r2_short)], 4096).unwrap();
        let error = reader.next_batch().expect_err("one-sided EOF must fail");
        assert!(error.to_string().contains("r2-short.fq ends before"));

        let r1_short = dir.path().join("r1-short.fq");
        let r2_long = dir.path().join("r2-long.fq");
        write_plain(&r1_short, b"@a/1\nACGT\n+\nIIII\n");
        write_plain(&r2_long, b"@a/2\nTGCA\n+\nIIII\n@b/2\nTGCA\n+\nIIII\n");
        let mut reader =
            InputReader::new(vec![FastqInput::paired(r1_short, r2_long)], 4096).unwrap();
        let error = reader.next_batch().expect_err("R1 one-sided EOF must fail");
        assert!(error.to_string().contains("r1-short.fq ends before"));

        let r2_bad = dir.path().join("r2-bad.fq");
        write_plain(&r2_bad, b"@z/2\nTGCA\n+\nIIII\n@b/2\nTGCA\n+\nIIII\n");
        let mut reader = InputReader::new(vec![FastqInput::paired(r1, r2_bad)], 4096).unwrap();
        let error = reader
            .next_batch()
            .expect_err("identity mismatch must fail");
        let msg = error.to_string();
        assert!(
            msg.contains("R1 and R2 read names differ at pair 1: a (")
                && msg.contains("r1.fq) and z (")
                && msg.contains("r2-bad.fq)"),
            "{msg}"
        );
    }
}
