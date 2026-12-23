use crate::runtime::memory::{MemoryAccount, MemoryBudget, MemoryError};
use std::collections::HashSet;
use std::fmt;
use std::io;
use std::mem::size_of;
use std::path::PathBuf;
use std::sync::atomic::AtomicBool;

mod fastq;
mod metadata;
pub(crate) use self::fastq::{fastq_prefix, is_iupac_dna};
use self::fastq::{read_identity, FragmentRecords, RawRecord, SourceReader};
pub use self::metadata::{IdentifiedInputSource, LibraryId, SampleId, SampleLibraryAssignment};

pub const MAX_BATCH_OWNED_BYTES: usize = u32::MAX as usize;
// The header goes to both noodles and the raw capture. Each Vec can grow
// geometrically, so leave room for both copies and their spare capacity.
const PARSER_BYTES_PER_INPUT_BYTE: usize = 4;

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

    pub const fn other(self) -> Self {
        match self {
            Self::R1 => Self::R2,
            Self::R2 => Self::R1,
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

/// Physical FASTQ inputs; a paired library can use one or two streams.
#[derive(Clone, Debug)]
pub enum FastqInput {
    Single(PathBuf),
    Paired { r1: PathBuf, r2: PathBuf },
    Interleaved(PathBuf),
}

impl FastqInput {
    pub(crate) fn is_paired(&self) -> bool {
        !matches!(self, Self::Single(_))
    }

    pub(crate) fn source(self, id: u64) -> InputSource {
        InputSource { id, files: self }
    }
}

#[derive(Clone, Debug)]
pub struct InputSource {
    id: u64,
    files: FastqInput,
}

impl InputSource {
    pub fn single(id: u64, r1: impl Into<PathBuf>) -> Self {
        FastqInput::Single(r1.into()).source(id)
    }

    pub fn paired(id: u64, r1: impl Into<PathBuf>, r2: impl Into<PathBuf>) -> Self {
        FastqInput::Paired {
            r1: r1.into(),
            r2: r2.into(),
        }
        .source(id)
    }

    pub fn id(&self) -> u64 {
        self.id
    }

    pub(crate) fn has_r2(&self) -> bool {
        self.files.is_paired()
    }
}

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct FragmentId {
    source_id: u64,
    source_ordinal: u64,
}

impl FragmentId {
    pub const fn source_id(self) -> u64 {
        self.source_id
    }

    pub const fn source_ordinal(self) -> u64 {
        self.source_ordinal
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct ByteSpan {
    offset: u32,
    len: u32,
}

impl ByteSpan {
    fn append(arena: &mut Vec<u8>, value: &[u8]) -> Self {
        // FragmentPlan checked all spans before any arena was modified.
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
    id: FragmentId,
    global_ordinal: u64,
    read_start: u32,
    read_len: u32,
}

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

    pub fn id(self) -> FragmentId {
        self.descriptor().id
    }

    pub fn global_ordinal(self) -> u64 {
        self.descriptor().global_ordinal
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
    Configuration(String),
    Io {
        source_id: u64,
        role: ReadRole,
        path: PathBuf,
        source: io::Error,
    },
    InvalidFastq {
        source_id: u64,
        role: ReadRole,
        record: u64,
        message: String,
    },
    FastqReadBudget {
        source_id: u64,
        role: ReadRole,
        record: u64,
        remaining_bytes: usize,
    },
    StreamLengthMismatch {
        source_id: u64,
        early_eof: ReadRole,
    },
    PairIdentityMismatch {
        source_id: u64,
        left_role: ReadRole,
        right_role: ReadRole,
        pair: u64,
        left_header_bytes: usize,
        right_header_bytes: usize,
        left_preview: Vec<u8>,
        right_preview: Vec<u8>,
    },
    PairRoleMismatch {
        source_id: u64,
        pair: u64,
        expected: ReadRole,
        declared: ReadRole,
    },
    ManagedBufferLimit {
        requested_bytes: usize,
        maximum_bytes: usize,
    },
    Memory(MemoryError),
    Allocation {
        arena: &'static str,
        message: String,
    },
    BatchLimitExceeded,
}

impl fmt::Display for InputError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Cancelled => f.write_str("input cancelled"),
            Self::Configuration(message) => f.write_str(message),
            Self::Io {
                source_id,
                role,
                path,
                source,
            } => write!(
                f,
                "input source {source_id} {role} {}: {source}",
                path.display()
            ),
            Self::InvalidFastq {
                source_id,
                role,
                record,
                message,
            } => write!(
                f,
                "input source {source_id} {role} FASTQ record {record}: {message}"
            ),
            Self::FastqReadBudget {
                source_id,
                role,
                record,
                remaining_bytes,
            } => write!(
                f,
                "input source {source_id} {role} FASTQ record {record}: exceeds the {remaining_bytes}-byte remaining FASTQ read budget for this fragment; increase --memory"
            ),
            Self::StreamLengthMismatch {
                source_id,
                early_eof,
            } => write!(
                f,
                "input source {source_id}: {early_eof} reached EOF before {}",
                early_eof.other()
            ),
            Self::PairIdentityMismatch {
                source_id,
                left_role,
                right_role,
                pair,
                left_header_bytes,
                right_header_bytes,
                left_preview,
                right_preview,
            } => write!(
                f,
                "input source {source_id} pair {pair}: {left_role}/{right_role} identity mismatch (headers {left_header_bytes}/{right_header_bytes} bytes): {} vs {}",
                String::from_utf8_lossy(left_preview),
                String::from_utf8_lossy(right_preview)
            ),
            Self::PairRoleMismatch {
                source_id,
                pair,
                expected,
                declared,
            } => write!(
                f,
                "input source {source_id} pair {pair}: header declares {declared} but expected {expected}. Check mate order."
            ),
            Self::ManagedBufferLimit { requested_bytes, maximum_bytes } => write!(
                f,
                "input batch requires {requested_bytes} managed capacity bytes but the runtime can admit at most {maximum_bytes}"
            ),
            Self::Memory(error) => write!(f, "input buffer memory: {error}"),
            Self::Allocation { arena, message } => write!(f, "cannot allocate FASTQ {arena}: {message}"),
            Self::BatchLimitExceeded => {
                f.write_str("one input batch would exceed the 32-bit arena offset limit")
            }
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

pub struct InputReader {
    sources: Vec<InputSource>,
    next_source: usize,
    active: Option<SourceReader>,
    builder: BatchBuilder,
    pending: Option<FragmentPlan>,
    memory: Option<InputMemory>,
    byte_target: usize,
    next_global_ordinal: u64,
}

struct InputMemory {
    budget: MemoryBudget,
    progress_reserve_bytes: usize,
    maximum_batch_capacity: usize,
    cancelled: std::sync::Arc<AtomicBool>,
}

impl InputReader {
    pub fn new(sources: Vec<InputSource>, byte_target: usize) -> Result<Self, InputError> {
        if sources.is_empty() {
            return Err(InputError::Configuration(
                "at least one input source is required".to_owned(),
            ));
        }
        if byte_target == 0 || byte_target > MAX_BATCH_OWNED_BYTES {
            return Err(InputError::Configuration(format!(
                "batch byte target must be in 1..={MAX_BATCH_OWNED_BYTES}"
            )));
        }
        let mut ids = HashSet::with_capacity(sources.len());
        for source in &sources {
            if !ids.insert(source.id) {
                return Err(InputError::Configuration(format!(
                    "duplicate input source id {}",
                    source.id
                )));
            }
        }
        Ok(Self {
            sources,
            next_source: 0,
            active: None,
            builder: BatchBuilder::default(),
            pending: None,
            memory: None,
            byte_target,
            next_global_ordinal: 0,
        })
    }

    pub(crate) fn with_memory(
        sources: Vec<InputSource>,
        byte_target: usize,
        budget: MemoryBudget,
        progress_reserve_bytes: usize,
        maximum_batch_capacity: usize,
        cancelled: std::sync::Arc<AtomicBool>,
    ) -> Result<Self, InputError> {
        let mut reader = Self::new(sources, byte_target)?;
        reader.memory = Some(InputMemory {
            budget,
            progress_reserve_bytes,
            maximum_batch_capacity,
            cancelled,
        });
        Ok(reader)
    }

    pub fn next_batch(&mut self) -> Result<Option<InputBatch>, InputError> {
        if !self.builder.is_empty() && self.builder.owned_bytes() >= self.byte_target {
            return Ok(Some(self.take_batch()));
        }

        loop {
            let plan = if let Some(pending) = self.pending.take() {
                pending
            } else {
                if self.active.is_none() && !self.open_next_source()? {
                    return if self.builder.is_empty() {
                        Ok(None)
                    } else {
                        Ok(Some(self.take_batch()))
                    };
                }
                let read_budget = self
                    .memory
                    .as_ref()
                    .map(|memory| memory.maximum_batch_capacity / PARSER_BYTES_PER_INPUT_BYTE);
                let has_fragment = self
                    .active
                    .as_mut()
                    .expect("active source established")
                    .read_next_fragment(read_budget)?;
                if !has_fragment {
                    self.active = None;
                    continue;
                }
                let active = self.active.as_ref().expect("active source established");
                FragmentPlan::new(&active.current_records())?
            };

            // Keep the parser's next fragment pending until the completed batch is returned.
            if !self.builder.is_empty()
                && self
                    .builder
                    .owned_bytes()
                    .saturating_add(plan.logical_bytes)
                    > self.byte_target
            {
                self.pending = Some(plan);
                return Ok(Some(self.take_batch()));
            }
            self.push_current_fragment(plan)?;
            if self.builder.owned_bytes() >= self.byte_target {
                return Ok(Some(self.take_batch()));
            }
        }
    }

    fn open_next_source(&mut self) -> Result<bool, InputError> {
        let Some(source) = self.sources.get(self.next_source).cloned() else {
            return Ok(false);
        };
        self.next_source += 1;
        self.active = Some(SourceReader::open(source)?);
        Ok(true)
    }

    fn push_current_fragment(&mut self, plan: FragmentPlan) -> Result<(), InputError> {
        let active = self.active.as_ref().expect("active source established");
        let records = active.current_records();
        let id = active.current_id();
        self.builder.reserve_for(plan, self.memory.as_ref())?;
        self.builder
            .push_fragment(id, self.next_global_ordinal, &records);
        self.next_global_ordinal += 1;
        if plan.logical_bytes > self.byte_target {
            self.active
                .as_mut()
                .unwrap()
                .release_oversized_scratch(plan.raw_bytes);
        }
        Ok(())
    }

    fn take_batch(&mut self) -> InputBatch {
        std::mem::take(&mut self.builder).finish()
    }
}

#[derive(Clone, Copy, Debug)]
struct FragmentPlan {
    raw_bytes: usize,
    read_count: usize,
    logical_bytes: usize,
}

impl FragmentPlan {
    fn new(records: &FragmentRecords<'_>) -> Result<Self, InputError> {
        let mut raw_bytes = 0_usize;
        let mut read_count = 0_usize;
        for (_, record) in records.iter() {
            raw_bytes = raw_bytes
                .saturating_add(record.header.len())
                .saturating_add(record.sequence.len())
                .saturating_add(record.quality.len());
            read_count += 1;
        }
        let logical_bytes = raw_bytes
            .saturating_add(read_count * size_of::<ReadDescriptor>())
            .saturating_add(size_of::<FragmentDescriptor>());
        if logical_bytes > MAX_BATCH_OWNED_BYTES {
            return Err(InputError::BatchLimitExceeded);
        }
        Ok(Self {
            raw_bytes,
            read_count,
            logical_bytes,
        })
    }
}

#[derive(Clone, Copy, Default)]
struct RequestedCapacity {
    raw: usize,
    reads: usize,
    fragments: usize,
}

impl RequestedCapacity {
    fn bytes(self) -> usize {
        self.raw
            .saturating_add(self.reads.saturating_mul(size_of::<ReadDescriptor>()))
            .saturating_add(
                self.fragments
                    .saturating_mul(size_of::<FragmentDescriptor>()),
            )
    }
}

fn growth_target(capacity: usize, required: usize) -> usize {
    if required <= capacity {
        capacity
    } else {
        required
            .max(capacity.saturating_mul(2).max(64))
            .min(MAX_BATCH_OWNED_BYTES)
    }
}

#[derive(Default)]
struct BatchBuilder {
    raw: Vec<u8>,
    reads: Vec<ReadDescriptor>,
    fragments: Vec<FragmentDescriptor>,
    requested: RequestedCapacity,
    memory: Option<MemoryAccount>,
}

impl BatchBuilder {
    fn is_empty(&self) -> bool {
        self.fragments.is_empty()
    }

    fn owned_bytes(&self) -> usize {
        self.raw.len()
            + self.reads.len() * size_of::<ReadDescriptor>()
            + self.fragments.len() * size_of::<FragmentDescriptor>()
    }

    fn reserve_for(
        &mut self,
        plan: FragmentPlan,
        managed: Option<&InputMemory>,
    ) -> Result<(), InputError> {
        if self.owned_bytes().saturating_add(plan.logical_bytes) > MAX_BATCH_OWNED_BYTES {
            return Err(InputError::BatchLimitExceeded);
        }
        let raw = self.raw.len() + plan.raw_bytes;
        let reads = self.reads.len() + plan.read_count;
        let fragments = self.fragments.len() + 1;
        let mut target = self.requested;
        if raw > self.raw.capacity() {
            target.raw = growth_target(self.raw.capacity(), raw);
        }
        if reads > self.reads.capacity() {
            target.reads = growth_target(self.reads.capacity(), reads);
        }
        if fragments > self.fragments.capacity() {
            target.fragments = growth_target(self.fragments.capacity(), fragments);
        }
        let mut required_capacity = target.bytes();
        if required_capacity > MAX_BATCH_OWNED_BYTES
            || managed.is_some_and(|account| required_capacity > account.maximum_batch_capacity)
        {
            target = RequestedCapacity {
                raw: self.requested.raw.max(raw),
                reads: self.requested.reads.max(reads),
                fragments: self.requested.fragments.max(fragments),
            };
            required_capacity = target.bytes();
            if required_capacity > MAX_BATCH_OWNED_BYTES {
                return Err(InputError::BatchLimitExceeded);
            }
        }
        if let Some(managed) = managed {
            if required_capacity > managed.maximum_batch_capacity {
                return Err(InputError::ManagedBufferLimit {
                    requested_bytes: required_capacity,
                    maximum_bytes: managed.maximum_batch_capacity,
                });
            }
            let account = self.memory.get_or_insert_with(|| {
                MemoryAccount::new(&managed.budget, managed.progress_reserve_bytes)
            });
            if !account
                .ensure_cancelable(required_capacity, &managed.cancelled)
                .map_err(InputError::Memory)?
            {
                return Err(InputError::Memory(MemoryError::Cancelled));
            }
        }
        self.raw
            .try_reserve_exact(target.raw.saturating_sub(self.raw.len()))
            .map_err(|error| InputError::Allocation {
                arena: "raw arena",
                message: error.to_string(),
            })?;
        self.reads
            .try_reserve_exact(target.reads.saturating_sub(self.reads.len()))
            .map_err(|error| InputError::Allocation {
                arena: "read descriptors",
                message: error.to_string(),
            })?;
        self.fragments
            .try_reserve_exact(target.fragments.saturating_sub(self.fragments.len()))
            .map_err(|error| InputError::Allocation {
                arena: "fragment descriptors",
                message: error.to_string(),
            })?;
        self.requested = target;
        Ok(())
    }

    fn push_fragment(
        &mut self,
        id: FragmentId,
        global_ordinal: u64,
        records: &FragmentRecords<'_>,
    ) {
        let read_start = self.reads.len() as u32;
        for (role, record) in records.iter() {
            self.push_read(role, record);
        }
        self.fragments.push(FragmentDescriptor {
            id,
            global_ordinal,
            read_start,
            read_len: (self.reads.len() - read_start as usize) as u32,
        });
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

    fn finish(self) -> InputBatch {
        InputBatch {
            raw: self.raw,
            reads: self.reads,
            fragments: self.fragments,
            memory: self.memory,
        }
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

            let batches = collect(
                InputReader::new(vec![InputSource::single(7, path)], 4096).expect("reader"),
            )
            .expect("ingest");
            assert_eq!(batches.len(), 1);
            assert_eq!(batches[0].len(), 2);
            let first = batches[0].fragment(0).expect("first fragment");
            assert_eq!(first.id().source_id(), 7);
            assert_eq!(first.id().source_ordinal(), 0);
            assert_eq!(first.global_ordinal(), 0);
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
            collect(InputReader::new(vec![InputSource::single(7, path)], 4096).expect("reader"))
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

        let reader = InputReader::new(vec![InputSource::single(7, path)], 4096).expect("reader");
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

        let reader = InputReader::new(vec![InputSource::single(7, path)], 4096).expect("reader");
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

            let batches = collect(
                InputReader::new(vec![InputSource::paired(9, r1, r2)], 4096).expect("reader"),
            )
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

        let mut reader = InputReader::new(vec![InputSource::paired(7, r1, r2)], 4096).unwrap();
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
            let mut reader = InputReader::new(vec![InputSource::paired(3, r1, r2)], 4096).unwrap();
            assert!(reader.next_batch().unwrap().is_none());
        }
    }

    #[test]
    fn multiple_sources_and_batch_targets_keep_fragment_identity_stable() {
        let dir = tempfile::tempdir().unwrap();
        let lane1 = dir.path().join("lane1.fq");
        let lane2 = dir.path().join("lane2.fq");
        write_plain(&lane1, single_fastq());
        write_plain(&lane2, b"@c\nCCCC\n+\nIIII\n@d\nGGGG\n+\nJJJJ\n");
        let sources = vec![
            InputSource::single(101, lane1),
            InputSource::single(202, lane2),
        ];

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
                        fragment.id(),
                        fragment.global_ordinal(),
                        read.header().to_vec(),
                        read.sequence().to_vec(),
                        read.quality().to_vec(),
                    )
                })
                .collect::<Vec<_>>()
        };
        assert_eq!(project(&small), project(&large));
        assert_eq!(project(&large)[2].0.source_id(), 202);
        assert_eq!(project(&large)[2].0.source_ordinal(), 0);
        assert_eq!(project(&large)[2].1, 2);
    }

    #[test]
    fn final_batch_ownership_keeps_one_vec_arena_and_borrowed_sequence_slices() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("reads.fq");
        write_plain(&path, single_fastq());
        let batches = collect(InputReader::new(vec![InputSource::single(1, path)], 4096).unwrap())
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
        let mut reader = InputReader::new(vec![InputSource::single(5, path)], 75).unwrap();
        let first = reader.next_batch().unwrap().unwrap();
        assert_eq!(first.len(), 1);
        assert!(reader.pending.is_some());
        assert_eq!(reader.builder.raw.capacity(), 0);
        let second = reader.next_batch().unwrap().unwrap();
        assert_eq!(second.fragment(0).unwrap().global_ordinal(), 1);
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
            vec![InputSource::single(5, path)],
            60,
            budget.clone(),
            0,
            1024 * 1024,
            cancelled,
        )
        .unwrap();
        let first = reader.next_batch().unwrap().unwrap();
        let accounted_first = first.memory.as_ref().unwrap().accounted_bytes;
        assert!(accounted_first > first.owned_bytes());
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
            let maximum_capacity = read_budget * PARSER_BYTES_PER_INPUT_BYTE;
            InputReader::with_memory(
                vec![InputSource::paired(7, &r1, &r2)],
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
        assert_eq!(fragment.global_ordinal(), 1);
        assert_eq!(fragment.r1().header(), r1_header.as_bytes());
        assert_eq!(
            fragment.read(ReadRole::R2).unwrap().header(),
            r2_header.as_bytes()
        );
        assert!(exact.next_batch().unwrap().is_none());

        let remaining = r2_record.len() / 2;
        let mut limited = reader(r1_record.len() + remaining);
        assert!(limited.next_batch().unwrap().is_some());
        assert!(matches!(
            limited.next_batch().unwrap_err(),
            InputError::FastqReadBudget {
                source_id: 7,
                role: ReadRole::R2,
                record: 2,
                remaining_bytes,
            } if remaining_bytes == remaining
        ));
    }

    #[test]
    fn bounded_growth_preserves_existing_managed_credit() {
        let budget = MemoryBudget::new(1024 * 1024).unwrap();
        let managed = InputMemory {
            budget: budget.clone(),
            progress_reserve_bytes: 0,
            maximum_batch_capacity: 4000,
            cancelled: std::sync::Arc::new(AtomicBool::new(false)),
        };
        let mut builder = BatchBuilder::default();
        let first = FragmentRecords {
            r1: RawRecord {
                header: b"@first",
                sequence: &[b'A'; 38],
                quality: &[b'I'; 38],
            },
            r2: None,
        };
        let first_plan = FragmentPlan::new(&first).unwrap();
        builder.reserve_for(first_plan, Some(&managed)).unwrap();
        builder.push_fragment(
            FragmentId {
                source_id: 1,
                source_ordinal: 0,
            },
            0,
            &first,
        );
        let initial = builder.memory.as_ref().unwrap().accounted_bytes;
        assert_eq!(budget.snapshot().current_bytes, initial);

        let second = FragmentRecords {
            r1: RawRecord {
                header: b"@b",
                sequence: b"ACGTACGT",
                quality: b"IIIIIIII",
            },
            r2: None,
        };
        let second_plan = FragmentPlan::new(&second).unwrap();
        builder.reserve_for(second_plan, Some(&managed)).unwrap();
        builder.push_fragment(
            FragmentId {
                source_id: 1,
                source_ordinal: 1,
            },
            1,
            &second,
        );

        let live = builder.memory.as_ref().unwrap().accounted_bytes;
        let requested = builder.requested.bytes();
        assert!(live >= initial);
        assert_eq!(live, requested);
        assert_eq!(budget.snapshot().current_bytes, requested);
        assert!(
            requested
                >= builder.reads.capacity() * size_of::<ReadDescriptor>()
                    + builder.fragments.capacity() * size_of::<FragmentDescriptor>()
                    + builder.raw.len()
        );
        drop(builder);
        assert_eq!(budget.snapshot().current_bytes, 0);
    }

    #[test]
    fn oversized_single_record_is_emitted_without_truncation() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("reads.fq");
        write_plain(&path, b"@x\nACGTACGT\n+\nIIIIIIII\n");
        let batches = collect(InputReader::new(vec![InputSource::single(1, path)], 1).unwrap())
            .expect("ingest");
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
        let batches =
            collect(InputReader::new(vec![InputSource::single(1, path)], 65_536).unwrap())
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
        let error = InputReader::new(vec![InputSource::single(1, &too_long)], 4096)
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
            collect(InputReader::new(vec![InputSource::single(1, &with_comment)], 4096).unwrap())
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
            collect(InputReader::new(vec![InputSource::paired(1, &r1, &r2)], 4096).unwrap())
                .unwrap();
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
            (
                "missing-at",
                b"read0\nACGT\n+\nIIII\n",
                "FASTQ syntax error",
            ),
            ("empty-qname", b"@ comment\nACGT\n+\nIIII\n", "read name"),
            ("long-qname", long_qname.as_bytes(), "read name"),
            ("nul-qname", b"@bad\0name\nACGT\n+\nIIII\n", "read name"),
            ("empty", b"@x\n\n+\n\n", "sequence is empty"),
            ("invalid", b"@x\nACG!\n+\nIIII\n", "invalid sequence byte"),
            (
                "length",
                b"@x\nACGT\n+\nIII\n",
                "sequence/quality length mismatch",
            ),
            (
                "truncated",
                b"@x\nACGT\n+\n",
                "sequence/quality length mismatch",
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
            let mut reader = InputReader::new(vec![InputSource::single(1, path)], 4096).unwrap();
            let error = reader
                .next_batch()
                .expect_err(&format!("{label}: malformed input must fail"));
            assert!(
                matches!(error, InputError::InvalidFastq { .. }),
                "{label}: {error}"
            );
            assert!(error.to_string().contains(message), "{label}: {error}");
        }
    }

    #[test]
    fn pe_length_and_identity_mismatches_are_rejected() {
        let dir = tempfile::tempdir().unwrap();
        let r1 = dir.path().join("r1.fq");
        let r2_short = dir.path().join("r2-short.fq");
        write_plain(&r1, b"@a/1\nACGT\n+\nIIII\n@b/1\nACGT\n+\nIIII\n");
        write_plain(&r2_short, b"@a/2\nTGCA\n+\nIIII\n");
        let mut reader =
            InputReader::new(vec![InputSource::paired(1, &r1, r2_short)], 4096).unwrap();
        let error = reader.next_batch().expect_err("one-sided EOF must fail");
        assert!(error.to_string().contains("R2 reached EOF before R1"));

        let r1_short = dir.path().join("r1-short.fq");
        let r2_long = dir.path().join("r2-long.fq");
        write_plain(&r1_short, b"@a/1\nACGT\n+\nIIII\n");
        write_plain(&r2_long, b"@a/2\nTGCA\n+\nIIII\n@b/2\nTGCA\n+\nIIII\n");
        let mut reader =
            InputReader::new(vec![InputSource::paired(3, r1_short, r2_long)], 4096).unwrap();
        let error = reader.next_batch().expect_err("R1 one-sided EOF must fail");
        assert!(error.to_string().contains("R1 reached EOF before R2"));

        let r2_bad = dir.path().join("r2-bad.fq");
        write_plain(&r2_bad, b"@z/2\nTGCA\n+\nIIII\n@b/2\nTGCA\n+\nIIII\n");
        let mut reader = InputReader::new(vec![InputSource::paired(2, r1, r2_bad)], 4096).unwrap();
        let error = reader
            .next_batch()
            .expect_err("identity mismatch must fail");
        assert!(matches!(error, InputError::PairIdentityMismatch { .. }));
    }
}
