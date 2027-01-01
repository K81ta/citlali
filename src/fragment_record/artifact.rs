//! Durable, sequential FragmentRecord artifact (".citlali-fragments").
//!
//! A header names the run and the reference. Blocks of records follow, stored by
//! column with one Zstandard frame for each, and then a trailer with the totals.
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::Path;
use std::sync::Arc;

use serde::{Deserialize, Serialize};

use crate::fragment_record::{
    CapturedFragmentRecord, FragmentRecord, MappingSummary, RunSemanticCatalog,
};
use crate::reference::CanonicalReference;
use crate::runtime::memory::{Capacity, MemoryError};

mod columns;
use columns::{ColumnReader, Columns, COLUMNS};

const IO_BUFFER_BYTES: usize = 8 * 1024;

fn wire_size<T: Serialize>(value: &T) -> Result<usize> {
    postcard::serialize_with_flavor(value, postcard::ser_flavors::Size::default()).map_err(err)
}

fn buffer(memory: &Capacity, length: usize, other: usize) -> Result<Vec<u8>> {
    let total = other
        .checked_add(length)
        .ok_or("artifact buffer allocation overflow")?;
    memory.check(total).map_err(ArtifactError::Resource)?;
    let mut bytes = Vec::new();
    bytes.try_reserve_exact(length).map_err(err)?;
    bytes.resize(length, 0);
    Ok(bytes)
}

pub const EXTENSION: &str = "citlali-fragments";
/// Increase this whenever the layout below changes. Older files are refused.
pub const FORMAT_VERSION: u32 = 9;
const MAGIC: &[u8; 8] = b"CITLFRGZ";
const BLOCK: &[u8; 4] = b"BLK2";
const END: &[u8; 4] = b"END1";
const MAX_HEADER: usize = 8 * 1024 * 1024;
const MAX_BLOCK: usize = 64 * 1024 * 1024;
const MAX_TRAILER: usize = 1024 * 1024;
/// A tag, the number of records, the first ordinal, the stored and the decoded
/// length of each column, and the checksums of the payload and of this header.
const BLOCK_HEADER: usize = 4 + 4 + 8 + 8 * COLUMNS + 4 + 4;
/// Room for the owned values of a catalog, as a multiple of its JSON.
const CATALOG_EXPANSION: usize = 8;
const COMPRESSION_LEVEL: i32 = 3; // Zstandard's default one-shot level.

// zstd-safe 7.4.2 / zstd-sys 2.2.0+zstd.1.6.0, 64-bit, std only.
// Dictionary-free, single-call dfast (clevels.h, zstd_compress.c).
// CCtx + tmp + two block states + wildcopy and alignment fit in 26 KiB.
// Each block needs its literals plus at most one 8-byte SeqDef and three
// code bytes per four input bytes. No streaming buffers, LDM or workers.
// ZSTD_resetCCtx_internal frees the old workspace before allocating the new
// one. We start each artifact block with a fresh context, so only columns
// within this block can contribute to its high-water mark.
fn compression_workspace(largest: usize) -> usize {
    let tables = match largest {
        0..=16_384 => (1 << 14) + (1 << 15),
        16_385..=131_072 => (1 << 15) + (1 << 16),
        131_073..=262_144 => (1 << 16) + (1 << 16),
        _ => (1 << 16) + (1 << 17),
    };
    let block = largest.min(128 << 10);
    (26 << 10) + 4 * tables + block + 11 * (block / 4)
}

// One-shot DCtx has no window allocation (sizeof(ZSTD_DCtx) = 95,984).
const DECOMPRESSION_WORKSPACE: usize = 96 << 10;

#[derive(Debug)]
pub enum ArtifactError {
    Invalid(String),
    Resource(MemoryError),
}
impl std::fmt::Display for ArtifactError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Invalid(message) => f.write_str(message),
            Self::Resource(error) => std::fmt::Display::fmt(error, f),
        }
    }
}
impl std::error::Error for ArtifactError {}
impl From<String> for ArtifactError {
    fn from(message: String) -> Self {
        Self::Invalid(message)
    }
}
impl From<&str> for ArtifactError {
    fn from(message: &str) -> Self {
        Self::Invalid(message.to_owned())
    }
}
impl From<ArtifactError> for String {
    fn from(error: ArtifactError) -> Self {
        error.to_string()
    }
}
type Result<T> = std::result::Result<T, ArtifactError>;
fn err(value: impl ToString) -> ArtifactError {
    ArtifactError::Invalid(value.to_string())
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ArtifactContig {
    pub internal_id: u64,
    pub name: String,
    pub length: u64,
    pub m5: [u8; 16],
}

#[derive(Serialize)]
struct WireHeader<'a> {
    /// First, so that the layout of another version is never decoded.
    format_version: u32,
    catalog_json: &'a [u8],
    contigs: &'a [ArtifactContig],
}

pub struct ArtifactMetadata {
    pub catalog: RunSemanticCatalog,
    pub contigs: Vec<ArtifactContig>,
}
impl ArtifactMetadata {
    pub fn new(
        catalog: &RunSemanticCatalog,
        reference: &CanonicalReference,
        memory: &Capacity,
    ) -> Result<Self> {
        if catalog.reference_identity() != reference.reference_id() {
            return Err(err("reference identity differs from catalog"));
        }
        let contigs = reference.contigs();
        let bytes = contigs.len() * size_of::<ArtifactContig>()
            + contigs.iter().map(|c| c.name.len()).sum::<usize>();
        memory
            .check(catalog.owned_bytes() + bytes)
            .map_err(ArtifactError::Resource)?;
        Ok(Self {
            catalog: catalog.clone(),
            contigs: artifact_contigs(reference),
        })
    }
    fn owned_bytes(&self) -> usize {
        self.catalog.owned_bytes()
            + self.contigs.capacity() * size_of::<ArtifactContig>()
            + self
                .contigs
                .iter()
                .map(|c| c.name.capacity())
                .sum::<usize>()
    }

    /// Decode the body after the version check. Compare borrowed contig fields
    /// before allocating the owned metadata from the reference.
    fn decode(
        header: &[u8],
        reference: &CanonicalReference,
        memory: &Capacity,
        other: usize,
    ) -> Result<Self> {
        let mismatch = || err("FragmentRecord artifact reference mismatch");
        let (json, rest) = postcard::take_from_bytes::<&[u8]>(header).map_err(err)?;
        let (count, mut rest) = postcard::take_from_bytes::<u64>(rest).map_err(err)?;
        if count != reference.contigs().len() as u64 {
            return Err(mismatch());
        }
        let mut contigs = reference.contigs().len() * size_of::<ArtifactContig>();
        for contig in reference.contigs() {
            let (saved, next) =
                postcard::take_from_bytes::<(u64, &str, u64, [u8; 16])>(rest).map_err(err)?;
            if saved
                != (
                    contig.internal_id,
                    contig.name.as_str(),
                    contig.base_length,
                    contig.m5,
                )
            {
                return Err(mismatch());
            }
            contigs += contig.name.len();
            rest = next;
        }
        if !rest.is_empty() {
            return Err(err("trailing artifact header bytes"));
        }
        memory
            .check(
                other
                    .saturating_add(json.len().saturating_mul(CATALOG_EXPANSION))
                    .saturating_add(contigs),
            )
            .map_err(ArtifactError::Resource)?;
        let catalog = RunSemanticCatalog::decode_json(json, MAX_HEADER).map_err(err)?;
        if catalog.reference_identity() != reference.reference_id() {
            return Err(mismatch());
        }
        Ok(Self {
            catalog,
            contigs: artifact_contigs(reference),
        })
    }
}

fn artifact_contigs(reference: &CanonicalReference) -> Vec<ArtifactContig> {
    let contigs = reference.contigs().iter().map(|contig| ArtifactContig {
        internal_id: contig.internal_id,
        name: contig.name.clone(),
        length: contig.base_length,
        m5: contig.m5,
    });
    contigs.collect()
}

/// The stored and the decoded length of each column of a block.
type ColumnLengths = [[u32; 2]; COLUMNS];

fn block_header(
    count: u32,
    first: u64,
    lengths: &ColumnLengths,
    payload: &[u8],
) -> [u8; BLOCK_HEADER] {
    let mut header = [0; BLOCK_HEADER];
    header[..4].copy_from_slice(BLOCK);
    header[4..8].copy_from_slice(&count.to_le_bytes());
    header[8..16].copy_from_slice(&first.to_le_bytes());
    let fields = header[16..].as_chunks_mut::<4>().0;
    for (field, length) in fields.iter_mut().zip(lengths.as_flattened()) {
        *field = length.to_le_bytes();
    }
    fields[2 * COLUMNS] = crc32fast::hash(payload).to_le_bytes();
    let (body, checksum) = header.split_at_mut(BLOCK_HEADER - 4);
    checksum.copy_from_slice(&crc32fast::hash(body).to_le_bytes());
    header
}

fn decode_column(
    context: &mut zstd_safe::DCtx<'_>,
    stored: &[u8],
    output: &mut [u8],
) -> Result<()> {
    if stored.len() == output.len() {
        output.copy_from_slice(stored);
        return Ok(());
    }
    // One bounded frame per column. Reject concatenated frames and trailing data.
    if zstd_safe::find_frame_compressed_size(stored)
        .map_err(|e| err(zstd_safe::get_error_name(e)))?
        != stored.len()
        || zstd_safe::get_frame_content_size(stored)
            .map_err(|_| err("invalid artifact frame size"))?
            != Some(output.len() as u64)
    {
        return Err(err("artifact block compression length mismatch"));
    }
    let bytes = context
        .decompress(output, stored)
        .map_err(|e| err(zstd_safe::get_error_name(e)))?;
    if bytes != output.len() {
        return Err(err("artifact block compression length mismatch"));
    }
    Ok(())
}

// The raw columns total at most MAX_BLOCK. Only the current column
// needs space beyond its raw length, since larger frames are discarded.
fn compression_layout(block: &Columns) -> (usize, usize) {
    let mut bytes = 0;
    let mut largest = 0;
    let mut slack = 0;
    for column in block.iter() {
        bytes += column.len();
        largest = largest.max(column.len());
        slack = slack.max(zstd_safe::compress_bound(column.len()) - column.len());
    }
    (bytes + slack, compression_workspace(largest))
}

fn encode_block(
    block: &Columns,
    lengths: &mut ColumnLengths,
    memory: &Capacity,
    other: usize,
) -> Result<Vec<u8>> {
    let (bytes, workspace) = compression_layout(block);
    let mut payload = buffer(memory, bytes, other + workspace)?;
    let mut context = zstd_safe::CCtx::try_create().ok_or("cannot allocate compression context")?;
    let mut end = 0;
    for (column, lengths) in block.iter().zip(lengths) {
        let output = &mut payload[end..];
        let mut stored = column.len();
        if !column.is_empty() {
            stored = context
                .compress(output, column, COMPRESSION_LEVEL)
                .map_err(|e| err(zstd_safe::get_error_name(e)))?;
            if context.sizeof() > workspace {
                return Err(err("artifact compression workspace exceeded"));
            }
            if stored >= column.len() {
                stored = column.len();
                output[..stored].copy_from_slice(column);
            }
        }
        *lengths = [stored as u32, column.len() as u32];
        end += stored;
    }
    payload.truncate(end);
    Ok(payload)
}

pub struct ArtifactWriter {
    out: BufWriter<File>,
    tally: MappingSummary,
    block: Columns,
    record_buffer: Columns,
    paired: bool,
    target_bytes: usize,
    memory: Capacity,
}
impl ArtifactWriter {
    pub fn create(
        path: &Path,
        metadata: &ArtifactMetadata,
        target_bytes: usize,
        memory: &Capacity,
    ) -> Result<Self> {
        if path.extension().and_then(|x| x.to_str()) != Some(EXTENSION) {
            return Err(err(
                "FragmentRecord artifact requires .citlali-fragments extension",
            ));
        }
        if target_bytes == 0 || target_bytes > MAX_BLOCK {
            return Err(err("invalid artifact block target"));
        }
        let json_len = metadata.catalog.encoded_json_len().map_err(err)?;
        let admitted_json = json_len
            .checked_mul(4)
            .and_then(|n| n.checked_add(IO_BUFFER_BYTES))
            .ok_or("artifact metadata allocation overflow")?;
        memory
            .check(admitted_json)
            .map_err(ArtifactError::Resource)?;
        let catalog_json = metadata.catalog.encode_json().map_err(err)?;
        let wire = WireHeader {
            format_version: FORMAT_VERSION,
            catalog_json: &catalog_json,
            contigs: &metadata.contigs,
        };
        let header_len = wire_size(&wire)?;
        if header_len > MAX_HEADER {
            return Err(err("artifact header exceeds size limit"));
        }
        let mut header = buffer(
            memory,
            header_len,
            admitted_json.saturating_add(metadata.owned_bytes()),
        )?;
        postcard::to_slice(&wire, &mut header).map_err(err)?;
        let parent = path.parent().ok_or("artifact path has no parent")?;
        std::fs::create_dir_all(parent).map_err(err)?;
        let file = File::create_new(path).map_err(err)?;
        let mut out = BufWriter::with_capacity(IO_BUFFER_BYTES, file);
        let length = (header.len() as u32).to_le_bytes();
        let crc = crc32fast::hash(&header).to_le_bytes();
        for bytes in [MAGIC.as_slice(), &length, &header, &crc] {
            out.write_all(bytes).map_err(err)?;
        }
        drop(header);
        drop(catalog_json);
        Ok(Self {
            out,
            tally: MappingSummary::default(),
            block: Columns::default(),
            record_buffer: Columns::default(),
            paired: metadata.catalog.library().paired,
            target_bytes,
            memory: *memory,
        })
    }
    /// Append a record from outside the mapper, once it is checked.
    pub fn push(&mut self, record: &FragmentRecord) -> Result<()> {
        record.validate()?;
        record.validate_bases()?;
        self.write_record(record)
    }

    pub(crate) fn push_captured(
        &mut self,
        record: &CapturedFragmentRecord<impl std::ops::Deref<Target = [u8]>>,
    ) -> Result<()> {
        self.write_record(record.as_record())
    }

    fn write_record(
        &mut self,
        record: &FragmentRecord<impl std::ops::Deref<Target = [u8]>>,
    ) -> Result<()> {
        record.validate_layout(self.paired)?;
        if record.ordinal != self.tally.fragments {
            return Err(err("FragmentRecord ordinals must be contiguous"));
        }
        let lengths = self.record_buffer.stage(
            record,
            &self.memory,
            IO_BUFFER_BYTES + self.block.capacity(),
        )?;
        // A single oversized record occupies its own block. Only the exact
        // encoded length determines the on-disk boundary.
        if self.block.record_count() != 0
            && self.block.len() + lengths.iter().sum::<usize>() > self.target_bytes
        {
            self.flush_block()?;
        }
        self.block.append(
            record,
            &self.record_buffer,
            lengths,
            &self.memory,
            IO_BUFFER_BYTES + self.record_buffer.capacity(),
        )?;
        self.tally.push(record);
        Ok(())
    }

    fn flush_block(&mut self) -> Result<()> {
        let count = self.block.record_count();
        if count == 0 {
            return Ok(());
        }
        let mut lengths = ColumnLengths::default();
        let other = IO_BUFFER_BYTES + self.block.capacity() + self.record_buffer.capacity();
        let payload = encode_block(&self.block, &mut lengths, &self.memory, other)?;
        let first = self.tally.fragments - u64::from(count);
        let header = block_header(count, first, &lengths, &payload);
        self.out.write_all(&header).map_err(err)?;
        self.out.write_all(&payload).map_err(err)?;
        self.block.clear();
        Ok(())
    }

    pub fn complete(mut self) -> Result<MappingSummary> {
        self.record_buffer = Columns::default();
        self.flush_block()?;
        self.block = Columns::default();
        let mut encoded = buffer(&self.memory, wire_size(&self.tally)?, IO_BUFFER_BYTES)?;
        postcard::to_slice(&self.tally, &mut encoded).map_err(err)?;
        self.out.write_all(END).map_err(err)?;
        self.out
            .write_all(&(encoded.len() as u32).to_le_bytes())
            .map_err(err)?;
        self.out.write_all(&encoded).map_err(err)?;
        self.out
            .write_all(&crc32fast::hash(&encoded).to_le_bytes())
            .map_err(err)?;
        let file = self.out.into_inner().map_err(err)?;
        file.sync_all().map_err(err)?;
        Ok(self.tally)
    }
}

pub struct ArtifactReader {
    input: BufReader<File>,
    metadata: Arc<ArtifactMetadata>,
    /// The first ordinal of the next block, or none after the last block.
    next_ordinal: Option<u64>,
    block: Option<BlockRecords>,
    states: [u64; 2],
    summary: Option<MappingSummary>,
    memory: Capacity,
    metadata_bytes: usize,
}

/// A block as stored in the file, with a verified checksum.
struct StoredBlock {
    count: u32,
    first: u64,
    lengths: ColumnLengths,
    payload: Vec<u8>,
}

/// The records of a decoded block.
struct BlockRecords {
    columns: ColumnReader,
    remaining: u32,
    ordinal: u64,
}

pub struct AdmittedFragmentRecord {
    record: FragmentRecord,
}
impl std::ops::Deref for AdmittedFragmentRecord {
    type Target = FragmentRecord;
    fn deref(&self) -> &Self::Target {
        &self.record
    }
}
impl std::fmt::Debug for AdmittedFragmentRecord {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        std::fmt::Debug::fmt(&self.record, f)
    }
}
impl ArtifactReader {
    pub fn open(path: &Path, reference: &CanonicalReference, memory: &Capacity) -> Result<Self> {
        memory
            .check(IO_BUFFER_BYTES)
            .map_err(ArtifactError::Resource)?;
        let file_error = |e| err(crate::runtime::input_file_error("fragment file", path, e));
        let file = File::open(path).map_err(file_error)?;
        let mut input = BufReader::with_capacity(IO_BUFFER_BYTES, file);
        let mut magic = [0u8; 8];
        input.read_exact(&mut magic).map_err(file_error)?;
        if &magic != MAGIC {
            return Err(err("invalid FragmentRecord artifact magic"));
        }
        let mut len = [0u8; 4];
        input.read_exact(&mut len).map_err(err)?;
        let n = u32::from_le_bytes(len) as usize;
        if n > MAX_HEADER {
            return Err(err("artifact header exceeds size limit"));
        }
        let mut bytes = buffer(memory, n, IO_BUFFER_BYTES)?;
        input.read_exact(&mut bytes).map_err(err)?;
        // The version comes first, so that an older layout is never decoded.
        let (version, body) = postcard::take_from_bytes::<u32>(&bytes).map_err(err)?;
        if version != FORMAT_VERSION {
            return Err(err(format!(
                "this fragment file uses format {version}, but this CITLALI reads format {FORMAT_VERSION}; export it with the producing release or map the FASTQs again",
            )));
        }
        let mut crc = [0u8; 4];
        input.read_exact(&mut crc).map_err(err)?;
        if u32::from_le_bytes(crc) != crc32fast::hash(&bytes) {
            return Err(err("artifact header checksum mismatch"));
        }
        let metadata = ArtifactMetadata::decode(body, reference, memory, IO_BUFFER_BYTES + n)?;
        drop(bytes);
        let metadata_bytes = IO_BUFFER_BYTES + metadata.owned_bytes();
        memory
            .check(metadata_bytes)
            .map_err(ArtifactError::Resource)?;
        Ok(Self {
            input,
            metadata: Arc::new(metadata),
            next_ordinal: Some(0),
            block: None,
            states: [0; 2],
            summary: None,
            memory: *memory,
            metadata_bytes,
        })
    }
    pub fn metadata(&self) -> &Arc<ArtifactMetadata> {
        &self.metadata
    }
    pub fn summary(&self) -> Option<&MappingSummary> {
        self.summary.as_ref()
    }
    /// The ordered consumer must reach the verified trailer.
    pub(crate) fn finish(self) -> Result<MappingSummary> {
        self.summary
            .ok_or_else(|| err("artifact not fully consumed"))
    }
    /// The reader partition includes one restored record. Callers retaining
    /// earlier records must provide separate space for those records.
    pub fn next_record(&mut self) -> Result<Option<AdmittedFragmentRecord>> {
        if self.summary.is_some() {
            return Ok(None);
        }
        loop {
            if let Some(block) = &mut self.block {
                if let Some(record) =
                    block.next(&self.metadata, &self.memory, self.metadata_bytes)?
                {
                    record.state().tally(&mut self.states);
                    return Ok(Some(record));
                }
                self.block = None;
            }
            let Some(block) = self.next_block()? else {
                self.read_trailer()?;
                return Ok(None);
            };
            self.block = Some(block.decode(&self.memory, self.metadata_bytes)?);
        }
    }

    fn read_trailer(&mut self) -> Result<()> {
        let mut size = [0u8; 4];
        self.input.read_exact(&mut size).map_err(err)?;
        let n = u32::from_le_bytes(size) as usize;
        if n > MAX_TRAILER {
            return Err(err("artifact trailer exceeds size limit"));
        }
        let mut bytes = buffer(&self.memory, n, self.metadata_bytes)?;
        self.input.read_exact(&mut bytes).map_err(err)?;
        let mut crc = [0u8; 4];
        self.input.read_exact(&mut crc).map_err(err)?;
        if u32::from_le_bytes(crc) != crc32fast::hash(&bytes) {
            return Err(err("artifact trailer checksum mismatch"));
        }
        let summary: MappingSummary = postcard::from_bytes(&bytes).map_err(err)?;
        // Keep the writer's report; only these record totals are part of validation.
        if summary.fragments != self.states.iter().sum::<u64>() || summary.states != self.states {
            return Err(err("artifact summary mismatch"));
        }
        let mut extra = [0u8; 1];
        if self.input.read(&mut extra).map_err(err)? != 0 {
            return Err(err("trailing artifact bytes"));
        }
        self.summary = Some(summary);
        Ok(())
    }

    /// Size the private reader partition before downstream buffers are built.
    /// Only seekable inputs needing a tighter bound require a header pass.
    pub(crate) fn plan_blocks(&mut self, downstream_min: usize) -> Result<usize> {
        let total = self.memory.limit_bytes();
        let maximum = self.metadata_bytes + 2 * MAX_BLOCK + DECOMPRESSION_WORKSPACE;
        // Without a header pass keep the same fixed split. Each block is
        // checked against the reader half before reading its body.
        let mut required = self.metadata_bytes.max(total / 2);
        if maximum > required
            && let Ok(start) = self.input.stream_position()
        {
            let mut ordinal = 0;
            // Defer malformed or truncated input to the ordered read.
            while let Ok(Some((count, lengths, _))) = self.read_header(ordinal) {
                let (stored, decoded) = block_sizes(&lengths);
                required =
                    required.max(self.metadata_bytes + stored + decoded + DECOMPRESSION_WORKSPACE);
                if self.input.seek(SeekFrom::Current(stored as i64)).is_err() {
                    break;
                }
                ordinal += u64::from(count);
            }
            self.input.seek(SeekFrom::Start(start)).map_err(err)?;
        }
        self.memory
            .check(required.saturating_add(downstream_min))
            .map_err(ArtifactError::Resource)?;
        self.memory = Capacity::new(required).map_err(ArtifactError::Resource)?;
        Ok(required)
    }

    fn read_header(&mut self, next_ordinal: u64) -> Result<Option<(u32, ColumnLengths, u32)>> {
        let mut tag = [0u8; 4];
        self.input
            .read_exact(&mut tag)
            .map_err(|_| err("truncated artifact block or trailer"))?;
        if &tag == END {
            return Ok(None);
        }
        if &tag != BLOCK {
            return Err(err("invalid artifact block marker"));
        }
        let mut header = [0u8; BLOCK_HEADER];
        header[..4].copy_from_slice(&tag);
        self.input.read_exact(&mut header[4..]).map_err(err)?;
        let field = |start: usize| u32::from_le_bytes(header[start..start + 4].try_into().unwrap());
        if field(BLOCK_HEADER - 4) != crc32fast::hash(&header[..BLOCK_HEADER - 4]) {
            return Err(err("artifact block header checksum mismatch"));
        }
        let count = field(4);
        let first = u64::from_le_bytes(header[8..16].try_into().unwrap());
        let lengths: ColumnLengths =
            std::array::from_fn(|i| [field(16 + 8 * i), field(20 + 8 * i)]);
        let total = |index: usize| lengths.iter().map(|l| u64::from(l[index])).sum::<u64>();
        let last = first.checked_add(u64::from(count));
        if count == 0
            || first != next_ordinal
            || last.is_none()
            || total(1) > MAX_BLOCK as u64
            || lengths.iter().any(|[stored, decoded]| stored > decoded)
        {
            return Err(err("invalid artifact block bounds"));
        }
        if !columns::valid_count(&lengths, count) {
            return Err(err("artifact block has another number of records"));
        }
        Ok(Some((count, lengths, field(BLOCK_HEADER - 8))))
    }

    fn next_block(&mut self) -> Result<Option<StoredBlock>> {
        let Some(first) = self.next_ordinal else {
            return Ok(None);
        };
        let Some((count, lengths, crc)) = self.read_header(first)? else {
            self.next_ordinal = None;
            return Ok(None);
        };
        let (stored, decoded) = block_sizes(&lengths);
        let mut payload = buffer(
            &self.memory,
            stored,
            self.metadata_bytes + decoded + DECOMPRESSION_WORKSPACE,
        )?;
        self.input.read_exact(&mut payload).map_err(err)?;
        if crc32fast::hash(&payload) != crc {
            return Err(err("artifact block checksum mismatch"));
        }
        self.next_ordinal = Some(first + u64::from(count));
        Ok(Some(StoredBlock {
            count,
            first,
            lengths,
            payload,
        }))
    }
}

fn block_sizes(lengths: &ColumnLengths) -> (usize, usize) {
    lengths.iter().fold((0, 0), |(s, d), &[stored, decoded]| {
        (s + stored as usize, d + decoded as usize)
    })
}

impl StoredBlock {
    fn decode(&self, memory: &Capacity, retained: usize) -> Result<BlockRecords> {
        let decoded = self.lengths.map(|[_, decoded]| decoded as usize);
        let mut bytes = buffer(
            memory,
            decoded.iter().sum(),
            retained + self.payload.capacity() + DECOMPRESSION_WORKSPACE,
        )?;
        {
            let mut context =
                zstd_safe::DCtx::try_create().ok_or("cannot allocate decompression context")?;
            let (mut stored, mut output) = (&self.payload[..], &mut bytes[..]);
            for [stored_len, decoded_len] in self.lengths {
                let (frame, rest) = stored.split_at(stored_len as usize);
                let (column, next) = output.split_at_mut(decoded_len as usize);
                decode_column(&mut context, frame, column)?;
                if context.sizeof() > DECOMPRESSION_WORKSPACE {
                    return Err(err("artifact decompression workspace exceeded"));
                }
                (stored, output) = (rest, next);
            }
        }
        Ok(BlockRecords {
            columns: ColumnReader::new(bytes, decoded)?,
            remaining: self.count,
            ordinal: self.first,
        })
    }
}

impl BlockRecords {
    fn next(
        &mut self,
        metadata: &ArtifactMetadata,
        memory: &Capacity,
        retained: usize,
    ) -> Result<Option<AdmittedFragmentRecord>> {
        if self.remaining == 0 {
            return Ok(None);
        }
        let paired = metadata.catalog.library().paired;
        let record = self.columns.next(self.ordinal, paired, memory, retained)?;
        record.validate_decoded(&metadata.contigs)?;
        self.ordinal += 1;
        self.remaining -= 1;
        if self.remaining == 0 && !self.columns.is_empty() {
            return Err(err("artifact block has trailing bytes"));
        }
        Ok(Some(AdmittedFragmentRecord { record }))
    }
}

#[cfg(test)]
#[allow(clippy::single_range_in_vec_init)] // `Shared` holds ranges.
mod tests {
    use super::*;
    use crate::fragment_record::{
        AlignedInterval, AlignedOp, AlignedSource, AnalysisMode, BaseAcceptance,
        ChemistryComparison, FragmentEndIntervals, GenomicOrientation, LibraryMetadata,
        PhysicalFragmentFacts, PhysicalResolution, RawTemplateRead,
    };

    const CONTIG: usize = 4000;

    fn read(sequence: &[u8], suffix: u64) -> RawTemplateRead {
        RawTemplateRead {
            sequence: sequence.to_vec(),
            quality: (0..sequence.len())
                .map(|i| 33 + (i * 7 % 94) as u8)
                .collect(),
            template_end: sequence.len() as u64 - suffix,
        }
    }

    fn unmapped(ordinal: u64) -> FragmentRecord {
        FragmentRecord {
            ordinal,
            qname: format!("read-{ordinal}").into_bytes(),
            r1: read(b"ACGT", 0),
            r2: Some(read(b"TGCA", 0)),
            physical: PhysicalFragmentFacts::default(),
            equal_best_distinct_identity: false,
            search_limited: false,
            mapq: 0,
            sources: Vec::new(),
        }
    }

    fn matched(length: u32, r1: Option<u32>, r2: Option<u32>, start: u64) -> AlignedInterval {
        AlignedInterval {
            op: AlignedOp::Match { certain: true },
            length,
            read_start: [r1, r2],
            reference_start: start,
        }
    }

    fn source(intervals: Vec<AlignedInterval>) -> AlignedSource {
        AlignedSource {
            contig_id: 0,
            orientation: GenomicOrientation::Forward,
            chemistry: ChemistryComparison::Dna,
            mapq: 60,
            tied: false,
            state_dependent: false,
            has_shared_coordinates: false,
            acceptance: Some(BaseAcceptance::Unrivaled),
            intervals,
        }
    }

    /// Both mates read all four bases of the fragment.
    fn mapped(ordinal: u64) -> FragmentRecord {
        FragmentRecord {
            mapq: 60,
            sources: vec![source(vec![matched(4, Some(0), Some(3), 0)])],
            ..unmapped(ordinal)
        }
    }

    /// Records that use every kind of value, of paired or of single reads.
    fn varied_records(paired: bool) -> Vec<FragmentRecord> {
        let bases = |n: usize| -> Vec<u8> { (0..n).map(|i| b"ACGGTCAT"[i * i % 8]).collect() };
        let match_as = |certain| AlignedOp::Match { certain };
        let mut records = vec![unmapped(0), mapped(1)];
        for (sequence, suffix) in [
            (&b""[..], 0),
            (b"N", 0),
            (b"NNNNACGTNRYSWKMBDHVNNACGTTN", 5),
            (b"acgtnryswkmbdhvACGT", 19),
            (b"ACGTA", 1),
        ] {
            let mut record = unmapped(0);
            record.r1 = read(sequence, suffix);
            record.r2 = Some(read(&[sequence, b"NA"].concat(), 2));
            records.push(record);
        }

        // Bisulfite pairs with separate mates, on both strands, with an
        // uncertain part, an insertion and a deletion.
        for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
            for chemistry in [ChemistryComparison::C2T, ChemistryComparison::G2A] {
                let first = |role, offset| {
                    if orientation.reverses(role) {
                        99 - offset
                    } else {
                        offset
                    }
                };
                let mate = |role: crate::input::ReadRole, start: u64| {
                    let index = role.index();
                    let runs = [
                        (match_as(true), 40, 0, 0),
                        (match_as(false), 9, 40, 40),
                        (AlignedOp::Insertion, 2, 49, 49),
                        (match_as(true), 9, 51, 49),
                        (AlignedOp::Deletion, 3, 60, 58),
                        (match_as(true), 40, 60, 61),
                    ];
                    runs.map(|(op, length, offset, distance)| {
                        let mut read_start = [None; 2];
                        if op != AlignedOp::Deletion {
                            read_start[index] = Some(first(role, offset));
                        }
                        AlignedInterval {
                            op,
                            length,
                            read_start,
                            reference_start: start + distance,
                        }
                    })
                };
                let [r1, r2] = crate::input::ReadRole::ALL;
                let mut record = unmapped(0);
                (record.r1, record.r2) = (read(&bases(100), 0), Some(read(&bases(100), 0)));
                record.physical = PhysicalFragmentFacts {
                    resolution: PhysicalResolution::ReferenceSupported,
                    fragment_length: Some(300),
                };
                record.search_limited = true;
                record.mapq = 37;
                record.sources = vec![AlignedSource {
                    orientation,
                    chemistry,
                    state_dependent: true,
                    ..source([mate(r1, 100), mate(r2, 350)].concat())
                }];
                records.push(record);
            }
        }

        // Overlapping mates, clipped ends and coordinates that go back.
        let mut overlap = unmapped(0);
        (overlap.r1, overlap.r2) = (read(&bases(80), 7), Some(read(&bases(60), 3)));
        overlap.physical = PhysicalFragmentFacts {
            resolution: PhysicalResolution::DirectOverlap,
            fragment_length: Some(100),
        };
        overlap.sources = vec![source(vec![
            matched(38, Some(5), None, 1000),
            matched(30, Some(43), Some(56), 1038),
            matched(20, None, Some(26), 1068),
            matched(3, None, Some(5), 900),
        ])];
        records.push(overlap);

        // A chimera of more sources than the flags can count, on every rule.
        for count in [2, 3, 5] {
            let mut chimera = unmapped(0);
            chimera.r1 = read(&bases(150), 0);
            chimera.equal_best_distinct_identity = true;
            chimera.sources = (0..count)
                .map(|i| {
                    let start = 3500 - 700 * u64::from(i);
                    let mut source = source(vec![matched(30, Some(30 * i), None, start)]);
                    source.contig_id = u64::from(i % 2);
                    source.mapq = [0, 60, 19][i as usize % 3];
                    source.tied = i % 2 == 0;
                    source.has_shared_coordinates = i > 0;
                    source.acceptance = match i {
                        0 => None,
                        1 => Some(BaseAcceptance::Unrivaled),
                        2 => Some(BaseAcceptance::Shared(vec![start..start + 4])),
                        _ => Some(BaseAcceptance::Shared(vec![
                            start + 20..start + 30,
                            start..start + 5,
                            start + 5..start + 6,
                        ])),
                    };
                    source
                })
                .collect();
            records.push(chimera);
        }

        let mut long = unmapped(0);
        long.qname = vec![b'x'; 254];
        long.r1 = read(&bases(3000), 0);
        long.physical.fragment_length = Some(u64::MAX);
        long.sources = vec![source(vec![matched(3000, Some(0), None, 1)])];
        records.push(long);

        for (ordinal, record) in (0..).zip(&mut records) {
            record.ordinal = ordinal;
            if !paired {
                record.r2 = None;
                record.physical.resolution = PhysicalResolution::SingleEnd;
                for source in &mut record.sources {
                    source.intervals.retain_mut(|interval| {
                        interval.read_start[1] = None;
                        interval.read_start[0].is_some()
                    });
                }
            }
            record.validate().unwrap();
        }
        records
    }

    struct Fixture {
        temp: tempfile::TempDir,
        reference: CanonicalReference,
    }

    impl Fixture {
        fn new() -> Self {
            let temp = tempfile::tempdir().unwrap();
            let fasta = temp.path().join("reference.fa");
            let prepared = temp.path().join("reference");
            let contig = "ACGT".repeat(CONTIG / 4);
            std::fs::write(&fasta, format!(">chr1\n{contig}\n>chr2\n{contig}\n")).unwrap();
            crate::reference::test_support::prepare_reference_base(&fasta, &prepared).unwrap();
            let reference = CanonicalReference::open(&prepared).unwrap();
            Self { temp, reference }
        }

        fn catalog(&self, paired: bool) -> RunSemanticCatalog {
            let library = LibraryMetadata::new(paired, FragmentEndIntervals::default());
            RunSemanticCatalog::new(self.reference.reference_id(), AnalysisMode::Meth, library)
                .unwrap()
        }

        fn metadata(&self, paired: bool, memory: &Capacity) -> ArtifactMetadata {
            ArtifactMetadata::new(&self.catalog(paired), &self.reference, memory).unwrap()
        }

        fn path(&self, name: &str) -> std::path::PathBuf {
            self.temp.path().join(format!("{name}.{EXTENSION}"))
        }

        fn write(
            &self,
            name: &str,
            records: &[FragmentRecord],
            target: usize,
            memory: &Capacity,
        ) -> Result<MappingSummary> {
            let metadata = self.metadata(records[0].r2.is_some(), memory);
            let mut writer = ArtifactWriter::create(&self.path(name), &metadata, target, memory)?;
            drop(metadata);
            for record in records {
                writer.push(record)?;
            }
            writer.complete()
        }

        fn read(&self, name: &str, memory: &Capacity) -> Result<Vec<FragmentRecord>> {
            let mut reader = ArtifactReader::open(&self.path(name), &self.reference, memory)?;
            let mut records = Vec::new();
            while let Some(record) = reader.next_record()? {
                records.push(record.record);
            }
            Ok(records)
        }
    }

    fn encode(records: &[FragmentRecord]) -> Columns {
        let memory = Capacity::new(64 << 20).unwrap();
        let mut encoded = Columns::default();
        let mut staged = Columns::default();
        for record in records {
            let before = encoded.len();
            let lengths = staged.stage(record, &memory, encoded.capacity()).unwrap();
            encoded
                .append(record, &staged, lengths, &memory, staged.capacity())
                .unwrap();
            assert_eq!(encoded.len() - before, lengths.iter().sum::<usize>());
        }
        assert!(memory.limit_bytes() >= encoded.capacity());
        encoded
    }

    /// The columns of one block without compression.
    fn stored(records: &[FragmentRecord]) -> StoredBlock {
        let encoded = encode(records);
        let ends = encoded.ends();
        StoredBlock {
            count: records.len() as u32,
            first: records[0].ordinal,
            lengths: ends.map(|length| [length; 2]),
            payload: encoded.iter().collect::<Vec<_>>().concat(),
        }
    }

    fn decode_all(
        block: &StoredBlock,
        metadata: &ArtifactMetadata,
        memory: &Capacity,
    ) -> Result<Vec<FragmentRecord>> {
        let mut decoded = block.decode(memory, 0)?;
        let mut records = Vec::new();
        while let Some(record) = decoded.next(metadata, memory, 0)? {
            assert!(block.payload.len() + record.owned_heap_bytes() <= memory.limit_bytes());
            records.push(record.record);
        }
        Ok(records)
    }

    #[test]
    fn overflow_is_rejected_before_allocation() {
        let memory = Capacity::new(1 << 20).unwrap();
        assert!(matches!(
            buffer(&memory, usize::MAX, 1),
            Err(ArtifactError::Invalid(_))
        ));
        assert!(matches!(
            buffer(&memory, 1 << 20, 1),
            Err(ArtifactError::Resource(_))
        ));
    }

    #[test]
    fn block_codec_contexts_fit_the_one_shot_bounds() {
        assert_eq!(zstd_safe::version_number(), 10600);
        // Exercise fresh contexts on both sides of the parameter tiers and
        // recheck after each reuse, including a smaller final column.
        for size in [0, 1, 512, MAX_BLOCK].into_iter().chain(
            [16, 32, 64, 128, 256, 512, 1024, 2048]
                .into_iter()
                .flat_map(|kib| (kib * 1024 - 1)..=(kib * 1024 + 1)),
        ) {
            let mut raw = vec![b'A'; size];
            let mut output = vec![0; zstd_safe::compress_bound(size)];
            let mut decoded = vec![0; size];
            let mut writer = zstd_safe::CCtx::create();
            let mut reader = zstd_safe::DCtx::create();
            let write_limit = compression_workspace(size);
            let read_limit = DECOMPRESSION_WORKSPACE;
            assert!(writer.sizeof() <= write_limit);
            assert!(reader.sizeof() <= read_limit);
            for (step, len) in [size / 512, size, size / 100, size, size / 3]
                .into_iter()
                .enumerate()
            {
                if step == 2 {
                    let mut state = 17u32;
                    for byte in &mut raw {
                        state ^= state << 13;
                        state ^= state >> 17;
                        state ^= state << 5;
                        *byte = state as u8;
                    }
                }
                let n = writer
                    .compress(output.as_mut_slice(), &raw[..len], COMPRESSION_LEVEL)
                    .unwrap();
                assert_eq!(
                    reader
                        .decompress(&mut decoded[..len], &output[..n])
                        .unwrap(),
                    len
                );
                assert!(decoded[..len] == raw[..len]);
                assert!(writer.sizeof() <= write_limit, "size={size}, len={len}");
                assert!(reader.sizeof() <= read_limit, "size={size}, len={len}");
            }
        }
    }

    #[test]
    fn a_compressed_column_is_exactly_one_frame_of_the_declared_size() {
        let raw = [b'A'; 100];
        let mut frame = vec![0; zstd_safe::compress_bound(raw.len())];
        let n = zstd_safe::compress(frame.as_mut_slice(), &raw, COMPRESSION_LEVEL).unwrap();
        frame.truncate(n);
        let decode = |frame: &[u8], length| {
            let mut output = vec![0; length];
            decode_column(&mut zstd_safe::DCtx::create(), frame, &mut output).map(|()| output)
        };
        assert_eq!(decode(&frame, 100).unwrap(), raw);
        assert_eq!(decode(&raw, 100).unwrap(), raw, "stored as it is");
        assert!(decode(&frame[..n - 1], 100).is_err());
        assert!(decode(&frame, 99).is_err());
        assert!(decode(&frame, 101).is_err());
        assert!(decode(&[&frame[..], &frame].concat(), 200).is_err());
    }

    #[test]
    fn physical_resolutions_use_the_v9_flag_bytes() {
        use PhysicalResolution::*;
        let records = [
            Unresolved,
            SingleEnd,
            DirectOverlap,
            AdapterSupported,
            ReferenceSupported,
        ]
        .into_iter()
        .enumerate()
        .map(|(i, resolution)| {
            let mut record = unmapped(i as u64);
            record.physical.resolution = resolution;
            record
        })
        .collect::<Vec<_>>();
        let mut block = stored(&records);
        // Quality, sequence, exceptions, names and lengths precede RecordFlags.
        let start = block.lengths[..5]
            .iter()
            .map(|l| l[1] as usize)
            .sum::<usize>();
        assert_eq!(&block.payload[start..start + 5], &[0, 1, 2, 3, 4]);
        let memory = Capacity::new(1 << 20).unwrap();
        let metadata = Fixture::new().metadata(true, &memory);
        assert_eq!(decode_all(&block, &metadata, &memory).unwrap(), records);
        for reserved in 5..=7 {
            block.payload[start] = reserved;
            assert!(matches!(
                decode_all(&block, &metadata, &memory),
                Err(ArtifactError::Invalid(_))
            ));
        }
    }

    #[test]
    fn sparse_exceptions_fit_the_decoded_block_limit() {
        let fixture = Fixture::new();
        let memory = Capacity::new(64 << 20).unwrap();
        let mut record = unmapped(0);
        // Charging three exception bytes per base would exceed MAX_BLOCK.
        let length = MAX_BLOCK / 4;
        record.r1 = RawTemplateRead {
            sequence: vec![b'A'; length],
            quality: vec![b'I'; length],
            template_end: length as u64,
        };
        record.r1.sequence[length / 2] = b'N';
        let records = [record];
        fixture.write("sparse", &records, 512, &memory).unwrap();
        assert_eq!(fixture.read("sparse", &memory).unwrap(), records);
    }

    #[test]
    fn paired_match_preserves_v9_column_bytes() {
        let block = stored(&[mapped(0)]);
        assert_eq!(
            block.lengths.map(|[_, decoded]| decoded),
            [8, 2, 0, 6, 5, 1, 0, 2, 1, 1, 0, 1, 1, 0, 1]
        );
        assert_eq!(
            block.payload,
            [
                33, 40, 47, 54, 33, 40, 47, 54, 0xe4, 0x1b, b'r', b'e', b'a', b'd', b'-', b'0', 6,
                8, 0, 8, 0, 0x40, 60, 60, 0x40, 0, 0xbc, 4, 0,
            ]
        );
    }

    #[test]
    fn records_round_trip_without_loss() {
        let fixture = Fixture::new();
        let memory = Capacity::new(16 << 20).unwrap();
        for paired in [true, false] {
            let records = varied_records(paired);
            // One record in each block, a few, and all in one.
            for target in [1, 2000, 1 << 20] {
                let name = format!("{paired}-{target}");
                let summary = fixture.write(&name, &records, target, &memory).unwrap();
                assert_eq!(summary.fragments, records.len() as u64);
                assert_eq!(fixture.read(&name, &memory).unwrap(), records);
            }
        }
    }

    #[test]
    fn saved_source_veto_overrides_all_coordinate_support() {
        let fixture = Fixture::new();
        let memory = Capacity::new(16 << 20).unwrap();
        let shared = Some(BaseAcceptance::Shared(vec![1..2, 3..4]));
        let records: Vec<_> = [
            (true, None),
            (true, Some(BaseAcceptance::Unrivaled)),
            (true, shared.clone()),
            (false, shared),
        ]
        .into_iter()
        .enumerate()
        .map(|(i, (veto, acceptance))| {
            let mut record = mapped(i as u64);
            let source = &mut record.sources[0];
            source.chemistry = ChemistryComparison::C2T;
            source.state_dependent = veto;
            source.acceptance = acceptance;
            record
        })
        .collect();
        fixture.write("veto", &records, 2000, &memory).unwrap();
        let saved = fixture.read("veto", &memory).unwrap();
        assert_eq!(saved, records);
        for record in &saved[..3] {
            let source = &record.sources[0];
            assert_eq!(source.effective_acceptance(), None);
            assert!(!(0..4).any(|coord| source.accepts(coord)));
        }
        let partial = &saved[3].sources[0];
        assert_eq!(
            [0, 1, 2, 3].map(|coord| partial.accepts(coord)),
            [false, true, false, true]
        );
    }

    #[test]
    fn plain_bases_take_two_bits() {
        let size = |sequence: &[u8]| {
            let mut record = unmapped(0);
            record.r1 = read(sequence, 0);
            encode(&[record]).len()
        };
        let plain = size(&[b'A'; 1000]);
        assert_eq!(size(&[b'A'; 1400]) - plain, 400 + 100);
        // A run of N costs a few bytes, not a byte for each base.
        assert!(size(&[&[b'A'; 500][..], &[b'N'; 500]].concat()) - plain <= 6);
    }

    #[test]
    fn rejected_header_does_not_create_the_artifact_or_parent() {
        let fixture = Fixture::new();
        let memory = Capacity::new(1024 * 1024).unwrap();
        let mut metadata = fixture.metadata(true, &memory);

        let small = Capacity::new(IO_BUFFER_BYTES).unwrap();
        let path = fixture.path("small/mapping");
        assert!(matches!(
            ArtifactWriter::create(&path, &metadata, 512, &small),
            Err(ArtifactError::Resource(_))
        ));
        assert!(!path.parent().unwrap().exists());

        metadata.contigs[0].name = "x".repeat(MAX_HEADER);
        let path = fixture.path("oversized/mapping");
        let error = ArtifactWriter::create(&path, &metadata, 512, &memory)
            .err()
            .unwrap();
        assert_eq!(error.to_string(), "artifact header exceeds size limit");
        assert!(!path.parent().unwrap().exists());
    }

    #[test]
    fn admission_tracks_buffers_and_the_lifetime_of_returned_records() {
        let fixture = Fixture::new();
        let mut expected = unmapped(0);
        expected.r1 = read(&vec![b'A'; 64 * 1024], 0);
        let block = stored(std::slice::from_ref(&expected));
        let block_bytes = block.payload.len();
        let memory = Capacity::new(8 << 20).unwrap();
        fixture
            .write("one", std::slice::from_ref(&expected), 512, &memory)
            .unwrap();

        let open = |memory: &Capacity| {
            ArtifactReader::open(&fixture.path("one"), &fixture.reference, memory)
        };
        let mut reader = open(&memory).unwrap();
        let retained = reader.metadata_bytes;
        let record = reader.next_record().unwrap().unwrap();
        drop(reader);
        assert_eq!(*record, expected);
        assert!(record.owned_heap_bytes() > 2 * 64 * 1024);
        let header_budget = Capacity::new(IO_BUFFER_BYTES).unwrap();
        assert!(matches!(
            open(&header_budget),
            Err(ArtifactError::Resource(_))
        ));
        // Not enough for the block, for the codec, and for the record.
        for more in [
            block_bytes - 1,
            block_bytes + DECOMPRESSION_WORKSPACE,
            block_bytes + 2 * 64 * 1024,
        ] {
            let budget = Capacity::new(retained + more).unwrap();
            let mut reader = open(&budget).unwrap();
            let error = reader.next_record().unwrap_err();
            assert!(matches!(error, ArtifactError::Resource(_)), "{error}");
            drop(reader);
        }

        let metadata = fixture.metadata(true, &memory);
        let mut writer =
            ArtifactWriter::create(&fixture.path("failed"), &metadata, 512, &memory).unwrap();
        writer.push(&expected).unwrap();
        // Leave one byte less than the codec and its output require.
        let (payload, workspace) = compression_layout(&writer.block);
        let required = IO_BUFFER_BYTES + writer.block.capacity() + payload + workspace;
        writer.memory = Capacity::new(required - 1).unwrap();
        assert!(matches!(writer.complete(), Err(ArtifactError::Resource(_))));
    }

    #[test]
    fn decoded_sources_share_one_record_budget() {
        let fixture = Fixture::new();
        let memory = Capacity::new(1 << 20).unwrap();
        let metadata = fixture.metadata(true, &memory);
        for count in 1..=3 {
            let mut record = mapped(0);
            record.sources = (0..count)
                .map(|i| source(vec![matched(1, Some(i), None, u64::from(i))]))
                .collect();
            record.sources[0].acceptance = Some(BaseAcceptance::Shared(vec![0..1]));
            let block = stored(std::slice::from_ref(&record));
            let restore = |limit| {
                block
                    .decode(&memory, 0)
                    .unwrap()
                    .next(&metadata, &Capacity::new(limit).unwrap(), 0)
            };
            let restored = restore(memory.limit_bytes()).unwrap().unwrap();
            assert_eq!(*restored, record);
            let required = block.payload.len() + restored.owned_heap_bytes();
            assert!(matches!(
                restore(required - 1),
                Err(ArtifactError::Resource(_))
            ));
            assert_eq!(*restore(required).unwrap().unwrap(), record);
        }
    }

    #[test]
    fn block_plan_checks_the_largest_header_and_rewinds() {
        let fixture = Fixture::new();
        // The second block is the largest. Each restored read fits in the
        // space freed by the compressed payload and decoder.
        let mut records: Vec<_> = (0..16).map(unmapped).collect();
        for (i, record) in records.iter_mut().enumerate() {
            let kib = if i < 7 { 33 } else { 32 };
            record.r1 = read(&vec![b'A'; kib << 10], 0);
        }
        let memory = Capacity::new(8 << 20).unwrap();
        fixture.write("plan", &records, 321 << 10, &memory).unwrap();
        let open = |limit| {
            ArtifactReader::open(
                &fixture.path("plan"),
                &fixture.reference,
                &Capacity::new(limit).unwrap(),
            )
            .unwrap()
        };
        let mut reader = open(800 << 10);
        let required = reader.plan_blocks(1).unwrap();
        assert!(required > 410 << 10);
        assert_eq!(reader.memory.limit_bytes(), required);
        for record in records {
            assert_eq!(*reader.next_record().unwrap().unwrap(), record);
        }
        assert!(reader.next_record().unwrap().is_none());
        assert_eq!(reader.finish().unwrap().fragments, 16);
        assert!(matches!(
            open(required + 4).plan_blocks(5),
            Err(ArtifactError::Resource(_))
        ));
        assert_eq!(open(required + 5).plan_blocks(5).unwrap(), required);
        assert_eq!(open(512 << 20).plan_blocks(1).unwrap(), 256 << 20);
    }

    #[test]
    fn planning_defers_a_damaged_later_header_to_the_ordered_read() {
        let fixture = Fixture::new();
        let memory = Capacity::new(1 << 20).unwrap();
        fixture
            .write("order", &[unmapped(0), unmapped(1)], 1, &memory)
            .unwrap();
        let path = fixture.path("order");
        let open = || ArtifactReader::open(&path, &fixture.reference, &memory).unwrap();
        let mut original = open();
        original.next_block().unwrap().unwrap();
        let second = original.input.stream_position().unwrap() as usize;
        drop(original);
        let mut bytes = std::fs::read(&path).unwrap();
        bytes[second + BLOCK_HEADER - 1] ^= 1;
        std::fs::write(&path, bytes).unwrap();
        let mut reader = open();
        reader.plan_blocks(1).unwrap();
        assert_eq!(*reader.next_record().unwrap().unwrap(), unmapped(0));
        assert_eq!(
            reader.next_record().unwrap_err().to_string(),
            "artifact block header checksum mismatch"
        );
    }

    #[cfg(unix)]
    #[test]
    fn nonseekable_input_keeps_the_first_block_and_leaves_downstream_space() {
        use std::os::{fd::OwnedFd, unix::net::UnixStream};
        let fixture = Fixture::new();
        let memory = Capacity::new(1 << 20).unwrap();
        fixture.write("pipe", &[unmapped(0)], 512, &memory).unwrap();
        let mut reader =
            ArtifactReader::open(&fixture.path("pipe"), &fixture.reference, &memory).unwrap();
        let mut body = Vec::new();
        reader.input.read_to_end(&mut body).unwrap();
        let (mut source, sink) = UnixStream::pair().unwrap();
        source.write_all(&body).unwrap();
        drop(source);
        reader.input = BufReader::with_capacity(IO_BUFFER_BYTES, File::from(OwnedFd::from(sink)));
        assert_eq!(reader.plan_blocks(4096).unwrap(), 1 << 19);
        assert_eq!(*reader.next_record().unwrap().unwrap(), unmapped(0));
        assert!(reader.next_record().unwrap().is_none());
        assert_eq!(reader.finish().unwrap().fragments, 1);
    }

    #[test]
    fn reader_checks_structural_totals_without_recomputing_producer_statistics() {
        let fixture = Fixture::new();
        let memory = Capacity::new(1024 * 1024).unwrap();
        let metadata = fixture.metadata(true, &memory);
        // The checksums are valid in each case. Only the saved summary differs.
        for (name, accepted) in [("producer", true), ("fragments", false), ("states", false)] {
            let path = fixture.path(name);
            let mut writer = ArtifactWriter::create(&path, &metadata, 512, &memory).unwrap();
            writer.push(&unmapped(0)).unwrap();
            writer.flush_block().unwrap(); // Corrupt only the trailer.
            match name {
                "producer" => writer.tally.counts.search_limited += 1,
                "fragments" => writer.tally.fragments += 1,
                _ => writer.tally.states.swap(0, 1),
            }
            let saved = writer.complete().unwrap();

            let mut reader = ArtifactReader::open(&path, &fixture.reference, &memory).unwrap();
            assert!(reader.next_record().unwrap().is_some());
            let end = reader.next_record();
            if accepted {
                assert!(end.unwrap().is_none());
                assert_eq!(reader.summary(), Some(&saved));
            } else {
                assert_eq!(end.unwrap_err().to_string(), "artifact summary mismatch");
            }
        }
    }

    #[test]
    fn exact_compression_capacity_matches_independent_frames() {
        let mut record = unmapped(0);
        record.r1 = read(&b"ACGT".repeat(48 * 1024), 0);
        let large = encode(&[record]);
        let small = encode(&varied_records(true));
        for block in [&large, &large, &small, &large] {
            let (payload, workspace) = compression_layout(block);
            let needed = payload + workspace + block.capacity();
            let mut lengths = ColumnLengths::default();
            let run = |limit, lengths: &mut ColumnLengths| {
                encode_block(
                    block,
                    lengths,
                    &Capacity::new(limit).unwrap(),
                    block.capacity(),
                )
            };
            assert!(matches!(
                run(needed - 1, &mut lengths),
                Err(ArtifactError::Resource(_))
            ));
            let actual = run(needed, &mut lengths).unwrap();
            let mut expected = Vec::new();
            for (column, [stored, decoded]) in block.iter().zip(lengths) {
                let mut frame = vec![0; zstd_safe::compress_bound(column.len())];
                let n =
                    zstd_safe::compress(frame.as_mut_slice(), column, COMPRESSION_LEVEL).unwrap();
                let bytes = if n < column.len() {
                    &frame[..n]
                } else {
                    column
                };
                assert_eq!((stored, decoded), (bytes.len() as u32, column.len() as u32));
                expected.extend_from_slice(bytes);
            }
            assert_eq!(actual, expected);
        }
    }

    #[test]
    fn capacity_does_not_change_block_boundaries_or_bytes() {
        let fixture = Fixture::new();
        let records: Vec<_> = (0..17).map(unmapped).collect();
        let target = encode(&records[..3]).len() + 5;
        let memory = Capacity::new(8 << 20).unwrap();
        let expected = fixture.write("direct", &records, target, &memory).unwrap();
        assert_eq!((expected.fragments, expected.states), (17, [0, 17]));
        let tight = Capacity::new(compression_workspace(target) + 64 * 1024).unwrap();
        fixture.write("tight", &records, target, &tight).unwrap();
        let bytes = |name| std::fs::read(fixture.path(name)).unwrap();
        assert_eq!(bytes("direct"), bytes("tight"));
        let mut reader =
            ArtifactReader::open(&fixture.path("direct"), &fixture.reference, &memory).unwrap();
        for group in records.chunks(3) {
            let block = reader.next_block().unwrap().unwrap();
            assert_eq!(block.count as usize, group.len());
            assert_eq!(block.first, group[0].ordinal);
            assert_eq!(block.lengths.map(|v| v[1]), encode(group).ends());
        }
        assert!(reader.next_block().unwrap().is_none());
    }

    #[test]
    fn direct_columns_share_the_writer_limit_without_a_second_copy() {
        let fixture = Fixture::new();
        let mut record = unmapped(0);
        record.r1 = read(&vec![b'A'; 256 * 1024], 0);
        record.r1.sequence[128 * 1024] = b'N';
        let bytes = encode(std::slice::from_ref(&record)).len();
        let memory = Capacity::new(IO_BUFFER_BYTES + bytes - 1).unwrap();
        let metadata = fixture.metadata(true, &memory);
        let mut writer =
            ArtifactWriter::create(&fixture.path("record"), &metadata, 1 << 20, &memory).unwrap();
        assert!(matches!(
            writer.push(&record),
            Err(ArtifactError::Resource(_))
        ));
        assert_eq!(writer.block.len(), 0);
        assert_eq!(writer.tally.fragments, 0);

        // The same record fits without staging a second copy of its bases.
        let tight = Capacity::new(2 * bytes - 1).unwrap();
        let mut writer =
            ArtifactWriter::create(&fixture.path("direct"), &metadata, 1 << 20, &tight).unwrap();
        writer.push(&record).unwrap();
        assert_eq!(writer.block.len(), bytes);
        // Compression also needs a payload and a workspace.
        assert!(matches!(writer.complete(), Err(ArtifactError::Resource(_))));
    }

    #[test]
    fn records_must_follow_each_other() {
        let fixture = Fixture::new();
        let memory = Capacity::new(8 << 20).unwrap();
        let error = fixture
            .write("gap", &[unmapped(0), unmapped(2)], 512, &memory)
            .unwrap_err();
        assert!(error.to_string().contains("contiguous"));
    }

    #[test]
    fn reader_rejects_development_artifact_identifiers() {
        let fixture = Fixture::new();
        let memory = Capacity::new(1024 * 1024).unwrap();
        for magic in [b"CITLFRG1", b"CITLFRG2"] {
            let path = fixture.path(std::str::from_utf8(magic).unwrap());
            std::fs::write(&path, magic).unwrap();
            let error = ArtifactReader::open(&path, &fixture.reference, &memory)
                .err()
                .unwrap();
            assert_eq!(error.to_string(), "invalid FragmentRecord artifact magic");
        }
    }

    #[test]
    fn another_format_version_requires_remapping() {
        let fixture = Fixture::new();
        let memory = Capacity::new(1024 * 1024).unwrap();
        let previous = FORMAT_VERSION - 1;
        let header = postcard::to_allocvec(&previous).unwrap();
        let mut bytes = MAGIC.to_vec();
        bytes.extend((header.len() as u32).to_le_bytes());
        bytes.extend(header);
        let path = fixture.path("older");
        std::fs::write(&path, bytes).unwrap();
        let error = ArtifactReader::open(&path, &fixture.reference, &memory)
            .err()
            .unwrap()
            .to_string();
        assert!(error.contains(&format!(
            "uses format {previous}, but this CITLALI reads format {FORMAT_VERSION}"
        )));
        assert!(error.contains("map the FASTQs again"));
    }

    /// Checksums are recomputed, so that only the columns themselves are wrong.
    #[test]
    fn damaged_columns_give_errors_within_the_budget() {
        let fixture = Fixture::new();
        for paired in [true, false] {
            let memory = Capacity::new(16 << 20).unwrap();
            let metadata = fixture.metadata(paired, &memory);
            // The long record would only slow this down.
            let mut records = varied_records(paired);
            records.pop();
            let block = stored(&records);
            assert_eq!(decode_all(&block, &metadata, &memory).unwrap(), records);

            // Little more than the intact block needs.
            let decoder = 2 * block.payload.len() + DECOMPRESSION_WORKSPACE;
            let budget = Capacity::new(decoder + 16 * 1024).unwrap();
            assert!(decode_all(&block, &metadata, &budget).is_ok());

            let mut rejected = 0;
            let mut damaged = StoredBlock {
                payload: block.payload.clone(),
                ..block
            };
            let mut check = |damaged: &StoredBlock| {
                rejected += usize::from(decode_all(damaged, &metadata, &budget).is_err());
            };
            for position in 0..damaged.payload.len() {
                let byte = damaged.payload[position];
                for value in [0, 0x7f, 0xff, byte ^ 1, byte ^ 0x80, byte ^ 0x40] {
                    damaged.payload[position] = value;
                    check(&damaged);
                }
                damaged.payload[position] = byte;
            }
            // Columns that end too early or too late.
            for column in 1..COLUMNS {
                let lengths = damaged.lengths;
                for moved in [1, 2, 9] {
                    for (from, to) in [(column - 1, column), (column, column - 1)] {
                        if lengths[from][0] < moved {
                            continue;
                        }
                        damaged.lengths[from] = [lengths[from][0] - moved; 2];
                        damaged.lengths[to] = [lengths[to][0] + moved; 2];
                        check(&damaged);
                        damaged.lengths = lengths;
                    }
                }
            }
            for count in [1, damaged.count - 1, damaged.count + 1, u32::MAX] {
                let block = StoredBlock {
                    count,
                    payload: damaged.payload.clone(),
                    ..damaged
                };
                assert!(decode_all(&block, &metadata, &budget).is_err());
            }
            assert!(rejected > 1000, "{rejected}");
        }
    }

    #[test]
    fn damaged_files_give_errors() {
        let fixture = Fixture::new();
        let memory = Capacity::new(1024 * 1024).unwrap();
        let records: Vec<_> = (0..40).map(mapped).collect();
        fixture.write("good", &records, 1024, &memory).unwrap();
        let good = std::fs::read(fixture.path("good")).unwrap();
        let read = |bytes: &[u8]| {
            std::fs::write(fixture.path("bad"), bytes).unwrap();
            fixture.read("bad", &memory)
        };
        assert_eq!(read(&good).unwrap(), records);
        for position in 0..good.len() {
            let mut bytes = good.clone();
            bytes[position] ^= 0x10;
            assert!(read(&bytes).is_err(), "byte {position}");
            assert!(read(&good[..position]).is_err(), "length {position}");
        }
        assert!(read(&[&good[..], b"x"].concat()).is_err());

        // Valid checksums do not make impossible lengths valid.
        let field = |at: usize| u32::from_le_bytes(good[at..at + 4].try_into().unwrap());
        let block = 8 + 4 + field(8) as usize + 4;
        assert_eq!(&good[block..block + 4], BLOCK);
        let with_field = |at: usize, value: u32| {
            let mut bytes = good.clone();
            bytes[block + at..block + at + 4].copy_from_slice(&value.to_le_bytes());
            let end = block + BLOCK_HEADER - 4;
            let crc = crc32fast::hash(&bytes[block..end]);
            bytes[end..end + 4].copy_from_slice(&crc.to_le_bytes());
            read(&bytes).unwrap_err().to_string()
        };
        let compressed = (0..COLUMNS)
            .map(|column| 16 + 8 * column)
            .find(|&at| field(block + at) < field(block + at + 4))
            .expect("some column is compressed");
        let decoded = field(block + compressed + 4);
        for (at, value, message) in [
            (4, 0, "bounds"),
            (4, u32::MAX, "another number of records"),
            (8, 1, "bounds"),
            (compressed, decoded + 1, "bounds"),
            (compressed + 4, decoded + 1, "compression length mismatch"),
            (compressed + 4, u32::MAX, "bounds"),
            // The largest block does not fit in this budget.
            (compressed + 4, 60 << 20, "memory"),
        ] {
            let error = with_field(at, value);
            assert!(error.contains(message), "{at} {value}: {error}");
        }
    }

    #[test]
    fn bytes_that_no_read_has_are_rejected() {
        let fixture = Fixture::new();
        let memory = Capacity::new(16 << 20).unwrap();
        let metadata = fixture.metadata(true, &memory);
        let decode = |record: &FragmentRecord| {
            decode_all(&stored(std::slice::from_ref(record)), &metadata, &memory)
        };
        for bad in [0_u8, 32, 127, 255] {
            for mate in 0..2 {
                let mut record = mapped(0);
                let read = [&mut record.r1, record.r2.as_mut().unwrap()];
                read.into_iter().nth(mate).unwrap().quality[3] = bad;
                assert!(record.validate_bases().is_err());
                let error = decode(&record).unwrap_err().to_string();
                assert!(error.contains("Phred+33"), "{error}");
            }
        }
        for bad in [0_u8, b'X', b'U', b'!', b'E'] {
            let mut record = mapped(0);
            record.r1.sequence[2] = bad;
            assert!(record.validate_bases().is_err());
            let error = decode(&record).unwrap_err().to_string();
            assert!(error.contains("IUPAC"), "{error}");
        }
    }

    #[test]
    fn records_with_an_impossible_structure_are_rejected() {
        let fixture = Fixture::new();
        let memory = Capacity::new(16 << 20).unwrap();
        let metadata = fixture.metadata(true, &memory);
        let check = |message: &str, edit: &dyn Fn(&mut FragmentRecord)| {
            let mut record = mapped(0);
            edit(&mut record);
            // Encoded without a check, as a damaged file would hold it.
            let block = stored(std::slice::from_ref(&record));
            let error = decode_all(&block, &metadata, &memory)
                .unwrap_err()
                .to_string();
            assert!(error.contains(message), "{message}: {error}");
        };
        check("read name", &|r| r.qname.clear());
        check("read name", &|r| r.qname.resize(255, b'x'));
        check("without a placement tie", &|r| r.sources[0].tied = true);
        check("unmapped fragment has a placement tie", &|r| {
            r.sources.clear();
            r.equal_best_distinct_identity = true;
        });
        check("no aligned base", &|r| {
            r.sources[0].intervals[0].op = AlignedOp::Insertion;
        });
        check("invalid shared reference range", &|r| {
            r.sources[0].acceptance = Some(BaseAcceptance::Shared(Vec::new()));
        });
        check("invalid shared reference range", &|r| {
            r.sources[0].acceptance = Some(BaseAcceptance::Shared(vec![3..3]));
        });
        check("invalid aligned interval", &|r| {
            r.sources[0].intervals[0].length = 0;
        });
        for op in [AlignedOp::Insertion, AlignedOp::Match { certain: true }] {
            check("conflicts with its operation", &|r| {
                r.sources[0].intervals.push(AlignedInterval {
                    op,
                    ..matched(1, None, None, 4)
                });
            });
        }
        check("conflicts with its operation", &|r| {
            r.sources[0].intervals[0].length = 3;
            r.sources[0].intervals.push(AlignedInterval {
                op: AlignedOp::Deletion,
                ..matched(1, Some(3), None, 3)
            });
        });
        for read_start in [
            [Some(1), Some(3)],
            [Some(0), Some(2)],
            [Some(0), Some(4)],
            [Some(u32::MAX), None],
        ] {
            check("exceeds the template bases", &|r| {
                r.sources[0].intervals[0].read_start = read_start;
            });
        }
        // The bases after the template belong to no source.
        check("exceeds the template bases", &|r| r.r1.template_end = 3);
        check("unknown contig ID", &|r| r.sources[0].contig_id = 2);
        check("unknown contig ID", &|r| r.sources[0].contig_id = u64::MAX);
        check("exceeds contig length", &|r| {
            r.sources[0].intervals[0].reference_start = CONTIG as u64 - 3;
        });

        // The last bases of a contig are valid.
        let mut end = mapped(0);
        end.sources[0].intervals[0].reference_start = CONTIG as u64 - 4;
        let block = stored(std::slice::from_ref(&end));
        assert_eq!(decode_all(&block, &metadata, &memory).unwrap(), [end]);

        // The writer also looks for bases that are aligned twice.
        let mut twice = mapped(0);
        twice
            .sources
            .push(source(vec![matched(1, Some(3), None, 9)]));
        twice.validate().unwrap();
        let error = fixture.write("twice", &[twice], 512, &memory).unwrap_err();
        assert!(error.to_string().contains("aligned twice"));

        // A single-end record does not fit a paired library.
        let single = FragmentRecord {
            r2: None,
            sources: Vec::new(),
            ..mapped(0)
        };
        let mut writer =
            ArtifactWriter::create(&fixture.path("layout"), &metadata, 512, &memory).unwrap();
        let error = writer.push(&single).unwrap_err().to_string();
        assert!(error.contains("library layout"), "{error}");
    }
}
