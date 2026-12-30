//! Durable, sequential FragmentRecord artifact (".citlali-fragments").
//!
//! A header names the run and the reference. Blocks of records follow, stored by
//! column with one Zstandard frame for each, and then a trailer with the totals.
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::Path;
use std::sync::Arc;

use serde::{Deserialize, Serialize};

use crate::fragment_record::{
    CapturedFragmentRecord, FragmentRecord, MappingSummary, RunSemanticCatalog,
};
use crate::reference::CanonicalReference;
use crate::runtime::memory::{vec_bytes, MemoryAccount, MemoryBudget, MemoryCredit, MemoryError};

mod columns;
use columns::{ColumnReader, Columns, COLUMNS};

const IO_BUFFER_BYTES: usize = 8 * 1024;

fn wire_size<T: Serialize>(value: &T) -> Result<usize> {
    postcard::serialize_with_flavor(value, postcard::ser_flavors::Size::default()).map_err(err)
}

fn grow_buffer(
    buffer: &mut Vec<u8>,
    length: usize,
    account: &mut MemoryAccount,
    other: usize,
) -> Result<()> {
    let capacity = buffer.capacity().max(length);
    account
        .ensure(
            other
                .checked_add(capacity)
                .ok_or("artifact buffer allocation overflow")?,
        )
        .map_err(ArtifactError::Resource)?;
    if length > buffer.capacity() {
        buffer
            .try_reserve_exact(length.saturating_sub(buffer.len()))
            .map_err(err)?;
        account
            .ensure(
                other
                    .checked_add(buffer.capacity())
                    .ok_or("artifact buffer allocation overflow")?,
            )
            .map_err(ArtifactError::Resource)?;
    }
    buffer.resize(length, 0);
    Ok(())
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

fn checked_workspace(bytes: usize) -> Result<usize> {
    // SAFETY: ZSTD_isError only inspects the scalar return code.
    if unsafe { zstd_safe::zstd_sys::ZSTD_isError(bytes) } != 0 {
        return Err(err(zstd_safe::get_error_name(bytes)));
    }
    Ok(bytes)
}

fn compression_workspace(input_bytes: usize) -> Result<usize> {
    // SAFETY: These upstream size queries take scalar parameters by value only.
    // The estimate covers one-shot compression with a known source size and no dictionary.
    unsafe {
        let params = zstd_safe::zstd_sys::ZSTD_getCParams(COMPRESSION_LEVEL, input_bytes as u64, 0);
        checked_workspace(zstd_safe::zstd_sys::ZSTD_estimateCCtxSize_usingCParams(
            params,
        ))
    }
}

fn decompression_workspace() -> Result<usize> {
    // SAFETY: No inputs or pointers. One-shot decompression uses our output as its
    // history window, not a streaming buffer sized from the incoming frame.
    checked_workspace(unsafe { zstd_safe::zstd_sys::ZSTD_estimateDCtxSize() })
}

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
    _memory: Option<MemoryCredit>,
}
impl ArtifactMetadata {
    pub fn new(
        catalog: &RunSemanticCatalog,
        reference: &CanonicalReference,
        memory: &MemoryBudget,
    ) -> Result<Self> {
        if catalog.reference_identity() != reference.reference_id() {
            return Err(err("reference identity differs from catalog"));
        }
        let contigs = reference
            .contigs()
            .iter()
            .try_fold(0usize, |bytes, contig| {
                bytes
                    .checked_add(std::mem::size_of::<ArtifactContig>())
                    .and_then(|v| v.checked_add(contig.name.len()))
                    .ok_or("artifact metadata allocation overflow")
            })?;
        let _memory = memory
            .reserve_now(
                catalog
                    .owned_bytes()
                    .checked_add(contigs)
                    .ok_or("artifact metadata allocation overflow")?,
            )
            .map_err(ArtifactError::Resource)?;
        Ok(Self {
            catalog: catalog.clone(),
            contigs: artifact_contigs(reference),
            _memory: Some(_memory),
        })
    }
    fn owned_bytes(&self) -> usize {
        self.catalog
            .owned_bytes()
            .saturating_add(
                self.contigs
                    .capacity()
                    .saturating_mul(std::mem::size_of::<ArtifactContig>()),
            )
            .saturating_add(
                self.contigs
                    .iter()
                    .map(|c| c.name.capacity())
                    .sum::<usize>(),
            )
    }

    /// Read a header of this format version. The contigs are compared with those
    /// of the reference one by one, so only the catalog is copied.
    fn decode(
        header: &[u8],
        reference: &CanonicalReference,
        account: &mut MemoryAccount,
        other: usize,
    ) -> Result<Self> {
        let mismatch = || err("FragmentRecord artifact reference mismatch");
        let (_, rest) = postcard::take_from_bytes::<u32>(header).map_err(err)?;
        let (json, rest) = postcard::take_from_bytes::<&[u8]>(rest).map_err(err)?;
        let (count, mut rest) = postcard::take_from_bytes::<u64>(rest).map_err(err)?;
        if count != reference.contigs().len() as u64 {
            return Err(mismatch());
        }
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
            rest = next;
        }
        if !rest.is_empty() {
            return Err(err("trailing artifact header bytes"));
        }
        let names: usize = reference.contigs().iter().map(|c| c.name.len()).sum();
        let contigs = names + size_of_val(reference.contigs());
        account
            .ensure(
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
            _memory: None,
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

fn codec_buffer(
    memory: &MemoryBudget,
    length: usize,
    workspace: usize,
) -> Result<(Vec<u8>, MemoryAccount)> {
    let mut account = MemoryAccount::new(memory, 0);
    let mut bytes = Vec::new();
    grow_buffer(&mut bytes, length, &mut account, workspace)?;
    Ok((bytes, account))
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

/// Encoded records, with the ends of each one in the columns.
#[derive(Default)]
pub(crate) struct EncodedRecords {
    columns: Columns,
    ends: Vec<[u32; COLUMNS]>,
}

impl EncodedRecords {
    pub(crate) fn capacity(&self) -> usize {
        self.columns.capacity() + vec_bytes(&self.ends)
    }

    /// The caller has checked the structure of the record.
    pub(crate) fn push(
        &mut self,
        record: &FragmentRecord<impl std::ops::Deref<Target = [u8]>>,
        account: &mut MemoryAccount,
        other: usize,
    ) -> Result<()> {
        if self.ends.len() == self.ends.capacity() {
            let more = self.ends.len().max(1);
            let bytes = (self.capacity().saturating_add(other))
                .saturating_add(more.saturating_mul(size_of::<[u32; COLUMNS]>()));
            account
                .ensure_at_least(bytes)
                .map_err(ArtifactError::Resource)?;
            self.ends.try_reserve_exact(more).map_err(err)?;
        }
        let other = other.saturating_add(vec_bytes(&self.ends));
        self.columns.push(record, account, other)?;
        self.ends.push(self.columns.ends());
        Ok(())
    }

    fn clear(&mut self) {
        self.columns.clear();
        self.ends.clear();
    }
}

fn encoded_size(ends: &[u32; COLUMNS]) -> usize {
    ends.iter().map(|&end| end as usize).sum()
}

/// Separate credit keeps the codec's high-water mark independent of column
/// growth. One context serves each disjoint part of the payload.
struct BlockEncoder {
    payload: Vec<u8>,
    main: Option<zstd_safe::CCtx<'static>>,
    helper: Option<zstd_safe::CCtx<'static>>,
    account: MemoryAccount,
}

impl BlockEncoder {
    fn new(memory: &MemoryBudget) -> Self {
        Self {
            payload: Vec::new(),
            main: None,
            helper: None,
            account: MemoryAccount::new(memory, 0),
        }
    }

    fn prepare(&mut self, bytes: usize, largest: usize, other: Option<usize>) -> Result<()> {
        let workspace = |ctx: &Option<zstd_safe::CCtx<'_>>, size| {
            compression_workspace(size)
                .map(|bytes| bytes.max(ctx.as_ref().map_or(0, zstd_safe::CCtx::sizeof)))
        };
        let mut reserved = workspace(&self.main, largest)?;
        if let Some(other) = other {
            reserved = reserved
                .checked_add(workspace(&self.helper, other)?)
                .ok_or("artifact compression workspace overflow")?;
        } else {
            self.helper = None;
        }
        grow_buffer(&mut self.payload, bytes, &mut self.account, reserved)?;
        self.main.get_or_insert_with(zstd_safe::CCtx::create);
        if other.is_some() {
            self.helper.get_or_insert_with(zstd_safe::CCtx::create);
        }
        Ok(())
    }

    fn encode(
        &mut self,
        block: &Columns,
        parallel: bool,
        lengths: &mut ColumnLengths,
    ) -> Result<&[u8]> {
        const STACK: usize = 1024 * 1024;
        let mut iter = block.iter();
        let columns: [_; COLUMNS] = std::array::from_fn(|_| iter.next().unwrap());
        let decoded = block.len();
        let first = columns[0].len();
        let other = columns[1..].iter().map(|c| c.len()).max().unwrap_or(0);
        let slack = |size| zstd_safe::compress_bound(size) - size;
        // `compress_bound(n) - n` is slightly non-monotonic at 2048k + 1.
        let other_slack = columns[1..]
            .iter()
            .map(|c| slack(c.len()))
            .max()
            .unwrap_or(0);
        // The first column holds the qualities of both mates. It typically
        // takes longer to compress than all remaining columns combined.
        if parallel
            && first >= 64 * 1024
            && other >= 32 * 1024
            && let Ok(_stack) = self.account.budget.reserve_now(STACK)
            && match self.prepare(
                decoded
                    .checked_add(slack(first))
                    .and_then(|bytes| bytes.checked_add(other_slack))
                    .ok_or("artifact compression buffer overflow")?,
                first,
                Some(other),
            ) {
                Ok(()) => true,
                Err(ArtifactError::Resource(_)) => false,
                Err(error) => return Err(error),
            }
        {
            let split = zstd_safe::compress_bound(first);
            let (left, right) = self.payload.split_at_mut(split);
            let (head, tail) = lengths.split_at_mut(1);
            let main = self.main.as_mut().unwrap();
            let helper = self.helper.as_mut().unwrap();
            let (a, b) = std::thread::scope(|scope| {
                let worker = std::thread::Builder::new()
                    .stack_size(STACK)
                    .spawn_scoped(scope, || {
                        compress_columns(helper, &columns[1..], tail, right)
                    });
                let a = compress_columns(main, &columns[..1], head, left)?;
                let b = worker
                    .ok()
                    .map(|handle| {
                        handle
                            .join()
                            .map_err(|_| err("artifact compression worker panicked"))?
                    })
                    .transpose()?;
                Ok::<_, ArtifactError>((a, b))
            })?;
            let b = match b {
                Some(bytes) => bytes,
                None => compress_columns(helper, &columns[1..], tail, right)?,
            };
            self.payload.copy_within(split..split + b, a);
            return Ok(&self.payload[..a + b]);
        }
        // In serial order an incompressible frame is replaced by its input,
        // so just one frame's slack is needed for the entire block.
        let largest = first.max(other);
        let bytes = decoded
            .checked_add(slack(first).max(other_slack))
            .ok_or("artifact compression buffer overflow")?;
        if let Err(error) = self.prepare(bytes, largest, None) {
            if !matches!(error, ArtifactError::Resource(_)) || self.main.is_none() {
                return Err(error);
            }
            // A previous, larger block may have left spare capacity in both
            // the context and payload. Retry with only this block's footprint.
            *self = Self::new(&self.account.budget);
            self.prepare(bytes, largest, None)?;
        }
        let end = compress_columns(
            self.main.as_mut().unwrap(),
            &columns,
            lengths,
            &mut self.payload,
        )?;
        Ok(&self.payload[..end])
    }
}

fn compress_columns(
    context: &mut zstd_safe::CCtx<'_>,
    columns: &[&[u8]],
    lengths: &mut [[u32; 2]],
    output: &mut [u8],
) -> Result<usize> {
    let mut end = 0;
    for (&column, lengths) in columns.iter().zip(lengths) {
        let output = &mut output[end..];
        let mut stored = column.len();
        if !column.is_empty() {
            stored = context
                .compress(output, column, COMPRESSION_LEVEL)
                .map_err(|e| err(zstd_safe::get_error_name(e)))?;
            if stored >= column.len() {
                stored = column.len();
                output[..stored].copy_from_slice(column);
            }
        }
        *lengths = [stored as u32, column.len() as u32];
        end += stored;
    }
    Ok(end)
}

pub struct ArtifactWriter {
    out: BufWriter<File>,
    tally: MappingSummary,
    block: Columns,
    record_buffer: EncodedRecords,
    block_count: u32,
    block_first: u64,
    catalog: RunSemanticCatalog,
    target_bytes: usize,
    encoder: BlockEncoder,
    parallel: bool,
    account: MemoryAccount,
    metadata_bytes: usize,
}
impl ArtifactWriter {
    pub fn create(
        path: &Path,
        metadata: &ArtifactMetadata,
        target_bytes: usize,
        memory: &MemoryBudget,
    ) -> Result<Self> {
        let mut account = MemoryAccount::new(memory, 0);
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
        account
            .ensure(admitted_json)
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
        let mut header = Vec::new();
        grow_buffer(&mut header, header_len, &mut account, admitted_json)?;
        postcard::to_slice(&wire, &mut header).map_err(err)?;
        let metadata_bytes = IO_BUFFER_BYTES
            .checked_add(metadata.catalog.owned_bytes())
            .ok_or("artifact metadata allocation overflow")?;
        // Admit both the header and the retained writer state before touching
        // the path. They use the same credit as the temporary buffers are freed.
        account
            .ensure(account.accounted_bytes.max(metadata_bytes))
            .map_err(ArtifactError::Resource)?;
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
        drop(account.split_off_bytes(account.accounted_bytes - metadata_bytes));
        Ok(Self {
            out,
            tally: MappingSummary::default(),
            block: Columns::default(),
            record_buffer: EncodedRecords::default(),
            block_count: 0,
            block_first: 0,
            catalog: metadata.catalog.clone(),
            target_bytes,
            encoder: BlockEncoder::new(memory),
            parallel: false,
            account,
            metadata_bytes,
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
        record.validate_catalog(&self.catalog)?;
        let mut encoded = std::mem::take(&mut self.record_buffer);
        encoded.clear();
        let other = self.metadata_bytes.saturating_add(self.block.capacity());
        let mut tally = MappingSummary::default();
        tally.push(record);
        let written = encoded
            .push(record, &mut self.account, other)
            .and_then(|()| {
                let extra_bytes = encoded.capacity();
                self.push_chunk_with_extra(record.ordinal, &encoded, tally, extra_bytes)
            });
        self.record_buffer = encoded;
        written
    }

    /// Append records with consecutive ordinals. Where a block ends depends only
    /// on the records, not on how they are divided into calls. The caller
    /// accounts for the memory of the records.
    pub(crate) fn push_chunk(
        &mut self,
        first: u64,
        encoded: &EncodedRecords,
        tally: MappingSummary,
    ) -> Result<()> {
        // Only the parallel mapping path delivers prepared chunks.
        if first == 0 {
            self.parallel = std::thread::available_parallelism().is_ok_and(|n| n.get() > 1);
        }
        self.push_chunk_with_extra(first, encoded, tally, 0)
    }

    /// `extra_bytes` is what this writer accounts for besides its metadata and
    /// its block.
    fn push_chunk_with_extra(
        &mut self,
        first: u64,
        encoded: &EncodedRecords,
        tally: MappingSummary,
        extra_bytes: usize,
    ) -> Result<()> {
        if first != self.tally.fragments {
            return Err(err("FragmentRecord ordinals must be contiguous"));
        }
        debug_assert_eq!(encoded.ends.len() as u64, tally.fragments);
        let mut done = 0;
        let mut from = [0; COLUMNS];
        while done < encoded.ends.len() {
            // As many records as the block still takes. An empty one takes any.
            let room = (self.target_bytes)
                .saturating_sub(self.block.len())
                .saturating_add(encoded_size(&from));
            let fit = encoded.ends[done..].partition_point(|ends| encoded_size(ends) <= room);
            if fit == 0 && self.block_count != 0 {
                self.flush_block()?;
                continue;
            }
            if self.block_count == 0 {
                self.block_first = first + done as u64;
            }
            let count = fit.max(1);
            done += count;
            let to = encoded.ends[done - 1];
            let other = self.metadata_bytes.saturating_add(extra_bytes);
            self.block
                .append(&encoded.columns, from, to, &mut self.account, other)?;
            self.block_count += count as u32;
            from = to;
        }
        self.tally.append(tally);
        Ok(())
    }

    fn flush_block(&mut self) -> Result<()> {
        if self.block_count == 0 {
            return Ok(());
        }
        let mut lengths = ColumnLengths::default();
        let payload = self
            .encoder
            .encode(&self.block, self.parallel, &mut lengths)?;
        let header = block_header(self.block_count, self.block_first, &lengths, payload);
        self.out.write_all(&header).map_err(err)?;
        self.out.write_all(payload).map_err(err)?;
        self.block.clear();
        self.block_count = 0;
        // Leave room for the next batch and column growth on tight budgets.
        let memory = self.account.budget.snapshot();
        if memory.limit_bytes - memory.current_bytes < self.encoder.account.accounted_bytes {
            self.encoder = BlockEncoder::new(&self.account.budget);
        }
        Ok(())
    }

    pub fn complete(mut self) -> Result<MappingSummary> {
        self.flush_block()?;
        drop(self.encoder);
        self.block = Columns::default();
        self.record_buffer = EncodedRecords::default();
        self.account
            .ensure(self.metadata_bytes)
            .map_err(ArtifactError::Resource)?;
        let encoded = postcard::to_allocvec(&self.tally).map_err(err)?;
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
    memory: MemoryBudget,
    _account: MemoryAccount,
}

/// A block as stored in the file, with a verified checksum.
pub(crate) struct StoredBlock {
    count: u32,
    first: u64,
    lengths: ColumnLengths,
    payload: Vec<u8>,
    _credit: MemoryAccount,
}

/// The records of a decoded block.
pub(crate) struct BlockRecords {
    columns: ColumnReader,
    remaining: u32,
    ordinal: u64,
    _credit: MemoryAccount,
}

pub struct AdmittedFragmentRecord {
    record: FragmentRecord,
    _memory: MemoryAccount,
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
    pub fn open(
        path: &Path,
        reference: &CanonicalReference,
        memory: &MemoryBudget,
    ) -> Result<Self> {
        let mut account = MemoryAccount::new(memory, 0);
        account
            .ensure(IO_BUFFER_BYTES)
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
        account
            .ensure(IO_BUFFER_BYTES + n)
            .map_err(ArtifactError::Resource)?;
        let mut bytes = vec![0; n];
        input.read_exact(&mut bytes).map_err(err)?;
        // The version comes first, so that an older layout is never decoded.
        let (version, _) = postcard::take_from_bytes::<u32>(&bytes).map_err(err)?;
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
        let metadata =
            ArtifactMetadata::decode(&bytes, reference, &mut account, IO_BUFFER_BYTES + n)?;
        drop(bytes);
        let metadata_bytes = IO_BUFFER_BYTES
            .checked_add(metadata.owned_bytes())
            .ok_or("metadata allocation overflow")?;
        account
            .ensure(metadata_bytes)
            .map_err(ArtifactError::Resource)?;
        Ok(Self {
            input,
            metadata: Arc::new(metadata),
            next_ordinal: Some(0),
            block: None,
            states: [0; 2],
            summary: None,
            memory: memory.clone(),
            _account: account,
        })
    }
    pub fn metadata(&self) -> &Arc<ArtifactMetadata> {
        &self.metadata
    }
    pub fn summary(&self) -> Option<&MappingSummary> {
        self.summary.as_ref()
    }
    /// Checks the trailer after the last block.
    pub(crate) fn finish(mut self) -> Result<MappingSummary> {
        self.read_trailer()?;
        Ok(self.summary.expect("the trailer has a summary"))
    }
    pub fn next_record(&mut self) -> Result<Option<AdmittedFragmentRecord>> {
        if self.summary.is_some() {
            return Ok(None);
        }
        loop {
            if let Some(block) = &mut self.block {
                if let Some(record) = block.next(&self.metadata, &self.memory)? {
                    record.state().tally(&mut self.states);
                    return Ok(Some(record));
                }
                self.block = None;
            }
            let Some(block) = self.next_block()? else {
                self.read_trailer()?;
                return Ok(None);
            };
            self.block = Some(block.decode(&self.memory)?);
        }
    }

    fn read_trailer(&mut self) -> Result<()> {
        let mut size = [0u8; 4];
        self.input.read_exact(&mut size).map_err(err)?;
        let n = u32::from_le_bytes(size) as usize;
        if n > MAX_TRAILER {
            return Err(err("artifact trailer exceeds size limit"));
        }
        let _encoded_credit = self
            .memory
            .reserve_now(n)
            .map_err(ArtifactError::Resource)?;
        let mut bytes = vec![0; n];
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

    /// Adds the states of records from `next_block`.
    pub(crate) fn tally_block(&mut self, states: [u64; 2]) {
        for (total, count) in self.states.iter_mut().zip(states) {
            *total += count;
        }
    }

    /// Reads and checks the next block, up to the trailer.
    pub(crate) fn next_block(&mut self) -> Result<Option<StoredBlock>> {
        let Some(next_ordinal) = self.next_ordinal else {
            return Ok(None);
        };
        let mut tag = [0u8; 4];
        self.input
            .read_exact(&mut tag)
            .map_err(|_| err("truncated artifact block or trailer"))?;
        if &tag == END {
            self.next_ordinal = None;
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
        let (mut payload, credit) = codec_buffer(&self.memory, total(0) as usize, 0)?;
        self.input.read_exact(&mut payload).map_err(err)?;
        if crc32fast::hash(&payload) != field(BLOCK_HEADER - 8) {
            return Err(err("artifact block checksum mismatch"));
        }
        self.next_ordinal = last;
        Ok(Some(StoredBlock {
            count,
            first,
            lengths,
            payload,
            _credit: credit,
        }))
    }
}

impl StoredBlock {
    pub(crate) fn decode(&self, memory: &MemoryBudget) -> Result<BlockRecords> {
        let decoded = self.lengths.map(|[_, decoded]| decoded as usize);
        let (mut bytes, credit) = codec_buffer(memory, decoded.iter().sum(), 0)?;
        {
            let _workspace = memory
                .reserve_now(decompression_workspace()?)
                .map_err(ArtifactError::Resource)?;
            let mut context = zstd_safe::DCtx::create();
            let (mut stored, mut output) = (&self.payload[..], &mut bytes[..]);
            for [stored_len, decoded_len] in self.lengths {
                let (frame, rest) = stored.split_at(stored_len as usize);
                let (column, next) = output.split_at_mut(decoded_len as usize);
                decode_column(&mut context, frame, column)?;
                (stored, output) = (rest, next);
            }
        }
        Ok(BlockRecords {
            columns: ColumnReader::new(bytes, decoded, self.count as usize)?,
            remaining: self.count,
            ordinal: self.first,
            _credit: credit,
        })
    }
}

impl BlockRecords {
    pub(crate) fn next(
        &mut self,
        metadata: &ArtifactMetadata,
        memory: &MemoryBudget,
    ) -> Result<Option<AdmittedFragmentRecord>> {
        if self.remaining == 0 {
            return Ok(None);
        }
        let mut account = MemoryAccount::new(memory, 0);
        let paired = metadata.catalog.library().paired;
        let record = self.columns.next(self.ordinal, paired, &mut account)?;
        record.validate()?;
        record.validate_reference_bounds(&metadata.contigs)?;
        self.ordinal += 1;
        self.remaining -= 1;
        if self.remaining == 0 && !self.columns.is_empty() {
            return Err(err("artifact block has trailing bytes"));
        }
        Ok(Some(AdmittedFragmentRecord {
            record,
            _memory: account,
        }))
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

        fn metadata(&self, paired: bool, memory: &MemoryBudget) -> ArtifactMetadata {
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
            memory: &MemoryBudget,
        ) -> Result<MappingSummary> {
            let metadata = self.metadata(records[0].r2.is_some(), memory);
            let mut writer = ArtifactWriter::create(&self.path(name), &metadata, target, memory)?;
            drop(metadata);
            for record in records {
                writer.push(record)?;
            }
            writer.complete()
        }

        fn read(&self, name: &str, memory: &MemoryBudget) -> Result<Vec<FragmentRecord>> {
            let mut reader = ArtifactReader::open(&self.path(name), &self.reference, memory)?;
            let mut records = Vec::new();
            while let Some(record) = reader.next_record()? {
                records.push(record.record.clone());
            }
            Ok(records)
        }
    }

    fn encode(records: &[FragmentRecord]) -> EncodedRecords {
        let memory = MemoryBudget::new(64 << 20).unwrap();
        let mut account = MemoryAccount::new(&memory, 0);
        let mut encoded = EncodedRecords::default();
        for record in records {
            encoded.push(record, &mut account, 0).unwrap();
        }
        assert!(account.accounted_bytes >= encoded.capacity());
        encoded
    }

    /// The columns of one block without compression.
    fn stored(records: &[FragmentRecord], memory: &MemoryBudget) -> StoredBlock {
        let encoded = encode(records);
        let ends = encoded.columns.ends();
        StoredBlock {
            count: records.len() as u32,
            first: records[0].ordinal,
            lengths: ends.map(|length| [length; 2]),
            payload: encoded.columns.iter().collect::<Vec<_>>().concat(),
            _credit: MemoryAccount::new(memory, 0),
        }
    }

    fn decode_all(
        block: &StoredBlock,
        metadata: &ArtifactMetadata,
        memory: &MemoryBudget,
    ) -> Result<Vec<FragmentRecord>> {
        let mut decoded = block.decode(memory)?;
        let mut records = Vec::new();
        while let Some(record) = decoded.next(metadata, memory)? {
            // What the record owns was reserved.
            assert!(record.owned_heap_bytes() <= record._memory.accounted_bytes);
            records.push(record.record.clone());
        }
        Ok(records)
    }

    #[test]
    fn codec_errors_and_overflow_are_rejected_before_reservation() {
        assert!(matches!(
            checked_workspace(usize::MAX),
            Err(ArtifactError::Invalid(_))
        ));
        let memory = MemoryBudget::new(1 << 20).unwrap();
        let mut encoder = BlockEncoder::new(&memory);
        assert!(matches!(
            encoder.prepare(usize::MAX, 512, Some(512)),
            Err(ArtifactError::Invalid(_))
        ));
        assert!(encoder.main.is_none() && encoder.helper.is_none());
        assert_eq!(memory.snapshot().peak_bytes, 0);
    }

    #[test]
    fn block_codec_contexts_fit_the_upstream_one_shot_estimates() {
        // Exercise fresh contexts on both sides of the parameter tiers and
        // recheck after each reuse, including a smaller final column.
        for size in [0, 1, 512, MAX_BLOCK].into_iter().chain(
            [16, 32, 64, 128, 256, 512, 1024, 2048]
                .into_iter()
                .flat_map(|kib| (kib * 1024 - 1)..=(kib * 1024 + 1)),
        ) {
            let raw = vec![b'A'; size];
            let mut output = vec![0; zstd_safe::compress_bound(size)];
            let mut decoded = vec![0; size];
            let mut writer = zstd_safe::CCtx::create();
            let mut reader = zstd_safe::DCtx::create();
            let write_limit = compression_workspace(size).unwrap();
            let read_limit = decompression_workspace().unwrap();
            for len in [size, size / 100, size, size / 3] {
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
    fn records_round_trip_without_loss() {
        let fixture = Fixture::new();
        let memory = MemoryBudget::new(16 << 20).unwrap();
        for paired in [true, false] {
            let records = varied_records(paired);
            // One record in each block, a few, and all in one.
            for target in [1, 2000, 1 << 20] {
                let name = format!("{paired}-{target}");
                let summary = fixture.write(&name, &records, target, &memory).unwrap();
                assert_eq!(summary.fragments, records.len() as u64);
                assert_eq!(fixture.read(&name, &memory).unwrap(), records);
                assert_eq!(memory.snapshot().current_bytes, 0);
            }
        }
    }

    #[test]
    fn saved_source_veto_overrides_all_coordinate_support() {
        let fixture = Fixture::new();
        let memory = MemoryBudget::new(16 << 20).unwrap();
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
            encoded_size(encode(&[record]).ends.last().unwrap())
        };
        let plain = size(&[b'A'; 1000]);
        assert_eq!(size(&[b'A'; 1400]) - plain, 400 + 100);
        // A run of N costs a few bytes, not a byte for each base.
        assert!(size(&[&[b'A'; 500][..], &[b'N'; 500]].concat()) - plain <= 6);
    }

    #[test]
    fn rejected_header_does_not_create_the_artifact_or_parent() {
        let fixture = Fixture::new();
        let memory = MemoryBudget::new(1024 * 1024).unwrap();
        let mut metadata = fixture.metadata(true, &memory);
        let before = memory.snapshot().current_bytes;

        let small = MemoryBudget::new(IO_BUFFER_BYTES).unwrap();
        let path = fixture.path("small/mapping");
        assert!(matches!(
            ArtifactWriter::create(&path, &metadata, 512, &small),
            Err(ArtifactError::Resource(_))
        ));
        assert!(!path.parent().unwrap().exists());
        assert_eq!(small.snapshot().current_bytes, 0);

        metadata.contigs[0].name = "x".repeat(MAX_HEADER);
        let path = fixture.path("oversized/mapping");
        let error = ArtifactWriter::create(&path, &metadata, 512, &memory)
            .err()
            .unwrap();
        assert_eq!(error.to_string(), "artifact header exceeds size limit");
        assert!(!path.parent().unwrap().exists());
        assert_eq!(memory.snapshot().current_bytes, before);
    }

    #[test]
    fn admission_tracks_buffers_and_the_lifetime_of_returned_records() {
        let fixture = Fixture::new();
        let mut expected = unmapped(0);
        expected.r1 = read(&vec![b'A'; 64 * 1024], 0);
        let block = stored(
            std::slice::from_ref(&expected),
            &MemoryBudget::new(1).unwrap(),
        );
        let block_bytes = block.payload.len();
        let memory = MemoryBudget::new(8 << 20).unwrap();
        fixture
            .write("one", std::slice::from_ref(&expected), 512, &memory)
            .unwrap();
        assert_eq!(memory.snapshot().current_bytes, 0);

        let open = |memory: &MemoryBudget| {
            ArtifactReader::open(&fixture.path("one"), &fixture.reference, memory)
        };
        let mut reader = open(&memory).unwrap();
        let retained = memory.snapshot().current_bytes;
        let record = reader.next_record().unwrap().unwrap();
        assert_eq!(*record, expected);
        assert!(memory.snapshot().current_bytes > retained + record.owned_heap_bytes());
        drop(reader);
        assert_eq!(
            memory.snapshot().current_bytes,
            record._memory.accounted_bytes
        );
        drop(record);
        assert_eq!(memory.snapshot().current_bytes, 0);

        let header_budget = MemoryBudget::new(IO_BUFFER_BYTES).unwrap();
        assert!(matches!(
            open(&header_budget),
            Err(ArtifactError::Resource(_))
        ));
        assert_eq!(header_budget.snapshot().current_bytes, 0);
        // Not enough for the block, for the codec, and for the record.
        for more in [
            block_bytes - 1,
            block_bytes + decompression_workspace().unwrap(),
            block_bytes + 2 * 64 * 1024,
        ] {
            let budget = MemoryBudget::new(retained + more).unwrap();
            let mut reader = open(&budget).unwrap();
            let error = reader.next_record().unwrap_err();
            assert!(matches!(error, ArtifactError::Resource(_)), "{error}");
            drop(reader);
            assert_eq!(budget.snapshot().current_bytes, 0);
        }

        let metadata = fixture.metadata(true, &memory);
        let mut writer =
            ArtifactWriter::create(&fixture.path("failed"), &metadata, 512, &memory).unwrap();
        writer.push(&expected).unwrap();
        // Leave one byte less than the codec and its output require.
        let largest = 64 * 1024 + 4;
        let slack = zstd_safe::compress_bound(largest) - largest;
        let required = compression_workspace(largest).unwrap() + block_bytes + slack;
        let hold = memory
            .reserve_now(memory.limit_bytes() - memory.snapshot().current_bytes - (required - 1))
            .unwrap();
        assert!(matches!(writer.complete(), Err(ArtifactError::Resource(_))));
        drop((hold, metadata));
        assert_eq!(memory.snapshot().current_bytes, 0);
    }

    #[test]
    fn reader_checks_structural_totals_without_recomputing_producer_statistics() {
        let fixture = Fixture::new();
        let memory = MemoryBudget::new(1024 * 1024).unwrap();
        let metadata = fixture.metadata(true, &memory);
        // The checksums are valid in each case. Only the saved summary differs.
        for (name, accepted) in [("producer", true), ("fragments", false), ("states", false)] {
            let path = fixture.path(name);
            let mut writer = ArtifactWriter::create(&path, &metadata, 512, &memory).unwrap();
            writer.push(&unmapped(0)).unwrap();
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
    fn retained_parallel_and_tight_serial_encoders_match_fresh_frames() {
        let mut record = unmapped(0);
        record.r1 = read(&b"ACGT".repeat(48 * 1024), 0);
        let large = encode(&[record]);
        let small = encode(&varied_records(true));
        let memory = MemoryBudget::new(32 << 20).unwrap();
        let mut encoder = BlockEncoder::new(&memory);
        for block in [
            &large.columns,
            &large.columns,
            &small.columns,
            &large.columns,
        ] {
            let mut fresh = BlockEncoder::new(&memory);
            let mut expected = ColumnLengths::default();
            let payload = fresh.encode(block, false, &mut expected).unwrap().to_vec();
            let mut actual = ColumnLengths::default();
            assert_eq!(encoder.encode(block, true, &mut actual).unwrap(), payload);
            assert_eq!(actual, expected);
            assert_eq!(encoder.helper.is_some(), block.len() > 128 * 1024);
            let retained = encoder.payload.capacity()
                + encoder.main.as_ref().unwrap().sizeof()
                + encoder.helper.as_ref().map_or(0, zstd_safe::CCtx::sizeof);
            assert!(encoder.account.accounted_bytes >= retained);

            let tight = MemoryBudget::new(fresh.account.accounted_bytes).unwrap();
            let mut serial = BlockEncoder::new(&tight);
            assert_eq!(serial.encode(block, true, &mut actual).unwrap(), payload);
            assert_eq!(actual, expected);
            assert!(serial.helper.is_none());
        }
        drop(encoder);
        assert_eq!(memory.snapshot().current_bytes, 0);
    }

    #[test]
    fn one_byte_short_of_parallel_admission_retries_serially() {
        let mut record = unmapped(0);
        record.r1 = read(&b"ACGT".repeat(48 * 1024), 0);
        let block = encode(&[record]);
        let run = |limit, parallel| {
            let budget = MemoryBudget::new(limit).unwrap();
            let mut encoder = BlockEncoder::new(&budget);
            let mut lengths = ColumnLengths::default();
            let payload = encoder
                .encode(&block.columns, true, &mut lengths)
                .unwrap()
                .to_vec();
            assert_eq!(encoder.helper.is_some(), parallel);
            assert_eq!(
                budget.snapshot().current_bytes,
                encoder.account.accounted_bytes
            );
            drop(encoder);
            assert_eq!(budget.snapshot().current_bytes, 0);
            (budget.snapshot().peak_bytes, (payload, lengths))
        };
        let (peak, expected) = run(32 << 20, true);
        assert_eq!(run(peak, true).1, expected);
        assert_eq!(run(peak - 1, false).1, expected);
    }

    #[test]
    fn neither_chunks_nor_the_budget_change_the_bytes() {
        let fixture = Fixture::new();
        let records: Vec<_> = (0..17).map(unmapped).collect();
        // Three records and a part of a fourth one.
        let target = encoded_size(&encode(&records).ends[2]) + 5;
        let memory = MemoryBudget::new(8 * 1024 * 1024).unwrap();
        let expected = fixture.write("direct", &records, target, &memory).unwrap();
        assert_eq!((expected.fragments, expected.states), (17, [0, 17]));

        let metadata = fixture.metadata(true, &memory);
        let path = fixture.path("chunked");
        let mut writer = ArtifactWriter::create(&path, &metadata, target, &memory).unwrap();
        for group in records.chunks(5) {
            let mut counts = MappingSummary::default();
            group.iter().for_each(|record| counts.push(record));
            writer
                .push_chunk(group[0].ordinal, &encode(group), counts)
                .unwrap();
        }
        assert_eq!(writer.complete().unwrap(), expected);

        let tight = MemoryBudget::new(compression_workspace(target).unwrap() + 64 * 1024).unwrap();
        fixture.write("tight", &records, target, &tight).unwrap();
        let bytes = |name| std::fs::read(fixture.path(name)).unwrap();
        assert_eq!(bytes("direct"), bytes("chunked"));
        assert_eq!(bytes("direct"), bytes("tight"));
    }

    #[test]
    fn the_caller_alone_accounts_for_a_chunk() {
        let fixture = Fixture::new();
        let mut record = unmapped(0);
        record.r1 = read(&vec![b'A'; 256 * 1024], 0);
        let encoded = encode(std::slice::from_ref(&record));
        let chunk_bytes = encoded.capacity();
        // Room for the chunk, for its copy in the block and for the metadata,
        // but not for the chunk a second time.
        let memory = MemoryBudget::new(2 * chunk_bytes + chunk_bytes / 2).unwrap();
        let mut caller = MemoryAccount::new(&memory, 0);
        caller.ensure(chunk_bytes).unwrap();
        let metadata = fixture.metadata(true, &memory);
        let path = fixture.path("chunk");
        let mut writer = ArtifactWriter::create(&path, &metadata, 1 << 20, &memory).unwrap();
        let mut tally = MappingSummary::default();
        tally.push(&record);
        writer.push_chunk(0, &encoded, tally).unwrap();
        let own = writer.metadata_bytes + writer.block.capacity();
        assert!((own..own + chunk_bytes).contains(&writer.account.accounted_bytes));

        // A record that the writer encodes itself is in its own account.
        let memory = MemoryBudget::new(8 << 20).unwrap();
        let path = fixture.path("record");
        let mut writer = ArtifactWriter::create(&path, &metadata, 1 << 20, &memory).unwrap();
        writer.push(&record).unwrap();
        let own = writer.metadata_bytes + writer.block.capacity() + writer.record_buffer.capacity();
        assert!(writer.account.accounted_bytes >= own);
    }

    #[test]
    fn records_must_follow_each_other() {
        let fixture = Fixture::new();
        let memory = MemoryBudget::new(8 << 20).unwrap();
        let error = fixture
            .write("gap", &[unmapped(0), unmapped(2)], 512, &memory)
            .unwrap_err();
        assert!(error.to_string().contains("contiguous"));
    }

    #[test]
    fn reader_rejects_development_artifact_identifiers() {
        let fixture = Fixture::new();
        let memory = MemoryBudget::new(1024 * 1024).unwrap();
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
        let memory = MemoryBudget::new(1024 * 1024).unwrap();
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
            let memory = MemoryBudget::new(16 << 20).unwrap();
            let metadata = fixture.metadata(paired, &memory);
            // The long record would only slow this down.
            let mut records = varied_records(paired);
            records.pop();
            let block = stored(&records, &memory);
            assert_eq!(decode_all(&block, &metadata, &memory).unwrap(), records);

            // Little more than the intact block needs.
            let decoder = block.payload.len() + decompression_workspace().unwrap();
            let used = memory.snapshot().current_bytes;
            let budget = MemoryBudget::new(decoder + 16 * 1024).unwrap();
            assert!(decode_all(&block, &metadata, &budget).is_ok());
            assert_eq!(memory.snapshot().current_bytes, used);

            let mut rejected = 0;
            let mut damaged = StoredBlock {
                payload: block.payload.clone(),
                _credit: MemoryAccount::new(&memory, 0),
                ..block
            };
            let mut check = |damaged: &StoredBlock| {
                rejected += usize::from(decode_all(damaged, &metadata, &budget).is_err());
                assert_eq!(budget.snapshot().current_bytes, 0);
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
                    _credit: MemoryAccount::new(&memory, 0),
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
        let memory = MemoryBudget::new(1024 * 1024).unwrap();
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
        assert_eq!(memory.snapshot().current_bytes, 0);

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
        let memory = MemoryBudget::new(16 << 20).unwrap();
        let metadata = fixture.metadata(true, &memory);
        let decode = |record: &FragmentRecord| {
            decode_all(
                &stored(std::slice::from_ref(record), &memory),
                &metadata,
                &memory,
            )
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
        let memory = MemoryBudget::new(16 << 20).unwrap();
        let metadata = fixture.metadata(true, &memory);
        let check = |message: &str, edit: &dyn Fn(&mut FragmentRecord)| {
            let mut record = mapped(0);
            edit(&mut record);
            // Encoded without a check, as a damaged file would hold it.
            let block = stored(std::slice::from_ref(&record), &memory);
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
        let block = stored(std::slice::from_ref(&end), &memory);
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
