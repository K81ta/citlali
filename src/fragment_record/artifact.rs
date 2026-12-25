//! Durable, sequential FragmentRecord artifact (".citlali-fragments").
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::Path;
use std::sync::Arc;

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use crate::fragment_record::{
    AllBestInvariant, CapturedFragmentRecord, ComponentConfidence, FragmentRecord, MappingState,
    MappingSummary, MapqEvidence, MoleculeGroupingPolicy, MoleculeKeyDerivability,
    ObservationAnnotation, PhysicalFragmentFacts, RawTemplateRead, RepresentativeAlignment,
    RunSemanticCatalog,
};
use crate::reference::CanonicalReference;
use crate::runtime::memory::{MemoryAccount, MemoryBudget, MemoryCredit, MemoryError};

mod admission;
mod compact;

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
pub const FORMAT_VERSION: u32 = 8;
const MAGIC: &[u8; 8] = b"CITLFRGZ";
const BLOCK: &[u8; 4] = b"BLK1";
const END: &[u8; 4] = b"END1";
const MAX_HEADER: usize = 8 * 1024 * 1024;
const MAX_RECORD: usize = 64 * 1024 * 1024;
const MAX_BLOCK: usize = 64 * 1024 * 1024;
const MAX_TRAILER: usize = 1024 * 1024;
const COMPRESSION_LEVEL: i32 = 3; // Zstandard's default one-shot level.

fn compression_workspace(input_bytes: usize) -> usize {
    // SAFETY: These upstream size queries take scalar parameters by value only.
    // The estimate covers one-shot compression with a known source size and no dictionary.
    unsafe {
        let params = zstd_safe::zstd_sys::ZSTD_getCParams(COMPRESSION_LEVEL, input_bytes as u64, 0);
        zstd_safe::zstd_sys::ZSTD_estimateCCtxSize_usingCParams(params)
    }
}
fn decompression_workspace() -> usize {
    // SAFETY: No inputs or pointers. One-shot decompression uses our output as its
    // history window, not a streaming buffer sized from the incoming frame.
    unsafe { zstd_safe::zstd_sys::ZSTD_estimateDCtxSize() }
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
impl From<crate::fragment_record::summary::TallyError> for ArtifactError {
    fn from(error: crate::fragment_record::summary::TallyError) -> Self {
        Self::Invalid(error.to_string())
    }
}
type Result<T> = std::result::Result<T, ArtifactError>;
fn err(value: impl ToString) -> ArtifactError {
    ArtifactError::Invalid(value.to_string())
}
fn digest(hasher: &Sha256) -> [u8; 32] {
    hasher.clone().finalize().into()
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ArtifactContig {
    pub internal_id: u64,
    pub name: String,
    pub length: u64,
    pub m5: [u8; 16],
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
struct WireHeader {
    format_version: u32,
    catalog_json: Vec<u8>,
    reference_identity: String,
    contigs: Vec<ArtifactContig>,
}

#[derive(Serialize)]
struct WireHeaderRef<'a> {
    format_version: u32,
    catalog_json: &'a [u8],
    reference_identity: &'a str,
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
            contigs: reference
                .contigs()
                .iter()
                .map(|c| ArtifactContig {
                    internal_id: c.internal_id,
                    name: c.name.clone(),
                    length: c.base_length,
                    m5: c.m5,
                })
                .collect(),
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
    fn from_wire(header: WireHeader, reference: &CanonicalReference) -> Result<Self> {
        let catalog =
            RunSemanticCatalog::decode_json(&header.catalog_json, MAX_HEADER).map_err(err)?;
        if header.reference_identity != reference.reference_id()
            || catalog.reference_identity() != reference.reference_id()
            || header.contigs.len() != reference.contigs().len()
            || header
                .contigs
                .iter()
                .zip(reference.contigs())
                .any(|(a, b)| {
                    a.internal_id != b.internal_id
                        || a.name != b.name
                        || a.length != b.base_length
                        || a.m5 != b.m5
                })
        {
            return Err(err("FragmentRecord artifact reference mismatch"));
        }
        Ok(Self {
            catalog,
            contigs: header.contigs,
            _memory: None,
        })
    }
}

// The versioned wire type is explicit; runtime semantics and validation stay separate.
#[derive(Deserialize)]
#[cfg_attr(test, derive(Serialize))]
struct WireRecord {
    ordinal: u64,
    qname: Vec<u8>,
    r1: RawTemplateRead,
    r2: Option<RawTemplateRead>,
    annotations: Vec<ObservationAnnotation>,
    physical: PhysicalFragmentFacts,
    state: MappingState,
    equal_best_distinct_identity: bool,
    search_limited: bool,
    #[serde(with = "compact::representative")]
    representative: Option<RepresentativeAlignment>,
    #[serde(with = "compact::common")]
    all_best: Option<AllBestInvariant>,
    mapq_evidence: Option<MapqEvidence>,
    component_confidence: Vec<ComponentConfidence>,
}

#[derive(Serialize)]
struct WireRecordRef<'a> {
    ordinal: u64,
    qname: &'a Vec<u8>,
    r1: &'a RawTemplateRead,
    r2: &'a Option<RawTemplateRead>,
    annotations: &'a Vec<ObservationAnnotation>,
    physical: PhysicalFragmentFacts,
    state: MappingState,
    equal_best_distinct_identity: bool,
    search_limited: bool,
    #[serde(with = "compact::representative")]
    representative: &'a Option<RepresentativeAlignment>,
    #[serde(with = "compact::common")]
    all_best: &'a Option<AllBestInvariant>,
    mapq_evidence: &'a Option<MapqEvidence>,
    component_confidence: &'a Vec<ComponentConfidence>,
}
impl<'a> From<&'a FragmentRecord> for WireRecordRef<'a> {
    fn from(r: &'a FragmentRecord) -> Self {
        Self {
            ordinal: r.ordinal,
            qname: &r.qname,
            r1: &r.r1,
            r2: &r.r2,
            annotations: &r.annotations,
            physical: r.physical,
            state: r.state,
            equal_best_distinct_identity: r.equal_best_distinct_identity,
            search_limited: r.search_limited,
            representative: &r.representative,
            all_best: &r.all_best,
            mapq_evidence: &r.mapq_evidence,
            component_confidence: &r.component_confidence,
        }
    }
}
impl From<WireRecord> for FragmentRecord {
    fn from(r: WireRecord) -> Self {
        Self {
            ordinal: r.ordinal,
            qname: r.qname,
            r1: r.r1,
            r2: r.r2,
            annotations: r.annotations,
            physical: r.physical,
            state: r.state,
            equal_best_distinct_identity: r.equal_best_distinct_identity,
            search_limited: r.search_limited,
            representative: r.representative,
            all_best: r.all_best,
            mapq_evidence: r.mapq_evidence,
            component_confidence: r.component_confidence,
        }
    }
}

#[cfg(test)]
fn encode_record_into(record: &FragmentRecord, bytes: &mut Vec<u8>) -> Result<()> {
    bytes.clear();
    let storage = std::mem::take(bytes);
    *bytes = postcard::to_extend(&WireRecordRef::from(record), storage).map_err(err)?;
    if bytes.len() > MAX_RECORD {
        return Err(err("FragmentRecord exceeds wire size limit"));
    }
    Ok(())
}

fn decode_record(bytes: &[u8]) -> Result<FragmentRecord> {
    let record: FragmentRecord = postcard::from_bytes::<WireRecord>(bytes)
        .map_err(err)?
        .into();
    record.validate()?;
    Ok(record)
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ArtifactSummary {
    pub artifact_integrity: [u8; 32],
    pub mapping: MappingSummary,
}

fn block_header(count: u32, first: u64, last: u64, payload: &[u8], decoded_len: usize) -> [u8; 36] {
    let crc = crc32fast::hash(payload);
    let mut header = [0_u8; 36];
    header[0..4].copy_from_slice(BLOCK);
    header[4..8].copy_from_slice(&count.to_le_bytes());
    header[8..16].copy_from_slice(&first.to_le_bytes());
    header[16..24].copy_from_slice(&last.to_le_bytes());
    header[24..28].copy_from_slice(&(payload.len() as u32).to_le_bytes());
    header[28..32].copy_from_slice(&(decoded_len as u32).to_le_bytes());
    header[32..36].copy_from_slice(&crc.to_le_bytes());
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

fn decode_block(compressed: &[u8], output: &mut [u8]) -> Result<()> {
    // One bounded frame per block. Reject concatenated frames and trailing data.
    if zstd_safe::find_frame_compressed_size(compressed)
        .map_err(|e| err(zstd_safe::get_error_name(e)))?
        != compressed.len()
        || zstd_safe::get_frame_content_size(compressed)
            .map_err(|_| err("invalid artifact frame size"))?
            != Some(output.len() as u64)
    {
        return Err(err("artifact block compression length mismatch"));
    }
    let bytes =
        zstd_safe::decompress(output, compressed).map_err(|e| err(zstd_safe::get_error_name(e)))?;
    if bytes != output.len() {
        return Err(err("artifact block compression length mismatch"));
    }
    Ok(())
}

/// Length-prefixed postcard records. The unused tail is initialized so the next
/// record usually fits without a sizing pass. Only the used frames are written.
#[derive(Default)]
pub(crate) struct EncodedRecords {
    buffer: Vec<u8>,
    used: usize,
}

impl EncodedRecords {
    pub(crate) fn capacity(&self) -> usize {
        self.buffer.capacity()
    }

    pub(crate) fn push(
        &mut self,
        record: &FragmentRecord,
        account: &mut MemoryAccount,
        other: usize,
    ) -> Result<()> {
        let start = self.used.checked_add(4).ok_or("artifact size overflow")?;
        let wire = WireRecordRef::from(record);
        let encoded_len =
            match postcard::to_slice(&wire, self.buffer.get_mut(start..).unwrap_or_default()) {
                Ok(bytes) => bytes.len(),
                Err(postcard::Error::SerializeBufferFull) => {
                    let len = wire_size(&wire)?;
                    if len > MAX_RECORD || len + 4 > MAX_BLOCK {
                        return Err(err("FragmentRecord exceeds block limit"));
                    }
                    let required = start.checked_add(len).ok_or("artifact size overflow")?;
                    // Amortize chunk growth, but never require spare capacity.
                    // Single-record callers grow only to the largest record seen.
                    let target = if self.used != 0 {
                        self.buffer.len().saturating_mul(2).max(required)
                    } else {
                        required
                    };
                    let target = if target > required
                        && account
                            .ensure(other.checked_add(target).ok_or("artifact size overflow")?)
                            .is_ok()
                    {
                        target
                    } else {
                        required
                    };
                    grow_buffer(&mut self.buffer, target, account, other)?;
                    postcard::to_slice(&wire, &mut self.buffer[start..])
                        .map_err(err)?
                        .len()
                }
                Err(error) => return Err(err(error)),
            };
        if encoded_len > MAX_BLOCK - 4 {
            return Err(err("FragmentRecord exceeds block limit"));
        }
        self.buffer[self.used..start].copy_from_slice(&(encoded_len as u32).to_le_bytes());
        self.used = start + encoded_len;
        Ok(())
    }

    fn frames(&self) -> impl Iterator<Item = &[u8]> {
        let mut rest = &self.buffer[..self.used];
        std::iter::from_fn(move || {
            if rest.is_empty() {
                return None;
            }
            // Only push() above produces this internal buffer.
            let len = u32::from_le_bytes(rest[..4].try_into().unwrap()) as usize;
            let (frame, tail) = rest.split_at(4 + len);
            rest = tail;
            Some(frame)
        })
    }
}

pub struct ArtifactWriter {
    out: BufWriter<File>,
    artifact_hash: Sha256,
    tally: MappingSummary,
    block: Vec<u8>,
    record_buffer: EncodedRecords,
    block_count: u32,
    block_first: u64,
    catalog: RunSemanticCatalog,
    target_bytes: usize,
    memory: MemoryBudget,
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
        let catalog_bytes = admission::catalog(&catalog_json)?;
        let wire = WireHeaderRef {
            format_version: FORMAT_VERSION,
            catalog_json: &catalog_json,
            reference_identity: metadata.catalog.reference_identity(),
            contigs: &metadata.contigs,
        };
        let header_len = wire_size(&wire)?;
        if header_len > MAX_HEADER {
            return Err(err("artifact header exceeds size limit"));
        }
        let mut header = Vec::new();
        grow_buffer(
            &mut header,
            header_len,
            &mut account,
            admitted_json
                .checked_add(catalog_bytes)
                .ok_or("artifact allocation overflow")?,
        )?;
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
        let mut artifact_hash = Sha256::new();
        let length = (header.len() as u32).to_le_bytes();
        for bytes in [MAGIC.as_slice(), length.as_slice(), header.as_slice()] {
            out.write_all(bytes).map_err(err)?;
            artifact_hash.update(bytes);
        }
        drop(header);
        drop(catalog_json);
        drop(account.split_off_bytes(account.accounted_bytes - metadata_bytes));
        Ok(Self {
            out,
            artifact_hash,
            tally: MappingSummary::default(),
            block: Vec::new(),
            record_buffer: EncodedRecords::default(),
            block_count: 0,
            block_first: 0,
            catalog: metadata.catalog.clone(),
            target_bytes,
            memory: memory.clone(),
            account,
            metadata_bytes,
        })
    }
    pub fn push(&mut self, record: &FragmentRecord) -> Result<()> {
        self.check_next_record(record)?;
        let _validation = self
            .memory
            .reserve_now(admission::validation_for_record(record))
            .map_err(ArtifactError::Resource)?;
        record.validate()?;
        self.write_record(record).map(drop)
    }

    pub(crate) fn push_captured(
        &mut self,
        record: &CapturedFragmentRecord,
    ) -> Result<MoleculeKeyDerivability> {
        let record = record.as_record();
        self.check_next_record(record)?;
        self.write_record(record)
    }

    fn check_next_record(&self, record: &FragmentRecord) -> Result<()> {
        if record.ordinal != self.tally.fragments {
            return Err(err("FragmentRecord ordinals must be contiguous"));
        }
        Ok(())
    }

    fn write_record(&mut self, record: &FragmentRecord) -> Result<MoleculeKeyDerivability> {
        record.validate_catalog(&self.catalog)?;
        self.record_buffer.used = 0;
        self.record_buffer.push(
            record,
            &mut self.account,
            self.metadata_bytes
                .checked_add(self.block.capacity())
                .ok_or("artifact allocation overflow")?,
        )?;
        let range = self.begin_frame(record.ordinal, self.record_buffer.used)?;
        let key = match self.tally.push(record, &self.catalog) {
            Ok(key) => key,
            Err(error) => {
                self.block.truncate(range.start);
                return Err(error.into());
            }
        };
        self.block[range].copy_from_slice(&self.record_buffer.buffer[..self.record_buffer.used]);
        self.block_count += 1;
        Ok(key)
    }

    /// Reserve one whole frame by the same rule for streaming and prepared records.
    fn begin_frame(&mut self, ordinal: u64, len: usize) -> Result<std::ops::Range<usize>> {
        if !self.block.is_empty() && self.block.len() + len > self.target_bytes {
            self.flush_block()?;
        }
        if self.block_count == 0 {
            self.block_first = ordinal;
        }
        let start = self.block.len();
        let end = start
            .checked_add(len)
            .ok_or("artifact block allocation overflow")?;
        grow_buffer(
            &mut self.block,
            end,
            &mut self.account,
            self.metadata_bytes
                .checked_add(self.record_buffer.buffer.capacity())
                .ok_or("artifact allocation overflow")?,
        )?;
        Ok(start..end)
    }

    pub(crate) fn push_chunk(
        &mut self,
        first: u64,
        encoded: &EncodedRecords,
        tally: MappingSummary,
    ) -> Result<()> {
        if first != self.tally.fragments {
            return Err(err("FragmentRecord ordinals must be contiguous"));
        }
        let mut ordinal = first;
        for frame in encoded.frames() {
            let range = self.begin_frame(ordinal, frame.len())?;
            self.block[range].copy_from_slice(frame);
            self.block_count += 1;
            ordinal += 1;
        }
        debug_assert_eq!(ordinal - first, tally.fragments);
        self.tally.append(tally).map_err(ArtifactError::from)
    }
    fn flush_block(&mut self) -> Result<()> {
        if self.block_count == 0 {
            return Ok(());
        }
        let decoded_len = self.block.len();
        let (mut compressed, _credit) = codec_buffer(
            &self.memory,
            zstd_safe::compress_bound(decoded_len),
            compression_workspace(decoded_len),
        )?;
        let n = zstd_safe::compress(compressed.as_mut_slice(), &self.block, COMPRESSION_LEVEL)
            .map_err(|e| err(zstd_safe::get_error_name(e)))?;
        let payload = if n < decoded_len {
            &compressed[..n]
        } else {
            &self.block
        };
        let last = self.block_first + u64::from(self.block_count) - 1;
        let header = block_header(
            self.block_count,
            self.block_first,
            last,
            payload,
            decoded_len,
        );
        self.out.write_all(&header).map_err(err)?;
        self.out.write_all(payload).map_err(err)?;
        self.artifact_hash.update(header);
        self.artifact_hash.update(payload);
        self.block.clear();
        self.block_count = 0;
        Ok(())
    }
    pub fn complete(mut self) -> Result<ArtifactSummary> {
        self.flush_block()?;
        self.block = Vec::new();
        self.record_buffer = EncodedRecords::default();
        self.account
            .ensure(self.metadata_bytes)
            .map_err(ArtifactError::Resource)?;
        let summary = ArtifactSummary {
            artifact_integrity: digest(&self.artifact_hash),
            mapping: self.tally,
        };
        let encoded_len = wire_size(&summary)?;
        if encoded_len > MAX_TRAILER {
            return Err(err("artifact trailer exceeds size limit"));
        }
        let _encoded_credit = self
            .memory
            .reserve_now(
                encoded_len
                    .checked_mul(2)
                    .ok_or("artifact trailer allocation overflow")?,
            )
            .map_err(ArtifactError::Resource)?;
        let encoded = postcard::to_allocvec(&summary).map_err(err)?;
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
        Ok(summary)
    }
}

pub struct ArtifactReader {
    input: BufReader<File>,
    metadata: Arc<ArtifactMetadata>,
    hash: Sha256,
    /// The first ordinal of the next block, or none after the last block.
    next_ordinal: Option<u64>,
    block: Option<BlockRecords>,
    states: [u64; 2],
    summary: Option<ArtifactSummary>,
    memory: MemoryBudget,
    _account: MemoryAccount,
}

/// A block as stored in the file, with a verified checksum.
pub(crate) struct StoredBlock {
    count: u32,
    first: u64,
    decoded_len: usize,
    payload: Vec<u8>,
    _credit: MemoryAccount,
}

/// The records of a decoded block.
pub(crate) struct BlockRecords {
    bytes: Vec<u8>,
    cursor: usize,
    remaining: u32,
    ordinal: u64,
    _credit: MemoryAccount,
}

pub struct AdmittedFragmentRecord {
    record: FragmentRecord,
    _memory: MemoryCredit,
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
        // The second encoded-size allowance covers JSON parser scratch in the
        // allocation-free header preflight before owned header/catalog decode.
        account
            .ensure(
                IO_BUFFER_BYTES
                    .checked_add(n.checked_mul(3).ok_or("header allocation overflow")?)
                    .ok_or("header allocation overflow")?,
            )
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
        let decoded_bytes = admission::header(&bytes)?;
        account
            .ensure(
                IO_BUFFER_BYTES
                    .checked_add(n)
                    .and_then(|v| v.checked_add(decoded_bytes))
                    .ok_or("header allocation overflow")?,
            )
            .map_err(ArtifactError::Resource)?;
        let header: WireHeader = postcard::from_bytes(&bytes).map_err(err)?;
        let metadata = ArtifactMetadata::from_wire(header, reference)?;
        let mut hash = Sha256::new();
        hash.update(magic);
        hash.update(len);
        hash.update(&bytes);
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
            hash,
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
    pub fn summary(&self) -> Option<&ArtifactSummary> {
        self.summary.as_ref()
    }
    pub(crate) fn into_summary(self) -> Option<ArtifactSummary> {
        self.summary
    }
    pub fn next_record(&mut self) -> Result<Option<AdmittedFragmentRecord>> {
        Ok(self
            .next_record_with_molecule_key(MoleculeGroupingPolicy::None)?
            .map(|(record, _)| record))
    }

    pub(crate) fn next_record_with_molecule_key(
        &mut self,
        policy: MoleculeGroupingPolicy,
    ) -> Result<Option<(AdmittedFragmentRecord, MoleculeKeyDerivability)>> {
        if self.summary.is_some() {
            return Ok(None);
        }
        while self.block.is_some() || self.start_next_block()? {
            if let Some(record) = self.next_in_block(policy)? {
                return Ok(Some(record));
            }
        }
        self.read_trailer()?;
        Ok(None)
    }

    fn start_next_block(&mut self) -> Result<bool> {
        let block = self.next_block()?;
        block.map(|block| self.start_block(block)).transpose()?;
        Ok(self.block.is_some())
    }

    /// Lets `next_in_block` return the records of this block, the next one in input order.
    pub(crate) fn start_block(&mut self, block: StoredBlock) -> Result<()> {
        self.block = Some(block.decode(&self.memory)?);
        Ok(())
    }

    pub(crate) fn next_in_block(
        &mut self,
        policy: MoleculeGroupingPolicy,
    ) -> Result<Option<(AdmittedFragmentRecord, MoleculeKeyDerivability)>> {
        let Some(block) = &mut self.block else {
            return Ok(None);
        };
        let Some((record, _scratch)) = block.next(&self.metadata, &self.memory)? else {
            self.block = None;
            return Ok(None);
        };
        record.state.tally(&mut self.states);
        // Derive the output key while the per-record scratch credit is still held.
        let key = record.molecule_key(policy);
        Ok(Some((record, key)))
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
        let summary: ArtifactSummary = postcard::from_bytes(&bytes).map_err(err)?;
        // Keep the writer's report; only these record totals are part of validation.
        if summary.artifact_integrity != digest(&self.hash)
            || summary.mapping.fragments != self.states.iter().sum::<u64>()
            || summary.mapping.states != self.states
        {
            return Err(err("artifact summary mismatch"));
        }
        let mut extra = [0u8; 1];
        if self.input.read(&mut extra).map_err(err)? != 0 {
            return Err(err("trailing artifact bytes"));
        }
        self.summary = Some(summary);
        Ok(())
    }

    /// Adds states from a block that was prepared elsewhere, in input order.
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
        let mut fields = [0u8; 32];
        self.input.read_exact(&mut fields).map_err(err)?;
        let count = u32::from_le_bytes(fields[0..4].try_into().unwrap());
        let first = u64::from_le_bytes(fields[4..12].try_into().unwrap());
        let last = u64::from_le_bytes(fields[12..20].try_into().unwrap());
        let stored_len = u32::from_le_bytes(fields[20..24].try_into().unwrap()) as usize;
        let decoded_len = u32::from_le_bytes(fields[24..28].try_into().unwrap()) as usize;
        let crc = u32::from_le_bytes(fields[28..32].try_into().unwrap());
        if count == 0
            || first != next_ordinal
            || last
                != first
                    .checked_add(count as u64 - 1)
                    .ok_or("ordinal overflow")?
            || stored_len == 0
            || stored_len > decoded_len
            || decoded_len > MAX_BLOCK
            || decoded_len / 4 < count as usize
        {
            return Err(err("invalid artifact block bounds"));
        }
        let (mut payload, credit) = codec_buffer(&self.memory, stored_len, 0)?;
        self.input.read_exact(&mut payload).map_err(err)?;
        if crc32fast::hash(&payload) != crc {
            return Err(err("artifact block checksum mismatch"));
        }
        self.hash.update(tag);
        self.hash.update(fields);
        self.hash.update(&payload);
        self.next_ordinal = Some(last + 1);
        Ok(Some(StoredBlock {
            count,
            first,
            decoded_len,
            payload,
            _credit: credit,
        }))
    }
}

impl StoredBlock {
    pub(crate) fn decode(&self, memory: &MemoryBudget) -> Result<BlockRecords> {
        let (mut bytes, credit) = codec_buffer(memory, self.decoded_len, 0)?;
        if self.payload.len() < self.decoded_len {
            let _workspace = memory
                .reserve_now(decompression_workspace())
                .map_err(ArtifactError::Resource)?;
            decode_block(&self.payload, &mut bytes)?;
        } else {
            bytes.copy_from_slice(&self.payload);
        }
        Ok(BlockRecords {
            bytes,
            cursor: 0,
            remaining: self.count,
            ordinal: self.first,
            _credit: credit,
        })
    }
}

impl BlockRecords {
    /// The next record, and the credit for its validation and molecule key.
    pub(crate) fn next(
        &mut self,
        metadata: &ArtifactMetadata,
        memory: &MemoryBudget,
    ) -> Result<Option<(AdmittedFragmentRecord, MemoryCredit)>> {
        if self.remaining == 0 {
            return Ok(None);
        }
        let length_end = self.cursor.checked_add(4).ok_or("block length overflow")?;
        let length: [u8; 4] = self
            .bytes
            .get(self.cursor..length_end)
            .ok_or("truncated record length")?
            .try_into()
            .map_err(err)?;
        let n = u32::from_le_bytes(length) as usize;
        let end = length_end.checked_add(n).ok_or("record length overflow")?;
        if n > MAX_RECORD {
            return Err(err("record exceeds size limit"));
        }
        let encoded = self.bytes.get(length_end..end).ok_or("truncated record")?;
        let (owned_bytes, record_bytes) = admission::record(encoded)?;
        let mut credit = memory
            .reserve_now(record_bytes)
            .map_err(ArtifactError::Resource)?;
        let record = decode_record(encoded)?;
        record.validate_catalog(&metadata.catalog)?;
        record.validate_reference_bounds(&metadata.contigs)?;
        if record.ordinal != self.ordinal {
            return Err(err("artifact record ordinal mismatch"));
        }
        self.cursor = end;
        self.ordinal += 1;
        self.remaining -= 1;
        if self.remaining == 0 && self.cursor != self.bytes.len() {
            return Err(err("artifact block has trailing bytes"));
        }
        let scratch = credit
            .split_off_bytes(record_bytes - owned_bytes)
            .expect("admission covers owned decode");
        Ok(Some((
            AdmittedFragmentRecord {
                record,
                _memory: credit,
            },
            scratch,
        )))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment_record::{
        AnalysisMode, ChemistryComparison, ComponentAssignment, ComponentAssignmentPiece,
        ComponentMapqEvidence, ComponentRawInterval, FragmentEndIntervals, FragmentRelation,
        GenomicOrientation, LibraryMetadata, MoleculeGroupingPolicy, RawAtom, RawInterval,
        RawObservationKey, RawReferenceInvariant, RepresentativeSegment, SamePhysicalInvariant,
    };
    use crate::input::ReadRole;

    #[test]
    fn block_codec_contexts_fit_the_upstream_one_shot_estimates() {
        for size in [512, 128 * 1024, 1024 * 1024] {
            let raw = vec![b'A'; size];
            let mut output = vec![0; zstd_safe::compress_bound(size)];
            let mut writer = zstd_safe::CCtx::create();
            let n = writer
                .compress(output.as_mut_slice(), &raw, COMPRESSION_LEVEL)
                .unwrap();
            assert!(writer.sizeof() <= compression_workspace(size));
            let mut reader = zstd_safe::DCtx::create();
            assert_eq!(
                reader
                    .decompress(vec![0; size].as_mut_slice(), &output[..n])
                    .unwrap(),
                size
            );
            assert!(reader.sizeof() <= decompression_workspace());
        }
    }

    #[test]
    fn compressed_block_is_exactly_one_frame_of_the_declared_size() {
        let raw = b"fragment";
        let mut frame = vec![0; zstd_safe::compress_bound(raw.len())];
        let n = zstd_safe::compress(frame.as_mut_slice(), raw, COMPRESSION_LEVEL).unwrap();
        frame.truncate(n);
        let mut output = [0; 8];
        decode_block(&frame, &mut output).unwrap();
        assert_eq!(&output, raw);
        assert!(decode_block(&frame[..n - 1], &mut output).is_err());
        assert!(decode_block(&frame, &mut output[..7]).is_err());
        assert!(
            decode_block(&[frame.as_slice(), frame.as_slice()].concat(), &mut [0; 16]).is_err()
        );
    }

    fn fixture_record(ordinal: u64) -> FragmentRecord {
        FragmentRecord {
            ordinal,
            qname: format!("read-{ordinal}").into_bytes(),
            r1: RawTemplateRead {
                sequence: b"ACGT".to_vec(),
                quality: vec![63, 64, 65, 66],
                template_intervals: vec![RawInterval { start: 0, end: 4 }],
            },
            r2: Some(RawTemplateRead {
                sequence: b"TGCA".to_vec(),
                quality: vec![34, 35, 36, 37],
                template_intervals: vec![RawInterval { start: 0, end: 4 }],
            }),
            annotations: vec![ObservationAnnotation {
                role: ReadRole::R1,
                raw_start: 0,
                raw_end: 1,
            }],
            physical: PhysicalFragmentFacts::default(),
            state: MappingState::Unmapped,
            equal_best_distinct_identity: false,
            search_limited: false,
            representative: None,
            all_best: None,
            mapq_evidence: None,
            component_confidence: Vec::new(),
        }
    }

    fn mapped_fixture_record(ordinal: u64) -> FragmentRecord {
        let mut valid = fixture_record(ordinal);
        valid.state = MappingState::Mapped;
        valid.annotations[0].raw_start = 1;
        valid.annotations[0].raw_end = 2;
        valid.r2.as_mut().unwrap().template_intervals = vec![RawInterval { start: 3, end: 4 }];
        let r1 = RawObservationKey {
            role: ReadRole::R1,
            raw_offset: 0,
        };
        let r2 = RawObservationKey {
            role: ReadRole::R2,
            raw_offset: 3,
        };
        valid.representative = Some(RepresentativeAlignment {
            relation: FragmentRelation::SingleEnd,
            objective_score: 0,
            query_only_insertions: Vec::new(),
            segments: vec![RepresentativeSegment {
                contig_id: 0,
                orientation: GenomicOrientation::Forward,
                reference_range: 0..1,
                columns: vec![(
                    Some(RawAtom {
                        first: r1,
                        second: Some(r2),
                    }),
                    Some(0),
                )],
            }],
            transitions: Vec::new(),
        });
        let common = |raw, partner| RawReferenceInvariant {
            raw,
            contig_id: Some(0),
            reference_coordinate: Some(0),
            orientation: Some(GenomicOrientation::Forward),
            chemistry: None,
            same_physical: SamePhysicalInvariant::Paired(partner),
            primer: false,
            technical: false,
        };
        valid.all_best = Some(AllBestInvariant {
            raw_reference: vec![common(r1, r2), common(r2, r1)],
            endpoint_boundaries: [Some(0), Some(1)],
        });
        valid.component_confidence = vec![ComponentConfidence {
            assignment: ComponentAssignment {
                chemistry: ChemistryComparison::Dna,
                pieces: vec![ComponentAssignmentPiece {
                    shared_reference_range: None,
                    reference_range: 0..1,
                    raw_intervals: vec![
                        ComponentRawInterval {
                            role: ReadRole::R1,
                            interval: RawInterval { start: 0, end: 1 },
                        },
                        ComponentRawInterval {
                            role: ReadRole::R2,
                            interval: RawInterval { start: 3, end: 4 },
                        },
                    ],
                }],
            },
            evidence: ComponentMapqEvidence {
                placement: MapqEvidence {
                    unresolved_competitor: true,
                    ..MapqEvidence::new(0, None)
                },
                preserved_competitors: 0,
                changed_alone_competitors: 0,
                changed_with_others_competitors: 0,
            },
        }];
        valid
    }

    fn fixture_reference(root: &Path) -> CanonicalReference {
        let fasta = root.join("reference.fa");
        let prepared = root.join("reference");
        std::fs::write(&fasta, b">chr1\nACGTACGT\n").unwrap();
        crate::reference::test_support::prepare_reference_base(&fasta, &prepared).unwrap();
        CanonicalReference::open(&prepared).unwrap()
    }

    fn fixture_catalog(reference: &CanonicalReference) -> RunSemanticCatalog {
        RunSemanticCatalog::new(
            reference.reference_id(),
            AnalysisMode::Dna,
            LibraryMetadata {
                molecule_grouping: MoleculeGroupingPolicy::None,

                read_group: None,
                sample_label: Some("sample".to_owned()),
                library_label: None,
                platform: None,
                paired: true,
                end_intervals: FragmentEndIntervals::default(),
                adapter_candidates: Vec::new(),
            },
        )
        .unwrap()
    }

    #[test]
    fn rejected_header_does_not_create_the_artifact_or_parent() {
        let temp = tempfile::tempdir().unwrap();
        let reference = fixture_reference(temp.path());
        let memory = MemoryBudget::new(1024 * 1024).unwrap();
        let mut metadata =
            ArtifactMetadata::new(&fixture_catalog(&reference), &reference, &memory).unwrap();
        let before = memory.snapshot().current_bytes;

        let small = MemoryBudget::new(IO_BUFFER_BYTES).unwrap();
        let path = temp.path().join("small/mapping.citlali-fragments");
        assert!(matches!(
            ArtifactWriter::create(&path, &metadata, 512, &small),
            Err(ArtifactError::Resource(_))
        ));
        assert!(!path.exists());
        assert!(!path.parent().unwrap().exists());
        assert_eq!(small.snapshot().current_bytes, 0);

        metadata.contigs[0].name = "x".repeat(MAX_HEADER);
        let path = temp.path().join("oversized/mapping.citlali-fragments");
        let error = ArtifactWriter::create(&path, &metadata, 512, &memory)
            .err()
            .unwrap();
        assert_eq!(error.to_string(), "artifact header exceeds size limit");
        assert!(!path.exists());
        assert!(!path.parent().unwrap().exists());
        assert_eq!(memory.snapshot().current_bytes, before);
    }

    #[test]
    fn artifact_admission_tracks_buffers_and_returned_record_lifetime() {
        let temp = tempfile::tempdir().unwrap();
        let reference = fixture_reference(temp.path());
        let catalog = fixture_catalog(&reference);
        let path = temp.path().join("mapping.citlali-fragments");
        let mut expected = fixture_record(0);
        let read_len = 64 * 1024;
        expected.r1.sequence = vec![b'A'; read_len];
        expected.r1.quality = vec![63; read_len];
        expected.r1.template_intervals[0].end = read_len as u64;
        let encoded = owned_record_bytes(&expected);
        let block_bytes = 4 + encoded.len();
        // The successful case grants the codec its real workspace as well as
        // room for the simultaneous record, block, output and metadata.
        let memory =
            MemoryBudget::new(compression_workspace(block_bytes) + 4 * block_bytes).unwrap();
        let metadata = ArtifactMetadata::new(&catalog, &reference, &memory).unwrap();
        let mut writer = ArtifactWriter::create(&path, &metadata, 512, &memory).unwrap();
        drop(metadata);
        writer.push(&expected).unwrap();
        let summary = writer.complete().unwrap();
        assert_eq!(summary.mapping.fragments, 1);
        assert_eq!(memory.snapshot().current_bytes, 0);

        let mut reader = ArtifactReader::open(&path, &reference, &memory).unwrap();
        let retained = memory.snapshot().current_bytes;
        let record = reader.next_record().unwrap().unwrap();
        assert_eq!(*record, expected);
        assert!(memory.snapshot().current_bytes > retained);
        drop(reader);
        assert_eq!(memory.snapshot().current_bytes, record._memory.bytes());
        drop(record);
        assert_eq!(memory.snapshot().current_bytes, 0);
        assert!(memory.snapshot().peak_bytes <= memory.snapshot().limit_bytes);

        let header_budget = MemoryBudget::new(IO_BUFFER_BYTES).unwrap();
        assert!(matches!(
            ArtifactReader::open(&path, &reference, &header_budget)
                .err()
                .unwrap(),
            ArtifactError::Resource(_)
        ));
        assert_eq!(header_budget.snapshot().current_bytes, 0);
        let block_budget = MemoryBudget::new(retained + encoded.len() + 3).unwrap();
        let mut reader = ArtifactReader::open(&path, &reference, &block_budget).unwrap();
        assert!(matches!(
            reader.next_record().unwrap_err(),
            ArtifactError::Resource(_)
        ));
        drop(reader);
        assert_eq!(block_budget.snapshot().current_bytes, 0);
        let codec_budget = MemoryBudget::new(retained + encoded.len() + 4).unwrap();
        let mut reader = ArtifactReader::open(&path, &reference, &codec_budget).unwrap();
        assert!(matches!(
            reader.next_record().unwrap_err(),
            ArtifactError::Resource(_)
        ));
        drop(reader);
        assert_eq!(codec_budget.snapshot().current_bytes, 0);
        let record_budget =
            MemoryBudget::new(retained + encoded.len() + 4 + 2 * decompression_workspace())
                .unwrap();
        let mut reader = ArtifactReader::open(&path, &reference, &record_budget).unwrap();
        let error = reader.next_record().unwrap_err();
        assert!(matches!(error, ArtifactError::Resource(_)), "{error}");
        drop(reader);
        assert_eq!(record_budget.snapshot().current_bytes, 0);

        let failed_path = temp.path().join("failed.citlali-fragments");
        let mut writer = ArtifactWriter::create(
            &failed_path,
            &ArtifactMetadata::new(&catalog, &reference, &memory).unwrap(),
            512,
            &memory,
        )
        .unwrap();
        writer.push(&expected).unwrap();
        // Leave one byte less than the codec and worst-case output require.
        let required = compression_workspace(block_bytes) + zstd_safe::compress_bound(block_bytes);
        let hold = memory
            .reserve_now(memory.limit_bytes() - memory.snapshot().current_bytes - (required - 1))
            .unwrap();
        assert!(matches!(writer.complete(), Err(ArtifactError::Resource(_))));
        drop(hold);
        assert_eq!(memory.snapshot().current_bytes, 0);
    }

    #[test]
    fn reader_checks_structural_totals_without_recomputing_producer_statistics() {
        let temp = tempfile::tempdir().unwrap();
        let reference = fixture_reference(temp.path());
        let memory = MemoryBudget::new(1024 * 1024).unwrap();
        let metadata =
            ArtifactMetadata::new(&fixture_catalog(&reference), &reference, &memory).unwrap();

        // The writer emits a valid frame, stream digest and trailer checksum in
        // each case. Only the saved summary fields differ.
        for (name, accepted) in [("producer", true), ("fragments", false), ("states", false)] {
            let path = temp.path().join(format!("{name}.citlali-fragments"));
            let mut writer = ArtifactWriter::create(&path, &metadata, 512, &memory).unwrap();
            writer.push(&fixture_record(0)).unwrap();
            match name {
                "producer" => {
                    writer.tally.counts.molecule_keys = crate::fragment_record::MoleculeKeyCounts {
                        endpoint_unresolved: 1,
                        ..Default::default()
                    };
                    writer.tally.counts.reads_by_role.r1 += 1;
                }
                "fragments" => writer.tally.fragments += 1,
                "states" => writer.tally.states.swap(0, 1),
                _ => unreachable!(),
            }
            let saved = writer.complete().unwrap();

            let mut reader = ArtifactReader::open(&path, &reference, &memory).unwrap();
            assert!(reader.next_record().unwrap().is_some());
            let end = reader.next_record();
            if accepted {
                assert!(end.unwrap().is_none());
                assert_eq!(reader.into_summary(), Some(saved));
            } else {
                assert_eq!(end.unwrap_err().to_string(), "artifact summary mismatch");
            }
        }
    }

    #[test]
    fn prepared_frames_preserve_archive_bytes_across_chunk_and_block_boundaries() {
        let temp = tempfile::tempdir().unwrap();
        let reference = fixture_reference(temp.path());
        let catalog = fixture_catalog(&reference);
        let memory = MemoryBudget::new(8 * 1024 * 1024).unwrap();
        let metadata = ArtifactMetadata::new(&catalog, &reference, &memory).unwrap();
        let records: Vec<_> = (0..17).map(fixture_record).collect();
        let block_target = (4 + owned_record_bytes(&records[0]).len()) * 3;
        let direct = temp.path().join("direct.citlali-fragments");
        let chunked = temp.path().join("chunked.citlali-fragments");
        let mut writer = ArtifactWriter::create(&direct, &metadata, block_target, &memory).unwrap();
        for record in &records {
            writer.push(record).unwrap();
        }
        let expected = writer.complete().unwrap();

        let mut writer =
            ArtifactWriter::create(&chunked, &metadata, block_target, &memory).unwrap();
        for group in records.chunks(5) {
            let mut credit = MemoryAccount::new(&memory, 0);
            let mut frames = EncodedRecords::default();
            let mut counts = MappingSummary::default();
            for record in group {
                frames.push(record, &mut credit, 0).unwrap();
                counts.push(record, &catalog).unwrap();
            }
            assert!(credit.accounted_bytes >= frames.buffer.capacity());
            writer
                .push_chunk(group[0].ordinal, &frames, counts)
                .unwrap();
        }
        assert_eq!(writer.complete().unwrap(), expected);
        assert_eq!(
            std::fs::read(direct).unwrap(),
            std::fs::read(chunked).unwrap()
        );
    }

    #[test]
    fn artifact_owned_decode_preserves_wire_under_feasible_budgets() {
        let temp = tempfile::tempdir().unwrap();
        let reference = fixture_reference(temp.path());
        let catalog = fixture_catalog(&reference);
        let mut expected = fixture_record(0);
        expected.state = MappingState::Unmapped;
        let mut tally = MappingSummary::default();
        tally.push(&expected, &catalog).unwrap();
        let mut artifacts = Vec::new();
        for (index, limit) in [compression_workspace(512) + 128 * 1024, 1024 * 1024]
            .into_iter()
            .enumerate()
        {
            let memory = MemoryBudget::new(limit).unwrap();
            let path = temp.path().join(format!("{index}.citlali-fragments"));
            let metadata = ArtifactMetadata::new(&catalog, &reference, &memory).unwrap();
            let mut writer = ArtifactWriter::create(&path, &metadata, 512, &memory).unwrap();
            drop(metadata);
            writer.push(&expected).unwrap();
            let summary = writer.complete().unwrap();
            assert_eq!(summary.mapping, tally);
            let mut reader = ArtifactReader::open(&path, &reference, &memory).unwrap();
            assert_eq!(*reader.next_record().unwrap().unwrap(), expected);
            assert!(reader.next_record().unwrap().is_none());
            assert_eq!(reader.summary(), Some(&summary));
            let summary = reader.into_summary().unwrap();
            assert_eq!(summary.mapping.fragments, 1);
            assert_eq!(summary.mapping.states, [0, 1]);
            assert_eq!(summary.mapping.counts.molecule_keys.no_placement, 1);
            assert_eq!(memory.snapshot().current_bytes, 0);
            artifacts.push(std::fs::read(path).unwrap());
        }
        assert_eq!(artifacts[0], artifacts[1]);
        let owned_header = WireHeader {
            format_version: FORMAT_VERSION,
            catalog_json: catalog.encode_json().unwrap(),
            reference_identity: reference.reference_id().to_owned(),
            contigs: reference
                .contigs()
                .iter()
                .map(|c| ArtifactContig {
                    internal_id: c.internal_id,
                    name: c.name.clone(),
                    length: c.base_length,
                    m5: c.m5,
                })
                .collect(),
        };
        let borrowed = WireHeaderRef {
            format_version: FORMAT_VERSION,
            catalog_json: &owned_header.catalog_json,
            reference_identity: &owned_header.reference_identity,
            contigs: &owned_header.contigs,
        };
        let old_bytes = postcard::to_allocvec(&owned_header).unwrap();
        assert_eq!(postcard::to_allocvec(&borrowed).unwrap(), old_bytes);
        assert!(admission::header(&old_bytes).unwrap() >= catalog.owned_bytes());
    }

    #[test]
    fn reader_rejects_development_artifact_identifiers() {
        let temp = tempfile::tempdir().unwrap();
        let reference = fixture_reference(temp.path());
        let memory = MemoryBudget::new(1024 * 1024).unwrap();
        for magic in [b"CITLFRG1", b"CITLFRG2"] {
            let path = temp.path().join(std::str::from_utf8(magic).unwrap());
            std::fs::write(&path, magic).unwrap();
            let error = ArtifactReader::open(&path, &reference, &memory)
                .err()
                .unwrap();
            assert_eq!(error.to_string(), "invalid FragmentRecord artifact magic");
        }
    }

    #[test]
    fn another_format_version_requires_remapping() {
        let temp = tempfile::tempdir().unwrap();
        let reference = fixture_reference(temp.path());
        let memory = MemoryBudget::new(1024 * 1024).unwrap();
        let previous = FORMAT_VERSION - 1;
        let header = postcard::to_allocvec(&previous).unwrap();
        let mut bytes = MAGIC.to_vec();
        bytes.extend((header.len() as u32).to_le_bytes());
        bytes.extend(header);
        let path = temp.path().join("older");
        std::fs::write(&path, bytes).unwrap();
        let error = ArtifactReader::open(&path, &reference, &memory)
            .err()
            .unwrap();
        let error = error.to_string();
        assert!(error.contains(&format!(
            "uses format {previous}, but this CITLALI reads format {FORMAT_VERSION}"
        )));
        assert!(error.contains("map the FASTQs again"));
    }

    #[test]
    fn wire_preflight_rejects_truncated_sequence_hint_before_owned_decode() {
        let record = fixture_record(0);
        let mut bytes = postcard::to_allocvec(&record.ordinal).unwrap();
        bytes.extend(postcard::to_allocvec(&usize::MAX).unwrap());
        assert!(matches!(
            admission::record(&bytes).unwrap_err(),
            ArtifactError::Invalid(_)
        ));
        let bytes = owned_record_bytes(&record);
        let (owned, total) = admission::record(&bytes).unwrap();
        let decoded = decode_record(&bytes).unwrap();
        let actual = decoded.qname.capacity()
            + decoded.r1.sequence.capacity()
            + decoded.r1.quality.capacity()
            + decoded.r1.template_intervals.capacity() * std::mem::size_of::<RawInterval>()
            + decoded.r2.as_ref().unwrap().sequence.capacity()
            + decoded.r2.as_ref().unwrap().quality.capacity()
            + decoded.r2.as_ref().unwrap().template_intervals.capacity()
                * std::mem::size_of::<RawInterval>()
            + decoded.annotations.capacity() * std::mem::size_of::<ObservationAnnotation>();
        assert!(owned >= actual, "owned {owned}, actual {actual}");
        assert!(total >= owned);
    }

    #[test]
    fn validation_reserves_only_the_tables_it_makes() {
        let scratch = |record: &FragmentRecord| {
            let (owned, total) = admission::record(&owned_record_bytes(record)).unwrap();
            assert_eq!(total - owned, admission::validation_for_record(record));
            total - owned
        };
        let lengthen = |mut record: FragmentRecord, template: bool| {
            record.r1.sequence.resize(100_000, b'A');
            record.r1.quality.resize(100_000, 63);
            if template {
                record.r1.template_intervals[0].end = 100_000;
            }
            record.validate().unwrap();
            record
        };
        // An unplaced read needs no table, whatever its length.
        let unplaced = fixture_record(0);
        assert_eq!(
            scratch(&lengthen(unplaced.clone(), true)),
            scratch(&unplaced)
        );
        // Bases after the Template end, such as an adapter, need no entry.
        let mapped = mapped_fixture_record(0);
        assert_eq!(scratch(&lengthen(mapped.clone(), false)), scratch(&mapped));
        let entry = size_of::<Option<&RawReferenceInvariant>>();
        assert_eq!(
            scratch(&lengthen(mapped.clone(), true)) - scratch(&mapped),
            (100_000 - 4) * entry
        );
        assert_eq!(scratch(&mapped) - scratch(&unplaced), 8 * entry);
        // An interval past the read end is rejected without a larger request.
        let mut malformed = mapped.clone();
        malformed.r1.template_intervals[0].end = u64::MAX;
        assert_eq!(scratch(&malformed), scratch(&mapped));
        malformed.validate().unwrap_err();
    }

    fn owned_wire(record: &FragmentRecord) -> WireRecord {
        WireRecord {
            ordinal: record.ordinal,
            qname: record.qname.clone(),
            r1: record.r1.clone(),
            r2: record.r2.clone(),
            annotations: record.annotations.clone(),
            physical: record.physical,
            state: record.state,
            equal_best_distinct_identity: record.equal_best_distinct_identity,
            search_limited: record.search_limited,
            representative: record.representative.clone(),
            all_best: record.all_best.clone(),
            mapq_evidence: record.mapq_evidence,
            component_confidence: record.component_confidence.clone(),
        }
    }

    fn owned_record_bytes(record: &FragmentRecord) -> Vec<u8> {
        postcard::to_allocvec(&owned_wire(record)).unwrap()
    }

    #[test]
    fn wire_decode_rejects_inconsistent_owned_evidence() {
        let valid = mapped_fixture_record(0);
        admission::record(&owned_record_bytes(&valid)).unwrap();
        assert_eq!(decode_record(&owned_record_bytes(&valid)).unwrap(), valid);
        let reject = |record: &FragmentRecord, message: &str| {
            let error = decode_record(&owned_record_bytes(record)).unwrap_err();
            assert!(error.to_string().contains(message), "{error}");
        };
        let mut unfinished = fixture_record(0);
        unfinished.state = MappingState::Unmapped;
        unfinished.mapq_evidence = Some(MapqEvidence::new(0, None));
        reject(&unfinished, "MAPQ evidence");
        unfinished.mapq_evidence = None;
        unfinished.representative = valid.representative.clone();
        reject(&unfinished, "representative");
        unfinished.representative = None;
        unfinished.all_best = valid.all_best.clone();
        reject(&unfinished, "mapping evidence");
        let mut evidence = valid.clone();
        evidence.mapq_evidence = Some(MapqEvidence {
            unresolved_competitor: true,
            ..MapqEvidence::new(0, Some(-1))
        });
        admission::record(&owned_record_bytes(&evidence)).unwrap();
        assert_eq!(
            decode_record(&owned_record_bytes(&evidence)).unwrap(),
            evidence
        );
        evidence.mapq_evidence = Some(MapqEvidence::new(0, Some(1)));
        reject(
            &evidence,
            "fragment MAPQ competitor score exceeds the selected score",
        );
        evidence.mapq_evidence = Some(MapqEvidence::new(0, Some(0)));
        reject(&evidence, "conflicts with the placement tie");
        evidence.equal_best_distinct_identity = true;
        evidence.component_confidence[0].evidence.placement = MapqEvidence::new(0, Some(-1));
        assert_eq!(
            decode_record(&owned_record_bytes(&evidence)).unwrap(),
            evidence
        );
        evidence.mapq_evidence = Some(MapqEvidence::new(0, Some(-1)));
        reject(&evidence, "conflicts with the placement tie");
        evidence.mapq_evidence = None;
        assert_eq!(
            decode_record(&owned_record_bytes(&evidence)).unwrap(),
            evidence
        );
        evidence.equal_best_distinct_identity = false;
        evidence.component_confidence[0].evidence.placement = MapqEvidence::new(0, Some(0));
        reject(&evidence, "ties without a fragment placement tie");
        evidence.component_confidence[0].evidence.placement = MapqEvidence::new(0, Some(1));
        reject(
            &evidence,
            "component MAPQ competitor score exceeds the selected score",
        );
        // Rows that name no base must be rejected, not looked up.
        let far = |role, raw_offset| RawObservationKey { role, raw_offset };
        for raw_offset in [4, 1 << 32, u64::MAX] {
            let mut malformed = valid.clone();
            let rows = &mut malformed.all_best.as_mut().unwrap().raw_reference;
            rows[0].same_physical = SamePhysicalInvariant::Paired(far(ReadRole::R2, raw_offset));
            reject(&malformed, "reciprocal");
            let rows = &mut malformed.all_best.as_mut().unwrap().raw_reference;
            rows[0].raw = far(ReadRole::R1, raw_offset);
            reject(&malformed, "all-best evidence exceeds Template intervals");
            malformed.all_best = valid.all_best.clone();
            malformed.representative.as_mut().unwrap().segments[0].columns[0].0 = Some(RawAtom {
                first: far(ReadRole::R1, raw_offset),
                second: None,
            });
            reject(&malformed, "invalid owned raw atom");
        }
        let mut malformed = valid.clone();
        let rows = &mut malformed.all_best.as_mut().unwrap().raw_reference;
        rows.remove(1);
        reject(&malformed, "reciprocal");
        malformed = valid.clone();
        let rows = &mut malformed.all_best.as_mut().unwrap().raw_reference;
        rows[0].same_physical = SamePhysicalInvariant::Paired(rows[0].raw);
        reject(&malformed, "reciprocal");
        malformed = valid.clone();
        let segment = &mut malformed.representative.as_mut().unwrap().segments[0];
        segment.reference_range.end = 2;
        segment.columns.push(segment.columns[0]);
        reject(&malformed, "repeats raw evidence");
        // A single-end record has no R2 base to refer to.
        let mut single = valid.clone();
        single.r2 = None;
        single.component_confidence[0].assignment.pieces[0]
            .raw_intervals
            .pop();
        let atom = &mut single.representative.as_mut().unwrap().segments[0].columns[0].0;
        atom.as_mut().unwrap().second = None;
        reject(&single, "all-best evidence exceeds Template intervals");
        let rows = &mut single.all_best.as_mut().unwrap().raw_reference;
        rows.pop();
        reject(&single, "reciprocal");
        let rows = &mut single.all_best.as_mut().unwrap().raw_reference;
        rows[0].same_physical = SamePhysicalInvariant::Single;
        single.validate().unwrap();
        let rows = &mut single.all_best.as_mut().unwrap().raw_reference;
        rows.push(rows[0].clone());
        reject(&single, "all-best evidence repeats");
        let mut malformed = valid.clone();
        malformed.annotations[0].raw_end = 5;
        reject(&malformed, "annotation");
        malformed = valid.clone();
        let raw = &mut malformed.all_best.as_mut().unwrap().raw_reference;
        raw.push(raw[0].clone());
        reject(&malformed, "repeats");
        malformed = valid.clone();
        malformed.all_best.as_mut().unwrap().raw_reference[1].same_physical =
            SamePhysicalInvariant::Single;
        reject(&malformed, "reciprocal");
        malformed = valid.clone();
        malformed.all_best.as_mut().unwrap().raw_reference[1].reference_coordinate = Some(1);
        reject(&malformed, "reciprocal");
        malformed = valid.clone();
        malformed.representative.as_mut().unwrap().segments[0].columns[0] = (None, None);
        reject(&malformed, "empty representative column");
        malformed = valid.clone();
        malformed.representative.as_mut().unwrap().segments[0].columns[0].1 = Some(u64::MAX);
        reject(&malformed, "outside segment range");
    }

    #[test]
    fn input_order_does_not_change_validation_or_hide_reused_observations() {
        let mut record = mapped_fixture_record(0);
        let common = record.all_best.as_mut().unwrap();
        common.raw_reference.reverse();
        record.validate().unwrap();

        let placement = record.representative.as_mut().unwrap();
        let reused = placement.segments[0].columns[0].0.unwrap();
        placement.query_only_insertions.push(RawAtom {
            first: RawObservationKey {
                role: ReadRole::R1,
                raw_offset: 1,
            },
            second: None,
        });
        placement.query_only_insertions.push(reused);
        assert!(record
            .validate()
            .unwrap_err()
            .contains("repeats raw evidence"));
    }

    #[test]
    fn wire_decode_rejects_quality_outside_phred33_range() {
        for bad_qual in [0_u8, 32, 127, 255] {
            let mut r1_bad = fixture_record(0);
            r1_bad.r1.quality[0] = bad_qual;
            let error = decode_record(&owned_record_bytes(&r1_bad)).unwrap_err();
            assert!(
                matches!(error, ArtifactError::Invalid(ref msg) if msg.contains("Phred+33")),
                "expected Phred+33 error for r1 quality {bad_qual}, got: {error}"
            );

            let mut r2_bad = fixture_record(0);
            r2_bad.r2.as_mut().unwrap().quality[3] = bad_qual;
            let error = decode_record(&owned_record_bytes(&r2_bad)).unwrap_err();
            assert!(
                matches!(error, ArtifactError::Invalid(ref msg) if msg.contains("Phred+33")),
                "expected Phred+33 error for r2 quality {bad_qual}, got: {error}"
            );
        }
        let mut boundary_ok = fixture_record(0);
        boundary_ok.r1.quality = vec![33, 34, 125, 126];
        boundary_ok.r2.as_mut().unwrap().quality = vec![33, 73, 100, 126];
        assert_eq!(
            decode_record(&owned_record_bytes(&boundary_ok)).unwrap(),
            boundary_ok
        );
    }

    #[test]
    fn wire_decode_rejects_non_iupac_sequence() {
        for bad_base in [0_u8, b'X', b'U', b'!'] {
            let mut bad = fixture_record(0);
            bad.r1.sequence[0] = bad_base;
            let error = decode_record(&owned_record_bytes(&bad)).unwrap_err();
            assert!(
                matches!(error, ArtifactError::Invalid(ref msg) if msg.contains("IUPAC")),
                "expected IUPAC error for byte {bad_base}, got: {error}"
            );
        }

        let mut lowercase_ok = fixture_record(0);
        lowercase_ok.r1.sequence = b"acgt".to_vec();
        lowercase_ok.r2.as_mut().unwrap().sequence = b"rysw".to_vec();
        assert_eq!(
            decode_record(&owned_record_bytes(&lowercase_ok)).unwrap(),
            lowercase_ok
        );
    }

    #[test]
    fn artifact_reader_rejects_out_of_bounds_contig_and_reference_coordinates() {
        let temp = tempfile::tempdir().unwrap();
        let reference = fixture_reference(temp.path()); // chr1 length = 8
        let catalog = fixture_catalog(&reference);
        let memory = MemoryBudget::new(1024 * 1024).unwrap();
        let write_and_read = |name: &str, record: &FragmentRecord| -> Result<FragmentRecord> {
            let path = temp.path().join(format!("{name}.citlali-fragments"));
            let metadata = ArtifactMetadata::new(&catalog, &reference, &memory)?;
            let mut writer = ArtifactWriter::create(&path, &metadata, 512, &memory)?;
            drop(metadata);
            writer.push(record)?;
            writer.complete()?;
            let mut reader = ArtifactReader::open(&path, &reference, &memory)?;
            Ok(reader.next_record()?.unwrap().record)
        };

        // End-of-contig aligned base (coordinate 7, reference_after == 8) must succeed.
        let mut end_ok = mapped_fixture_record(0);
        let seg = &mut end_ok.representative.as_mut().unwrap().segments[0];
        seg.reference_range = 7..8;
        seg.columns[0].1 = Some(7);
        end_ok.component_confidence[0].assignment.pieces[0].reference_range = 7..8;
        let common = end_ok.all_best.as_mut().unwrap();
        for raw in &mut common.raw_reference {
            raw.reference_coordinate = Some(7);
        }
        common.endpoint_boundaries = [Some(7), Some(8)];
        assert_eq!(write_and_read("end_ok", &end_ok).unwrap(), end_ok);

        // Unknown contig_id in representative segment.
        let mut bad_contig = mapped_fixture_record(0);
        bad_contig.representative.as_mut().unwrap().segments[0].contig_id = 1;
        let err = write_and_read("bad_contig", &bad_contig).unwrap_err();
        assert!(
            matches!(err, ArtifactError::Invalid(ref msg) if msg.contains("unknown contig ID")),
            "{err}"
        );

        // Representative segment reference_range exceeds contig length (8).
        let mut bad_seg_range = mapped_fixture_record(0);
        let seg = &mut bad_seg_range.representative.as_mut().unwrap().segments[0];
        seg.reference_range = 7..9;
        seg.columns[0].1 = Some(8);
        bad_seg_range.component_confidence[0].assignment.pieces[0].reference_range = 7..9;
        let err = write_and_read("bad_seg_range", &bad_seg_range).unwrap_err();
        assert!(
            matches!(err, ArtifactError::Invalid(ref msg) if msg.contains("exceeds contig length")),
            "{err}"
        );

        // All-best raw_reference coordinate == contig_len (out of bounds for 0..8).
        let mut bad_raw_coord = mapped_fixture_record(0);
        for raw in &mut bad_raw_coord.all_best.as_mut().unwrap().raw_reference {
            raw.reference_coordinate = Some(8);
        }
        let err = write_and_read("bad_raw_coord", &bad_raw_coord).unwrap_err();
        assert!(
            matches!(err, ArtifactError::Invalid(ref msg) if msg.contains("exceeds contig length")),
            "{err}"
        );

        // All-best boundary reference_after == contig_len + 1 (out of bounds for 0..=8).
        let mut bad_boundary = mapped_fixture_record(0);
        bad_boundary.all_best.as_mut().unwrap().endpoint_boundaries[1] = Some(9);
        let err = write_and_read("bad_boundary", &bad_boundary).unwrap_err();
        assert!(
            matches!(err, ArtifactError::Invalid(ref msg) if msg.contains("exceeds contig length")),
            "{err}"
        );

        // A saved endpoint must use the contig of the selected raw observation.
        let mut bad_boundary_contig = mapped_fixture_record(0);
        let common = bad_boundary_contig.all_best.as_mut().unwrap();
        for raw in &mut common.raw_reference {
            raw.contig_id = None;
            raw.reference_coordinate = None;
        }
        let err = write_and_read("bad_boundary_contig", &bad_boundary_contig).unwrap_err();
        assert!(
            matches!(err, ArtifactError::Invalid(ref msg) if msg.contains("boundary coordinate lacks contig ID")),
            "{err}"
        );
    }

    #[test]
    fn borrowed_wire_matches_owned_wire_and_reuses_record_buffer() {
        let record = fixture_record(0);
        record.validate().unwrap();
        let expected = owned_record_bytes(&record);
        let mut encoded = Vec::with_capacity(expected.len() + 64);
        let capacity = encoded.capacity();

        encode_record_into(&record, &mut encoded).unwrap();
        assert_eq!(encoded, expected);
        assert_eq!(encoded.capacity(), capacity);
        assert_eq!(decode_record(&encoded).unwrap(), record);

        encode_record_into(&record, &mut encoded).unwrap();
        assert_eq!(encoded, expected);
        assert_eq!(encoded.capacity(), capacity);
    }

    #[test]
    fn rejects_compressed_block_with_wrong_decoded_length() {
        let temp = tempfile::tempdir().unwrap();
        let reference = fixture_reference(temp.path());
        let catalog = fixture_catalog(&reference);
        let path = temp.path().join("mapping.citlali-fragments");
        let memory = MemoryBudget::new(1024 * 1024).unwrap();
        let metadata = ArtifactMetadata::new(&catalog, &reference, &memory).unwrap();
        let mut writer = ArtifactWriter::create(&path, &metadata, 512, &memory).unwrap();
        // A single short record may be stored verbatim. Exercise the compressed path.
        for ordinal in 0..4 {
            writer.push(&fixture_record(ordinal)).unwrap();
        }
        writer.complete().unwrap();

        let mut bytes = std::fs::read(&path).unwrap();
        let field = |start| u32::from_le_bytes(bytes[start..start + 4].try_into().unwrap());
        let block = 12 + field(8) as usize;
        assert_eq!(&bytes[block..block + 4], BLOCK);
        let stored = field(block + 24);
        let decoded = field(block + 28);
        assert!(stored < decoded);
        let wrong = decoded + 1;
        bytes[block + 28..block + 32].copy_from_slice(&wrong.to_le_bytes());
        std::fs::write(&path, bytes).unwrap();

        let mut reader = ArtifactReader::open(&path, &reference, &memory).unwrap();
        let error = reader.next_record().unwrap_err().to_string();
        assert!(
            error.contains("artifact block compression length mismatch"),
            "{error}"
        );
    }
}
