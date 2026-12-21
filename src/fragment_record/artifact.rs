//! Durable, sequential FragmentRecord artifact (".citlali-fragments").
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use super::summary::{adapter_effective_source, MappingTally};
use crate::fragment_record::{
    AllBestInvariant, CapturedFragmentRecord, ComponentConfidence, FragmentRecord, MappingState,
    MappingSummary, MapqEvidence, MapqStatus, MoleculeKeyDerivability, ObservationAnnotation,
    PhysicalFragmentFacts, RawTemplateRead, RepresentativeAlignment, RunSemanticCatalog,
    SearchDiagnostics,
};
use crate::input::FragmentId;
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
pub const FORMAT_VERSION: u32 = 1;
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
        match error {
            crate::fragment_record::summary::TallyError::Resource(error) => Self::Resource(error),
            crate::fragment_record::summary::TallyError::Overflow(field) => {
                Self::Invalid(format!("mapping summary counter overflow: {field}"))
            }
        }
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
    mapq_model_identity: String,
}

#[derive(Serialize)]
struct WireHeaderRef<'a> {
    format_version: u32,
    catalog_json: &'a [u8],
    reference_identity: &'a str,
    contigs: &'a [ArtifactContig],
    mapq_model_identity: &'a str,
}

pub struct ArtifactMetadata {
    pub catalog: RunSemanticCatalog,
    pub contigs: Vec<ArtifactContig>,
    pub mapq_model_identity: String,
    _memory: Option<MemoryCredit>,
}
impl ArtifactMetadata {
    pub fn new(
        catalog: &RunSemanticCatalog,
        reference: &CanonicalReference,
        mapq_model_identity: &str,
        memory: &MemoryBudget,
    ) -> Result<Self> {
        if catalog.reference_identity() != reference.reference_id() {
            return Err(err("reference identity differs from catalog"));
        }
        if mapq_model_identity.is_empty() {
            return Err(err("MAPQ model identity is empty"));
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
                    .and_then(|v| v.checked_add(mapq_model_identity.len()))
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
            mapq_model_identity: mapq_model_identity.to_owned(),
            _memory: Some(_memory),
        })
    }
    fn owned_bytes(&self) -> usize {
        self.catalog
            .owned_bytes()
            .saturating_add(self.mapq_model_identity.capacity())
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
        if header.format_version != FORMAT_VERSION {
            return Err(err(
                "unsupported FragmentRecord artifact format; remap with the current version",
            ));
        }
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
        if header.mapq_model_identity.is_empty() {
            return Err(err("MAPQ model identity is empty"));
        }
        Ok(Self {
            catalog,
            contigs: header.contigs,
            mapq_model_identity: header.mapq_model_identity,
            _memory: None,
        })
    }
}

// The versioned wire type is explicit; runtime semantics and validation stay separate.
#[derive(Deserialize)]
#[cfg_attr(test, derive(Serialize))]
struct WireRecord {
    fragment_id: FragmentId,
    global_ordinal: u64,
    qname: Vec<u8>,
    r1: RawTemplateRead,
    r2: Option<RawTemplateRead>,
    annotations: Vec<ObservationAnnotation>,
    physical: PhysicalFragmentFacts,
    state: MappingState,
    equal_best_distinct_identity: bool,
    search: SearchDiagnostics,
    #[serde(with = "compact::representative")]
    representative: Option<RepresentativeAlignment>,
    #[serde(with = "compact::common")]
    all_best: Option<AllBestInvariant>,
    mapq_status: MapqStatus,
    mapq_evidence: Option<MapqEvidence>,
    component_confidence: Vec<ComponentConfidence>,
}

#[derive(Serialize)]
struct WireRecordRef<'a> {
    fragment_id: FragmentId,
    global_ordinal: u64,
    qname: &'a Vec<u8>,
    r1: &'a RawTemplateRead,
    r2: &'a Option<RawTemplateRead>,
    annotations: &'a Vec<ObservationAnnotation>,
    physical: PhysicalFragmentFacts,
    state: MappingState,
    equal_best_distinct_identity: bool,
    search: SearchDiagnostics,
    #[serde(with = "compact::representative")]
    representative: &'a Option<RepresentativeAlignment>,
    #[serde(with = "compact::common")]
    all_best: &'a Option<AllBestInvariant>,
    mapq_status: MapqStatus,
    mapq_evidence: &'a Option<MapqEvidence>,
    component_confidence: &'a Vec<ComponentConfidence>,
}
impl<'a> From<&'a FragmentRecord> for WireRecordRef<'a> {
    fn from(r: &'a FragmentRecord) -> Self {
        Self {
            fragment_id: r.fragment_id,
            global_ordinal: r.global_ordinal,
            qname: &r.qname,
            r1: &r.r1,
            r2: &r.r2,
            annotations: &r.annotations,
            physical: r.physical,
            state: r.state,
            equal_best_distinct_identity: r.equal_best_distinct_identity,
            search: r.search,
            representative: &r.representative,
            all_best: &r.all_best,
            mapq_status: r.mapq_status,
            mapq_evidence: &r.mapq_evidence,
            component_confidence: &r.component_confidence,
        }
    }
}
impl From<WireRecord> for FragmentRecord {
    fn from(r: WireRecord) -> Self {
        Self {
            fragment_id: r.fragment_id,
            global_ordinal: r.global_ordinal,
            qname: r.qname,
            r1: r.r1,
            r2: r.r2,
            annotations: r.annotations,
            physical: r.physical,
            state: r.state,
            equal_best_distinct_identity: r.equal_best_distinct_identity,
            search: r.search,
            representative: r.representative,
            all_best: r.all_best,
            mapq_status: r.mapq_status,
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
    pub logical_input_identity: [u8; 32],
    pub total_fragments: u64,
    pub artifact_integrity: [u8; 32],
    pub mapping_states: [u64; 2],
    pub mapping: MappingSummary,
}

impl ArtifactSummary {
    pub(crate) fn owned_bytes(&self) -> usize {
        self.mapping.owned_bytes()
    }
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

pub struct ArtifactWriter {
    path: PathBuf,
    out: BufWriter<tempfile::NamedTempFile>,
    artifact_hash: Sha256,
    tally: MappingTally,
    block: Vec<u8>,
    record_buffer: Vec<u8>,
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
        let parent = path.parent().ok_or("artifact path has no parent")?;
        std::fs::create_dir_all(parent).map_err(err)?;
        let temp = tempfile::NamedTempFile::new_in(parent).map_err(err)?;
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
            mapq_model_identity: &metadata.mapq_model_identity,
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
        let mut out = BufWriter::with_capacity(IO_BUFFER_BYTES, temp);
        let mut artifact_hash = Sha256::new();
        let length = (header.len() as u32).to_le_bytes();
        for bytes in [MAGIC.as_slice(), length.as_slice(), header.as_slice()] {
            out.write_all(bytes).map_err(err)?;
            artifact_hash.update(bytes);
        }
        drop(header);
        drop(catalog_json);
        account
            .ensure(metadata_bytes)
            .map_err(ArtifactError::Resource)?;
        Ok(Self {
            path: path.to_owned(),
            out,
            artifact_hash,
            tally: MappingTally::new(memory),
            block: Vec::new(),
            record_buffer: Vec::new(),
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
        if record.global_ordinal != self.tally.fragments() {
            return Err(err("FragmentRecord ordinals must be contiguous"));
        }
        Ok(())
    }

    fn write_record(&mut self, record: &FragmentRecord) -> Result<MoleculeKeyDerivability> {
        record.validate_catalog(&self.catalog)?;
        let wire = WireRecordRef::from(record);
        let encoded_len = match postcard::to_slice(&wire, &mut self.record_buffer) {
            Ok(bytes) => bytes.len(),
            Err(postcard::Error::SerializeBufferFull) => {
                // Keep the initialized slice for the next record. Recount only
                // when the previously admitted space is too small.
                let length = wire_size(&wire)?;
                if length > MAX_RECORD {
                    return Err(err("FragmentRecord exceeds wire size limit"));
                }
                grow_buffer(
                    &mut self.record_buffer,
                    length,
                    &mut self.account,
                    self.metadata_bytes
                        .checked_add(self.block.capacity())
                        .ok_or("artifact allocation overflow")?,
                )?;
                postcard::to_slice(&wire, &mut self.record_buffer)
                    .map_err(err)?
                    .len()
            }
            Err(error) => return Err(err(error)),
        };
        let extra = 4usize
            .checked_add(encoded_len)
            .ok_or("record size overflow")?;
        if extra > MAX_BLOCK {
            return Err(err("FragmentRecord exceeds block limit"));
        }
        if !self.block.is_empty() && self.block.len() + extra > self.target_bytes {
            self.flush_block()?;
        }
        if self.block_count == 0 {
            self.block_first = record.global_ordinal;
        }
        let old_length = self.block.len();
        let new_length = old_length
            .checked_add(extra)
            .ok_or("artifact block allocation overflow")?;
        grow_buffer(
            &mut self.block,
            new_length,
            &mut self.account,
            self.metadata_bytes
                .checked_add(self.record_buffer.capacity())
                .ok_or("artifact allocation overflow")?,
        )?;
        let derivability = match self
            .tally
            .push(record, &self.catalog)
            .map_err(ArtifactError::from)
        {
            Ok(derivability) => derivability,
            Err(error) => {
                self.block.truncate(old_length);
                return Err(error);
            }
        };
        self.block[old_length..old_length + 4].copy_from_slice(&(encoded_len as u32).to_le_bytes());
        self.block[old_length + 4..].copy_from_slice(&self.record_buffer[..encoded_len]);
        self.block_count += 1;
        Ok(derivability)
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
        let last = self.tally.fragments() - 1;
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
    pub fn complete(mut self) -> Result<(ArtifactSummary, MemoryCredit)> {
        self.flush_block()?;
        self.block = Vec::new();
        self.record_buffer = Vec::new();
        self.account
            .ensure(self.metadata_bytes)
            .map_err(ArtifactError::Resource)?;
        let (logical_input_identity, mapping, summary_credit) = self
            .tally
            .finish(&self.catalog)
            .map_err(ArtifactError::Resource)?;
        let summary = ArtifactSummary {
            logical_input_identity,
            total_fragments: mapping.fragments,
            artifact_integrity: digest(&self.artifact_hash),
            mapping_states: mapping.states,
            mapping,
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
        let temp = self.out.into_inner().map_err(err)?;
        temp.as_file().sync_all().map_err(err)?;
        temp.persist(&self.path).map_err(err)?;
        Ok((summary, summary_credit))
    }
}

pub struct ArtifactReader {
    input: BufReader<File>,
    metadata: ArtifactMetadata,
    hash: Sha256,
    block: Vec<u8>,
    cursor: usize,
    block_remaining: u32,
    tally: MappingTally,
    summary: Option<(ArtifactSummary, MemoryCredit)>,
    memory: MemoryBudget,
    account: MemoryAccount,
    metadata_bytes: usize,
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
        let mut input = BufReader::with_capacity(IO_BUFFER_BYTES, File::open(path).map_err(err)?);
        let mut magic = [0u8; 8];
        input.read_exact(&mut magic).map_err(err)?;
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
            metadata,
            hash,
            block: Vec::new(),
            cursor: 0,
            block_remaining: 0,
            tally: MappingTally::new(memory),
            summary: None,
            memory: memory.clone(),
            account,
            metadata_bytes,
        })
    }
    pub fn metadata(&self) -> &ArtifactMetadata {
        &self.metadata
    }
    pub fn summary(&self) -> Option<&ArtifactSummary> {
        self.summary.as_ref().map(|(summary, _)| summary)
    }
    pub(crate) fn into_summary(self) -> Option<(ArtifactSummary, MemoryCredit)> {
        self.summary
    }
    pub fn next_record(&mut self) -> Result<Option<AdmittedFragmentRecord>> {
        Ok(self
            .next_record_with_molecule_key()?
            .map(|(record, _)| record))
    }

    pub(crate) fn next_record_with_molecule_key(
        &mut self,
    ) -> Result<Option<(AdmittedFragmentRecord, MoleculeKeyDerivability)>> {
        if self.summary.is_some() {
            return Ok(None);
        }
        if self.block_remaining == 0 {
            self.block = Vec::new();
            self.account
                .ensure(self.metadata_bytes)
                .map_err(ArtifactError::Resource)?;
            let mut tag = [0u8; 4];
            self.input
                .read_exact(&mut tag)
                .map_err(|_| err("truncated artifact block or trailer"))?;
            if &tag == END {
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
                let mut summary_credit = self
                    .memory
                    .reserve_now(admission::summary(&bytes)?)
                    .map_err(ArtifactError::Resource)?;
                let summary: ArtifactSummary = postcard::from_bytes(&bytes).map_err(err)?;
                let sources = self.metadata.catalog.sources();
                if summary.total_fragments != self.tally.fragments()
                    || summary.artifact_integrity != digest(&self.hash)
                    || summary.logical_input_identity != self.tally.logical_input_identity()
                    || summary.mapping_states != self.tally.states()
                    || summary.mapping.fragments != self.tally.fragments()
                    || summary.mapping.states != self.tally.states()
                    || summary.mapping.counts != *self.tally.counts()
                    || !summary
                        .mapping
                        .policies
                        .iter()
                        .eq(sources.iter().map(|source| &source.policies))
                    || summary.mapping.adapter.len() != sources.len()
                    || summary
                        .mapping
                        .adapter
                        .iter()
                        .zip(sources)
                        .any(|(adapter, source)| {
                            adapter.source_id != source.source_id
                                || adapter.effective_source != adapter_effective_source(source)
                                || adapter.candidates != source.adapter_candidates
                        })
                {
                    return Err(err("artifact summary mismatch"));
                }
                let mut extra = [0u8; 1];
                if self.input.read(&mut extra).map_err(err)? != 0 {
                    return Err(err("trailing artifact bytes"));
                }
                drop(bytes);
                drop(
                    summary_credit
                        .split_off_bytes(summary_credit.bytes() - summary.owned_bytes())
                        .expect("admission covers the owned summary"),
                );
                self.tally = MappingTally::new(&self.memory);
                self.summary = Some((summary, summary_credit));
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
                || first != self.tally.fragments()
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
            grow_buffer(
                &mut self.block,
                decoded_len,
                &mut self.account,
                self.metadata_bytes,
            )?;
            let mut compressed = if stored_len < decoded_len {
                Some(codec_buffer(
                    &self.memory,
                    stored_len,
                    decompression_workspace(),
                )?)
            } else {
                None
            };
            let payload = compressed
                .as_mut()
                .map_or(self.block.as_mut_slice(), |(bytes, _)| bytes.as_mut_slice());
            self.input.read_exact(payload).map_err(err)?;
            if crc32fast::hash(payload) != crc {
                return Err(err("artifact block checksum mismatch"));
            }
            self.hash.update(tag);
            self.hash.update(fields);
            self.hash.update(payload);
            if let Some((compressed, _)) = &compressed {
                decode_block(compressed, &mut self.block)?;
            }
            self.cursor = 0;
            self.block_remaining = count;
        }
        let length_end = self.cursor.checked_add(4).ok_or("block length overflow")?;
        let length: [u8; 4] = self
            .block
            .get(self.cursor..length_end)
            .ok_or("truncated record length")?
            .try_into()
            .map_err(err)?;
        let n = u32::from_le_bytes(length) as usize;
        let end = length_end.checked_add(n).ok_or("record length overflow")?;
        if n > MAX_RECORD {
            return Err(err("record exceeds size limit"));
        }
        let encoded = self.block.get(length_end..end).ok_or("truncated record")?;
        let (owned_bytes, record_bytes) = admission::record(encoded)?;
        let mut credit = self
            .memory
            .reserve_now(record_bytes)
            .map_err(ArtifactError::Resource)?;
        let record = decode_record(encoded)?;
        record.validate_catalog(&self.metadata.catalog)?;
        record.validate_reference_bounds(&self.metadata.contigs)?;
        if record.global_ordinal != self.tally.fragments() {
            return Err(err("artifact record ordinal mismatch"));
        }
        self.cursor = end;
        self.block_remaining -= 1;
        if self.block_remaining == 0 && self.cursor != self.block.len() {
            return Err(err("artifact block has trailing bytes"));
        }
        let derivability = self.tally.push(&record, &self.metadata.catalog)?;
        drop(
            credit
                .split_off_bytes(record_bytes - owned_bytes)
                .expect("admission covers owned decode"),
        );
        Ok(Some((
            AdmittedFragmentRecord {
                record,
                _memory: credit,
            },
            derivability,
        )))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment_record::{
        AnalysisMode, BaseEvent, BoundaryInvariant, ChemistryComparison, ComponentAssignment,
        ComponentAssignmentPiece, ComponentMapqEvidence, ComponentRawInterval, EditRun,
        EvidenceRole, FragmentRelation, GenomicOrientation, MappingPolicyProvenance,
        MoleculeGroupingPolicy, PolicyIdentity, RawAtom, RawInterval, RawObservationKey,
        RawReferenceInvariant, RepresentativeSegment, SamePhysicalInvariant, SourceCatalogEntry,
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

    fn fixture_record(global_ordinal: u64) -> FragmentRecord {
        let fragment_id = serde_json::from_value(serde_json::json!({
            "source_id": 7,
            "source_ordinal": global_ordinal,
        }))
        .unwrap();
        FragmentRecord {
            fragment_id,
            global_ordinal,
            qname: format!("read-{global_ordinal}").into_bytes(),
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
                primer: true,
                technical: false,
                terminal_technical: false,
            }],
            physical: PhysicalFragmentFacts::default(),
            state: MappingState::Unmapped,
            equal_best_distinct_identity: false,
            search: Default::default(),
            representative: None,
            all_best: None,
            mapq_status: MapqStatus::NotApplicable,
            mapq_evidence: None,
            component_confidence: Vec::new(),
        }
    }

    fn mapped_fixture_record(global_ordinal: u64) -> FragmentRecord {
        let mut valid = fixture_record(global_ordinal);
        valid.state = MappingState::Mapped;
        valid.mapq_status = MapqStatus::Uncalibrated;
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
                edit_runs: vec![EditRun {
                    event: BaseEvent::Exact,
                    length: 1,
                }],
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
            segment_piece_counts: Some(vec![1]),
            transitions: Some(Vec::new()),
            raw_reference: vec![common(r1, r2), common(r2, r1)],
            boundaries: vec![BoundaryInvariant {
                atom: RawAtom {
                    first: r1,
                    second: Some(r2),
                },
                contig_id: Some(0),
                reference_before: Some(0),
                reference_after: Some(1),
                orientation: Some(GenomicOrientation::Forward),
            }],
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
            mapq_status: MapqStatus::Uncalibrated,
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
        let policy = || PolicyIdentity {
            name: "test".to_owned(),
            parameters: [0; 32],
        };
        RunSemanticCatalog::new(
            reference.reference_id(),
            AnalysisMode::Dna,
            vec![SourceCatalogEntry {
                molecule_grouping: MoleculeGroupingPolicy::None,
                source_id: 7,
                sample_id: 1,
                library_id: 1,
                read_group: None,
                sample_label: Some("sample".to_owned()),
                library_label: None,
                roles: vec![EvidenceRole::R1, EvidenceRole::R2],
                policies: MappingPolicyProvenance {
                    calibration: None,
                    fragment_interpretation: policy(),
                    annotation: policy(),
                    search: policy(),
                    alignment: policy(),
                    decision: policy(),
                    validity_floor: policy(),
                    mapq_policy: policy(),
                    base_event_schema: policy(),
                },
                adapter_candidates: Vec::new(),
            }],
        )
        .unwrap()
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
        let metadata = ArtifactMetadata::new(&catalog, &reference, "test", &memory).unwrap();
        let mut writer = ArtifactWriter::create(&path, &metadata, 512, &memory).unwrap();
        drop(metadata);
        writer.push(&expected).unwrap();
        let (summary, summary_credit) = writer.complete().unwrap();
        assert_eq!(summary.total_fragments, 1);
        drop(summary);
        drop(summary_credit);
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
            &ArtifactMetadata::new(&catalog, &reference, "test", &memory).unwrap(),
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
        assert!(!failed_path.exists());
        assert_eq!(memory.snapshot().current_bytes, 0);
        assert_eq!(std::fs::read_dir(temp.path()).unwrap().count(), 3);
    }

    #[test]
    fn abandoned_or_failed_artifact_does_not_publish() {
        let temp = tempfile::tempdir().unwrap();
        let reference = fixture_reference(temp.path());
        let memory = MemoryBudget::new(1024 * 1024).unwrap();
        let metadata =
            ArtifactMetadata::new(&fixture_catalog(&reference), &reference, "test", &memory)
                .unwrap();
        let output = tempfile::tempdir().unwrap();
        let path = output.path().join("mapping.citlali-fragments");
        let start = || ArtifactWriter::create(&path, &metadata, 512, &memory).unwrap();

        std::fs::write(&path, b"existing").unwrap();
        let mut writer = start();
        writer.push(&fixture_record(0)).unwrap();
        drop(writer);
        assert_eq!(std::fs::read(&path).unwrap(), b"existing");
        assert_eq!(std::fs::read_dir(output.path()).unwrap().count(), 1);

        start().complete().unwrap();
        assert!(std::fs::read(&path).unwrap().starts_with(MAGIC));
        std::fs::remove_file(&path).unwrap();
        std::fs::create_dir(&path).unwrap();
        let marker = path.join("keep");
        std::fs::write(&marker, b"keep").unwrap();
        assert!(start().complete().is_err());
        assert_eq!(std::fs::read(marker).unwrap(), b"keep");
        assert_eq!(std::fs::read_dir(output.path()).unwrap().count(), 1);
    }

    #[test]
    fn artifact_owned_decode_preserves_wire_under_feasible_budgets() {
        let temp = tempfile::tempdir().unwrap();
        let reference = fixture_reference(temp.path());
        let catalog = fixture_catalog(&reference);
        let mut expected = fixture_record(0);
        expected.state = MappingState::Unmapped;
        let tally_memory = MemoryBudget::new(IO_BUFFER_BYTES).unwrap();
        let mut tally = MappingTally::new(&tally_memory);
        tally.push(&expected, &catalog).unwrap();
        let (logical_input_identity, mapping, tally_credit) = tally.finish(&catalog).unwrap();
        assert_eq!(
            logical_input_identity,
            [
                0xdd, 0x79, 0x70, 0x44, 0xd0, 0x21, 0xc8, 0xe0, 0xec, 0xb6, 0x9a, 0x65, 0x09, 0x96,
                0xa7, 0x64, 0x39, 0x5d, 0x25, 0xdb, 0xe5, 0xf6, 0x2e, 0xe5, 0x2d, 0xb5, 0x6b, 0xcf,
                0xa8, 0xda, 0x3b, 0x93,
            ],
        );
        assert_eq!(tally_memory.snapshot().current_bytes, tally_credit.bytes());
        assert!(tally_credit.bytes() > 0);
        let mut artifacts = Vec::new();
        for (index, limit) in [compression_workspace(512) + 128 * 1024, 1024 * 1024]
            .into_iter()
            .enumerate()
        {
            let memory = MemoryBudget::new(limit).unwrap();
            let path = temp.path().join(format!("{index}.citlali-fragments"));
            let metadata = ArtifactMetadata::new(&catalog, &reference, "test", &memory).unwrap();
            let mut writer = ArtifactWriter::create(&path, &metadata, 512, &memory).unwrap();
            drop(metadata);
            writer.push(&expected).unwrap();
            let (summary, credit) = writer.complete().unwrap();
            assert_eq!(summary.logical_input_identity, logical_input_identity);
            assert_eq!(summary.mapping, mapping);
            let mut reader = ArtifactReader::open(&path, &reference, &memory).unwrap();
            assert_eq!(*reader.next_record().unwrap().unwrap(), expected);
            assert!(reader.next_record().unwrap().is_none());
            assert_eq!(reader.summary(), Some(&summary));
            drop(summary);
            drop(credit);
            let (summary, credit) = reader.into_summary().unwrap();
            assert_eq!(summary.total_fragments, 1);
            assert_eq!(summary.mapping_states, [0, 1]);
            assert_eq!(summary.mapping.counts.molecule_keys.no_placement, 1);
            assert_eq!(memory.snapshot().current_bytes, credit.bytes());
            assert_eq!(credit.bytes(), summary.owned_bytes());
            drop(summary);
            drop(credit);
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
            mapq_model_identity: "test".to_owned(),
        };
        let borrowed = WireHeaderRef {
            format_version: FORMAT_VERSION,
            catalog_json: &owned_header.catalog_json,
            reference_identity: &owned_header.reference_identity,
            contigs: &owned_header.contigs,
            mapq_model_identity: &owned_header.mapq_model_identity,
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
    fn unsupported_header_version_requires_remapping() {
        let temp = tempfile::tempdir().unwrap();
        let reference = fixture_reference(temp.path());
        let catalog = fixture_catalog(&reference);
        let memory = MemoryBudget::new(1024 * 1024).unwrap();
        let metadata = ArtifactMetadata::new(&catalog, &reference, "test", &memory).unwrap();
        let header = WireHeader {
            format_version: FORMAT_VERSION + 1,
            mapq_model_identity: metadata.mapq_model_identity.clone(),
            reference_identity: reference.reference_id().to_owned(),
            contigs: metadata.contigs.clone(),
            catalog_json: catalog.encode_json().unwrap(),
        };
        let error = ArtifactMetadata::from_wire(header, &reference)
            .err()
            .unwrap();
        assert!(error.to_string().contains("unsupported"));
        assert!(error.to_string().contains("remap"));
    }

    #[test]
    fn wire_preflight_rejects_truncated_sequence_hint_before_owned_decode() {
        let record = fixture_record(0);
        let mut bytes = postcard::to_allocvec(&record.fragment_id).unwrap();
        bytes.extend(postcard::to_allocvec(&record.global_ordinal).unwrap());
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

    fn owned_wire(record: &FragmentRecord) -> WireRecord {
        WireRecord {
            fragment_id: record.fragment_id,
            global_ordinal: record.global_ordinal,
            qname: record.qname.clone(),
            r1: record.r1.clone(),
            r2: record.r2.clone(),
            annotations: record.annotations.clone(),
            physical: record.physical,
            state: record.state,
            equal_best_distinct_identity: record.equal_best_distinct_identity,
            search: record.search,
            representative: record.representative.clone(),
            all_best: record.all_best.clone(),
            mapq_status: record.mapq_status,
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
        malformed.representative.as_mut().unwrap().segments[0].edit_runs[0].length = 2;
        reject(&malformed, "edit runs");
    }

    #[test]
    fn input_order_does_not_change_validation_or_hide_reused_observations() {
        let mut record = mapped_fixture_record(0);
        let common = record.all_best.as_mut().unwrap();
        common.raw_reference.reverse();
        let mut boundary = common.boundaries[0].clone();
        boundary.atom.second = None;
        common.boundaries.push(boundary);
        common.boundaries.reverse();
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
    fn wire_decode_rejects_empty_or_non_iupac_sequence() {
        let mut empty = fixture_record(0);
        empty.r1.sequence.clear();
        empty.r1.quality.clear();
        empty.r1.template_intervals.clear();
        let error = decode_record(&owned_record_bytes(&empty)).unwrap_err();
        assert!(
            matches!(error, ArtifactError::Invalid(ref msg) if msg.contains("empty")),
            "{error}"
        );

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
            let metadata = ArtifactMetadata::new(&catalog, &reference, "test", &memory)?;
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
        common.boundaries[0].reference_before = Some(7);
        common.boundaries[0].reference_after = Some(8);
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
        bad_boundary.all_best.as_mut().unwrap().boundaries[0].reference_after = Some(9);
        let err = write_and_read("bad_boundary", &bad_boundary).unwrap_err();
        assert!(
            matches!(err, ArtifactError::Invalid(ref msg) if msg.contains("exceeds contig length")),
            "{err}"
        );

        // All-best boundary with unknown contig_id.
        let mut bad_boundary_contig = mapped_fixture_record(0);
        bad_boundary_contig.all_best.as_mut().unwrap().boundaries[0].contig_id = Some(99);
        let err = write_and_read("bad_boundary_contig", &bad_boundary_contig).unwrap_err();
        assert!(
            matches!(err, ArtifactError::Invalid(ref msg) if msg.contains("unknown contig ID")),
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
        let metadata = ArtifactMetadata::new(&catalog, &reference, "test", &memory).unwrap();
        let mut writer = ArtifactWriter::create(&path, &metadata, 512, &memory).unwrap();
        writer.push(&fixture_record(0)).unwrap();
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
