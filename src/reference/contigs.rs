use super::contract::ARTIFACT_FORMAT_VERSION;
use super::error::{invalid, Result};
use super::packing::{ByteBatch, DigestFile, PackedBaseDigest, PackedMaskDigest};
use md5::Context as Md5Context;
use sha2::{Digest, Sha256};
use std::fs::File;
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::path::Path;

pub const CONTIG_MAGIC: &[u8; 8] = b"CITLREF\0";
pub const CONTIG_HEADER_SIZE: u32 = 48;
pub const CONTIG_RECORD_SIZE: u32 = 48;
const CONTIG_DOMAIN: &[u8] = b"CITLALI-CONTIG-ID-V1\0";
const REFERENCE_DOMAIN: &[u8] = b"CITLALI-REF-ID-V1\0";

#[derive(Debug, Clone)]
pub(super) struct ContigBuildRecord {
    pub(super) name: String,
    pub(super) base_offset: u64,
    pub(super) base_length: u64,
    m5: [u8; 16],
    contig_digest: [u8; 32],
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ContigRecord {
    pub internal_id: u64,
    pub name: String,
    pub base_offset: u64,
    pub base_length: u64,
    pub m5: [u8; 16],
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct ContigHeader {
    pub(super) format_version: u32,
    pub(super) header_size: u32,
    pub(super) record_size: u32,
    pub(super) contig_count: u64,
    pub(super) total_base_count: u64,
    pub(super) string_pool_size: u64,
    pub(super) reserved: u32,
}

pub(super) struct ContigAccumulator {
    name: String,
    base_offset: u64,
    base_length: u64,
    base_digest: PackedBaseDigest,
    mask_digest: PackedMaskDigest,
    m5: Md5Context,
    batch: ByteBatch,
}

impl ContigAccumulator {
    pub(super) fn new(name: String, base_offset: u64) -> Self {
        Self {
            name,
            base_offset,
            base_length: 0,
            base_digest: PackedBaseDigest::new(),
            mask_digest: PackedMaskDigest::new(),
            m5: Md5Context::new(),
            batch: ByteBatch::new(),
        }
    }

    pub(super) fn push(&mut self, uppercase: u8, code: u8, masked: bool) {
        self.base_digest.push(code);
        self.mask_digest.push(masked);
        if let Some(bytes) = self.batch.push(uppercase) {
            self.m5.consume(bytes);
        }
        self.base_length += 1;
    }

    pub(super) fn finish(mut self) -> Result<ContigBuildRecord> {
        if self.base_length == 0 {
            return Err(invalid(format!(
                "FASTA contig {} has no sequence",
                self.name
            )));
        }
        let base_digest = self.base_digest.finish();
        let mask_digest = self.mask_digest.finish();
        let mut digest = Sha256::new();
        digest.update(CONTIG_DOMAIN);
        digest.update((self.name.len() as u64).to_le_bytes());
        digest.update(self.name.as_bytes());
        digest.update(self.base_length.to_le_bytes());
        digest.update(base_digest);
        digest.update(mask_digest);
        let contig_digest: [u8; 32] = digest.finalize().into();
        self.m5.consume(self.batch.tail());
        let m5: [u8; 16] = self.m5.finalize().into();
        Ok(ContigBuildRecord {
            name: self.name,
            base_offset: self.base_offset,
            base_length: self.base_length,
            m5,
            contig_digest,
        })
    }
}

pub(super) fn reference_digest(contigs: &[ContigBuildRecord]) -> [u8; 32] {
    let mut digest = Sha256::new();
    digest.update(REFERENCE_DOMAIN);
    digest.update((contigs.len() as u64).to_le_bytes());
    for contig in contigs {
        digest.update(contig.contig_digest);
    }
    digest.finalize().into()
}

pub(crate) fn sha256_label(digest: &[u8; 32]) -> String {
    const HEX: &[u8; 16] = b"0123456789abcdef";
    let mut output = String::with_capacity(7 + digest.len() * 2);
    output.push_str("sha256:");
    for &byte in digest {
        output.push(HEX[(byte >> 4) as usize] as char);
        output.push(HEX[(byte & 0x0f) as usize] as char);
    }
    output
}

fn hex_nibble(byte: u8) -> Option<u8> {
    match byte {
        b'0'..=b'9' => Some(byte - b'0'),
        b'a'..=b'f' => Some(byte - b'a' + 10),
        _ => None,
    }
}

pub(crate) fn parse_sha256_label(value: &str) -> Result<[u8; 32]> {
    let Some(hex) = value.strip_prefix("sha256:") else {
        return Err(invalid("reference identity must use sha256:<hex> form"));
    };
    let bytes = hex.as_bytes();
    if bytes.len() != 64 {
        return Err(invalid(
            "reference identity is not lowercase SHA-256 hexadecimal",
        ));
    }
    let mut digest = [0_u8; 32];
    let (pairs, _) = bytes.as_chunks::<2>();
    for (out, &[hi, lo]) in digest.iter_mut().zip(pairs) {
        let (Some(hi), Some(lo)) = (hex_nibble(hi), hex_nibble(lo)) else {
            return Err(invalid(
                "reference identity is not lowercase SHA-256 hexadecimal",
            ));
        };
        *out = (hi << 4) | lo;
    }
    Ok(digest)
}

pub(super) fn write_contigs(
    path: &Path,
    contigs: &[ContigBuildRecord],
    total_base_count: u64,
) -> Result<(u64, [u8; 32], ContigHeader)> {
    let string_pool_size: u64 = contigs.iter().map(|contig| contig.name.len() as u64).sum();
    let header = ContigHeader {
        format_version: ARTIFACT_FORMAT_VERSION,
        header_size: CONTIG_HEADER_SIZE,
        record_size: CONTIG_RECORD_SIZE,
        contig_count: contigs.len() as u64,
        total_base_count,
        string_pool_size,
        reserved: 0,
    };
    let mut file = DigestFile::create(path)?;
    file.write_all(CONTIG_MAGIC)?;
    file.write_all(&header.format_version.to_le_bytes())?;
    file.write_all(&header.header_size.to_le_bytes())?;
    file.write_all(&header.record_size.to_le_bytes())?;
    file.write_all(&header.contig_count.to_le_bytes())?;
    file.write_all(&header.total_base_count.to_le_bytes())?;
    file.write_all(&header.string_pool_size.to_le_bytes())?;
    file.write_all(&header.reserved.to_le_bytes())?;

    let mut name_offset = 0_u64;
    for contig in contigs {
        file.write_all(&name_offset.to_le_bytes())?;
        file.write_all(&(contig.name.len() as u64).to_le_bytes())?;
        file.write_all(&contig.base_offset.to_le_bytes())?;
        file.write_all(&contig.base_length.to_le_bytes())?;
        file.write_all(&contig.m5)?;
        name_offset += contig.name.len() as u64;
    }
    for contig in contigs {
        file.write_all(contig.name.as_bytes())?;
    }
    let (bytes, digest) = file.finish()?;
    Ok((bytes, digest, header))
}

pub(super) fn read_contig_header(path: &Path) -> Result<ContigHeader> {
    let mut file = File::open(path)?;
    let mut bytes = [0_u8; 48];
    file.read_exact(&mut bytes)
        .map_err(|error| invalid(format!("truncated contigs.bin header: {error}")))?;
    if &bytes[0..8] != CONTIG_MAGIC {
        return Err(invalid("contigs.bin magic is not CITLREF\\0"));
    }
    Ok(ContigHeader {
        format_version: u32::from_le_bytes(bytes[8..12].try_into().unwrap()),
        header_size: u32::from_le_bytes(bytes[12..16].try_into().unwrap()),
        record_size: u32::from_le_bytes(bytes[16..20].try_into().unwrap()),
        contig_count: u64::from_le_bytes(bytes[20..28].try_into().unwrap()),
        total_base_count: u64::from_le_bytes(bytes[28..36].try_into().unwrap()),
        string_pool_size: u64::from_le_bytes(bytes[36..44].try_into().unwrap()),
        reserved: u32::from_le_bytes(bytes[44..48].try_into().unwrap()),
    })
}

pub(super) fn validate_header(header: &ContigHeader) -> Result<()> {
    if header.format_version != ARTIFACT_FORMAT_VERSION {
        return Err(invalid(format!(
            "unsupported contigs.bin format version {}",
            header.format_version
        )));
    }
    if header.header_size != CONTIG_HEADER_SIZE {
        return Err(invalid("contigs.bin header_size is not 48"));
    }
    if header.record_size != CONTIG_RECORD_SIZE {
        return Err(invalid("contigs.bin record_size is not 48"));
    }
    if header.reserved != 0 {
        return Err(invalid("contigs.bin reserved field is not zero"));
    }
    Ok(())
}

pub(super) fn read_contigs(path: &Path, header: &ContigHeader) -> Result<Vec<ContigRecord>> {
    // The record table immediately precedes the string pool, so a single
    // sequential reader consumes both sections in one pass without reopening.
    let mut reader = BufReader::new(File::open(path)?);
    reader.seek(SeekFrom::Start(u64::from(header.header_size)))?;
    let contig_count = usize::try_from(header.contig_count)
        .map_err(|_| invalid("contig count exceeds addressable memory"))?;
    let mut records = Vec::with_capacity(contig_count);
    let mut name_lengths = Vec::with_capacity(contig_count);
    let mut expected_name_offset = 0_u64;
    let mut expected_base_offset = 0_u64;
    for internal_id in 0..header.contig_count {
        let mut bytes = [0_u8; 48];
        reader
            .read_exact(&mut bytes)
            .map_err(|error| invalid(format!("truncated contigs.bin record table: {error}")))?;
        let name_offset = u64::from_le_bytes(bytes[0..8].try_into().unwrap());
        let name_length = u64::from_le_bytes(bytes[8..16].try_into().unwrap());
        let base_offset = u64::from_le_bytes(bytes[16..24].try_into().unwrap());
        let base_length = u64::from_le_bytes(bytes[24..32].try_into().unwrap());
        let m5 = bytes[32..48].try_into().unwrap();
        if name_offset != expected_name_offset {
            return Err(invalid("contig string pool offsets are not contiguous"));
        }
        let name_end = name_offset
            .checked_add(name_length)
            .ok_or_else(|| invalid("contig name range overflow"))?;
        if name_end > header.string_pool_size {
            return Err(invalid("contig name range exceeds string pool"));
        }
        let len = usize::try_from(name_length).map_err(|_| invalid("contig name is too long"))?;
        if base_offset != expected_base_offset {
            return Err(invalid("contig base offsets are not contiguous"));
        }
        if base_length == 0 {
            return Err(invalid("stored contig has zero base length"));
        }
        let base_end = base_offset
            .checked_add(base_length)
            .ok_or_else(|| invalid("contig base range overflow"))?;
        if base_end > header.total_base_count {
            return Err(invalid("contig base range exceeds total_base_count"));
        }
        name_lengths.push(len);
        records.push(ContigRecord {
            internal_id,
            name: String::new(),
            base_offset,
            base_length,
            m5,
        });
        expected_name_offset = name_end;
        expected_base_offset = base_end;
    }
    if expected_name_offset != header.string_pool_size {
        return Err(invalid("contig string pool contains unreferenced bytes"));
    }
    if expected_base_offset != header.total_base_count {
        return Err(invalid("contig records do not cover total_base_count"));
    }
    for (record, len) in records.iter_mut().zip(name_lengths.iter().copied()) {
        let mut name = vec![0; len];
        reader
            .read_exact(&mut name)
            .map_err(|error| invalid(format!("truncated contigs.bin string pool: {error}")))?;
        if !valid_sam_reference_name(&name) {
            return Err(invalid(
                "stored contig ID is not a valid SAM reference name",
            ));
        }
        record.name = String::from_utf8(name).expect("validated SAM reference names are ASCII");
    }
    // Reuse the parsing buffer for a temporary name order. The decoded
    // reference retains contigs only, in their canonical ID order.
    for (index, slot) in name_lengths.iter_mut().enumerate() {
        *slot = index;
    }
    name_lengths.sort_unstable_by_key(|&index| &records[index].name);
    for pair in name_lengths.windows(2) {
        let name = &records[pair[0]].name;
        if name == &records[pair[1]].name {
            return Err(invalid(format!("duplicate stored contig ID: {name}")));
        }
    }
    Ok(records)
}

pub(super) fn valid_sam_reference_name(name: &[u8]) -> bool {
    fn common(byte: u8) -> bool {
        byte.is_ascii_alphanumeric() || b"!#$%&+./:;?@^_|~-".contains(&byte)
    }
    let Some((&first, rest)) = name.split_first() else {
        return false;
    };
    common(first)
        && rest
            .iter()
            .all(|&byte| common(byte) || matches!(byte, b'*' | b'='))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::packing::base_code;

    #[test]
    fn per_contig_digest_known_answer() {
        let mut contig = ContigAccumulator::new("chr1".to_owned(), 0);
        for &base in b"ACmR" {
            let uppercase = base.to_ascii_uppercase();
            contig.push(
                uppercase,
                base_code(uppercase).unwrap(),
                base.is_ascii_lowercase(),
            );
        }
        let record = contig.finish().unwrap();
        assert_eq!(
            sha256_label(&record.contig_digest),
            "sha256:3c21ba7bfc96789cf2cd87e35edd902e5957bf757293eeb1b55b4241c1c8ffd0"
        );
    }

    #[test]
    fn parse_sha256_label_requires_lowercase_hex() {
        let valid = "sha256:0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef";
        let parsed = parse_sha256_label(valid).unwrap();
        assert_eq!(sha256_label(&parsed), valid);

        let uppercase = "sha256:0123456789ABCDEF0123456789abcdef0123456789abcdef0123456789abcdef";
        assert!(parse_sha256_label(uppercase).is_err());

        let plus_signed = "sha256:+123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef";
        assert!(parse_sha256_label(plus_signed).is_err());
    }
}
