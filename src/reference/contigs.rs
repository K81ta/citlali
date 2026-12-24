use super::error::{invalid, Result};
use super::packing::ByteBatch;
use md5::Context as Md5Context;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ContigRecord {
    #[serde(skip)]
    pub internal_id: u64,
    pub name: String,
    #[serde(skip)]
    pub base_offset: u64,
    #[serde(rename = "length")]
    pub base_length: u64,
    #[serde(with = "m5_hex")]
    pub m5: [u8; 16],
}

mod m5_hex {
    use serde::{Deserialize, Deserializer, Serializer};

    pub(super) fn serialize<S: Serializer>(m5: &[u8; 16], s: S) -> Result<S::Ok, S::Error> {
        s.collect_str(&format_args!("{:032x}", u128::from_be_bytes(*m5)))
    }

    pub(super) fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<[u8; 16], D::Error> {
        let hex = String::deserialize(d)?;
        if hex.len() != 32 || !hex.bytes().all(|b| b.is_ascii_hexdigit()) {
            return Err(serde::de::Error::custom(
                "m5 must contain 32 hexadecimal digits",
            ));
        }
        u128::from_str_radix(&hex, 16)
            .map(u128::to_be_bytes)
            .map_err(serde::de::Error::custom)
    }
}

pub(super) struct ContigAccumulator {
    name: String,
    length: u64,
    m5: Md5Context,
    batch: ByteBatch,
}

impl ContigAccumulator {
    pub(super) fn new(name: String) -> Self {
        Self {
            name,
            length: 0,
            m5: Md5Context::new(),
            batch: ByteBatch::new(),
        }
    }

    pub(super) fn push(&mut self, uppercase: u8) {
        if let Some(bytes) = self.batch.push(uppercase) {
            self.m5.consume(bytes);
        }
        self.length += 1;
    }

    pub(super) fn finish(mut self, internal_id: u64, base_offset: u64) -> Result<ContigRecord> {
        if self.length == 0 {
            return Err(invalid(format!(
                "FASTA contig {} has no sequence",
                self.name
            )));
        }
        self.m5.consume(self.batch.tail());
        Ok(ContigRecord {
            internal_id,
            name: self.name,
            base_offset,
            base_length: self.length,
            m5: self.m5.finalize().into(),
        })
    }
}

pub(super) fn base_count(contigs: &[ContigRecord]) -> u64 {
    contigs.last().map_or(0, |c| c.base_offset + c.base_length)
}

pub(super) fn reference_digest(contigs: &[ContigRecord]) -> [u8; 32] {
    let mut digest = Sha256::new();
    for c in contigs {
        digest.update((c.name.len() as u64).to_le_bytes());
        digest.update(c.name.as_bytes());
        digest.update(c.base_length.to_le_bytes());
        digest.update(c.m5);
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
