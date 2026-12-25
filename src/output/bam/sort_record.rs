//! Encoded records carried through coordinate sort runs.

use crate::runtime::external_sort::{SortEncoder, SortRecordCodec};

/// A binary BAM record without its length, duplicate flag and `ZD` tag.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct BamRecord {
    /// The fragment, by which the duplicate state is found.
    pub(super) ordinal: u64,
    /// Exclusive end on the reference, for the index.
    pub(super) end: u32,
    pub(super) bytes: Vec<u8>,
}

impl BamRecord {
    pub(crate) fn heap_bytes(&self) -> usize {
        self.bytes.capacity()
    }

    pub(super) fn ref_id(&self) -> i32 {
        i32::from_le_bytes(self.field(0))
    }

    pub(super) fn pos(&self) -> i32 {
        i32::from_le_bytes(self.field(4))
    }

    pub(super) fn flag(&self) -> u16 {
        u16::from_le_bytes(self.field(FLAG_OFFSET))
    }

    pub(super) fn set_flag(&mut self, flag: u16) {
        self.bytes[FLAG_OFFSET..][..2].copy_from_slice(&flag.to_le_bytes());
    }

    fn field<const N: usize>(&self, offset: usize) -> [u8; N] {
        *self.bytes[offset..]
            .first_chunk()
            .expect("a BAM record has all fixed fields")
    }
}

const FLAG_OFFSET: usize = 14;
/// Room for the longest `ZD` tag, so that adding it does not move the record.
const STATE_TAG_BYTES: usize = 18;

/// Records arrive in the order of the input, with those of one fragment in the
/// order of its mates, segments and pieces. The sorter keeps that order among
/// records at the same position.
pub(super) struct BamRecordCodec;

impl SortRecordCodec<BamRecord> for BamRecordCodec {
    fn encode_sort_key(
        &self,
        record: &BamRecord,
        output: &mut SortEncoder<'_>,
    ) -> Result<(), postcard::Error> {
        let ref_id = record.ref_id();
        if ref_id >= 0 {
            output.push(0)?;
            output.extend(&ref_id.to_be_bytes())?;
            output.extend(&record.pos().to_be_bytes())?;
        } else {
            output.push(1)?;
        }
        Ok(())
    }

    fn encode_record(
        &self,
        record: &BamRecord,
        output: &mut SortEncoder<'_>,
    ) -> Result<(), postcard::Error> {
        output.extend(&record.ordinal.to_le_bytes())?;
        output.extend(&record.end.to_le_bytes())?;
        output.extend(&record.bytes)
    }

    fn decode_record(&self, encoded: &[u8]) -> Result<BamRecord, String> {
        let (ordinal, rest) = encoded.split_first_chunk().ok_or("short BAM record")?;
        let (end, rest) = rest.split_first_chunk().ok_or("short BAM record")?;
        let mut bytes = Vec::with_capacity(rest.len() + STATE_TAG_BYTES);
        bytes.extend(rest);
        Ok(BamRecord {
            ordinal: u64::from_le_bytes(*ordinal),
            end: u32::from_le_bytes(*end),
            bytes,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sort_payload_preserves_the_record() {
        let mut record = BamRecord {
            ordinal: 1 << 40,
            end: 1 << 31,
            bytes: (0..40).collect(),
        };
        let mut encoded = record.ordinal.to_le_bytes().to_vec();
        encoded.extend(record.end.to_le_bytes());
        encoded.extend(&record.bytes);
        assert_eq!(BamRecordCodec.decode_record(&encoded).unwrap(), record);
        assert!(BamRecordCodec.decode_record(&encoded[..11]).is_err());

        record.set_flag(0x0410);
        assert_eq!(record.flag(), 0x0410);
        assert_eq!(record.bytes[13], 13);
        assert_eq!(record.bytes[16], 16);
    }
}
