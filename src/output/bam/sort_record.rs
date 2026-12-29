//! Encoded records carried through coordinate sort runs.

use crate::runtime::external_sort::{SortEncoder, SortRecordCodec};

/// A binary BAM record without its length, duplicate flag and `ZD` tag.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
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

    pub(super) fn decode_bytes(&self) -> usize {
        self.bytes.len().saturating_add(STATE_TAG_BYTES)
    }

    /// Replace the previous row, including any flag or tag added by the writer.
    pub(super) fn decode_into(&mut self, encoded: &[u8]) -> Result<(), String> {
        let (ordinal, rest) = encoded.split_first_chunk().ok_or("short BAM record")?;
        let (end, bytes) = rest.split_first_chunk().ok_or("short BAM record")?;
        if bytes.len() < 32 {
            return Err("short BAM record".to_owned());
        }
        self.ordinal = u64::from_le_bytes(*ordinal);
        self.end = u32::from_le_bytes(*end);
        if bytes.len().saturating_add(STATE_TAG_BYTES) > self.bytes.capacity() {
            return Err("BAM record exceeds admitted decode buffer".to_owned());
        }
        self.bytes.clear();
        self.bytes.extend_from_slice(bytes);
        Ok(())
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
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decode_storage_includes_the_longest_tag_and_cannot_grow_outside_credit() {
        use crate::runtime::memory::MemoryBudget;
        let row = BamRecord {
            bytes: vec![0; 4096],
            ..Default::default()
        };
        let required = row.decode_bytes();
        let budget = MemoryBudget::new(required + 1).unwrap();
        let held = budget.reserve_now(2).unwrap();
        assert!(budget.reserve_now(required).is_err());
        drop(held);
        let credit = budget.reserve_now(required).unwrap();
        let mut scratch = BamRecord {
            bytes: Vec::with_capacity(credit.bytes()),
            ..Default::default()
        };
        scratch.decode_into(&[0; 12 + 32]).unwrap();
        scratch.decode_into(&[0; 12 + 4096]).unwrap();
        scratch.bytes.extend_from_slice(&[0; STATE_TAG_BYTES]);
        assert!(scratch.decode_into(&[0; 12 + 4097]).is_err());
        assert_eq!(scratch.heap_bytes(), budget.snapshot().current_bytes);
    }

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
        let mut scratch = BamRecord {
            bytes: Vec::with_capacity(record.decode_bytes()),
            ..Default::default()
        };
        scratch.decode_into(&encoded).unwrap();
        assert_eq!(scratch, record);
        let storage = scratch.bytes.as_ptr();
        scratch.set_flag(0x0410);
        scratch.bytes.extend_from_slice(b"ZDZresolved_group\0");
        scratch.decode_into(&encoded).unwrap();
        assert_eq!(scratch.bytes.as_ptr(), storage);
        assert_eq!(scratch, record);
        assert!(scratch.decode_into(&encoded[..11]).is_err());
        assert!(scratch.decode_into(&encoded[..43]).is_err());

        record.set_flag(0x0410);
        assert_eq!(record.flag(), 0x0410);
        assert_eq!(record.bytes[13], 13);
        assert_eq!(record.bytes[16], 16);
    }
}
