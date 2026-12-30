//! Encoded records carried through coordinate sort runs.

use crate::runtime::external_sort::{SortEncoder, SortRecordCodec};

/// A binary BAM record without its length, duplicate flag and `ZD` tag.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct BamRecord<B = Vec<u8>> {
    /// The fragment, by which the duplicate state is found.
    pub(super) ordinal: u64,
    /// Exclusive end on the reference, for the index.
    pub(super) end: u32,
    pub(super) bytes: B,
}

impl BamRecord {
    pub(crate) fn heap_bytes(&self) -> usize {
        self.bytes.capacity()
    }
}

impl<'a> BamRecord<&'a [u8]> {
    /// Borrow the body directly from the sorter until the consumer returns.
    pub(super) fn decode(encoded: &'a [u8]) -> Result<Self, String> {
        let (ordinal, rest) = encoded.split_first_chunk().ok_or("short BAM record")?;
        let (end, bytes) = rest.split_first_chunk().ok_or("short BAM record")?;
        if bytes.len() < 32 {
            return Err("short BAM record".to_owned());
        }
        Ok(Self {
            ordinal: u64::from_le_bytes(*ordinal),
            end: u32::from_le_bytes(*end),
            bytes,
        })
    }
}

impl<B: AsRef<[u8]>> BamRecord<B> {
    pub(super) fn ref_id(&self) -> i32 {
        i32::from_le_bytes(self.field(0))
    }

    pub(super) fn pos(&self) -> i32 {
        i32::from_le_bytes(self.field(4))
    }

    pub(super) fn flag(&self) -> u16 {
        u16::from_le_bytes(self.field(FLAG_OFFSET))
    }

    fn field<const N: usize>(&self, offset: usize) -> [u8; N] {
        *self.bytes.as_ref()[offset..]
            .first_chunk()
            .expect("a BAM record has all fixed fields")
    }
}

pub(super) const FLAG_OFFSET: usize = 14;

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
    fn sort_payload_borrows_the_body_and_requires_all_fixed_fields() {
        for len in 0..44 {
            assert!(BamRecord::decode(&[0; 44][..len]).is_err());
        }
        // There is no scratch capacity limit or need for room to append ZD.
        for len in [32, 4096, 4097] {
            let encoded = vec![0; 12 + len];
            let record = BamRecord::decode(&encoded).unwrap();
            assert!(std::ptr::eq(record.bytes, &encoded[12..]));
        }
    }

    #[test]
    fn sort_payload_preserves_the_record() {
        let mut encoded = (1_u64 << 40).to_le_bytes().to_vec();
        encoded.extend((1_u32 << 31).to_le_bytes());
        encoded.extend(0_u8..40);
        let record = BamRecord::decode(&encoded).unwrap();
        assert_eq!(record.ordinal, 1 << 40);
        assert_eq!(record.end, 1 << 31);
        assert_eq!(record.bytes, &encoded[12..]);
        assert_eq!(record.flag(), 0x0f0e);
        encoded[12 + FLAG_OFFSET..][..2].copy_from_slice(&0x0410_u16.to_le_bytes());
        assert_eq!(BamRecord::decode(&encoded).unwrap().flag(), 0x0410);
    }
}
