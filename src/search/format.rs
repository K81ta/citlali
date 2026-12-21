use super::{Result, SearchError, SearchSpace, INDEX_FILE_NAME, INDEX_SCHEMA_VERSION};
use std::path::{Path, PathBuf};

const MAGIC: &[u8; 8] = b"CITLSDX\0";
const HEADER_BYTES: usize = 80;
const CONTEXT_BASES: u64 = 8;
pub(super) const AMBIGUOUS: u8 = u8::MAX;

pub(super) fn invalid(message: impl Into<String>) -> SearchError {
    SearchError::Invalid(message.into())
}

pub(super) fn index_path(root: &Path, space: SearchSpace) -> PathBuf {
    root.join("search")
        .join(space.directory_name())
        .join(INDEX_FILE_NAME)
}

fn width(maximum: u64) -> usize {
    if maximum <= u64::from(u32::MAX) {
        4
    } else {
        8
    }
}

pub(super) fn number(bytes: &[u8], width: usize) -> u64 {
    if width == 4 {
        u64::from(u32::from_le_bytes(bytes[..4].try_into().unwrap()))
    } else {
        u64::from_le_bytes(bytes[..8].try_into().unwrap())
    }
}

pub(super) fn put(bytes: &mut [u8], width: usize, value: u64) {
    bytes[..width].copy_from_slice(&value.to_le_bytes()[..width]);
}

pub(super) fn posting(bytes: &[u8], coordinate_width: usize) -> (u32, u64) {
    if coordinate_width == 4 {
        let pair = number(bytes, 8);
        ((pair >> 32) as u32, u64::from(pair as u32))
    } else {
        (number(&bytes[8..], 4) as u32, number(bytes, 8))
    }
}

fn space_code(space: SearchSpace) -> u8 {
    match space {
        SearchSpace::Dna => 0,
        SearchSpace::C2t => 1,
        SearchSpace::G2a => 2,
    }
}

#[derive(Clone, Copy)]
pub(super) struct Geometry {
    pub key_len: usize,
    pub stride: usize,
    pub key_count: u32,
    pub offset_width: usize,
    pub coordinate_width: usize,
    posting_bound: u64,
}

impl Geometry {
    pub(super) fn new(space: SearchSpace, base_count: u64) -> Self {
        let radix = space.radix();
        let max_key_len = if space == SearchSpace::Dna { 12 } else { 15 };
        let key_len = base_count
            .max(1)
            .ilog(u64::from(radix))
            .saturating_sub(1)
            .clamp(8, max_key_len);
        let stride = (key_len - 7).min(6);
        // Each contributing contig uses at least one full stride per posting.
        let posting_bound = base_count / u64::from(stride);
        Self {
            key_len: key_len as usize,
            stride: stride as usize,
            key_count: radix.pow(key_len),
            offset_width: width(posting_bound),
            coordinate_width: width(base_count.saturating_sub(1)),
            posting_bound,
        }
    }

    pub(super) fn directory_bytes(self) -> usize {
        (self.key_count as usize + 1) * self.offset_width
    }

    pub(super) fn directory_end(self) -> usize {
        HEADER_BYTES + self.directory_bytes()
    }

    pub(super) fn posting_width(self) -> usize {
        self.coordinate_width + 4
    }

    pub(super) fn file_size(self, posting_count: u64) -> Option<usize> {
        posting_count
            .checked_mul(self.posting_width() as u64)
            .and_then(|size| size.checked_add(self.directory_end() as u64))
            .filter(|&size| size <= isize::MAX as u64)
            .map(|size| size as usize)
    }

    pub(super) fn offset(self, directory: &[u8], key: usize) -> usize {
        number(&directory[key * self.offset_width..], self.offset_width) as usize
    }
}

pub(crate) fn build_memory_bound(space: SearchSpace, base_count: u64) -> Option<u64> {
    let geometry = Geometry::new(space, base_count);
    Some(geometry.file_size(geometry.posting_bound)? as u64)
}

pub(super) struct Header {
    pub posting_count: usize,
    pub geometry: Geometry,
}

impl Header {
    pub(super) fn encode(
        space: SearchSpace,
        reference_digest: [u8; 32],
        base_count: u64,
        posting_count: u64,
        geometry: Geometry,
    ) -> [u8; HEADER_BYTES] {
        let mut bytes = [0; HEADER_BYTES];
        bytes[..8].copy_from_slice(MAGIC);
        put(&mut bytes[8..], 4, u64::from(INDEX_SCHEMA_VERSION));
        put(&mut bytes[12..], 4, HEADER_BYTES as u64);
        bytes[16] = space_code(space);
        bytes[17] = geometry.key_len as u8;
        bytes[18] = geometry.stride as u8;
        bytes[19] = geometry.offset_width as u8;
        bytes[20] = geometry.coordinate_width as u8;
        bytes[24..56].copy_from_slice(&reference_digest);
        put(&mut bytes[56..], 8, base_count);
        put(&mut bytes[64..], 8, posting_count);
        bytes
    }

    pub(super) fn read(
        bytes: &[u8],
        space: SearchSpace,
        expected_digest: [u8; 32],
    ) -> Result<Self> {
        if bytes.len() < HEADER_BYTES || &bytes[..8] != MAGIC {
            return Err(invalid("invalid search index header or magic"));
        }
        let version = number(&bytes[8..], 4);
        if version != u64::from(INDEX_SCHEMA_VERSION) {
            return Err(invalid(format!(
                "unsupported search index schema version {version}"
            )));
        }
        if number(&bytes[12..], 4) != HEADER_BYTES as u64
            || bytes[21..24] != [0; 3]
            || bytes[72..80] != [0; 8]
        {
            return Err(invalid(
                "invalid search index header size or reserved fields",
            ));
        }
        if bytes[16] != space_code(space) {
            return Err(invalid("search index logical search space mismatch"));
        }
        if bytes[24..56] != expected_digest {
            return Err(invalid(
                "search index canonical reference identity mismatch",
            ));
        }
        let base_count = number(&bytes[56..], 8);
        let posting_count = number(&bytes[64..], 8);
        let geometry = Geometry::new(space, base_count);
        if bytes[17] as usize != geometry.key_len
            || bytes[18] as usize != geometry.stride
            || bytes[19] as usize != geometry.offset_width
            || bytes[20] as usize != geometry.coordinate_width
            || posting_count > geometry.posting_bound
            || geometry.file_size(posting_count) != Some(bytes.len())
        {
            return Err(invalid("search index geometry or file size mismatch"));
        }
        Ok(Self {
            posting_count: posting_count as usize,
            geometry,
        })
    }
}

pub(super) fn directory(bytes: &[u8], geometry: Geometry) -> &[u8] {
    &bytes[HEADER_BYTES..geometry.directory_end()]
}

pub(super) struct PackedDigits<'a> {
    packed: &'a [u8],
    digits: [u8; 16],
    pairs: [u8; 256],
}

impl<'a> PackedDigits<'a> {
    pub(super) fn new(packed: &'a [u8], space: SearchSpace) -> Self {
        let mut digits = [AMBIGUOUS; 16];
        for (code, base) in [(1, b'A'), (2, b'C'), (4, b'G'), (8, b'T')] {
            digits[code] = space.digit(base).unwrap();
        }
        let pairs =
            std::array::from_fn(|byte| ((digits[byte >> 4] & 3) << 2) | (digits[byte & 15] & 3));
        Self {
            packed,
            digits,
            pairs,
        }
    }

    pub(super) fn at(&self, position: u64) -> u8 {
        let byte = self.packed[(position / 2) as usize];
        let shift = if position.is_multiple_of(2) { 4 } else { 0 };
        self.digits[usize::from((byte >> shift) & 15)]
    }

    pub(super) fn context(&self, start: u64, after: u64, begin: u64, end: u64) -> u32 {
        let left = if start - begin >= CONTEXT_BASES {
            self.context_word(start - CONTEXT_BASES)
        } else {
            (begin..start).fold(u16::MAX, |bits, p| (bits << 2) | u16::from(self.at(p) & 3))
        };
        let right = if end - after >= CONTEXT_BASES {
            self.context_word(after)
        } else {
            (after..end).rev().fold(u16::MAX, |bits, p| {
                (bits >> 2) | (u16::from(self.at(p) & 3) << 14)
            })
        };
        (u32::from(right) << 16) | u32::from(left)
    }

    // A packed byte addresses two two-bit context digits. At odd starts,
    // discard the leading digit and append the first digit of the fifth byte.
    fn context_word(&self, start: u64) -> u16 {
        let bytes = &self.packed[(start / 2) as usize..];
        let pair = |i: usize| u16::from(self.pairs[usize::from(bytes[i])]);
        let bits = (pair(0) << 12) | (pair(1) << 8) | (pair(2) << 4) | pair(3);
        if start.is_multiple_of(2) {
            bits
        } else {
            (bits << 2) | (pair(4) >> 2)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn coordinate_and_directory_widths_widen_independently() {
        let compact_count = u64::from(u32::MAX) + 1;
        let compact = Geometry::new(SearchSpace::Dna, compact_count);
        let wide_positions = Geometry::new(SearchSpace::Dna, compact_count + 1);
        let wide_offsets = Geometry::new(SearchSpace::Dna, compact_count * 5);
        assert_eq!((compact.offset_width, compact.coordinate_width), (4, 4));
        assert_eq!(
            (wide_positions.offset_width, wide_positions.coordinate_width),
            (4, 8)
        );
        assert_eq!(
            (wide_offsets.offset_width, wide_offsets.coordinate_width),
            (8, 8)
        );

        let context = 0x89abcdef;
        let mut record = [0; 12];
        put(&mut record, 8, compact_count);
        put(&mut record[8..], 4, context);
        assert_eq!(posting(&record, 8), (context as u32, compact_count));
    }
}
