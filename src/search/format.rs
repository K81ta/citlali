use super::{SearchError, SearchSpace, INDEX_FILE_NAME};
use std::path::{Path, PathBuf};

const CONTEXT_BASES: u64 = 8;
const METH_FLANK: u64 = 7;

// Each ternary prefix has three children numbered 3 * parent + digit + 1.
// The empty prefix is zero. Lengths 0..=7 use 3280 of the 4096 codes.
// Unused codes decode as all padding, including for malformed index data.
static FLANKS: [(u16, u16); 4096] = {
    let mut table = [(u16::MAX, u16::MAX); 4096];
    let mut code = 1;
    while code < 3280 {
        let mut prefix = code;
        let (mut left, mut right) = (u16::MAX, u16::MAX);
        while prefix != 0 {
            let digit = ((prefix - 1) % 3) as u16;
            left = (left << 2) | digit;
            right = (right >> 2) | (digit << 14);
            prefix = (prefix - 1) / 3;
        }
        table[code] = (left, right);
        code += 1;
    }
    table
};

pub(super) const AMBIGUOUS: u8 = u8::MAX;

pub(super) fn invalid(message: impl Into<String>) -> SearchError {
    SearchError::Invalid(message.into())
}

pub(crate) fn index_path(root: &Path, space: SearchSpace) -> PathBuf {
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

#[inline]
pub(super) fn decode_context(bytes: &[u8]) -> u32 {
    if let &[a, b, c] = bytes {
        let code = u32::from_le_bytes([a, b, c, 0]) as usize;
        let left = FLANKS[code & 0xfff].0;
        let right = FLANKS[code >> 12].1;
        (u32::from(right) << 16) | u32::from(left)
    } else {
        number(bytes, 4) as u32
    }
}

/// Decode one exact-width record, with its coordinate first.
#[inline]
pub(super) fn posting(bytes: &[u8], coordinate_width: usize) -> (u32, u64) {
    if bytes.len() == 8 {
        let pair = number(bytes, 8);
        ((pair >> 32) as u32, u64::from(pair as u32))
    } else {
        (
            decode_context(&bytes[coordinate_width..]),
            number(bytes, coordinate_width),
        )
    }
}

#[derive(Clone, Copy)]
pub(super) struct Geometry {
    pub key_len: usize,
    pub stride: usize,
    pub key_count: u32,
    pub offset_width: usize,
    pub coordinate_width: usize,
    pub context_width: usize,
    pub posting_bound: u64,
}

impl Geometry {
    pub(super) fn new(space: SearchSpace, base_count: u64) -> Self {
        let radix = space.radix();
        let max_key_len = if space == SearchSpace::Dna { 12 } else { 16 };
        let key_len = base_count
            .max(1)
            .ilog(u64::from(radix))
            .saturating_sub(1)
            .clamp(8, max_key_len);
        // An odd reference stride covers all phases when every other query word is used.
        let stride = (((key_len - 8) / 2) * 2 + 1).min(5);
        // Each contributing contig uses at least one full stride per posting.
        let posting_bound = base_count / u64::from(stride);
        Self {
            key_len: key_len as usize,
            stride: stride as usize,
            key_count: radix.pow(key_len),
            offset_width: width(posting_bound),
            coordinate_width: width(base_count.saturating_sub(1)),
            context_width: if space == SearchSpace::Dna { 4 } else { 3 },
            posting_bound,
        }
    }

    pub(super) fn directory_bytes(self) -> usize {
        (self.key_count as usize + 1) * self.offset_width
    }

    pub(super) fn posting_width(self) -> usize {
        self.coordinate_width + self.context_width
    }

    pub(super) fn payload_size(self, posting_count: u64) -> Option<usize> {
        posting_count
            .checked_mul(self.posting_width() as u64)
            .and_then(|size| size.checked_add(self.directory_bytes() as u64))
            .filter(|&size| size <= isize::MAX as u64)
            .map(|size| size as usize)
    }

    pub(super) fn offset(self, directory: &[u8], key: usize) -> usize {
        number(&directory[key * self.offset_width..], self.offset_width) as usize
    }
}

pub(crate) fn build_memory_bound(space: SearchSpace, base_count: u64) -> Option<u64> {
    let geometry = Geometry::new(space, base_count);
    Some(geometry.payload_size(geometry.posting_bound)? as u64)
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

    pub(super) fn methylation_context(&self, start: u64, after: u64, begin: u64, end: u64) -> u32 {
        let left = self.prefix((begin.max(start.saturating_sub(METH_FLANK))..start).rev());
        let right = self.prefix(after..end.min(after.saturating_add(METH_FLANK)));
        (right << 12) | left
    }

    fn prefix(&self, positions: impl Iterator<Item = u64>) -> u32 {
        let mut code = 0;
        for position in positions {
            let digit = self.at(position);
            if digit == AMBIGUOUS {
                break;
            }
            code = code * 3 + u32::from(digit) + 1;
        }
        code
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
    fn methylation_prefixes_round_trip_with_padding_on_both_sides() {
        for len in 0..=7 {
            for mut value in 0..3_u32.pow(len) {
                let mut packed = [0x11; 8];
                let mut expected = u32::MAX;
                for i in 0..len {
                    let digit = value % 3;
                    value /= 3;
                    for pos in [7 - i, 8 + i] {
                        let byte = &mut packed[pos as usize / 2];
                        let shift = 4 * (1 - pos % 2);
                        *byte = (*byte & !(15 << shift)) | ((1 << digit) << shift);
                    }
                    for shift in [2 * i, 30 - 2 * i] {
                        expected ^= (3 ^ digit) << shift;
                    }
                }
                let digits = PackedDigits::new(&packed, SearchSpace::C2t);
                let len = u64::from(len);
                let code = digits.methylation_context(8, 8, 8 - len, 8 + len);
                assert_eq!(decode_context(&code.to_le_bytes()[..3]), expected);
            }
        }
        for invalid in 3280..4096_u32 {
            let code = invalid | (invalid << 12);
            assert_eq!(decode_context(&code.to_le_bytes()[..3]), u32::MAX);
        }
    }

    #[test]
    fn methylation_stops_at_first_ambiguity_or_seventh_base() {
        // ACNC | ATNA. More distant bases beyond N must remain padding.
        let digits = PackedDigits::new(&[0x12, 0xf2, 0x18, 0xf1], SearchSpace::G2a);
        let code = digits.methylation_context(4, 4, 0, 8);
        assert_eq!(decode_context(&code.to_le_bytes()[..3]), 0x2fff_fffd);
        let digits = PackedDigits::new(&[0x11; 8], SearchSpace::G2a);
        let code = digits.methylation_context(8, 8, 0, 16);
        assert_eq!(decode_context(&code.to_le_bytes()[..3]), 0x0003_c000);
    }

    #[test]
    fn capped_geometry_and_record_widths() {
        for space in SearchSpace::ALL {
            let dna = space == SearchSpace::Dna;
            for (count, width) in [(1_u64 << 32, 4), ((1_u64 << 32) + 1, 8)] {
                let g = Geometry::new(space, count);
                assert_eq!(g.key_len, if dna { 12 } else { 16 });
                assert_eq!(g.stride, 5);
                assert_eq!(g.posting_width(), width + if dna { 4 } else { 3 });
            }
        }
    }

    #[test]
    fn every_word_length_uses_the_largest_allowed_odd_stride() {
        for (key_len, stride) in [
            (8, 1),
            (9, 1),
            (10, 3),
            (11, 3),
            (12, 5),
            (13, 5),
            (14, 5),
            (15, 5),
            (16, 5),
        ] {
            let geometry = Geometry::new(SearchSpace::C2t, 3_u64.pow(key_len + 1));
            assert_eq!(
                (geometry.key_len, geometry.stride),
                (key_len as usize, stride)
            );
        }
    }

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
