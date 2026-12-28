use super::error::{invalid, ReferenceError, Result};
use memmap2::{Mmap, MmapOptions};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

const BASE_CODE_T: u8 = 0x8;

// Packing emits single bytes, but digest implementations process whole blocks.
pub(super) struct ByteBatch {
    bytes: [u8; 1024],
    used: usize,
}

impl ByteBatch {
    pub(super) fn new() -> Self {
        Self {
            bytes: [0; 1024],
            used: 0,
        }
    }

    pub(super) fn push(&mut self, byte: u8) -> Option<&[u8]> {
        self.bytes[self.used] = byte;
        self.used += 1;
        if self.used == self.bytes.len() {
            self.used = 0;
            Some(&self.bytes)
        } else {
            None
        }
    }

    pub(super) fn tail(&self) -> &[u8] {
        &self.bytes[..self.used]
    }
}

pub(super) const SEQUENCE_BLOCK: usize = 8192;

pub(super) struct GlobalBaseWriter {
    file: BufWriter<File>,
    pending_high: Option<u8>,
    packed: [u8; SEQUENCE_BLOCK / 2],
}

impl GlobalBaseWriter {
    pub(super) fn new(path: &Path) -> Result<Self> {
        Ok(Self {
            file: BufWriter::with_capacity(128 * 1024, File::create_new(path)?),
            pending_high: None,
            packed: [0; SEQUENCE_BLOCK / 2],
        })
    }

    /// Pair across input blocks and contigs. Only the final low nibble is padded.
    pub(super) fn push_codes(&mut self, mut codes: &[u8]) -> Result<()> {
        if codes.is_empty() {
            return Ok(());
        }
        if let Some(high) = self.pending_high.take() {
            self.file.write_all(&[(high << 4) | codes[0]])?;
            codes = &codes[1..];
        }
        let (pairs, tail) = codes.as_chunks::<2>();
        let packed = &mut self.packed[..pairs.len()];
        for (out, &[high, low]) in packed.iter_mut().zip(pairs) {
            *out = (high << 4) | low;
        }
        self.file.write_all(packed)?;
        self.pending_high = tail.first().copied();
        Ok(())
    }

    pub(super) fn finish(mut self) -> Result<()> {
        if let Some(high) = self.pending_high {
            self.file.write_all(&[high << 4])?;
        }
        self.file.flush()?;
        self.file.get_ref().sync_all()?;
        Ok(())
    }
}

pub(crate) const fn base_code(base: u8) -> Option<u8> {
    Some(match base {
        b'A' => 0x1,
        b'C' => 0x2,
        b'M' => 0x3,
        b'G' => 0x4,
        b'R' => 0x5,
        b'S' => 0x6,
        b'V' => 0x7,
        b'T' => BASE_CODE_T,
        b'W' => 0x9,
        b'Y' => 0xa,
        b'H' => 0xb,
        b'K' => 0xc,
        b'D' => 0xd,
        b'B' => 0xe,
        b'N' => 0xf,
        _ => return None,
    })
}

pub(crate) fn decode_base(code: u8) -> Result<u8> {
    Ok(match code {
        0x1 => b'A',
        0x2 => b'C',
        0x3 => b'M',
        0x4 => b'G',
        0x5 => b'R',
        0x6 => b'S',
        0x7 => b'V',
        BASE_CODE_T => b'T',
        0x9 => b'W',
        0xa => b'Y',
        0xb => b'H',
        0xc => b'K',
        0xd => b'D',
        0xe => b'B',
        0xf => b'N',
        0 => return Err(reserved_base_code()),
        _ => unreachable!(),
    })
}

pub(super) fn reserved_base_code() -> ReferenceError {
    invalid("reserved zero base code found in used payload")
}

/// The two bases of every packed byte. The reserved code decodes to zero.
pub(super) static BASE_PAIRS: [[u8; 2]; 256] = {
    let bases = b"\0ACMGRSVTWYHKDBN";
    let mut pairs = [[0; 2]; 256];
    let mut pair = 0;
    while pair < 256 {
        pairs[pair] = [bases[pair >> 4], bases[pair & 0x0f]];
        pair += 1;
    }
    pairs
};

#[inline]
pub(crate) fn packed_base_at(bytes: &[u8], global_offset: u64) -> u8 {
    let byte = bytes[(global_offset / 2) as usize];
    if global_offset.is_multiple_of(2) {
        byte >> 4
    } else {
        byte & 0x0f
    }
}

/// Sixteen packed bases from any position, the first in the highest nibble.
/// Positions beyond the payload read as zero, which is no base code.
#[inline]
pub(crate) fn packed_word(bytes: &[u8], position: u64) -> u64 {
    let start = (position / 2) as usize;
    let odd = position % 2;
    if let Some(window) = bytes.get(start..).and_then(|b| b.first_chunk::<9>()) {
        let high = u64::from_be_bytes(*window.first_chunk().unwrap());
        // Shifts by zero and by four keep the ninth byte out of even reads.
        (high << (4 * odd)) | ((u64::from(window[8]) >> 4) * odd)
    } else {
        (0..16)
            .map(|i| position + i)
            .fold(0, |word, p| match (p / 2) < bytes.len() as u64 {
                true => (word << 4) | u64::from(packed_base_at(bytes, p)),
                false => word << 4,
            })
    }
}

const LANES: u64 = 0x1111_1111_1111_1111;

/// The lowest bit of every nibble that is not zero.
#[inline]
pub(crate) fn occupied(word: u64) -> u64 {
    (word | (word >> 1) | (word >> 2) | (word >> 3)) & LANES
}

/// Sixteen codes that are all exactly A, C, G or T: one bit in every nibble.
#[inline]
fn definite(word: u64) -> bool {
    word & word.wrapping_sub(LANES) == 0 && occupied(word) == LANES
}

/// Where a window of bases needs a look at each base. A block is marked if it
/// holds another code than A, C, G and T, or the first base after a contig
/// boundary. A window that touches no marked block lies within one contig and
/// has only definite bases.
pub(super) struct IrregularBlocks {
    marks: Vec<u64>,
}

impl IrregularBlocks {
    const BASES: u64 = 256;

    /// The end of the last contig can open a block of its own.
    fn words(base_count: u64) -> u64 {
        (base_count / Self::BASES + 1).div_ceil(64)
    }

    /// Memory of the marks for a reference of this size.
    pub(super) fn bytes(base_count: u64) -> u64 {
        Self::words(base_count) * std::mem::size_of::<u64>() as u64
    }

    pub(super) fn new(
        bases: &[u8],
        base_count: u64,
        boundaries: impl Iterator<Item = u64>,
    ) -> Self {
        let bytes = (Self::BASES / 2) as usize;
        let mut marks = vec![0_u64; Self::words(base_count) as usize];
        for (i, block) in bases.chunks(bytes).enumerate() {
            let (words, rest) = block.as_chunks::<8>();
            let regular = rest.is_empty()
                && words
                    .iter()
                    .fold(true, |all, &w| all & definite(u64::from_ne_bytes(w)));
            marks[i / 64] |= u64::from(!regular) << (i % 64);
        }
        for block in boundaries.map(|b| b / Self::BASES) {
            marks[(block / 64) as usize] |= 1 << (block % 64);
        }
        Self { marks }
    }

    /// Long merged reads can cover a complete block between their endpoints.
    /// Check every intersected block before reading packed words.
    #[inline]
    pub(super) fn touch(&self, window: std::ops::Range<u64>) -> bool {
        debug_assert!(!window.is_empty());
        let first = window.start / Self::BASES;
        let last = (window.end - 1) / Self::BASES;
        (first..last + 1).any(|block| {
            // Only a corrupt index points further. Its hits need a check.
            self.marks
                .get((block / 64) as usize)
                .is_none_or(|&word| (word >> (block % 64)) & 1 != 0)
        })
    }
}

pub(super) fn validate_base_padding(total_base_count: u64, bases: &[u8]) -> Result<()> {
    if total_base_count % 2 == 1 {
        let last = bases
            .last()
            .ok_or_else(|| invalid("bases.bin is unexpectedly empty"))?;
        if last & 0x0f != 0 {
            return Err(invalid("unused bases.bin low nibble is not zero"));
        }
    }
    Ok(())
}

pub(super) fn map_file(path: &Path) -> Result<Mmap> {
    let file_error = |e| crate::runtime::input_file_error("reference bases", path, e);
    let file = File::open(path).map_err(file_error)?;
    // Completed reference artifacts are immutable for the lifetime of the mapping.
    Ok(unsafe { MmapOptions::new().map(&file) }.map_err(file_error)?)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pack(codes: &[u8]) -> Vec<u8> {
        codes
            .chunks(2)
            .map(|pair| (pair[0] << 4) | pair.get(1).copied().unwrap_or(0))
            .collect()
    }

    #[test]
    fn long_window_detects_a_mark_between_two_clear_blocks() {
        let mut codes = [8; 768];
        codes[350] = 15;
        let blocks = IrregularBlocks::new(&pack(&codes), 768, std::iter::empty());
        assert!(!blocks.touch(224..256));
        assert!(!blocks.touch(512..608));
        assert!(blocks.touch(224..608));
    }

    #[test]
    fn packed_words_match_single_bases_at_every_offset() {
        for length in [1, 15, 16, 17, 18, 40, 41] {
            let codes: Vec<u8> = (0..length).map(|i| (i * 7 % 16) as u8).collect();
            let bytes = pack(&codes);
            for start in 0..length + 3 {
                let word = packed_word(&bytes, start as u64);
                for i in 0..16 {
                    let expected = codes.get(start + i).copied().unwrap_or(0);
                    assert_eq!((word >> (60 - 4 * i)) as u8 & 15, expected);
                }
            }
        }
    }

    #[test]
    fn only_the_four_bases_leave_a_block_unmarked() {
        let regular = |i: usize| [1, 2, 4, 8][(i * i + i / 3) % 4];
        for code in 0..16 {
            // Every phase within a word, a byte and a block.
            for position in (256..512).chain([0, 255, 767, 768, 800]) {
                let mut codes: Vec<u8> = (0..1024).map(regular).collect();
                codes[position] = code;
                let blocks = IrregularBlocks::new(&pack(&codes), 1024, std::iter::empty());
                let ambiguous = !decode_base(code).is_ok_and(|b| b"ACGT".contains(&b));
                for block in 0..4 {
                    let window = block * 256..(block + 1) * 256;
                    let expected = ambiguous && window.contains(&position);
                    assert_eq!(
                        blocks.touch(window.start as u64..window.end as u64),
                        expected
                    );
                }
            }
        }
    }

    #[test]
    fn a_window_beyond_the_reference_touches_a_marked_block() {
        let blocks = IrregularBlocks::new(&pack(&[8; 512]), 512, std::iter::empty());
        assert!(!blocks.touch(0..31) && !blocks.touch(481..512));
        for start in [64 * 256, 64 * 256 - 1, 1 << 40, u64::MAX - 31] {
            assert!(blocks.touch(start..start + 31));
        }
    }

    #[test]
    fn windows_across_contig_boundaries_and_ends_touch_a_marked_block() {
        for total in [255, 256, 257, 511, 512, 513, 1000, 1001] {
            let codes = vec![8; total as usize];
            let boundaries = [0, 200, total];
            let blocks = IrregularBlocks::new(&pack(&codes), total, boundaries.into_iter());
            let held = std::mem::size_of_val(blocks.marks.as_slice());
            assert_eq!(IrregularBlocks::bytes(total), held as u64);
            for start in 0..total {
                for length in [1, 16, 31] {
                    let window = start..start + length;
                    let crosses = boundaries.iter().any(|&b| start < b && b < window.end);
                    assert!(blocks.touch(window) || !crosses);
                }
            }
            // Other complete blocks stay clear.
            assert!(total <= 512 || !blocks.touch(300..331));
        }
    }

    #[test]
    fn unused_packed_bits_are_validated() {
        assert!(validate_base_padding(3, &[0x12, 0x40]).is_ok());
        assert!(validate_base_padding(3, &[0x12, 0x41]).is_err());
    }

    #[test]
    fn all_iupac_codes_are_fixed() {
        let expected = [
            (b'A', 0x1),
            (b'C', 0x2),
            (b'M', 0x3),
            (b'G', 0x4),
            (b'R', 0x5),
            (b'S', 0x6),
            (b'V', 0x7),
            (b'T', 0x8),
            (b'W', 0x9),
            (b'Y', 0xa),
            (b'H', 0xb),
            (b'K', 0xc),
            (b'D', 0xd),
            (b'B', 0xe),
            (b'N', 0xf),
        ];
        for (base, code) in expected {
            assert_eq!(base_code(base), Some(code));
            assert_eq!(decode_base(code).unwrap(), base);
        }
        assert!(base_code(b'U').is_none());
        assert!(decode_base(0).is_err());
    }
}
