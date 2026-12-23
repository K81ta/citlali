use super::error::{invalid, Result};
use memmap2::{Mmap, MmapOptions};
use sha2::{Digest, Sha256};
use std::fs::{File, OpenOptions};
use std::io::{BufWriter, Read, Seek, SeekFrom, Write};
use std::path::Path;

pub(crate) const BASE_CODE_T: u8 = 0x8;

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

pub(super) struct DigestFile {
    writer: BufWriter<File>,
    hasher: Sha256,
    bytes: u64,
}

impl DigestFile {
    pub(super) fn create(path: &Path) -> Result<Self> {
        let file = OpenOptions::new().create_new(true).write(true).open(path)?;
        Ok(Self {
            writer: BufWriter::new(file),
            hasher: Sha256::new(),
            bytes: 0,
        })
    }

    pub(super) fn write_all(&mut self, bytes: &[u8]) -> Result<()> {
        self.writer.write_all(bytes)?;
        self.hasher.update(bytes);
        self.bytes += bytes.len() as u64;
        Ok(())
    }

    pub(super) fn finish(mut self) -> Result<(u64, [u8; 32])> {
        self.writer.flush()?;
        self.writer.get_ref().sync_all()?;
        let digest: [u8; 32] = self.hasher.finalize().into();
        Ok((self.bytes, digest))
    }
}

#[derive(Default)]
struct NibblePacker {
    pending_high: Option<u8>,
}

impl NibblePacker {
    fn push(&mut self, code: u8) -> Option<u8> {
        if let Some(high) = self.pending_high.take() {
            Some((high << 4) | code)
        } else {
            self.pending_high = Some(code);
            None
        }
    }

    fn finish(&mut self) -> Option<u8> {
        self.pending_high.take().map(|high| high << 4)
    }
}

#[derive(Default)]
struct BitPacker {
    current: u8,
    used: u8,
}

impl BitPacker {
    fn push(&mut self, masked: bool) -> Option<u8> {
        if masked {
            self.current |= 1_u8 << (7 - self.used);
        }
        self.used += 1;
        if self.used == 8 {
            let byte = self.current;
            self.current = 0;
            self.used = 0;
            Some(byte)
        } else {
            None
        }
    }

    fn finish(&mut self) -> Option<u8> {
        if self.used != 0 {
            let byte = self.current;
            self.current = 0;
            self.used = 0;
            Some(byte)
        } else {
            None
        }
    }
}

pub(super) struct GlobalBaseWriter {
    file: DigestFile,
    batch: ByteBatch,
    packer: NibblePacker,
}

impl GlobalBaseWriter {
    pub(super) fn new(path: &Path) -> Result<Self> {
        Ok(Self {
            file: DigestFile::create(path)?,
            batch: ByteBatch::new(),
            packer: NibblePacker::default(),
        })
    }

    pub(super) fn push(&mut self, code: u8) -> Result<()> {
        if let Some(byte) = self.packer.push(code) {
            if let Some(bytes) = self.batch.push(byte) {
                self.file.write_all(bytes)?;
            }
        }
        Ok(())
    }

    pub(super) fn finish(mut self) -> Result<(u64, [u8; 32])> {
        self.file.write_all(self.batch.tail())?;
        if let Some(byte) = self.packer.finish() {
            self.file.write_all(&[byte])?;
        }
        self.file.finish()
    }
}

pub(super) struct GlobalMaskWriter {
    file: DigestFile,
    batch: ByteBatch,
    packer: BitPacker,
}

impl GlobalMaskWriter {
    pub(super) fn new(path: &Path) -> Result<Self> {
        Ok(Self {
            file: DigestFile::create(path)?,
            batch: ByteBatch::new(),
            packer: BitPacker::default(),
        })
    }

    pub(super) fn push(&mut self, masked: bool) -> Result<()> {
        if let Some(byte) = self.packer.push(masked) {
            if let Some(bytes) = self.batch.push(byte) {
                self.file.write_all(bytes)?;
            }
        }
        Ok(())
    }

    pub(super) fn finish(mut self) -> Result<(u64, [u8; 32])> {
        self.file.write_all(self.batch.tail())?;
        if let Some(byte) = self.packer.finish() {
            self.file.write_all(&[byte])?;
        }
        self.file.finish()
    }
}

pub(super) struct PackedBaseDigest {
    hasher: Sha256,
    batch: ByteBatch,
    packer: NibblePacker,
}

impl PackedBaseDigest {
    pub(super) fn new() -> Self {
        Self {
            hasher: Sha256::new(),
            batch: ByteBatch::new(),
            packer: NibblePacker::default(),
        }
    }

    pub(super) fn push(&mut self, code: u8) {
        if let Some(byte) = self.packer.push(code) {
            if let Some(bytes) = self.batch.push(byte) {
                self.hasher.update(bytes);
            }
        }
    }

    pub(super) fn finish(mut self) -> [u8; 32] {
        self.hasher.update(self.batch.tail());
        if let Some(byte) = self.packer.finish() {
            self.hasher.update([byte]);
        }
        self.hasher.finalize().into()
    }
}

pub(super) struct PackedMaskDigest {
    hasher: Sha256,
    batch: ByteBatch,
    packer: BitPacker,
}

impl PackedMaskDigest {
    pub(super) fn new() -> Self {
        Self {
            hasher: Sha256::new(),
            batch: ByteBatch::new(),
            packer: BitPacker::default(),
        }
    }

    pub(super) fn push(&mut self, masked: bool) {
        if let Some(byte) = self.packer.push(masked) {
            if let Some(bytes) = self.batch.push(byte) {
                self.hasher.update(bytes);
            }
        }
    }

    pub(super) fn finish(mut self) -> [u8; 32] {
        self.hasher.update(self.batch.tail());
        if let Some(byte) = self.packer.finish() {
            self.hasher.update([byte]);
        }
        self.hasher.finalize().into()
    }
}

pub(crate) fn base_code(base: u8) -> Option<u8> {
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
        0 => return Err(invalid("reserved zero base code found in used payload")),
        _ => unreachable!(),
    })
}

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

    /// Whether a window of at most one block touches a marked block. Only
    /// flanks beyond the first or the last contig can leave the reference.
    /// They cross a boundary, and the boundary marks the block before them.
    #[inline]
    pub(super) fn touch(&self, window: std::ops::Range<u64>) -> bool {
        debug_assert!(!window.is_empty() && window.end - window.start <= Self::BASES);
        let marked = |position: u64| {
            let block = position / Self::BASES;
            // Only a corrupt index points further. Its hits need a check.
            self.marks
                .get((block / 64) as usize)
                .is_none_or(|&word| (word >> (block % 64)) & 1 != 0)
        };
        marked(window.start) || marked(window.end - 1)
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

pub(super) fn validate_mask_padding(total_base_count: u64, path: &Path) -> Result<()> {
    let mut file = File::open(path)?;
    let remainder = (total_base_count % 8) as u8;
    if remainder != 0 {
        // The mask is not needed for alignment. Inspect only its final byte
        // when padding bits exist, without keeping its payload mapped.
        file.seek(SeekFrom::End(-1))?;
        let mut last = [0_u8; 1];
        file.read_exact(&mut last)?;
        let unused_mask = (1_u8 << (8 - remainder)) - 1;
        if last[0] & unused_mask != 0 {
            return Err(invalid("unused mask.bin bits are not zero"));
        }
    }
    Ok(())
}

pub(super) fn map_file(path: &Path) -> Result<Mmap> {
    let file = File::open(path)?;
    // Completed reference artifacts are immutable for the lifetime of the mapping.
    Ok(unsafe { MmapOptions::new().map(&file)? })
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
