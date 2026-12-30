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
    let pairs = word | (word >> 2);
    (pairs | (pairs >> 1)) & LANES
}

/// Sixteen codes that are all exactly A, C, G or T: one bit in every nibble.
#[inline]
pub(super) fn definite(word: u64) -> bool {
    // The first zero nibble borrows and sets its high bit. Otherwise
    // subtraction is lane-wise and clears only a one-hot code.
    word.wrapping_sub(LANES) & (word | (LANES << 3)) == 0
}

/// The verifier loads whole native words starting at the byte of the
/// first base. Check those same words, including any unscored nibbles.
/// A short final load, padding or an ambiguous code needs scalar access.
#[inline]
pub(super) fn definite_words(bases: &[u8], window: std::ops::Range<u64>) -> bool {
    let first = (window.start / 2) as usize;
    let words = (window.end - window.start + window.start % 2).div_ceil(16) as usize;
    bases
        .get(first..first + words * 8)
        .is_some_and(scalar_words)
}

fn scalar_words(bytes: &[u8]) -> bool {
    bytes
        .as_chunks::<8>()
        .0
        .iter()
        .all(|&w| definite(u64::from_ne_bytes(w)))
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
    fn definite_checks_zero_and_ambiguous_codes_across_nibble_boundaries() {
        for offset in 0..=12 {
            let shift = 4 * offset;
            for codes in 0..=u16::MAX {
                let word = (LANES & !(0xffff << shift)) | (u64::from(codes) << shift);
                assert_eq!(
                    definite(word),
                    (0..4).all(|i| ((codes >> (4 * i)) & 15).is_power_of_two())
                );
            }
        }
    }

    #[test]
    fn long_window_detects_ambiguity_between_definite_ends() {
        let mut codes = [8; 768];
        codes[350] = 15;
        let packed = pack(&codes);
        assert!(definite_words(&packed, 224..256));
        assert!(definite_words(&packed, 512..608));
        assert!(!definite_words(&packed, 224..608));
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
    fn only_the_four_definite_codes_allow_packed_verification() {
        let regular = |i: usize| [1, 2, 4, 8][(i * i + i / 3) % 4];
        for code in 0..16 {
            for position in 0..64 {
                let mut codes: Vec<u8> = (0..64).map(regular).collect();
                codes[position] = code;
                let packed = pack(&codes);
                let valid = decode_base(code).is_ok_and(|b| b"ACGT".contains(&b));
                for start in 0_u64..32 {
                    for len in 1..=17 {
                        let window = start..start + len;
                        let first = start & !1;
                        let end = first + (window.end - first).next_multiple_of(16);
                        assert_eq!(
                            definite_words(&packed, window),
                            valid || !(first..end).contains(&(position as u64)),
                            "code={code}, position={position}, start={start}, len={len}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn partial_final_words_and_padding_require_scalar_access() {
        for count in 16..=64 {
            let packed = pack(&vec![8; count]);
            for start in 0..count {
                for end in start + 1..=count {
                    let first = start & !1;
                    let rounded = first + (end - first).next_multiple_of(16);
                    assert_eq!(
                        definite_words(&packed, start as u64..end as u64),
                        rounded <= count,
                        "count={count}, start={start}, end={end}"
                    );
                }
            }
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
