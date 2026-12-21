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

pub(super) fn base_code(base: u8) -> Option<u8> {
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

pub(super) fn decode_base(code: u8) -> Result<u8> {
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
