//! Fixed-size, randomly accessed scratch storage. A matrix that cannot be
//! admitted immediately goes to a temporary file without blocking a worker.
use super::memory::{MemoryAccount, MemoryCredit};
use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom, Write};
use std::path::Path;

// One filesystem-sized block amortizes adjacent reads in either direction.
pub(crate) const READ_BLOCK_BYTES: usize = 4096;

pub(crate) enum TempArray {
    Resident {
        bytes: Box<[u8]>,
        _credit: MemoryCredit,
    },
    Spilled {
        file: File,
        len: usize,
        block: Option<ReadBlock>,
    },
}

pub(crate) struct ReadBlock {
    bytes: Box<[u8]>,
    start: Option<usize>,
    _credit: MemoryCredit,
}

impl TempArray {
    pub(crate) fn new(len: usize, memory: Option<&MemoryAccount>, dir: &Path) -> io::Result<Self> {
        let try_credit = |n| -> io::Result<Option<MemoryCredit>> {
            let Some(memory) = memory else {
                return Ok(None);
            };
            let reserve = memory.progress_reserve_bytes;
            if n > memory.budget.limit_bytes().saturating_sub(reserve) {
                return Ok(None);
            }
            memory
                .budget
                .try_acquire_now(n, reserve)
                .map_err(io::Error::other)
        };
        if let Some(credit) = try_credit(len)? {
            return Ok(Self::Resident {
                bytes: vec![0; len].into_boxed_slice(),
                _credit: credit,
            });
        }
        let file = tempfile::tempfile_in(dir)?;
        file.set_len(len as u64)?;
        // If the matrix is smaller than a block, admitting that block would
        // require the same credit just declined. No buffer is mandatory.
        let block = if len > READ_BLOCK_BYTES {
            try_credit(READ_BLOCK_BYTES)?.map(|credit| ReadBlock {
                bytes: vec![0; READ_BLOCK_BYTES].into_boxed_slice(),
                start: None,
                _credit: credit,
            })
        } else {
            None
        };
        Ok(Self::Spilled { file, len, block })
    }

    /// Read one aligned little-endian traceback mask.
    pub(crate) fn read_u16(&mut self, index: usize) -> io::Result<u16> {
        let offset = index * size_of::<u16>();
        let bytes = match self {
            Self::Resident { bytes, .. } => [bytes[offset], bytes[offset + 1]],
            Self::Spilled {
                file,
                len,
                block: Some(block),
            } if index < *len / 2 => {
                let within = offset % READ_BLOCK_BYTES;
                let start = offset - within;
                if block.start != Some(start) {
                    block.start = None;
                    file.seek(SeekFrom::Start(start as u64))?;
                    let n = READ_BLOCK_BYTES.min(*len - start);
                    file.read_exact(&mut block.bytes[..n])?;
                    block.start = Some(start);
                }
                [block.bytes[within], block.bytes[within + 1]]
            }
            Self::Spilled { file, .. } => {
                file.seek(SeekFrom::Start(offset as u64))?;
                let mut bytes = [0; 2];
                file.read_exact(&mut bytes)?;
                bytes
            }
        };
        Ok(u16::from_le_bytes(bytes))
    }

    pub(crate) fn write(&mut self, offset: usize, data: &[u8]) -> io::Result<()> {
        match self {
            Self::Resident { bytes, .. } => {
                bytes[offset..offset + data.len()].copy_from_slice(data);
                Ok(())
            }
            Self::Spilled { file, block, .. } => {
                if let Some(block) = block {
                    block.start = None;
                }
                file.seek(SeekFrom::Start(offset as u64))?;
                file.write_all(data)
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::runtime::memory::MemoryBudget;

    #[test]
    fn scratch_bytes_survive_identical_accesses_with_or_without_credit() {
        let tmp = tempfile::tempdir().unwrap();
        let budget = MemoryBudget::new(8192).unwrap();
        let account = MemoryAccount::new(&budget, 2048);
        // Resident, buffered spill, and spill with no spare block credit.
        for (held, charged) in [(0, 6144), (1, READ_BLOCK_BYTES), (4096, 0)] {
            let _other = budget.reserve(held).unwrap();
            let mut array = TempArray::new(6144, Some(&account), tmp.path()).unwrap();
            assert_eq!(budget.snapshot().current_bytes, held + charged);
            array.write(4094, &[8, 7, 6, 5]).unwrap();
            assert_eq!(array.read_u16(2047).unwrap().to_le_bytes(), [8, 7]);
            array.write(4095, &[9, 10]).unwrap();
            assert_eq!(array.read_u16(2047).unwrap().to_le_bytes(), [8, 9]);
            assert_eq!(array.read_u16(2048).unwrap().to_le_bytes(), [10, 5]);
            array.write(6142, &[19, 20]).unwrap();
            assert_eq!(array.read_u16(3071).unwrap().to_le_bytes(), [19, 20]);
            assert_eq!(array.read_u16(2047).unwrap().to_le_bytes(), [8, 9]);
            drop(array);
            assert_eq!(budget.snapshot().current_bytes, held);
        }
        assert_eq!(tmp.path().read_dir().unwrap().count(), 0);
    }

    #[test]
    fn scratch_uses_selected_directory_and_propagates_spill_errors() {
        let tmp = tempfile::tempdir().unwrap();
        assert!(
            matches!(TempArray::new(6144, None, &tmp.path().join("absent")),
            Err(e) if e.kind() == io::ErrorKind::NotFound)
        );
        let file = tempfile::NamedTempFile::new_in(tmp.path()).unwrap();
        let mut array = TempArray::Spilled {
            file: File::open(file.path()).unwrap(),
            len: 1,
            block: None,
        };
        assert!(array.write(0, &[1, 2]).is_err());
        assert_eq!(
            array.read_u16(0).unwrap_err().kind(),
            io::ErrorKind::UnexpectedEof
        );
    }
}
