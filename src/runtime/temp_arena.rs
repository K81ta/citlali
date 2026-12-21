//! Fixed-size, randomly accessed scratch storage. A matrix that cannot be
//! admitted immediately goes to a temporary file without blocking a worker.
use super::memory::{MemoryAccount, MemoryCredit};
use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom, Write};

pub(crate) enum TempArray {
    Resident {
        bytes: Box<[u8]>,
        _credit: MemoryCredit,
    },
    Spilled(File),
}

impl TempArray {
    pub(crate) fn new(len: usize, memory: Option<&MemoryAccount>) -> io::Result<Self> {
        if let Some(memory) = memory {
            let reserve = memory.progress_reserve_bytes;
            if len <= memory.budget.limit_bytes().saturating_sub(reserve) {
                if let Some(credit) = memory
                    .budget
                    .try_acquire_now(len, reserve)
                    .map_err(io::Error::other)?
                {
                    return Ok(Self::Resident {
                        bytes: vec![0; len].into_boxed_slice(),
                        _credit: credit,
                    });
                }
            }
        }
        let file = tempfile::tempfile()?;
        file.set_len(len as u64)?;
        Ok(Self::Spilled(file))
    }

    pub(crate) fn read(&mut self, offset: usize, out: &mut [u8]) -> io::Result<()> {
        match self {
            Self::Resident { bytes, .. } => {
                out.copy_from_slice(&bytes[offset..offset + out.len()]);
                Ok(())
            }
            Self::Spilled(file) => {
                file.seek(SeekFrom::Start(offset as u64))?;
                file.read_exact(out)
            }
        }
    }

    pub(crate) fn write(&mut self, offset: usize, data: &[u8]) -> io::Result<()> {
        match self {
            Self::Resident { bytes, .. } => {
                bytes[offset..offset + data.len()].copy_from_slice(data);
                Ok(())
            }
            Self::Spilled(file) => {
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
        let budget = MemoryBudget::new(8192).unwrap();
        let account = MemoryAccount::new(&budget, 2048);
        for held in [0, 1] {
            let _other = budget.reserve(held).unwrap();
            let mut array = TempArray::new(6144, Some(&account)).unwrap();
            assert_eq!(
                budget.snapshot().current_bytes,
                if held == 0 { 6144 } else { 1 }
            );
            array.write(4094, &[8, 7, 6, 5]).unwrap();
            array.write(4095, &[9, 10]).unwrap();
            array.write(6142, &[19, 20]).unwrap();
            let mut out = [0; 6];
            array.read(6142, &mut out[..2]).unwrap();
            assert_eq!(out[..2], [19, 20]);
            array.read(4093, &mut out).unwrap();
            assert_eq!(out, [0, 8, 9, 10, 5, 0]);
            drop(array);
            assert_eq!(budget.snapshot().current_bytes, held);
        }
    }

    #[test]
    fn scratch_write_reports_spill_io_errors() {
        let tmp = tempfile::NamedTempFile::new().unwrap();
        let mut array = TempArray::Spilled(File::open(tmp.path()).unwrap());
        assert!(array.write(0, &[1, 2]).is_err());
    }
}
