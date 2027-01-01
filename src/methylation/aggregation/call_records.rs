//! Transient CpG calls of single molecules for condition-to-condition comparisons.
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::Path;

use serde::{Deserialize, Serialize};

use super::decode::RowDecoder;
use crate::fragment_record::GenomicOrientation;
use crate::runtime::external_sort::{
    ExternalSortConfig, ExternalSorter, SortEncoder, SortRecordCodec, SpillDiskTracker,
};
use crate::runtime::memory::Capacity;

/// A strand-specific cytosine in the same coordinate system as the native reducer.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub(crate) struct Locus(pub u64, pub u64, pub GenomicOrientation);

#[derive(Debug, Clone, Serialize, Deserialize)]
pub(crate) struct GroupCalls {
    pub representative: u64,
    pub sites: Vec<(Locus, u8)>, // Native reducer order: M, U, NoCall.
}
#[derive(Debug, Serialize, Deserialize)]
pub(crate) enum Item {
    Duplicate(u64),
    Calls(GroupCalls),
}
#[derive(Debug, Serialize, Deserialize)]
pub(crate) struct Row {
    pub key: Vec<u8>,
    pub item: Item,
}

struct Codec;
impl SortRecordCodec<Row> for Codec {
    fn encode_sort_key(&self, row: &Row, out: &mut SortEncoder<'_>) -> Result<(), postcard::Error> {
        // Keep the variable-length molecular key separate from the member ordering.
        out.extend(&(row.key.len() as u64).to_be_bytes())?;
        out.extend(&row.key)?;
        match row.item {
            Item::Duplicate(ordinal) => {
                out.push(0)?;
                out.extend(&ordinal.to_be_bytes())
            }
            Item::Calls(_) => out.push(1),
        }
    }
    fn encode_record(&self, row: &Row, out: &mut SortEncoder<'_>) -> Result<(), postcard::Error> {
        out.postcard(row)
    }
}

// A zero length cannot describe a Row. It introduces the mandatory
// trailer, even for an empty comparison. Cover lengths as well as payloads
// so that losing a whole group cannot look like a clean EOF.
#[derive(Default)]
struct JournalCheck {
    bytes: u64,
    crc: crc32fast::Hasher,
}

impl JournalCheck {
    fn record(&mut self, payload: &[u8]) -> Result<[u8; 8], String> {
        let n = payload.len() as u64;
        self.bytes = self
            .bytes
            .checked_add(8)
            .and_then(|b| b.checked_add(n))
            .ok_or("calibration journal size overflow")?;
        let header = n.to_le_bytes();
        self.crc.update(&header);
        self.crc.update(payload);
        Ok(header)
    }

    fn trailer(self) -> [u8; 12] {
        let mut trailer = [0; 12];
        trailer[..8].copy_from_slice(&self.bytes.to_le_bytes());
        trailer[8..].copy_from_slice(&self.crc.finalize().to_le_bytes());
        trailer
    }
}

pub(crate) struct CallRecords<'a> {
    rows: ExternalSorter<'a, Row, Codec>,
}
impl<'a> CallRecords<'a> {
    pub(super) fn new(
        config: &ExternalSortConfig,
        memory: &Capacity,
        spill: &'a SpillDiskTracker,
    ) -> Result<Self, String> {
        let mut config = config.clone();
        config.temp_root.set_file_name("calibration-call-sort");
        Ok(Self {
            rows: ExternalSorter::new(Codec, &config, memory, spill).map_err(|e| e.to_string())?,
        })
    }
    pub(super) fn push(&mut self, key: &[u8], item: Item) -> Result<(), String> {
        self.rows
            .push(Row {
                key: key.to_vec(),
                item,
            })
            .map_err(|e| e.to_string())
    }
    pub(super) fn finish(self, path: &Path) -> Result<(), String> {
        let mut writer = BufWriter::new(File::create_new(path).map_err(|e| e.to_string())?);
        let mut check = JournalCheck::default();
        self.rows
            .finish_borrowed(|_, _, payload| {
                writer
                    .write_all(&check.record(payload)?)
                    .and_then(|()| writer.write_all(payload))
                    .map_err(|e| e.to_string())
            })
            .map_err(|e| e.to_string())?;
        writer
            .write_all(&0u64.to_le_bytes())
            .and_then(|()| writer.write_all(&check.trailer()))
            .and_then(|()| writer.flush())
            .map_err(|e| e.to_string())
    }
}

/// A comparison keeps one current group and a lookahead row per cursor.
/// Each row must fit together with its encoded frame while being read.
pub(crate) struct Cursor {
    reader: BufReader<File>,
    check: JournalCheck,
    capacity: Capacity,
    pub row: Option<Row>,
}
impl Cursor {
    pub(crate) fn open(path: &Path, memory: Capacity) -> Result<Self, String> {
        const BUFFER: usize = 8192;
        let capacity = memory.after(BUFFER)?.share(2)?;
        let mut this = Self {
            reader: BufReader::with_capacity(BUFFER, File::open(path).map_err(|e| e.to_string())?),
            capacity,
            check: JournalCheck::default(),
            row: None,
        };
        this.advance()?;
        Ok(this)
    }
    pub(crate) fn take(&mut self) -> Result<Row, String> {
        let row = self
            .row
            .take()
            .ok_or("missing representative in calibration rows")?;
        self.advance()?;
        Ok(row)
    }
    fn advance(&mut self) -> Result<(), String> {
        let n = read_u64(&mut self.reader)
            .map_err(|e| format!("read calibration row or trailer: {e}"))?;
        if n == 0 {
            let mut trailer = [0; 12];
            self.reader
                .read_exact(&mut trailer)
                .map_err(|e| format!("read calibration trailer: {e}"))?;
            if trailer != std::mem::take(&mut self.check).trailer()
                || self.reader.read(&mut [0]).map_err(|e| e.to_string())? != 0
            {
                return Err("calibration journal integrity check failed".into());
            }
            self.row = None;
            return Ok(());
        }
        let n = usize::try_from(n).map_err(|e| e.to_string())?;
        self.capacity.check(n).map_err(|e| e.to_string())?;
        let mut buffer = Vec::new();
        buffer.try_reserve_exact(n).map_err(|e| e.to_string())?;
        buffer.resize(n, 0);
        self.reader
            .read_exact(&mut buffer)
            .map_err(|e| e.to_string())?;
        self.check.record(&buffer)?;
        let mut row = RowDecoder::new(&buffer, self.capacity.limit_bytes() - n);
        let key = row.list(|r| r.take())?;
        let item = match row.take::<u32>()? {
            0 => Item::Duplicate(row.take()?),
            1 => Item::Calls(GroupCalls {
                representative: row.take()?,
                sites: row.list(|r| {
                    let (site, state) = r.take::<(Locus, u8)>()?;
                    if state > 2 {
                        return Err("invalid calibration call state".into());
                    }
                    Ok((site, state))
                })?,
            }),
            _ => return Err("invalid calibration row type".into()),
        };
        row.finish()?;
        self.row = Some(Row { key, item });
        Ok(())
    }
}
fn read_u64(r: &mut impl Read) -> io::Result<u64> {
    let mut b = [0; 8];
    r.read_exact(&mut b)?;
    Ok(u64::from_le_bytes(b))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn malformed_frame_and_nested_lengths_fail_before_allocation() {
        let temp = tempfile::tempdir().unwrap();
        let memory = Capacity::new(64 << 10).unwrap();
        let path = temp.path().join("calls");
        std::fs::write(&path, u64::MAX.to_le_bytes()).unwrap();
        assert!(Cursor::open(&path, memory)
            .err()
            .unwrap()
            .contains("memory request"));
        let oversized = postcard::to_allocvec(&usize::MAX).unwrap();
        std::fs::write(
            &path,
            [&(oversized.len() as u64).to_le_bytes()[..], &oversized].concat(),
        )
        .unwrap();
        assert!(Cursor::open(&path, memory)
            .err()
            .unwrap()
            .contains("truncated"));
    }

    #[test]
    fn empty_journal_is_distinct_from_an_incomplete_or_damaged_file() {
        let temp = tempfile::tempdir().unwrap();
        let memory = Capacity::new(64 << 10).unwrap();
        let config = ExternalSortConfig::dedicated(temp.path().join("sort"));
        let tracker = SpillDiskTracker::new();
        let path = temp.path().join("calls");
        let empty = CallRecords::new(&config, &memory, &tracker).unwrap();
        empty.finish(&path).unwrap();
        assert!(Cursor::open(&path, memory).unwrap().row.is_none());
        let mut bytes = std::fs::read(&path).unwrap();
        for n in 0..bytes.len() {
            std::fs::write(&path, &bytes[..n]).unwrap();
            assert!(Cursor::open(&path, memory).is_err());
        }
        bytes.push(1);
        std::fs::write(&path, &bytes).unwrap();
        assert!(Cursor::open(&path, memory).is_err());
    }

    #[test]
    fn spill_orders_duplicate_members_before_the_representative() {
        let temp = tempfile::tempdir().unwrap();
        let memory = Capacity::new(64 * 1024).unwrap();
        let spill = SpillDiskTracker::new();
        let cfg = ExternalSortConfig {
            temp_root: temp.path().join("quant"),
            run_budget_divisor: 12,
            merge_fan_in: 2,
        };
        let mut journal = CallRecords::new(&cfg, &memory, &spill).unwrap();
        let key = b"molecule";
        journal
            .push(
                key,
                Item::Calls(GroupCalls {
                    representative: 500,
                    sites: vec![
                        (Locus(0, 4, GenomicOrientation::Forward), 1),
                        (Locus(0, 5, GenomicOrientation::Reverse), 2),
                    ],
                }),
            )
            .unwrap();
        for n in (0..500).rev() {
            journal.push(key, Item::Duplicate(n)).unwrap();
        }
        let path = temp.path().join("calls");
        journal.finish(&path).unwrap();
        assert!(spill.high_water_bytes() > 0);
        let mut cursor = Cursor::open(&path, memory).unwrap();
        for expected in 0..500 {
            assert!(matches!(cursor.take().unwrap().item,Item::Duplicate(n) if n==expected));
        }
        assert!(
            matches!(cursor.take().unwrap().item,Item::Calls(group) if group.representative==500 && group.sites.len()==2)
        );
        assert!(cursor.row.is_none());
    }
}
