//! Transient complete-molecule CpG calls for condition-to-condition comparisons.
//! Partial endpoint collisions can contribute to native totals without identifying a molecule.
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

use serde::{Deserialize, Serialize};

use super::molecule::ContextCallCounts;
use crate::fragment_record::{GenomicOrientation, JunctionCut};
use crate::runtime::external_sort::{
    ExternalSortConfig, ExternalSorter, SortEncoder, SortRecordCodec, SpillDiskTracker,
};
use crate::runtime::memory::MemoryBudget;

/// A strand-specific cytosine in the same coordinate system as the native reducer.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub(crate) struct Locus(pub u64, pub u64, pub GenomicOrientation);

#[derive(Debug, Clone, Serialize, Deserialize)]
pub(crate) struct GroupCalls {
    pub representative: u64,
    pub cuts: Vec<JunctionCut>,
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
    fn decode_record(&self, encoded: &[u8]) -> Result<Row, String> {
        postcard::from_bytes(encoded).map_err(|e| e.to_string())
    }
}

pub(crate) struct CallRecords<'a> {
    rows: ExternalSorter<'a, Row, Codec>,
    complete: [u64; 3],
}
impl<'a> CallRecords<'a> {
    pub(super) fn new(
        config: &ExternalSortConfig,
        memory: &'a MemoryBudget,
        spill: &'a SpillDiskTracker,
    ) -> Result<Self, String> {
        let mut config = config.clone();
        config.temp_root.set_file_name("calibration-call-sort");
        Ok(Self {
            rows: ExternalSorter::new(Codec, &config, memory, spill).map_err(|e| e.to_string())?,
            complete: [0; 3],
        })
    }
    pub(super) fn push(&mut self, key: &[u8], item: Item) -> Result<(), String> {
        if let Item::Calls(group) = &item {
            for &(_, state) in &group.sites {
                self.complete[usize::from(state)] += 1;
            }
        }
        self.rows
            .push(Row {
                key: key.to_vec(),
                item,
            })
            .map_err(|e| e.to_string())
    }
    pub(super) fn finish(self, path: &Path, all: ContextCallCounts) -> Result<(), String> {
        let native = [all.methylated, all.unmethylated, all.no_call];
        let mut writer = BufWriter::new(File::create(path).map_err(|e| e.to_string())?);
        for (total, complete) in native.into_iter().zip(self.complete) {
            writer
                .write_all(&(total - complete).to_le_bytes())
                .map_err(|e| e.to_string())?;
        }
        self.rows
            .finish(|row| write_row(&mut writer, &row))
            .map_err(|e| e.to_string())?;
        writer.flush().map_err(|e| e.to_string())
    }
}

fn write_row(writer: &mut impl Write, row: &Row) -> Result<(), String> {
    let data = postcard::to_allocvec(row).map_err(|e| e.to_string())?;
    writer
        .write_all(&(data.len() as u64).to_le_bytes())
        .and_then(|()| writer.write_all(&data))
        .map_err(|e| e.to_string())
}

/// Reading one record at a time bounds memory by one representative's evidence,
/// independent of the number of input pairs or duplicates in a single group.
pub(crate) struct Cursor {
    reader: BufReader<File>,
    buffer: Vec<u8>,
    pub partial: [u64; 3],
    pub row: Option<Row>,
}
impl Cursor {
    pub(crate) fn open(path: &Path) -> Result<Self, String> {
        let mut reader = BufReader::new(File::open(path).map_err(|e| e.to_string())?);
        let mut partial = [0; 3];
        for n in &mut partial {
            *n = read_u64(&mut reader).map_err(|e| e.to_string())?;
        }
        let mut this = Self {
            reader,
            buffer: Vec::new(),
            partial,
            row: None,
        };
        this.advance()?;
        Ok(this)
    }
    pub(crate) fn take(&mut self) -> Result<Row, String> {
        let row = self.row.take().expect("cursor points to a row");
        self.advance()?;
        Ok(row)
    }
    fn advance(&mut self) -> Result<(), String> {
        if self
            .reader
            .fill_buf()
            .map_err(|e| e.to_string())?
            .is_empty()
        {
            self.row = None;
            return Ok(());
        }
        let n = read_u64(&mut self.reader).map_err(|e| e.to_string())?;
        self.buffer
            .resize(usize::try_from(n).map_err(|e| e.to_string())?, 0);
        self.reader
            .read_exact(&mut self.buffer)
            .map_err(|e| e.to_string())?;
        self.row = Some(postcard::from_bytes(&self.buffer).map_err(|e| e.to_string())?);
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
    fn spill_orders_duplicate_members_and_preserves_native_partial_remainder() {
        let temp = tempfile::tempdir().unwrap();
        let memory = MemoryBudget::new(64 * 1024).unwrap();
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
                    cuts: Vec::new(),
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
        journal
            .finish(
                &path,
                ContextCallCounts {
                    methylated: 3,
                    unmethylated: 2,
                    no_call: 1,
                    callable_sites: 0,
                },
            )
            .unwrap();
        assert!(spill.high_water_bytes() > 0);
        let mut cursor = Cursor::open(&path).unwrap();
        assert_eq!(cursor.partial, [3, 1, 0]);
        for expected in 0..500 {
            assert!(matches!(cursor.take().unwrap().item,Item::Duplicate(n) if n==expected));
        }
        assert!(
            matches!(cursor.take().unwrap().item,Item::Calls(group) if group.representative==500 && group.sites.len()==2)
        );
        assert!(cursor.row.is_none());
    }
}
