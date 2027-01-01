//! Exact counters with a bounded dense prefix. Only the sorted, reduced tail
//! survives the sorter. Summary clones share temporary files until the last
//! reader drops them. On Windows their parent must remain in place until then.
use crate::runtime::external_sort::{
    ExternalSortConfig, ExternalSorter, SortEncoder, SortRecordCodec, SpillDiskTracker,
};
use crate::runtime::memory::Capacity;
use serde::{
    ser::{Error as _, SerializeMap},
    Serialize, Serializer,
};
use std::{
    fs::File,
    io::{BufReader, BufWriter, Read, Seek, Write},
    path::PathBuf,
    sync::{Arc, Mutex},
};

const DENSE_SLOTS: usize = 513;

pub(crate) fn add(dst: &mut u64, n: u64) -> Result<(), String> {
    *dst = dst.checked_add(n).ok_or("QC count overflow")?;
    Ok(())
}

struct Delta<const N: usize> {
    series: u8,
    key: u64,
    counts: [u64; N],
}

struct Codec;
impl<const N: usize> SortRecordCodec<Delta<N>> for Codec {
    fn encode_sort_key(
        &self,
        row: &Delta<N>,
        out: &mut SortEncoder<'_>,
    ) -> Result<(), postcard::Error> {
        out.push(row.series)?;
        out.extend(&row.key.to_be_bytes())
    }
    fn encode_record(
        &self,
        row: &Delta<N>,
        out: &mut SortEncoder<'_>,
    ) -> Result<(), postcard::Error> {
        // An observation changes only a few columns, particularly for M-bias.
        for (i, &n) in row.counts.iter().enumerate() {
            if n != 0 {
                out.push(i as u8)?;
                out.extend(&n.to_le_bytes())?;
            }
        }
        Ok(())
    }
}

pub(crate) struct Counters<'a, const N: usize, const K: usize> {
    dense: [Vec<[u64; N]>; K],
    sorter: ExternalSorter<'a, Delta<N>, Codec>,
    root: PathBuf,
    buffer: usize,
}

impl<'a, const N: usize, const K: usize> Counters<'a, N, K> {
    pub(crate) fn new(
        config: &ExternalSortConfig,
        memory: &Capacity,
        tracker: &'a SpillDiskTracker,
    ) -> Result<Self, String> {
        const {
            assert!(N > 0 && N <= 256 && K > 0 && K <= 256);
        }
        let limit = memory.limit_bytes();
        // Index zero is needed for uncovered sites. Cycles use indices 1..=512.
        let slots = (limit / 4 / K / size_of::<[u64; N]>()).min(DENSE_SLOTS);
        let buffer = (limit / 8 / K).min(8192);
        let remaining = limit - K * (slots * size_of::<[u64; N]>() + buffer);
        let capacity = Capacity::new(remaining).map_err(|e| e.to_string())?;
        Ok(Self {
            dense: std::array::from_fn(|_| vec![[0; N]; slots]),
            sorter: ExternalSorter::new(Codec, config, &capacity, tracker)
                .map_err(|e| e.to_string())?,
            root: config.temp_root.clone(),
            buffer,
        })
    }

    // M-bias changes exactly one of 24 counters per observation.
    pub(crate) fn increment(
        &mut self,
        series: usize,
        key: u64,
        column: usize,
    ) -> Result<(), String> {
        if key < self.dense[series].len() as u64 {
            return add(&mut self.dense[series][key as usize][column], 1);
        }
        let mut counts = [0; N];
        counts[column] = 1;
        self.spill(series, key, counts)
    }

    pub(crate) fn observe(
        &mut self,
        series: usize,
        key: u64,
        counts: [u64; N],
    ) -> Result<(), String> {
        if key < self.dense[series].len() as u64 {
            combine(&mut self.dense[series][key as usize], counts)
        } else {
            self.spill(series, key, counts)
        }
    }

    fn spill(&mut self, series: usize, key: u64, counts: [u64; N]) -> Result<(), String> {
        self.sorter
            .push(Delta {
                series: series as u8,
                key,
                counts,
            })
            .map_err(|e| e.to_string())
    }

    pub(crate) fn finish(self) -> Result<[Rows<N>; K], String> {
        let mut files: [Option<TailWriter>; K] = std::array::from_fn(|_| None);
        let mut emit = |row: &Delta<N>| -> Result<(), String> {
            let file = files
                .get_mut(row.series as usize)
                .ok_or("invalid QC series")?;
            let file = match file {
                Some(writer) => writer,
                None => {
                    let f = tempfile::tempfile_in(&self.root).map_err(|e| e.to_string())?;
                    file.insert(TailWriter {
                        writer: BufWriter::with_capacity(self.buffer, f),
                        crc: Default::default(),
                        rows: 0,
                    })
                }
            };
            for value in std::iter::once(row.key).chain(row.counts.iter().copied()) {
                let bytes = value.to_le_bytes();
                file.writer.write_all(&bytes).map_err(|e| e.to_string())?;
                file.crc.update(&bytes);
            }
            add(&mut file.rows, 1)
        };
        let mut last: Option<Delta<N>> = None;
        self.sorter
            .finish_borrowed(|head, _, payload| {
                let Some((&series, key)) = head.split_first() else {
                    return Err("invalid QC row".into());
                };
                let key = u64::from_be_bytes(key.try_into().map_err(|_| "invalid QC row")?);
                let (pairs, rest) = payload.as_chunks::<9>();
                if !rest.is_empty() {
                    return Err("invalid QC row".into());
                }
                if let Some(previous) = &last
                    && (previous.series, previous.key) != (series, key)
                {
                    emit(previous)?;
                    last = None;
                }
                let row = last.get_or_insert(Delta {
                    series,
                    key,
                    counts: [0; N],
                });
                for pair in pairs {
                    let dst = row
                        .counts
                        .get_mut(pair[0] as usize)
                        .ok_or("invalid QC column")?;
                    add(dst, u64::from_le_bytes(pair[1..].try_into().unwrap()))?;
                }
                Ok(())
            })
            .map_err(|e| e.to_string())?;
        if let Some(row) = last {
            emit(&row)?;
        }
        let mut results = self.dense.map(|mut dense| {
            while dense.last() == Some(&[0; N]) {
                dense.pop();
            }
            Rows {
                dense: Arc::new(dense),
                tail: None,
            }
        });
        for (result, file) in results.iter_mut().zip(files) {
            if let Some(mut file) = file {
                file.writer.flush().map_err(|e| e.to_string())?;
                let f = file.writer.into_inner().map_err(|e| e.to_string())?;
                f.sync_all().map_err(|e| e.to_string())?;
                result.tail = Some(Arc::new(Tail {
                    file: Mutex::new(f),
                    buffer: self.buffer.max(8),
                    rows: file.rows,
                    crc: file.crc.finalize(),
                }));
            }
        }
        Ok(results)
    }
}

impl Counters<'_, 7, 2> {
    /// Each raw cycle changes only its depth, quality sum and one base count.
    pub(crate) fn base(
        &mut self,
        mate: usize,
        cycle: usize,
        base: usize,
        phred: u64,
    ) -> Result<(), String> {
        if let Some(row) = self.dense[mate].get_mut(cycle) {
            add(&mut row[0], 1)?;
            add(&mut row[1], phred)?;
            add(&mut row[2 + base], 1)
        } else {
            let mut row = [0; 7];
            row[0] = 1;
            row[1] = phred;
            row[2 + base] = 1;
            self.spill(mate, cycle as u64, row)
        }
    }
}

fn combine<const N: usize>(dst: &mut [u64; N], counts: [u64; N]) -> Result<(), String> {
    for (value, n) in dst.iter_mut().zip(counts) {
        add(value, n)?;
    }
    Ok(())
}
struct TailWriter {
    writer: BufWriter<File>,
    crc: crc32fast::Hasher,
    rows: u64,
}
#[derive(Debug)]
struct Tail {
    file: Mutex<File>,
    buffer: usize,
    rows: u64,
    crc: u32,
}

#[derive(Debug, Clone, Default)]
pub(crate) struct Rows<const N: usize> {
    dense: Arc<Vec<[u64; N]>>,
    tail: Option<Arc<Tail>>,
}
// Each scan owns its cursor. Lock only while refilling, so independent
// serializers and equality comparisons never hold two locks simultaneously.
struct Cursor<'a> {
    tail: &'a Tail,
    offset: u64,
}
impl Read for Cursor<'_> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let mut file = self
            .tail
            .file
            .lock()
            .map_err(|_| std::io::Error::other("QC reader poisoned"))?;
        file.seek(std::io::SeekFrom::Start(self.offset))?;
        let n = file.read(buf)?;
        self.offset += n as u64;
        Ok(n)
    }
}

impl<const N: usize> Rows<N> {
    pub(crate) fn iter(&self) -> impl Iterator<Item = Result<(u64, [u64; N]), String>> + '_ {
        let dense = self
            .dense
            .iter()
            .enumerate()
            .filter(|(_, counts)| **counts != [0; N])
            .map(|(i, &counts)| Ok((i as u64, counts)));
        let tail = self.tail.iter().flat_map(|tail| {
            let mut reader = BufReader::with_capacity(tail.buffer, Cursor { tail, offset: 0 });
            let mut crc = crc32fast::Hasher::new();
            (0..tail.rows).map(move |i| {
                let mut number = || -> Result<u64, String> {
                    let mut bytes = [0; 8];
                    reader.read_exact(&mut bytes).map_err(|e| e.to_string())?;
                    crc.update(&bytes);
                    Ok(u64::from_le_bytes(bytes))
                };
                let key = number()?;
                let mut counts = [0; N];
                for value in &mut counts {
                    *value = number()?;
                }
                if i + 1 == tail.rows
                    && (crc.clone().finalize() != tail.crc
                        || reader.read(&mut [0]).map_err(|e| e.to_string())? != 0)
                {
                    return Err("QC tail integrity check failed".into());
                }
                Ok((key, counts))
            })
        });
        dense.chain(tail)
    }

    pub(crate) fn visit(
        &self,
        mut visit: impl FnMut(u64, [u64; N]) -> Result<(), String>,
    ) -> Result<(), String> {
        for row in self.iter() {
            let (key, counts) = row?;
            visit(key, counts)?;
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Default)]
pub struct Histogram {
    rows: Rows<2>,
    column: usize,
    pub(super) total: u64,
    pub(super) quartiles: [Option<u64>; 3],
    pub(super) upper_middle: Option<u64>,
}

impl Histogram {
    pub(crate) fn new(rows: Rows<2>, column: usize) -> Result<Self, String> {
        let mut total = 0;
        rows.visit(|_, counts| add(&mut total, counts[column]))?;
        let mut quartiles = [None; 3];
        let mut upper_middle = None;
        // The other column can have a long file-backed tail even when
        // this histogram is empty. Its CRC was checked in the first pass.
        if total != 0 {
            let mut seen = 0;
            rows.visit(|key, counts| {
                add(&mut seen, counts[column])?;
                for (i, q) in quartiles.iter_mut().enumerate() {
                    if q.is_none() && u128::from(seen) * 4 >= u128::from(total) * (i + 1) as u128 {
                        *q = Some(key);
                    }
                }
                if seen > total / 2 && upper_middle.is_none() {
                    upper_middle = Some(key);
                }
                Ok(())
            })?;
        }
        Ok(Self {
            rows,
            column,
            total,
            quartiles,
            upper_middle,
        })
    }
    /// Nonempty bins in key order. Finish the scan to verify the tail CRC.
    pub fn iter(&self) -> impl Iterator<Item = Result<(u64, u64), String>> + '_ {
        self.rows.iter().filter_map(|row| match row {
            Ok((key, counts)) => {
                (counts[self.column] != 0).then_some(Ok((key, counts[self.column])))
            }
            Err(error) => Some(Err(error)),
        })
    }

    pub fn get(&self, key: &u64) -> Result<Option<u64>, String> {
        let mut result = None;
        for row in self.iter() {
            let (bp, n) = row?;
            if bp == *key {
                result = Some(n);
            }
        }
        Ok(result)
    }
}

impl PartialEq for Histogram {
    fn eq(&self, other: &Self) -> bool {
        // Identity and clones must remain reflexive even if replay fails.
        // The dense allocation and tail are immutable after construction.
        if self.column == other.column && Arc::ptr_eq(&self.rows.dense, &other.rows.dense) {
            return true;
        }
        let mut right = other.iter();
        for left in self.iter() {
            let Ok(entry) = left else { return false };
            if right.next() != Some(Ok(entry)) {
                return false;
            }
        }
        right.next().is_none()
    }
}
impl Eq for Histogram {}

impl Serialize for Histogram {
    fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        let mut map = s.serialize_map(None)?;
        for row in self.iter() {
            let (key, n) = row.map_err(S::Error::custom)?;
            map.serialize_entry(&key, &n)?;
        }
        map.end()
    }
}

pub(crate) struct GroupSizes<'a>(Counters<'a, 2, 1>);
impl<'a> GroupSizes<'a> {
    pub(crate) const MAX_PREFIX_BYTES: usize = DENSE_SLOTS * size_of::<[u64; 2]>();
    pub(crate) fn new(
        config: &ExternalSortConfig,
        memory: &Capacity,
        tracker: &'a SpillDiskTracker,
    ) -> Result<Self, String> {
        Ok(Self(Counters::new(config, memory, tracker)?))
    }
    pub(crate) fn add(&mut self, size: u64) -> Result<(), String> {
        self.0.observe(0, size, [1, 0])
    }
    pub(crate) fn finish(self) -> Result<Histogram, String> {
        let [rows] = self.0.finish()?;
        Histogram::new(rows, 0)
    }
}

#[cfg(test)]
pub(crate) fn test_config() -> (
    tempfile::TempDir,
    ExternalSortConfig,
    Capacity,
    SpillDiskTracker,
) {
    let dir = tempfile::tempdir().unwrap();
    let config = ExternalSortConfig {
        temp_root: dir.path().to_owned(),
        run_budget_divisor: 1,
        merge_fan_in: 2,
    };
    (
        dir,
        config,
        Capacity::new(1024 * 1024).unwrap(),
        SpillDiskTracker::new(),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sparse_series_reduce_across_runs_and_keep_empty_columns_empty() {
        let (_dir, config, memory, tracker) = test_config();
        let mut counters = Counters::<2, 2>::new(&config, &memory, &tracker).unwrap();
        for _ in 0..3 {
            counters.observe(1, u64::MAX, [7, 0]).unwrap();
            counters.observe(0, u64::MAX, [0, 2]).unwrap();
            counters.observe(1, 513, [1, 0]).unwrap();
            counters.sorter.spill().unwrap();
        }
        let [first, second] = counters.finish().unwrap();
        assert_eq!(
            first.iter().collect::<Result<Vec<_>, _>>().unwrap(),
            [(u64::MAX, [0, 6])]
        );
        assert_eq!(
            second.iter().collect::<Result<Vec<_>, _>>().unwrap(),
            [(513, [3, 0]), (u64::MAX, [21, 0])]
        );
        let empty = Histogram::new(second, 1).unwrap();
        assert_eq!(empty.total, 0);
        assert_eq!(empty.quartiles, [None; 3]);
        assert_eq!(empty.upper_middle, None);
        assert_eq!(serde_json::to_string(&empty).unwrap(), "{}");
        assert_eq!(tracker.live_bytes(), 0);
    }

    #[test]
    fn sum_overflow_is_rejected_in_the_prefix_tail_and_total() {
        let (_dir, config, memory, tracker) = test_config();
        let make = || Counters::<2, 1>::new(&config, &memory, &tracker).unwrap();
        let mut dense = make();
        dense.observe(0, 1, [u64::MAX, 0]).unwrap();
        assert!(dense.observe(0, 1, [1, 0]).is_err());
        let mut tail = make();
        tail.observe(0, 1000, [u64::MAX, 0]).unwrap();
        tail.observe(0, 1000, [1, 0]).unwrap();
        assert!(tail.finish().unwrap_err().contains("overflow"));
        let mut total = make();
        total.observe(0, 0, [u64::MAX, 0]).unwrap();
        total.observe(0, 1000, [1, 0]).unwrap();
        let [rows] = total.finish().unwrap();
        assert!(Histogram::new(rows, 0).unwrap_err().contains("overflow"));
    }

    #[test]
    fn depth_zero_and_sparse_counts_are_independent_of_dense_capacity() {
        let (_dir, config, memory, tracker) = test_config();
        let histogram = |capacity: &Capacity| {
            let mut sizes = GroupSizes::new(&config, capacity, &tracker).unwrap();
            for n in [512, u64::MAX, 0, 512, 0, 1, 0, 513] {
                sizes.add(n).unwrap();
            }
            sizes.finish().unwrap()
        };
        let small = histogram(&Capacity::new(16384).unwrap());
        let large = histogram(&memory);
        assert_eq!(small, large);
        assert_eq!(small.total, 8);
        assert_eq!(small.quartiles, [Some(0), Some(1), Some(512)]);
        assert_eq!(small.upper_middle, Some(512));
        assert_eq!(
            serde_json::to_string(&large).unwrap(),
            r#"{"0":3,"1":1,"512":2,"513":1,"18446744073709551615":1}"#
        );
        assert_eq!(
            serde_json::to_vec(&small).unwrap(),
            serde_json::to_vec(&large).unwrap()
        );
    }

    #[test]
    fn replay_detects_corruption_truncation_and_extra_bytes() {
        let (_dir, config, memory, tracker) = test_config();
        for damage in 0..3 {
            let mut sizes = GroupSizes::new(&config, &memory, &tracker).unwrap();
            sizes.add(1000).unwrap();
            let histogram = sizes.finish().unwrap();
            let tail = histogram.rows.tail.as_ref().unwrap();
            let mut f = tail.file.lock().unwrap();
            match damage {
                0 => {
                    f.rewind().unwrap();
                    f.write_all(&[0]).unwrap();
                }
                1 => f.set_len(1).unwrap(),
                _ => {
                    f.seek(std::io::SeekFrom::End(0)).unwrap();
                    f.write_all(&[0]).unwrap();
                }
            }
            drop(f);
            assert_eq!(histogram, histogram.clone());
            assert!(serde_json::to_vec(&histogram).is_err());
        }
    }
}
