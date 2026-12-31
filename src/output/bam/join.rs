//! Sparse duplicate assignments and coordinate row numbers share one stable
//! ordinal sort. Assignments arrive first, so they precede all matching rows.
use super::{
    duplicate_states::DuplicateState,
    io_error,
    sort_record::{BamRecord, BamRecordCodec},
    BamOutputError,
};
use crate::runtime::{
    external_sort::{
        ExternalSortConfig, ExternalSorter, SortEncoder, SortRecordCodec, SpillDiskTracker,
    },
    memory::Capacity,
};
use flate2::{read::GzDecoder, write::GzEncoder, Compression};
use std::{
    fs::File,
    io::{self, Read, Seek, Write},
};

pub(super) enum JoinEntry {
    State(u64, DuplicateState),
    Row(u64, u64),
}
pub(super) struct JoinCodec;
pub(super) type JoinSorter<'a> = ExternalSorter<'a, JoinEntry, JoinCodec>;

impl SortRecordCodec<JoinEntry> for JoinCodec {
    fn encode_sort_key(
        &self,
        record: &JoinEntry,
        out: &mut SortEncoder<'_>,
    ) -> Result<(), postcard::Error> {
        let (JoinEntry::State(key, _) | JoinEntry::Row(key, _)) = record;
        out.extend(&key.to_be_bytes())
    }
    fn encode_record(
        &self,
        record: &JoinEntry,
        out: &mut SortEncoder<'_>,
    ) -> Result<(), postcard::Error> {
        match record {
            JoinEntry::State(_, state) => out.push(*state as u8),
            JoinEntry::Row(_, idx) => out.extend(&idx.to_le_bytes()),
        }
    }
}

fn decode(key: &[u8], payload: &[u8]) -> Result<JoinEntry, String> {
    let key = u64::from_be_bytes(key.try_into().map_err(|_| "invalid BAM join key")?);
    let state = match payload {
        [0] => DuplicateState::Unresolved,
        [1] => DuplicateState::Singleton,
        [2] => DuplicateState::Representative,
        [3] => DuplicateState::Duplicate,
        bytes if bytes.len() == 8 => {
            return Ok(JoinEntry::Row(
                key,
                u64::from_le_bytes(bytes.try_into().unwrap()),
            ))
        }
        _ => return Err("invalid BAM join payload".into()),
    };
    Ok(JoinEntry::State(key, state))
}

struct Body<'a> {
    file: File,
    tracker: &'a SpillDiskTracker,
    bytes: u64,
}
impl Drop for Body<'_> {
    fn drop(&mut self) {
        self.tracker.remove_bytes(self.bytes);
    }
}
impl Write for Body<'_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        crate::runtime::external_sort::check_scratch_space(&self.file, buf.len())?;
        let n = self.file.write(buf)?;
        self.tracker.add_bytes(n as u64);
        self.bytes += n as u64;
        Ok(n)
    }
    fn flush(&mut self) -> io::Result<()> {
        self.file.flush()
    }
}

pub(super) struct Replay<'a> {
    body: Body<'a>,
    rows: JoinSorter<'a>,
    count: u64,
    max_len: usize,
}

impl<'a> Replay<'a> {
    pub(super) fn prepare(
        coordinates: ExternalSorter<'a, BamRecord, BamRecordCodec>,
        mut ordinals: JoinSorter<'a>,
        config: &ExternalSortConfig,
        tracker: &'a SpillDiskTracker,
        sort: Capacity,
        duplicates: Capacity,
        writer: Capacity,
    ) -> Result<Self, BamOutputError> {
        // Serial gzip encoder, staging and buffered file, all released
        // before creating the BAM writer.
        writer.check(640 * 1024)?;
        let fail = |e| io_error("spool duplicate join", &config.temp_root, e);
        let body = Body {
            file: tempfile::tempfile_in(&config.temp_root).map_err(fail)?,
            tracker,
            bytes: 0,
        };
        let mut output = GzEncoder::new(
            io::BufWriter::with_capacity(128 * 1024, body),
            Compression::fast(),
        );
        let mut count = 0u64;
        let mut max_len = 0;
        coordinates.finish_borrowed(|_, _, payload| {
            let record = BamRecord::decode(payload)?;
            ordinals
                .push(JoinEntry::Row(record.ordinal, count))
                .map_err(|e| e.to_string())?;
            max_len = max_len.max(payload.len());
            output
                .write_all(&(payload.len() as u64).to_le_bytes())
                .and_then(|_| output.write_all(payload))
                .map_err(|e| e.to_string())?;
            count = count.checked_add(1).ok_or("BAM row number overflow")?;
            Ok(())
        })?;
        let mut body = output
            .finish()
            .map_err(fail)?
            .into_inner()
            .map_err(|e| fail(e.into_error()))?;
        body.file.rewind().map_err(fail)?;
        // Coordinate sorting is over. Reuse only that slot for the inverse permutation.
        // The ordinal sorter owns the duplicate slot until it finishes.
        // During replay that same slot holds the gzip decoder and body.
        // Any excess must already be excluded from the inverse sorter.
        let excess = max_len
            .saturating_add(128 * 1024)
            .saturating_sub(duplicates.limit_bytes());
        sort.check(excess.saturating_add(1))?;
        let rows_capacity = Capacity::new(sort.limit_bytes() - excess)?;
        let mut rows = ExternalSorter::new(JoinCodec, config, &rows_capacity, tracker)?;
        let mut assignment = None;
        ordinals.finish_borrowed(|key, _, payload| {
            match decode(key, payload)? {
                JoinEntry::State(ordinal, state) => {
                    if state == DuplicateState::Unresolved
                        || assignment.is_some_and(|(id, _)| id == ordinal)
                    {
                        return Err(format!(
                            "invalid or duplicate assignment for fragment {ordinal}"
                        ));
                    }
                    assignment = Some((ordinal, state));
                }
                JoinEntry::Row(ordinal, idx) => {
                    let state = assignment
                        .filter(|(id, _)| *id == ordinal)
                        .map_or(DuplicateState::Unresolved, |(_, s)| s);
                    rows.push(JoinEntry::State(idx, state))
                        .map_err(|e| e.to_string())?;
                }
            }
            Ok(())
        })?;
        Ok(Self {
            body,
            rows,
            count,
            max_len,
        })
    }

    pub(super) fn write(
        mut self,
        mut sink: impl FnMut(&BamRecord<&[u8]>, DuplicateState) -> Result<(), String>,
    ) -> Result<(), BamOutputError> {
        let mut input = GzDecoder::new(&mut self.body.file);
        let mut payload = vec![0; self.max_len];
        let mut next = 0;
        self.rows.finish_borrowed(|key, _, bytes| {
            let JoinEntry::State(idx, state) = decode(key, bytes)? else {
                return Err("expected BAM row state".into());
            };
            if idx != next || idx >= self.count {
                return Err(format!("expected BAM row {next}, received {idx}"));
            }
            let mut len = [0; 8];
            input.read_exact(&mut len).map_err(|e| e.to_string())?;
            let len = usize::try_from(u64::from_le_bytes(len)).map_err(|_| "BAM row too large")?;
            let buf = payload.get_mut(..len).ok_or("invalid BAM spool length")?;
            input.read_exact(buf).map_err(|e| e.to_string())?;
            sink(&BamRecord::decode(buf)?, state)?;
            next += 1;
            Ok(())
        })?;
        if next != self.count
            || input
                .read(&mut [0])
                .map_err(|e| BamOutputError::Projection(e.to_string()))?
                != 0
        {
            return Err(BamOutputError::Projection(
                "BAM duplicate join row count mismatch".into(),
            ));
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::output::bam::DuplicateStates;
    use DuplicateState::*;

    #[test]
    fn sparse_join_repeats_states_and_checks_assignments_across_runs() {
        let root = tempfile::tempdir().unwrap();
        let config = ExternalSortConfig {
            temp_root: root.path().into(),
            run_budget_divisor: 2,
            merge_fan_in: 2,
        };
        let capacity = Capacity::new(16 << 20).unwrap();
        let tracker = SpillDiskTracker::new();
        for duplicate in [false, true] {
            let mut states =
                DuplicateStates::new((64 << 20) + 1, capacity, &config, &tracker).unwrap();
            assert!(states.set((64 << 20) + 1, Singleton).is_err());
            assert!(states.set(4, Unresolved).is_err());
            states.set(8, Duplicate).unwrap();
            states.set(0, Representative).unwrap();
            states.join.as_mut().unwrap().spill().unwrap();
            states.set(2, Singleton).unwrap();
            if duplicate {
                states.set(8, Singleton).unwrap();
            }
            let mut coordinates =
                ExternalSorter::new(BamRecordCodec, &config, &capacity, &tracker).unwrap();
            for (ordinal, pos) in [(0, 30i32), (2, 10), (3, 20), (8, 5), (8, 25)] {
                let mut bytes = vec![0; 32];
                bytes[4..8].copy_from_slice(&pos.to_le_bytes());
                coordinates
                    .push(BamRecord {
                        ordinal,
                        end: pos as u32 + 1,
                        bytes,
                    })
                    .unwrap();
            }
            let replay = Replay::prepare(
                coordinates,
                *states.join.take().unwrap(),
                &config,
                &tracker,
                capacity,
                capacity,
                capacity,
            );
            if duplicate {
                assert!(replay
                    .err()
                    .unwrap()
                    .to_string()
                    .contains("duplicate assignment"));
            } else {
                let mut replay = replay.unwrap();
                replay.rows.spill().unwrap();
                let mut result = Vec::new();
                replay
                    .write(|record, state| {
                        result.push((record.ordinal, record.pos(), state));
                        Ok(())
                    })
                    .unwrap();
                assert_eq!(
                    result,
                    [
                        (8, 5, Duplicate),
                        (2, 10, Singleton),
                        (3, 20, Unresolved),
                        (8, 25, Duplicate),
                        (0, 30, Representative)
                    ]
                );
            }
            assert!(tracker.high_water_bytes() > 0);
            assert_eq!(tracker.live_bytes(), 0);
            assert_eq!(root.path().read_dir().unwrap().count(), 0);
        }
    }
}
