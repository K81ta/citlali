//! Bounded lookahead on the original stream. Ordinary batches move directly
//! to the workers. Spilled and oversized reads use normal batch admission.
use super::*;

use std::collections::VecDeque;
use std::io::BufWriter;
use std::path::Path;
use tempfile::NamedTempFile;

pub(super) struct PrefixReplayReader {
    batches: VecDeque<InputBatch>,
    next: usize,
    spill: Option<(SourceReader, NamedTempFile)>,
    error: Option<InputError>,
}

impl<'a> FragmentView<'a> {
    fn records(self) -> FragmentRecords<'a> {
        let raw = |r: ReadView<'a>| RawRecord {
            header: r.header(),
            sequence: r.sequence(),
            quality: r.quality(),
        };
        FragmentRecords {
            r1: raw(self.r1()),
            r2: self.read(ReadRole::R2).map(raw),
        }
    }
}

impl InputReader {
    pub(crate) fn sample_prefix(
        &mut self,
        end: u64,
        temp_root: &Path,
        mut observe: impl FnMut(&FragmentRecords<'_>),
    ) -> Result<(), String> {
        let paired = self.inputs.as_slice()[0].is_paired();
        let mut remaining = self.replay_limit;
        let mut batches = VecDeque::<InputBatch>::new();

        let mut batch = InputBatch::default();
        let mut spill = None;
        let mut error = None;
        while self.next_ordinal < end {
            (batch, error, _) = self.refill_mapping_batch(batch, BatchMode::Prefix { end });
            if batch.is_empty() {
                break;
            }
            // Include the deque's initial four entries and old storage during growth.
            let bytes = batch.capacity_bytes() + 4 * size_of::<InputBatch>();
            if spill.is_none() && bytes > remaining {
                let file = NamedTempFile::new_in(temp_root).map_err(|e| e.to_string())?;
                spill = Some(BufWriter::new(file));
            }
            for fragment in batch.fragments() {
                let records = fragment.records();
                observe(&records);
                if let Some(file) = &mut spill {
                    for (_, raw) in records.iter() {
                        raw.write_fastq(file).map_err(|e| e.to_string())?;
                    }
                }
            }
            if spill.is_none() {
                remaining -= bytes;
                batches.push_back(std::mem::take(&mut batch));
            }
            if error.is_some() {
                break;
            }
        }
        let spill = if let Some(writer) = spill {
            let file = writer.into_inner().map_err(|e| e.to_string())?;
            let layout = if paired {
                FastqInput::Interleaved(file.path().to_owned())
            } else {
                FastqInput::single(file.path())
            };
            let reader =
                SourceReader::open(layout, self.fragment_limit).map_err(|e| e.to_string())?;
            Some((reader, file))
        } else {
            None
        };
        self.replay = Some(Box::new(PrefixReplayReader {
            batches,
            next: 0,
            spill,
            error,
        }));
        self.pending = false;
        self.next_ordinal = 0;
        Ok(())
    }
}

impl PrefixReplayReader {
    // Move a complete batch directly into a worker slot. Once
    // part of a batch has been read, keep using the fragment path so that
    // an oversized query can still drain the parallel window.
    pub(super) fn take_batch(&mut self, mode: BatchMode, target: usize) -> Option<InputBatch> {
        if self.next != 0 {
            return None;
        }
        let batch = self.batches.front()?;
        match mode {
            BatchMode::Serial => {}
            BatchMode::ReadAhead { max_bases }
                if batch.owned_bytes() <= target
                    && batch.fragments().all(|fragment| {
                        fragment.reads().map(|r| r.sequence().len()).sum::<usize>() <= max_bases
                    }) => {}
            _ => return None,
        }
        self.batches.pop_front()
    }

    pub(super) fn advance(&mut self) -> Result<bool, InputError> {
        if let Some(batch) = self.batches.front() {
            if self.next == batch.len() {
                self.batches.pop_front();
                self.next = 0;
            }
            if !self.batches.is_empty() {
                self.next += 1;
                return Ok(true);
            }
        }
        if let Some((reader, _)) = &mut self.spill {
            reader.release_oversized_scratch();
            if reader.read_next_fragment()? {
                return Ok(true);
            }
        }
        if let Some(error) = self.error.take() {
            return Err(error);
        }
        Ok(false)
    }

    pub(super) fn current_records(&self) -> FragmentRecords<'_> {
        match self.batches.front() {
            Some(batch) => batch.fragment(self.next - 1).unwrap().records(),
            None => self.spill.as_ref().unwrap().0.current_records(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment::adapters::DETECT_MAX_FRAGMENTS;
    use std::fs;
    use std::io::Write;
    use std::sync::Arc;

    #[test]
    fn cancellation_precedes_cached_and_spilled_replay() {
        for replay in [0, 1 << 20] {
            let root = tempfile::tempdir().unwrap();
            let path = root.path().join("reads.fq");
            fs::write(&path, b"@f\nACGT\n+\nIIII\n").unwrap();
            let stop = Arc::new(AtomicBool::new(false));
            let mut reader = InputReader::with_limits(
                vec![FastqInput::single(path)],
                128,
                1 << 16,
                replay,
                stop.clone(),
            )
            .unwrap();
            reader.sample_prefix(1, root.path(), |_| {}).unwrap();
            assert_eq!(reader.replay.as_ref().unwrap().spill.is_some(), replay == 0);
            stop.store(true, std::sync::atomic::Ordering::Release);
            assert!(matches!(reader.next_batch(), Err(InputError::Cancelled)));
            assert_eq!(reader.next_ordinal, 0);
            drop(reader);
            assert_eq!(fs::read_dir(root.path()).unwrap().count(), 1);
        }
    }

    #[test]
    fn replay_defers_the_whole_pair_and_preserves_the_following_fragment() {
        for replay in [0, 1 << 20] {
            let root = tempfile::tempdir().unwrap();
            let path = root.path().join("pairs.fq");
            let pairs = concat!(
                "@a/1\nA\n+\n!\n@a/2\nT\n+\n~\n",
                "@b/1 1:N:0:A\r\nAC\r\n+\r\n!I\r\n@b/2\t2:N:0:A\nG\n+\nJ\n",
                "@c/1\nC\n+\nH\n@c/2\nG\n+\nI\n",
            );
            fs::write(&path, pairs).unwrap();
            let mut reader = InputReader::with_limits(
                vec![FastqInput::Interleaved(path)],
                4096,
                4096,
                replay,
                Arc::new(AtomicBool::new(false)),
            )
            .unwrap();
            reader.sample_prefix(2, root.path(), |_| {}).unwrap();
            let mode = BatchMode::ReadAhead { max_bases: 2 };
            let (first, error, deferred) = reader.next_mapping_batch(mode);
            assert!(error.is_none() && !deferred);
            assert_eq!(first.len(), 1);
            assert_eq!(first.fragment(0).unwrap().r1().identity(), b"a");
            let (empty, error, deferred) = reader.next_mapping_batch(mode);
            assert!(error.is_none() && deferred && empty.is_empty());
            let (middle, error, deferred) = reader.next_mapping_batch(BatchMode::OneFragment);
            assert!(error.is_none() && !deferred);
            assert_eq!(middle.len(), 1);
            let pair = middle.fragment(0).unwrap();
            assert_eq!(pair.ordinal(), 1);
            assert_eq!(pair.r1().quality(), b"!I");
            let mate = pair.read(ReadRole::R2).unwrap();
            assert_eq!(mate.identity(), b"b");
            assert_eq!(mate.header(), b"@b/2\t2:N:0:A");
            assert_eq!(mate.quality(), b"J");
            let last = reader.next_batch().unwrap().unwrap();
            assert_eq!(last.len(), 1);
            assert_eq!(last.fragment(0).unwrap().ordinal(), 2);
            assert_eq!(last.fragment(0).unwrap().r1().identity(), b"c");
            assert!(reader.next_batch().unwrap().is_none());
        }
    }

    #[test]
    fn lane_after_exact_prefix_is_opened_only_after_replay() {
        let root = tempfile::tempdir().unwrap();
        let first = root.path().join("first.fq");
        let second = root.path().join("second.fq");
        let end = DETECT_MAX_FRAGMENTS;
        fs::write(&first, b"@first\nACGT\n+\nIIII\n".repeat(end as usize)).unwrap();
        let mut reader = InputReader::with_limits(
            vec![FastqInput::single(first), FastqInput::single(&second)],
            24 << 10,
            128 << 20,
            16 << 20,
            Arc::new(AtomicBool::new(false)),
        )
        .unwrap();
        reader.sample_prefix(end, root.path(), |_| {}).unwrap();
        let mut seen = 0;
        while seen < end {
            let batch = reader.next_batch().unwrap().unwrap();
            seen += batch.len() as u64;
            assert_eq!(reader.inputs.len(), 1);
        }
        assert_eq!(seen, end);
        // The second lane did not exist during sampling or replay.
        fs::write(&second, b"@second\nACGT\n+\nIIII\n").unwrap();
        let batch = reader.next_batch().unwrap().unwrap();
        let fragment = batch.fragment(0).unwrap();
        assert_eq!(fragment.ordinal(), end);
        assert_eq!(fragment.r1().header(), b"@second");
        assert!(reader.next_batch().unwrap().is_none());
    }

    #[test]
    fn valid_records_precede_parse_errors_across_the_sample_boundary() {
        let end = DETECT_MAX_FRAGMENTS;
        for bad in [end - 1, end, end + 1] {
            let root = tempfile::tempdir().unwrap();
            let path = root.path().join("reads.fq");
            let mut bytes = Vec::new();
            for ordinal in 0..bad {
                writeln!(bytes, "@{ordinal}\naCGt\n+\nIIJI").unwrap();
            }
            bytes.extend_from_slice(b"@bad\nACGT\n+\nI\n");
            fs::write(&path, bytes).unwrap();

            for limit in [1 << 20, 512 << 20] {
                let mut reader = InputReader::with_limits(
                    vec![FastqInput::single(&path)],
                    24 << 10,
                    limit / 4,
                    (limit / 4).min(16 << 20),
                    Arc::new(AtomicBool::new(false)),
                )
                .unwrap();
                let mut sampled = 0;
                reader
                    .sample_prefix(end, root.path(), |records| {
                        assert_eq!(records.r1.header, format!("@{sampled}").as_bytes());
                        sampled += 1;
                    })
                    .unwrap();
                assert_eq!(sampled, end.min(bad));
                let prefix = reader.replay.as_ref().unwrap();
                assert_eq!(prefix.spill.is_some(), limit == 1 << 20);
                assert_eq!(prefix.error.is_some(), bad < end);
                let retained = prefix
                    .batches
                    .iter()
                    .map(InputBatch::capacity_bytes)
                    .sum::<usize>()
                    + prefix.batches.capacity() * size_of::<InputBatch>();
                assert!(retained <= reader.replay_limit);

                let mut seen = 0;
                loop {
                    let (batch, error, deferred) = reader.next_mapping_batch(BatchMode::Serial);
                    assert!(!deferred);
                    for fragment in batch.fragments() {
                        assert_eq!(fragment.ordinal(), seen);
                        assert_eq!(fragment.r1().header(), format!("@{seen}").as_bytes());
                        assert_eq!(fragment.r1().sequence(), b"aCGt");
                        assert_eq!(fragment.r1().quality(), b"IIJI");
                        seen += 1;
                    }
                    if let Some(error) = error {
                        assert_eq!(seen, bad);
                        assert!(
                            matches!(error, InputError::InvalidFastq {record, ..} if record == bad + 1)
                        );
                        break;
                    }
                    assert!(!batch.is_empty());
                }
                drop(reader);
                assert_eq!(fs::read_dir(root.path()).unwrap().count(), 1);
            }
        }
    }
}
