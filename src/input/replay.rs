//! Bounded lookahead on the original stream. Ordinary batches move directly
//! to the workers. Spilled and oversized reads use normal batch admission.
use super::*;
use crate::runtime::memory::vec_bytes;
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
        let mut remaining = (16 << 20).min(self.memory.as_ref().unwrap().budget.limit_bytes() / 4);
        let mut batches = VecDeque::<InputBatch>::new();
        let mut compacted = 0;
        let mut batch = InputBatch::default();
        let mut spill = None;
        let mut error = None;
        while self.next_ordinal < end {
            (batch, error, _) = self.refill_mapping_batch(batch, BatchMode::Prefix { end });
            if batch.is_empty() {
                break;
            }
            if spill.is_none() {
                // Charge full capacity. Reclaim slack only when it can avoid a spill.
                let bytes = batch.memory.as_ref().unwrap().accounted_bytes;
                while bytes > remaining && compacted < batches.len() {
                    remaining += batches[compacted].compact()?;
                    compacted += 1;
                }
                if bytes > remaining && batch.owned_bytes() <= remaining {
                    batch.compact()?;
                    compacted += 1;
                }
                if batch.memory.as_ref().unwrap().accounted_bytes > remaining {
                    let file = NamedTempFile::new_in(temp_root).map_err(|e| e.to_string())?;
                    spill = Some(BufWriter::new(file));
                }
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
                remaining -= batch.memory.as_ref().unwrap().accounted_bytes;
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
        // A failed admission can leave the rejected fragment in parser scratch.
        self.pending = false;
        self.next_ordinal = 0;
        Ok(())
    }
}

impl InputBatch {
    fn compact(&mut self) -> Result<usize, String> {
        self.raw.shrink_to_fit();
        self.reads.shrink_to_fit();
        self.fragments.shrink_to_fit();
        let bytes = vec_bytes(&self.raw) + vec_bytes(&self.reads) + vec_bytes(&self.fragments);
        let memory = self.memory.as_mut().unwrap();
        let released = memory.accounted_bytes - bytes;
        memory.ensure(bytes).map_err(|e| e.to_string())?;
        Ok(released)
    }
}

impl PrefixReplayReader {
    // Transfer the existing memory credit with each complete batch. Once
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
                if batch.fragments().all(|fragment| {
                    fragment.reads().map(|r| r.sequence().len()).sum::<usize>() <= max_bases
                }) && batch.owned_bytes() <= target => {}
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
    fn lane_after_exact_prefix_is_opened_only_after_replay() {
        let root = tempfile::tempdir().unwrap();
        let first = root.path().join("first.fq");
        let second = root.path().join("second.fq");
        let end = DETECT_MAX_FRAGMENTS;
        fs::write(&first, b"@first\nACGT\n+\nIIII\n".repeat(end as usize)).unwrap();
        let mut reader = InputReader::with_memory(
            vec![FastqInput::single(first), FastqInput::single(&second)],
            24 << 10,
            MemoryBudget::new(512 << 20).unwrap(),
            0,
            512 << 20,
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
                let budget = MemoryBudget::new(limit).unwrap();
                let mut reader = InputReader::with_memory(
                    vec![FastqInput::single(&path)],
                    24 << 10,
                    budget.clone(),
                    0,
                    limit,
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
                assert!(budget.snapshot().current_bytes <= (limit / 4).min(16 << 20));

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
                assert_eq!(budget.snapshot().current_bytes, 0);
                assert_eq!(fs::read_dir(root.path()).unwrap().count(), 1);
            }
        }
    }
}
