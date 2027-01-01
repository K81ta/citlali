use super::*;

#[derive(Clone, Debug, PartialEq, Eq)]
struct TestRecord {
    key: u32,
    tie: u32,
    payload: Vec<u8>,
}

struct TestCodec;

impl SortRecordCodec<TestRecord> for TestCodec {
    fn encode_sort_key(
        &self,
        record: &TestRecord,
        output: &mut SortEncoder<'_>,
    ) -> Result<(), EncodeError> {
        output.extend(&record.key.to_be_bytes())
    }

    fn encode_tie_key(
        &self,
        record: &TestRecord,
        output: &mut SortEncoder<'_>,
    ) -> Result<(), EncodeError> {
        output.extend(&record.tie.to_be_bytes())
    }

    fn encode_record(
        &self,
        record: &TestRecord,
        output: &mut SortEncoder<'_>,
    ) -> Result<(), EncodeError> {
        output.extend(&record.key.to_le_bytes())?;
        output.extend(&record.tie.to_le_bytes())?;
        let len = u32::try_from(record.payload.len()).map_err(|_| EncodeError::SerdeSerCustom)?;
        output.extend(&len.to_le_bytes())?;
        output.extend(&record.payload)
    }

    fn decode_record(&self, encoded: &[u8]) -> Result<TestRecord, String> {
        if encoded.len() < 12 {
            return Err("short record".to_owned());
        }
        let key = u32::from_le_bytes(encoded[0..4].try_into().unwrap());
        let tie = u32::from_le_bytes(encoded[4..8].try_into().unwrap());
        let len = u32::from_le_bytes(encoded[8..12].try_into().unwrap()) as usize;
        if encoded.len() != 12 + len {
            return Err("payload length mismatch".to_owned());
        }
        Ok(TestRecord {
            key,
            tie,
            payload: encoded[12..].to_vec(),
        })
    }
}

fn record(key: u32, tie: u32) -> TestRecord {
    TestRecord {
        key,
        tie,
        payload: vec![b'x'; 7],
    }
}

fn run_sort(
    records: Vec<TestRecord>,
    divisor: usize,
    fan_in: usize,
    memory: usize,
) -> (Vec<TestRecord>, SpillDiskTracker) {
    let root = tempfile::tempdir().unwrap();
    let config = ExternalSortConfig {
        temp_root: root.path().to_path_buf(),
        run_budget_divisor: divisor,
        merge_fan_in: fan_in,
    };
    let budget = Capacity::new(memory).unwrap();
    let tracker = SpillDiskTracker::new();
    let mut sorter = ExternalSorter::new(TestCodec, &config, &budget, &tracker).unwrap();
    for item in records {
        sorter.push(item).unwrap();
        assert!(sorter.buffer.bytes() <= sorter.run_bytes);
    }
    let mut output = Vec::new();
    sorter
        .finish(|item| {
            output.push(item);
            Ok(())
        })
        .unwrap();
    assert_eq!(tracker.live_bytes(), 0);

    assert!(fs::read_dir(root.path()).unwrap().next().is_none());
    (output, tracker)
}

fn read_and_verify(meta: RunMeta) -> Result<Vec<Vec<u8>>, ExternalSortError> {
    let budget = Capacity::new(4096).unwrap();
    let tracker = SpillDiskTracker::new();
    let workspace = Workspace::create(meta.path.parent().unwrap(), &tracker).unwrap();
    let path = workspace.run_path(0, 0);
    fs::copy(&meta.path, &path).unwrap();
    workspace.register(meta.byte_len);
    let meta = RunMeta { path, ..meta };
    let mut payloads = Vec::new();
    drain_one(
        &workspace,
        &meta,
        &mut |_, _, payload| {
            payloads.push(payload.to_vec());
            Ok(())
        },
        &budget,
    )?;
    Ok(payloads)
}

#[test]
fn compressed_blocks_bound_large_records_and_share_one_decoder() {
    let root = tempfile::tempdir().unwrap();
    let tracker = SpillDiskTracker::new();
    let workspace = Workspace::create(root.path(), &tracker).unwrap();
    let budget = Capacity::new(8 << 20).unwrap();
    let mut runs = Vec::new();
    for index in 0..4 {
        let mut writer = SpillWriter::create(
            &workspace,
            workspace.path.join(index.to_string()),
            &budget,
            0,
            0,
        )
        .unwrap();
        let compressor = writer.block.compressor.as_ref().unwrap();
        assert_eq!(
            writer_bytes(),
            BLOCK_BYTES + compressor.encoded.capacity() + compression_bytes()
        );
        writer
            .write_record(b"k", b"", index, &vec![42; 3 * BLOCK_BYTES])
            .unwrap();
        assert!(writer.block.compressor.as_ref().unwrap().context.sizeof() <= compression_bytes());
        let run = writer.finish().unwrap();
        assert_eq!(run.max_block, BLOCK_BYTES);
        assert!(run.max_compressed > 0 && run.byte_len < 1024);
        runs.push(run);
    }
    let bytes = 4 * (BLOCK_BYTES + size_of::<SpillReader>() + size_of::<RunMeta>())
        + runs.iter().map(|run| run.path.capacity()).sum::<usize>()
        + runs.iter().map(|r| r.max_compressed).max().unwrap()
        + decompression_bytes();
    assert_eq!(MergeCost::for_runs(&runs).buffers(), bytes);
    assert!(Decoder::allocate(
        MergeCost::for_runs(&runs),
        &Capacity::new(bytes - 1).unwrap()
    )
    .is_err());
    let exact = Capacity::new(bytes).unwrap();
    let decoder = Decoder::allocate(MergeCost::for_runs(&runs), &exact).unwrap();
    assert!(decoder.context.as_ref().unwrap().sizeof() <= decompression_bytes());
    drop(decoder);

    let mut count = 0;
    merge_to_sink(
        &workspace,
        &RunBuffer::default(),
        &runs,
        &mut |key, tie, payload| {
            assert_eq!((key, tie), (b"k".as_slice(), b"".as_slice()));
            assert_eq!(payload, vec![42; 3 * BLOCK_BYTES]);
            count += 1;
            Ok(())
        },
        &budget,
    )
    .unwrap();
    assert_eq!(count, 4);
}

#[test]
fn raw_and_compressed_blocks_reject_damage_before_delivery() {
    let root = tempfile::tempdir().unwrap();
    let tracker = SpillDiskTracker::new();
    let workspace = Workspace::create(root.path(), &tracker).unwrap();
    let budget = Capacity::new(8 << 20).unwrap();
    let mut state = 1_u64;
    let noise: Vec<u8> = (0..BLOCK_BYTES * 2)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state as u8
        })
        .collect();
    for (payload, compressible) in [(noise, false), (vec![7; BLOCK_BYTES * 2], true)] {
        let mut writer = SpillWriter::create(
            &workspace,
            workspace.path.join(format!("blocks-{compressible}")),
            &budget,
            0,
            0,
        )
        .unwrap();
        writer
            .write_record(b"key", b"tie", u64::MAX, &payload)
            .unwrap();
        let meta = writer.finish().unwrap();
        let original = fs::read(&meta.path).unwrap();
        let stored = u32::from_le_bytes(original[..4].try_into().unwrap()) as usize;
        assert_eq!(stored < BLOCK_BYTES, compressible);
        let drain = || {
            drain_one(
                &workspace,
                &meta,
                &mut |key, tie, bytes| {
                    assert_eq!(
                        (key, tie, bytes),
                        (b"key".as_slice(), b"tie".as_slice(), payload.as_slice())
                    );
                    Ok(())
                },
                &budget,
            )
        };
        assert_eq!(drain().unwrap(), 1);
        for offset in [0, 4, 8, 12, BLOCK_HEADER + stored / 2] {
            let mut damaged = original.clone();
            damaged[offset] ^= 1;
            fs::write(&meta.path, damaged).unwrap();
            workspace.register(meta.byte_len);
            assert!(matches!(
                drain(),
                Err(ExternalSortError::CorruptSpill { .. })
            ));
        }
        fs::write(&meta.path, &original[..BLOCK_HEADER + stored]).unwrap();
        assert!(matches!(
            drain(),
            Err(ExternalSortError::CorruptSpill { .. })
        ));
    }
}

#[test]
fn segments_are_reclaimed_while_later_blocks_are_still_live() {
    let root = tempfile::tempdir().unwrap();
    let tracker = SpillDiskTracker::new();
    let workspace = Workspace::create(root.path(), &tracker).unwrap();
    let budget = Capacity::new(4 << 20).unwrap();
    let mut writer =
        SpillWriter::create(&workspace, workspace.run_path(0, 0), &budget, 0, 0).unwrap();
    let mut state = 17_u64;
    let payload: Vec<_> = (0..BLOCK_BYTES)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state as u8
        })
        .collect();
    for id in 0..144 {
        writer.write_record(b"x", &[], id, &payload).unwrap();
    }
    let run = writer.finish().unwrap();
    let second = run.segment_path(SEGMENT_BYTES);
    assert_eq!(fs::metadata(&run.path).unwrap().len(), SEGMENT_BYTES);
    assert_eq!(
        fs::metadata(&second).unwrap().len(),
        run.byte_len - SEGMENT_BYTES
    );
    assert_eq!(tracker.high_water_bytes(), run.byte_len);
    let mut reclaimed = false;
    let count = drain_one(
        &workspace,
        &run,
        &mut |_, _, bytes| {
            assert_eq!(bytes, payload);
            if !run.path.exists() && second.exists() {
                assert_eq!(tracker.live_bytes(), run.byte_len - SEGMENT_BYTES);
                reclaimed = true;
            }
            Ok(())
        },
        &budget,
    )
    .unwrap();
    assert_eq!(count, 144);
    assert!(reclaimed);
    assert!(!second.exists());
    assert_eq!(tracker.live_bytes(), 0);
}

#[test]
fn serial_spills_merge_the_sorted_tail_without_writing_it() {
    let rows: Vec<_> = (0..18_000_u32)
        .map(|id| TestRecord {
            key: (id * 31) % 63,
            tie: id % 5,
            payload: id.to_le_bytes().to_vec(),
        })
        .collect();
    let mut expected = rows.clone();
    expected.sort_by_key(|row| (row.key, row.tie));
    for divisor in [1, 4] {
        let root = tempfile::tempdir().unwrap();
        let config = ExternalSortConfig {
            temp_root: root.path().to_owned(),
            run_budget_divisor: divisor,
            merge_fan_in: 2,
        };
        let budget = Capacity::new(128 << 20).unwrap();
        let tracker = SpillDiskTracker::new();
        let mut sorter = ExternalSorter::new(TestCodec, &config, &budget, &tracker).unwrap();
        for (i, row) in rows.iter().enumerate() {
            sorter.push(row.clone()).unwrap();
            if i == 5999 || i == 11999 {
                sorter.spill().unwrap();
            }
        }
        let bytes = tracker.high_water_bytes();
        assert!(sorter.buffer.bytes() <= sorter.run_bytes);
        assert_eq!(sorter.runs.len(), 2);
        assert_eq!(sorter.buffer.records.len(), 6000);
        let mut output = Vec::new();
        sorter
            .finish(|row| {
                output.push(row);
                Ok(())
            })
            .unwrap();
        assert_eq!(output, expected);
        assert_eq!(tracker.high_water_bytes(), bytes);
        assert_eq!(tracker.live_bytes(), 0);
        assert!(fs::read_dir(root.path()).unwrap().next().is_none());
    }
}

#[test]
fn compressed_merge_reduces_width_and_cleans_up_on_cancel() {
    let root = tempfile::tempdir().unwrap();
    let config = ExternalSortConfig {
        temp_root: root.path().to_owned(),
        run_budget_divisor: 4,
        merge_fan_in: ExternalSortConfig::ADAPTIVE_MERGE_FAN_IN,
    };
    for cancel in [false, true] {
        let budget = Capacity::new(8 << 20).unwrap();
        let tracker = SpillDiskTracker::new();
        let mut sorter = ExternalSorter::new(TestCodec, &config, &budget, &tracker).unwrap();
        for id in (0..64).rev() {
            sorter
                .push(TestRecord {
                    key: id,
                    tie: 1,
                    payload: vec![id as u8; BLOCK_BYTES],
                })
                .unwrap();
            sorter.spill().unwrap();
        }
        assert!(!sorter.runs.fits_sink(64, budget.limit_bytes()));
        let mut count = 0;
        let result = sorter.finish_with(|_, _, _, bytes| {
            let row = TestCodec.decode_record(bytes).unwrap();
            assert_eq!(row.key, count);
            count += 1;
            if cancel && count == 3 {
                return Err(ExternalSortError::Cancelled);
            }
            Ok(())
        });
        if cancel {
            assert!(matches!(result, Err(ExternalSortError::Cancelled)));
        } else {
            result.unwrap();
            assert_eq!(count, 64);
        }
        drop(sorter);

        assert_eq!(tracker.live_bytes(), 0);
        assert!(fs::read_dir(root.path()).unwrap().next().is_none());
    }
}

#[test]
fn large_serial_runs_preserve_ordinal_ties() {
    let rows: Vec<_> = (0..65536_u64)
        .map(|id| {
            let bits = id.wrapping_mul(0x9e37_79b9_7f4a_7c15);
            ([(bits >> 56) as u8], [(bits >> 52) as u8 & 3], id)
        })
        .collect();
    for len in [4095, 4096, rows.len()] {
        let mut expected = rows[..len].to_vec();
        expected.sort_unstable();
        for reverse in [false, true] {
            let mut run = rows[..len].to_vec();
            if reverse {
                run.reverse();
            }
            run.sort_unstable_by(|a, b| compare_order(&a.0, &a.1, a.2, &b.0, &b.1, b.2));
            assert_eq!(run, expected);
        }
    }
}

#[test]
fn borrowed_parts_are_identical_across_spill_boundaries() {
    let mut records: Vec<_> = (0..41_u8)
        .map(|id| TestRecord {
            key: (id % 3).into(),
            tie: (id % 2).into(),
            payload: vec![id; usize::from(id)],
        })
        .collect();
    let sort = |chunk: usize| {
        let root = tempfile::tempdir().unwrap();
        let config = ExternalSortConfig {
            temp_root: root.path().to_owned(),
            run_budget_divisor: 1,
            merge_fan_in: 2,
        };
        let memory = Capacity::new(16384).unwrap();
        let tracker = SpillDiskTracker::new();
        let mut sorter = ExternalSorter::new(TestCodec, &config, &memory, &tracker).unwrap();
        for (index, row) in records.iter().enumerate() {
            sorter.push(row.clone()).unwrap();
            if (index + 1) % chunk == 0 {
                sorter.spill().unwrap();
            }
        }
        assert_eq!(sorter.runs.len(), records.len() / chunk);
        let mut output = Vec::new();
        sorter
            .finish_borrowed(|key, tie, payload| {
                output.push((key.to_vec(), tie.to_vec(), payload.to_vec()));
                Ok(())
            })
            .unwrap();

        assert_eq!(tracker.live_bytes(), 0);
        output
    };
    let arena = sort(usize::MAX);
    assert_eq!(arena, sort(records.len()));
    assert_eq!(arena, sort(3));
    records.sort_by_key(|r| (r.key, r.tie));
    for ((key, tie, payload), expected) in arena.into_iter().zip(records) {
        assert_eq!(key, expected.key.to_be_bytes());
        assert_eq!(tie, expected.tie.to_be_bytes());
        assert_eq!(TestCodec.decode_record(&payload).unwrap(), expected);
    }
}

#[test]
fn a_split_head_and_empty_payload_keep_the_following_row_in_sync() {
    let root = tempfile::tempdir().unwrap();
    let tracker = SpillDiskTracker::new();
    let workspace = Workspace::create(root.path(), &tracker).unwrap();
    let budget = Capacity::new(4096).unwrap();
    let mut writer =
        SpillWriter::create(&workspace, workspace.run_path(0, 0), &budget, 0, 0).unwrap();
    let key = vec![1; 3 * writer.block.raw.capacity() + 1];
    writer.write_record(&key, b"tie", 0, &[]).unwrap();
    writer.write_record(b"z", b"", 1, b"next").unwrap();
    let run = writer.finish().unwrap();
    let mut rows = Vec::new();
    let count = drain_one(
        &workspace,
        &run,
        &mut |k, t, p| {
            rows.push((k.to_vec(), t.to_vec(), p.to_vec()));
            Ok(())
        },
        &budget,
    )
    .unwrap();
    assert_eq!(count, 2);
    assert!(rows[0].2.is_empty());
    assert_eq!(rows[1].2, b"next");
    assert_eq!(rows[0].0, key);
    assert_eq!(rows[0].1, b"tie");
    assert_eq!(rows[1].0, b"z");
    assert!(rows[1].1.is_empty());
    assert_eq!(tracker.live_bytes(), 0);
}

#[test]
fn empty_single_sorted_and_reverse_streams() {
    let (empty, tracker) = run_sort(Vec::new(), 2, 4, 4096);
    assert!(empty.is_empty());
    assert_eq!(tracker.high_water_bytes(), 0);

    let one = record(7, 3);
    let (output, tracker) = run_sort(vec![one.clone()], 2, 4, 4096);
    assert_eq!(output, vec![one]);
    assert_eq!(tracker.high_water_bytes(), 0);

    let sorted = (0..30).map(|value| record(value, 0)).collect::<Vec<_>>();
    let (output, _) = run_sort(sorted.clone(), 16, 3, 4096);
    assert_eq!(output, sorted);
    let mut reverse = sorted.clone();
    reverse.reverse();
    let (output, _) = run_sort(reverse, 16, 3, 4096);
    assert_eq!(output, sorted);
}

#[test]
fn duplicate_and_equal_keys_use_tie_then_source_ordinal() {
    let records = (0..100)
        .map(|index| TestRecord {
            key: 4,
            tie: index % 5,
            payload: vec![index as u8],
        })
        .collect::<Vec<_>>();
    let mut expected = records.clone();
    expected.sort_by_key(|item| item.tie);
    let (output, tracker) = run_sort(records, 32, 2, 4096);
    assert_eq!(output, expected);
    assert!(tracker.high_water_bytes() > 0);

    let equal = (0..100)
        .map(|index| TestRecord {
            key: 1,
            tie: 1,
            payload: vec![index as u8],
        })
        .collect::<Vec<_>>();
    let (output, _) = run_sort(equal.clone(), 32, 2, 4096);
    assert_eq!(output, equal);
}

#[test]
fn sorts_record_keys_without_storing_a_payload() {
    struct KeyCodec;
    impl SortRecordCodec<u32> for KeyCodec {
        fn encode_sort_key(&self, key: &u32, out: &mut SortEncoder<'_>) -> Result<(), EncodeError> {
            out.extend(&key.to_be_bytes())
        }

        fn encode_record(&self, _: &u32, _: &mut SortEncoder<'_>) -> Result<(), EncodeError> {
            unreachable!("key-only rows must not encode a payload")
        }

        fn record_is_sort_key(&self) -> bool {
            true
        }

        fn decode_record(&self, bytes: &[u8]) -> Result<u32, String> {
            bytes
                .try_into()
                .map(u32::from_be_bytes)
                .map_err(|_| "invalid key".to_owned())
        }
    }

    let root = tempfile::tempdir().unwrap();
    let config = ExternalSortConfig {
        temp_root: root.path().to_path_buf(),
        run_budget_divisor: 2,
        merge_fan_in: 2,
    };
    let budget = Capacity::new(4096).unwrap();
    let input = [4, 3, 2, 2, 3, 1, 4, 1];
    for (run_len, expected_runs) in [(0, 0), (input.len(), 1), (1, input.len())] {
        let tracker = SpillDiskTracker::new();
        let mut sorter = ExternalSorter::new(KeyCodec, &config, &budget, &tracker).unwrap();
        for (i, key) in input.into_iter().enumerate() {
            sorter.push(key).unwrap();
            if run_len != 0 && (i + 1) % run_len == 0 {
                sorter.spill().unwrap();
            }
        }
        assert_eq!(sorter.runs.len(), expected_runs);
        if expected_runs == 0 {
            assert!(sorter.is_in_memory());
            assert_eq!(sorter.buffer.data.len(), size_of::<u32>() * input.len());
        } else {
            assert!(sorter
                .runs
                .inspect(&sorter.workspace)
                .iter()
                .all(|run| run.max_payload_bytes == 0));
            assert!(sorter
                .runs
                .inspect(&sorter.workspace)
                .iter()
                .all(|run| run.byte_len > BLOCK_HEADER as u64));
        }
        let mut keys = Vec::new();
        sorter
            .finish(|key| {
                keys.push(key);
                Ok(())
            })
            .unwrap();
        assert_eq!(keys, [1, 1, 2, 2, 3, 3, 4, 4]);
    }
}

#[test]
fn multi_pass_merge_and_resource_settings_preserve_output() {
    let records = (0_u32..300)
        .map(|index| TestRecord {
            key: (index * 37) % 19,
            tie: (index * 11) % 7,
            payload: index.to_le_bytes().to_vec(),
        })
        .collect::<Vec<_>>();
    let (small, small_tracker) = run_sort(records.clone(), 16, 2, 2048);
    let (large, large_tracker) = run_sort(records, 2, 16, 64 * 1024);
    assert_eq!(small, large);
    assert!(small_tracker.high_water_bytes() > 0);
    assert_eq!(large_tracker.high_water_bytes(), 0);
}

#[test]
fn merge_width_follows_memory_and_open_files() {
    let adaptive = ExternalSortConfig::ADAPTIVE_MERGE_FAN_IN;
    assert_eq!(merge_width(64, Some(1024)), 64);
    assert_eq!(merge_width(adaptive, Some(1024)), 1021);
    assert_eq!(merge_width(adaptive, None), FALLBACK_OPEN_FILES_FAN_IN);
    assert_eq!(merge_width(64, Some(100)), 64);
    assert_eq!(merge_width(64, Some(20)), 17);
    assert_eq!(merge_width(64, Some(8)), 5);
    assert_eq!(merge_width(3, None), 3);
    assert_eq!(merge_width(64, Some(4)), 1);
}

#[test]
fn merges_of_any_width_give_the_same_order_within_the_budget() {
    const RUNS: u32 = 100;
    let row = |i: u32| TestRecord {
        key: (i * 37) % 50,
        tie: i % 3,
        payload: i.to_le_bytes().to_vec(),
    };
    let mut expected: Vec<_> = (0..RUNS * 10).map(row).collect();
    expected.sort_by_key(|r| (r.key, r.tie));
    for merge_fan_in in [2, 8, 30, 64, 100, ExternalSortConfig::ADAPTIVE_MERGE_FAN_IN] {
        let root = tempfile::tempdir().unwrap();
        let config = ExternalSortConfig {
            temp_root: root.path().to_path_buf(),
            run_budget_divisor: 4,
            merge_fan_in,
        };
        let budget = Capacity::new(64 * 1024 * 1024).unwrap();
        let tracker = SpillDiskTracker::new();
        let mut sorter = ExternalSorter::new(TestCodec, &config, &budget, &tracker).unwrap();
        for i in 0..RUNS * 10 {
            sorter.push(row(i)).unwrap();
            if i % 10 == 9 {
                sorter.spill().unwrap();
            }
        }
        assert_eq!(sorter.runs.len(), RUNS as usize);
        let width = sorter.merge_width().min(sorter.runs.len());
        if open_file_limit().is_none_or(|files| files >= 400) {
            assert_eq!(
                width,
                if merge_fan_in == ExternalSortConfig::ADAPTIVE_MERGE_FAN_IN {
                    RUNS as usize
                } else {
                    merge_fan_in
                }
            );
        }
        assert!(!sorter.runs.fits_sink(100, 4096));
        let mut output = Vec::new();
        sorter
            .finish(|record| {
                output.push(record);
                Ok(())
            })
            .unwrap();
        assert_eq!(output, expected);
    }
}

#[test]
fn variable_width_merge_fits_combined_maxima_and_preserves_the_tight_drain() {
    let root = tempfile::tempdir().unwrap();
    let tracker = SpillDiskTracker::new();
    let workspace = Workspace::create(root.path(), &tracker).unwrap();
    let seed_run = |name: &str, ids: [u8; 2]| {
        let mut writer = SpillWriter::create(
            &workspace,
            workspace.path.join(name),
            &Capacity::new(1950).unwrap(),
            1950,
            0,
        )
        .unwrap();
        for id in ids {
            // The longest key and tie never coincide in one record.
            let key = vec![id; [700, 175, 1, 66][usize::from(id)]];
            let tie = vec![0; if id == 2 { 540 } else { 1 }];
            let payload = vec![id; [120, 140, 1320, 120][usize::from(id)]];
            writer
                .write_record(&key, &tie, id.into(), &payload)
                .unwrap();
        }
        writer.finish().unwrap()
    };
    let runs = [seed_run("even", [0, 2]), seed_run("odd", [1, 3])];
    let budget = Capacity::new(1950).unwrap();
    assert!(runs[0].max_head_bytes + runs[0].max_payload_bytes > budget.limit_bytes());
    let check = |payload: &[u8]| {
        let id = payload[0];
        assert_eq!(payload.len(), [120, 140, 1320, 120][usize::from(id)]);
        assert!(payload.iter().all(|&byte| byte == id));
        id
    };
    // Unlike the independent maxima, each complete row must fit push.
    for run in &runs {
        budget
            .check(run.max_body_bytes + size_of::<BufferedRecord>())
            .unwrap();
    }
    let mut ids = Vec::new();
    drain_one(
        &workspace,
        &runs[0],
        &mut |_, _, p| {
            ids.push(check(p));
            Ok(())
        },
        &budget,
    )
    .unwrap();
    assert_eq!(ids, [0, 2]);

    // Too little space for all heap heads AND the sink payload: the
    // existing plan must still progress via an intermediate merged run.
    assert!(MergeCost::for_runs(&runs).sink() > budget.limit_bytes());
    seed_run("even", [0, 2]);
    let merged = merge_to_run(
        &runs,
        MergeCost::for_runs(&runs),
        &budget,
        &workspace,
        &mut 0,
        1,
    )
    .unwrap();
    ids.clear();
    drain_one(
        &workspace,
        &merged,
        &mut |_, _, p| {
            ids.push(check(p));
            Ok(())
        },
        &budget,
    )
    .unwrap();
    assert_eq!(ids, [0, 1, 2, 3]);

    // At the exact direct-merge budget all heads and one payload fit.
    let runs = [seed_run("even", [0, 2]), seed_run("odd", [1, 3])];
    let budget = Capacity::new(MergeCost::for_runs(&runs).sink()).unwrap();
    ids.clear();
    merge_to_sink(
        &workspace,
        &RunBuffer::default(),
        &runs,
        &mut |key, tie, p| {
            let id = check(p);
            assert_eq!(key, vec![id; [700, 175, 1, 66][usize::from(id)]]);
            assert_eq!(tie, vec![0; if id == 2 { 540 } else { 1 }]);
            ids.push(id);
            Ok(())
        },
        &budget,
    )
    .unwrap();
    assert_eq!(ids, [0, 1, 2, 3]);

    // Stop immediately even while other runs still have pending rows.
    let runs = [seed_run("even", [0, 2]), seed_run("odd", [1, 3])];
    let error = merge_to_sink(
        &workspace,
        &RunBuffer::default(),
        &runs,
        &mut |_, _, p| {
            if p[0] == 1 {
                Err(ExternalSortError::Sink("stop".into()))
            } else {
                Ok(())
            }
        },
        &budget,
    )
    .unwrap_err();
    assert!(matches!(error, ExternalSortError::Sink(message) if message == "stop"));
}

#[test]
fn intermediate_merge_leaves_room_for_compression() {
    let root = tempfile::tempdir().unwrap();
    let config = ExternalSortConfig {
        temp_root: root.path().to_owned(),
        run_budget_divisor: 4,
        merge_fan_in: 8,
    };
    let budget = Capacity::new(8 << 20).unwrap();
    let tracker = SpillDiskTracker::new();
    let mut sorter = ExternalSorter::new(TestCodec, &config, &budget, &tracker).unwrap();
    for key in 0..8 {
        sorter
            .push(TestRecord {
                key,
                tie: 0,
                payload: vec![7; BLOCK_BYTES],
            })
            .unwrap();
        sorter.spill().unwrap();
    }
    let merged = std::mem::take(&mut sorter.runs)
        .merge_pass(&sorter.workspace, 2, &budget, &mut sorter.next_run_index)
        .unwrap();
    assert_eq!(merged.len(), 4);
    assert!(merged
        .inspect(&sorter.workspace)
        .iter()
        .all(|run| run.record_count == 2 && run.max_compressed > 0));
}

#[test]
fn single_raw_run_drains_with_only_row_bytes_left() {
    let root = tempfile::tempdir().unwrap();
    let config = ExternalSortConfig {
        temp_root: root.path().to_owned(),
        run_budget_divisor: 64,
        merge_fan_in: 2,
    };
    let budget = Capacity::new(32_768).unwrap();
    let tracker = SpillDiskTracker::new();
    for borrowed in [false, true] {
        let mut sorter = ExternalSorter::new(TestCodec, &config, &budget, &tracker).unwrap();
        sorter.push(record(1, 2)).unwrap();
        sorter.spill().unwrap();
        assert_eq!(sorter.runs.len(), 1);
        let run = &sorter.runs.inspect(&sorter.workspace)[0];
        assert_eq!(run.max_compressed, 0);
        let remaining = run.max_body_bytes;
        assert!(remaining < size_of::<HeapNode>() + size_of::<SpillReader>());
        sorter.capacity = Capacity::new(remaining).unwrap();
        let mut seen = Vec::new();
        if borrowed {
            sorter
                .finish_borrowed(|_, _, payload| {
                    seen.push(TestCodec.decode_record(payload)?);
                    Ok(())
                })
                .unwrap();
        } else {
            sorter
                .finish(|row| {
                    seen.push(row);
                    Ok(())
                })
                .unwrap();
        }
        assert_eq!(seen, [record(1, 2)]);

        assert_eq!(tracker.live_bytes(), 0);
    }
}

#[test]
fn single_raw_run_rejects_insufficient_space_before_delivery() {
    let root = tempfile::tempdir().unwrap();
    let tracker = SpillDiskTracker::new();
    let config = ExternalSortConfig {
        temp_root: root.path().to_owned(),
        run_budget_divisor: 1,
        merge_fan_in: 2,
    };
    let mut sorter =
        ExternalSorter::new(TestCodec, &config, &Capacity::new(4096).unwrap(), &tracker).unwrap();
    sorter.push(record(1, 2)).unwrap();
    sorter.spill().unwrap();
    let run = &sorter.runs.inspect(&sorter.workspace)[0];
    let limit = Capacity::new(run.max_body_bytes - 1).unwrap();
    assert!(matches!(
        drain_one(&sorter.workspace, run, &mut |_, _, _| panic!(), &limit),
        Err(ExternalSortError::Memory(_))
    ));
}

#[test]
fn near_limit_raw_drain_checks_crc_before_owned_or_borrowed_delivery() {
    let root = tempfile::tempdir().unwrap();
    let config = ExternalSortConfig {
        temp_root: root.path().to_owned(),
        run_budget_divisor: 64,
        merge_fan_in: 2,
    };
    let budget = Capacity::new(32_768).unwrap();
    let tracker = SpillDiskTracker::new();
    let expected = TestRecord {
        key: 1,
        tie: 2,
        payload: vec![7; 32_512],
    };
    for borrowed in [false, true] {
        for damage in [false, true] {
            let mut sorter = ExternalSorter::new(TestCodec, &config, &budget, &tracker).unwrap();
            sorter.push(expected.clone()).unwrap();
            let run = &sorter.runs.inspect(&sorter.workspace)[0];
            assert_eq!((run.max_block, run.max_compressed), (512, 0));
            assert!(run.max_block + run.max_payload_bytes > budget.limit_bytes());
            if damage {
                let mut data = fs::read(&run.path).unwrap();
                *data.last_mut().unwrap() ^= 1;
                fs::write(&run.path, data).unwrap();
            }
            let mut seen = Vec::new();
            let result = if borrowed {
                sorter.finish_borrowed(|key, tie, payload| {
                    assert_eq!(key, expected.key.to_be_bytes());
                    assert_eq!(tie, expected.tie.to_be_bytes());
                    seen.push(TestCodec.decode_record(payload)?);
                    Ok(())
                })
            } else {
                sorter.finish(|record| {
                    seen.push(record);
                    Ok(())
                })
            };
            if damage {
                assert!(
                    matches!(result, Err(ExternalSortError::CorruptSpill { detail, .. }) if detail.contains("checksum"))
                );
                assert!(seen.is_empty());
            } else {
                result.unwrap();
                assert_eq!(seen, std::slice::from_ref(&expected));
            }
            assert_eq!(tracker.live_bytes(), 0);
        }
    }
}

#[test]
fn near_limit_raw_key_drain_checks_crc_before_delivery() {
    struct KeyCodec;
    impl SortRecordCodec<Vec<u8>> for KeyCodec {
        fn encode_sort_key(
            &self,
            key: &Vec<u8>,
            out: &mut SortEncoder<'_>,
        ) -> Result<(), EncodeError> {
            out.extend(key)
        }

        fn encode_record(&self, _: &Vec<u8>, _: &mut SortEncoder<'_>) -> Result<(), EncodeError> {
            unreachable!()
        }

        fn record_is_sort_key(&self) -> bool {
            true
        }

        fn decode_record(&self, bytes: &[u8]) -> Result<Vec<u8>, String> {
            Ok(bytes.to_vec())
        }
    }

    let root = tempfile::tempdir().unwrap();
    let config = ExternalSortConfig {
        temp_root: root.path().to_owned(),
        run_budget_divisor: 64,
        merge_fan_in: 2,
    };
    let budget = Capacity::new(32_768).unwrap();
    let tracker = SpillDiskTracker::new();
    let key = vec![7; 32_512];
    for damage in [false, true] {
        let mut sorter = ExternalSorter::new(KeyCodec, &config, &budget, &tracker).unwrap();
        sorter.push(key.clone()).unwrap();
        let run = &sorter.runs.inspect(&sorter.workspace)[0];
        assert_eq!((run.max_block, run.max_compressed), (512, 0));
        assert!(run.max_block + run.max_body_bytes > budget.limit_bytes());
        if damage {
            let mut data = fs::read(&run.path).unwrap();
            *data.last_mut().unwrap() ^= 1;
            fs::write(&run.path, data).unwrap();
        }
        let mut seen = Vec::new();
        let result = sorter.finish(|row| {
            seen.push(row);
            Ok(())
        });
        if damage {
            assert!(
                matches!(result, Err(ExternalSortError::CorruptSpill { detail, .. }) if detail.contains("checksum"))
            );
            assert!(seen.is_empty());
        } else {
            result.unwrap();
            assert_eq!(seen, std::slice::from_ref(&key));
        }

        assert_eq!(tracker.live_bytes(), 0);
    }
}

#[test]
fn streaming_drain_validates_shared_raw_blocks_before_delivery() {
    let root = tempfile::tempdir().unwrap();
    let tracker = SpillDiskTracker::new();
    let workspace = Workspace::create(root.path(), &tracker).unwrap();
    let budget = Capacity::new(32_768).unwrap();
    for damage in [false, true] {
        let mut writer =
            SpillWriter::create(&workspace, workspace.run_path(0, 0), &budget, 0, 0).unwrap();
        writer.write_record(b"a", b"", 0, &[1; 400]).unwrap();
        writer.write_record(b"b", b"", 1, &[2; 32]).unwrap();
        let run = writer.finish().unwrap();
        if damage {
            let mut bytes = fs::read(&run.path).unwrap();
            *bytes.last_mut().unwrap() ^= 1;
            fs::write(&run.path, bytes).unwrap();
        }
        let budget = Capacity::new(410).unwrap();
        let mut seen = Vec::new();
        let result = drain_one(
            &workspace,
            &run,
            &mut |key, _, _| {
                seen.push(key[0]);
                Ok(())
            },
            &budget,
        );
        if damage {
            assert!(matches!(
                result,
                Err(ExternalSortError::CorruptSpill { .. })
            ));
            assert!(seen.is_empty());
        } else {
            assert_eq!(result.unwrap(), 2);
            assert_eq!(seen, b"ab");
        }
    }
}

#[test]
fn borrowed_merge_feeds_an_independently_bounded_downstream_sorter() {
    let root = tempfile::tempdir().unwrap();
    let config = ExternalSortConfig {
        temp_root: root.path().to_owned(),
        run_budget_divisor: 4,
        merge_fan_in: 8,
    };
    let budget = Capacity::new(64 << 10).unwrap();
    let tracker = SpillDiskTracker::new();
    let mut sorter = ExternalSorter::new(TestCodec, &config, &budget, &tracker).unwrap();
    let mut downstream = ExternalSorter::new(
        TestCodec,
        &config,
        &Capacity::new(32 << 10).unwrap(),
        &tracker,
    )
    .unwrap();
    for key in 0..6 {
        sorter
            .push(TestRecord {
                key,
                tie: 0,
                payload: vec![7; 10 << 10],
            })
            .unwrap();
        sorter.spill().unwrap();
    }
    sorter
        .push(TestRecord {
            key: 6,
            tie: 0,
            payload: vec![7; 3 << 10],
        })
        .unwrap();
    assert!(sorter.runs.fits_sink(8, budget.limit_bytes()));
    sorter
        .finish_borrowed(|key, _, _| {
            downstream
                .push(TestRecord {
                    key: u32::from_be_bytes(key.try_into().unwrap()),
                    tie: 0,
                    payload: vec![7; 15 << 10],
                })
                .map_err(|e| e.to_string())
        })
        .unwrap();
    let mut keys = Vec::new();
    downstream
        .finish(|row| {
            keys.push(row.key);
            Ok(())
        })
        .unwrap();
    assert_eq!(keys, [0, 1, 2, 3, 4, 5, 6]);
}

#[test]
fn descriptor_limited_merge_spills_tail_before_merging_compressed_runs() {
    let root = tempfile::tempdir().unwrap();
    let config = ExternalSortConfig {
        temp_root: root.path().to_owned(),
        run_budget_divisor: 4,
        merge_fan_in: 2,
    };
    let budget = Capacity::new(8 << 20).unwrap();
    let tracker = SpillDiskTracker::new();
    let mut sorter = ExternalSorter::new(TestCodec, &config, &budget, &tracker).unwrap();
    for key in 0..5 {
        sorter
            .push(TestRecord {
                key,
                tie: 0,
                payload: vec![7; 64 << 10],
            })
            .unwrap();
        sorter.spill().unwrap();
    }
    assert!(sorter
        .runs
        .inspect(&sorter.workspace)
        .iter()
        .all(|run| run.max_compressed > 0));

    sorter.push(record(5, 0)).unwrap();
    assert!(sorter.runs.fits_sink(6, budget.limit_bytes()));
    let mut count = 0;
    sorter
        .finish_with(|_, _, _, _| {
            count += 1;
            Ok(())
        })
        .unwrap();
    assert_eq!(count, 6);
    assert!(sorter.buffer.records.is_empty());
    assert_eq!(tracker.live_bytes(), 0);
}

#[test]
fn large_payload_selects_raw_frames_or_fails_before_delivery() {
    let root = tempfile::tempdir().unwrap();
    let config = ExternalSortConfig {
        temp_root: root.path().to_owned(),
        run_budget_divisor: 4,
        merge_fan_in: 2,
    };
    let tracker = SpillDiskTracker::new();
    for (limit, slack) in [(4 << 20, 200 << 10), (4096, 0)] {
        let budget = Capacity::new(limit).unwrap();
        let mut sorter = ExternalSorter::new(TestCodec, &config, &budget, &tracker).unwrap();
        for key in 0..3 {
            let result = sorter.push(TestRecord {
                key,
                tie: 0,
                payload: vec![7; limit - slack],
            });
            if slack == 0 {
                assert!(matches!(result, Err(ExternalSortError::Memory(_))));
            } else {
                result.unwrap();
            }
        }
        let mut seen = 0;
        sorter
            .finish_borrowed(|_, _, bytes| {
                assert_eq!(bytes.len(), limit - slack + 12);
                seen += 1;
                Ok(())
            })
            .unwrap();
        assert_eq!(seen, if slack == 0 { 0 } else { 3 });
    }
}

#[test]
fn oversized_record_and_exact_budget_make_progress() {
    let huge = TestRecord {
        key: 1,
        tie: 1,
        payload: vec![7; 16 * 1024],
    };
    let (output, tracker) = run_sort(
        vec![record(2, 0), huge.clone(), record(0, 0)],
        64,
        2,
        32 * 1024,
    );
    assert_eq!(output, vec![record(0, 0), huge, record(2, 0)]);
    assert!(tracker.high_water_bytes() > 0);
}

#[test]
fn compression_is_selected_from_the_fixed_capacity() {
    let root = tempfile::tempdir().unwrap();
    let config = ExternalSortConfig {
        temp_root: root.path().to_owned(),
        run_budget_divisor: 4,
        merge_fan_in: 2,
    };
    let tracker = SpillDiskTracker::new();
    for (remaining, compressed) in [
        (32 << 10, false),
        (144 << 10, false),
        (240 << 10, false),
        (8 << 20, true),
    ] {
        let budget = Capacity::new(remaining).unwrap();
        let mut sorter = ExternalSorter::new(TestCodec, &config, &budget, &tracker).unwrap();
        for i in (0..5).rev() {
            for _ in 0..5000 {
                sorter.push(record(i, 1)).unwrap();
            }
            sorter.spill().unwrap();
        }
        assert!(sorter
            .runs
            .inspect(&sorter.workspace)
            .iter()
            .all(|r| (r.max_compressed > 0) == compressed));
        let mut count = 0;
        sorter
            .finish(|row| {
                assert_eq!(row.key, count / 5000);
                count += 1;
                Ok(())
            })
            .unwrap();
        assert_eq!(count, 25000);

        assert_eq!(tracker.live_bytes(), 0);
    }
}

#[test]
fn explicit_spill_and_in_memory_finish_agree() {
    let input = record(1, 2);
    for expect_spill in [false, true] {
        let root = tempfile::tempdir().unwrap();
        let budget = Capacity::new(1024).unwrap();
        let tracker = SpillDiskTracker::new();
        let config = ExternalSortConfig {
            temp_root: root.path().to_path_buf(),
            run_budget_divisor: 1,
            merge_fan_in: 2,
        };
        let mut sorter = ExternalSorter::new(TestCodec, &config, &budget, &tracker).unwrap();
        for _ in 0..3 {
            sorter.push(input.clone()).unwrap();
        }
        if expect_spill {
            sorter.spill().unwrap();
        }
        assert_eq!(tracker.live_bytes() > 0, expect_spill);
        let mut records = Vec::new();
        sorter
            .finish(|record| {
                records.push(record);
                Ok(())
            })
            .unwrap();
        assert_eq!(records, [input.clone(), input.clone(), input.clone()]);
    }
}

#[test]
fn over_budget_record_does_not_commit_partial_bytes() {
    let root = tempfile::tempdir().unwrap();
    let budget = Capacity::new(1024).unwrap();
    let tracker = SpillDiskTracker::new();
    let config = ExternalSortConfig {
        temp_root: root.path().to_path_buf(),
        run_budget_divisor: 1,
        merge_fan_in: 2,
    };
    let mut sorter = ExternalSorter::new(TestCodec, &config, &budget, &tracker).unwrap();
    sorter.push(record(1, 2)).unwrap();
    let huge = TestRecord {
        payload: vec![7; 1024],
        ..record(1, 2)
    };
    assert!(matches!(
        sorter.push(huge),
        Err(ExternalSortError::Memory(
            MemoryError::MemoryRequestTooLarge { .. }
        ))
    ));

    sorter.push(record(0, 1)).unwrap();
    let mut output = Vec::new();
    sorter
        .finish(|record| {
            output.push(record);
            Ok(())
        })
        .unwrap();
    assert_eq!(output, [record(0, 1), record(1, 2)]);

    assert_eq!(tracker.live_bytes(), 0);
}

#[test]
fn truncation_boundary_drop_trailing_bytes_and_bit_flip_are_detected() {
    let root = tempfile::tempdir().unwrap();
    let budget = Capacity::new(4096).unwrap();
    let tracker = SpillDiskTracker::new();
    let config = ExternalSortConfig {
        temp_root: root.path().to_path_buf(),
        run_budget_divisor: 1,
        merge_fan_in: 2,
    };
    let mut sorter = ExternalSorter::new(TestCodec, &config, &budget, &tracker).unwrap();
    sorter.push(record(1, 2)).unwrap();
    sorter.push(record(2, 3)).unwrap();
    sorter.spill().unwrap();
    let meta = sorter.runs.inspect(&sorter.workspace)[0].clone();
    let original = fs::read(&meta.path).unwrap();
    assert_eq!(read_and_verify(meta.clone()).unwrap().len(), 2);

    // Mid-record truncation
    let truncated_path = root.path().join("truncated.run");
    fs::write(&truncated_path, &original[..original.len() - 3]).unwrap();
    assert!(matches!(
        read_and_verify(RunMeta {
            path: truncated_path,
            ..meta.clone()
        }),
        Err(ExternalSortError::CorruptSpill { .. })
    ));

    // Clean record-boundary truncation (1 full record dropped: bare EOF must fail)
    let boundary_path = root.path().join("boundary.run");
    fs::write(&boundary_path, &original[..original.len() / 2]).unwrap();
    assert!(matches!(
        read_and_verify(RunMeta {
            path: boundary_path,
            ..meta.clone()
        }),
        Err(ExternalSortError::CorruptSpill { .. })
    ));

    // Trailing bytes after expected record count
    let mut trailing = original.clone();
    trailing.push(0xAA);
    let trailing_path = root.path().join("trailing.run");
    fs::write(&trailing_path, trailing).unwrap();
    assert!(matches!(
        read_and_verify(RunMeta {
            path: trailing_path,
            ..meta.clone()
        }),
        Err(ExternalSortError::CorruptSpill { .. })
    ));

    // Single bit flip in payload (same length, same record count)
    let mut flipped = original;
    let payload_byte = BLOCK_HEADER + 4 + 4 + 4 + 12;
    flipped[payload_byte] ^= 1;
    let flipped_path = root.path().join("flipped.run");
    fs::write(&flipped_path, &flipped).unwrap();
    assert!(matches!(
        read_and_verify(RunMeta {
            path: flipped_path,
            ..meta.clone()
        }),
        Err(ExternalSortError::CorruptSpill { .. })
    ));

    // Bit-flipped payload in a single-run spill must fail before invoking the sink
    fs::write(&meta.path, flipped).unwrap();
    let mut sink_calls = 0_usize;
    let result = sorter.finish(|_record| {
        sink_calls += 1;
        Ok(())
    });
    assert!(matches!(
        result,
        Err(ExternalSortError::CorruptSpill { .. })
    ));
    assert_eq!(sink_calls, 0);

    assert_eq!(tracker.live_bytes(), 0);
}

#[test]
fn failed_sink_cleans_temp_state_and_disk_usage() {
    let root = tempfile::tempdir().unwrap();
    let config = ExternalSortConfig {
        temp_root: root.path().to_path_buf(),
        run_budget_divisor: 32,
        merge_fan_in: 2,
    };
    let budget = Capacity::new(4096).unwrap();
    let tracker = SpillDiskTracker::new();
    let mut sorter = ExternalSorter::new(TestCodec, &config, &budget, &tracker).unwrap();
    for value in (0..100).rev() {
        sorter.push(record(value, 0)).unwrap();
    }
    let mut count = 0;
    let result = sorter.finish(|_item| {
        count += 1;
        if count == 7 {
            Err("intentional sink failure".to_owned())
        } else {
            Ok(())
        }
    });
    assert!(matches!(result, Err(ExternalSortError::Sink(_))));
    assert_eq!(tracker.live_bytes(), 0);

    assert!(fs::read_dir(root.path()).unwrap().next().is_none());
}

#[test]
fn generation_list_detects_torn_extended_and_damaged_entries() {
    let root = tempfile::tempdir().unwrap();
    let tracker = SpillDiskTracker::new();
    let config = ExternalSortConfig {
        temp_root: root.path().to_owned(),
        run_budget_divisor: 1,
        merge_fan_in: 8,
    };
    for delta in [-1, 0, 1] {
        let mut sorter =
            ExternalSorter::new(TestCodec, &config, &Capacity::new(4096).unwrap(), &tracker)
                .unwrap();
        for key in 0..3 {
            sorter.push(record(key, 1)).unwrap();
            sorter.spill().unwrap();
        }
        let list = sorter.workspace.path.join("list-0");
        let mut bytes = fs::read(&list).unwrap();
        let data_bytes: u64 = sorter
            .runs
            .inspect(&sorter.workspace)
            .iter()
            .map(|r| r.byte_len)
            .sum();
        assert_eq!(tracker.live_bytes(), bytes.len() as u64 + data_bytes);
        match delta {
            -1 => {
                bytes.pop();
            }
            0 => bytes[12] ^= 1,
            _ => bytes.push(0),
        }
        fs::write(list, bytes).unwrap();
        assert!(matches!(
            sorter.finish(|_| panic!("corrupt generation delivered")),
            Err(ExternalSortError::CorruptSpill { .. })
        ));
        assert_eq!(tracker.live_bytes(), 0);
    }
}

#[test]
fn concentrated_keys_keep_source_order_across_bounded_generations() {
    let root = tempfile::tempdir().unwrap();
    let tracker = SpillDiskTracker::new();
    let config = ExternalSortConfig {
        temp_root: root.path().to_owned(),
        run_budget_divisor: 64,
        merge_fan_in: 3,
    };
    let mut sorter =
        ExternalSorter::new(TestCodec, &config, &Capacity::new(4096).unwrap(), &tracker).unwrap();
    for n in 0..257u32 {
        sorter
            .push(TestRecord {
                key: 1,
                tie: 1,
                payload: n.to_be_bytes().to_vec(),
            })
            .unwrap();
        sorter.spill().unwrap();
    }
    assert_eq!(sorter.runs.len(), 257);
    let mut index = 0u32;
    sorter
        .finish(|row| {
            assert_eq!(row.payload, index.to_be_bytes());
            index += 1;
            Ok(())
        })
        .unwrap();
    assert_eq!(index, 257);
    assert_eq!(tracker.live_bytes(), 0);
}

#[test]
fn two_unmergeable_heads_fail_without_delivery_or_another_generation() {
    struct LongKey;
    impl SortRecordCodec<Vec<u8>> for LongKey {
        fn encode_sort_key(
            &self,
            key: &Vec<u8>,
            out: &mut SortEncoder<'_>,
        ) -> Result<(), EncodeError> {
            out.extend(key)
        }
        fn encode_record(&self, _: &Vec<u8>, _: &mut SortEncoder<'_>) -> Result<(), EncodeError> {
            unreachable!()
        }
        fn record_is_sort_key(&self) -> bool {
            true
        }
    }
    let root = tempfile::tempdir().unwrap();
    let tracker = SpillDiskTracker::new();
    let config = ExternalSortConfig {
        temp_root: root.path().to_owned(),
        run_budget_divisor: 4,
        merge_fan_in: 2,
    };
    let mut sorter =
        ExternalSorter::new(LongKey, &config, &Capacity::new(4096).unwrap(), &tracker).unwrap();
    for byte in [0, 1] {
        sorter.push(vec![byte; 3000]).unwrap();
    }
    let err = sorter
        .finish_borrowed(|_, _, _| panic!())
        .unwrap_err()
        .to_string();
    assert!(err.contains("two spill readers") && err.contains("4096"));
    assert_eq!(tracker.live_bytes(), 0);
}

#[test]
fn exact_row_limit_checks_capacity_before_writing_and_never_restarts_a_codec() {
    use std::cell::Cell;
    struct Counted<'a>(&'a Cell<usize>);
    impl SortRecordCodec<Vec<u8>> for Counted<'_> {
        fn encode_sort_key(
            &self,
            key: &Vec<u8>,
            out: &mut SortEncoder<'_>,
        ) -> Result<(), EncodeError> {
            self.0.set(self.0.get() + 1);
            out.extend(key)
        }
        fn encode_record(&self, _: &Vec<u8>, _: &mut SortEncoder<'_>) -> Result<(), EncodeError> {
            unreachable!()
        }
        fn record_is_sort_key(&self) -> bool {
            true
        }
    }
    let root = tempfile::tempdir().unwrap();
    let tracker = SpillDiskTracker::new();
    let config = ExternalSortConfig {
        temp_root: root.path().to_owned(),
        run_budget_divisor: 2,
        merge_fan_in: 2,
    };
    let calls = Cell::new(0);
    let mut sorter = ExternalSorter::new(
        Counted(&calls),
        &config,
        &Capacity::new(4096).unwrap(),
        &tracker,
    )
    .unwrap();
    let len = 4096 - size_of::<BufferedRecord>();
    assert!(matches!(
        sorter.push(vec![7; len + 1]),
        Err(ExternalSortError::Memory(_))
    ));
    assert_eq!(calls.get(), 1);
    assert_eq!(tracker.live_bytes(), 0);
    sorter.push(vec![7; len]).unwrap();
    assert_eq!(calls.get(), 3);
    assert_eq!(sorter.buffer.bytes(), 0);
    let mut seen = 0;
    sorter
        .finish_borrowed(|key, _, _| {
            assert_eq!(key, vec![7; len]);
            seen += 1;
            Ok(())
        })
        .unwrap();
    assert_eq!(seen, 1);
    assert_eq!(tracker.live_bytes(), 0);
}

#[test]
fn dedicated_run_charges_the_writer_only_during_spill() {
    let root = tempfile::tempdir().unwrap();
    let config = ExternalSortConfig::dedicated(root.path().to_owned());
    let tracker = SpillDiskTracker::new();
    let cap = Capacity::new(8 << 20).unwrap();
    let mut sorter = ExternalSorter::new(TestCodec, &config, &cap, &tracker).unwrap();
    let retained = cap.limit_bytes() - writer_bytes();
    assert_eq!(sorter.run_bytes, retained);
    let row = size_of::<BufferedRecord>();
    let first = 1 << 20;
    for (key, size) in [(1, first), (0, retained - 2 * row - first)] {
        sorter
            .push(TestRecord {
                key,
                tie: 0,
                payload: vec![7; size - 20],
            })
            .unwrap();
    }
    assert_eq!(sorter.buffer.bytes(), retained);
    assert_eq!(tracker.high_water_bytes(), 0);
    sorter.push(record(2, 0)).unwrap();
    assert!(tracker.high_water_bytes() > 0);
    let mut keys = Vec::new();
    sorter
        .finish(|r| {
            keys.push(r.key);
            Ok(())
        })
        .unwrap();
    assert_eq!(keys, [0, 1, 2]);
    assert_eq!(tracker.live_bytes(), 0);
}

#[test]
fn growth_counts_only_simultaneous_allocations() {
    let row = size_of::<BufferedRecord>();
    let mut b = RunBuffer::default();
    b.append(&TestCodec, &record(1, 0), 0, [4, 8, 27], (1, 27))
        .unwrap();
    let peak = (row + 27) + (2 * row).max(row + 54);
    assert_eq!(b.growth(27, 2 * row + 54, peak), Some((1, 27)));
    assert_eq!(b.growth(27, 2 * row + 54, peak - 1), None);
    assert_eq!(b.growth(27, 2 * row + 53, peak), None);
}

#[test]
fn prefixes_order_keys_of_any_length_by_their_bytes() {
    struct Bytes;
    impl SortRecordCodec<Vec<u8>> for Bytes {
        fn encode_sort_key(
            &self,
            key: &Vec<u8>,
            out: &mut SortEncoder<'_>,
        ) -> Result<(), EncodeError> {
            out.extend(key)
        }
        fn encode_record(&self, _: &Vec<u8>, _: &mut SortEncoder<'_>) -> Result<(), EncodeError> {
            unreachable!()
        }
        fn record_is_sort_key(&self) -> bool {
            true
        }
        fn decode_record(&self, key: &[u8]) -> Result<Vec<u8>, String> {
            Ok(key.to_vec())
        }
    }
    // Zeros look like the padding, and differences fall on both sides of it.
    let mut keys = Vec::new();
    for shared in [0, 7, 14, 15, 16, 17, 30] {
        for fill in [0, 1, 255] {
            for end in [&[][..], &[0], &[0, 0], &[0, 1], &[1], &[1, 0], &[255]] {
                keys.push([&vec![fill; shared], end].concat());
            }
        }
    }
    keys.reverse();
    let root = tempfile::tempdir().unwrap();
    let config = ExternalSortConfig::dedicated(root.path().to_owned());
    let tracker = SpillDiskTracker::new();
    let capacity = Capacity::new(1 << 20).unwrap();
    let mut sorter = ExternalSorter::new(Bytes, &config, &capacity, &tracker).unwrap();
    for key in &keys {
        sorter.push(key.clone()).unwrap();
    }
    let mut sorted = Vec::new();
    sorter
        .finish(|key| {
            sorted.push(key);
            Ok(())
        })
        .unwrap();
    keys.sort();
    assert_eq!(sorted, keys);
}

#[test]
fn background_runs_keep_the_order_and_share_the_capacity() {
    let input: Vec<_> = (0..6000_u32)
        .map(|i| TestRecord {
            key: i.wrapping_mul(0x9e37_79b9) >> 20,
            tie: i % 3,
            payload: vec![i as u8; (i % 977) as usize * if i % 1999 == 7 { 2000 } else { 5 }],
        })
        .collect();
    let mut expected = input.clone();
    expected.sort_by_key(|r| (r.key, r.tie));
    for bytes in [2 << 20, 8 << 20] {
        let mut boundaries = Vec::new();
        for background in [false, true, true] {
            let root = tempfile::tempdir().unwrap();
            let config = ExternalSortConfig::dedicated(root.path().to_owned());
            let tracker = SpillDiskTracker::new();
            let capacity = Capacity::new(bytes).unwrap();
            let mut sorter = ExternalSorter::new(TestCodec, &config, &capacity, &tracker)
                .unwrap()
                .in_background(background);
            let mut starts = Vec::new();
            let mut overlapped = false;
            for (i, row) in input.iter().enumerate() {
                let runs = sorter.next_run_index;
                sorter.push(row.clone()).unwrap();
                if sorter.next_run_index != runs {
                    starts.push(i);
                }
                if let Some(run) = &sorter.writing {
                    let live = run.bytes + sorter.buffer.bytes();
                    assert!(live <= bytes, "{live} > {bytes}");
                    overlapped |= sorter.buffer.records.len() > 1;
                }
            }
            assert!(starts.len() > 1);
            assert_eq!(overlapped, background && bytes == 8 << 20);
            assert!(!sorter.is_in_memory());
            boundaries.push(starts);
            let mut output = Vec::new();
            sorter
                .finish(|r| {
                    output.push(r);
                    Ok(())
                })
                .unwrap();
            assert!(output == expected);
            assert!(tracker.high_water_bytes() > 0);
            assert_eq!(tracker.live_bytes(), 0);
            assert_eq!(root.path().read_dir().unwrap().count(), 0);
        }
        // The speed of the writer never decides where a run ends.
        assert_eq!(boundaries[1], boundaries[2]);
    }
}

// Limit a run to one test row without exhausting the writer budget.
fn tiny_runs<'a>(
    root: &Path,
    tracker: &'a SpillDiskTracker,
    background: bool,
) -> ExternalSorter<'a, TestRecord, TestCodec> {
    let config = ExternalSortConfig {
        run_budget_divisor: 1 << 15,
        ..ExternalSortConfig::dedicated(root.to_owned())
    };
    let capacity = Capacity::new(4 << 20).unwrap();
    ExternalSorter::new(TestCodec, &config, &capacity, tracker)
        .unwrap()
        .in_background(background)
}

#[test]
fn dropping_both_sorters_joins_writers_and_removes_scratch_files() {
    let root = tempfile::tempdir().unwrap();
    let tracker = SpillDiskTracker::new();
    let sorters = [0, 1].map(|key| {
        let mut sorter = tiny_runs(root.path(), &tracker, true);
        sorter.push(record(key, 0)).unwrap();
        sorter.push(record(key, 1)).unwrap();
        assert!(sorter.writing.is_some());
        sorter
    });
    let workspaces = sorters.each_ref().map(|s| Arc::downgrade(&s.workspace));
    drop(sorters);
    assert!(workspaces.iter().all(|w| w.strong_count() == 0));
    assert_eq!(tracker.live_bytes(), 0);
    assert!(root.path().read_dir().unwrap().next().is_none());
}

#[test]
fn a_failed_run_never_delivers_partial_results() {
    for background in [false, true] {
        for failing in [0, 1] {
            for continued in [false, true] {
                let root = tempfile::tempdir().unwrap();
                let tracker = SpillDiskTracker::new();
                let mut sorter = tiny_runs(root.path(), &tracker, background);
                fs::write(sorter.workspace.run_path(0, failing), b"").unwrap();
                let error = (0..4)
                    .find_map(|i| sorter.push(record(i, 0)).err())
                    .unwrap();
                assert!(
                    matches!(&error, ExternalSortError::Io { operation: "create spill", source, .. }
                    if source.kind() == io::ErrorKind::AlreadyExists),
                    "{error}"
                );
                assert_eq!(sorter.runs.len() as u64, failing);
                if continued {
                    sorter.push(record(5, 0)).unwrap();
                }
                let error = sorter.finish(|_| panic!("partial output")).unwrap_err();
                assert!(error.to_string().contains("record count"), "{error}");
                assert_eq!(tracker.live_bytes(), 0);
                assert!(root.path().read_dir().unwrap().next().is_none());
            }
        }
    }
}

#[test]
fn finish_reports_a_late_write_error() {
    let root = tempfile::tempdir().unwrap();
    let tracker = SpillDiskTracker::new();
    let mut sorter = tiny_runs(root.path(), &tracker, true);
    fs::write(sorter.workspace.run_path(0, 0), b"").unwrap();
    sorter.push(record(1, 0)).unwrap();
    sorter.push(record(2, 0)).unwrap();
    let error = sorter.finish(|_| panic!("partial output")).unwrap_err();
    assert!(error.to_string().contains("create spill"), "{error}");
}

#[test]
fn a_row_larger_than_a_run_waits_for_the_writer() {
    let root = tempfile::tempdir().unwrap();
    let tracker = SpillDiskTracker::new();
    let mut sorter = tiny_runs(root.path(), &tracker, true);
    sorter.push(record(2, 0)).unwrap();
    sorter.push(record(1, 0)).unwrap();
    assert!(sorter.writing.is_some());
    let mut large = record(0, 0);
    large.payload = vec![9; sorter.capacity.limit_bytes() - 1000];
    sorter.push(large).unwrap();
    let mut keys = Vec::new();
    sorter
        .finish(|row| {
            keys.push(row.key);
            Ok(())
        })
        .unwrap();
    assert_eq!(keys, [0, 1, 2]);
}

#[test]
#[should_panic(expected = "writer panic")]
fn finish_propagates_a_writer_panic() {
    let root = tempfile::tempdir().unwrap();
    let tracker = SpillDiskTracker::new();
    let mut sorter = tiny_runs(root.path(), &tracker, true);
    sorter.writing = Some(Writing {
        run: thread::spawn(|| panic!("writer panic")),
        bytes: 0,
    });
    let _ = sorter.finish(|_| Ok(()));
}
