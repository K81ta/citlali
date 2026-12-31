//! Ordered archive export preserves its products across thread and memory settings.
use std::fs;
use std::path::{Path, PathBuf};

use citlali::fragment_record::artifact::{ArtifactMetadata, ArtifactReader, ArtifactWriter};
use citlali::fragment_record::{AnalysisMode, FragmentRecord, MoleculeGroupingPolicy};
use citlali::reference::{
    prepare_reference_with_components, CanonicalReference, PrepareComponents,
    PrepareResourceRequest,
};
use citlali::runtime::{
    external_sort::{ExternalSortConfig, SpillDiskTracker},
    memory::Capacity,
};
use citlali::workflow::command::{
    execute_run, AnalysisRunRequest, OutputKind, OutputRequest, Outputs,
};
use citlali::workflow::{export, WorkflowOutputConfig};

const READ: usize = 100;

fn random_bases(len: usize, mut state: u64) -> Vec<u8> {
    let next = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        b"ACGT"[(state >> 40) as usize & 3]
    };
    std::iter::repeat_with(next).take(len).collect()
}

/// Bisulfite pairs with duplicates, two equal placements, and unmapped pairs.
fn write_pairs(genome: &[u8], paths: [&Path; 2]) {
    let mut fastq = [String::new(), String::new()];
    for i in 0..600 {
        let start = i / 2 * 97 % (genome.len() - 400);
        let mut fragment = genome[start..start + 80 + i / 2 % 220].to_vec();
        for (j, base) in fragment.iter_mut().enumerate() {
            if *base == b'C' && (i + j) % 5 != 0 {
                *base = b'T';
            }
        }
        if i % 50 == 0 {
            fragment = random_bases(300, i as u64);
        }
        let first = fragment.iter().map(|&base| char::from(base));
        let second = fragment.iter().rev().map(|base| match base {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            _ => 'A',
        });
        let reads: [String; 2] = [first.take(READ).collect(), second.take(READ).collect()];
        for (text, read) in fastq.iter_mut().zip(reads) {
            *text += &format!("@pair{i}\n{read}\n+\n{}\n", "I".repeat(read.len()));
        }
    }
    for (path, text) in paths.iter().zip(fastq) {
        fs::write(path, text).unwrap();
    }
}

struct Fixture {
    root: tempfile::TempDir,
    reference: CanonicalReference,
    records: Vec<FragmentRecord>,
}

impl Fixture {
    fn new() -> Self {
        let root = tempfile::tempdir().unwrap();
        let at = |name: &str| root.path().join(name);
        let mut genome = random_bases(20_000, 7);
        genome.extend_from_within(1_000..2_000);
        let fasta = format!(">chr1\n{}\n", std::str::from_utf8(&genome).unwrap());
        fs::write(at("ref.fa"), fasta).unwrap();
        prepare_reference_with_components(
            &at("ref.fa"),
            &at("ref"),
            &PrepareResourceRequest {
                memory_bytes: Some(256 << 20),
                threads: Some(2),
            },
            PrepareComponents::Meth,
        )
        .unwrap();
        write_pairs(&genome, [&at("1.fq"), &at("2.fq")]);
        execute_run(AnalysisRunRequest {
            mode: AnalysisMode::MethDirectional,
            reference: at("ref"),
            input: citlali::input::FastqInput::Paired {
                r1: vec![at("1.fq")],
                r2: vec![at("2.fq")],
            },
            output: at("run"),
            adapter: Default::default(),
            adapter_r1: None,
            adapter_r2: None,
            read_group: None,
            sample: None,
            library: None,
            platform: None,
            threads: Some(2),
            memory_bytes: Some(256 << 20),
            temp_dir: None,
            end_intervals: Default::default(),
            max_mate_gap: 1000,
            outputs: OutputRequest {
                emit: Some(Outputs::default()),
                ..Default::default()
            },
            save_fragments: true,
        })
        .unwrap();
        let reference = CanonicalReference::open(&at("ref")).unwrap();
        let mut reader = open(&at("run/mapping.citlali-fragments"), &reference);
        let records = std::iter::from_fn(|| reader.next_record().unwrap())
            .map(|record| record.clone())
            .collect();
        Self {
            root,
            reference,
            records,
        }
    }

    /// Repeats the records up to `count`, in blocks of about `block_bytes`.
    fn archive(&self, name: &str, count: usize, block_bytes: usize) -> PathBuf {
        let source = self.root.path().join("run/mapping.citlali-fragments");
        let path = self.root.path().join(format!("{name}.citlali-fragments"));
        let memory = Capacity::new(1 << 30).unwrap();
        let catalog = open(&source, &self.reference).metadata().catalog.clone();
        let metadata = ArtifactMetadata::new(&catalog, &self.reference, &memory).unwrap();
        let mut writer = ArtifactWriter::create(&path, &metadata, block_bytes, &memory).unwrap();
        for (i, record) in self.records.iter().cycle().take(count).enumerate() {
            let mut record = record.clone();
            record.ordinal = i as u64;
            writer.push(&record).unwrap();
        }
        writer.complete().unwrap();
        path
    }

    fn export_config(
        &self,
        threads: usize,
        memory_bytes: usize,
        grouping: Option<MoleculeGroupingPolicy>,
    ) -> WorkflowOutputConfig {
        let root = self.root.path().join("export");
        let sort = ExternalSortConfig {
            temp_root: self.root.path().join("sort"),
            run_budget_divisor: 4,
            merge_fan_in: 4,
        };
        let kinds = [
            OutputKind::Bam,
            OutputKind::Coverage,
            OutputKind::Pat,
            OutputKind::CxReport,
            OutputKind::FragmentLengthMethylation,
        ];
        WorkflowOutputConfig {
            root,
            temp_root: sort.temp_root.clone(),
            bam_sort: sort.clone(),
            meth_sort: sort,
            compression_level: 1,
            output_threads: threads,
            memory_bytes,
            outputs: OutputRequest {
                emit: Some(kinds.into_iter().collect()),
                mbias_report: true,
                grouping_override: grouping,
                non_conversion_filter: Some(citlali::workflow::NonConversionFilter {
                    min_rate: "20%".parse().unwrap(),
                    ..Default::default()
                }),
                ..Default::default()
            },
            save_fragments: false,
        }
    }

    /// The complete serialized summary and all published files.
    fn export(
        &self,
        archive: &Path,
        threads: usize,
        memory_bytes: usize,
        grouping: Option<MoleculeGroupingPolicy>,
    ) -> Result<Vec<(String, Vec<u8>)>, String> {
        self.export_tracked(
            archive,
            threads,
            memory_bytes,
            grouping,
            &SpillDiskTracker::new(),
        )
    }

    fn export_tracked(
        &self,
        archive: &Path,
        threads: usize,
        memory_bytes: usize,
        grouping: Option<MoleculeGroupingPolicy>,
        tracker: &SpillDiskTracker,
    ) -> Result<Vec<(String, Vec<u8>)>, String> {
        let config = self.export_config(threads, memory_bytes, grouping);
        let root = &config.root;
        let summary = export(
            archive,
            &self.reference,
            &config,
            Default::default(),
            tracker,
        )
        .inspect_err(|_| {
            assert!(
                !root.exists(),
                "failed export published an output directory"
            )
        })?;
        let execution = &summary.execution_summary;
        let qc = execution
            .methylation_details
            .as_ref()
            .unwrap()
            .non_conversion
            .as_ref()
            .unwrap();
        assert_eq!(
            qc.evaluated_representatives,
            execution.molecule_summary.as_ref().unwrap().groups
        );
        let excluded = qc.applied_filter.as_ref().unwrap().excluded_representatives;
        assert!(excluded > 0 && excluded < qc.evaluated_representatives);
        let runtime = &summary.runtime;
        assert_eq!(runtime.downstream_memory_budget_bytes, memory_bytes);
        assert!((1..=memory_bytes as u64).contains(&runtime.observed_projection_and_counts_bytes));
        assert_eq!(
            summary.execution_summary.bam.as_deref(),
            Some("alignments.bam")
        );
        assert_eq!(
            summary.execution_summary.artifact.as_deref(),
            archive.file_name().unwrap().to_str()
        );
        let mut outputs: Vec<_> = fs::read_dir(root)
            .unwrap()
            .map(|entry| entry.unwrap().path())
            .map(|path| (path.display().to_string(), fs::read(path).unwrap()))
            .collect();
        fs::remove_dir_all(root).unwrap();
        outputs.push((
            "summary".into(),
            serde_json::to_vec_pretty(&summary).unwrap(),
        ));
        outputs.sort();
        Ok(outputs)
    }
}

fn open(path: &Path, reference: &CanonicalReference) -> ArtifactReader {
    ArtifactReader::open(path, reference, &Capacity::new(1 << 30).unwrap()).unwrap()
}

fn assert_same(label: &str, actual: &[(String, Vec<u8>)], expected: &[(String, Vec<u8>)]) {
    assert_eq!(actual.len(), expected.len(), "{label}");
    for (actual, expected) in actual.iter().zip(expected) {
        assert_eq!(actual.0, expected.0, "{label}");
        assert!(actual.1 == expected.1, "{label}: {} differs", actual.0);
    }
}

const AMPLE: usize = 2 << 30;

#[test]
fn rust_export_leaves_an_existing_output_untouched() {
    let fixture = Fixture::new();
    let config = fixture.export_config(1, AMPLE, None);
    let archive = fixture.archive("protected", 1, 16 * 1024);
    fs::create_dir(&config.root).unwrap();
    let files = [
        config.root.join("alignments.bam"),
        config.root.join("alignments.bam.bai"),
    ];
    for file in &files {
        fs::write(file, b"existing result").unwrap();
    }
    let error = export(
        &archive,
        &fixture.reference,
        &config,
        Default::default(),
        &SpillDiskTracker::new(),
    )
    .unwrap_err();
    assert!(error.contains("output already exists"), "{error}");
    assert_eq!(fs::read_dir(&config.root).unwrap().count(), files.len());
    for file in &files {
        assert_eq!(fs::read(file).unwrap(), b"existing result");
    }
    assert!(!fixture.root.path().read_dir().unwrap().any(|entry| {
        entry
            .unwrap()
            .file_name()
            .to_string_lossy()
            .starts_with(".citlali-run-")
    }));
}

#[cfg(unix)]
#[test]
fn export_from_a_single_pass_stream_matches_the_file_and_rejects_oversized_blocks() {
    use rustix::fs::{mkfifoat, Mode, CWD};
    let fixture = Fixture::new();
    let archive = fixture.archive("stream", 3_000, 40 << 20);
    let expected = fixture.export(&archive, 1, 128 << 20, None).unwrap();
    let bytes = fs::read(&archive).unwrap();
    fs::remove_file(&archive).unwrap();
    mkfifoat(CWD, &archive, Mode::RUSR | Mode::WUSR).unwrap();
    for limit in [128 << 20, 1100 << 10] {
        std::thread::scope(|s| {
            let writer = s.spawn(|| fs::write(&archive, &bytes));
            let result = fixture.export(&archive, 1, limit, None);
            let sent = writer.join().unwrap();
            if limit == 128 << 20 {
                sent.unwrap();
                assert_same("stream", &result.unwrap(), &expected);
            } else {
                assert!(result.unwrap_err().contains("memory request"));
                if let Err(e) = sent {
                    assert_eq!(e.kind(), std::io::ErrorKind::BrokenPipe);
                }
            }
        });
    }
}

#[test]
fn threads_blocks_and_memory_do_not_change_the_outputs() {
    let fixture = Fixture::new();
    let small = fixture.archive("small", 3_000, 16 * 1024);
    for grouping in [None, Some(MoleculeGroupingPolicy::None)] {
        let expected = fixture.export(&small, 1, AMPLE, grouping).unwrap();
        // Changing output concurrency must preserve ordered consumption.
        for (threads, memory) in [(2, AMPLE), (4, AMPLE), (4, 300 << 20), (4, 32 << 20)] {
            let label = format!("{threads} threads, {memory} bytes, {grouping:?}");
            let actual = fixture.export(&small, threads, memory, grouping).unwrap();
            assert_same(&label, &actual, &expected);
        }
    }

    // The reader also handles several large blocks in order.
    let large = fixture.archive("large", 33_000, 4_800_000);
    let expected = fixture.export(&large, 1, AMPLE, None).unwrap();
    let actual = fixture.export(&large, 2, AMPLE, None).unwrap();
    assert_same("large blocks", &actual, &expected);
}

#[test]
fn a_block_whose_rows_exceed_the_memory_is_exported_in_parts() {
    let fixture = Fixture::new();
    // Nearly all of the memory holds the decoded columns: 1.0 of 1.1 MiB and
    // 4.4 of 4.6 MiB. The rows of the blocks need several times as much.
    for (name, count, enough, too_little) in [
        ("usual", 3_000, 1100 << 10, 700 << 10),
        ("large", 16_000, 4700 << 10, 4 << 20),
    ] {
        let archive = fixture.archive(name, count, 40 << 20);
        let expected = fixture.export(&archive, 1, AMPLE, None).unwrap();
        for threads in [1, 4] {
            let label = format!("{name}, {threads} threads");
            let actual = fixture.export(&archive, threads, enough, None).unwrap();
            assert_same(&label, &actual, &expected);
            let error = fixture.export(&archive, threads, too_little, None);
            assert!(error.unwrap_err().contains("memory request"), "{label}");
        }
    }
}

#[test]
fn spilling_between_blocks_preserves_each_observation_and_record() {
    let fixture = Fixture::new();
    let archive = fixture.archive("spill", 6_000, 720 << 10);
    for policy in [
        MoleculeGroupingPolicy::Coordinate,
        MoleculeGroupingPolicy::None,
    ] {
        let expected = fixture.export(&archive, 1, AMPLE, Some(policy)).unwrap();
        let tracker = SpillDiskTracker::new();
        let actual = fixture
            .export_tracked(&archive, 4, 1200 << 10, Some(policy), &tracker)
            .unwrap();
        assert!(tracker.high_water_bytes() > 0);
        assert_same(&format!("{policy:?}"), &actual, &expected);
    }
}

const QUALITIES: usize = 0;
const RECORD_FLAGS: usize = 5;

/// Edits a column of block `n` and gives the block valid checksums.
fn edit_column(archive: &Path, n: usize, column: usize, edit: impl FnOnce(&mut Vec<u8>)) {
    const COLUMNS: usize = 15;
    const HEADER: usize = 16 + 8 * COLUMNS + 8;
    let mut bytes = fs::read(archive).unwrap();
    let field = |bytes: &[u8], at: usize| {
        u32::from_le_bytes(bytes[at..at + 4].try_into().unwrap()) as usize
    };
    let stored = |bytes: &[u8], block: usize, columns: usize| -> usize {
        (0..columns).map(|i| field(bytes, block + 16 + 8 * i)).sum()
    };
    let payload = |bytes: &[u8], block| stored(bytes, block, COLUMNS);
    let mut block = 16 + field(&bytes, 8);
    for _ in 0..n {
        block += HEADER + payload(&bytes, block);
    }
    assert_eq!(&bytes[block..block + 4], b"BLK2");
    let start = block + HEADER;
    let lengths = block + 16 + 8 * column;
    let column = start + stored(&bytes, block, column);
    let column = column..column + field(&bytes, lengths);
    let mut decoded = vec![0; field(&bytes, lengths + 4)];
    let length = zstd_safe::decompress(&mut decoded[..], &bytes[column.clone()]).unwrap();
    assert_eq!(length, decoded.len());
    edit(&mut decoded);
    // Equal lengths mark a column that is not compressed.
    let length = (decoded.len() as u32).to_le_bytes();
    bytes[lengths..lengths + 4].copy_from_slice(&length);
    bytes.splice(column, decoded);
    let end = start + payload(&bytes, block);
    let checksum = crc32fast::hash(&bytes[start..end]).to_le_bytes();
    bytes[start - 8..start - 4].copy_from_slice(&checksum);
    let checksum = crc32fast::hash(&bytes[block..start - 4]).to_le_bytes();
    bytes[start - 4..start].copy_from_slice(&checksum);
    fs::write(archive, bytes).unwrap();
}

#[test]
fn a_bad_block_ends_the_export_as_with_one_thread() {
    let fixture = Fixture::new();
    let archive = fixture.archive("bad", 3_000, 16 * 1024);
    let export = |threads| fixture.export(&archive, threads, AMPLE, None).unwrap_err();

    // A later defect, found first by the caller, must not hide the earlier one.
    let bytes = fs::read(&archive).unwrap();
    fs::write(&archive, &bytes[..bytes.len() / 2]).unwrap();
    let truncated = export(1);
    assert_eq!(export(4), truncated);

    edit_column(&archive, 5, QUALITIES, |qualities| qualities[20] = 1);
    let invalid = export(1);
    assert!(invalid.contains("QUAL"), "{invalid}");
    assert_ne!(invalid, truncated);
    for threads in [2, 4, 8] {
        assert_eq!(export(threads), invalid);
    }

    // The records before this one are intact.
    edit_column(&archive, 3, RECORD_FLAGS, |flags| {
        *flags.last_mut().unwrap() |= 7
    });
    let invalid = export(1);
    assert!(invalid.contains("physical resolution"), "{invalid}");
    for threads in [2, 4, 8] {
        assert_eq!(export(threads), invalid);
    }
}

#[test]
fn a_worker_reports_the_first_invalid_record_before_the_next_block() {
    let mut fixture = Fixture::new();
    // The first block decodes successfully but fails during preparation.
    // The next block fails earlier in decoding.
    let mapped = fixture
        .records
        .iter_mut()
        .find(|r| !r.sources.is_empty())
        .unwrap();
    mapped.mapq = 61;
    let archive = fixture.archive("adjacent", 600, 16 * 1024);
    edit_column(&archive, 1, QUALITIES, |qualities| qualities[0] = 1);
    let first = fixture.export(&archive, 1, AMPLE, None).unwrap_err();
    assert!(first.contains("MAPQ 61"), "{first}");
    for threads in [2, 4] {
        assert_eq!(
            fixture.export(&archive, threads, AMPLE, None).unwrap_err(),
            first
        );
    }
}
