//! Integration tests for parallel BGZF output compression across thread counts,
//! BAI/CSI index queries, and tight memory budget downscaling.

use std::fs;
use std::io::{Read, Write};

use citlali::fragment_record::AnalysisMode;
use citlali::reference::{
    prepare_reference_with_components, CanonicalReference, PrepareComponents,
    PrepareResourceRequest,
};
use citlali::runtime::external_sort::{ExternalSortConfig, SpillDiskTracker};
use citlali::workflow::command::{
    execute_run, AnalysisRunRequest, OutputKind, OutputRequest, Outputs,
};
use citlali::workflow::{export, WorkflowOutputConfig};
use noodles_csi::BinningIndex as _;

fn generate_genome(len: usize) -> Vec<u8> {
    // Deterministic pseudorandom CpG-rich genome so reads map uniquely everywhere.
    let mut state: u64 = 0x9e37_79b9_7f4a_7c15;
    let bases = *b"ACGT";
    let mut seq = Vec::with_capacity(len);
    while seq.len() < len {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        if (state >> 56) < 32 && seq.len() + 2 <= len {
            seq.push(b'C');
            seq.push(b'G');
        } else {
            seq.push(bases[((state >> 32) & 3) as usize]);
        }
    }
    seq
}

#[test]
fn export_all_outputs_byte_identical_across_threads_and_tight_memory() {
    let temp = tempfile::tempdir().unwrap();
    let fasta = temp.path().join("ref.fa");
    // 100 kb unique genome so BAM, PAT, and all 4 gzip tables span multiple 64 KiB BGZF blocks.
    let genome = generate_genome(100_000);
    {
        let mut f = fs::File::create(&fasta).unwrap();
        f.write_all(b">chr1\n").unwrap();
        f.write_all(&genome).unwrap();
        f.write_all(b"\n").unwrap();
    }
    let ref_dir = temp.path().join("ref");
    prepare_reference_with_components(
        &fasta,
        &ref_dir,
        &PrepareResourceRequest {
            memory_bytes: Some(256 << 20),
            threads: Some(2),
        },
        PrepareComponents::Meth,
    )
    .unwrap();

    // Generate 2,000 single-end directional C2T reads tiled across the 100 kb genome.
    let r1 = temp.path().join("r1.fq");
    let read_len = 75_usize;
    {
        let mut f = std::io::BufWriter::new(fs::File::create(&r1).unwrap());
        let qual = vec![b'I'; read_len];
        for i in 0..2000_usize {
            let pos = (i * 45) % (genome.len() - read_len - 10);
            let mut seq = genome[pos..pos + read_len].to_vec();
            for (j, base) in seq.iter_mut().enumerate() {
                if *base == b'C' {
                    let is_cpg = j + 1 < read_len && genome[pos + j + 1] == b'G';
                    if !is_cpg || i % 3 == 0 {
                        *base = b'T';
                    }
                }
            }
            writeln!(f, "@frag-{i:06}").unwrap();
            f.write_all(&seq).unwrap();
            f.write_all(b"\n+\n").unwrap();
            f.write_all(&qual).unwrap();
            f.write_all(b"\n").unwrap();
        }
    }

    let run_out = temp.path().join("run");
    let summary = execute_run(AnalysisRunRequest {
        mode: AnalysisMode::MethDirectional,
        reference: ref_dir.clone(),
        input: citlali::input::FastqInput::Single(vec![r1]),
        output: run_out.clone(),
        adapter: Default::default(),
        adapter_r1: Some("none".to_owned()),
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

    let runtime = summary.runtime;
    let plan = runtime.memory.unwrap();
    assert_eq!(plan.budget_bytes, 256 << 20);
    assert!(plan.detected_ceiling_bytes.is_none());
    assert!(runtime.mapping_workers.unwrap() > 0);
    let peak = runtime.mapper_memory_budget_high_water_bytes.unwrap();
    let budget = runtime.mapper_memory_budget_bytes.unwrap();
    assert!(peak > 0 && peak <= budget && budget < 256 << 20);
    assert!(runtime.bam_finish_wall_time_ms.is_none());
    assert!(runtime.methylation_finish_wall_time_ms.is_none());
    assert!(runtime.wall_time_ms >= runtime.streaming_wall_time_ms);

    let artifact = run_out.join("mapping.citlali-fragments");
    let reference = CanonicalReference::open(&ref_dir).unwrap();

    let all_outputs = OutputRequest {
        emit: Some(
            [
                OutputKind::Bam,
                OutputKind::Coverage,
                OutputKind::Pat,
                OutputKind::CxReport,
                OutputKind::CpgReport,
                OutputKind::MergedCoverage,
            ]
            .into_iter()
            .collect(),
        ),
        mbias_report: true,
        ..Default::default()
    };

    let expected_files = [
        "alignments.bam",
        "alignments.bam.bai",
        "methylation.pat.gz",
        "methylation.pat.gz.csi",
        "methylation.cov.gz",
        "methylation.merged_CpG.cov.gz",
        "methylation.CpG_report.txt.gz",
        "methylation.CX_report.txt.gz",
    ];

    let mut baseline: Option<Vec<Vec<u8>>> = None;
    let mut t8_dir = None;

    // Test thread counts 1, 2, 4, 8 at ample memory, plus 8 threads at tight memory
    // (forcing graceful downscaling without admission failure).
    for (label, threads, memory_bytes) in [
        ("t1", 1_usize, 64 << 20),
        ("t2", 2, 64 << 20),
        ("t4", 4, 64 << 20),
        ("t8", 8, 64 << 20),
        ("t8-tight-mem", 8, 4 << 20),
    ] {
        let out = temp.path().join(label);
        let sort = ExternalSortConfig {
            temp_root: out.join("tmp"),
            run_budget_divisor: 4,
            merge_fan_in: 4,
        };
        let config = WorkflowOutputConfig {
            root: out.clone(),
            temp_root: sort.temp_root.clone(),
            bam_sort: sort.clone(),
            meth_sort: sort,
            compression_level: 6,
            output_threads: threads,
            memory_bytes,
            outputs: all_outputs,
            save_fragments: false,
        };
        let summary = export(
            &artifact,
            &reference,
            &config,
            Default::default(),
            &SpillDiskTracker::new(),
        )
        .unwrap();
        assert!(summary.runtime.mapping_workers.is_none());
        assert!(summary.runtime.bam_finish_wall_time_ms.is_some());
        assert!(summary.runtime.methylation_finish_wall_time_ms.is_some());
        assert_eq!(summary.runtime.downstream_memory_budget_bytes, memory_bytes);
        assert!(
            summary.runtime.downstream_memory_budget_high_water_bytes <= memory_bytes as u64,
            "{label}: peak exceeded budget"
        );

        let files: Vec<Vec<u8>> = expected_files
            .iter()
            .map(|name| fs::read(out.join(name)).unwrap())
            .collect();
        if let Some(ref base) = baseline {
            for ((name, actual), expected) in expected_files.iter().zip(&files).zip(base) {
                assert_eq!(
                    actual, expected,
                    "{label}: {name} differed from t1 baseline"
                );
            }
        } else {
            baseline = Some(files);
        }
        if label == "t8" {
            t8_dir = Some(out);
        }
    }

    let t8_dir = t8_dir.unwrap();

    // Verify BAI region query on the t8 BAM output via noodles_bam::io::IndexedReader.
    let bai = noodles_bam::bai::fs::read(t8_dir.join("alignments.bam.bai")).unwrap();
    let mut bam_reader = noodles_bam::io::indexed_reader::Builder::default()
        .set_index(bai)
        .build_from_path(t8_dir.join("alignments.bam"))
        .unwrap();
    let header = bam_reader.read_header().unwrap();
    let region: noodles_core::Region = "chr1:10000-20000".parse().unwrap();
    let queried: Vec<_> = bam_reader
        .query(&header, &region)
        .unwrap()
        .records()
        .map(Result::unwrap)
        .collect();
    assert!(!queried.is_empty());

    // Verify PAT CSI region query on the t8 PAT output.
    let pat_csi = noodles_csi::fs::read(t8_dir.join("methylation.pat.gz.csi")).unwrap();
    let start = noodles_core::Position::new(500).unwrap();
    let end = noodles_core::Position::new(600).unwrap();
    let chunks = pat_csi.query(0, (start..=end).into()).unwrap();
    assert!(!chunks.is_empty());
    let mut pat_reader =
        noodles_bgzf::io::Reader::new(fs::File::open(t8_dir.join("methylation.pat.gz")).unwrap());
    pat_reader.seek(chunks[0].start()).unwrap();
    let mut snippet = vec![0_u8; 256];
    let n = pat_reader.read(&mut snippet).unwrap();
    assert!(String::from_utf8_lossy(&snippet[..n]).contains("chr1\t"));

    // Verify all 4 gzip tables decompress cleanly with MultiGzDecoder and are non-empty.
    for name in [
        "methylation.cov.gz",
        "methylation.merged_CpG.cov.gz",
        "methylation.CpG_report.txt.gz",
        "methylation.CX_report.txt.gz",
    ] {
        let mut text = String::new();
        flate2::read::MultiGzDecoder::new(fs::File::open(t8_dir.join(name)).unwrap())
            .read_to_string(&mut text)
            .unwrap();
        assert!(!text.is_empty(), "{name} should be non-empty");
    }
}
