//! Decode one verified block at a time and consume its records in order.
use super::{ArtifactReader, DownstreamConsumers, ProjectionScratch};

pub(super) fn blocks(
    reader: &mut ArtifactReader,
    downstream: &mut DownstreamConsumers<'_>,
) -> Result<(), String> {
    let mut scratch = ProjectionScratch::default();
    while let Some(record) = reader.next_record()? {
        downstream.consume(&record, &mut scratch)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment_record::artifact::ArtifactMetadata;
    use crate::runtime::memory::Capacity;

    #[test]
    fn sequential_export_counts_each_read_once_and_spills_for_the_longer_read() {
        use super::super::{
            command::external_sort_config, make_consumers, AnalysisMode, ArtifactWriter, BamInput,
            CanonicalReference, FragmentRecord, OutputKind, ResolvedProducts, RunSemanticCatalog,
            SpillDiskTracker, WorkflowOutputConfig,
        };
        use crate::fragment_record::{
            AlignedInterval, AlignedOp, AlignedSource, BaseAcceptance, ChemistryComparison,
            GenomicOrientation, LibraryMetadata, RawTemplateRead,
        };

        // One block with a short prefix followed by a read whose cycle
        // counters exceed 32 MiB.
        const LONG: usize = ((32 << 20) / size_of::<[u64; 7]>() + 1).next_multiple_of(1024);
        const SHORT: usize = LONG / 4;
        const PREFIX: usize = 20;
        let temp = tempfile::tempdir().unwrap();
        let dir = temp.path();
        let fasta = dir.join("ref.fa");
        let root = dir.join("ref");
        std::fs::write(&fasta, ">c\nACGT\n").unwrap();
        crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let catalog = RunSemanticCatalog::new(
            reference.reference_id(),
            AnalysisMode::MethDirectional,
            LibraryMetadata::new(false, Default::default()),
        )
        .unwrap();
        let memory = Capacity::new(264 << 20).unwrap();
        let path = dir.join("reads.citlali-fragments");
        let metadata = ArtifactMetadata::new(&catalog, &reference, &memory).unwrap();
        let mut writer = ArtifactWriter::create(&path, &metadata, 8 << 20, &memory).unwrap();
        for ordinal in 0..=PREFIX {
            let len = if ordinal == PREFIX { LONG } else { SHORT };
            let mut sequence = vec![b'A'; len];
            sequence[..4].copy_from_slice(b"ACGT");
            let mut record = FragmentRecord {
                ordinal: ordinal as u64,
                qname: format!("read{ordinal}").into_bytes(),
                r1: RawTemplateRead {
                    sequence,
                    quality: vec![b'I'; len],
                    template_end: 4,
                },
                r2: None,
                physical: Default::default(),
                equal_best_distinct_identity: false,
                search_limited: false,
                mapq: 60,
                sources: vec![AlignedSource {
                    contig_id: 0,
                    orientation: GenomicOrientation::Forward,
                    chemistry: ChemistryComparison::C2T,
                    mapq: 60,
                    tied: false,
                    state_dependent: false,
                    has_shared_coordinates: false,
                    acceptance: Some(BaseAcceptance::Unrivaled),
                    intervals: vec![AlignedInterval {
                        op: AlignedOp::Match { certain: true },
                        length: 4,
                        read_start: [Some(0), None],
                        reference_start: 0,
                    }],
                }],
            };
            record.physical.fragment_length = Some(4);
            writer.push(&record).unwrap();
        }
        let expected = writer.complete().unwrap();
        let spill = SpillDiskTracker::new();
        let mut config = WorkflowOutputConfig {
            root: dir.to_owned(),
            temp_root: dir.to_owned(),
            bam_sort: external_sort_config(dir.join("bam-sort")),
            meth_sort: external_sort_config(dir.join("meth-sort")),
            compression_level: 1,
            output_threads: 1,
            memory_bytes: memory.limit_bytes(),
            outputs: super::super::OutputRequest {
                mbias_report: true,
                ..Default::default()
            },
            save_fragments: false,
        };
        config.bam_sort.run_budget_divisor = 256;
        let products = ResolvedProducts {
            config: &config,
            kinds: [OutputKind::Bam, OutputKind::Coverage]
                .into_iter()
                .collect(),
        };
        let mut reader = ArtifactReader::open(&path, &reference, &memory).unwrap();
        let archive = reader.plan_blocks(1).unwrap();
        let downstream_memory = Capacity::new(memory.limit_bytes() - archive).unwrap();
        let mut downstream = make_consumers(
            &reference,
            &catalog,
            &products,
            BamInput::Archive,
            &downstream_memory,
            &spill,
        )
        .unwrap();

        blocks(&mut reader, &mut downstream).unwrap();
        assert!(spill.high_water_bytes() > 0);
        assert_eq!(reader.finish().unwrap(), expected);
        let n = PREFIX as u64 + 1;
        assert_eq!(expected.fragments, n);
        let mut report = super::super::MappingReport::new(&catalog, expected);
        downstream.read_qc.finish(&mut report).unwrap();
        downstream.fragment_qc.finish(&mut report).unwrap();
        let mut seen = 0;
        report
            .read_qc
            .r1
            .cycles
            .visit(|key, counts| {
                seen += 1;
                assert_eq!(key, seen);
                assert_eq!(counts[0], if key <= SHORT as u64 { n } else { 1 });
                Ok(())
            })
            .unwrap();
        assert_eq!(seen, LONG as u64);
        assert_eq!(report.fragment_mapq[60], n);
        assert_eq!(report.fragment_lengths.histogram.get(&4).unwrap(), Some(n));
        assert_eq!(
            downstream.contigs.finish(None).contigs[0].mapped_fragments,
            n
        );
        let metrics = downstream.meth.unwrap().finish().unwrap();
        assert_eq!(metrics.details.context_calls.cg.methylated, n);
        let mbias = serde_json::to_value(metrics.mbias.unwrap()).unwrap();
        assert_eq!(mbias["pre_exclusion"]["2"]["r1"][0]["c2t_m"], n);
        assert_eq!(mbias["far_end"]["3"]["r1"][0]["c2t_m"], n);
        let bam = downstream
            .bam
            .unwrap()
            .finish_with_threads(1, Default::default())
            .unwrap();
        assert_eq!((bam.records, bam.mapped_records), (n, n));
        let mut reader = noodles_bam::io::reader::Builder
            .build_from_path(bam.path)
            .unwrap();
        reader.read_header().unwrap();
        let names = reader
            .records()
            .map(|row| row.unwrap().name().unwrap().to_string());
        assert!(names.eq((0..n).map(|ordinal| format!("read{ordinal}"))));
    }
}
