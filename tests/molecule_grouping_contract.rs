//! Shared membership, policy-specific physical site evidence, and spill invariance.
use citlali::fragment_record::artifact::{ArtifactMetadata, ArtifactWriter};
use citlali::fragment_record::*;
use citlali::fragment_record::{AnalysisMode, GenomicOrientation, SegmentTransitionKind};
use citlali::input::ReadRole;
use citlali::reference::CanonicalReference;
use citlali::runtime::external_sort::{ExternalSortConfig, SpillDiskTracker};
use citlali::runtime::memory::MemoryBudget;
use citlali::workflow::{export, WorkflowOutputConfig, WorkflowSummary};
use std::collections::BTreeMap;
use std::fs;
use std::io::Read;
use std::path::Path;

use sha2::{Digest, Sha256};

#[path = "support/cli.rs"]
mod cli;
#[path = "support/fragment_record.rs"]
mod fragment_record;
use fragment_record::{mapq_evidence, record};

fn unavailable_keys(summary: &WorkflowSummary) -> u64 {
    let grouping = summary.execution_summary.molecule_summary.as_ref().unwrap();
    let Some(keys) = &grouping.key_counts else {
        assert_eq!(grouping.policy, MoleculeGroupingPolicy::None);
        return summary.mapping_summary.unmapped;
    };
    keys.no_placement
        + keys.equal_best
        + keys.source_unresolved
        + keys.assay_not_enabled
        + keys.endpoint_unresolved
}

fn site_calls(summary: &WorkflowSummary) -> (u64, u64) {
    let contexts = &summary
        .execution_summary
        .methylation_details
        .as_ref()
        .unwrap()
        .context_calls;
    [contexts.cg, contexts.chg, contexts.chh, contexts.unresolved]
        .into_iter()
        .fold((0, 0), |(total, no_call), counts| {
            (
                total + counts.methylated + counts.unmethylated + counts.no_call,
                no_call + counts.no_call,
            )
        })
}

#[test]
fn coordinate_groups_split_chemistry_and_preserve_calls_across_spill_settings() {
    const FAMILY: u64 = 128;
    let temp = tempfile::tempdir().unwrap();
    let fasta = temp.path().join("ref.fa");
    fs::write(&fasta, b">chr1\nCGCGCGCGCGCG\n").unwrap();
    let reference_path = temp.path().join("reference");
    citlali::reference::prepare_reference(&fasta, &reference_path).unwrap();
    let reference = CanonicalReference::open(&reference_path).unwrap();
    let mut entry = LibraryMetadata::new(false, FragmentEndIntervals::default());
    entry.molecule_grouping = MoleculeGroupingPolicy::Coordinate;
    let catalog =
        RunSemanticCatalog::new(reference.reference_id(), AnalysisMode::Meth, entry).unwrap();
    let artifact = temp.path().join("mapping.citlali-fragments");
    let memory = MemoryBudget::new(16 << 20).unwrap();
    let metadata = ArtifactMetadata::new(&catalog, &reference, &memory).unwrap();
    let mut writer = ArtifactWriter::create(&artifact, &metadata, 32 << 10, &memory).unwrap();
    for ordinal in 0..2 * FAMILY {
        let source = if ordinal < FAMILY {
            ChemistryComparison::C2T
        } else {
            ChemistryComparison::G2A
        };
        writer.push(&record(ordinal, source, b"TT", false)).unwrap();
    }
    writer
        .push(&record(2 * FAMILY, ChemistryComparison::C2T, b"AA", false))
        .unwrap();
    writer
        .push(&record(
            2 * FAMILY + 1,
            ChemistryComparison::C2T,
            b"TT",
            true,
        ))
        .unwrap();
    writer.complete().unwrap();
    drop(metadata);
    let mut baseline = None;
    for (label, memory_bytes, run_budget_parts, merge_fan_in) in
        [("memory", 16 << 20, 2, 8), ("spill", 2 << 20, 256, 2)]
    {
        let output = temp.path().join(label);
        let sort = ExternalSortConfig {
            temp_root: output.join("temp"),
            run_budget_divisor: run_budget_parts,
            merge_fan_in,
        };
        let config = WorkflowOutputConfig {
            root: output.clone(),
            temp_root: sort.temp_root.clone(),
            bam_sort: sort.clone(),
            meth_sort: sort,
            compression_level: 6,
            output_threads: 1,
            memory_bytes,
            outputs: Default::default(),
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
        assert!(
            summary
                .execution_summary
                .downstream_memory_budget_high_water_bytes
                <= memory_bytes as u64
        );
        assert_eq!(unavailable_keys(&summary), 1);
        assert_eq!(
            summary
                .execution_summary
                .methylation_confidence_rejected_fragments,
            Some(0)
        );
        assert_eq!(site_calls(&summary).0, 12);
        let molecule = summary.execution_summary.molecule_summary.as_ref().unwrap();
        assert_eq!(molecule.eligible_fragments, 2 * FAMILY + 1);
        assert_eq!(molecule.groups, 2);
        assert_eq!(molecule.duplicates, 2 * FAMILY - 1);
        assert_eq!(
            molecule.class_size_histogram.as_ref().unwrap().get(&FAMILY),
            Some(&1)
        );
        assert_eq!(
            molecule
                .class_size_histogram
                .as_ref()
                .unwrap()
                .get(&(FAMILY + 1)),
            Some(&1)
        );
        let details = summary
            .execution_summary
            .methylation_details
            .as_ref()
            .unwrap();
        assert_eq!(details.context_calls.cg.callable_sites, Some(12));
        assert_eq!(details.context_calls.cg.no_call, 0);
        let mut bam = noodles_bam::io::reader::Builder
            .build_from_path(output.join("alignments.bam"))
            .unwrap();
        bam.read_header().unwrap();
        let membership: BTreeMap<_, _> = bam
            .records()
            .map(|record| {
                let record = record.unwrap();
                let name = String::from_utf8(record.name().unwrap().to_vec()).unwrap();
                (name, record.flags().is_duplicate())
            })
            .collect();
        assert_eq!(membership.len(), (2 * FAMILY + 2) as usize);
        for ordinal in 0..2 * FAMILY + 2 {
            assert_eq!(
                membership[&format!("fragment-{ordinal}")],
                ordinal != 0 && ordinal != FAMILY && ordinal != 2 * FAMILY + 1
            );
        }
        let mut coverage = String::new();
        flate2::read::MultiGzDecoder::new(
            fs::File::open(output.join("methylation.cov.gz")).unwrap(),
        )
        .read_to_string(&mut coverage)
        .unwrap();
        for row in coverage.lines() {
            let fields: Vec<_> = row.split('\t').collect();
            assert_eq!(fields[4], "1");
            assert_eq!(fields[5], "0");
        }
        assert_eq!(coverage.lines().count(), 12);
        let value = (fs::read(output.join("alignments.bam")).unwrap(), coverage);
        if let Some(baseline) = &baseline {
            assert_eq!(&value, baseline);
        } else {
            baseline = Some(value);
        }
    }
}

type ExportedFixture = (
    String,
    BTreeMap<String, bool>,
    citlali::workflow::WorkflowSummary,
);

fn export_fixture(
    records: &[FragmentRecord],
    grouping: MoleculeGroupingPolicy,
    in_memory: bool,
) -> ExportedFixture {
    export_fixture_with_override(records, grouping, None, in_memory)
}

fn export_fixture_with_override(
    records: &[FragmentRecord],
    grouping: MoleculeGroupingPolicy,
    grouping_override: Option<MoleculeGroupingPolicy>,
    in_memory: bool,
) -> ExportedFixture {
    let temp = tempfile::tempdir().unwrap();
    let fasta = temp.path().join("ref.fa");
    fs::write(&fasta, b">chr1\nCGCGCGCGCGCG\n").unwrap();
    let root = temp.path().join("ref");
    citlali::reference::prepare_reference(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let first = &records[0];
    let mut entry = LibraryMetadata::new(first.r2.is_some(), FragmentEndIntervals::default());
    entry.molecule_grouping = grouping;
    let catalog =
        RunSemanticCatalog::new(reference.reference_id(), AnalysisMode::Meth, entry).unwrap();
    let artifact = temp.path().join("mapping.citlali-fragments");
    let memory = MemoryBudget::new(16 << 20).unwrap();
    let metadata = ArtifactMetadata::new(&catalog, &reference, &memory).unwrap();
    let mut writer = ArtifactWriter::create(&artifact, &metadata, 32 << 10, &memory).unwrap();
    for (ordinal, record) in records.iter().enumerate() {
        let mut record = record.clone();
        record.ordinal = ordinal as u64;
        writer.push(&record).unwrap();
    }
    writer.complete().unwrap();
    let output = temp.path().join("export");
    let sort = ExternalSortConfig {
        temp_root: output.join("temp"),
        run_budget_divisor: if in_memory { 2 } else { 256 },
        merge_fan_in: if in_memory { 8 } else { 2 },
    };
    let config = WorkflowOutputConfig {
        root: output.clone(),
        temp_root: sort.temp_root.clone(),
        bam_sort: sort.clone(),
        meth_sort: sort,
        compression_level: 6,
        output_threads: 1,
        outputs: citlali::workflow::command::OutputRequest {
            grouping_override,
            mbias_report: true,
            ..Default::default()
        },
        save_fragments: false,
        memory_bytes: if in_memory { 16 << 20 } else { 2 << 20 },
    };
    let summary = export(
        &artifact,
        &reference,
        &config,
        Default::default(),
        &SpillDiskTracker::new(),
    )
    .unwrap();
    let mut coverage = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(output.join("methylation.cov.gz")).unwrap())
        .read_to_string(&mut coverage)
        .unwrap();
    let mut bam = noodles_bam::io::reader::Builder
        .build_from_path(output.join("alignments.bam"))
        .unwrap();
    bam.read_header().unwrap();
    let membership = bam
        .records()
        .map(|record| {
            let record = record.unwrap();
            let duplicate = record.flags().is_duplicate();
            // A copy always belongs to a resolved group.
            let tag = noodles_sam::alignment::record::data::field::Tag::new(b'Z', b'D');
            let data = record.data();
            assert!(
                !duplicate
                    || matches!(
                        data.get(&tag).unwrap().unwrap(),
                        noodles_sam::alignment::record::data::field::Value::String(state)
                            if state == "resolved_group"
                    )
            );
            (
                String::from_utf8(record.name().unwrap().to_vec()).unwrap(),
                duplicate,
            )
        })
        .collect();
    (coverage, membership, summary)
}

fn coordinate_record(ordinal: u64) -> FragmentRecord {
    record(ordinal, ChemistryComparison::C2T, b"TT", false)
}

fn chimera_record(ordinal: u64, chemistry: ChemistryComparison) -> FragmentRecord {
    chimera_record_with_cuts(ordinal, chemistry, 6, 6)
}

fn chimera_record_with_cuts(
    ordinal: u64,
    chemistry: ChemistryComparison,
    left_end: u64,
    right_start: u64,
) -> FragmentRecord {
    let mut record = record(ordinal, chemistry, b"TT", false);
    record.mapq_evidence = Some(mapq_evidence(7));
    record.r1.sequence = b"CGCCGTCGATCG".to_vec();
    record.r1.quality = vec![b'I'; 12];
    record.r1.template_intervals = vec![RawInterval { start: 0, end: 12 }];
    record.physical.fragment_length = Some(12);
    record.r2 = Some(RawTemplateRead {
        sequence: b"CGATCGACGGCG".to_vec(),
        quality: vec![b'I'; 12],
        template_intervals: vec![RawInterval { start: 0, end: 12 }],
    });
    let mut raw_reference = Vec::new();
    let mut segments = Vec::new();
    let mut components = Vec::new();
    for (component, origin, physical_range) in [(0, 0, 0..left_end), (1, 6, right_start..12)] {
        let reference_range = physical_range.start - origin..physical_range.end - origin;
        let mut columns = Vec::new();
        for physical in physical_range.clone() {
            let coordinate = physical - origin;
            let first = RawObservationKey {
                role: ReadRole::R1,
                raw_offset: physical,
            };
            let second = RawObservationKey {
                role: ReadRole::R2,
                raw_offset: 11 - physical,
            };
            let atom = RawAtom {
                first,
                second: Some(second),
            };
            columns.push((Some(atom), Some(coordinate)));
            for (raw, partner) in [(first, second), (second, first)] {
                raw_reference.push(RawReferenceInvariant {
                    raw,
                    contig_id: Some(component),
                    reference_coordinate: Some(coordinate),
                    orientation: Some(GenomicOrientation::Forward),
                    chemistry: Some(chemistry),
                    same_physical: SamePhysicalInvariant::Paired(partner),
                    primer: false,
                    technical: false,
                });
            }
        }
        segments.push(RepresentativeSegment {
            contig_id: component,
            orientation: GenomicOrientation::Forward,
            reference_range: reference_range.clone(),
            columns,
        });
        components.push(ComponentConfidence {
            assignment: ComponentAssignment {
                chemistry,
                pieces: vec![ComponentAssignmentPiece {
                    shared_reference_range: None,
                    reference_range,
                    raw_intervals: vec![
                        ComponentRawInterval {
                            role: ReadRole::R1,
                            interval: RawInterval {
                                start: physical_range.start,
                                end: physical_range.end,
                            },
                        },
                        ComponentRawInterval {
                            role: ReadRole::R2,
                            interval: RawInterval {
                                start: 12 - physical_range.end,
                                end: 12 - physical_range.start,
                            },
                        },
                    ],
                }],
            },
            evidence: ComponentMapqEvidence {
                placement: mapq_evidence(match component {
                    0 => 60,
                    _ if ordinal % 2 == 0 => 1,
                    _ => 19,
                }),
                preserved_competitors: 0,
                changed_alone_competitors: 1,
                changed_with_others_competitors: 0,
            },
        });
    }
    let mut query_only_insertions = Vec::new();
    for physical in left_end..right_start {
        let first = RawObservationKey {
            role: ReadRole::R1,
            raw_offset: physical,
        };
        let second = RawObservationKey {
            role: ReadRole::R2,
            raw_offset: 11 - physical,
        };
        query_only_insertions.push(RawAtom {
            first,
            second: Some(second),
        });
        for (raw, partner) in [(first, second), (second, first)] {
            raw_reference.push(RawReferenceInvariant {
                raw,
                contig_id: None,
                reference_coordinate: None,
                orientation: None,
                chemistry: None,
                same_physical: SamePhysicalInvariant::Paired(partner),
                primer: false,
                technical: false,
            });
        }
    }
    record.representative = Some(RepresentativeAlignment {
        relation: FragmentRelation::Overlap {
            r2_start_r1_index: 0,
        },
        objective_score: 12,
        query_only_insertions,
        segments,
        transitions: vec![SegmentTransitionKind::ObservedSplit],
    });
    record.all_best = Some(AllBestInvariant {
        raw_reference,
        endpoint_boundaries: [Some(0), Some(6)],
    });
    record.component_confidence = components;
    record
}

#[test]
fn chimera_component_confidence_survives_export_and_shared_molecule_reduction() {
    use citlali::fragment_record::artifact::ArtifactReader;
    use noodles_sam::alignment::record::data::field::Tag;
    let temp = tempfile::tempdir().unwrap();
    let fasta = temp.path().join("ref.fa");
    fs::write(&fasta, b">chr1\nCGCCGTAT\n>chr2\nCGATCG\n").unwrap();
    let root = temp.path().join("ref");
    citlali::reference::prepare_reference(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let records: Vec<_> = [ChemistryComparison::C2T, ChemistryComparison::G2A]
        .into_iter()
        .enumerate()
        .flat_map(|(index, chemistry)| {
            [(6, 6), (6, 7), (8, 8)].into_iter().enumerate().map(
                move |(copy, (left_end, right_start))| {
                    let mut record = chimera_record_with_cuts(
                        (index * 3 + copy) as u64,
                        chemistry,
                        left_end,
                        right_start,
                    );
                    if copy == 1 {
                        // The copy with a wider cut interval wins by Phred.
                        record.r1.quality.fill(b'J');
                    }
                    if copy == 2 {
                        // The outer endpoints still agree, but these bases
                        // now come from the end of chr1.
                        record.r1.sequence[6..8].copy_from_slice(b"AT");
                        record.r2.as_mut().unwrap().sequence[4..6].copy_from_slice(b"AT");
                    }
                    record
                },
            )
        })
        .collect();
    for (label, grouping, memory_bytes, run_budget_parts) in [
        (
            "coordinate",
            MoleculeGroupingPolicy::Coordinate,
            16 << 20,
            2,
        ),
        (
            "coordinate-spill",
            MoleculeGroupingPolicy::Coordinate,
            2 << 20,
            16_384,
        ),
        ("none", MoleculeGroupingPolicy::None, 2 << 20, 16_384),
    ] {
        let mut entry = LibraryMetadata::new(true, FragmentEndIntervals::default());
        entry.molecule_grouping = grouping;
        let catalog =
            RunSemanticCatalog::new(reference.reference_id(), AnalysisMode::Meth, entry).unwrap();
        let artifact = temp.path().join(format!("{label}.citlali-fragments"));
        let memory = MemoryBudget::new(memory_bytes).unwrap();
        let metadata = ArtifactMetadata::new(&catalog, &reference, &memory).unwrap();
        let mut writer = ArtifactWriter::create(&artifact, &metadata, 32 << 10, &memory).unwrap();
        for record in &records {
            writer.push(record).unwrap();
        }
        writer.complete().unwrap();
        let mut reader = ArtifactReader::open(&artifact, &reference, &memory).unwrap();
        for expected in &records {
            let actual = reader.next_record().unwrap().unwrap();
            assert_eq!(&*actual, expected);
        }
        assert!(reader.next_record().unwrap().is_none());
        drop(reader);
        let output = temp.path().join(label);
        let sort = ExternalSortConfig {
            temp_root: output.join("temp"),
            run_budget_divisor: run_budget_parts,
            merge_fan_in: 2,
        };
        let config = WorkflowOutputConfig {
            root: output.clone(),
            temp_root: sort.temp_root.clone(),
            bam_sort: sort.clone(),
            meth_sort: sort,
            compression_level: 6,
            output_threads: 1,
            memory_bytes,
            outputs: Default::default(),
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
        assert_eq!(unavailable_keys(&summary), 0);
        assert_eq!(
            summary
                .execution_summary
                .methylation_confidence_rejected_fragments,
            Some(0)
        );
        let mut coverage = String::new();
        flate2::read::MultiGzDecoder::new(
            fs::File::open(output.join("methylation.cov.gz")).unwrap(),
        )
        .read_to_string(&mut coverage)
        .unwrap();
        let count = if grouping == MoleculeGroupingPolicy::None {
            3
        } else {
            1
        };
        let expected: String = [1, 2, 4, 5]
            .into_iter()
            .map(|coordinate| format!("chr1\t{coordinate}\t{coordinate}\t100.000000\t{count}\t0\n"))
            .collect();
        assert_eq!(
            coverage, expected,
            "{label}: only the confident source counts once per physical cytosine and molecule"
        );
        let mut bam = noodles_bam::io::reader::Builder
            .build_from_path(output.join("alignments.bam"))
            .unwrap();
        bam.read_header().unwrap();
        let mut count_records = 0;
        for alignment in bam.records() {
            let alignment = alignment.unwrap();
            let contig = alignment.reference_sequence_id().unwrap().unwrap();
            let mapq = alignment
                .mapping_quality()
                .map(|quality| quality.get())
                .unwrap_or(255);
            let name = String::from_utf8(alignment.name().unwrap().to_vec()).unwrap();
            let ordinal: u64 = name.strip_prefix("fragment-").unwrap().parse().unwrap();
            assert_eq!(alignment.flags().is_supplementary(), contig == 1);
            assert_eq!(
                mapq,
                if contig == 0 {
                    60
                } else if ordinal % 2 == 0 {
                    1
                } else {
                    19
                }
            );
            assert_eq!(
                alignment.flags().is_duplicate(),
                grouping != MoleculeGroupingPolicy::None && ordinal % 3 != 1
            );
            let data = alignment.data();
            assert!(data.get(&Tag::new(b'Z', b'M')).is_none());
            // Matching outer endpoints group all three copies per chemistry,
            // whatever their junctions are.
            let expected_state: &[u8] = if grouping == MoleculeGroupingPolicy::None {
                b"unresolved"
            } else {
                b"resolved_group"
            };
            assert!(matches!(
                data.get(&Tag::new(b'Z', b'D')).unwrap().unwrap(),
                noodles_sam::alignment::record::data::field::Value::String(value)
                    if value == expected_state
            ));
            let zk = data.get(&Tag::new(b'Z', b'K')).unwrap().unwrap();
            assert!(
                matches!(zk, noodles_sam::alignment::record::data::field::Value::String(value) if value == format!("component={contig}").as_bytes())
            );
            let sa = data.get(&Tag::OTHER_ALIGNMENTS).unwrap().unwrap();
            let noodles_sam::alignment::record::data::field::Value::String(sa) = sa else {
                panic!("SA must be a string")
            };
            let fields: Vec<_> = std::str::from_utf8(sa)
                .unwrap()
                .trim_end_matches(';')
                .split(',')
                .collect();
            assert_eq!(fields[0], if contig == 0 { "chr2" } else { "chr1" });
            assert_eq!(
                fields[1].parse::<u64>().unwrap(),
                if contig == 0 { ordinal % 3 + 1 } else { 1 }
            );
            assert_eq!(
                fields[4].parse::<u8>().unwrap(),
                if contig == 1 {
                    60
                } else if ordinal % 2 == 0 {
                    1
                } else {
                    19
                }
            );
            count_records += 1;
        }
        assert_eq!(count_records, 24);
    }
}

#[test]
fn paired_dna_and_wgbs_share_duplication_and_exclude_only_terminal_methylation_calls() {
    let temp = tempfile::tempdir().unwrap();
    let fasta = temp.path().join("ref.fa");
    fs::write(&fasta, b">chr1\nCGCCGT\n>chr2\nCGATCG\n").unwrap();
    let root = temp.path().join("ref");
    citlali::reference::prepare_reference(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    for (name, mode, chemistry) in [
        ("dna", AnalysisMode::Dna, ChemistryComparison::Dna),
        ("meth", AnalysisMode::Meth, ChemistryComparison::C2T),
    ] {
        let mut entry = LibraryMetadata::new(true, FragmentEndIntervals::default());
        entry.molecule_grouping = MoleculeGroupingPolicy::Coordinate;
        entry.end_intervals = FragmentEndIntervals {
            trim: EndLengths([1; 2]),
            ignore: EndLengths([1; 2]),
            trim_3p: EndLengths([1; 2]),
            ignore_3p: EndLengths([1; 2]),
            end_3p: citlali::fragment_record::End3p::Fragment,
        };
        let catalog = RunSemanticCatalog::new(reference.reference_id(), mode, entry).unwrap();
        let artifact = temp.path().join(format!("{name}.citlali-fragments"));
        let memory = MemoryBudget::new(16 << 20).unwrap();
        let metadata = ArtifactMetadata::new(&catalog, &reference, &memory).unwrap();
        let mut writer = ArtifactWriter::create(&artifact, &metadata, 32 << 10, &memory).unwrap();
        for ordinal in 0..2 {
            let mut record = chimera_record(ordinal, chemistry);
            record.component_confidence[1].evidence.placement = mapq_evidence(60);
            if mode == AnalysisMode::Meth {
                record.r1.sequence[6] = b'T';
                record.r2.as_mut().unwrap().sequence[5] = b'A';
            }
            writer.push(&record).unwrap();
        }
        writer.complete().unwrap();
        let mut prior = None;
        let mut prior_mbias = None;
        for (label, memory_bytes, run_budget_parts) in
            [("memory", 16 << 20, 2), ("spill", 2 << 20, 16_384)]
        {
            let root = temp.path().join(format!("{name}-{label}"));
            let sort = ExternalSortConfig {
                temp_root: root.join("tmp"),
                run_budget_divisor: run_budget_parts,
                merge_fan_in: 2,
            };
            let config = WorkflowOutputConfig {
                temp_root: sort.temp_root.clone(),
                root: root.clone(),
                bam_sort: sort.clone(),
                meth_sort: sort,
                memory_bytes,
                compression_level: 6,
                output_threads: 1,
                outputs: citlali::workflow::command::OutputRequest {
                    emit: (mode == AnalysisMode::Meth).then(|| {
                        use citlali::workflow::command::OutputKind::*;
                        [Bam, Coverage, Pat, CxReport].into_iter().collect()
                    }),
                    mbias_report: mode == AnalysisMode::Meth,
                    ..Default::default()
                },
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
            assert_eq!(
                summary
                    .execution_summary
                    .molecule_summary
                    .unwrap()
                    .duplicates,
                1
            );
            if mode == AnalysisMode::Meth {
                let pat = summary.execution_summary.pat.as_ref().unwrap();
                assert_eq!(
                    pat.molecules, 0,
                    "a split-source fragment does not define one PAT"
                );
                assert!(pat.path.is_file());
                assert!(pat.index_path.is_file());
            }
            let bam = root.join("alignments.bam");
            let mut reader = noodles_bam::io::reader::Builder
                .build_from_path(&bam)
                .unwrap();
            let header = reader.read_header().unwrap();
            let rows = reader.records().collect::<Result<Vec<_>, _>>().unwrap();
            assert_eq!(rows.len(), 8);
            for row in rows {
                assert_eq!(
                    row.flags().is_duplicate(),
                    row.name().unwrap() == b"fragment-1"
                );
                assert_eq!(
                    row.flags().is_supplementary(),
                    row.reference_sequence_id().unwrap().unwrap() == 1
                );
            }
            let mut indexed = noodles_bam::io::indexed_reader::Builder::default()
                .build_from_path(bam)
                .unwrap();
            let hits = indexed
                .query(&header, &"chr2:1-2".parse().unwrap())
                .unwrap()
                .records()
                .collect::<Result<Vec<_>, _>>()
                .unwrap();
            assert_eq!(hits.len(), 4);
            assert!(hits
                .iter()
                .all(|row| row.reference_sequence_id().unwrap().unwrap() == 1));
            let mut files = vec!["alignments.bam", "alignments.bam.bai"];
            if mode == AnalysisMode::Meth {
                assert!(summary.execution_summary.cx_report.as_ref().unwrap().sites > 0);
                if label == "spill" {
                    assert!(
                        summary
                            .execution_summary
                            .reported_sort_spill_high_water_bytes
                            .unwrap()
                            > 0
                    );
                }
                files.push("methylation.CX_report.txt.gz");
                let mbias = serde_json::to_value(summary.execution_summary.mbias.as_ref().unwrap())
                    .unwrap();
                assert!(!mbias["pre_exclusion"].as_object().unwrap().is_empty());
                if let Some(prior) = &prior_mbias {
                    assert_eq!(&mbias, prior);
                } else {
                    prior_mbias = Some(mbias);
                }
                let mut decoded = String::new();
                flate2::read::MultiGzDecoder::new(
                    fs::File::open(root.join("methylation.cov.gz")).unwrap(),
                )
                .read_to_string(&mut decoded)
                .unwrap();
                assert_eq!(
                    decoded,
                    "chr1\t4\t4\t100.000000\t1\t0\nchr2\t1\t1\t0.000000\t0\t1\n"
                );
                files.push("methylation.cov.gz");
            } else {
                assert!(summary.execution_summary.coverage.is_none());
                assert!(!root.join("methylation.cov.gz").exists());
            }
            let bytes: Vec<_> = files
                .into_iter()
                .map(|file| fs::read(root.join(file)).unwrap())
                .collect();
            if let Some(prior) = &prior {
                assert_eq!(&bytes, prior);
            } else {
                prior = Some(bytes);
            }
        }
    }
}

#[test]
fn coordinate_uses_ranked_representative_while_none_keeps_individual_fragments() {
    for size in [2, 128] {
        let mut records: Vec<_> = (2..2 + size).map(coordinate_record).collect();
        // Each copy has only Q5 evidence at the first cytosine. PCR copies
        // cannot raise its confidence; Q40 at the other sites remains callable.
        for record in &mut records {
            record.r1.quality[2] = b'&';
        }
        let (coverage, membership, summary) =
            export_fixture(&records, MoleculeGroupingPolicy::Coordinate, false);
        assert_eq!(coverage, "chr1\t3\t3\t100.000000\t1\t0\nchr1\t5\t5\t100.000000\t1\t0\nchr1\t7\t7\t100.000000\t1\t0\nchr1\t9\t9\t100.000000\t1\t0\nchr1\t11\t11\t100.000000\t1\t0\n");
        assert_eq!(site_calls(&summary), (6, 1));
        assert!(!membership["fragment-2"]);
        assert_eq!(
            membership.values().filter(|&&duplicate| duplicate).count(),
            size as usize - 1
        );
        if size == 128 {
            let (memory_coverage, memory_membership, _) =
                export_fixture(&records, MoleculeGroupingPolicy::Coordinate, true);
            assert_eq!(coverage, memory_coverage);
            assert_eq!(membership, memory_membership);
        }
        let (none, membership, summary) =
            export_fixture(&records, MoleculeGroupingPolicy::None, false);
        assert!(!none.lines().any(|row| row.starts_with("chr1\t1\t")));
        assert!(none
            .lines()
            .all(|row| row.split('\t').nth(4).unwrap() == size.to_string()));
        assert!(membership.values().all(|&duplicate| !duplicate));
        assert_eq!(site_calls(&summary).0, 6 * size);
        assert_eq!(unavailable_keys(&summary), 0);
    }

    let mut winner = coordinate_record(2);
    winner.r1.sequence[2] = b'T';
    let duplicate = coordinate_record(3);
    let (coverage, _, _) = export_fixture(
        &[winner, duplicate],
        MoleculeGroupingPolicy::Coordinate,
        false,
    );
    assert!(
        coverage.starts_with("chr1\t1\t1\t0.000000\t0\t1\n"),
        "ordinal tie selects U, without duplicate M evidence"
    );

    let mut winner = coordinate_record(2);
    winner.all_best.as_mut().unwrap().raw_reference[2].reference_coordinate = None;
    let duplicate = coordinate_record(3);
    let (coverage, membership, _) = export_fixture(
        &[winner, duplicate],
        MoleculeGroupingPolicy::Coordinate,
        false,
    );
    assert_eq!(coverage.lines().count(), 5);
    assert!(!coverage.lines().any(|row| row.starts_with("chr1\t3\t")));
    assert!(!membership["fragment-2"] && membership["fragment-3"]);
}

#[test]
fn withheld_sites_keep_the_key_and_fully_tied_sources_have_none() {
    let mut masked = coordinate_record(2);
    let common = masked.all_best.as_mut().unwrap();
    common.endpoint_boundaries[0] = None;
    common.raw_reference[0].chemistry = None;
    let copy = coordinate_record(4);
    let mut equal_best = coordinate_record(3);
    equal_best.equal_best_distinct_identity = true;
    equal_best.mapq_evidence = Some(mapq_evidence(0));
    equal_best.component_confidence[0].evidence.placement = mapq_evidence(0);
    let records = [masked, copy, equal_best];
    let (coverage, membership, summary) =
        export_fixture(&records, MoleculeGroupingPolicy::Coordinate, false);
    // The masked representative supplies every site but its first.
    assert_eq!(coverage.lines().count(), 5);
    assert!(coverage
        .lines()
        .all(|row| row.split('\t').nth(4) == Some("1")));
    assert!(membership["fragment-4"]);
    assert_eq!(membership.values().filter(|&&dup| dup).count(), 1);
    assert_eq!(unavailable_keys(&summary), 1);
    assert_eq!(
        summary
            .execution_summary
            .methylation_confidence_rejected_fragments,
        Some(0)
    );
    let (coverage, membership, summary) =
        export_fixture(&records, MoleculeGroupingPolicy::None, false);
    assert_eq!(coverage.lines().count(), 6);
    assert!(coverage.starts_with("chr1\t1\t1\t100.000000\t1\t0\n"));
    assert!(coverage
        .lines()
        .skip(1)
        .all(|row| row.split('\t').nth(4) == Some("2")));
    assert!(membership.values().all(|&duplicate| !duplicate));
    // The fully tied fragment still supplies no calls. It is processed as an
    // individual group, not discarded for lack of a grouping key.
    assert_eq!(unavailable_keys(&summary), 0);
    let execution = summary.execution_summary;
    assert_eq!(execution.methylation_confidence_rejected_fragments, Some(1));
    let grouping = execution.molecule_summary.unwrap();
    assert_eq!(grouping.eligible_fragments, 3);
    assert_eq!(grouping.groups, 3);
}

#[test]
fn canonical_cytosine_rows_ignore_fragment_direction_and_keep_complementary_cpg_separate() {
    let forward = coordinate_record(2);
    let mut reverse = coordinate_record(3);
    for raw in &mut reverse.all_best.as_mut().unwrap().raw_reference {
        raw.orientation = Some(GenomicOrientation::Reverse);
        raw.reference_coordinate = Some(13 - raw.raw.raw_offset);
    }
    reverse.all_best.as_mut().unwrap().endpoint_boundaries[0] = Some(12);
    let segment = &mut reverse.representative.as_mut().unwrap().segments[0];
    segment.orientation = GenomicOrientation::Reverse;
    for (atom, coordinate) in &mut segment.columns {
        atom.as_mut().unwrap().first.raw_offset = 13 - coordinate.unwrap();
    }
    let mut opposite = coordinate_record(4);
    for raw in &mut opposite.all_best.as_mut().unwrap().raw_reference {
        raw.chemistry = Some(ChemistryComparison::G2A);
    }
    opposite.component_confidence[0].assignment.chemistry = ChemistryComparison::G2A;
    let (coverage, membership, _) = export_fixture(
        &[forward, reverse, opposite],
        MoleculeGroupingPolicy::Coordinate,
        false,
    );
    let expected: String = (1..=12)
        .map(|coordinate| {
            format!(
                "chr1\t{coordinate}\t{coordinate}\t100.000000\t{}\t0\n",
                if coordinate % 2 == 1 { 2 } else { 1 }
            )
        })
        .collect();
    assert_eq!(coverage, expected);
    assert!(membership.values().all(|&duplicate| !duplicate));
}

fn overlapping_record(ordinal: u64) -> FragmentRecord {
    let mut paired = coordinate_record(ordinal);
    paired.physical.resolution = PhysicalResolution::DirectOverlap;
    paired.physical.fragment_length = Some(14);
    paired.physical.same_physical_observations = 12;
    paired.r2 = Some(RawTemplateRead {
        sequence: b"CGCGCGCGCGCG".to_vec(),
        quality: vec![b'I'; 12],
        template_intervals: vec![RawInterval { start: 0, end: 12 }],
    });
    paired.component_confidence[0].assignment.pieces[0]
        .raw_intervals
        .push(ComponentRawInterval {
            role: ReadRole::R2,
            interval: RawInterval { start: 0, end: 12 },
        });
    let common = paired.all_best.as_mut().unwrap();
    let mut mate = Vec::new();
    for raw in &mut common.raw_reference {
        let partner = RawObservationKey {
            role: ReadRole::R2,
            raw_offset: 13 - raw.raw.raw_offset,
        };
        raw.same_physical = SamePhysicalInvariant::Paired(partner);
        let mut second = raw.clone();
        second.raw = partner;
        second.same_physical = SamePhysicalInvariant::Paired(raw.raw);
        mate.push(second);
    }
    common.raw_reference.extend(mate);
    common.raw_reference.sort_by_key(|raw| raw.raw);
    common.endpoint_boundaries[1] = Some(12);
    let representative = paired.representative.as_mut().unwrap();
    representative.relation = FragmentRelation::Overlap {
        r2_start_r1_index: 2,
    };
    for (atom, _) in &mut representative.segments[0].columns {
        let atom = atom.as_mut().unwrap();
        atom.second = Some(RawObservationKey {
            role: ReadRole::R2,
            raw_offset: 13 - atom.first.raw_offset,
        });
    }
    paired
}

#[test]
fn mate_overlap_is_joint_physical_evidence() {
    let mut paired = overlapping_record(2);
    paired.r1.quality.fill(b'&');
    paired.r2.as_mut().unwrap().quality.fill(b'&');
    for policy in [
        MoleculeGroupingPolicy::Coordinate,
        MoleculeGroupingPolicy::None,
    ] {
        let (coverage, _, summary) = export_fixture(&[paired.clone()], policy, false);
        assert_eq!(
            coverage.lines().count(),
            6,
            "joint Q5 mates exceed odds once per site"
        );
        assert!(coverage
            .lines()
            .all(|row| row.split('\t').nth(4) == Some("1")));
        assert_eq!(site_calls(&summary).0, 6);
    }
}

/// Leaves no aligned base of `role`, but keeps the saved physical facts.
fn unplace_mate(record: &mut FragmentRecord, role: ReadRole) {
    let common = record.all_best.as_mut().unwrap();
    common.endpoint_boundaries[role.index()] = None;
    common.raw_reference.retain(|raw| raw.raw.role != role);
    for raw in &mut common.raw_reference {
        raw.same_physical = SamePhysicalInvariant::Single;
    }
    let segments = &mut record.representative.as_mut().unwrap().segments;
    for (atom, _) in segments.iter_mut().flat_map(|s| &mut s.columns) {
        *atom = atom
            .and_then(|atom| atom.observations().find(|raw| raw.role != role))
            .map(|first| RawAtom {
                first,
                second: None,
            });
    }
    for component in &mut record.component_confidence {
        for piece in &mut component.assignment.pieces {
            piece.raw_intervals.retain(|raw| raw.role != role);
        }
    }
}

#[test]
fn cli_fragment_length_methylation_partitions_coverage_with_either_grouping_policy() {
    const TABLE: &str = "methylation.fragment-length.tsv";
    const COVERAGE: &str = "methylation.cov.gz";
    let temp = tempfile::tempdir().unwrap();
    let fasta = temp.path().join("ref.fa");
    fs::write(
        &fasta,
        b">chr1\nCGCGCGCGCGCG\n>chr2\nCGCGCGCGCGCG\n>chr3\nCGCGCGCGCGCG\n",
    )
    .unwrap();
    let root = temp.path().join("ref");
    citlali::reference::prepare_reference(&fasta, &root).unwrap();
    let reference = CanonicalReference::open(&root).unwrap();
    let artifact = temp.path().join("mapping.citlali-fragments");
    let mut entry = LibraryMetadata::new(true, FragmentEndIntervals::default());
    entry.molecule_grouping = MoleculeGroupingPolicy::Coordinate;
    let catalog =
        RunSemanticCatalog::new(reference.reference_id(), AnalysisMode::Meth, entry).unwrap();
    let memory = MemoryBudget::new(16 << 20).unwrap();
    let metadata = ArtifactMetadata::new(&catalog, &reference, &memory).unwrap();
    let mut writer = ArtifactWriter::create(&artifact, &metadata, 32 << 10, &memory).unwrap();
    for (ordinal, contig) in [(0, 0), (1, 0), (2, 1), (3, 2)] {
        // Use the ordinary 12-base overlap fixture, with contiguous archived ordinals.
        let mut record = overlapping_record(ordinal + 2);
        record.ordinal = ordinal;
        record.representative.as_mut().unwrap().segments[0].contig_id = contig;
        for raw in &mut record.all_best.as_mut().unwrap().raw_reference {
            raw.contig_id = Some(contig);
        }
        match contig {
            0 => {
                // Two copies of one known-length group, each with five M and one U.
                record.r1.sequence[2] = b'T';
                record.r2.as_mut().unwrap().sequence[11] = b'A';
            }
            1 => record.physical.fragment_length = None,
            // Only R1 is placed, but an adapter still gives the length.
            2 => unplace_mate(&mut record, ReadRole::R2),
            _ => unreachable!(),
        }
        writer.push(&record).unwrap();
    }
    writer.complete().unwrap();

    for (policy, known, total) in [
        ("--dedup", "<100\t2\t11\t1\t0.916667", [17, 1]),
        ("--no-dedup", "<100\t3\t16\t2\t0.888889", [22, 2]),
    ] {
        let export_to = |output: &Path, emit| {
            cli::assert_success(&cli::command(&[
                "export",
                "-r",
                root.to_str().unwrap(),
                artifact.to_str().unwrap(),
                "-o",
                output.to_str().unwrap(),
                "--mem",
                "16MiB",
                "-t",
                "1",
                policy,
                "-e",
                emit,
            ]));
        };
        let base = temp.path().join(format!("{policy}-base"));
        let both = temp.path().join(format!("{policy}-both"));
        let alone = temp.path().join(format!("{policy}-alone"));
        export_to(&base, "coverage");
        export_to(&both, "coverage,fragment-length-methylation");
        export_to(&alone, "fragment-length-methylation");

        assert!(!base.join(TABLE).exists());
        assert!(!alone.join(COVERAGE).exists());
        let tsv = fs::read_to_string(both.join(TABLE)).unwrap();
        assert_eq!(tsv, fs::read_to_string(alone.join(TABLE)).unwrap());
        assert_eq!(
            tsv,
            [
                "fragment_length_bin\tcontributing_complete_groups\tmethylated_cpg_calls\tunmethylated_cpg_calls\tmethylated_fraction",
                known,
                "100-149\t0\t0\t0\t.",
                "150-299\t0\t0\t0\t.",
                ">=300\t0\t0\t0\t.",
                "unknown_length\t1\t6\t0\t1.000000",
                "",
            ]
            .join("\n"),
            "{policy}",
        );

        let expected_digest: String = Sha256::digest(tsv.as_bytes())
            .iter()
            .map(|byte| format!("{byte:02x}"))
            .collect();
        for (output, selected) in [(&base, false), (&both, true), (&alone, true)] {
            let json: serde_json::Value =
                serde_json::from_slice(&fs::read(output.join("citlali.json")).unwrap()).unwrap();
            let file = json["execution_summary"].get("fragment_length_methylation");
            let html = fs::read_to_string(output.join("citlali.html")).unwrap();
            let link = format!("<a href=\"{TABLE}\"><code>{TABLE}</code></a>");
            let checksum = format!("<code>{TABLE}</code></th><td><code>{expected_digest}</code>");
            if selected {
                assert_eq!(
                    file.unwrap(),
                    &serde_json::json!({"path": output.join(TABLE), "sha256": expected_digest}),
                );
                assert!(html.contains(&link), "Files link missing");
                assert!(
                    html.split_once("<summary>Checksums</summary>")
                        .unwrap()
                        .1
                        .contains(&checksum),
                    "Checksums row missing",
                );
            } else {
                assert!(file.is_none());
                assert!(!html.contains(TABLE));
            }
        }

        let coverage = fs::read(base.join(COVERAGE)).unwrap();
        assert_eq!(fs::read(both.join(COVERAGE)).unwrap(), coverage);
        let mut decoded = String::new();
        flate2::read::MultiGzDecoder::new(coverage.as_slice())
            .read_to_string(&mut decoded)
            .unwrap();
        let sum_counts = |lines: std::str::Lines<'_>, first_column| {
            lines.fold([0_u64, 0_u64], |[m, u], line| {
                let mut counts = line.split('\t').skip(first_column);
                let a = counts.next().unwrap().parse::<u64>().unwrap();
                let b = counts.next().unwrap().parse::<u64>().unwrap();
                [m + a, u + b]
            })
        };
        let mut data_rows = tsv.lines();
        data_rows.next().unwrap();
        assert_eq!(sum_counts(data_rows, 2), total);
        assert_eq!(sum_counts(decoded.lines(), 4), total);
    }
}

fn named(mut record: FragmentRecord, name: &str) -> FragmentRecord {
    record.qname = name.as_bytes().to_vec();
    record
}

fn only_mate(role: ReadRole, name: &str) -> FragmentRecord {
    let mut record = named(overlapping_record(2), name);
    let other = match role {
        ReadRole::R1 => ReadRole::R2,
        ReadRole::R2 => ReadRole::R1,
    };
    unplace_mate(&mut record, other);
    record
}

fn duplicates(membership: &BTreeMap<String, bool>) -> Vec<&str> {
    let copies = membership.iter().filter(|&(_, &duplicate)| duplicate);
    copies.map(|(name, _)| name.as_str()).collect()
}

#[test]
fn a_pair_represents_the_copies_with_only_one_placed_mate() {
    let mut pair = named(overlapping_record(3), "pair");
    pair.r1.sequence[2] = b'T';
    pair.r2.as_mut().unwrap().sequence[11] = b'A';
    let mut pair_copy = named(pair.clone(), "pair-copy");
    pair_copy.r1.quality.fill(b'H');
    let (baseline, _, _) = export_fixture(
        &[pair.clone(), pair_copy.clone()],
        MoleculeGroupingPolicy::Coordinate,
        true,
    );
    assert!(baseline.starts_with("chr1\t1\t1\t0.000000\t0\t1\n"));
    for role in ReadRole::ALL {
        let alone = only_mate(role, "alone");
        let (coverage, membership, summary) =
            export_fixture(&[alone.clone()], MoleculeGroupingPolicy::Coordinate, false);
        assert_eq!(coverage.lines().count(), 6);
        assert!(duplicates(&membership).is_empty());
        assert_eq!(unavailable_keys(&summary), 0);

        let mut better = named(alone.clone(), "better");
        better.r1.quality.fill(b'~');
        better.r2.as_mut().unwrap().quality.fill(b'~');
        // Neither the input order nor a better quality lets it replace a pair.
        let records = [better, pair.clone(), alone, pair_copy.clone()];
        for (in_memory, saved, override_policy) in [
            (false, MoleculeGroupingPolicy::Coordinate, None),
            (true, MoleculeGroupingPolicy::Coordinate, None),
            (
                false,
                MoleculeGroupingPolicy::None,
                Some(MoleculeGroupingPolicy::Coordinate),
            ),
        ] {
            let (coverage, membership, summary) =
                export_fixture_with_override(&records, saved, override_policy, in_memory);
            assert_eq!(coverage, baseline, "{role:?}");
            assert_eq!(duplicates(&membership), ["alone", "better", "pair-copy"]);
            assert_eq!(unavailable_keys(&summary), 0);
            let groups = summary.execution_summary.molecule_summary.unwrap();
            assert_eq!(
                (groups.eligible_fragments, groups.groups, groups.duplicates),
                (4, 1, 3)
            );
            assert_eq!(
                groups.class_size_histogram,
                Some(BTreeMap::from([(2, 1)])),
                "a copy without its mate belongs to no particular pair"
            );
        }
    }
}

#[test]
fn the_best_copy_with_one_placed_mate_keeps_all_its_calls() {
    let best = only_mate(ReadRole::R1, "best");
    let (expected, _, _) =
        export_fixture(&[best.clone()], MoleculeGroupingPolicy::Coordinate, true);
    assert_eq!(expected.lines().count(), 6);
    let edited = |name, edit: &dyn Fn(&mut FragmentRecord)| {
        let mut copy = only_mate(ReadRole::R1, name);
        copy.r1.quality[13] = b'H';
        edit(&mut copy);
        copy
    };
    // None of these can veto a call or cancel the group.
    let copies = [
        edited("other-base", &|copy| copy.r1.sequence[2] = b'A'),
        edited("no-base", &|copy| copy.r1.sequence[4] = b'N'),
        edited("opposite", &|copy| copy.r1.sequence[6] = b'T'),
        edited("q2-opposite", &|copy| {
            copy.r1.sequence[8] = b'T';
            copy.r1.quality[8] = b'#';
        }),
        edited("q0", &|copy| copy.r1.quality.fill(b'!')),
        edited("length", &|copy| copy.physical.fragment_length = None),
        edited("fewer-sites", &|copy| {
            copy.all_best.as_mut().unwrap().raw_reference.truncate(4);
        }),
    ];
    let records: Vec<_> = copies.into_iter().chain([best]).collect();
    for in_memory in [true, false] {
        let (coverage, membership, summary) =
            export_fixture(&records, MoleculeGroupingPolicy::Coordinate, in_memory);
        assert_eq!(coverage, expected);
        assert!(!membership["best"]);
        assert_eq!(duplicates(&membership).len(), 7);
        let groups = summary.execution_summary.molecule_summary.unwrap();
        assert_eq!(groups.class_size_histogram, Some(BTreeMap::from([(8, 1)])));
    }

    let mut low_confidence = only_mate(ReadRole::R1, "low-confidence");
    low_confidence.mapq_evidence = Some(mapq_evidence(19));
    low_confidence.component_confidence[0].evidence.placement = mapq_evidence(19);
    let (coverage, _, summary) =
        export_fixture(&[low_confidence], MoleculeGroupingPolicy::Coordinate, false);
    assert!(coverage.is_empty());
    assert_eq!(
        summary
            .execution_summary
            .methylation_confidence_rejected_fragments,
        Some(1)
    );
}

#[test]
fn a_competitor_that_keeps_the_only_source_does_not_withhold_its_calls() {
    // The competitor adds a source for a clipped tail, for example.
    let mut record = coordinate_record(0);
    record.mapq_evidence = Some(mapq_evidence(7));
    let (coverage, _, summary) = export_fixture(&[record], MoleculeGroupingPolicy::None, true);
    assert_eq!(coverage.lines().count(), 6);
    assert_eq!(
        summary
            .execution_summary
            .methylation_confidence_rejected_fragments,
        Some(0)
    );
}

#[test]
fn only_the_placed_mate_ranks_copies_with_one_placed_mate() {
    let copy = |role, name, placed, unplaced| {
        let mut record = only_mate(role, name);
        let mate = &mut record.r2.as_mut().unwrap().quality;
        let [placed_mate, unplaced_mate] = match role {
            ReadRole::R1 => [&mut record.r1.quality, mate],
            ReadRole::R2 => [mate, &mut record.r1.quality],
        };
        placed_mate.fill(placed);
        unplaced_mate.fill(unplaced);
        record
    };
    for role in ReadRole::ALL {
        // Q8 supports no call. Its unplaced Q93 mate must not make up for it.
        let records = [
            copy(role, "poor", b')', b'~'),
            copy(role, "good", b'I', b'#'),
        ];
        for in_memory in [true, false] {
            let (coverage, membership, _) =
                export_fixture(&records, MoleculeGroupingPolicy::Coordinate, in_memory);
            assert_eq!(duplicates(&membership), ["poor"], "{role:?}");
            assert_eq!(coverage.lines().count(), 6);
        }
    }
}

#[test]
fn a_copy_with_a_confident_source_represents_the_group_before_base_quality() {
    let copy = |name, mapq, quality| {
        let mut record = named(coordinate_record(0), name);
        record.component_confidence[0].evidence.placement = mapq_evidence(mapq);
        record.r1.quality.fill(quality);
        record
    };
    for (records, representative, calls) in [
        ([("a", 14, b'I'), ("b", 38, b'5')], "b", 6),
        ([("a", 19, b'I'), ("b", 20, b'5')], "b", 6),
        // Only the threshold counts, not the MAPQ itself.
        ([("a", 38, b'5'), ("b", 21, b'I')], "b", 6),
        ([("a", 21, b'I'), ("b", 38, b'I')], "a", 6),
        ([("a", 14, b'5'), ("b", 3, b'I')], "b", 0),
        ([("a", 3, b'I'), ("b", 14, b'I')], "a", 0),
    ] {
        let records = records.map(|(name, mapq, quality)| copy(name, mapq, quality));
        for in_memory in [true, false] {
            let (coverage, membership, _) =
                export_fixture(&records, MoleculeGroupingPolicy::Coordinate, in_memory);
            assert!(!membership[representative]);
            assert_eq!(duplicates(&membership).len(), 1);
            assert_eq!(coverage.lines().count(), calls);
        }
    }
}

#[test]
fn one_confident_source_of_a_tied_split_copy_is_enough() {
    let copy = |name, mapq, quality| {
        let mut record = repeat_start(name, 4);
        record.component_confidence[1].evidence.placement = mapq_evidence(mapq);
        record.r1.quality.fill(quality);
        record
    };
    let records = [copy("weak", 19, b'I'), copy("confident", 20, b'5')];
    let (coverage, membership, _) =
        export_fixture(&records, MoleculeGroupingPolicy::Coordinate, false);
    assert_eq!(duplicates(&membership), ["weak"]);
    assert_eq!(coverage.lines().count(), 2);
}

/// A read that starts in a tied repeat and continues at `unique`.
fn repeat_start(name: &str, unique: u64) -> FragmentRecord {
    let mut record = named(coordinate_record(2), name);
    record.equal_best_distinct_identity = true;
    record.mapq_evidence = Some(mapq_evidence(0));
    let common = &mut record.all_best.as_mut().unwrap().raw_reference;
    common.truncate(8);
    let placement = record.representative.as_mut().unwrap();
    placement.transitions = vec![SegmentTransitionKind::ObservedSplit];
    let whole = placement.segments.pop().unwrap();
    let component = record.component_confidence.pop().unwrap();
    for (raw, start, mapq) in [(0..4, 0, 0), (4..8, unique, 60)] {
        let mut columns = whole.columns[raw.start..raw.end].to_vec();
        for (index, (_, coordinate)) in columns.iter_mut().enumerate() {
            *coordinate = Some(start + index as u64);
            common[raw.start + index].reference_coordinate = *coordinate;
        }
        placement.segments.push(RepresentativeSegment {
            reference_range: start..start + 4,
            columns,
            ..whole.clone()
        });
        let mut component = component.clone();
        component.evidence.placement = mapq_evidence(mapq);
        let piece = &mut component.assignment.pieces[0];
        piece.reference_range = start..start + 4;
        piece.raw_intervals[0].interval = RawInterval {
            start: raw.start as u64 + 2,
            end: raw.end as u64 + 2,
        };
        // No placement moves the unique source.
        piece.shared_reference_range = (start != 0).then_some(start..start + 4);
        record.component_confidence.push(component);
    }
    record
}

#[test]
fn molecules_that_share_only_a_tied_repeat_keep_their_calls() {
    let single = |record: FragmentRecord| record;
    let one_mate = |mut record: FragmentRecord| {
        record.r2 = Some(record.r1.clone());
        record
    };
    let shapes: [fn(FragmentRecord) -> FragmentRecord; 2] = [single, one_mate];
    for shape in shapes {
        let records = [("a", 4), ("a-copy", 4), ("b", 8), ("b-copy", 8)]
            .map(|(name, unique)| shape(repeat_start(name, unique)));
        for in_memory in [true, false] {
            let (coverage, membership, _) =
                export_fixture(&records, MoleculeGroupingPolicy::Coordinate, in_memory);
            assert_eq!(duplicates(&membership), ["a-copy", "b-copy"]);
            // One call per CpG of the unique sequence, none in the repeat.
            let sites: Vec<_> = coverage
                .lines()
                .map(|row| {
                    let fields: Vec<_> = row.split('\t').collect();
                    (fields[1], fields[4], fields[5])
                })
                .collect();
            assert_eq!(sites, ["5", "7", "9", "11"].map(|site| (site, "1", "0")));
        }
    }
}

#[test]
fn bam_and_methylation_choose_the_same_representatives() {
    // Copies that lost different mates share no end, so both represent a
    // molecule until a pair connects them.
    let lone = [
        only_mate(ReadRole::R1, "r1-a"),
        only_mate(ReadRole::R2, "r2-a"),
        only_mate(ReadRole::R1, "r1-b"),
        only_mate(ReadRole::R2, "r2-b"),
    ];
    let with_pair: Vec<_> = lone
        .iter()
        .cloned()
        .chain([overlapping_record(3)])
        .collect();
    for (records, kept) in [(&lone[..], 2), (&with_pair[..], 1)] {
        for in_memory in [true, false] {
            let (coverage, membership, _) =
                export_fixture(records, MoleculeGroupingPolicy::Coordinate, in_memory);
            assert_eq!(membership.len() - duplicates(&membership).len(), kept);
            assert_eq!(coverage.lines().count(), 6);
            // Every representative adds one call to each site, and no copy does.
            assert!(coverage
                .lines()
                .all(|row| row.split('\t').nth(4) == Some(&kept.to_string())));
        }
    }
}

fn clipped(mut record: FragmentRecord, role: ReadRole, bases: u64) -> FragmentRecord {
    let first = record.r1.template_intervals[0].start;
    let first = if role == ReadRole::R1 { first } else { 0 };
    let is_clipped = |raw: RawObservationKey| raw.role == role && raw.raw_offset < first + bases;
    let common = record.all_best.as_mut().unwrap();
    common.endpoint_boundaries[role.index()] = None;
    common.raw_reference.retain(|raw| !is_clipped(raw.raw));
    for raw in &mut common.raw_reference {
        if matches!(raw.same_physical, SamePhysicalInvariant::Paired(mate) if is_clipped(mate)) {
            raw.same_physical = SamePhysicalInvariant::Single;
        }
    }
    let segment = &mut record.representative.as_mut().unwrap().segments[0];
    segment.columns.retain_mut(|(atom, _)| {
        let mut kept = atom.unwrap().observations().filter(|&raw| !is_clipped(raw));
        let first = kept.next();
        *atom = first.map(|first| RawAtom {
            first,
            second: kept.next(),
        });
        atom.is_some()
    });
    let start = segment.columns.iter().filter_map(|c| c.1).min().unwrap();
    let end = segment.columns.iter().filter_map(|c| c.1).max().unwrap() + 1;
    segment.reference_range = start..end;
    let piece = &mut record.component_confidence[0].assignment.pieces[0];
    piece.reference_range = start..end;
    record
}

#[test]
fn copies_with_different_five_prime_clips_are_duplicates() {
    // The bases before R1 offset 2 are never aligned here, so the unclipped
    // end lies two bases before the start of the contig.
    let single = [0, 1, 4].map(|bases| clipped(coordinate_record(2), ReadRole::R1, bases));
    let paired = [
        overlapping_record(2),
        clipped(overlapping_record(2), ReadRole::R1, 3),
        clipped(overlapping_record(2), ReadRole::R2, 4),
        clipped(
            clipped(overlapping_record(2), ReadRole::R1, 2),
            ReadRole::R2,
            1,
        ),
    ];
    for (records, in_memory) in [
        (&single[..], true),
        (&single[..], false),
        (&paired[..], true),
        (&paired[..], false),
    ] {
        let (coverage, _, summary) =
            export_fixture(records, MoleculeGroupingPolicy::Coordinate, in_memory);
        assert_eq!(unavailable_keys(&summary), 0);
        let groups = summary.execution_summary.molecule_summary.unwrap();
        assert_eq!(groups.groups, 1);
        assert_eq!(groups.duplicates, records.len() as u64 - 1);
        assert_eq!(coverage.lines().count(), 6);
        assert!(coverage
            .lines()
            .all(|row| row.ends_with("\t100.000000\t1\t0")));
    }
}

#[test]
fn single_end_copies_must_agree_on_the_resolved_length() {
    let lengths = [Some(72), Some(88), Some(72), None, None];
    let records: Vec<_> = (2..)
        .zip(lengths)
        .map(|(ordinal, length)| {
            let mut record = coordinate_record(ordinal);
            record.physical.fragment_length = length;
            record
        })
        .collect();
    for in_memory in [true, false] {
        let (coverage, membership, summary) =
            export_fixture(&records, MoleculeGroupingPolicy::Coordinate, in_memory);
        let duplicates: Vec<_> = membership.iter().filter(|m| *m.1).map(|m| m.0).collect();
        assert_eq!(duplicates, ["fragment-4", "fragment-6"]);
        let groups = summary.execution_summary.molecule_summary.unwrap();
        assert_eq!((groups.groups, groups.duplicates), (3, 2));
        assert!(coverage
            .lines()
            .all(|row| row.ends_with("\t100.000000\t3\t0")));
    }
}

#[test]
fn a_reverse_end_past_the_contig_groups_with_its_copies() {
    let mut reverse = coordinate_record(2);
    let common = reverse.all_best.as_mut().unwrap();
    common.endpoint_boundaries[0] = Some(12);
    for raw in &mut common.raw_reference {
        raw.orientation = Some(GenomicOrientation::Reverse);
        raw.reference_coordinate = Some(13 - raw.raw.raw_offset);
    }
    let segment = &mut reverse.representative.as_mut().unwrap().segments[0];
    segment.orientation = GenomicOrientation::Reverse;
    for (atom, coordinate) in &mut segment.columns {
        atom.as_mut().unwrap().first.raw_offset = 13 - coordinate.unwrap();
    }
    // The two leading bases put the end at 14 on a contig of 12 bases.
    let copy = clipped(reverse.clone(), ReadRole::R1, 3);
    let (_, _, summary) = export_fixture(
        &[reverse, copy, coordinate_record(2)],
        MoleculeGroupingPolicy::Coordinate,
        false,
    );
    let groups = summary.execution_summary.molecule_summary.unwrap();
    assert_eq!((groups.groups, groups.duplicates), (2, 1));
}

#[test]
fn a_tied_mate_does_not_prevent_grouping_or_calls_at_the_fixed_mate() {
    let tied_mate = |ordinal| {
        let mut record = overlapping_record(ordinal);
        record.physical = Default::default();
        record.equal_best_distinct_identity = true;
        record.mapq_evidence = Some(mapq_evidence(0));
        // R1 covers the first three CpGs and R2 the last three, as two sources.
        unlink_mates(&mut record);
        let fixed = &mut record.component_confidence[0].assignment.pieces[0];
        fixed.shared_reference_range = Some(fixed.reference_range.clone());
        record.component_confidence[1].evidence.placement = mapq_evidence(0);
        record
    };
    let records = [tied_mate(2), tied_mate(3)];
    for (policy, depth, duplicates) in [
        (MoleculeGroupingPolicy::Coordinate, "1", 1),
        (MoleculeGroupingPolicy::None, "2", 0),
    ] {
        let (coverage, membership, summary) = export_fixture(&records, policy, false);
        assert_eq!(unavailable_keys(&summary), 0);
        // Only the source without a tie supplies calls under either policy.
        let sites: Vec<_> = coverage
            .lines()
            .map(|row| {
                let fields: Vec<_> = row.split('\t').collect();
                assert_eq!(fields[4], depth);
                fields[1].to_owned()
            })
            .collect();
        assert_eq!(sites, ["1", "3", "5"]);
        assert_eq!(membership.values().filter(|&&dup| dup).count(), duplicates);
    }
    let mut all_tied = records;
    for record in &mut all_tied {
        let fixed = &mut record.component_confidence[0];
        fixed.evidence.placement = mapq_evidence(0);
        fixed.assignment.pieces[0].shared_reference_range = None;
    }
    let (coverage, membership, summary) =
        export_fixture(&all_tied, MoleculeGroupingPolicy::Coordinate, false);
    assert!(coverage.is_empty());
    assert_eq!(unavailable_keys(&summary), 2);
    assert!(membership.values().all(|&dup| !dup));
}

#[test]
fn a_tied_source_gives_the_bases_that_all_placements_share() {
    // The first site is shared by all placements and the other five are not.
    let tied = |ordinal| {
        let mut record = coordinate_record(ordinal);
        record.equal_best_distinct_identity = true;
        record.mapq_evidence = Some(mapq_evidence(0));
        let component = &mut record.component_confidence[0];
        component.evidence.placement = MapqEvidence {
            best_competitor_score: Some(0),
            best_score: 0,
            ..mapq_evidence(20)
        };
        let piece = &mut component.assignment.pieces[0];
        let start = piece.reference_range.start;
        piece.shared_reference_range = Some(start..start + 2);
        record
    };
    let single = |mut record: FragmentRecord| {
        record.r2 = None;
        record
    };
    for paired in [false, true] {
        let records = [2, 3].map(|ordinal| {
            let record = tied(ordinal);
            if paired {
                record
            } else {
                single(record)
            }
        });
        for (policy, depth, duplicates) in [
            (MoleculeGroupingPolicy::Coordinate, 1, 1),
            (MoleculeGroupingPolicy::None, 2, 0),
        ] {
            let (coverage, membership, summary) = export_fixture(&records, policy, false);
            assert_eq!(coverage, format!("chr1\t1\t1\t100.000000\t{depth}\t0\n"));
            assert_eq!(unavailable_keys(&summary), 0);
            assert_eq!(membership.values().filter(|&&dup| dup).count(), duplicates);
        }
    }
}

/// Splits an overlapping pair into an R1 source and an R2 source.
fn unlink_mates(record: &mut FragmentRecord) {
    let placement = record.representative.as_mut().unwrap();
    placement.relation = FragmentRelation::Separated;
    placement.transitions = vec![SegmentTransitionKind::UnobservedTransition];
    let whole = placement.segments.pop().unwrap();
    let component = record.component_confidence.pop().unwrap();
    let mut raw_reference = Vec::new();
    for (role, range) in [(ReadRole::R1, 0..6), (ReadRole::R2, 6..12)] {
        let mut columns: Vec<_> = whole.columns[range.start as usize..range.end as usize].to_vec();
        for (atom, _) in &mut columns {
            let raw = atom.unwrap().observations().find(|raw| raw.role == role);
            *atom = raw.map(|first| RawAtom {
                first,
                second: None,
            });
        }
        let offsets = columns.iter().map(|c| c.0.unwrap().first.raw_offset);
        let interval = RawInterval {
            start: offsets.clone().min().unwrap(),
            end: offsets.max().unwrap() + 1,
        };
        for raw in &record.all_best.as_ref().unwrap().raw_reference {
            if raw.raw.role == role && (interval.start..interval.end).contains(&raw.raw.raw_offset)
            {
                let mut raw = raw.clone();
                raw.same_physical = SamePhysicalInvariant::Single;
                raw_reference.push(raw);
            }
        }
        placement.segments.push(RepresentativeSegment {
            reference_range: range.clone(),
            columns,
            ..whole.clone()
        });
        let mut component = component.clone();
        component.assignment.pieces[0].reference_range = range;
        component.assignment.pieces[0].raw_intervals =
            vec![ComponentRawInterval { role, interval }];
        record.component_confidence.push(component);
    }
    record.all_best.as_mut().unwrap().raw_reference = raw_reference;
}

#[test]
fn dna_copies_of_both_strands_are_duplicates_and_bisulfite_strands_are_not() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    // A fixed pseudorandom sequence, so that every placement is unique.
    let mut state = 1_u32;
    let genome: Vec<u8> = (0..600)
        .map(|_| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            b"ACGT"[(state >> 16) as usize % 4]
        })
        .collect();
    let fasta = root.join("ref.fa");
    fs::write(&fasta, [b">chr1\n", &genome[..], b"\n"].concat()).unwrap();
    let prepared = root.join("ref");
    citlali::reference::prepare_reference(&fasta, &prepared).unwrap();
    let reverse = |bases: &[u8]| -> Vec<u8> {
        let complement = |base| match base {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        };
        bases.iter().rev().map(|&base| complement(base)).collect()
    };
    let convert = |bases: &[u8], from, to| -> Vec<u8> {
        let replace = |&base: &u8| if base == from { to } else { base };
        bases.iter().map(replace).collect()
    };
    let mates = |template: &[u8]| [template[..80].to_vec(), reverse(template)[..80].to_vec()];
    let (template, other) = (&genome[100..300], &genome[100..310]);
    let swapped = |[first, second]: [Vec<u8>; 2]| [second, first];
    let unplaced = vec![b'A'; 80];
    let [left, right] = mates(template);
    let dna = [
        ("f1r2", mates(template)),
        ("f2r1", swapped(mates(template))),
        ("left-in-r2", [unplaced.clone(), left]),
        ("right-in-r2", [unplaced, right]),
        ("longer", swapped(mates(other))),
    ];
    let strand = |from, to| mates(&convert(template, from, to));
    let meth = [
        ("ot", strand(b'C', b'T')),
        ("ctot", swapped(strand(b'C', b'T'))),
        ("ctob", strand(b'G', b'A')),
        ("ob", swapped(strand(b'G', b'A'))),
    ];
    for (mode, options, pairs, copies) in [
        (
            "dna",
            &["-e", "bam"][..],
            &dna[..],
            &["f2r1", "left-in-r2", "right-in-r2"][..],
        ),
        ("meth", &["-e", "bam", "-d", "non-directional"], &meth, &[]),
    ] {
        let reads = [1, 2].map(|mate| root.join(format!("{mode}_{mate}.fq")));
        for (mate, path) in reads.iter().enumerate() {
            let quality = "I".repeat(80);
            let text: String = pairs
                .iter()
                .map(|(name, reads)| {
                    let read = std::str::from_utf8(&reads[mate]).unwrap();
                    format!("@{name}\n{read}\n+\n{quality}\n")
                })
                .collect();
            fs::write(path, text).unwrap();
        }
        let output = root.join(mode);
        let mut arguments = vec![
            "run",
            mode,
            "-r",
            prepared.to_str().unwrap(),
            "-1",
            reads[0].to_str().unwrap(),
            "-2",
            reads[1].to_str().unwrap(),
            "-o",
            output.to_str().unwrap(),
            "-t",
            "1",
        ];
        arguments.extend(options);
        cli::assert_success(&cli::command(&arguments));
        let mut bam = noodles_bam::io::reader::Builder
            .build_from_path(output.join("alignments.bam"))
            .unwrap();
        bam.read_header().unwrap();
        let flags: BTreeMap<String, bool> = bam
            .records()
            .map(|record| {
                let record = record.unwrap();
                (
                    record.name().unwrap().to_string(),
                    record.flags().is_duplicate(),
                )
            })
            .collect();
        assert_eq!(flags.len(), pairs.len());
        assert_eq!(duplicates(&flags), copies, "{mode}");
    }
}

#[test]
fn pat_export_limits_the_called_span_and_keeps_strand_conflicts_unresolved() {
    const CONTIG_CPGS: usize = 4099;
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let fasta = root.join("ref.fa");
    fs::write(&fasta, format!(">chr1\n{}\n", "CG".repeat(CONTIG_CPGS))).unwrap();
    let prepared = root.join("ref");
    citlali::reference::prepare_reference(&fasta, &prepared).unwrap();
    let reference = CanonicalReference::open(&prepared).unwrap();
    let mut entry = LibraryMetadata::new(false, FragmentEndIntervals::default());
    entry.molecule_grouping = MoleculeGroupingPolicy::None;
    let catalog =
        RunSemanticCatalog::new(reference.reference_id(), AnalysisMode::Meth, entry).unwrap();
    let memory = MemoryBudget::new(16 << 20).unwrap();
    let metadata = ArtifactMetadata::new(&catalog, &reference, &memory).unwrap();
    let artifact = root.join("mapping.citlali-fragments");
    let mut writer = ArtifactWriter::create(&artifact, &metadata, 32 << 10, &memory).unwrap();

    let placed = |ordinal, cpgs: usize, calls: &[(usize, u8)]| {
        let mut record = record(2, ChemistryComparison::C2T, b"", false);
        record.ordinal = ordinal;
        record.qname = format!("fragment-{ordinal}").into_bytes();
        let end = (2 * cpgs) as u64;
        record.r1.sequence = b"CG".repeat(cpgs);
        record.r1.quality = vec![b'#'; end as usize]; // Q2 supplies no PAT call.
        record.r1.template_intervals[0] = RawInterval { start: 0, end };
        for &(offset, base) in calls {
            record.r1.sequence[offset] = base;
            record.r1.quality[offset] = b'I';
        }
        let raw_reference = &mut record.all_best.as_mut().unwrap().raw_reference;
        let exemplar = raw_reference[0].clone();
        *raw_reference = (0..end)
            .map(|offset| RawReferenceInvariant {
                raw: RawObservationKey {
                    role: ReadRole::R1,
                    raw_offset: offset,
                },
                reference_coordinate: Some(offset),
                ..exemplar.clone()
            })
            .collect();
        let segment = &mut record.representative.as_mut().unwrap().segments[0];
        segment.reference_range = 0..end;
        segment.columns = raw_reference
            .iter()
            .map(|r| {
                (
                    Some(RawAtom {
                        first: r.raw,
                        second: None,
                    }),
                    r.reference_coordinate,
                )
            })
            .collect();
        let piece = &mut record.component_confidence[0].assignment.pieces[0];
        piece.reference_range = 0..end;
        piece.raw_intervals[0].interval = RawInterval { start: 0, end };
        record
    };

    // Both padded flanks are confidently placed, but only bins 4097 and 4098
    // emit calls. A second molecule really has 4097 CpGs between its calls.
    writer
        .push(&placed(0, CONTIG_CPGS, &[(8192, b'C'), (8194, b'T')]))
        .unwrap();
    writer
        .push(&placed(1, CONTIG_CPGS, &[(0, b'C'), (8192, b'T')]))
        .unwrap();
    writer
        .push(&placed(2, CONTIG_CPGS, &[(0, b'C'), (8190, b'T')]))
        .unwrap();
    // The reader admits this record: the two opposite-strand calls at CpG 1
    // disagree, while CpG 2 has a definite call. It is not a mapper-produced
    // mixed-chemistry alignment. PAT must keep only the second call.
    let mut conflict = placed(3, 2, &[(0, b'C'), (1, b'A'), (2, b'C')]);
    conflict.all_best.as_mut().unwrap().raw_reference[1].chemistry = Some(ChemistryComparison::G2A);
    writer.push(&conflict).unwrap();
    writer.complete().unwrap();

    let out = root.join("export");
    cli::assert_success(&cli::command(&[
        "export",
        "-r",
        prepared.to_str().unwrap(),
        artifact.to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
        "--emit",
        "pat",
        "-m",
        "64MiB",
    ]));
    let path = out.join("methylation.pat.gz");
    let mut pat = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(&path).unwrap())
        .read_to_string(&mut pat)
        .unwrap();
    assert_eq!(
        pat,
        format!(
            "chr1\t1\tC{}T\t1\nchr1\t2\tC\t1\nchr1\t4097\tCT\t1\n",
            ".".repeat(4094)
        )
    );
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(out.join("citlali.json")).unwrap()).unwrap();
    assert_eq!(report["execution_summary"]["pat"]["overlong"], 1);
    let index = noodles_csi::fs::read(out.join("methylation.pat.gz.csi")).unwrap();
    let mut indexed = noodles_csi::io::IndexedReader::new(fs::File::open(path).unwrap(), index);
    assert!(indexed
        .query(&"chr1:4096-4096".parse().unwrap())
        .unwrap()
        .next()
        .is_none());
    let hit = indexed
        .query(&"chr1:4097-4097".parse().unwrap())
        .unwrap()
        .map(|row| row.unwrap().as_ref().to_owned())
        .collect::<Vec<_>>();
    assert_eq!(hit, ["chr1\t4097\tCT\t1"]);
}
