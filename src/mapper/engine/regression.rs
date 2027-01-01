use super::{
    pipeline::{Job, Pipeline},
    stats::Events,
};
use crate::fragment::{adapters::MateAdapter, FragmentEvidenceView, FragmentInterpreter};
use crate::fragment_record::{AnalysisMode, GenomicOrientation, PhysicalResolution};
use crate::input::{FastqInput, InputReader};
use crate::mapper::align::{ComparisonPolicy, MethConversion};
use crate::mapper::runtime::{run_captured_records, MapperRunContext, RuntimeConfig};
use crate::reference::CanonicalReference;
use crate::runtime::memory::Capacity;
use crate::search::{SearchIndex, SearchSpace};
use std::fs;

fn config() -> RuntimeConfig {
    RuntimeConfig {
        worker_count: 1,
        input_batch_byte_target: 128,
        memory_budget_bytes: 64 << 20,
        max_mate_gap: crate::mapper::policy::DEFAULT_MAX_MATE_GAP,
    }
}

fn random(n: usize) -> Vec<u8> {
    let mut state = 7143183u64;
    (0..n)
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(state >> 32) as usize % 4]
        })
        .collect()
}

fn rc(bases: &[u8]) -> Vec<u8> {
    bases
        .iter()
        .rev()
        .map(|&b| crate::output::complement_base(b))
        .collect()
}

struct Fixture {
    dir: tempfile::TempDir,
    reference: CanonicalReference,
    indexes: Vec<SearchIndex>,
}

impl Fixture {
    fn new(bases: &[u8]) -> Self {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("ref.fa");
        let root = dir.path().join("ref");
        fs::write(
            &fasta,
            [&b">first\nTGC\n>target\n"[..], bases, b"\n"].concat(),
        )
        .unwrap();
        crate::reference::prepare_reference(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let indexes = SearchSpace::ALL
            .into_iter()
            .rev()
            .map(|s| SearchIndex::open(&root, s, &reference).unwrap())
            .collect();
        Self {
            dir,
            reference,
            indexes,
        }
    }

    fn context(&self, mode: AnalysisMode) -> MapperRunContext<'_> {
        MapperRunContext {
            reference: &self.reference,
            index: &self.indexes,
            mode,
            interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
        }
    }

    fn input(&self, pairs: &[(&[u8], &[u8])]) -> FastqInput {
        let paths = ["one.fq", "two.fq"].map(|name| self.dir.path().join(name));
        for (i, path) in paths.iter().enumerate() {
            let mut bytes = Vec::new();
            for (j, &(first, second)) in pairs.iter().enumerate() {
                let seq = [first, second][i];
                bytes.extend(format!("@pair{j}\n").bytes());
                bytes.extend(seq);
                bytes.extend(b"\n+\n");
                bytes.extend(vec![b'I'; seq.len()]);
                bytes.push(b'\n');
            }
            fs::write(path, bytes).unwrap();
        }
        FastqInput::paired(&paths[0], &paths[1])
    }
}
#[test]
fn inferred_overlap_round_trips_and_projects_in_both_directions() {
    use crate::fragment_record::{
        artifact::{ArtifactMetadata, ArtifactReader, ArtifactWriter, FORMAT_VERSION},
        LibraryMetadata, RunSemanticCatalog,
    };
    use crate::output::bam::{BamConsumer, BamInput, BamOutputConfig};
    use crate::runtime::external_sort::{ExternalSortConfig, SpillDiskTracker};
    let bases = random(400);
    let fixture = Fixture::new(&bases);
    let mut context = fixture.context(AnalysisMode::Dna);
    context.interpreter = context.interpreter.with_primer_lengths([3, 5]);
    let left = &bases[30..130];
    let right = rc(&bases[122..222]);
    // The supplied 5′ origins are inside the original molecule. The two
    // different outer flanks are visible only in the opposite read.
    let a = &bases[51..150];
    let b = rc(&bases[45..142]);
    let input = fixture.input(&[(left, &right), (&right, left), (a, &b), (&b, a)]);
    let batch = InputReader::new(vec![input], 4096)
        .unwrap()
        .next_batch()
        .unwrap()
        .unwrap();
    let memory = Capacity::new(64 << 20).unwrap();
    let catalog = RunSemanticCatalog::new(
        fixture.reference.reference_id(),
        context.mode,
        LibraryMetadata::new(true, Default::default()),
    )
    .unwrap();
    let metadata = ArtifactMetadata::new(&catalog, &fixture.reference, &memory).unwrap();
    let path = fixture.dir.path().join("paired.citlali-fragments");
    assert_eq!(FORMAT_VERSION, 9);
    let mut writer = ArtifactWriter::create(&path, &metadata, 512, &memory).unwrap();
    let mut expected = Vec::new();
    for raw in batch.fragments() {
        let interpretation = context.interpreter.interpret(raw);
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        let crossed = raw.ordinal() >= 2;
        assert_eq!(evidence.physical_overlap(), crossed.then_some(91));
        let mut pipeline = Pipeline::default();
        let mut job = Job::new(raw, interpretation);
        pipeline
            .search(std::slice::from_mut(&mut job), context)
            .unwrap();
        let captured = pipeline
            .finish(job, context, 1000, &mut Events::default())
            .unwrap()
            .into_owned();
        assert_eq!(captured.evidence().sources.len(), 1);
        let record = captured.into_record();
        let source = &record.sources[0];
        assert_eq!(source.intervals.len(), 3);
        assert!(source.intervals[1].read_start.iter().all(Option::is_some));
        if crossed {
            use crate::fragment_record::{End3p, MoleculeGroupingPolicy};
            use crate::input::ReadRole;
            assert_eq!(record.physical.resolution, PhysicalResolution::Unresolved);
            assert_eq!(record.physical.fragment_length, None);
            assert_eq!(source.reference_range(), 45..150);
            assert_eq!(source.intervals[1].length, 83);
            let ends =
                ReadRole::ALL.map(|role| record.molecule_endpoint(role).unwrap().unclipped_5p);
            assert_eq!(
                ends,
                if raw.ordinal() == 2 {
                    [51, 142]
                } else {
                    [142, 51]
                }
            );
            let mask = |end| record.end_mask([3, 5], &[([4, 4], end)]);
            for role in ReadRole::ALL {
                let n = raw.read(role).unwrap().sequence().len() as u64;
                assert_eq!(mask(End3p::Fragment).range(role).end, n);
                assert_eq!(mask(End3p::Read).range(role).end, n - 4);
            }
            if raw.ordinal() == 3 {
                let key = |r: &crate::fragment_record::FragmentRecord| {
                    r.molecule_key(MoleculeGroupingPolicy::Coordinate)
                };
                assert_eq!(key(&record), key(&expected[2]));
            }
        } else {
            assert_eq!(
                record.physical.resolution,
                PhysicalResolution::ReferenceSupported
            );
            assert_eq!(record.physical.fragment_length, Some(192));
            assert_eq!(source.intervals[1].length, 8);
            assert_eq!(
                source.reference_range(),
                if raw.ordinal() == 0 { 33..217 } else { 35..219 }
            );
        }
        record.validate().unwrap();
        record.validate_bases().unwrap();
        record.validate_reference_bounds(&metadata.contigs).unwrap();
        writer.push(&record).unwrap();
        expected.push(record);
    }
    writer.complete().unwrap();
    let spill = SpillDiskTracker::new();
    let consumer = BamConsumer::new(
        context.reference,
        &catalog,
        BamInput::Archive,
        BamOutputConfig {
            bam_path: fixture.dir.path().join("reads.bam"),
            compression_level: 1,
            output_threads: 1,
            external_sort: ExternalSortConfig {
                temp_root: fixture.dir.path().into(),
                run_budget_divisor: 2,
                merge_fan_in: 4,
            },
        },
        &memory,
        &spill,
    )
    .unwrap();
    let mut reader = ArtifactReader::open(&path, context.reference, &memory).unwrap();
    for record in expected {
        let decoded = reader.next_record().unwrap().unwrap();
        assert_eq!(decoded, record);
        let projected = consumer.projector().project(&decoded).unwrap();
        assert_eq!(projected.len(), 2);
        assert_eq!(projected, consumer.projector().project(&record).unwrap());
    }
    assert!(reader.next_record().unwrap().is_none());
}

#[test]
fn mixed_native_records_are_independent_of_workers_budget_and_batches() {
    let bases = random(512);
    let fixture = Fixture::new(&bases);
    let context = fixture.context(AnalysisMode::Dna);
    let right = rc(&bases[300..400]);
    let overlap = rc(&bases[100..200]);
    let mut clipped = bases[50..150].to_vec();
    for base in &mut clipped[..6] {
        *base = crate::output::complement_base(*base);
    }
    let pairs = [
        (&bases[50..150], right.as_slice()),
        (b"NNNNNN", b"NNNNNN"),
        (&bases[50..150], &overlap),
        (&clipped, &right),
    ]
    .repeat(40);
    let source = fixture.input(&pairs);
    let mut expected = None;
    for (workers, memory, batch) in [
        (1, 4 << 20, 1),
        (2, 64 << 20, 128),
        (8, 64 << 20, 128),
        (8, 4 << 20, 24576),
        (8, 64 << 20, 24576),
    ] {
        let mut runtime = config();
        runtime.worker_count = workers;
        runtime.memory_budget_bytes = memory;
        runtime.input_batch_byte_target = batch;
        let mut records = Vec::new();
        let stats = run_captured_records(vec![source.clone()], context, runtime, |record| {
            records.push(record.into_record());
            Ok(())
        })
        .unwrap();
        assert_eq!(stats.memory.current_bytes, 0);
        assert!(stats.memory.peak_bytes <= memory);
        assert_eq!(records.len(), pairs.len());
        assert_eq!(records[0].mapq, 60);
        assert!(records[1].sources.is_empty());
        assert_eq!(
            records[2].physical.resolution,
            PhysicalResolution::DirectOverlap
        );
        assert_eq!(records[2].mapq, 60);
        let first = &records[3].sources[0].intervals[0];
        assert_eq!(first.read_start, [Some(6), None]);
        assert_eq!(first.length, 94);
        assert_eq!(first.reference_start, 56);
        assert_eq!(&records, expected.get_or_insert_with(|| records.clone()));
    }
}

#[test]
fn capped_converted_reads_are_independent_of_workers_and_batching() {
    let target = random(100);
    let mut bases = target.clone();
    // Every key has many hits, but only the original contains both ends.
    for _ in 0..80 {
        for flank in [&target[..72], &target[28..]] {
            bases.extend([b'N'; 100]);
            bases.extend(flank);
        }
    }
    let fixture = Fixture::new(&bases);
    let ctx = fixture.context(AnalysisMode::MethDirectional);
    let converted: Vec<_> = target
        .iter()
        .map(|&b| if b == b'C' { b'T' } else { b })
        .collect();
    let reverse = rc(&target);
    let reverse_converted = rc(&converted);
    let pairs = [
        (target.as_slice(), reverse.as_slice()),
        (converted.as_slice(), reverse_converted.as_slice()),
    ]
    .repeat(40);
    let input = fixture.input(&pairs);
    let mut expected = None;
    for (workers, memory, batch) in [(1, 8 << 20, 128), (4, 64 << 20, 4096)] {
        let runtime = RuntimeConfig {
            worker_count: workers,
            memory_budget_bytes: memory,
            input_batch_byte_target: batch,
            ..config()
        };
        let mut records = Vec::new();
        run_captured_records(vec![input.clone()], ctx, runtime, |captured| {
            records.push(captured.into_record());
            Ok(())
        })
        .unwrap();
        assert_eq!(records.len(), pairs.len());
        for mates in records.as_chunks::<2>().0 {
            assert!(mates[0].mapq >= 20);
            assert_eq!(mates[0].mapq, mates[1].mapq);
            assert_eq!(mates[0].sources, mates[1].sources);
            assert_eq!(mates[0].sources[0].reference_range(), 0..100);
        }
        assert_eq!(&records, expected.get_or_insert_with(|| records.clone()));
    }
}

#[test]
fn shifted_dna_clips_recover_gaps_in_both_orientations() {
    use crate::fragment_record::AlignedOp;
    let bases = random(500);
    let fixture = Fixture::new(&bases);
    let context = fixture.context(AnalysisMode::Dna);
    for end in [210, 330] {
        for op in [AlignedOp::Deletion, AlignedOp::Insertion] {
            let mut fragment = bases[50..end].to_vec();
            let pos = if op == AlignedOp::Deletion {
                fragment.drain(18..20);
                68
            } else {
                let i = fragment.len() - 16;
                fragment.splice(i..i, *b"CC");
                end - 16
            };
            let left = &fragment[..100];
            let right = rc(&fragment[fragment.len() - 100..]);
            let input = fixture.input(&[(left, &right), (&right, left)]);
            let mut orientations = Vec::new();
            run_captured_records(vec![input], context, config(), |captured| {
                let record = captured.as_record();
                assert_eq!(
                    record.physical.resolution == PhysicalResolution::DirectOverlap,
                    end == 210
                );
                let source = record
                    .sources
                    .iter()
                    .find(|s| s.intervals.iter().any(|i| i.op == op))
                    .expect("clipped end should be recovered as a gap");
                let gap = source.intervals.iter().find(|i| i.op == op).unwrap();
                assert_eq!((gap.reference_start, gap.length), (pos as u64, 2));
                assert_eq!(source.contig_id, 1);
                orientations.push(source.orientation);
                Ok(())
            })
            .unwrap();
            assert_eq!(
                orientations,
                [GenomicOrientation::Forward, GenomicOrientation::Reverse]
            );
        }
    }
}

#[test]
fn shifted_repeat_keeps_the_original_location_in_the_gapped_search() {
    use crate::fragment_record::AlignedOp;

    let mut bases = random(21_000);
    let origin = 20_009;
    let mut read = bases[origin..origin + 102].to_vec();
    read.drain(18..20);
    // Put both ends behind repeated partial matches in the word index.
    bases[origin - 8..origin].fill(b'T');
    bases[origin + 102..origin + 110].fill(b'T');
    for i in 0..20 {
        let left = 100 + i * 150;
        let right = 10_000 + left;
        bases[left - 8..left].fill(b'A');
        bases[left..left + 65].copy_from_slice(&read[..65]);
        bases[right + 35..right + 100].copy_from_slice(&read[35..]);
        bases[right + 100..right + 108].fill(b'A');
    }
    // A competing copy matches through the middle but misses both end
    // windows. The gapped alignment must still beat this copy.
    bases[100..200].copy_from_slice(&read);
    for i in [4, 47, 88] {
        bases[100 + i] = crate::output::complement_base(read[i]);
    }
    let fixture = Fixture::new(&bases);
    let context = fixture.context(AnalysisMode::Dna);
    let input = fixture.input(&[(&read, &rc(&read))]);
    let mut placements = Vec::new();
    run_captured_records(vec![input], context, config(), |captured| {
        let record = captured.as_record();
        assert_eq!(
            record.physical.resolution,
            PhysicalResolution::DirectOverlap
        );
        let source = &record.sources[0];
        let intervals = &source.intervals;
        placements.push((source.contig_id, intervals[0].reference_start));
        let gap = intervals.iter().find(|i| i.op == AlignedOp::Deletion);
        assert_eq!(
            gap.map(|i| (i.reference_start, i.length)),
            Some((20_027, 2))
        );
        Ok(())
    })
    .unwrap();
    assert_eq!(placements, [(1, origin as u64)]);
}

#[test]
fn noisy_terminal_gaps_survive_overlap_refinement_in_both_orientations() {
    use crate::fragment_record::AlignedOp;

    let bases = random(500);
    let fixture = Fixture::new(&bases);
    let context = fixture.context(AnalysisMode::Dna);
    let mut deletion = bases[50..162].to_vec();
    deletion.drain(94..96);
    let mut insertion = bases[50..159].to_vec();
    insertion.insert(94, b'A');
    for (fragment, op, length) in [
        (deletion, AlignedOp::Deletion, 2),
        (insertion, AlignedOp::Insertion, 1),
    ] {
        let left = &fragment[..100];
        let mut right = rc(&fragment[10..]);
        // Errors at both ends of the unshared tail interrupt terminal extension.
        for i in [0, 9] {
            right[i] = crate::output::complement_base(right[i]);
        }
        let input = fixture.input(&[(left, &right), (&right, left)]);
        let mut placements = Vec::new();
        run_captured_records(vec![input], context, config(), |captured| {
            let record = captured.as_record();
            assert_eq!(
                record.physical.resolution,
                PhysicalResolution::DirectOverlap
            );
            let source = &record.sources[0];
            assert_eq!(source.contig_id, 1);
            assert_eq!(source.intervals[0].reference_start, 50);
            let gap = source.intervals.iter().find(|i| i.op == op);
            placements.push((
                source.orientation,
                gap.map(|i| (i.reference_start, i.length)),
            ));
            Ok(())
        })
        .unwrap();
        assert_eq!(
            placements,
            [
                (GenomicOrientation::Forward, Some((144, length))),
                (GenomicOrientation::Reverse, Some((144, length))),
            ],
            "{op:?}"
        );
    }
}

fn fastq(path: &std::path::Path, sequence: &[u8]) {
    std::fs::write(
        path,
        [
            b"@truth\n".as_slice(),
            sequence,
            b"\n+\n",
            &vec![b'I'; sequence.len()],
            b"\n",
        ]
        .concat(),
    )
    .unwrap();
}
#[test]
fn known_origins_survive_search_and_select_the_true_fragment() {
    let temp = tempfile::tempdir().unwrap();
    let mut random = 562_u64;
    let reference_bases: Vec<_> = (0..256)
        .map(|_| {
            random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(random >> 62) as usize]
        })
        .collect();
    let fasta = temp.path().join("truth.fa");
    let artifact = temp.path().join("reference");
    std::fs::write(
        &fasta,
        [b">truth\n".as_slice(), &reference_bases, b"\n"].concat(),
    )
    .unwrap();
    crate::reference::prepare_reference(&fasta, &artifact).unwrap();
    let reference = CanonicalReference::open(&artifact).unwrap();
    let indexes: Vec<_> = crate::search::SearchSpace::ALL
        .into_iter()
        .map(|space| SearchIndex::open(&artifact, space, &reference).unwrap())
        .collect();
    use AnalysisMode::{Dna, Meth, MethDirectional, MethPbat};
    use ComparisonPolicy::Meth as Chemical;
    use GenomicOrientation::{Forward, Reverse};
    use MethConversion::{C2T, G2A};
    let mut checked = 0;
    for (mode, orientation, comparison) in [
        (Dna, Forward, ComparisonPolicy::Dna),
        (Dna, Reverse, ComparisonPolicy::Dna),
        (Meth, Forward, Chemical(C2T)),
        (Meth, Forward, Chemical(G2A)),
        (Meth, Reverse, Chemical(C2T)),
        (Meth, Reverse, Chemical(G2A)),
        (MethDirectional, Forward, Chemical(C2T)),
        (MethDirectional, Reverse, Chemical(G2A)),
        (MethPbat, Forward, Chemical(G2A)),
        (MethPbat, Reverse, Chemical(C2T)),
    ] {
        for layout in 0..3 {
            let length = match layout {
                0 => 32,
                1 => 48,
                _ => 96,
            };
            let mut fragment = reference_bases[64..64 + length].to_vec();
            for b in &mut fragment {
                if comparison == Chemical(C2T) && *b == b'C' {
                    *b = b'T';
                }
                if comparison == Chemical(G2A) && *b == b'G' {
                    *b = b'A';
                }
            }
            if orientation == Reverse {
                fragment = rc(&fragment);
            }
            let r1 = temp.path().join("r1.fq");
            let r2 = temp.path().join("r2.fq");
            fastq(&r1, &fragment[..32]);
            let source = if layout == 0 {
                FastqInput::single(r1)
            } else {
                fastq(&r2, &rc(&fragment[length - 32..]));
                FastqInput::paired(r1, r2)
            };
            let context = MapperRunContext {
                interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
                mode,
                reference: &reference,
                index: &indexes,
            };
            run_captured_records(vec![source], context, config(), |captured| {
                let record = captured.as_record();
                assert!(!record.equal_best_distinct_identity);
                assert_eq!(record.sources.len(), 1);
                let s = &record.sources[0];
                assert_eq!(s.contig_id, 0);
                assert_eq!(s.orientation, orientation);
                assert_eq!(
                    s.chemistry,
                    crate::mapper::record::chemistry_comparison(comparison)
                );
                let mut seen = [vec![], vec![]];
                for (raw, pos) in s.columns() {
                    for (mate, offset) in raw.into_iter().enumerate() {
                        if let Some(offset) = offset {
                            let physical = if mate == 0 {
                                offset
                            } else {
                                length as u64 - 1 - offset
                            };
                            let expected = if orientation == Forward {
                                physical
                            } else {
                                length as u64 - 1 - physical
                            };
                            assert_eq!(pos, Some(64 + expected));
                            seen[mate].push(offset);
                        }
                    }
                }
                for (mate, offsets) in seen.iter_mut().enumerate() {
                    offsets.sort_unstable();
                    let count = if mate == 1 && layout == 0 { 0 } else { 32 };
                    assert_eq!(*offsets, (0..count).collect::<Vec<_>>());
                }
                checked += 1;
                Ok(())
            })
            .unwrap();
        }
    }
    assert_eq!(checked, 30);
}
use crate::mapper::record::build_record_shell;
pub(super) fn adapter_pair(a: &[u8], b: &[u8]) -> crate::input::InputBatch {
    let dir = tempfile::tempdir().unwrap();
    let [first, second] = ["one.fq", "two.fq"].map(|name| dir.path().join(name));
    fastq(&first, a);
    fastq(&second, b);
    InputReader::new(vec![FastqInput::paired(first, second)], 4096)
        .unwrap()
        .next_batch()
        .unwrap()
        .unwrap()
}
#[test]
fn a_mate_made_of_adapter_does_not_shorten_its_partner() {
    let adapter = b"AGATCGGA";
    let batch = adapter_pair(adapter, b"CCGGTTAA");
    let raw = batch.fragment(0).unwrap();
    let input = FragmentInterpreter::new([MateAdapter::Sequence(adapter), MateAdapter::None])
        .interpret(raw);
    let evidence = FragmentEvidenceView::new(raw, &input);
    let record = build_record_shell(evidence);
    let facts = record.physical;
    assert_eq!(facts.resolution, PhysicalResolution::AdapterSupported);
    assert_eq!(facts.fragment_length, None);
    assert_eq!(record.r1.template_end, 0);
    assert_eq!(record.r2.unwrap().template_end, 8);
}

#[test]
fn reference_and_input_ends_produce_the_same_suffix_but_keep_their_source() {
    let adapter = b"AGATCGGA";
    let batch = adapter_pair(b"TTAAAGATCGGA", b"TTAA");
    let raw = batch.fragment(0).unwrap();
    for (profile, expected) in [
        (
            [MateAdapter::Sequence(adapter), MateAdapter::None],
            PhysicalResolution::AdapterSupported,
        ),
        (
            [MateAdapter::None; 2],
            PhysicalResolution::ReferenceSupported,
        ),
    ] {
        let input = FragmentInterpreter::new(profile).interpret(raw);
        let evidence = FragmentEvidenceView::new(raw, &input);
        let chosen = evidence.resolved_interpretation(4);
        let selected = FragmentEvidenceView::new(raw, &chosen);
        let record = build_record_shell(selected);
        assert_eq!(record.physical.resolution, expected);
        assert_eq!(record.physical.fragment_length, Some(4));
        assert_eq!(record.r1.template_end, 4);
        assert_eq!(record.r2.unwrap().template_end, 4);
    }
}

#[test]
fn physical_overlap_does_not_change_the_observation_ceiling() {
    let genome = random(500);
    let fixture = Fixture::new(&genome);
    let ctx = fixture.context(AnalysisMode::Dna);
    for shared in [0, 50, 100, 150] {
        let end = 350 - shared;
        let batch = adapter_pair(&genome[50..200], &rc(&genome[end - 150..end]));
        let raw = batch.fragment(0).unwrap();
        let mut job = Job::new(raw, ctx.interpreter.interpret(raw));
        let mut pipeline = Pipeline::default();
        pipeline
            .search(std::slice::from_mut(&mut job), ctx)
            .unwrap();
        let captured = pipeline
            .finish(job, ctx, 1000, &mut Events::default())
            .unwrap();
        assert_eq!(
            captured.evidence().fragment.unwrap().best_score,
            crate::mapper::mapq::fixed_score(600)
        );
        assert_eq!(
            captured.as_record().sources[0].reference_range(),
            50..end as u64
        );
    }
}

#[test]
fn adapter_evidence_excludes_readthrough_from_the_common_mask() {
    let repeat = random(80);
    let adapter = b"AGATCGGAAGAGCACACGTCT";
    let left = [repeat.as_slice(), adapter].concat();
    let right = [rc(&repeat).as_slice(), adapter].concat();
    let genome = [left.as_slice(), &random(100), &rc(&right)].concat();
    let fixture = Fixture::new(&genome);
    let batch = adapter_pair(&left, &right);
    let raw = batch.fragment(0).unwrap();
    for confirmed in [false, true] {
        let mut ctx = fixture.context(AnalysisMode::Dna);
        if confirmed {
            ctx.interpreter = FragmentInterpreter::new([MateAdapter::Sequence(adapter); 2]);
        }
        let mut job = Job::new(raw, ctx.interpreter.interpret(raw));
        let mut pipeline = Pipeline::default();
        pipeline
            .search(std::slice::from_mut(&mut job), ctx)
            .unwrap();
        let record = pipeline
            .finish(job, ctx, 1000, &mut Events::default())
            .unwrap();
        let expected = if confirmed { repeat.len() } else { left.len() };
        assert_eq!(
            record.evidence().fragment.unwrap().best_score,
            crate::mapper::mapq::fixed_score(4 * expected as i32)
        );
        assert_eq!(
            record.as_record().physical.fragment_length,
            confirmed.then_some(80)
        );
    }
}

#[test]
fn single_observations_match_verified_scores_including_cpg_refunds() {
    use super::{emit, fragment, pipeline::COSTS, residual, verify, Arm};
    use crate::fragment_record::{AlignedInterval, AlignedOp, ChemistryComparison};
    let genome = b"ACGTCGTGNG";
    let query = b"ATATNGTCAA";
    let fixture = Fixture::new(genome);
    let batch = adapter_pair(query, &rc(query));
    let raw = batch.fragment(0).unwrap();
    let interpretation = FragmentInterpreter::new([MateAdapter::None; 2]).interpret(raw);
    let evidence = FragmentEvidenceView::new(raw, &interpretation);
    for (mode, chemistry) in [
        (AnalysisMode::Dna, ChemistryComparison::Dna),
        (AnalysisMode::MethDirectional, ChemistryComparison::C2T),
        (AnalysisMode::MethPbat, ChemistryComparison::G2A),
        (AnalysisMode::Meth, ChemistryComparison::C2T),
        (AnalysisMode::Meth, ChemistryComparison::G2A),
    ] {
        let ctx = fixture.context(mode);
        let arm = Arm {
            orientation: GenomicOrientation::Forward,
            chemistry,
        };
        let mut quality = [40; 10];
        if mode == AnalysisMode::Dna {
            quality[4] = 0;
        }
        let q = verify::Prepared::new(arm, query, &quality, &COSTS);
        let offset = ctx.reference.contigs()[1].base_offset;
        let ev = q.verify(ctx.reference, offset as i64).unwrap();
        let expected = if mode == AnalysisMode::Meth {
            residual::neutral_score(&q, offset as i64, &ev, ctx.reference)
        } else {
            20 - ev.cost as i32
        };
        for read_start in [[Some(0), None], [None, Some(9)]] {
            let source = emit::source(
                1,
                arm,
                vec![AlignedInterval {
                    length: 10,
                    read_start,
                    reference_start: 0,
                    op: AlignedOp::Match { certain: true },
                }],
            );
            assert_eq!(fragment::score(ctx, evidence, &[source]), expected);
        }
    }
}

#[test]
fn overlapping_paths_pay_once_for_each_physical_event() {
    use super::{emit, fragment, overlap, residual, Arm};
    use crate::fragment_record::{AlignedInterval, AlignedOp, ChemistryComparison};
    let genome = vec![b'A'; 500];
    let fixture = Fixture::new(&genome);
    let ctx = fixture.context(AnalysisMode::Dna);
    let batch = adapter_pair(&[b'A'; 100], &[b'T'; 100]);
    let raw = batch.fragment(0).unwrap();
    let interpretation = ctx.interpreter.interpret(raw);
    let evidence = FragmentEvidenceView::new(raw, &interpretation);
    let arm = Arm {
        orientation: GenomicOrientation::Forward,
        chemistry: ChemistryComparison::Dna,
    };
    let m = AlignedOp::Match { certain: true };
    let d = AlignedOp::Deletion;
    let ins = AlignedOp::Insertion;
    let path = |mate: usize, ops: &[(AlignedOp, u32)], split: bool| {
        let mut x = 0;
        let mut q = 0;
        let mut sources = vec![emit::source(1, arm, vec![])];
        for &(op, length) in ops {
            if split && q == 50 {
                sources.push(emit::source(1, arm, vec![]));
                x = 200;
            }
            let mut read_start = [None; 2];
            if op != d {
                read_start[mate] = Some(if mate == 0 { q } else { 99 - q });
                q += length;
            }
            sources.last_mut().unwrap().intervals.push(AlignedInterval {
                op,
                read_start,
                length,
                reference_start: x,
            });
            if op != ins {
                x += u64::from(length);
            }
        }
        emit::Hypothesis::new(0, sources)
    };
    let score = |ops: &[(AlignedOp, u32)], split| {
        let left = path(0, ops, split);
        let right = path(1, ops, split);
        let (length, sources) = overlap::merge(&left, &right).unwrap();
        assert_eq!(length, 100);
        assert_eq!(sources.len(), 1 + usize::from(split));
        fragment::score(ctx, evidence, &sources)
    };
    assert_eq!(score(&[(m, 50), (d, 1), (m, 50)], false), 400 - 8);
    assert_eq!(score(&[(m, 50), (ins, 1), (m, 49)], false), 400 - 4 - 8);
    assert_eq!(score(&[(m, 97)], false), 400 - 12 - 2 * residual::CLIP_OPEN);
    assert_eq!(
        score(&[(m, 25), (d, 1), (m, 50), (d, 1), (m, 25)], false),
        400 - 16
    );
    assert_eq!(
        score(&[(m, 50), (m, 50)], true),
        400 - residual::global_split(ctx.mode, ctx.reference.base_count())
    );
    let split = path(0, &[(m, 50), (m, 50)], true);
    let mut partial = path(1, &[(m, 50), (m, 50)], true);
    partial.sources.remove(0);
    assert!(overlap::merge(&split, &partial).is_none());
    let mut wing = path(1, &[(m, 100)], false);
    wing.sources[0].intervals[0].reference_start = 210;
    let (insert, joined) = overlap::merge(&split, &wing).unwrap();
    assert_eq!((insert, joined.len()), (160, 2));
    assert_eq!(joined[1].intervals[1].read_start, [Some(60), Some(99)]);
    partial
        .sources
        .push(path(1, &[(m, 50)], false).sources.remove(0));
    assert!(overlap::merge(&split, &partial).is_none());
    let mut shifted = path(1, &[(m, 50), (m, 50)], true);
    shifted.sources[0].intervals[0].length -= 1;
    assert!(overlap::merge(&split, &shifted).is_none());
    let mut short = path(1, &[(m, 19)], false);
    short.sources[0].intervals[0].read_start[1] = Some(18);
    assert!(overlap::merge(&path(0, &[(m, 19)], false), &short).is_none());
    assert!(overlap::merge(
        &path(0, &[(m, 100)], false),
        &path(1, &[(m, 50), (d, 1), (m, 50)], false)
    )
    .is_none());
}

#[test]
fn full_read_overlap_cannot_suppress_a_better_observed_separated_pair() {
    let a = random(150);
    let mut b = a.clone();
    b[75] = if a[75] == b'C' { b'A' } else { b'C' };
    let fixture = Fixture::new(&[&a[..], &[b'N'; 100], &b].concat());
    let input = fixture.input(&[(&a, &rc(&b))]);
    let mut records = Vec::new();
    run_captured_records(
        vec![input],
        fixture.context(AnalysisMode::Dna),
        config(),
        |captured| {
            records.push(captured.into_record());
            Ok(())
        },
    )
    .unwrap();
    assert_eq!(records.len(), 1);
    let record = &records[0];
    assert_eq!(record.physical.fragment_length, None);
    assert_eq!(record.sources.len(), 1);
    assert_eq!(record.sources[0].reference_range(), 0..400);
    assert!(record.mapq > 0);
}

#[test]
fn gapped_overlap_competes_with_a_clean_pair_on_another_contig() {
    let bases = random(400);
    let merged = &bases[..187];
    let left = &merged[..100];
    let right = &merged[87..];
    let mut decoy = merged.to_vec();
    decoy.remove(54);
    decoy[133] = crate::output::complement_base(decoy[133]);
    let origin = [left, &bases[200..365], right].concat();
    let fixture = Fixture::new(&[&decoy[..], b"\n>origin\n", &rc(&origin)].concat());
    let ctx = fixture.context(AnalysisMode::Dna);
    let batch = adapter_pair(left, &rc(right));
    let raw = batch.fragment(0).unwrap();
    let interpretation = ctx.interpreter.interpret(raw);
    let mut job = Job::new(raw, interpretation);
    let mut pipeline = Pipeline::default();
    pipeline
        .search(std::slice::from_mut(&mut job), ctx)
        .unwrap();
    let mut events = Events::default();
    let captured = pipeline.finish(job, ctx, 1000, &mut events).unwrap();
    let record = captured.as_record();
    assert!(events.alternative_geometry);
    assert_eq!(record.sources.len(), 1);
    let source = &record.sources[0];
    assert_eq!(source.contig_id, 2);
    assert_eq!(source.orientation, GenomicOrientation::Reverse);
    assert_eq!(source.reference_range(), 0..365);
    assert_eq!(
        captured.evidence().fragment.unwrap().best_score,
        crate::mapper::mapq::fixed_score(400)
    );
    // The measured gapped overlap trails the clean pair by nine nats.
    assert_eq!(record.mapq, 39);
}

#[test]
fn a_shorter_alignment_on_the_same_diagonal_still_disputes_the_last_cycle() {
    let dna = random(80);
    let f = Fixture::new(&dna);
    let mut read = dna[10..60].to_vec();
    read[49] = crate::output::complement_base(read[49]);
    let path = f.dir.path().join("read.fq");
    let mut quality = [b'I'; 50];
    quality[49] = b'+';
    fs::write(
        &path,
        [b"@read\n".as_slice(), &read, b"\n+\n", &quality, b"\n"].concat(),
    )
    .unwrap();
    run_captured_records(
        vec![FastqInput::single(path)],
        f.context(AnalysisMode::Dna),
        config(),
        |placed| {
            let record = placed.as_record();
            assert_eq!(record.mapq, 8);
            let source = &record.sources[0];
            assert_eq!(source.reference_range(), 10..59);
            assert_eq!(
                record.certain_coordinate(crate::input::ReadRole::R1, 49),
                None
            );
            assert_eq!(
                source.acceptance,
                Some(crate::fragment_record::BaseAcceptance::Shared(
                    std::iter::once(10..59).collect()
                ))
            );
            Ok(())
        },
    )
    .unwrap();
}

#[test]
fn sparse_separated_ends_keep_the_full_fragment_without_candidate_pruning() {
    let template = random(160);
    let fixture = Fixture::new(&template);
    let ctx = fixture.context(AnalysisMode::Dna);
    let batch = adapter_pair(&template[..75], &rc(&template[85..]));
    let raw = batch.fragment(0).unwrap();
    let mut pipeline = Pipeline::default();
    let mut job = Job::new(raw, ctx.interpreter.interpret(raw));
    pipeline
        .search(std::slice::from_mut(&mut job), ctx)
        .unwrap();
    let capture = pipeline
        .finish(job, ctx, 10, &mut Events::default())
        .unwrap();
    let record = capture.as_record();
    assert!(!record.search_limited);
    assert_eq!(record.sources.len(), 1);
    assert_eq!(record.sources[0].reference_range(), 0..160);
    assert_eq!(capture.evidence().fragment.unwrap().aligned_atoms, 150);
}

#[test]
fn separated_repeat_lists_have_a_unique_joint_placement_in_both_orders() {
    let raw = random(160);
    let mut filler = Vec::new();
    for (side, arm) in [&raw[..75], &raw[85..]].into_iter().enumerate() {
        for i in 0..320 {
            filler.extend(format!("\n>copy_{side}_{i}\n").bytes());
            filler.extend(arm);
        }
    }
    for last in [true, false] {
        let mut genome = vec![b'N'];
        if last {
            genome.extend_from_slice(&filler);
        }
        genome.extend_from_slice(b"\n>truth\n");
        genome.extend_from_slice(&raw);
        if !last {
            genome.extend_from_slice(&filler);
        }
        let f = Fixture::new(&genome);
        for mode in [
            AnalysisMode::Dna,
            AnalysisMode::MethDirectional,
            AnalysisMode::MethPbat,
        ] {
            for rev in [false, true] {
                let template = if rev { rc(&raw) } else { raw.clone() };
                let batch = adapter_pair(&template[..75], &rc(&template[85..]));
                let fragment = batch.fragment(0).unwrap();
                let ctx = f.context(mode);
                let interpretation = if mode == AnalysisMode::Dna {
                    ctx.interpreter.interpret(fragment)
                } else {
                    ctx.interpreter.interpret_meth(fragment)
                };
                let mut job = Job::new(fragment, interpretation);
                let mut pipeline = Pipeline::default();
                pipeline
                    .search(std::slice::from_mut(&mut job), ctx)
                    .unwrap();
                let mut events = Events::default();
                let placement = pipeline.finish(job, ctx, 10, &mut events).unwrap();
                let record = placement.as_record();
                assert!(events.long_postings && record.search_limited);
                assert_eq!(record.sources.len(), 1);
                let src = &record.sources[0];
                assert_eq!(f.reference.contigs()[src.contig_id as usize].name, "truth");
                assert_eq!(src.reference_range(), 0..160);
                assert_eq!(src.intervals.len(), 2);
                assert!(src.intervals.iter().all(|i| i.is_match() && i.length == 75));
                assert_eq!(placement.evidence().fragment.unwrap().aligned_atoms, 150);
                assert!(!record.equal_best_distinct_identity);
                assert!(record.mapq >= 20);
            }
        }
    }
}

#[test]
fn directional_and_pbat_decisions_are_invariant_to_conversion_through_a_junction() {
    let genome = random(720);
    let f = Fixture::new(&genome);
    for (mode, from, to) in [
        (AnalysisMode::MethDirectional, b'C', b'T'),
        (AnalysisMode::MethPbat, b'G', b'A'),
    ] {
        let ctx = f.context(mode);
        for template in [
            &genome[50..230],
            &genome[50..330],
            &[&genome[50..125], &genome[480..585]].concat()[..],
        ] {
            let outcomes = [from, to].map(|state| {
                let read = template
                    .iter()
                    .map(|&x| if x == from { state } else { x })
                    .collect::<Vec<_>>();
                let batch = adapter_pair(&read[..110], &rc(&read[read.len() - 110..]));
                let raw = batch.fragment(0).unwrap();
                let mut job = Job::new(raw, ctx.interpreter.interpret_meth(raw));
                let mut pipeline = Pipeline::default();
                pipeline
                    .search(std::slice::from_mut(&mut job), ctx)
                    .unwrap();
                let placed = pipeline
                    .finish(job, ctx, 1000, &mut Events::default())
                    .unwrap();
                let r = placed.as_record();
                assert!(!r.sources.is_empty());
                (
                    r.sources.clone(),
                    r.physical,
                    r.mapq,
                    r.equal_best_distinct_identity,
                    r.search_limited,
                    placed.evidence().fragment,
                )
            });
            assert_eq!(outcomes[0], outcomes[1], "{mode:?}");
        }
    }
}

#[test]
fn dna_verification_and_affine_profiles_agree_on_iupac_bases() {
    use super::{banded_sw, pipeline::COSTS, verify::Prepared, Arm};
    use crate::fragment_record::ChemistryComparison::Dna;

    let alphabet = b"ACGTRYSWKMBDHVN";
    let supports = [
        "A", "C", "G", "T", "AG", "CT", "CG", "AT", "GT", "AC", "CGT", "AGT", "ACT", "ACG", "",
    ];
    let fixture = Fixture::new(alphabet);
    let start = fixture.reference.contigs()[1].base_offset;
    for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
        let arm = Arm {
            orientation,
            chemistry: Dna,
        };
        for (&q, subset) in alphabet.iter().zip(supports) {
            let raw = match orientation {
                GenomicOrientation::Forward => q,
                GenomicOrientation::Reverse => {
                    crate::output::complement_base(q).to_ascii_lowercase()
                }
            };
            let query = Prepared::new(arm, &[raw], &[40], &COSTS);
            let profile = banded_sw::Profile::new(&query);
            for (i, &r) in alphabet.iter().enumerate() {
                let matches = subset.as_bytes().contains(&r);
                let evidence = query
                    .verify(&fixture.reference, (start + i as u64) as i64)
                    .unwrap();
                assert_eq!(evidence.mismatches[0], u64::from(!matches), "{q} vs {r}");
                assert_eq!(
                    profile.bases()[0] & banded_sw::convert(r, Dna) != 0,
                    matches
                );
            }
        }
    }
}

#[test]
fn a_partial_dna_call_keeps_its_support_across_a_deletion() {
    use super::{
        banded_sw::{self, Band, Profile},
        pipeline::COSTS,
        verify::Prepared,
        Arm,
    };
    use crate::fragment_record::ChemistryComparison::Dna;
    let mut genome = random(300);
    genome[90] = b'A';
    let mut read = [&genome[50..143], &genome[146..153]].concat();
    let reference: Vec<_> = genome[50..153]
        .iter()
        .map(|&b| banded_sw::convert(b, Dna))
        .collect();
    let arm = Arm {
        orientation: GenomicOrientation::Forward,
        chemistry: Dna,
    };
    for (base, score) in [(b'A', 188), (b'R', 188), (b'Y', 180)] {
        read[40] = base;
        let query = Prepared::new(arm, &read, &[40; 100], &COSTS);
        let trace = Band::align(&Profile::new(&query), &reference, 0, 0, &mut Vec::new()).unwrap();
        assert_eq!(
            (trace.read, trace.reference, trace.score),
            (0..100, 0..103, score)
        );
    }
}
