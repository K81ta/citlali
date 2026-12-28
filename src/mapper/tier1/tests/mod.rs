use super::*;
use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
use crate::fragment_record::{AnalysisMode, PhysicalResolution};
use crate::input::{FastqInput, InputReader};
use crate::mapper::runtime::run_captured_records;
use std::fs;

impl Scratch {
    fn probe(
        &mut self,
        evidence: FragmentEvidenceView<'_, '_>,
        context: MapperRunContext<'_>,
        config: RuntimeConfig,
        memory: &MemoryBudget,
        reserve: usize,
    ) -> Result<Option<Hit>, MapperError> {
        Ok(
            match self.search(evidence, context, config, memory, reserve)? {
                Probe::Accepted(hit) => Some(hit),
                Probe::Fallback | Probe::Refine(_) | Probe::Limited(_) => None,
            },
        )
    }
}

fn config(context: MapperRunContext<'_>) -> RuntimeConfig {
    let policy =
        ProductionMappingPolicy::for_reference(context.mode, context.reference.base_count());
    RuntimeConfig {
        worker_count: 1,
        input_batch_byte_target: 128,
        memory_budget_bytes: 64 << 20,
        score_policy: policy.score,
        search_policy: super::super::policy::SearchPolicy {
            validity_floor: policy.validity_floor,
            ..Default::default()
        },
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
        .map(|&b| oriented_base(b, true))
        .collect()
}

fn pack(bases: &[u8]) -> Vec<u8> {
    let code = |b| crate::reference::base_code(b).unwrap();
    bases
        .chunks(2)
        .map(|p| (code(p[0]) << 4) | p.get(1).copied().map_or(0, code))
        .collect()
}

#[test]
fn packed_segments_match_scalar_exhaustive_clipping() {
    let mut stream = Stream::new();
    for space in SearchSpace::ALL {
        for len in 64..80 {
            for offset in [0, 1] {
                let mut reference = random(len + offset);
                let mut read = reference[offset..].to_vec();
                for i in (0..len).step_by(7).chain(0..4).chain(len - 5..len) {
                    read[i] = oriented_base(read[i], true);
                }
                // Exercise each conversion and its disallowed reverse outside the clips.
                reference[offset + 30..offset + 34].copy_from_slice(b"CTGA");
                read[30..34].copy_from_slice(b"TCAG");
                stream.prepare(&read, false, space);
                let arm = stream.score(&pack(&reference), offset as u64).unwrap();
                let mut best = (i32::MIN, 0, [0; 2]);
                for right in (0..=20).rev() {
                    for left in 0..=20 {
                        let mm = (left..len - right)
                            .filter(|&p| {
                                let (query, target) = (read[p], reference[offset + p]);
                                query != target
                                    && !matches!(
                                        (space, query, target),
                                        (SearchSpace::C2t, b'T', b'C')
                                            | (SearchSpace::G2a, b'A', b'G')
                                    )
                            })
                            .count();
                        let score = (len - left - right) as i32
                            - 11 * mm as i32
                            - 14 * (i32::from(left > 0) + i32::from(right > 0));
                        if score > best.0 {
                            best = (score, mm, [left, right]);
                        }
                    }
                }
                assert_eq!((arm.score, arm.mm, arm.clips), best);
                reference[offset + len - 1] = b'N';
                assert!(stream.score(&pack(&reference), offset as u64).is_none());
            }
        }
    }
}

#[test]
fn clipping_stops_at_twenty_on_both_ends() {
    for errors in [20, 21] {
        let mut stream = Stream::new();
        let mut bases = [b'A'; 100];
        bases[..errors].fill(b'C');
        bases[100 - errors..].fill(b'C');
        stream.prepare(&bases, false, SearchSpace::Dna);
        let arm = stream.score(&[0x11; 50], 0).unwrap();
        assert_eq!(arm.clips, [20, 20]);
        assert_eq!(arm.mm, 2 * (errors - 20));
    }
}

#[test]
fn all_competitors_count_before_arm_and_visibility_thresholds() {
    let query = Query {
        bases: [0; 512],
        blocks: ReadRole::ALL.map(|role| ObservedBlock {
            role,
            start: 0,
            end: 100,
        }),
        union: None,
    };
    let candidate = |score, mm| Candidate {
        orientation: GenomicOrientation::Forward,
        comparison: ComparisonPolicy::Dna,
        contig: 0,
        arms: [
            Arm {
                score,
                mm,
                len: 100,
                ..Default::default()
            },
            Arm::default(),
        ],
    };
    let mut ranking = Ranking::default();
    ranking.observe(candidate(25, 3));
    ranking.observe(candidate(-5, 12));
    assert!(ranking.winner(2, 0, &query).is_none());
    assert!(ranking.winner(3, 0, &query).is_some());
    assert!(ranking.winner(3, 25 * HALF_NAT, &query).is_none());
    ranking.observe(candidate(-4, 12));
    assert_eq!(ranking.winner(6, 0, &query).unwrap().margin, 29);
    for (score, mm, ok) in [(24, 0, false), (25, 10, true), (25, 11, false)] {
        let mut ranking = Ranking::default();
        ranking.observe(candidate(score, mm));
        assert_eq!(ranking.winner(3, 0, &query).is_some(), ok);
    }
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
fn complete_window_uses_whole_prefix_or_rolls_back() {
    let mut bases = vec![b'A'; 200];
    bases.extend_from_slice(b"CCCCCCCC");
    let fixture = Fixture::new(&bases);
    let index = fixture
        .indexes
        .iter()
        .find(|i| i.space() == SearchSpace::Dna)
        .unwrap();
    let bucket = index.bucket(0);
    assert!(bucket.len() > CAP);
    assert_eq!(bucket.right_prefix(0, 0, CAP).len(), bucket.len());
    assert!(bucket.right_prefix(0, 8, CAP).len() > CAP);
    assert_eq!(bucket.right_prefix(0x5555_0000, 8, CAP).len(), 1);
    assert!(bucket.right_prefix(0x0002_0000, 8, CAP).is_empty());
    let mut stream = Stream::new();
    stream.prepare(&[b'A'; 100], false, SearchSpace::Dna);
    assert!(stream
        .window(index, 0, 16, fixture.reference.base_count())
        .unwrap());
    assert_eq!(stream.complete, 0);
    assert!(stream.starts.is_empty());
}

#[test]
fn overlap_uses_higher_quality_then_first_mate() {
    let bases = random(100);
    let fixture = Fixture::new(&bases);
    let mut second = rc(&bases);
    second[59] = oriented_base(second[59], true);
    let input = fixture.input(&[(&bases, &second)]);
    let path = fixture.dir.path().join("one.fq");
    let mut bytes = fs::read(&path).unwrap();
    let q = bytes.len() - 101 + 40;
    for (quality, expected) in [(b'I', bases[40]), (b'!', oriented_base(second[59], true))] {
        bytes[q] = quality;
        fs::write(&path, &bytes).unwrap();
        let batch = InputReader::new(vec![input.clone()], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = fixture
            .context(AnalysisMode::Dna)
            .interpreter
            .interpret(raw);
        let query = Query::new(FragmentEvidenceView::new(raw, &interpretation)).unwrap();
        assert_eq!(query.union, Some(0..100));
        assert_eq!(query.bases[40], expected);
    }
}

fn route_fixture() -> (Fixture, crate::input::InputBatch) {
    // Avoid incidental seed matches so only the allowed chemistries compete.
    let bases = &random(407)[7..];
    let fixture = Fixture::new(bases);
    let mate = rc(&bases[300..400]);
    let batch = InputReader::new(vec![fixture.input(&[(&bases[50..150], &mate)])], 4096)
        .unwrap()
        .next_batch()
        .unwrap()
        .unwrap();
    (fixture, batch)
}

#[test]
fn close_rivals_defer_by_policy_but_ties_settle_at_zero_mapq() {
    let (fixture, batch) = route_fixture();
    let raw = batch.fragment(0).unwrap();
    let context = fixture.context(AnalysisMode::Meth);
    let interpretation = context.interpreter.interpret(raw);
    let evidence = FragmentEvidenceView::new(raw, &interpretation);
    let query = Query::new(evidence).unwrap();
    let memory = MemoryBudget::new(64 << 20).unwrap();
    let hit = Scratch::default()
        .probe(evidence, context, config(context), &memory, 0)
        .unwrap()
        .unwrap();
    for (comparison, threshold) in [(hit.best.comparison, 30), (ComparisonPolicy::Dna, 14)] {
        let mut best = hit.best;
        best.comparison = comparison;
        let mut ranking = Ranking::default();
        ranking.observe(best);
        assert!(ranking.winner(2, 0, &query).is_some());
        for lead in (1..=42).rev() {
            let mut rival = best;
            rival.arms[0].start += 1;
            rival.arms[0].score -= lead;
            ranking.observe(rival);
            assert_eq!(
                ranking.winner(2, 0, &query).is_some(),
                lead >= threshold,
                "lead {lead}"
            );
        }
        let mut tied = best;
        tied.arms[0].start += 1;
        ranking.observe(tied);
        let winner = ranking.winner(2, 0, &query).unwrap();
        assert_eq!(winner.capture(evidence).as_record().mapq, 0);
    }
}

#[test]
fn every_allowed_route_competes_even_at_identical_coordinates() {
    let (fixture, batch) = route_fixture();
    let raw = batch.fragment(0).unwrap();
    let memory = MemoryBudget::new(64 << 20).unwrap();
    let mut scratch = Scratch::default();
    for mode in [
        AnalysisMode::MethDirectional,
        AnalysisMode::MethPbat,
        AnalysisMode::Meth,
        AnalysisMode::Dna,
    ] {
        let context = fixture.context(mode);
        let interpretation = context.interpreter.interpret(raw);
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        let hit = scratch
            .probe(evidence, context, config(context), &memory, 0)
            .unwrap()
            .unwrap();
        let tied = mode == AnalysisMode::Meth;
        if tied {
            assert_eq!(hit.margin, 0);
        } else {
            assert_eq!(hit.best.orientation, GenomicOrientation::Forward);
            assert_eq!(hit.best.arms[0].start, 50);
            assert_eq!(hit.best.arms[1].start, 300);
            assert_eq!(hit.margin, 20);
        }
        let captured = hit.capture(evidence);
        let record = captured.as_record();
        let source = &record.sources[0];
        let scores = captured.evidence().fragment.unwrap();
        assert_eq!(scores.source_score, None);
        assert_eq!(scores.validity_floor, None);
        assert_eq!(scores.support_cap, scores.aligned_atoms.min(60) as u8);
        assert_eq!(
            scores.best_competitor_score == Some(scores.best_score),
            tied
        );
        assert!(record.search_limited);
        assert_eq!(record.equal_best_distinct_identity, tied);
        assert_eq!(source.tied, tied);
        assert_eq!(record.mapq, if tied { 0 } else { 33 });
        assert_eq!(source.mapq, record.mapq);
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
    let input = fixture.input(&[(left, &right), (&right, left)]);
    let batch = InputReader::new(vec![input], 4096)
        .unwrap()
        .next_batch()
        .unwrap()
        .unwrap();
    let memory = MemoryBudget::new(64 << 20).unwrap();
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
        assert_eq!(evidence.physical_overlap(), None);
        let hit = Scratch::default()
            .probe(evidence, context, config(context), &memory, 0)
            .unwrap()
            .unwrap();
        let captured = hit.capture(evidence);
        assert_eq!(captured.evidence().sources.len(), 1);
        let record = captured.into_record();
        assert_eq!(
            record.physical.resolution,
            PhysicalResolution::ReferenceSupported
        );
        assert_eq!(record.physical.fragment_length, Some(192));
        let source = &record.sources[0];
        assert_eq!(source.intervals.len(), 3);
        assert_eq!(source.intervals[1].length, 8);
        assert!(source.intervals[1].read_start.iter().all(Option::is_some));
        assert_eq!(
            source.reference_range(),
            if raw.ordinal() == 0 { 33..217 } else { 35..219 }
        );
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
        assert_eq!(*decoded, record);
        let projected = consumer.projector().project(&decoded).unwrap();
        assert_eq!(projected.len(), 2);
        assert_eq!(projected, consumer.projector().project(&record).unwrap());
    }
    assert!(reader.next_record().unwrap().is_none());
}

#[test]
fn mixed_fast_and_fallback_records_are_independent_of_workers_budget_and_batches() {
    let bases = random(512);
    let fixture = Fixture::new(&bases);
    let context = fixture.context(AnalysisMode::Dna);
    let right = rc(&bases[300..400]);
    let overlap = rc(&bases[100..200]);
    let mut clipped = bases[50..150].to_vec();
    for base in &mut clipped[..6] {
        *base = oriented_base(*base, true);
    }
    let pairs = [
        (&bases[50..150], right.as_slice()),
        (b"NNNNNN", b"NNNNNN"),
        (&bases[50..150], &overlap),
        (&clipped, &right),
    ]
    .repeat(6);
    let source = fixture.input(&pairs);
    let mut expected = None;
    for (workers, memory, batch) in [
        (1, 4 << 20, 1),
        (2, 64 << 20, 128),
        (8, 64 << 20, 128),
        (8, 4 << 20, 24576),
        (8, 64 << 20, 24576),
    ] {
        let mut runtime = config(context);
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
        assert_eq!(records[0].mapq, 33);
        assert!(records[1].sources.is_empty());
        assert_eq!(
            records[2].physical.resolution,
            PhysicalResolution::DirectOverlap
        );
        assert_eq!(records[2].mapq, 33);
        let first = &records[3].sources[0].intervals[0];
        assert_eq!(first.read_start, [Some(6), None]);
        assert_eq!(first.length, 94);
        assert_eq!(first.reference_start, 56);
        assert_eq!(&records, expected.get_or_insert_with(|| records.clone()));
    }
}

#[test]
fn join_includes_overlaps_and_gap_limit_and_never_truncates_competition() {
    let fixture = Fixture::new(&random(500));
    let mut group = [Stream::new(), Stream::new()];
    group[0].len = 100;
    group[0].starts.push(10);
    group[1].starts.extend([9, 10, 109, 110, 115, 116]);
    let mut joined = Vec::new();
    assert!(append_joins(
        &group,
        5,
        &fixture.reference,
        &mut joined,
        LIMIT
    ));
    assert_eq!(joined, [[10, 10], [10, 109], [10, 110], [10, 115]]);
    joined.clear();
    assert!(!append_joins(&group, 5, &fixture.reference, &mut joined, 3));
    joined.clear();
    assert!(append_joins(&group, 0, &fixture.reference, &mut joined, 3));
    assert_eq!(joined.len(), 3);
}

#[test]
fn retry_recovers_inner_seeds_and_preserves_the_outer_starts() {
    let bases = random(500);
    let fixture = Fixture::new(&bases);
    let context = fixture.context(AnalysisMode::Dna);
    let mut first = bases[50..150].to_vec();
    for i in [1, 40, 90] {
        first[i] = oriented_base(first[i], true);
    }
    let right = rc(&bases[300..400]);
    let batch = InputReader::new(vec![fixture.input(&[(&first, &right)])], 4096)
        .unwrap()
        .next_batch()
        .unwrap()
        .unwrap();
    let raw = batch.fragment(0).unwrap();
    let interpretation = context.interpreter.interpret(raw);
    let evidence = FragmentEvidenceView::new(raw, &interpretation);
    let mut scratch = Scratch::default();
    let memory = MemoryBudget::new(1 << 20).unwrap();
    let hit = scratch
        .probe(evidence, context, config(context), &memory, 0)
        .unwrap()
        .unwrap();
    assert_eq!(hit.best.arms[0].mm, 3);
    assert_eq!(hit.best.arms[0].start, 50);
    assert_eq!(hit.best.arms[1].start, 300);
    assert!(scratch.streams.iter().all(|s| s.complete == 6));
    let captured = hit.capture(evidence);
    assert_eq!(captured.as_record().mapq, 60);
    assert_eq!(captured.as_record().sources[0].mapq, 60);
    assert_eq!(
        scratch.streams[1]
            .starts
            .iter()
            .filter(|&&x| x == 303)
            .count(),
        1
    );
}

#[test]
fn stream_preparation_matches_each_oriented_base() {
    let mut stream = Stream::new();
    for space in SearchSpace::ALL {
        for reverse in [true, false] {
            for len in (1..=2 * MAX_READ).rev() {
                let read: Vec<_> = b"ACGTgtca".iter().copied().cycle().take(len).collect();
                stream.prepare(&read, reverse, space);
                for i in 0..len {
                    let raw = read[if reverse { len - 1 - i } else { i }];
                    let base = oriented_base(raw, reverse);
                    assert_eq!(stream.digits[i], space.digit(base).unwrap());
                    let mask = (stream.accepted[i / 16] >> (60 - 4 * (i % 16))) & 15;
                    for target in *b"ACGT" {
                        let allowed = base == target
                            || matches!(
                                (space, base, target),
                                (SearchSpace::C2t, b'T', b'C') | (SearchSpace::G2a, b'A', b'G')
                            );
                        assert_eq!(mask & u64::from(base_code(target).unwrap()) != 0, allowed);
                    }
                }
                if len % 16 != 0 {
                    assert_eq!(stream.accepted[len / 16] << (4 * (len % 16)), 0);
                }
            }
        }
    }
}

#[test]
fn clipping_matches_every_end_mismatch_pattern() {
    for mask in 0..1u32 << CLIP {
        let mut bits = [0u128; 2];
        let mut expected = [(0, 0, 0); 2];
        let mut removed = 0;
        for p in 0..CLIP {
            if mask & (1 << p) != 0 {
                removed += 1;
                bits[0] |= 1 << (4 * (CLIP - 1 - p));
                bits[1] |= 1 << (4 * p);
            }
            let gain = 11 * removed as i32 - (p + 1) as i32 - 14;
            for (side, best) in expected.iter_mut().enumerate() {
                if gain > best.2 || (side == 1 && gain == best.2) {
                    *best = (p + 1, removed, gain);
                }
            }
        }
        for side in 0..2 {
            assert_eq!(best_clip(bits[side], side == 1), expected[side], "{mask:x}");
        }
    }
}

fn directional_hit(
    reference: &[u8],
    fragment: &[u8],
) -> crate::fragment_record::CapturedFragmentRecord {
    let fixture = Fixture::new(reference);
    let mate = rc(&fragment[fragment.len() - 100..]);
    let batch = InputReader::new(vec![fixture.input(&[(&fragment[..100], &mate)])], 4096)
        .unwrap()
        .next_batch()
        .unwrap()
        .unwrap();
    let raw = batch.fragment(0).unwrap();
    let context = fixture.context(AnalysisMode::MethDirectional);
    let interpretation = context.interpreter.interpret(raw);
    let evidence = FragmentEvidenceView::new(raw, &interpretation);
    let hit = Scratch::default()
        .probe(
            evidence,
            context,
            config(context),
            &MemoryBudget::new(64 << 20).unwrap(),
            0,
        )
        .unwrap()
        .unwrap();
    assert!(hit.rivals > 0);
    hit.capture(evidence)
}

#[test]
fn converted_pair_veto_preserves_ordinary_placement_on_both_strands() {
    for reverse in [false, true] {
        let mut fragment = random(260);
        let mut other = fragment.clone();
        for p in [30, 45, 60] {
            fragment[p] = b'C';
            other[p] = b'T';
        }
        let orient = |bases: &[u8]| if reverse { rc(bases) } else { bases.to_vec() };
        for opposite in [false, true] {
            let rival = if opposite {
                rc(&orient(&other))
            } else {
                orient(&other)
            };
            let reference = [orient(&fragment), vec![b'N'; 1200], rival].concat();
            let captured = directional_hit(&reference, &fragment);
            let record = captured.as_record();
            let source = &record.sources[0];
            assert_eq!(record.mapq, 33);
            assert_eq!(source.mapq, 33);
            assert_eq!(source.orientation == GenomicOrientation::Reverse, reverse);
            assert_eq!(
                source.intervals.iter().map(|i| i.reference_start).min(),
                Some(0)
            );
            assert!(source.state_dependent);
            assert!(source.acceptance.is_none());
            assert!(!source.has_shared_coordinates);
        }
    }
}

#[test]
fn scored_bases_beside_a_clip_can_make_placement_state_dependent() {
    for right in [false, true] {
        let mut winner = random(260);
        winner[16..20].fill(b'A');
        winner[20..23].fill(b'C');
        let mut rival = winner.clone();
        rival[20..23].fill(b'T');
        let mut read = winner.clone();
        read[16..20].fill(b'G');
        if right {
            winner.reverse();
            rival.reverse();
            read.reverse();
        }
        for reverse in [false, true] {
            let orient = |bases: &[u8]| if reverse { rc(bases) } else { bases.to_vec() };
            let reference = [orient(&winner), vec![b'N'; 1200], orient(&rival)].concat();
            let captured = directional_hit(&reference, &read);
            let record = captured.as_record();
            let source = &record.sources[0];
            assert_eq!(record.mapq, 33);
            assert_eq!(source.mapq, 33);
            assert_eq!(source.orientation == GenomicOrientation::Reverse, reverse);
            // Scoring clips 20 bases. Reporting also drops all three markers.
            let clipped = source.intervals.iter().find(|i| i.length == 77).unwrap();
            assert_eq!(
                clipped.reference_start,
                if right ^ reverse { 160 } else { 23 }
            );
            assert!(source.state_dependent);
            assert!(source.acceptance.is_none());
        }
    }
}

#[test]
fn converted_pair_preserves_only_the_mate_fixed_across_close_rivals() {
    use crate::fragment_record::BaseAcceptance;
    let mut fragment = random(260);
    let mut other = fragment[..100].to_vec();
    for p in [30, 45, 60] {
        fragment[p] = b'C';
        other[p] = b'T';
    }
    let reference = [other, fragment.clone()].concat();
    let captured = directional_hit(&reference, &fragment);
    let source = &captured.as_record().sources[0];
    assert!(!source.state_dependent);
    assert!(!source.has_shared_coordinates);
    assert!(
        matches!(&source.acceptance,Some(BaseAcceptance::Shared(ranges)) if ranges.len()==1 && ranges[0]==(260..360))
    );
}

#[test]
fn merged_query_keeps_clipped_bases_and_reference_t_variants() {
    use crate::mapper::align::MethConversion;
    let mut reference = random(100);
    reference[..5].copy_from_slice(b"CCCTC");
    let fixture = Fixture::new(&reference);
    let mut query = Query {
        bases: [b'C'; 2 * MAX_READ],
        blocks: ReadRole::ALL.map(|role| ObservedBlock {
            role,
            start: 0,
            end: 100,
        }),
        union: Some(0..100),
    };
    let hit = Hit {
        best: Candidate {
            orientation: GenomicOrientation::Forward,
            comparison: ComparisonPolicy::Meth(MethConversion::C2T),
            contig: 1,
            arms: [
                Arm {
                    len: 100,
                    clips: [5, 0],
                    ..Default::default()
                },
                Arm::default(),
            ],
        },
        blocks: query.blocks,
        union: query.union.clone(),
        margin: 20,
        rivals: 1,
        shared_arms: [true; 2],
    };
    assert!(hit
        .convert_retained(&mut query, &fixture.reference)
        .unwrap());
    assert_eq!(&query.bases[..5], b"CCTCT");
}

#[test]
fn converted_rival_reoptimizes_clipping_before_testing_the_margin() {
    let mut fragment = random(260);
    fragment[..4].copy_from_slice(b"AACC");
    fragment[30] = b'C';
    fragment[45] = b'C';
    for (prefix, veto) in [(b"GATT", true), (b"GGTT", false)] {
        let mut other = fragment.clone();
        other[..4].copy_from_slice(prefix);
        other[30] = b'T';
        other[45] = b'T';
        // The original rival clips its left end. After conversion it either
        // pays one mismatch (11 half-nats) or clips two bases (16 half-nats).
        let reference = [fragment.clone(), vec![b'N'; 1200], other].concat();
        let captured = directional_hit(&reference, &fragment);
        let source = &captured.as_record().sources[0];
        assert_eq!(source.state_dependent, veto);
        assert_eq!(source.acceptance.is_none(), veto);
    }
}

#[test]
fn winner_spacing_uses_reported_inner_ends() {
    let bases = random(450);
    let fixture = Fixture::new(&bases);
    let memory = MemoryBudget::new(64 << 20).unwrap();
    for (mode, clip) in [(AnalysisMode::Dna, 4), (AnalysisMode::MethDirectional, 7)] {
        let mut context = fixture.context(mode);
        // The inferred fragments extend past both reads, so this trim has no effect.
        context.interpreter = context
            .interpreter
            .with_trim_lengths_3p([10; 2], crate::fragment::End3p::Fragment);
        for start in [210, 196, 200 - 2 * clip, 198 - 2 * clip] {
            let mut left = bases[100..200].to_vec();
            let mut right = rc(&bases[start..start + 100]);
            for base in left[96..].iter_mut().chain(&mut right[96..]) {
                *base = oriented_base(*base, true);
            }
            let input = fixture.input(&[(&left, &right), (&right, &left)]);
            let batch = InputReader::new(vec![input], 4096)
                .unwrap()
                .next_batch()
                .unwrap()
                .unwrap();
            for (raw, orientation) in batch
                .fragments()
                .zip([GenomicOrientation::Forward, GenomicOrientation::Reverse])
            {
                let interpretation = context.interpreter.interpret(raw);
                let evidence = FragmentEvidenceView::new(raw, &interpretation);
                assert_eq!(evidence.physical_overlap(), None);
                let mut config = config(context);
                let gap = (start + clip).saturating_sub(200 - clip) as u64;
                config.search_policy.max_mate_gap = gap;
                let mut scratch = Scratch::default();
                let hit = scratch
                    .probe(evidence, context, config, &memory, 0)
                    .unwrap()
                    .unwrap();
                assert_eq!(hit.best.orientation, orientation);
                assert!(hit.union.is_none());
                let [a, b] = hit.best.arms;
                assert_eq!((a.start, b.start), (100, start as u64));
                assert_eq!((a.clips, b.clips), ([0, clip], [clip, 0]));
                if gap > 0 {
                    config.search_policy.max_mate_gap = gap - 1;
                    assert!(
                        scratch
                            .probe(evidence, context, config, &memory, 0)
                            .unwrap()
                            .is_none(),
                        "{mode:?} {orientation:?} start={start} gap={gap}"
                    );
                }
            }
        }
    }
}

fn two_copy_reference(offset: usize) -> Vec<u8> {
    let mut bases = random(900);
    bases.copy_within(100..200, 600);
    for base in &mut bases[600 + offset..602 + offset] {
        *base = oriented_base(*base, true);
    }
    bases
}

#[test]
fn winner_inferred_length_cannot_select_either_copy() {
    let bases = two_copy_reference(96);
    assert_eq!(&bases[100..195], &bases[600..695]);
    let fixture = Fixture::new(&bases);
    let memory = MemoryBudget::new(64 << 20).unwrap();
    let context = fixture.context(AnalysisMode::Dna);
    let mut config = config(context);
    config.search_policy.max_mate_gap = 0;
    let mut unexpected = Vec::new();
    for start in [100, 600] {
        let long = &bases[start..start + 100];
        let mut short = rc(&long[..95]);
        // Prevent direct overlap detection without distinguishing the copies.
        for base in &mut short[40..42] {
            *base = oriented_base(*base, true);
        }
        let input = fixture.input(&[(long, &short), (&short, long)]);
        let batch = InputReader::new(vec![input], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        for (raw, orientation) in batch
            .fragments()
            .zip([GenomicOrientation::Forward, GenomicOrientation::Reverse])
        {
            let interpretation = context.interpreter.interpret(raw);
            let evidence = FragmentEvidenceView::new(raw, &interpretation);
            assert_eq!(evidence.extent(), FragmentExtent::Open);
            let mask = evidence.trim_mask(Some(95));
            assert_eq!(ReadRole::ALL.map(|role| mask.range(role)), [0..95, 0..95]);
            let hit = Scratch::default()
                .probe(evidence, context, config, &memory, 0)
                .unwrap();
            if hit.is_some() {
                unexpected.push((start, orientation));
            }
        }
    }
    assert!(
        unexpected.is_empty(),
        "excluded bases selected {unexpected:?}"
    );
}

#[test]
fn winner_fragment_trim_cannot_select_either_copy() {
    let bases = two_copy_reference(90);
    let fixture = Fixture::new(&bases);
    let memory = MemoryBudget::new(64 << 20).unwrap();
    for (first, second) in [(100, 600), (600, 100)] {
        let r1 = &bases[first..first + 100];
        let r2 = rc(&bases[second..second + 100]);
        let input = fixture.input(&[(r1, &r2), (&r2, r1)]);
        let batch = InputReader::new(vec![input], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        // Swap the mates and their trim settings to exercise the reverse route.
        for (raw, orientation) in batch
            .fragments()
            .zip([GenomicOrientation::Forward, GenomicOrientation::Reverse])
        {
            let oriented = |a, b| {
                if orientation == GenomicOrientation::Forward {
                    [a, b]
                } else {
                    [b, a]
                }
            };
            for trim in [0, 10] {
                let mut context = fixture.context(AnalysisMode::Dna);
                context.interpreter = context
                    .interpreter
                    .with_primer_lengths(oriented(0, 10))
                    .with_trim_lengths_3p(oriented(trim, 0), crate::fragment::End3p::Fragment);
                let interpretation = context.interpreter.interpret(raw);
                let evidence = FragmentEvidenceView::new(raw, &interpretation);
                assert_eq!(evidence.physical_overlap(), None);
                let mut config = config(context);
                config.search_policy.max_mate_gap = 0;
                let hit = Scratch::default()
                    .probe(evidence, context, config, &memory, 0)
                    .unwrap();
                if trim == 0 {
                    let hit = hit.unwrap();
                    assert!(hit.margin > 0);
                    assert_eq!(hit.best.orientation, orientation);
                    assert_eq!(hit.best.arms.map(|a| a.start), [first as u64; 2]);
                    assert_eq!(
                        hit.capture(evidence).as_record().physical.fragment_length,
                        Some(100)
                    );
                } else {
                    let mask = evidence.trim_mask(Some(100));
                    assert_eq!(
                        ReadRole::ALL.map(|role| mask.range(role)),
                        oriented(0, 10).map(|start| u64::from(start)..u64::from(start) + 90)
                    );
                    assert_eq!(&r1[..90], rc(&r2[10..]));
                    assert!(hit.is_none(), "excluded bases selected copy at {first}");
                }
            }
        }
    }
}

#[test]
fn shifted_clips_keep_all_supported_offsets_on_both_arms_within_the_contig() {
    // Alternating bases admit either odd displacement, except beyond the ends.
    let bases = b"AC".repeat(100);
    let fixture = Fixture::new(&bases);
    let read = b"CA".repeat(50);
    let candidate = Candidate {
        orientation: GenomicOrientation::Forward,
        comparison: ComparisonPolicy::Dna,
        contig: 1,
        arms: [
            Arm {
                len: 100,
                clips: [15, 0],
                ..Arm::default()
            },
            Arm {
                start: 100,
                len: 100,
                clips: [0, 15],
                ..Arm::default()
            },
        ],
    };
    let [left, right] = candidate
        .clip_shifts(&[&read, &read], &fixture.reference)
        .unwrap()
        .unwrap();
    assert_eq!(left.offsets().collect::<Vec<_>>(), [1, 3]);
    assert_eq!(right.offsets().collect::<Vec<_>>(), [-3, -1]);
}

#[test]
fn shifted_clip_hands_off_the_original_reverse_arms() {
    use crate::mapper::discovery::{
        admit_candidate_discovery, discover_candidate_windows_admitted,
    };

    let bases = random(500);
    let fixture = Fixture::new(&bases);
    let context = fixture.context(AnalysisMode::Dna);
    let memory = MemoryBudget::new(64 << 20).unwrap();
    let mut scratch = Scratch::default();
    for (end, arm_count) in [(210, 1), (330, 2)] {
        let mut fragment = bases[50..end].to_vec();
        fragment.drain(18..20);
        let right = rc(&fragment[fragment.len() - 100..]);
        let input = fixture.input(&[(&right, &fragment[..100])]);
        let batch = InputReader::new(vec![input], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = context.interpreter.interpret(raw);
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        let Probe::Refine(Verified([Some((left, shifts)), right, None, None])) = scratch
            .search(evidence, context, config(context), &memory, 0)
            .unwrap()
        else {
            panic!("expected the verified DNA placement");
        };
        assert_eq!(left.orientation, GenomicOrientation::Reverse);
        assert_eq!(left.contig_id, 1);
        assert_eq!(left.support_reference_start, 70);
        assert_eq!(shifts.offsets().collect::<Vec<_>>(), [2]);
        if end == 210 {
            assert_eq!(left.raw_role, None);
            assert_eq!(left.mate, 0);
            assert_eq!(left.physical, 0..140);
            assert!(right.is_none());
        } else {
            assert_eq!(left.raw_role, Some(ReadRole::R2));
            assert_eq!(left.mate, 1);
            assert_eq!(left.physical, 100..182);
            let (right, shifts) = right.as_ref().unwrap();
            assert_eq!(right.raw_role, Some(ReadRole::R1));
            assert_eq!(right.mate, 0);
            assert_eq!(right.physical, 0..100);
            assert_eq!(right.support_reference_start, 230);
            assert_eq!(shifts.len(), 0);
        }

        // Charge for both admission and retention even if discovery already
        // has the diagonal and only the continuation is new.
        let policy = config(context).search_policy;
        let discover = |verified: Option<Verified>| {
            let budget = MemoryBudget::new(64 << 20).unwrap();
            let credit = admit_candidate_discovery(
                evidence,
                context.mode,
                policy.max_mate_gap,
                verified.as_ref(),
                &budget,
                0,
            )
            .unwrap();
            let admitted = credit.bytes();
            let windows = discover_candidate_windows_admitted(
                evidence,
                context.reference,
                context.index,
                context.mode,
                policy,
                credit,
                verified,
            )
            .unwrap();
            (windows, admitted, budget.snapshot().current_bytes)
        };
        let (ordinary, admission, retention) = discover(None);
        let (refined, charged, retained) =
            discover(Some(Verified([Some((left, shifts)), right, None, None])));
        let extra = arm_count * std::mem::size_of::<SeedAnchor>();
        assert_eq!((charged, retained), (admission + extra, retention + extra));
        assert_eq!(refined.anchors.len(), ordinary.anchors.len());
        assert_eq!(refined.seed_observations(), ordinary.seed_observations());
        assert_eq!(
            refined
                .clip_shifts
                .iter()
                .flatten()
                .flat_map(|(_, shifts)| shifts.offsets())
                .collect::<Vec<_>>(),
            [2]
        );
    }
}

#[test]
fn shifted_clip_preserves_dna_ties_in_either_reference_order() {
    // Both prefixes mismatch all 15 bases. At shift -1 the first matches
    // perfectly, while the second still has five mismatches at its best shift.
    let shifted = b"TGTAGTACGTACATGTACA";
    let other = b"GTGTCTACGTACGCATACG";
    let mut bases = random(2000);
    bases[115..125].copy_from_slice(b"CATTGCCGGA");
    bases.copy_within(115..400, 1615);
    let mut left = bases[100..200].to_vec();
    left[..15].copy_from_slice(b"AGTACGTACATGTAC");
    let right = rc(&bases[300..400]);
    let memory = MemoryBudget::new(64 << 20).unwrap();
    let results = [[shifted, other], [other, shifted]].map(|[first, second]| {
        bases[96..115].copy_from_slice(first);
        bases[1596..1615].copy_from_slice(second);
        let fixture = Fixture::new(&bases);
        let context = fixture.context(AnalysisMode::Dna);
        let input = fixture.input(&[(&left, &right)]);
        let batch = InputReader::new(vec![input], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = context.interpreter.interpret(raw);
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        Scratch::default()
            .probe(evidence, context, config(context), &memory, 0)
            .unwrap()
            .map(|hit| {
                assert_eq!(hit.best.arms[0].clips, [15, 0]);
                (hit.margin, hit.capture(evidence).as_record().mapq)
            })
    });
    assert_eq!(results, [Some((0, 0)); 2]);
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
            run_captured_records(vec![input], context, config(context), |captured| {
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
fn dna_clip_requires_a_nearly_exact_and_better_shift_on_the_same_contig() {
    let mut bases = random(500);
    // Shifting by one changes exactly five of the first fifteen bases.
    bases[150..166].copy_from_slice(b"AAAAACCCGGGTTTAC");
    let fixture = Fixture::new(&bases);
    let memory = MemoryBudget::new(64 << 20).unwrap();
    let mut scratch = Scratch::default();
    let mut probe = |mode, left: &[u8], right: &[u8]| {
        let context = fixture.context(mode);
        let input = fixture.input(&[(left, &rc(right))]);
        let batch = InputReader::new(vec![input], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = context.interpreter.interpret(raw);
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        scratch
            .probe(evidence, context, config(context), &memory, 0)
            .unwrap()
    };
    let right = &bases[400..];
    let dna = AnalysisMode::Dna;
    let mut left = bases[150..250].to_vec();
    left[..15].copy_from_slice(&bases[151..166]);
    assert!(probe(dna, &left, right).is_none());
    left[4] = b'T'; // Still five original mismatches, but only four gained matches.
    assert_eq!(
        probe(dna, &left, right).unwrap().best.arms[0].clips,
        [15, 0]
    );

    let mut left = bases[..100].to_vec();
    left[..15].copy_from_slice(&bases[4..19]);
    assert!(probe(AnalysisMode::MethDirectional, &left, right).is_some());
    for base in &mut left[..2] {
        *base = oriented_base(*base, true);
    }
    assert!(probe(dna, &left, right).is_none());
    left[2] = oriented_base(left[2], true);
    assert_eq!(
        probe(dna, &left, right).unwrap().best.arms[0].clips,
        [15, 0]
    );
    left[..15].copy_from_slice(&bases[5..20]);
    assert_eq!(
        probe(dna, &left, right).unwrap().best.arms[0].clips,
        [15, 0]
    );
    left[..14].copy_from_slice(&bases[4..18]);
    left[14] = bases[14];
    assert_eq!(
        probe(dna, &left, right).unwrap().best.arms[0].clips,
        [14, 0]
    );

    // An apparent match would cross into the previous contig or past the last base.
    left[..15].copy_from_slice(&[&b"C"[..], &bases[..14]].concat());
    let mut right = right.to_vec();
    right[85..99].copy_from_slice(&bases[486..]);
    let hit = probe(dna, &left, &right).unwrap();
    assert_eq!(hit.best.arms.map(|arm| arm.clips), [[15, 0], [0, 15]]);
    right[84..].copy_from_slice(&bases[480..496]);
    assert!(probe(dna, &left, &right).is_none());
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
    // windows. Without the Tier 1 candidate, general search chooses it.
    bases[100..200].copy_from_slice(&read);
    for i in [4, 47, 88] {
        bases[100 + i] = oriented_base(read[i], true);
    }
    let fixture = Fixture::new(&bases);
    let context = fixture.context(AnalysisMode::Dna);
    let input = fixture.input(&[(&read, &rc(&read))]);
    let mut placements = Vec::new();
    run_captured_records(vec![input], context, config(context), |captured| {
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
            right[i] = oriented_base(right[i], true);
        }
        let input = fixture.input(&[(left, &right), (&right, left)]);
        let mut placements = Vec::new();
        run_captured_records(vec![input], context, config(context), |captured| {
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

#[test]
fn methylation_retries_are_disjoint_and_adjacent_to_each_end() {
    for len in 50..=2 * MAX_READ {
        let count = (len / CORE).min(6);
        let starts: Vec<_> = (0..count).map(|i| core_start(len, i, count)).collect();
        assert_eq!(starts[0], 0);
        assert_eq!(starts[count - 1], len - CORE);
        assert!(starts.windows(2).all(|w| w[0] + CORE <= w[1]));
        if count >= 4 {
            assert_eq!((starts[1], starts[count - 2]), (CORE, len - 2 * CORE));
        }
    }
}

#[test]
fn methylation_core_needs_no_extension_but_a_flank_error_needs_both_sides() {
    let mut stream = Stream::new();
    stream.prepare(&[b'A'; 26], false, SearchSpace::C2t);
    for phase in 0..5 {
        let word = 3 + phase..19 + phase;
        let support = |bases: &[u8]| stream.support(&pack(bases), 3, 3, 3, 26, word.clone());
        let mut bases = [b'A'; 26];
        bases[2] = b'N';
        bases[23] = b'G';
        assert_eq!(support(&bases), Some(3..23));
        let error = if phase == 0 { 22 } else { 3 };
        bases[error] = b'G';
        assert_eq!(support(&bases), None);
        bases[2] = b'A';
        bases[23] = b'A';
        assert_eq!(support(&bases), Some(0..26));
        bases[error] = b'N';
        assert_eq!(support(&bases), None);
        bases[error] = b'A';
        bases[word.start] = b'G';
        assert_eq!(support(&bases), None);
    }
}

#[test]
fn methylation_split_ends_survive_failed_joins_in_both_orientations() {
    let bases = random(1400);
    let fixture = Fixture::new(&bases);
    let context = fixture.context(AnalysisMode::MethDirectional);
    let memory = MemoryBudget::new(64 << 20).unwrap();
    let mut scratch = Scratch::default();
    let left = [&bases[500..550], &bases[0..50]].concat();
    let right = [&bases[900..950], &bases[1200..1250]].concat();
    let mate = rc(&right);
    let batch = InputReader::new(vec![fixture.input(&[(&left, &mate), (&mate, &left)])], 4096)
        .unwrap()
        .next_batch()
        .unwrap()
        .unwrap();
    for (raw, reverse) in batch.fragments().zip([false, true]) {
        let interpretation = context.interpreter.interpret(raw);
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        assert_eq!(evidence.physical_overlap(), None);
        let Probe::Refine(Verified(anchors)) = scratch
            .search(evidence, context, config(context), &memory, 0)
            .unwrap()
        else {
            panic!("expected four independent ends");
        };
        for (i, anchor) in anchors.into_iter().enumerate() {
            let (a, shifts) = anchor.unwrap();
            let source = if reverse { 3 - i } else { i };
            let r = [500, 0, 900, 1200][source];
            assert_eq!(a.orientation == GenomicOrientation::Reverse, reverse);
            assert_eq!(a.raw_role, Some(ReadRole::ALL[i / 2]));
            assert_eq!(a.mate, (i / 2) as u8);
            assert_eq!(a.contig_id, 1);
            assert_eq!(shifts.len(), 0);
            assert!(a.physical.start <= 50 * i && a.physical.end >= 50 * (i + 1));
            assert_eq!(
                a.support_reference_start
                    + if reverse {
                        a.physical.end - 50 * (i + 1)
                    } else {
                        50 * i - a.physical.start
                    } as u64,
                r
            );
        }
    }
}

#[test]
fn methylation_truncation_and_witnesses_do_not_leak_across_preparations() {
    let fixture = Fixture::new(&[b'A'; 300]);
    let index = fixture
        .indexes
        .iter()
        .find(|i| i.space() == SearchSpace::C2t)
        .unwrap();
    let mut stream = Stream::new();
    stream.prepare(&[b'A'; 100], false, SearchSpace::C2t);
    stream
        .extend(index, false, fixture.reference.base_count())
        .unwrap();
    assert!(stream.limited);
    assert_eq!(stream.complete, 0);
    stream.prepare(&[b'G'; 100], true, SearchSpace::C2t);
    assert!(!stream.limited);
    assert_eq!(stream.end_count, [0; 2]);
}

#[test]
fn frequent_methylation_phase_does_not_erase_another_phase_or_certify_the_window() {
    let mut bases = vec![b'A'; 180_000];
    bases[..2].fill(b'G');
    let fixture = Fixture::new(&bases);
    let index = fixture
        .indexes
        .iter()
        .find(|i| i.space() == SearchSpace::C2t)
        .unwrap();
    assert_eq!(index.stride(), 3);
    let mut stream = Stream::new();
    stream.prepare(&bases[..100], false, SearchSpace::C2t);
    stream
        .window(index, 0, CORE, fixture.reference.base_count())
        .unwrap();
    assert!(stream.limited);
    assert_eq!(stream.complete, 0);
    assert_eq!(stream.end_count, [1, 0]);
    assert_eq!(stream.ends[0][0], (3, 0, 0));
}
