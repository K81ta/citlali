use super::*;
use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
use crate::input::{FastqInput, InputReader};
use crate::mapper::finalizer::FinalizerScratch;
use crate::mapper::mapq::{margin_phred, negligible, MapqEvidence};
use crate::mapper::policy::{ProductionMappingPolicy, TEST_PRIMARY_ANCHORS};
use std::cell::Cell;

thread_local! {
    pub(super) static DISABLED: Cell<bool> = const { Cell::new(false) };
}

struct Random(u64);
impl Random {
    fn below(&mut self, n: usize) -> usize {
        self.0 = (self.0)
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 33) as usize % n
    }
    fn bases(&mut self, n: usize) -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[self.below(4)]).collect()
    }
}

/// All paths through two tiny mates. `through` and `ending` keep the best
/// score of the paths that use each line, and of those that end on it.
struct Paths<'a> {
    halves: &'a [Half; 2],
    joins: &'a [Join],
    through: Vec<Score>,
    ending: Vec<Score>,
}
impl Paths<'_> {
    fn extend(
        &mut self,
        mate: usize,
        line: usize,
        q: usize,
        score: Score,
        used: &mut Vec<[usize; 2]>,
    ) {
        let half = &self.halves[mate];
        let n = half.length;
        let score = score + half.emissions[q * half.lines + line];
        let clipped = score - half.clip(n - 1 - q);
        let base = mate * self.halves[0].lines;
        used.push([mate, line]);
        let unread = if mate == 0 { half.clip } else { 0 };
        let total = clipped - unread;
        self.ending[base + line] = self.ending[base + line].max(total);
        for &[mate, line] in used.iter() {
            let lines = self.halves[0].lines;
            let through = &mut self.through[mate * lines + line];
            *through = (*through).max(total);
        }
        if q + 1 < n {
            self.extend(mate, line, q + 1, score, used);
        }
        for next in q + 1..n {
            for step in half.steps.iter().filter(|s| s.from == line) {
                if q + step.advance == next {
                    self.extend(mate, step.to, next, score - step.cost, used);
                }
            }
            for other in 0..half.lines {
                self.extend(mate, other, next, score - half.restart, used);
            }
        }
        if mate == 0 {
            let right = &self.halves[1];
            for next in 0..right.length {
                for other in 0..right.lines {
                    let joined = self.joins.iter().any(|j| {
                        j.lines == [line, other] && q as i128 <= (n + next) as i128 + j.offset
                    });
                    let restart = if joined { 0 } else { half.restart };
                    let start = clipped - restart - right.clip(next);
                    self.extend(1, other, next, start, used);
                }
            }
        }
        used.pop();
    }
}

#[test]
fn line_values_match_the_best_of_all_paths() {
    let mut random = Random(88);
    let (lines, n) = (2, 4);
    for round in 0..80 {
        let clip = 1 + random.below(5) as Score;
        let restart = 1 + random.below(9) as Score;
        let halves = [(); 2].map(|_| Half {
            lines,
            length: n,
            emissions: (0..lines * n)
                .map(|_| 4 - random.below(12) as Score)
                .collect(),
            steps: [(0, 1, 1), (1, 0, 2)]
                .map(|(to, from, advance)| Step {
                    to,
                    from,
                    advance,
                    cost: 2 + random.below(4) as Score,
                })
                .into(),
            clip,
            restart,
        });
        // Mates that overlap, touch, or leave a gap.
        let joins: Vec<_> = (0..round % 3)
            .map(|line| Join {
                lines: [line, random.below(lines)],
                offset: 1 - random.below(8) as i128,
            })
            .collect();
        let mut paths = Paths {
            halves: &halves,
            joins: &joins,
            through: vec![OUTSIDE; 2 * lines],
            ending: vec![OUTSIDE; 2 * lines],
        };
        for (mate, half) in halves.iter().enumerate() {
            for (q, line) in (0..n).flat_map(|q| (0..lines).map(move |line| (q, line))) {
                let unread = if mate == 1 { clip } else { 0 };
                paths.extend(mate, line, q, -half.clip(q) - unread, &mut Vec::new());
            }
        }
        let wide = |scores: Vec<Score>| -> Vec<_> {
            scores.into_iter().map(|s| i64::from(s) << SHIFT).collect()
        };
        let (through, ending) = (wide(paths.through), wide(paths.ending));
        let estimate = Estimate::new(halves, joins);
        let actual = super::through(&estimate.halves, &estimate.forward, &estimate.joins);
        assert_eq!(actual, through);
        assert_eq!(estimate.ending, ending);
    }
}

#[test]
fn rounding_never_underrates_a_path() {
    let unit = 1 << SHIFT;
    for score in [-3 * unit, -unit - 1, -1, 0, 1, unit - 1, unit, 5 * unit + 1] {
        assert!(i64::from(reward(score)) << SHIFT >= score);
        assert!(i64::from(narrow(score)) << SHIFT <= score);
    }
}

const ADAPTER: &[u8] = b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCA";

struct Case {
    mode: AnalysisMode,
    reads: Vec<Vec<u8>>,
}

fn reverse_complement(bases: &[u8]) -> Vec<u8> {
    let complement = |b: &u8| b"TGCA"[b"ACGT".iter().position(|x| x == b).unwrap()];
    bases.iter().rev().map(complement).collect()
}

/// Mutate each base with a probability of one in `rate`.
fn mutate(random: &mut Random, bases: &[u8], rate: usize) -> Vec<u8> {
    let mut out = bases.to_vec();
    for b in &mut out {
        if random.below(rate) == 0 {
            *b = b"ACGT"[random.below(4)];
        }
    }
    out
}

/// Insert or delete up to three bases at two places close to each other.
fn add_nearby_indels(random: &mut Random, bases: &mut Vec<u8>) {
    let mut at = 10 + random.below(bases.len() - 45);
    for _ in 0..2 {
        let length = 1 + random.below(3);
        if random.below(2) == 0 {
            bases.drain(at..at + length);
        } else {
            let insert = random.bases(length);
            bases.splice(at..at, insert);
        }
        at += 4 + random.below(20);
    }
}

/// Gives a mapper for a memory budget. The mates can be searched apart.
type MapperFor<'a, 'b> = dyn Fn(&MemoryBudget, bool) -> Mapper<'a> + 'b;

/// Give `check` a mapper of each case for any memory budget.
fn each_case(
    reference: &[u8],
    cases: Vec<Case>,
    mut check: impl for<'a> FnMut(usize, &MapperFor<'a, '_>),
) {
    let temp = tempfile::tempdir().unwrap();
    let fasta = temp.path().join("reference.fa");
    let artifact = temp.path().join("reference");
    std::fs::write(&fasta, [b">c\n", reference, b"\n"].concat()).unwrap();
    crate::reference::prepare_reference(&fasta, &artifact).unwrap();
    let reference = CanonicalReference::open(&artifact).unwrap();
    let indexes = crate::search::SearchSpace::ALL
        .map(|space| SearchIndex::open(&artifact, space, &reference).unwrap());
    let discovery = MemoryBudget::new(256 << 20).unwrap();
    for (index, Case { mode, reads }) in cases.into_iter().enumerate() {
        let paths: Vec<_> = (reads.iter().enumerate())
            .map(|(i, bases)| {
                let path = temp.path().join(format!("r{i}.fq"));
                let quality = vec![b'I'; bases.len()];
                let record = [b"@r\n", bases.as_slice(), b"\n+\n", &quality, b"\n"].concat();
                std::fs::write(&path, record).unwrap();
                path
            })
            .collect();
        let source = match paths.as_slice() {
            [r1] => FastqInput::single(r1),
            [r1, r2] => FastqInput::paired(r1, r2),
            _ => unreachable!(),
        };
        let mut reader = InputReader::new(vec![source], 4096).unwrap();
        let batch = reader.next_batch().unwrap().unwrap();
        let raw = batch.fragment(0).unwrap();
        let adapter = (reads[0].windows(ADAPTER.len()).any(|w| w == ADAPTER)).then_some(ADAPTER);
        let adapters = [adapter.map_or(MateAdapter::None, MateAdapter::Sequence); 2];
        let interpretation = FragmentInterpreter::new(adapters).interpret(raw);
        // An adapter proves where the insert ends, so the mapper never searches
        // such mates apart. The memory test does.
        let open = (interpretation.without_direct_overlap()).unwrap_or_else(|| {
            let unknown = FragmentInterpreter::new([MateAdapter::None; 2]);
            unknown.interpret(raw)
        });
        let bases = reference.contigs().iter().map(|c| c.base_length).sum();
        let policy = ProductionMappingPolicy::for_reference(mode, bases);
        check(index, &|memory, apart| {
            let interpretation = if apart { &open } else { &interpretation };
            let evidence = FragmentEvidenceView::new(raw, interpretation);
            let windows =
                discover_candidate_windows(evidence, &reference, &indexes, mode, &discovery, 0)
                    .unwrap();
            let floor = policy.validity_floor.score();
            Mapper::new(
                windows,
                evidence,
                &reference,
                policy.score,
                floor,
                memory,
                0,
            )
            .unwrap()
        });
    }
}

/// Search every case with and without pruning. `check` takes the results and
/// the number of domains that were dropped.
fn compare(
    reference: &[u8],
    cases: Vec<Case>,
    mut check: impl FnMut(usize, [MappingResult; 2], usize),
) {
    let memory = MemoryBudget::new(256 << 20).unwrap();
    each_case(reference, cases, |index, mapper| {
        let map = |disabled| {
            DISABLED.set(disabled);
            let mut mapper = mapper(&memory, false);
            let found = mapper.search().unwrap();
            let dropped = found.unsolved.endings.len();
            (
                mapper
                    .conclude(found, &mut FinalizerScratch::new())
                    .unwrap(),
                dropped,
            )
        };
        let (full, dropped) = map(true);
        assert_eq!(dropped, 0);
        let (pruned, dropped) = map(false);
        check(index, [full, pruned], dropped);
    });
}

fn mapq(result: &MappingResult, evidence: crate::mapper::mapq::MapqEvidence) -> u8 {
    evidence.mapq(result.search_limited, result.equal_best_distinct_identity)
}

/// The same placement, and the same confidence in it and in its sources.
fn assert_same_confidence(case: usize, full: &MappingResult, pruned: &MappingResult) {
    let limited = full.search_limited;
    assert_eq!(full.best, pruned.best, "case {case}");
    let Some(evidence) = full.mapq_evidence else {
        return;
    };
    let other = pruned.mapq_evidence.unwrap();
    // A competitor that decides anything has its exact score.
    let close = |e: crate::mapper::mapq::MapqEvidence| {
        e.best_competitor_score
            .filter(|&score| !negligible(margin_phred(e.best_score, score), limited))
    };
    assert_eq!(close(evidence), close(other), "case {case}");
    assert_eq!(mapq(full, evidence), mapq(pruned, other), "case {case}");
    assert_eq!(full.state_dependent, pruned.state_dependent, "case {case}");
    assert_eq!(full.state_shared, pruned.state_shared, "case {case}");
    for (a, b) in full
        .component_confidence
        .iter()
        .zip(&pruned.component_confidence)
    {
        let (x, y) = (a.evidence, b.evidence);
        assert_eq!(a.assignment, b.assignment, "case {case}");
        assert_eq!(close(x), close(y), "case {case}");
        assert_eq!(mapq(full, x), mapq(pruned, y), "case {case}");
    }
}

/// Copies of one element at several distances from each other.
fn repeats(random: &mut Random) -> (Vec<u8>, Vec<usize>) {
    let element = random.bases(400);
    let mut reference = random.bases(300);
    let mut starts = Vec::new();
    for rate in [400, 60, 25, 25, 12, 12, 8, 8] {
        starts.push(reference.len());
        reference.extend(mutate(random, &element, rate));
        reference.extend(random.bases(300));
    }
    (reference, starts)
}

#[test]
fn pruning_keeps_the_placement_and_its_confidence() {
    let mut random = Random(8);
    let (reference, starts) = repeats(&mut random);
    let mut cases = Vec::new();
    for round in 0..160 {
        let mode = [AnalysisMode::Dna, AnalysisMode::MethDirectional][round % 2];
        let mut pick = |length: usize| {
            let start = if random.below(4) == 0 {
                random.below(reference.len() - length)
            } else {
                starts[random.below(starts.len())] + random.below(400 - length)
            };
            let mut bases = mutate(&mut random, &reference[start..start + length], 80);
            if random.below(3) == 0 {
                add_nearby_indels(&mut random, &mut bases);
            }
            if mode != AnalysisMode::Dna {
                // Some CpGs stay methylated.
                for i in 0..bases.len() {
                    let cpg = bases.get(i + 1) == Some(&b'G');
                    if bases[i] == b'C' && !(cpg && random.below(2) == 0) {
                        bases[i] = b'T';
                    }
                }
            }
            bases
        };
        let reads = match round / 2 % 4 {
            0 => vec![pick(100)],
            1 => vec![[pick(60), pick(50)].concat()],
            2 => {
                let fragment = pick(240);
                vec![
                    fragment[..90].to_vec(),
                    reverse_complement(&fragment[fragment.len() - 90..]),
                ]
            }
            _ => vec![pick(90), reverse_complement(&pick(90))],
        };
        cases.push(Case { mode, reads });
    }
    let mut pruned_cases = 0;
    compare(&reference, cases, |case, [full, pruned], dropped| {
        pruned_cases += usize::from(dropped > 0);
        assert_same_confidence(case, &full, &pruned);
    });
    assert!(pruned_cases > 80, "{pruned_cases}");
}

#[test]
fn a_source_whose_only_competitors_were_dropped_keeps_its_mapq() {
    let mut random = Random(3);
    let element = random.bases(120);
    let mut reference = random.bases(300);
    for rate in [1000, 5, 5, 5] {
        let mut copy = mutate(&mut random, &element, rate);
        // Give every competing copy an exact word and both scored flanks.
        // The test is about pruning domains after discovery has found them.
        copy[48..72].copy_from_slice(&element[48..72]);
        reference.extend(copy);
        reference.extend(random.bases(300));
    }
    let case = Case {
        mode: AnalysisMode::Dna,
        reads: vec![reference[300..420].to_vec()],
    };
    compare(&reference, vec![case], |_, [full, pruned], dropped| {
        assert!(dropped > 0);
        for result in [&full, &pruned] {
            let evidence = result.mapq_evidence.unwrap();
            assert!(evidence.best_competitor_score.is_some());
            assert_eq!(mapq(result, evidence), 60);
            assert_eq!(mapq(result, result.component_confidence[0].evidence), 60);
        }
        // Only the pruned search has no solved competitor.
        assert!(full.mapq_evidence.unwrap().observed_competitors > 0);
        assert_eq!(pruned.mapq_evidence.unwrap().observed_competitors, 0);
    });
}

#[test]
fn a_domain_competes_for_an_earlier_source_than_its_best_path_does() {
    // The read joins two elements, and the first has distant copies. The best
    // path that ends on such a copy keeps the first element and takes only a
    // few bases at the end of the read from the copy.
    let mut random = Random(21);
    let read = random.bases(130);
    let mut reference = random.bases(300);
    let mut elements = vec![(0..70, 1000), (70..130, 1000)];
    elements.extend(vec![(0..70, 6); 40]);
    for (range, rate) in elements {
        reference.extend(mutate(&mut random, &read[range], rate));
        reference.extend(random.bases(200));
    }
    let case = Case {
        mode: AnalysisMode::Dna,
        reads: vec![read],
    };
    compare(&reference, vec![case], |_, [full, pruned], dropped| {
        assert!(dropped > 0);
        assert_eq!(full.best, pruned.best);
        let first = [&full, &pruned].map(|result| {
            assert_eq!(result.component_confidence.len(), 2);
            let evidence = result.component_confidence[0].evidence;
            margin_phred(evidence.best_score, evidence.best_competitor_score.unwrap())
        });
        assert_eq!(first, [65, 65]);
        // No solved path competes for the second source. Both sources
        // still receive the same bound from the dropped domains.
        let competitor = |result: &MappingResult, i: usize| {
            result.component_confidence[i]
                .evidence
                .best_competitor_score
        };
        assert_eq!(competitor(&full, 1), None);
        assert_eq!(competitor(&pruned, 1), competitor(&pruned, 0));
    });
}

#[test]
fn dropped_domains_do_not_displace_a_solved_competitor() {
    let (reference, case) = distant_copies(3, 120, 1);
    each_case(&reference, vec![case], |_, mapper| {
        let memory = MemoryBudget::new(256 << 20).unwrap();
        let mut found = mapper(&memory, false).search().unwrap();
        let solved = found.ranked.len();
        assert!(solved > 1);
        let best = found.ranked[0].score;
        found.unsolved.endings = vec![best - 1; 2 * SearchPolicy::witnesses()];
        found
            .merge(&mapper(&memory, false), Solution::default(), 0)
            .unwrap();
        assert_eq!(found.ranked.len(), solved);
        // They still count when another relation could be searched.
        assert_eq!(found.least(), Some(best - 1));
    });
}

#[test]
fn merge_accounts_for_spare_capacity_after_truncating_endings() {
    let (reference, case) = distant_copies(3, 120, 1);
    each_case(&reference, vec![case], |_, mapper| {
        let memory = MemoryBudget::new(256 << 20).unwrap();
        let mut mapper = mapper(&memory, false);
        let mut found = mapper.search().unwrap();
        let mut other = Solution::default();
        // Make the incoming buffer large enough to exceed the existing reservation.
        let count = found._memory.accounted_bytes / size_of::<i64>() + SearchPolicy::witnesses();
        other.unsolved.endings = vec![found.ranked[0].score - 1; count];
        found.merge(&mapper, other, 0).unwrap();
        assert_eq!(found.unsolved.endings.len(), SearchPolicy::witnesses());
        assert!(found._memory.accounted_bytes >= retained_bytes(&found));
    });
}

/// A read of an element of this length with `copies` distant copies.
fn distant_copies(seed: u64, length: usize, copies: usize) -> (Vec<u8>, Case) {
    let mut random = Random(seed);
    let element = random.bases(length);
    let mut reference = random.bases(300);
    for copy in 0..=copies {
        let rate = if copy == 0 { 1000 } else { 12 };
        reference.extend(mutate(&mut random, &element, rate));
        reference.extend(random.bases(300));
    }
    let case = Case {
        mode: AnalysisMode::Dna,
        reads: vec![reference[300..300 + length].to_vec()],
    };
    (reference, case)
}

/// Reads through a short insert into long adapters.
fn long_adapters(insert: &[u8], length: usize) -> Vec<Vec<u8>> {
    let mut random = Random(5);
    [insert.to_vec(), reverse_complement(insert)]
        .map(|read| [&read[..], ADAPTER, &random.bases(length)].concat())
        .into()
}

#[test]
fn pruning_includes_the_domain_and_length_boundaries() {
    DISABLED.set(false);
    assert!(!applies(MIN_DOMAINS - 1, MAX_LENGTH));
    assert!(applies(MIN_DOMAINS, MAX_LENGTH));
    assert!(!applies(MIN_DOMAINS, MAX_LENGTH + 1));
}

#[test]
fn a_questioned_overlap_keeps_the_stronger_source_bound_from_either_search() {
    let (reference, mut case) = distant_copies(3, 120, 8);
    let fragment = &case.reads[0];
    case.reads = vec![fragment[..80].to_vec(), reverse_complement(&fragment[40..])];
    each_case(&reference, vec![case], |_, mapper| {
        let memory = MemoryBudget::new(256 << 20).unwrap();
        for weaker in [Some(10), None] {
            for (joined, apart) in [(Some(20), weaker), (weaker, Some(20))] {
                let mut overlap = mapper(&memory, false);
                let mut found = overlap.search().unwrap();
                found.unsolved.source_bound = joined;
                let incumbent = overlap.question(found).unwrap();
                let mut separate = mapper(&memory, true);
                let mut found = separate.search().unwrap();
                found.unsolved.source_bound = apart;
                separate.compete(&mut found, incumbent).unwrap();
                assert_eq!(
                    found.unsolved.source_bound,
                    Some(20),
                    "{joined:?} {apart:?}"
                );
            }
        }
    });
}

#[test]
fn pruning_preserves_confidence_at_its_own_memory_limit() {
    let read = |case: &Case| case.reads[0].clone();
    let ends = |case: &Case, n: usize| {
        let read = read(case);
        vec![
            read[..n].to_vec(),
            reverse_complement(&read[read.len() - n..]),
        ]
    };
    type Change<'a> = &'a dyn Fn(&mut Case);
    let same: Change = &|_| {};
    let pair: Change = &|case| case.reads = ends(case, 55);
    let pe150: Change = &|case| case.reads = ends(case, 150);
    let overlap: Change = &|case| case.reads = ends(case, 80);
    let long_overlap: Change = &|case| case.reads = ends(case, 250);
    let adapters: Change = &|case| case.reads = long_adapters(&read(case), 1500);
    let tails: Change = &|case| case.reads = long_adapters(&read(case), 8000);
    let methylation: Change = &|case| {
        case.mode = AnalysisMode::MethDirectional;
        case.reads = vec![convert_unmethylated(&read(case))];
    };
    for (name, seed, length, copies, change, questioned) in [
        ("one domain", 2, 120, 0, same, false),
        ("two domains", 3, 120, 1, same, false),
        ("three domains", 3, 120, 2, same, false),
        ("more domains", 3, 120, 8, same, false),
        ("PE150", 3, 400, 8, pe150, false),
        ("pair", 3, 120, 8, pair, false),
        ("methylation", 3, 120, 8, methylation, false),
        ("longer adapters", 3, 120, 8, tails, false),
        ("long adapters", 3, 120, 8, adapters, false),
        ("questioned overlap", 3, 120, 8, overlap, true),
        ("questioned, no copies", 3, 400, 0, long_overlap, true),
        ("questioned, longer reads", 3, 400, 8, long_overlap, true),
        ("questioned, long adapters", 3, 120, 8, adapters, true),
    ] {
        let (reference, mut case) = distant_copies(seed, length, copies);
        change(&mut case);
        each_case(&reference, vec![case], |_, mapper| {
            let map = |disabled, bytes| {
                DISABLED.set(disabled);
                let memory = MemoryBudget::new(bytes).unwrap();
                let mut mapper_of = mapper(&memory, false);
                let mut found = mapper_of.search().ok()?;
                let dropped = found.unsolved.endings.len();
                if questioned {
                    let overlap_bound = found.unsolved.source_bound;
                    let overlap = mapper_of.question(found).ok()?;
                    mapper_of = mapper(&memory, true);
                    found = mapper_of.search().ok()?;
                    let expected = overlap_bound.max(found.unsolved.source_bound);
                    mapper_of.compete(&mut found, overlap).ok()?;
                    assert_eq!(found.unsolved.source_bound, expected);
                    assert!(found._memory.accounted_bytes >= retained_bytes(&found));
                }
                let result = mapper_of
                    .conclude(found, &mut FinalizerScratch::new())
                    .ok()?;
                Some((result, dropped, memory.snapshot().peak_bytes))
            };
            let (_, _, needed) = map(true, 256 << 20).unwrap();
            let (_, _, peak) = map(false, 256 << 20).unwrap();
            if name == "PE150" {
                assert!(peak < 512 << 10, "PE150 peak was {peak} bytes");
            }
            // Unused tails no longer make the pruning passes dominate the peak.
            if name == "longer adapters" {
                assert_eq!(peak, needed);
            }
            let (full, _, _) = map(true, needed).unwrap();
            let (pruned, dropped, _) = map(false, peak).expect(name);
            assert_eq!(dropped > 0, copies >= 2, "{name}");
            assert_same_confidence(copies, &full, &pruned);
            assert!(map(true, needed - 1).is_none(), "{name}");
            assert!(map(false, peak - 1).is_none(), "{name}");
        });
    }
}

#[test]
fn dropped_domains_bound_each_nonempty_source_after_relation_support() {
    with_mapper(vec![Random(19).bases(32)], |mapper| {
        let relation = mapper.profiles.relation(RelationKey::SingleEnd);
        let piece = |atoms| {
            component(
                mapper,
                &relation,
                atoms,
                (0, 0, 8),
                GenomicOrientation::Forward,
            )
        };
        let empty = piece(0..0);
        let left = piece(0..8);
        let right = piece(16..24);
        let scores = |unsolved: &Unsolved| {
            [
                (&[left][..], None),
                (&[empty, right][..], Some(2)),
                (&[right][..], Some(90)),
                (&[empty][..], None),
                (&[][..], None),
            ]
            .map(|(pieces, previous)| {
                let mut evidence = MapqEvidence::new(100, previous, 60);
                let observed = evidence.observed_competitors;
                unsolved.bound_source(pieces, &mut evidence);
                assert_eq!(evidence.observed_competitors, observed);
                evidence.best_competitor_score
            })
        };
        let bound = |score| Unsolved {
            source_bound: Some(score),
            ..Default::default()
        };
        let unchanged = [None, Some(2), Some(90), None, None];
        let mut none = Unsolved::default();
        assert_eq!(scores(&none), unchanged);
        none.absorb(bound(UNREACHABLE), 100);
        assert_eq!(none.source_bound, None);
        assert_eq!(scores(&none), unchanged);
        none.absorb(bound(UNREACHABLE + 1), -1);
        assert_eq!(scores(&none), unchanged);
        for order in [[(50, -20), (40, 7)], [(40, 7), (50, -20)]] {
            let mut merged = Unsolved::default();
            for (score, support) in order {
                merged.absorb(bound(score), support);
            }
            merged.absorb(Unsolved::default(), 100);
            assert_eq!(scores(&merged), [Some(47), Some(47), Some(90), None, None]);
        }
    });
}

#[test]
fn unused_tails_do_not_increase_storage_for_dropped_domains() {
    let (reference, case) = distant_copies(3, 120, 8);
    let cases = [1500, 8000].map(|length| Case {
        mode: case.mode,
        reads: long_adapters(&case.reads[0], length),
    });
    let mut storage = Vec::new();
    each_case(&reference, cases.into(), |_, mapper| {
        DISABLED.set(false);
        let memory = MemoryBudget::new(256 << 20).unwrap();
        let mut mapper = mapper(&memory, false);
        let domains = domain::discover(&mapper.windows, &mapper.profiles, mapper.reference, 40);
        let references = ReferenceWindows::new(&mapper, &domains, &[]).unwrap();
        let windows = references.windows(&domains, &[]);
        let key = mapper.profiles.basic_key();
        let prep = PreparedRelation::new(&mapper, key, &windows).unwrap();
        let windows = &windows.basic;
        let diagonals: Vec<_> = (windows.iter())
            .map(|w| proposals::terminal_shifts(&mapper, &prep, w, &mut Vec::new()))
            .collect();
        let lattice = Lattice::new(&prep, windows, &diagonals, mapper.policy);
        let estimate = lattice.estimate(windows.len(), 1000).unwrap();
        let pruned = estimate.prune(&mapper, &diagonals, estimate.best).unwrap();
        let bound = estimate.bound(&pruned);
        let unsolved = estimate.unsolved(&pruned, bound);
        assert_eq!(prep.relation.length, 120);
        assert!(bound > UNREACHABLE);
        assert_eq!(unsolved.source_bound, Some(bound));
        // All that the passes hold at the end, before they release a part.
        let halves = lattice.halves(&[]);
        let passes = forward(&halves, &estimate.joins);
        let rows: usize = (halves.iter().map(|half| half.emissions.capacity()))
            .chain((passes.iter()).flat_map(|p| [p.rows.capacity(), p.maxima.capacity()]))
            .sum();
        let steps: usize = halves.iter().map(|half| half.steps.capacity()).sum();
        let used = rows * size_of::<Score>()
            + steps * size_of::<Step>()
            + estimate.bytes(&pruned)
            + unsolved.bytes();
        let size = Size::new(windows, &diagonals);
        let reserved = size.estimate_bytes(&prep, windows.len());
        assert!(reserved >= used);

        let found = mapper.search().unwrap();
        assert!(found._memory.accounted_bytes >= retained_bytes(&found));
        let score = found.unsolved.source_bound.unwrap();
        storage.push((
            reserved,
            unsolved.bytes(),
            found.unsolved.bytes(),
            found._memory.accounted_bytes,
        ));
        let result = mapper
            .conclude(found, &mut FinalizerScratch::new())
            .unwrap();
        assert_eq!(result.component_confidence.len(), 1);
        assert_eq!(
            result.component_confidence[0]
                .evidence
                .best_competitor_score,
            Some(score)
        );
    });
    assert_eq!(storage[0], storage[1]);
}

fn retained_bytes(found: &Witnesses) -> usize {
    let components: usize = found.ranked.iter().map(|w| w.components.capacity()).sum();
    found.ranked.capacity() * size_of::<Ranked>()
        + components * size_of::<Component>()
        + found.unsolved.bytes()
}

#[test]
fn a_questioned_overlap_accounts_for_the_domains_it_dropped() {
    for (length, read) in [(120, 80), (400, 250)] {
        let (reference, mut case) = distant_copies(3, length, 4);
        let fragment = &case.reads[0];
        case.reads = vec![
            fragment[..read].to_vec(),
            reverse_complement(&fragment[length - read..]),
        ];
        each_case(&reference, vec![case], |_, mapper| {
            let question = |disabled| {
                DISABLED.set(disabled);
                let memory = MemoryBudget::new(256 << 20).unwrap();
                let mut mapper = mapper(&memory, false);
                let found = mapper.search().unwrap();
                assert_eq!(found.unsolved.bytes() > 0, !disabled);
                let found = mapper.question(found).unwrap().found;
                assert_eq!(found.unsolved.bytes() > 0, !disabled);
                assert!(found._memory.accounted_bytes >= retained_bytes(&found));
                (found.ranked.len(), found._memory.accounted_bytes)
            };
            let full = question(true);
            let pruned = question(false);
            // The dropped domains leave fewer witnesses.
            assert!(pruned.0 < full.0);
            assert!(pruned.1 <= full.1);
        });
    }
}

/// Bisulfite conversion of a fragment strand whose CpGs are all methylated.
fn convert_unmethylated(bases: &[u8]) -> Vec<u8> {
    (bases.iter().enumerate())
        .map(|(i, &b)| match (b, bases.get(i + 1)) {
            (b'C', Some(b'G')) | (b'A' | b'G' | b'T', _) => b,
            _ => b'T',
        })
        .collect()
}

#[test]
fn non_cpg_copies_survive_pruning_in_both_orientations() {
    let mut random = Random(71);
    let mut element: Vec<_> = (0..120).map(|_| b"AGT"[random.below(3)]).collect();
    for start in [20, 55, 90] {
        element[start..start + 3].copy_from_slice(if start == 55 { b"CAG" } else { b"CAT" });
    }
    let mut copy = element.clone();
    for i in [20, 55, 90] {
        copy[i] = b'T';
    }
    for reverse in [false, true] {
        let mut reference = random.bases(300);
        for bases in [
            element.clone(),
            copy.clone(),
            mutate(&mut random, &element, 8),
            mutate(&mut random, &element, 8),
        ] {
            reference.extend(if reverse {
                reverse_complement(&bases)
            } else {
                bases
            });
            reference.extend(random.bases(300));
        }
        let case = Case {
            mode: AnalysisMode::MethDirectional,
            reads: vec![element.clone()],
        };
        compare(&reference, vec![case], |_, [full, pruned], dropped| {
            assert!(dropped > 0);
            assert_same_confidence(0, &full, &pruned);
            assert_eq!(full.state_dependent, [true], "reverse: {reverse}");
            assert!(full.state_shared.is_empty());
        });
    }
}

#[test]
fn a_copy_that_fits_only_unmethylated_cpgs_still_masks_the_source() {
    let mut random = Random(11);
    let mut element = random.bases(120);
    for i in 1..element.len() {
        if element[i - 1..=i] == *b"CG" {
            element[i] = b'A';
        }
    }
    // The copy is about 65 Phred behind until the CpGs change their state.
    for start in [20, 55, 90] {
        element[start..start + 2].copy_from_slice(b"CG");
    }
    for reverse in [false, true] {
        // Read along the fragment, the copy has TpG for each CpG.
        let mut copy = element.clone();
        for i in 1..element.len() {
            if element[i - 1..=i] == *b"CG" {
                let (at, base) = if reverse { (i, b'A') } else { (i - 1, b'T') };
                copy[at] = base;
            }
        }
        let mut reference = random.bases(300);
        for bases in [
            element.clone(),
            copy,
            mutate(&mut random, &element, 8),
            mutate(&mut random, &element, 8),
        ] {
            reference.extend(bases);
            reference.extend(random.bases(300));
        }
        let read = if reverse {
            convert_unmethylated(&reverse_complement(&element))
        } else {
            convert_unmethylated(&element)
        };
        let case = Case {
            mode: AnalysisMode::MethDirectional,
            reads: vec![read],
        };
        compare(&reference, vec![case], |_, [full, pruned], dropped| {
            assert!(dropped > 0);
            assert_eq!(full.best, pruned.best);
            assert_eq!(full.state_dependent, [true], "reverse: {reverse}");
            assert_eq!(pruned.state_dependent, [true], "pruned, reverse: {reverse}");
        });
    }
}

/// The bases of a copy other than the first one.
type Change = fn(usize, &mut [u8]);

/// A pair of mates from two elements that have so many copies each, all too
/// far apart to be mates. Both mates read the first copy.
fn repeated_sources(
    mode: AnalysisMode,
    elements: [Vec<u8>; 2],
    copies: [usize; 2],
    change: Change,
) -> (Vec<u8>, Case) {
    let mut random = Random(18);
    let mut reference = random.bases(300);
    for (element, copies) in elements.iter().zip(copies) {
        // The penalty for another source depends on the size of the reference.
        for copy in 0..40 {
            let mut bases = random.bases(80);
            if copy < copies {
                bases = element.clone();
                if copy > 0 {
                    change(copy, &mut bases);
                }
            }
            reference.extend(bases);
            reference.extend(random.bases(1500));
        }
    }
    let [first, second] = elements;
    let case = Case {
        mode,
        reads: vec![first, reverse_complement(&second)],
    };
    (reference, case)
}

fn same(_: usize, _: &mut [u8]) {}

/// About 22 Phred behind.
fn mismatched(_: usize, bases: &mut [u8]) {
    bases[6] = if bases[6] == b'A' { b'C' } else { b'A' };
}

/// Behind, but close.
fn unknown(_: usize, bases: &mut [u8]) {
    bases[6] = b'N';
}

fn one_unknown(copy: usize, bases: &mut [u8]) {
    if copy == 1 {
        unknown(copy, bases);
    } else {
        mismatched(copy, bases);
    }
}

/// Search for a pair from repeated sources, and check the result.
fn with_repeats(
    copies: [usize; 2],
    change: Change,
    check: impl Fn(&Mapper<'_>, &[Ranked], Overflow, MappingResult),
) {
    let mut random = Random(17);
    let elements = [random.bases(80), random.bases(80)];
    check_pair(
        repeated_sources(AnalysisMode::Dna, elements, copies, change),
        check,
    );
}

// Let all 40 copies and both mates reach placement. These cases exercise
// witness overflow independently of the production discovery budget.
fn repeated_case(
    reference: &[u8],
    case: Case,
    check: impl for<'a> FnMut(usize, &MapperFor<'a, '_>),
) {
    let previous = TEST_PRIMARY_ANCHORS.replace(48);
    each_case(reference, vec![case], check);
    TEST_PRIMARY_ANCHORS.set(previous);
}

fn check_pair(
    (reference, case): (Vec<u8>, Case),
    check: impl Fn(&Mapper<'_>, &[Ranked], Overflow, MappingResult),
) {
    repeated_case(&reference, case, |_, mapper| {
        let memory = MemoryBudget::new(256 << 20).unwrap();
        let mut mapper = mapper(&memory, false);
        let found = mapper.search().unwrap();
        assert!(found._memory.accounted_bytes >= retained_bytes(&found));
        let (ranked, overflow) = (found.ranked.clone(), found.overflow);
        let result = mapper
            .conclude(found, &mut FinalizerScratch::new())
            .unwrap();
        assert!(!result.search_limited);
        assert_eq!(result.component_confidence.len(), 2);
        check(&mapper, &ranked, overflow, result);
    });
}

fn is_tied(evidence: &crate::mapper::mapq::MapqEvidence) -> bool {
    evidence.best_competitor_score == Some(evidence.best_score)
}

fn source_mapq(result: &MappingResult) -> [u8; 2] {
    [0, 1].map(|i| {
        let evidence = result.component_confidence[i].evidence;
        evidence.mapq(false, is_tied(&evidence))
    })
}

/// How many bases of each mate count although the placements tie.
fn accepted(mapper: &Mapper<'_>, result: MappingResult) -> [usize; 2] {
    assert!(result.equal_best_distinct_identity);
    let record = crate::mapper::finalizer::finalize_fragment(
        mapper.profiles.evidence,
        result,
        mapper.reference,
        mapper.policy,
        &mut crate::mapper::finalizer::FinalizerScratch::new(),
    )
    .unwrap();
    let record = record.into_record();
    ReadRole::ALL.map(|role| {
        (0..record.raw_template_end(role))
            .filter(|&raw| {
                (record.certain_coordinate(role, raw))
                    .is_some_and(|c| record.sources.iter().any(|source| source.accepts(c)))
            })
            .count()
    })
}

#[test]
fn copies_of_one_source_do_not_hide_the_competitor_of_another() {
    let limit = SearchPolicy::witnesses();
    let margins = |copies: usize| {
        let margins = std::cell::Cell::new([None; 2]);
        with_repeats([1, copies], mismatched, |_, ranked, overflow, result| {
            assert_eq!(overflow.coarse_overflow(), copies > limit);
            if copies > limit {
                // The one that changes the first source follows the full list.
                assert_eq!(ranked.len(), limit + 1);
                assert!(ranked[limit].score < ranked[limit - 1].score);
            }
            assert_eq!(source_mapq(&result), [60, 21]);
            margins.set([0, 1].map(|i| {
                let evidence = result.component_confidence[i].evidence;
                (evidence.best_competitor_score).map(|score| evidence.best_score - score)
            }));
        });
        margins.get()
    };
    let many = margins(40);
    assert!(many[0].is_some());
    assert_eq!(many, margins(10));
}

#[test]
fn a_tie_with_competitors_left_out_accepts_only_the_unique_source() {
    for copies in [10, 40] {
        with_repeats([1, copies], same, |mapper, _, _, result| {
            assert_eq!(source_mapq(&result), [60, 0]);
            let bases = accepted(mapper, result);
            assert!(bases[0] > 70, "{copies} copies, {bases:?} bases");
            assert_eq!(bases[1], 0, "{copies} copies");
        });
    }
}

#[test]
fn a_tied_competitor_beyond_the_full_list_still_counts() {
    let limit = SearchPolicy::witnesses();
    with_repeats([2, 40], same, |mapper, ranked, overflow, result| {
        assert!(overflow.coarse_overflow());
        // All others in the list have the same copy of the first source.
        let first = ranked[0].components[0].span;
        assert!(ranked[..limit]
            .iter()
            .all(|p| p.components[0].span == first));
        assert!(ranked[limit].components[0].span != first);
        assert_eq!(ranked[limit].score, ranked[0].score);
        assert_eq!(source_mapq(&result), [0, 0]);
        assert_eq!(accepted(mapper, result), [0, 0]);
    });
}

#[test]
fn close_competitors_left_out_do_not_refuse_a_source_that_none_changes() {
    // More copies than places overflow the list before it is refined. The
    // best placement that changes the first source is known all the same.
    for (copies, change) in [(10, unknown as Change), (40, unknown), (40, one_unknown)] {
        with_repeats([1, copies], change, |_, ranked, overflow, result| {
            assert_eq!(overflow.coarse_overflow(), copies == 40);
            let behind = |score| margin_phred(ranked[0].score, score);
            assert!((1..20).contains(&behind(ranked[1].score)));
            let [first, second] = [0, 1].map(|i| {
                let piece = &result.component_confidence[i].assignment.pieces[0];
                (
                    piece.shared_reference_range.clone(),
                    piece.reference_range.clone(),
                )
            });
            assert_eq!(first.0, Some(first.1));
            assert_eq!(second.0, None);
        });
    }
}

#[test]
fn refined_competitors_left_out_have_a_known_score() {
    // Neither source has enough copies to fill the list by itself.
    with_repeats([2, 25], unknown, |_, ranked, overflow, _| {
        let score = overflow.checked_score.unwrap();
        assert!(score <= ranked[SearchPolicy::witnesses() - 1].score);
        assert!(margin_phred(ranked[0].score, score) < 20);
    });
}

#[test]
fn close_competitors_that_were_kept_do_not_stand_for_distant_ones_left_out() {
    let limit = SearchPolicy::witnesses();
    with_repeats([1, 40], unknown, |mapper, ranked, _, _| {
        let best = &ranked[0];
        let behind = |score| margin_phred(best.score, score);
        assert!((1..20).contains(&behind(ranked[limit - 1].score)));
        let relation = mapper.profiles.relation(best.relation);
        let groups = mapper.source_groups(&best.components, &relation);
        // A close one lacks a base of the first source.
        let mut ranked = ranked.to_vec();
        let piece = &mut ranked[1].components[0];
        assert_eq!(piece.span.orientation, GenomicOrientation::Forward);
        piece.first += 1;
        piece.span.start += 1;
        // One or two substitutions behind, which is enough for each search.
        for (nats, limited) in [(5_i64, false), (10, true)] {
            for coarse_all in [false, true] {
                let overflow = Overflow {
                    coarse_all,
                    checked_score: Some(best.score - (nats << 32)),
                    ..Overflow::default()
                };
                let confidence =
                    mapper.component_confidence(&ranked, overflow, &relation, &groups, limited);
                let range = &confidence[0].assignment.pieces[0].shared_reference_range;
                assert_eq!(range.is_some(), !coarse_all, "limited: {limited}");
            }
        }
    });
}

#[test]
fn a_copy_with_tpg_beyond_the_full_list_still_withholds_methylated_cpgs() {
    let limit = SearchPolicy::witnesses();
    let mut random = Random(19);
    // No other cytosine, which would convert.
    let mut elements =
        [0; 2].map(|_| -> Vec<u8> { (0..80).map(|_| b"AGT"[random.below(3)]).collect() });
    elements[0][40..42].copy_from_slice(b"CG");
    let convert: Change = |_, bases| {
        for base in bases.iter_mut().filter(|base| **base == b'C') {
            *base = b'T';
        }
    };
    let mode = AnalysisMode::MethDirectional;
    let pair = repeated_sources(mode, elements, [2, 40], convert);
    check_pair(pair, |_, ranked, _, result| {
        // The copies of the second source fill the list.
        let first = ranked[0].components[0].span;
        assert!(ranked[..limit]
            .iter()
            .all(|p| p.components[0].span == first));
        assert_eq!(ranked.len(), limit + 1);
        assert!(ranked[limit].components[0].span != first);
        // The other copy of the first source is a substitution behind.
        assert_eq!(source_mapq(&result), [21, 0]);
        assert_eq!(result.state_dependent, [true, false]);
    });
}

/// Check a mapper for one read, or two mates, at the start of a contig that
/// has no repeats. Placements are then made by hand.
fn with_mapper(reads: Vec<Vec<u8>>, check: impl Fn(&Mapper<'_>)) {
    let reference = [reads.concat(), Random(29).bases(600)].concat();
    let case = Case {
        mode: AnalysisMode::Dna,
        reads,
    };
    each_case(&reference, vec![case], |_, mapper| {
        check(&mapper(&MemoryBudget::new(256 << 20).unwrap(), false));
    });
}

#[test]
fn fragmented_tracebacks_grow_the_component_reservation_before_allocation() {
    with_mapper(vec![Random(19).bases(32)], |mapper| {
        let relation = mapper.profiles.relation(RelationKey::SingleEnd);
        let window = PreparedWindow {
            domain: Domain {
                mate: 0,
                contig: 0,
                orientation: GenomicOrientation::Forward,
                comparison: ComparisonPolicy::Dna,
                start: 0,
                end: 32,
            },
            classes: &[0; 32],
        };
        // Reward every other base enough to start a new component.
        let reward = 3 * mapper.policy.segment_open_cost as i64;
        let scores: Vec<_> = (0..32)
            .map(|q| [if q % 2 == 0 { reward } else { -reward }; 5])
            .collect();
        let lattice = Lattice {
            lines: vec![Line {
                window: &window,
                scores: &scores,
                shift: 0,
                incoming: Vec::new(),
            }],
            rows: 2,
            left: 1,
            relation: &relation,
            policy: mapper.policy,
        };
        let search = |limit| {
            let budget = MemoryBudget::new(limit).unwrap();
            let mut memory = MemoryAccount::new(&budget, 0);
            // Isolate the variable component storage from the fixed search buffers.
            memory.ensure(4 * size_of::<Component>()).unwrap();
            let (paths, _) = lattice.paths(mapper, None, &mut memory, 0)?;
            assert_eq!(paths[0].components.len(), 16);
            assert_eq!(memory.accounted_bytes, vec_bytes(&paths[0].components));
            Ok::<_, MapperError>(())
        };
        let bytes = 16 * size_of::<Component>();
        search(bytes).unwrap();
        assert!(search(bytes - 1).is_err());
    });
}

#[test]
fn lines_outside_the_window_have_no_emissions_on_either_strand() {
    with_mapper(vec![Random(19).bases(32)], |mapper| {
        let relation = mapper.profiles.relation(RelationKey::SingleEnd);
        for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
            let window = PreparedWindow {
                domain: Domain {
                    mate: 0,
                    contig: 0,
                    orientation,
                    comparison: ComparisonPolicy::Dna,
                    start: 0,
                    end: 4,
                },
                classes: &[0; 4],
            };
            let lattice = Lattice {
                lines: [-5, 5]
                    .into_iter()
                    .map(|shift| Line {
                        window: &window,
                        scores: &[[0; 5]; 32],
                        shift,
                        incoming: Vec::new(),
                    })
                    .collect(),
                rows: 2,
                left: 2,
                relation: &relation,
                policy: mapper.policy,
            };
            assert_eq!(lattice.half(&[], 0..2, 0..4).emissions, [OUTSIDE; 8]);
        }
    });
}

/// A component without mismatches, or with gaps if its span is longer.
fn component(
    mapper: &Mapper<'_>,
    relation: &Relation,
    atoms: std::ops::Range<usize>,
    (contig, start, end): (u64, u64, u64),
    orientation: GenomicOrientation,
) -> Component {
    let score = atoms
        .clone()
        .map(|q| mapper.profiles.upper(relation, q))
        .sum();
    let mut c = Component {
        first: atoms.start,
        end: atoms.end,
        span: CanonicalSpan {
            contig,
            start,
            end,
            orientation,
        },
        comparison: ComparisonPolicy::Dna,
        score,
    };
    if c.end - c.first != (end - start) as usize {
        c.score -= mapper.policy.gap_open_cost as i64;
    }
    c
}

fn behind(best: &Ranked, nats: i64, components: Vec<Component>) -> Ranked {
    Ranked {
        score: best.score - (nats << 32),
        relation: best.relation,
        components,
    }
}

/// The MAPQ of each source of the first placement and the shared interval of its first piece.
fn confidence(
    mapper: &Mapper<'_>,
    ranked: &[Ranked],
    overflow: Overflow,
) -> Vec<(u8, Option<std::ops::Range<u64>>)> {
    let relation = mapper.profiles.relation(ranked[0].relation);
    let groups = mapper.source_groups(&ranked[0].components, &relation);
    (mapper.component_confidence(ranked, overflow, &relation, &groups, false))
        .into_iter()
        .map(|source| {
            let evidence = source.evidence;
            let shared = source.assignment.pieces[0].shared_reference_range.clone();
            (evidence.mapq(false, is_tied(&evidence)), shared)
        })
        .collect()
}

use GenomicOrientation::{Forward, Reverse};

/// A weak piece of 28 bases and a unique one of 220. The placement without the
/// weak piece extends the other one by the three bases that fit both.
fn shifted_junction(mapper: &Mapper<'_>, orientation: GenomicOrientation) -> [Ranked; 2] {
    let relation = mapper.profiles.relation(RelationKey::SingleEnd);
    let right = |first: usize| {
        let more = 28 - first as u64;
        let span = match orientation {
            Forward => (0, 5000 - more, 5220),
            Reverse => (0, 5000, 5220 + more),
        };
        component(mapper, &relation, first..248, span, orientation)
    };
    let left = component(mapper, &relation, 0..28, (1, 700, 728), Forward);
    let best = Ranked {
        score: 100 << 32,
        relation: RelationKey::SingleEnd,
        components: vec![left, right(28)],
    };
    let extended = behind(&best, 2, vec![right(25)]);
    [best, extended]
}

#[test]
fn support_is_local_to_the_selected_source_even_without_a_competitor() {
    with_mapper(vec![Random(31).bases(248)], |mapper| {
        let [mut split, _] = shifted_junction(mapper, Forward);
        split.components[0].score = mapper.floor + (3 << 32);
        let found = confidence(mapper, &[split], Overflow::default());
        assert_eq!(found, [(13, None), (60, None)]);
    });
}

#[test]
fn single_end_confidence_tracks_the_floor_at_short_and_full_lengths() {
    let reference = Random(73).bases(400);
    let mode = AnalysisMode::MethDirectional;
    let policy = ProductionMappingPolicy::for_reference(mode, 3_100_000_000);
    // The short slice starts at a centered open syncmer and encodes 34 bits.
    let cases = [133..153, 100..150].map(|range| {
        let mut read = reference[range].to_vec();
        for base in &mut read {
            if *base == b'C' {
                *base = b'T';
            }
        }
        Case {
            mode,
            reads: vec![read],
        }
    });
    each_case(&reference, cases.into(), |i, make| {
        let mut mapper = make(&MemoryBudget::new(64 << 20).unwrap(), false);
        mapper.floor = policy.validity_floor.score();
        mapper.policy = policy.score;
        let result = mapper.map().unwrap();
        let source = result.component_confidence[0].evidence;
        let score = result.best.as_ref().unwrap().segments[0].pieces[0].score;
        let expected = margin_phred(score, mapper.floor).clamp(1, 60) as u8;
        assert_eq!(mapq(&result, source), expected);
        assert_eq!(mapq(&result, result.mapq_evidence.unwrap()), expected);
        if i == 0 {
            assert!(expected < 20, "{expected}");
        } else {
            assert_eq!(expected, 60);
        }
    });
}

#[test]
fn a_shifted_junction_keeps_the_mapq_but_not_the_ambiguous_bases() {
    with_mapper(vec![Random(31).bases(248)], |mapper| {
        for orientation in [Forward, Reverse] {
            let [split, extended] = shifted_junction(mapper, orientation);
            let [weak, unique] = &confidence(
                mapper,
                &[split.clone(), extended.clone()],
                Overflow::default(),
            )[..] else {
                panic!("two sources");
            };
            assert_eq!(*weak, (8, None));
            assert_eq!(*unique, (60, Some(5000..5220)));

            // If the extended piece wins, its three first bases are unsafe.
            let mut best = extended;
            best.score = split.score + (2 << 32);
            let found = confidence(mapper, &[best, split], Overflow::default());
            assert_eq!(found, [(60, Some(5000..5220))]);
        }
    });
}

#[test]
fn half_of_the_bases_make_the_same_locus() {
    with_mapper(vec![Random(37).bases(100)], |mapper| {
        let relation = mapper.profiles.relation(RelationKey::SingleEnd);
        let piece = |atoms: std::ops::Range<usize>, contig, start: u64| {
            let end = start + atoms.len() as u64;
            component(mapper, &relation, atoms, (contig, start, end), Forward)
        };
        let best = Ranked {
            score: 100 << 32,
            relation: RelationKey::SingleEnd,
            components: vec![piece(0..100, 0, 5000)],
        };
        for (kept, mapq) in [(50, 60), (49, 8)] {
            let first = piece(0..kept, 0, 5000);
            let second = piece(kept..100, 1, 800);
            let other = behind(&best, 2, vec![first, second]);
            let found = confidence(mapper, &[best.clone(), other], Overflow::default());
            assert_eq!(found, [(mapq, Some(5000..5000 + kept as u64))]);
        }
        // Two placements that keep half each have no base in common.
        let halves = [0..50, 50..100].map(|atoms| {
            behind(
                &best,
                2,
                vec![piece(atoms.clone(), 0, 5000 + atoms.start as u64)],
            )
        });
        let all = [&[best.clone()][..], &halves].concat();
        let found = confidence(mapper, &all, Overflow::default());
        assert_eq!(found, [(60, None)]);
        // The same bases on another diagonal, strand or conversion are not.
        let moved = piece(0..100, 0, 5001);
        let mut turned = best.components[0];
        turned.span.orientation = Reverse;
        let mut converted = best.components[0];
        converted.comparison = ComparisonPolicy::Meth(crate::mapper::align::MethConversion::C2T);
        for other in [moved, turned, converted] {
            let other = behind(&best, 2, vec![other]);
            let found = confidence(mapper, &[best.clone(), other], Overflow::default());
            assert_eq!(found, [(8, None)]);
        }
    });
}

#[test]
fn a_competitor_with_a_gap_shares_only_the_same_alignment_problem() {
    with_mapper(vec![Random(41).bases(100)], |mapper| {
        let relation = mapper.profiles.relation(RelationKey::SingleEnd);
        let piece = |first: usize, start, end| {
            component(mapper, &relation, first..100, (0, start, end), Forward)
        };
        let ranked = |c| Ranked {
            score: 100 << 32,
            relation: RelationKey::SingleEnd,
            components: vec![c],
        };
        let [plain, gapped] = [piece(0, 5000, 5100), piece(0, 5000, 5101)];
        // Other ends of the same locus, without a gap and with one.
        let [cut, cut_gapped] = [piece(3, 5003, 5100), piece(3, 5003, 5101)];
        for (best, other, expected) in [
            (plain, cut, (60, Some(5003..5100))),
            (plain, cut_gapped, (8, None)),
            (plain, gapped, (8, None)),
            (gapped, cut, (8, None)),
            (gapped, cut_gapped, (8, None)),
        ] {
            let best = ranked(best);
            let other = behind(&best, 2, vec![other]);
            assert_eq!(
                confidence(mapper, &[best, other], Overflow::default()),
                [expected]
            );
        }
        // Enough mismatches could pay for two gaps on the same diagonal.
        let mut poor = cut;
        poor.score -= 2 * mapper.policy.gap_open_cost as i64;
        let best = ranked(plain);
        let other = behind(&best, 2, vec![poor]);
        assert_eq!(
            confidence(mapper, &[best, other], Overflow::default()),
            [(8, None)]
        );
        // A further source elsewhere leaves the same gapped piece.
        let best = ranked(gapped);
        let mut other = behind(&best, 2, best.components.clone());
        let mut tail = cut;
        tail.span.contig = 1;
        other.components.push(tail);
        assert_eq!(
            confidence(mapper, &[best, other], Overflow::default()),
            [(60, Some(5000..5101))]
        );
    });
}

#[test]
fn a_unique_mate_does_not_vouch_for_a_repeated_one() {
    let mut random = Random(43);
    let reads = vec![random.bases(150), random.bases(150)];
    with_mapper(reads, |mapper| {
        let relation = mapper.profiles.relation(RelationKey::Separated);
        assert_eq!(relation.boundary, Some(150));
        for orientation in [Forward, Reverse] {
            let [first, second, copy] = match orientation {
                Forward => [5000, 5400, 5700],
                Reverse => [5400, 5000, 4700],
            };
            let mate = |atoms: std::ops::Range<usize>, start| {
                component(
                    mapper,
                    &relation,
                    atoms,
                    (0, start, start + 150),
                    orientation,
                )
            };
            let best = Ranked {
                score: 100 << 32,
                relation: RelationKey::Separated,
                components: vec![mate(0..150, first), mate(150..300, second)],
            };
            let other = behind(&best, 0, vec![mate(0..150, first), mate(150..300, copy)]);
            // One source, half of whose bases stay in place.
            let groups = mapper.source_groups(&best.components, &relation);
            assert_eq!(groups.len(), 1);
            let ranked = [best, other];
            let found = confidence(mapper, &ranked, Overflow::default());
            assert_eq!(found, [(0, Some(first..first + 150))]);
            let all = mapper.component_confidence(
                &ranked,
                Overflow::default(),
                &relation,
                &groups,
                false,
            );
            assert_eq!(all[0].assignment.pieces[1].shared_reference_range, None);
        }
    });
}

#[test]
fn another_fragment_length_moves_only_the_second_mate() {
    let fragment = Random(47).bases(150);
    let reads = vec![
        fragment[..100].to_vec(),
        reverse_complement(&fragment[50..]),
    ];
    with_mapper(reads, |mapper| {
        let relation = |length| {
            mapper.profiles.relation(RelationKey::Overlap {
                raw_fragment_length: length,
            })
        };
        let whole = |length: usize, start| {
            let end = start + length as u64;
            let relation = relation(length);
            Ranked {
                score: 100 << 32,
                relation: relation.identity,
                components: vec![Component {
                    // Whatever the reads say, there is no gap.
                    score: mapper.profiles.relation_upper(&relation),
                    ..component(mapper, &relation, 0..length, (0, start, end), Forward)
                }],
            }
        };
        let best = whole(150, 5000);
        // Both start at the same place, or end there.
        for (start, role) in [(5000, ReadRole::R1), (4990, ReadRole::R2)] {
            let mut other = whole(160, start);
            other.score -= 2 << 32;
            let of = relation(150);
            assert!(!mapper.keeps_locus(&of, &best.components, &[true], &other));
            // Only the bases that this mate reads alone have one coordinate.
            let expected = match role {
                ReadRole::R1 => 5000..5050,
                ReadRole::R2 => 5100..5150,
            };
            assert_eq!(
                confidence(mapper, &[best.clone(), other], Overflow::default()),
                [(8, Some(expected))]
            );
        }
    });
}

#[test]
fn a_shifted_junction_does_not_stand_for_the_competitor_of_the_unique_source() {
    let limit = SearchPolicy::witnesses();
    with_mapper(vec![Random(31).bases(248)], |mapper| {
        let [best, extended] = shifted_junction(mapper, Forward);
        let elsewhere = |nats, index: usize, copy| {
            let mut components = best.components.clone();
            components[index].span.contig = copy;
            behind(&best, nats, components)
        };
        // Copies of the weak piece fill the list. The unique piece has a
        // distant copy, and a close placement that shifts the junction.
        let mut ranked = vec![best.clone(), extended.clone(), elsewhere(9, 1, 5)];
        ranked.extend((0..40).map(|copy| elsewhere(3, 0, 10 + copy)));
        let mut kept = ranked.clone();
        let overflow = Overflow {
            checked_score: mapper.rank_witnesses(&mut kept),
            ..Overflow::default()
        };
        assert_eq!(kept.len(), limit + 1);
        assert_eq!(kept[limit].components[1].span.contig, 5);
        let relation = mapper.profiles.relation(best.relation);
        let source = &best.components[1..];
        assert!(mapper.keeps_locus(&relation, source, &[true], &extended));
        assert!(!mapper.keeps_assignment(&relation, source, &extended));
        // Nine nats are 39 Phred. The close placement extends the source, so
        // that others left out may shorten it.
        assert_eq!(confidence(mapper, &kept, overflow)[1], (39, None));

        // If the shifted junction itself is beyond the list, it is kept too.
        ranked[1].score = best.score - (4 << 32);
        let mut kept = ranked.clone();
        let overflow = Overflow {
            checked_score: mapper.rank_witnesses(&mut kept),
            ..Overflow::default()
        };
        assert_eq!(kept.len(), limit + 2);
        assert_eq!(kept[limit].components.len(), 1);
        assert_eq!(confidence(mapper, &kept, overflow)[1], (39, None));

        // Far behind, it shows that no close one changes any base.
        ranked[1].score = best.score - (6 << 32);
        let mut kept = ranked;
        let overflow = Overflow {
            checked_score: mapper.rank_witnesses(&mut kept),
            ..Overflow::default()
        };
        assert_eq!(kept.len(), limit + 2);
        let shared = Some(5000..5220);
        assert_eq!(confidence(mapper, &kept, overflow)[1], (39, shared));
    });
}

/// The interval of the first piece of a source.
fn shared(result: &MappingResult, source: usize) -> Option<std::ops::Range<u64>> {
    result.component_confidence[source].assignment.pieces[0]
        .shared_reference_range
        .clone()
}

#[test]
fn a_competitor_dropped_before_its_refinement_refuses_the_source_it_changes() {
    // Copies of the first element are distant, those of the second close.
    let change: Change = |copy, bases| {
        if bases[0] == b'A' {
            mismatched(copy, bases);
        } else {
            unknown(copy, bases);
        }
    };
    for (copies, changed) in [(1, 0b10), (4, 0b11)] {
        let mut random = Random(17);
        let mut elements = [random.bases(80), random.bases(80)];
        elements[0][0] = b'A';
        elements[1][0] = b'C';
        let pair = repeated_sources(AnalysisMode::Dna, elements, [copies, 40], change);
        check_pair(pair, |mapper, ranked, overflow, result| {
            assert!(!overflow.coarse_all);
            assert_eq!(overflow.coarse_changed, changed);
            // Whatever is close and was kept has the same first source.
            let relation = mapper.profiles.relation(ranked[0].relation);
            let first = &ranked[0].components[..1];
            let close = |p: &&Ranked| margin_phred(ranked[0].score, p.score) < 20;
            assert!(ranked.iter().filter(close).count() >= SearchPolicy::witnesses());
            assert!(
                (ranked.iter().filter(close)).all(|p| mapper.keeps_assignment(&relation, first, p))
            );
            assert_eq!(shared(&result, 0).is_some(), copies == 1);
            assert_eq!(shared(&result, 1), None);
        });
    }
}

#[test]
fn dropped_paths_mark_the_sources_that_their_refinement_could_change() {
    with_mapper(vec![Random(31).bases(248)], |mapper| {
        let relation = mapper.profiles.relation(RelationKey::SingleEnd);
        let piece = |atoms: std::ops::Range<usize>, contig, start: u64| {
            let end = start + atoms.len() as u64;
            component(mapper, &relation, atoms, (contig, start, end), Forward)
        };
        let [left, right] = [piece(0..100, 0, 1000), piece(140..248, 1, 5000)];
        let best = Ranked {
            score: 100 << 32,
            relation: RelationKey::SingleEnd,
            components: vec![left, right],
        };
        let mut full = vec![best.clone()];
        full.extend((0..40).map(|copy| behind(&best, 1, vec![left, piece(140..248, 9 + copy, 0)])));
        // The kept path that changes the first source is ahead of the others.
        full.push(behind(&best, 9, vec![right]));
        let marked = |components: Vec<Component>| {
            let mut paths = full.clone();
            paths.push(behind(&best, 10, components));
            CoarseDrop::rank(mapper, &mut paths).unwrap()
        };
        let elsewhere = piece(140..248, 8, 0);
        assert_eq!(marked(vec![left, elsewhere]).changed, 0b10);
        assert_eq!(marked(vec![piece(0..99, 0, 1000), elsewhere]).changed, 0b11);
        // The first source is the same, but could take in the next piece.
        let next = piece(110..130, 0, 1115);
        assert_eq!(marked(vec![left, next, elsewhere]).changed, 0b11);
        // On another contig it cannot.
        let next = piece(110..130, 3, 1115);
        assert_eq!(marked(vec![left, next, elsewhere]).changed, 0b10);

        // This holds only for the path that led before the refinement.
        let dropped = marked(vec![left, elsewhere]);
        let refined = |leader: &Ranked| dropped.overflow(std::slice::from_ref(leader));
        assert!(!refined(&best).coarse_all);
        assert_eq!(refined(&best).coarse_changed, 0b10);
        assert!(refined(&full[1]).coarse_all);

        // Beyond the last bit, any source could change.
        let mut many = full.clone();
        many[0].components = (0..65).map(|i| piece(i..i + 1, i as u64, 0)).collect();
        assert!(CoarseDrop::rank(mapper, &mut many).unwrap().all);
    });
}

#[test]
fn another_leader_forgets_which_sources_were_compared() {
    let limit = SearchPolicy::witnesses();
    let reads = vec![Random(37).bases(100), Random(41).bases(100)];
    let reference = [reads.concat(), Random(29).bases(600)].concat();
    let case = Case {
        mode: AnalysisMode::Dna,
        reads,
    };
    each_case(&reference, vec![case], |_, new_mapper| {
        let memory = MemoryBudget::new(256 << 20).unwrap();
        let mut mapper = new_mapper(&memory, false);
        let relation = mapper.profiles.relation(RelationKey::Separated);
        let cut = relation.boundary.unwrap();
        let mate = |mate, contig, start| {
            let atoms = mate_range(&relation, mate);
            let end = start + atoms.len() as u64;
            component(&mapper, &relation, atoms, (contig, start, end), Forward)
        };
        // Both mates are one source, and the second has nearby copies.
        let first = mate(0, 0, 1000);
        let grouped = Ranked {
            score: 100 << 32,
            relation: RelationKey::Separated,
            components: vec![first, mate(1, 0, 1200)],
        };
        assert_eq!(
            mapper.source_groups(&grouped.components, &relation).len(),
            1
        );
        let mut ranked = vec![grouped.clone()];
        ranked.extend(
            (1..limit as u64).map(|copy| behind(&grouped, 1, vec![first, mate(1, 0, 1200 + copy)])),
        );
        // The only one that moves the first mate.
        let moved = behind(&grouped, 2, vec![mate(0, 7, 0), mate(1, 7, 200)]);
        let winner = behind(&grouped, -1, vec![first, mate(1, 5, 0)]);
        assert_eq!(mapper.source_groups(&winner.components, &relation).len(), 2);
        assert!(first.end <= cut);

        let empty = || Witnesses {
            ranked: Vec::new(),
            overflow: Overflow::default(),
            search_limited: false,
            unsolved: Unsolved::default(),
            _memory: MemoryAccount::new(&memory, 0),
        };
        let (mut found, mut other) = (empty(), empty());
        let solution = |paths| Solution {
            paths,
            ..Solution::default()
        };
        ranked.push(moved.clone());
        found.merge(&mapper, solution(ranked), 0).unwrap();
        assert_eq!(found.ranked.len(), limit);
        assert_eq!(found.overflow.checked_score, Some(moved.score));
        assert_eq!(found.overflow.unchecked_score, None);
        other
            .merge(&mapper, solution(vec![winner.clone()]), 0)
            .unwrap();
        // The order of the searches does not matter.
        let mut reversed = (other.ranked.clone(), other.overflow);
        mapper.merge_witnesses(
            (&mut reversed.0, &mut reversed.1),
            (found.ranked.clone(), found.overflow),
            0,
        );

        let incumbent = Incumbent {
            relation: RelationKey::Overlap {
                raw_fragment_length: 150,
            },
            windows: new_mapper(&memory, false).windows,
            found: other,
        };
        mapper.compete(&mut found, incumbent).unwrap();
        for (ranked, overflow) in [reversed, (found.ranked, found.overflow)] {
            assert!(ranked[0].cmp_identity(&winner).is_eq());
            assert!(ranked.iter().all(|p| p.components[0] == first));
            assert_eq!(overflow.unchecked_score, Some(moved.score));
            assert_eq!(confidence(&mapper, &ranked, overflow)[0].1, None);
            // As if they had been compared with the new leader.
            let wrong = Overflow {
                checked_score: overflow.unchecked_score,
                ..Overflow::default()
            };
            assert_eq!(confidence(&mapper, &ranked, wrong)[0].1, Some(1000..1100));
        }
    });
}

#[test]
fn drops_of_a_search_without_the_primary_source_count_by_their_score() {
    // Without the exit of the first source, its other copy leads. Those left
    // out tie with the primary placement. If there is no such copy, the whole
    // list is far behind, and says nothing against the unique source.
    for copies in [1, 2] {
        with_repeats([copies, 40], same, |_, ranked, overflow, result| {
            assert!(overflow.coarse_overflow());
            let behind = margin_phred(ranked[0].score, overflow.unchecked_score.unwrap());
            if copies == 2 {
                assert_eq!(behind, 0);
            } else {
                assert!(behind > 100);
            }
            assert_eq!(shared(&result, 0).is_some(), copies == 1);
        });
    }
}

#[test]
fn a_relation_that_was_not_searched_may_hold_a_close_competitor() {
    // Copies of the second mate fill the list, so that the overlap of both
    // mates is not searched. Its bound falls with each base in which they
    // differ, and is 15 or 27 Phred behind.
    for (changed, close) in [(9, true), (10, false)] {
        let mut random = Random(53);
        let (first, rest) = (random.bases(190), random.bases(40));
        let mut second = [&first[100..], rest.as_slice()].concat();
        for base in second.iter_mut().skip(2).step_by(9).take(changed) {
            *base = if *base == b'A' { b'C' } else { b'A' };
        }
        let mut reference = random.bases(300);
        reference.extend(&first);
        reference.extend(&rest);
        for _ in 0..40 {
            reference.extend(random.bases(1500));
            reference.extend(&second);
        }
        reference.extend(random.bases(300));
        let case = Case {
            mode: AnalysisMode::Dna,
            reads: vec![first, reverse_complement(&second)],
        };
        repeated_case(&reference, case, |_, mapper| {
            let memory = MemoryBudget::new(256 << 20).unwrap();
            let mut mapper = mapper(&memory, true);
            let found = mapper.search().unwrap();
            assert!((found.ranked.iter()).all(|p| p.relation == RelationKey::Separated));
            let best = found.ranked[0].score;
            assert_eq!(found.least(), Some(best));
            let behind = margin_phred(best, found.overflow.unchecked_score.unwrap());
            assert!(if close { 1..20 } else { 20..30 }.contains(&behind));
            let result = mapper
                .conclude(found, &mut FinalizerScratch::new())
                .unwrap();
            assert!(!result.search_limited);
            assert_eq!(shared(&result, 0).is_none(), close);
            assert_eq!(shared(&result, 1), None);
        });
    }
}

#[test]
fn verified_shifts_follow_any_surviving_seed_after_overlap_reprojection() {
    use crate::mapper::discovery::{Sampling, SeedAnchor};
    use crate::mapper::tier1::{ClipShifts, Verified};

    let mut random = Random(77);
    let case = Case {
        mode: AnalysisMode::Dna,
        reads: vec![random.bases(100), random.bases(100)],
    };
    each_case(&random.bases(400), vec![case], |_, build| {
        let budget = MemoryBudget::new(256 << 20).unwrap();
        let mut mapper = build(&budget, true);
        assert_eq!(mapper.profiles.basic_key(), RelationKey::Separated);
        let window = PreparedWindow {
            domain: Domain {
                mate: 0,
                contig: 0,
                orientation: GenomicOrientation::Forward,
                comparison: ComparisonPolicy::Dna,
                start: 0,
                end: 200,
            },
            classes: &[0; 200],
        };
        let anchor = |start: usize, end: usize| SeedAnchor {
            physical: start..end,
            raw_role: Some(ReadRole::R1),
            mate: 0,
            orientation: GenomicOrientation::Forward,
            comparison: ComparisonPolicy::Dna,
            contig_id: 0,
            support_reference_start: 20 + start as u64,
            support_reference_end: 20 + end as u64,
            sampling: Sampling::NONE,
        };
        for starts in [[80, 30], [30, 80]] {
            mapper.windows.anchors = starts.map(|s| anchor(s, s + 10)).into();
            // A leading clip precedes both seeds on the verified arm.
            mapper.windows.clip_shifts =
                Verified([Some((anchor(10, 100), ClipShifts::all())), None])
                    .append_to(&mut mapper.windows.anchors);
            assert_eq!(mapper.windows.anchors.len(), 2);
            for length in [75, 100, 25] {
                let relation = mapper.profiles.relation(RelationKey::Overlap {
                    raw_fragment_length: length,
                });
                let mut verified = [0; 16];
                let (seeds, count) = proposals::shifts(&mapper, &relation, &window, &mut verified);
                if length == 25 {
                    assert!(seeds.is_empty());
                    assert_eq!(count, 0);
                } else {
                    assert_eq!(seeds, [20]);
                    assert_eq!(
                        &verified[..count],
                        &[16, 17, 18, 19, 21, 22, 23, 24],
                        "{starts:?}, {length}"
                    );
                }
            }
        }
    });
}
