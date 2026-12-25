use super::*;
use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
use crate::input::{FastqInput, InputReader};
use crate::mapper::mapq::{margin_phred, negligible};
use crate::mapper::policy::ProductionMappingPolicy;
use std::cell::Cell;

thread_local! {
    pub(super) static DISABLED: Cell<bool> = const { Cell::new(false) };
    /// Domains that a search left out, and relations it left out as a whole.
    pub(super) static DROPPED: Cell<usize> = const { Cell::new(0) };
    pub(super) static HOPELESS: Cell<usize> = const { Cell::new(0) };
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
        let (estimate, line) = Estimate::new(halves, joins).unwrap();
        let actual = super::through(&estimate.halves, &estimate.forward, &estimate.joins);
        assert_eq!(actual, through);
        assert_eq!(Some(&estimate.best), ending.iter().max());
        assert_eq!(estimate.best, ending[line]);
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
    check: impl for<'a> FnMut(usize, &MapperFor<'a, '_>),
) {
    each_case_with(reference, cases, |_, bases| vec![b'I'; bases.len()], check);
}

/// The same with the qualities of each mate.
fn each_case_with(
    reference: &[u8],
    cases: Vec<Case>,
    qualities: impl Fn(usize, &[u8]) -> Vec<u8>,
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
                let quality = qualities(i, bases);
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
        let interpretation = FragmentInterpreter::new(adapters).interpret(raw).unwrap();
        // An adapter proves where the insert ends, so the mapper never searches
        // such mates apart. The memory test does.
        let open = (interpretation.without_direct_overlap()).unwrap_or_else(|| {
            let unknown = FragmentInterpreter::new([MateAdapter::None; 2]);
            unknown.interpret(raw).unwrap()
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
            DROPPED.set(0);
            let mut mapper = mapper(&memory, false);
            let found = mapper.search().unwrap();
            let dropped = DROPPED.get();
            (
                mapper.conclude(found, &std::env::temp_dir()).unwrap(),
                dropped,
            )
        };
        let (full, dropped) = map(true);
        assert_eq!(dropped, 0);
        let (pruned, dropped) = map(false);
        check(index, [full, pruned], dropped);
    });
}

fn mapq(result: &MappingResult, mut evidence: crate::mapper::mapq::MapqEvidence) -> u8 {
    evidence.aligned_atoms = evidence.physical_atoms;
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
    for (a, b) in full
        .component_confidence
        .iter()
        .zip(&pruned.component_confidence)
    {
        let (x, y) = (a.evidence.placement, b.evidence.placement);
        assert_eq!(a.assignment, b.assignment, "case {case}");
        assert_eq!(close(x), close(y), "case {case}");
        assert_eq!(mapq(full, x), mapq(pruned, y), "case {case}");
    }
}

/// Copies of one element at several distances from each other.
fn repeats(random: &mut Random) -> (Vec<u8>, Vec<usize>) {
    let element = random.bases(400);
    copies(random, &element)
}

fn copies(random: &mut Random, element: &[u8]) -> (Vec<u8>, Vec<usize>) {
    let mut reference = random.bases(300);
    let mut starts = Vec::new();
    for rate in [400, 60, 25, 25, 12, 12, 8, 8] {
        starts.push(reference.len());
        reference.extend(mutate(random, element, rate));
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
            assert_eq!(mapq(result, evidence), 60);
            let source = result.component_confidence[0].evidence.placement;
            assert_eq!(mapq(result, source), 60);
        }
        // Only the pruned search has no solved competitor.
        assert!(full.mapq_evidence.unwrap().observed_competitors > 0);
        let pruned = pruned.mapq_evidence.unwrap();
        assert_eq!(pruned.observed_competitors, 0);
        assert_eq!(pruned.best_competitor_score, None);
    });
}

#[test]
fn each_source_of_a_split_read_keeps_its_mapq_without_the_dropped_domains() {
    // The read joins two elements, and the first has distant copies.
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
        assert_same_confidence(0, &full, &pruned);
        assert_eq!(pruned.component_confidence.len(), 2);
        let first = pruned.component_confidence[0].evidence.placement;
        assert!(first
            .best_competitor_score
            .is_none_or(|score| margin_phred(first.best_score, score) >= 60));
        for source in &pruned.component_confidence {
            let evidence = source.evidence.placement;
            let support = evidence.seed_supported_atoms.min(60) as u8;
            assert_eq!(mapq(&pruned, evidence), support);
        }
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
fn dropping_domains_needs_no_more_memory_than_solving_all_of_them() {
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
    let overlap: Change = &|case| case.reads = ends(case, 80);
    let long_overlap: Change = &|case| case.reads = ends(case, 250);
    let adapters: Change = &|case| case.reads = long_adapters(&read(case), 1500);
    let methylation: Change = &|case| {
        case.mode = AnalysisMode::MethDirectional;
        case.reads = vec![convert_unmethylated(&read(case))];
    };
    for (name, seed, length, copies, change, questioned) in [
        ("one domain", 2, 120, 0, same, false),
        ("two domains", 3, 120, 1, same, false),
        ("three domains", 3, 120, 2, same, false),
        ("more domains", 3, 120, 8, same, false),
        ("pair", 3, 120, 8, pair, false),
        ("methylation", 3, 120, 8, methylation, false),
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
                DROPPED.set(0);
                let mut found = mapper_of.search().ok()?;
                let dropped = DROPPED.get();
                if questioned {
                    let overlap = mapper_of.question(found).ok()?;
                    mapper_of = mapper(&memory, true);
                    if overlap.disagreed() {
                        mapper_of.expect_disagreement();
                    }
                    found = mapper_of.search().ok()?;
                    mapper_of.compete(&mut found, overlap).ok()?;
                    assert!(found._memory.accounted_bytes >= retained_bytes(&found));
                }
                let result = mapper_of.conclude(found, &std::env::temp_dir()).ok()?;
                Some((result, dropped, memory.snapshot().peak_bytes))
            };
            // The smallest budget that is enough if no domain is ever dropped.
            let (_, _, needed) = map(true, 256 << 20).unwrap();
            let (full, _, _) = map(true, needed).unwrap();
            let (pruned, dropped, _) = map(false, needed).expect(name);
            assert_eq!(dropped > 0, copies >= 2, "{name}");
            assert_same_confidence(copies, &full, &pruned);
            assert!(map(true, needed - 1).is_none(), "{name}");
            // A questioned overlap keeps fewer witnesses if it drops domains.
            assert!(questioned || map(false, needed - 1).is_none(), "{name}");
        });
    }
}

#[test]
fn the_estimate_accounts_for_all_that_the_passes_hold() {
    let (reference, case) = distant_copies(3, 120, 8);
    each_case(&reference, vec![case], |_, mapper| {
        DISABLED.set(false);
        let memory = MemoryBudget::new(256 << 20).unwrap();
        let mapper = mapper(&memory, false);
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
        let estimate = lattice.estimate(windows.len(), 1000, &prep, None).unwrap();
        let pruned = estimate.prune(&mapper, &diagonals, estimate.best).unwrap();
        // All that the passes hold at the end, before they release a part.
        let halves = lattice.halves(&[]);
        let passes = forward(&halves, &estimate.joins);
        let rows: usize = (halves.iter().map(|half| half.emissions.capacity()))
            .chain((passes.iter()).flat_map(|p| [p.rows.capacity(), p.maxima.capacity()]))
            .sum();
        let steps: usize = halves.iter().map(|half| half.steps.capacity()).sum();
        let used = rows * size_of::<Score>() + steps * size_of::<Step>() + estimate.bytes(&pruned);
        let size = Size::new(windows, &diagonals);
        assert!(size.estimate_bytes(&prep, windows.len()) >= used);
    });
}

fn retained_bytes(found: &Witnesses) -> usize {
    let components: usize = found.ranked.iter().map(|w| w.components.capacity()).sum();
    found.ranked.capacity() * size_of::<Ranked>() + components * size_of::<Component>()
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
                DROPPED.set(0);
                let memory = MemoryBudget::new(256 << 20).unwrap();
                let mut mapper = mapper(&memory, false);
                let found = mapper.search().unwrap();
                assert_eq!(DROPPED.get() > 0, !disabled);
                let found = mapper.question(found).unwrap().found;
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

fn check_pair(
    (reference, case): (Vec<u8>, Case),
    check: impl Fn(&Mapper<'_>, &[Ranked], Overflow, MappingResult),
) {
    each_case(&reference, vec![case], |_, mapper| {
        let memory = MemoryBudget::new(256 << 20).unwrap();
        let mut mapper = mapper(&memory, false);
        let found = mapper.search().unwrap();
        let (ranked, overflow) = (found.ranked.clone(), found.overflow);
        let result = mapper.conclude(found, &std::env::temp_dir()).unwrap();
        assert!(!result.search_limited);
        assert_eq!(result.component_confidence.len(), 2);
        check(&mapper, &ranked, overflow, result);
    });
}

fn source_mapq(result: &MappingResult) -> [u8; 2] {
    [0, 1].map(|i| {
        let mut evidence = result.component_confidence[i].evidence.placement;
        evidence.aligned_atoms = evidence.physical_atoms;
        evidence.mapq(false, evidence.equal_best_candidates > 1)
    })
}

/// How many bases of each mate count although the placements tie.
fn accepted(mapper: &Mapper<'_>, result: MappingResult) -> [usize; 2] {
    assert!(result.equal_best_distinct_identity);
    let (record, _) = crate::mapper::finalizer::finalize_fragment(
        mapper.profiles.evidence,
        result,
        mapper.reference,
        mapper.policy,
        &mut crate::mapper::finalizer::FinalizerScratch::new(),
    )
    .unwrap();
    let record = record.into_record();
    let confidence = record.correspondence_confidence();
    let known = &record.all_best.as_ref().unwrap().raw_reference;
    ReadRole::ALL.map(|role| {
        (known.iter())
            .filter(|raw| raw.raw.role == role && confidence.acceptance(raw).is_some())
            .count()
    })
}

#[test]
fn copies_of_one_source_do_not_hide_the_competitor_of_another() {
    let limit = SearchPolicy::witnesses();
    let margins = |copies: usize| {
        let margins = std::cell::Cell::new([None; 2]);
        with_repeats([1, copies], mismatched, |_, ranked, overflow, result| {
            assert_eq!(overflow.coarse_overflow, copies > limit);
            if copies > limit {
                // The one that changes the first source follows the full list.
                assert_eq!(ranked.len(), limit + 1);
                assert!(ranked[limit].score < ranked[limit - 1].score);
            }
            assert_eq!(source_mapq(&result), [60, 21]);
            margins.set([0, 1].map(|i| {
                let evidence = result.component_confidence[i].evidence.placement;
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
        assert!(overflow.coarse_overflow);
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
fn only_close_competitors_left_out_refuse_a_shared_range() {
    // More copies than places overflow the list before it is refined.
    for (copies, change, shared) in [
        (10, unknown as Change, true),
        (40, unknown, false),
        (40, one_unknown, true),
    ] {
        with_repeats([1, copies], change, |_, ranked, overflow, result| {
            assert_eq!(overflow.coarse_overflow, copies == 40);
            let behind = |score| margin_phred(ranked[0].score, score);
            assert!((1..20).contains(&behind(ranked[1].score)));
            let pieces = &result.component_confidence[0].assignment.pieces;
            assert_eq!(pieces[0].shared_reference_range.is_some(), shared);
        });
    }
}

#[test]
fn refined_competitors_left_out_have_a_known_score() {
    // Neither source has enough copies to fill the list by itself.
    with_repeats([2, 25], unknown, |_, ranked, overflow, _| {
        let score = overflow.omitted_score.unwrap();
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
        // One or two substitutions behind, which is enough for each search.
        for (nats, limited) in [(5_i64, false), (10, true)] {
            for coarse_overflow in [false, true] {
                let overflow = Overflow {
                    coarse_overflow,
                    omitted_score: Some(best.score - (nats << 32)),
                };
                let confidence =
                    mapper.component_confidence(ranked, overflow, &relation, &groups, limited);
                let range = &confidence[0].assignment.pieces[0].shared_reference_range;
                assert_eq!(range.is_some(), !coarse_overflow, "limited: {limited}");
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

/// What a relation finds if no other relation limits it. All scores include
/// the support of the relation.
struct Searched {
    key: RelationKey,
    estimate: i64,
    refined: i64,
    upper: i64,
}

/// Search each scheduled relation on its own. `check` also takes the parts
/// that a search with a rival needs.
fn each_relation(
    mapper: &Mapper<'_>,
    mut check: impl FnMut(&PreparedRelation, &[PreparedWindow<'_>], &[Vec<isize>]),
) -> Vec<Searched> {
    let drift = SearchPolicy::CORRIDOR_SLACK;
    let domains = domain::discover(&mapper.windows, &mapper.profiles, mapper.reference, drift);
    let overlap = domain::overlap(&domains);
    let references = ReferenceWindows::new(mapper, &domains, &overlap).unwrap();
    let windows = references.windows(&domains, &overlap);
    let mut searched = Vec::new();
    for (_, key) in domain::relation_schedule(&mapper.windows, &mapper.profiles, drift) {
        let prep = PreparedRelation::new(mapper, key, &windows).unwrap();
        let active = if key == mapper.profiles.basic_key() {
            &windows.basic
        } else {
            &windows.overlap
        };
        let diagonals: Vec<_> = (active.iter())
            .map(|w| proposals::terminal_shifts(mapper, &prep, w, &mut Vec::new()))
            .collect();
        let solution = solve(mapper, &prep, active, &diagonals, None).unwrap();
        if let Some(first) = solution.paths.first() {
            assert!(solution.estimate <= first.score);
            let [estimate, refined, upper] =
                [solution.estimate, first.score, prep.upper].map(|s| s + prep.physical_support);
            searched.push(Searched {
                key,
                estimate,
                refined,
                upper,
            });
        }
        check(&prep, active, &diagonals);
    }
    searched
}

/// The least lead at which a competitor is this many Phred behind.
fn phred(margin: i64) -> i64 {
    (margin * (1000_i64 << 32)) / 4343 + 1
}

/// Both ends of a fragment.
fn mates(fragment: &[u8], length: usize) -> Vec<Vec<u8>> {
    let end = &fragment[fragment.len() - length..];
    vec![fragment[..length].to_vec(), reverse_complement(end)]
}

/// Convert most cytosines of a strand, but few of those in a CpG.
fn convert(random: &mut Random, bases: &[u8]) -> Vec<u8> {
    let mut read = convert_unmethylated(bases);
    for base in &mut read {
        if *base == b'C' && random.below(4) == 0 {
            *base = b'T';
        }
    }
    read
}

/// Overlapping mates of repeated elements, in one mode after the other. Each element is
/// a tandem repeat, so that the mates also match at other fragment lengths.
fn overlapping_pairs(random: &mut Random, count: usize, error_rate: usize) -> (Vec<u8>, Vec<Case>) {
    let unit = random.bases(11);
    let element: Vec<u8> = (0..40).flat_map(|_| mutate(random, &unit, 12)).collect();
    let (reference, starts) = copies(random, &element[..400]);
    let modes = [
        AnalysisMode::Dna,
        AnalysisMode::MethDirectional,
        AnalysisMode::MethPbat,
        AnalysisMode::Meth,
    ];
    let cases = (0..count).map(|round| {
        let mode = modes[round % modes.len()];
        let length = 110 + random.below(80);
        let start = starts[random.below(starts.len())] + random.below(400 - length);
        let mut fragment = mutate(random, &reference[start..start + length], 80);
        if random.below(3) == 0 {
            add_nearby_indels(random, &mut fragment);
        }
        if random.below(2) == 0 {
            fragment = reverse_complement(&fragment);
        }
        // PBAT reads the strand opposite to the converted one.
        let complementary = match mode {
            AnalysisMode::Meth => random.below(2) == 0,
            other => other == AnalysisMode::MethPbat,
        };
        if mode != AnalysisMode::Dna {
            fragment = convert(random, &fragment);
        }
        if complementary {
            fragment = reverse_complement(&fragment);
        }
        // Errors make the mates disagree.
        let reads = (mates(&fragment, 100).iter())
            .map(|read| mutate(random, read, error_rate))
            .collect();
        Case { mode, reads }
    });
    let cases = cases.collect();
    (reference, cases)
}

#[test]
fn pruning_across_relations_keeps_the_placement_and_its_confidence() {
    let mut random = Random(11);
    let (reference, cases) = overlapping_pairs(&mut random, 160, 60);
    let memory = MemoryBudget::new(256 << 20).unwrap();
    let mut hopeless = [0; 4];
    each_case(&reference, cases, |case, mapper| {
        let map = |disabled| {
            DISABLED.set(disabled);
            mapper(&memory, true).map().unwrap()
        };
        let full = map(true);
        HOPELESS.set(0);
        let pruned = map(false);
        hopeless[case % 4] += HOPELESS.get();
        assert_same_confidence(case, &full, &pruned);
        // A questioned overlap can forbid any limit by another relation.
        HOPELESS.set(0);
        let mut unlimited = mapper(&memory, true);
        unlimited.expect_disagreement();
        unlimited.search().unwrap();
        assert_eq!(HOPELESS.get(), 0, "case {case}");
    });
    // The cases take turns with the modes.
    assert!(hopeless.iter().all(|&count| count > 2), "{hopeless:?}");
}

#[test]
fn no_path_of_a_relation_exceeds_its_bound() {
    let mut random = Random(17);
    let (reference, cases) = overlapping_pairs(&mut random, 60, 60);
    let memory = MemoryBudget::new(256 << 20).unwrap();
    let mut relations = 0;
    each_case(&reference, cases, |case, mapper| {
        DISABLED.set(true);
        for searched in each_relation(&mapper(&memory, false), |_, _, _| {}) {
            assert!(searched.refined <= searched.upper, "case {case}");
            relations += 1;
        }
    });
    assert!(relations > 80, "{relations}");
}

#[test]
fn the_state_gain_covers_a_change_of_one_mate() {
    let mut random = Random(29);
    let (reference, cases) = overlapping_pairs(&mut random, 80, 12);
    let memory = MemoryBudget::new(256 << 20).unwrap();
    let mut gains = 0;
    each_case(&reference, cases, |case, mapper| {
        let mapper = mapper(&memory, false);
        each_relation(&mapper, |prep, _, _| {
            let (relation, routes) = (&prep.relation, &prep.emissions);
            let mut total = 0;
            for q in 0..relation.length {
                let gain = state_gain(&mapper, relation, q, &prep.conversions, routes);
                total += gain;
                gains += usize::from(gain > 0);
                let raw: Vec<_> = mapper.profiles.atom(relation, q).observations().collect();
                for &conversion in &prep.conversions {
                    let disagree = mapper.profiles.mates_disagree(relation, q, conversion);
                    for swapped in [&raw[..], &raw[..1], &raw[raw.len() - 1..]] {
                        // A source changes the bases that it aligns as
                        // methylated. A converted base is only among them if
                        // its mates disagree there. The bound covers such a
                        // base in the same pair, but not alone. So relations
                        // do not limit each other once a source with such a
                        // pair can be reported.
                        let retained = swapped.iter().all(|&raw| {
                            let read = mapper.profiles.evidence.read(raw.mate()).unwrap();
                            let base = read.sequence()[raw.raw_offset()];
                            let first =
                                (conversion == MethConversion::C2T) == (raw.mate() == ReadRole::R1);
                            base == if first { b'C' } else { b'G' }
                        });
                        if !retained && !disagree {
                            continue;
                        }
                        for route in routes {
                            let (orientation, comparison) = route.key;
                            let other = other_state(&prep.conversions, orientation);
                            let scores = genomic_likelihoods(
                                mapper.profiles.likelihood_swapping(
                                    relation,
                                    q,
                                    orientation,
                                    conversion,
                                    swapped,
                                ),
                                comparison,
                            );
                            let cost = mapper.policy.substitution_cost;
                            for (class, base) in b"ACGTN".iter().enumerate() {
                                let base = prepare_reference_base(*base);
                                let changed = base.score(scores, comparison, cost);
                                let row = route.rows[q];
                                let relaxed = row[class].max(row[other[class]]);
                                assert!(changed <= relaxed + gain, "case {case}, atom {q}");
                            }
                        }
                    }
                }
            }
            assert_eq!(prep.state_gain, total);
        });
    });
    assert!(gains > 20, "{gains}");
}

#[test]
fn a_relation_far_behind_another_is_not_solved_at_all() {
    let (reference, case) = distant_copies(3, 120, 8);
    each_case(&reference, vec![case], |_, mapper| {
        DISABLED.set(false);
        let memory = MemoryBudget::new(256 << 20).unwrap();
        let mapper = mapper(&memory, false);
        let mut checked = false;
        each_relation(&mapper, |prep, windows, diagonals| {
            let solve = |rival| solve(&mapper, prep, windows, diagonals, rival).unwrap();
            let alone = solve(None);
            assert!(!alone.paths.is_empty());
            // Solving all domains after all would return their paths.
            HOPELESS.set(0);
            let far = solve(Some(alone.estimate + phred(62)));
            assert_eq!(HOPELESS.get(), 1);
            assert!(far.paths.is_empty());
            assert!(!far.overflow.coarse_overflow);
            assert_eq!(far.overflow.omitted_score, None);
            // A closer relation leaves the best domain.
            let near = solve(Some(alone.estimate + phred(58)));
            assert_eq!(HOPELESS.get(), 1);
            assert_eq!(near.paths[0].score, alone.paths[0].score);
            assert_eq!(near.estimate, alone.estimate);
            checked = true;
        });
        assert!(checked);
    });
}

#[test]
fn a_refined_relation_does_not_drop_an_overlap_with_the_same_unseeded_gaps() {
    // Both ends of the fragment start with the same sequence, so that the mates
    // also match as an overlap of its length. They have an insertion and a
    // deletion around bases that no seed covers. Two separated mates gain
    // twice when these gaps are found, and an overlap once.
    let mut random = Random(61);
    let end = random.bases(65);
    let locus = [&end[..], &random.bases(100), &end].concat();
    let mut reference = random.bases(300);
    for rate in [1000, 12, 12] {
        reference.extend(mutate(&mut random, &locus, rate));
        reference.extend(random.bases(300));
    }
    let mut changed = end.clone();
    changed.remove(29);
    let inserted = b"ACGT"[(b"ACGT".iter().position(|&b| b == end[37]).unwrap() + 1) % 4];
    changed.insert(36, inserted);
    let fragment = [&changed[..], &locus[65..165], &changed].concat();
    let case = Case {
        mode: AnalysisMode::Dna,
        reads: mates(&fragment, 72),
    };
    let memory = MemoryBudget::new(256 << 20).unwrap();
    each_case(&reference, vec![case], |_, mapper| {
        DISABLED.set(false);
        let mut mapper = mapper(&memory, true);
        let searched = each_relation(&mapper, |_, _, _| {});
        let of = |key| searched.iter().find(|s| s.key == key).unwrap();
        let shorter = RelationKey::Overlap {
            raw_fragment_length: 65,
        };
        let (separated, overlap) = (of(RelationKey::Separated), of(shorter));
        // The refined score would drop the overlap, but the estimate does not.
        assert!(mapper.negligible(separated.refined, overlap.estimate));
        assert!(!mapper.negligible(separated.estimate, overlap.estimate));
        let found = mapper.search().unwrap();
        assert_eq!(found.ranked[0].relation, RelationKey::Separated);
        assert!(found.ranked.iter().any(|w| w.relation == shorter));
    });
}

#[test]
fn a_rival_of_the_other_conversion_keeps_the_copies_its_cpgs_exclude() {
    // The read keeps the cytosines of its CpGs. The copies have TpG there and
    // are compared as strands of the other conversion only.
    let mut random = Random(11);
    let mut element = random.bases(120);
    for i in 1..element.len() {
        if element[i - 1..=i] == *b"CG" {
            element[i] = b'A';
        }
    }
    for start in [20, 55, 90] {
        element[start..start + 2].copy_from_slice(b"CG");
    }
    let read = convert_unmethylated(&element);
    let copy: Vec<u8> = (read.iter())
        .map(|&b| if b == b'C' { b'T' } else { b })
        .collect();
    let mut reference = random.bases(300);
    for bases in [
        copy.clone(),
        mutate(&mut random, &copy, 8),
        mutate(&mut random, &copy, 8),
    ] {
        reference.extend(bases);
        reference.extend(random.bases(300));
    }
    let case = Case {
        mode: AnalysisMode::Meth,
        reads: vec![read],
    };
    each_case(&reference, vec![case], |_, mapper| {
        DISABLED.set(false);
        let memory = MemoryBudget::new(256 << 20).unwrap();
        let mapper = mapper(&memory, false);
        let mut checked = false;
        each_relation(&mapper, |prep, windows, diagonals| {
            assert_eq!(prep.conversions, [MethConversion::C2T, MethConversion::G2A]);
            let other = |w: &PreparedWindow<'_>| {
                let route = (w.domain.orientation, w.domain.comparison);
                fragment_conversion(route) == Some(MethConversion::G2A)
            };
            let diagonals: Vec<_> = (windows.iter().zip(diagonals))
                .map(|(w, shifts)| if other(w) { shifts.clone() } else { Vec::new() })
                .collect();
            let solve = |rival| solve(&mapper, prep, windows, &diagonals, rival).unwrap();
            let alone = solve(None);
            let rival = alone.estimate + phred(62);
            assert!(mapper.negligible(rival, alone.estimate));
            let kept = solve(Some(rival));
            assert_eq!(kept.paths[0].components, alone.paths[0].components);
            // The three CpGs do not make up for any distance.
            assert!(solve(Some(alone.estimate + phred(400))).paths.is_empty());
            checked = true;
        });
        assert!(checked);
    });
}

const LONGER: RelationKey = RelationKey::Overlap {
    raw_fragment_length: 120,
};
const SHORTER: RelationKey = RelationKey::Overlap {
    raw_fragment_length: 170,
};

/// Mates of 100 bases from a fragment of 120. R1 has read its three CpGs as
/// methylated, and R2 as unmethylated with a lower quality. The mates also
/// overlap by 30 bases, as a fragment of 170. A copy of that length fits them
/// as a strand of the other conversion. It has TpG where R1 lies alone and CpG
/// where R2 does, so that it comes close only if both change their state.
///
/// Weak conflicts in the shorter overlap put its relation after the longer
/// one. With few of them, it comes first.
fn a_copy_for_the_other_state(shorter_first: bool) -> (Vec<u8>, Case, [Vec<u8>; 2]) {
    const CPGS: [usize; 3] = [52, 58, 64];
    let mut random = Random(41);
    // The bases as R2 has read them. No cytosine is left.
    let mut read: Vec<u8> = (0..120).map(|_| b"AGT"[random.below(3)]).collect();
    read.copy_within(20..50, 70);
    let conflicts: &[usize] = if shorter_first {
        &[79, 89]
    } else {
        &[73, 77, 81, 85, 89, 93]
    };
    for &q in conflicts {
        read[q] = if read[q] == b'G' { b'T' } else { b'G' };
    }
    for q in CPGS {
        read[q..q + 2].copy_from_slice(b"TG");
    }
    let mut copy = [&read[..100], &read[50..]].concat();
    let mut source = read.clone();
    for q in (0..source.len() - 1).step_by(2) {
        if source[q] == b'T' && read[q + 1] != b'G' {
            source[q] = b'C';
        }
    }
    let mut first = read[..100].to_vec();
    let second = reverse_complement(&read[20..]);
    let mut qualities = [vec![b'I'; 100], vec![b'I'; 100]];
    for q in CPGS {
        source[q] = b'C';
        first[q] = b'C';
        copy[q + 50] = b'C';
        qualities[1][119 - q] = b'0';
    }
    for q in conflicts {
        qualities[1][169 - q] = b'&';
    }
    // Only a strand of the other conversion has A for these.
    for base in copy.iter_mut().step_by(3).filter(|base| **base == b'A') {
        *base = b'G';
    }
    // Unknown bases adjust the distance between the two.
    let (unknown, count) = if shorter_first {
        (&mut copy, 4)
    } else {
        (&mut source, 5)
    };
    (0..count).for_each(|i| unknown[3 + 4 * i] = b'N');
    let mut reference = random.bases(300);
    for bases in [
        source.clone(),
        copy.clone(),
        mutate(&mut random, &copy, 10),
        mutate(&mut random, &copy, 10),
    ] {
        reference.extend(bases);
        reference.extend(random.bases(300));
    }
    let case = Case {
        mode: AnalysisMode::Meth,
        reads: vec![first, second],
    };
    (reference, case, qualities)
}

#[test]
fn a_relation_that_separates_disagreeing_mates_keeps_its_state_check() {
    for shorter_first in [false, true] {
        let (reference, case, qualities) = a_copy_for_the_other_state(shorter_first);
        let quality = |mate: usize, _: &[u8]| qualities[mate].clone();
        each_case_with(&reference, vec![case], quality, |_, mapper| {
            let memory = MemoryBudget::new(256 << 20).unwrap();
            let order: Vec<_> = {
                let mapper = mapper(&memory, true);
                let drift = SearchPolicy::CORRIDOR_SLACK;
                domain::relation_schedule(&mapper.windows, &mapper.profiles, drift)
                    .into_iter()
                    .map(|(_, key)| key)
                    .collect()
            };
            let overlaps = if shorter_first {
                [SHORTER, LONGER]
            } else {
                [LONGER, SHORTER]
            };
            assert_eq!(order[1..], overlaps);
            for (disabled, questioned) in
                [(true, false), (false, false), (true, true), (false, true)]
            {
                let name = format!("{shorter_first}, {disabled}, {questioned}");
                DISABLED.set(disabled);
                let mut searched = mapper(&memory, !questioned);
                let mut found = searched.search().unwrap();
                assert!(found.has_disagreement, "{name}");
                if questioned {
                    let overlap = searched.question(found).unwrap();
                    assert!(overlap.disagreed(), "{name}");
                    searched = mapper(&memory, true);
                    searched.expect_disagreement();
                    found = searched.search().unwrap();
                    searched.compete(&mut found, overlap).unwrap();
                }
                let best = &found.ranked[0];
                assert_eq!(best.relation, LONGER, "{name}");
                let copy = (found.ranked.iter())
                    .find(|w| w.relation == SHORTER && w.components.len() == 1)
                    .expect(&name);
                assert!(margin_phred(best.score, copy.score) > 60, "{name}");
                let result = searched.conclude(found, &std::env::temp_dir()).unwrap();
                assert_eq!(result.state_dependent, [true], "{name}");
            }
        });
    }
}

#[test]
fn a_state_gain_only_has_to_leave_a_sufficient_margin() {
    let (reference, case) = distant_copies(3, 120, 0);
    each_case(&reference, vec![case], |_, mapper| {
        let memory = MemoryBudget::new(256 << 20).unwrap();
        let mut mapper = mapper(&memory, false);
        assert!(!mapper.limited);
        // The last two columns are for a complete and a limited search.
        let cases = [
            (65, 36, true, false),
            (65, 50, false, false),
            (75, 36, true, true),
            (75, 46, true, false),
            (75, 60, false, false),
            (55, 0, false, false),
        ];
        for limited in [false, true] {
            if limited {
                mapper.expect_limit();
            }
            for (gap, gain, complete, after_limit) in cases {
                assert_eq!(
                    mapper.outdone_with_state(phred(gap), 0, phred(gain)),
                    if limited { after_limit } else { complete },
                    "{gap} Phred, gain {gain}, limited: {limited}"
                );
            }
        }
    });
}
