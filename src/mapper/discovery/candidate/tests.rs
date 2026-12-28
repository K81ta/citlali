//! Each search mechanism on a small reference with known copies.
use super::*;
use crate::fragment::ObservedBlock;
use crate::mapper::discovery::RouteEvidence;
use crate::mapper::model::GenomicOrientation;
use crate::reference::prepare_reference;

const DNA: SearchSpace = SearchSpace::Dna;

fn random(seed: u64, n: usize) -> Vec<u8> {
    let mut state = seed;
    (0..n)
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(state >> 62) as usize]
        })
        .collect()
}

fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'A',
    }
}

/// Another base at every position of the range that is a multiple of `step`.
fn mutate(bases: &mut [u8], range: std::ops::Range<usize>, step: usize) {
    for i in range.step_by(step) {
        bases[i] = complement(bases[i]);
    }
}

struct Genome {
    _dir: tempfile::TempDir,
    reference: CanonicalReference,
    index: SearchIndex,
}

fn genome(contigs: &[Vec<u8>]) -> Genome {
    genome_in(contigs, DNA)
}

fn genome_in(contigs: &[Vec<u8>], space: SearchSpace) -> Genome {
    let dir = tempfile::tempdir().unwrap();
    let (fasta, artifact) = (dir.path().join("r.fa"), dir.path().join("ref"));
    let mut text = Vec::new();
    for (i, bases) in contigs.iter().enumerate() {
        text.extend(format!(">c{i}\n").bytes());
        text.extend_from_slice(bases);
        text.push(b'\n');
    }
    std::fs::write(&fasta, text).unwrap();
    prepare_reference(&fasta, &artifact).unwrap();
    let reference = CanonicalReference::open(&artifact).unwrap();
    let index = SearchIndex::open(&artifact, space, &reference).unwrap();
    Genome {
        _dir: dir,
        reference,
        index,
    }
}

/// A read of a forward fragment, given on the reference strand.
fn route(role: ReadRole, bases: &[u8]) -> SearchRoute {
    SearchRoute {
        bases: bases.to_vec(),
        evidence: RouteEvidence::Raw(ObservedBlock {
            role,
            start: 0,
            end: bases.len(),
        }),
        orientation: GenomicOrientation::Forward,
        comparison: ComparisonPolicy::Dna,
    }
}

fn pair(r1: &[u8], r2: &[u8]) -> [SearchRoute; 2] {
    [route(ReadRole::R1, r1), route(ReadRole::R2, r2)]
}

fn search(genome: &Genome, queries: &[SearchRoute]) -> (Vec<CandidateWindow>, bool) {
    discover(
        &genome.reference,
        std::slice::from_ref(&genome.index),
        queries,
        SearchPolicy::DEFAULT_MAX_MATE_GAP,
    )
    .unwrap()
}

/// Anchors of one query on the diagonal that starts at this position.
fn on(
    anchors: &[CandidateWindow],
    query: usize,
    contig: u64,
    start: usize,
) -> Option<CandidateWindow> {
    anchors
        .iter()
        .copied()
        .find(|a| (a.query, a.contig_id, a.diagonal()) == (query, contig, start as i128))
}

fn exact(query: usize, contig_id: u64, start: usize, length: usize) -> CandidateWindow {
    CandidateWindow {
        query,
        contig_id,
        query_start: 0,
        query_end: length,
        support_reference_start: start as u64,
        support_reference_end: (start + length) as u64,
        sampling: Sampling::NONE,
        mismatches: Mismatches::default(),
    }
}

#[test]
fn work_ranking_uses_evidence_not_raw_window_length() {
    // For a 15-base exact word, both variants have a flank score of four.
    let mut long_copy = vec![b'A'; 31];
    for q in [6, 7, 23, 24] {
        long_copy[q] = b'C';
    }
    let g = genome(&[vec![b'A'; 19], long_copy]);
    let q = [route(ReadRole::R1, &[b'A'; 31])];
    let mut short = exact(0, 0, 0, 19);
    short.query_start = 6;
    short.query_end = 25;
    let mut long = exact(0, 1, 0, 31);
    long.mismatches = Mismatches(1 << 24 | 1 << 23 | 1 << 7 | 1 << 6);
    let mut seeds = vec![short, long];
    let ranks = chain(&g.reference, &q, &seeds).unwrap();
    assert_eq!((ranks[0].score, ranks[1].score), (19, 19));
    assert!(truncate(&mut seeds, 1));
    // Equal score; the lower contig ID wins.
    assert_eq!(seeds, [short]);
}

#[test]
fn coalesced_windows_charge_each_transformed_difference_once() {
    // The seed [0,12) and the seed [8,20) both cover the difference at 10.
    // The longer merged span should charge it once, plus one new error at 18.
    let query = [b'A'; 20];
    let mut genome_bases = query;
    genome_bases[10] = b'C';
    genome_bases[18] = b'C';
    let g = genome(&[vec![b'T'; 5], genome_bases.to_vec()]);
    let q = [route(ReadRole::R1, &query)];
    let mut first = exact(0, 1, 0, 12);
    first.mismatches = Mismatches(1 << 1);
    let mut second = exact(0, 1, 8, 12);
    second.query_start = 8;
    second.query_end = 20;
    second.mismatches = Mismatches(1 << 9 | 1 << 1);
    let mut seeds = vec![first, second, second];
    merge(&g.reference, &q, &mut seeds).unwrap();
    assert_eq!(seeds.len(), 1);
    let merged = seeds[0];
    assert_eq!(
        (
            merged.query_start,
            merged.query_end,
            merged.mismatches.total(),
            merged.score()
        ),
        (0, 20, 2, 14)
    );
    for length in 0..=20 {
        let expected = [10, 18].iter().filter(|&&q| q >= 20 - length).count();
        assert_eq!(
            merged.suffix_mismatches(length, &g.reference, &q).unwrap() as usize,
            expected
        );
    }
}

#[test]
fn repeated_compaction_preserves_suffix_counts_when_a_mask_overflows() {
    let query = [b'A'; 50];
    let mut sequence = query;
    for q in [1, 27, 39, 48] {
        sequence[q] = b'C';
    }
    let g = genome(&[vec![b'T'; 9], sequence.to_vec()]);
    let q = [route(ReadRole::R1, &query)];
    let seed = |start: usize, end: usize, errors: &[usize]| {
        let mut s = exact(0, 1, start, end - start);
        s.query_start = start;
        s.query_end = end;
        s.mismatches = Mismatches(
            errors
                .iter()
                .fold(0, |mask, &p| mask | (1 << (end - p - 1))),
        );
        s
    };
    let mut seeds = vec![seed(0, 31, &[1, 27])];
    for (start, end, errors, expected_mask) in [
        (20, 32, &[27][..], Some(1 << 30 | 1 << 4)),
        (22, 33, &[27][..], None),
        (24, 43, &[27, 39][..], None),
        (36, 50, &[39, 48][..], None),
    ] {
        seeds.push(seed(start, end, errors));
        merge(&g.reference, &q, &mut seeds).unwrap();
        assert_eq!(seeds.len(), 1);
        assert_eq!(seeds[0].mismatches.mask(), expected_mask);
        assert_eq!(seeds[0].query_end, end);
        for n in 0..=end {
            let expected = sequence[end - n..end]
                .iter()
                .filter(|&&b| b == b'C')
                .count();
            assert_eq!(
                seeds[0].suffix_mismatches(n, &g.reference, &q).unwrap() as usize,
                expected
            );
        }
    }
}

#[test]
fn chaining_charges_only_discrepancies_in_new_query_and_reference_support() {
    let mut seq = vec![b'A'; 32];
    // The second diagonal has one mismatch in its five newly credited bases.
    seq[18] = b'C';
    let g = genome(&[seq]);
    let q = [route(ReadRole::R1, &[b'A'; 32])];
    let first = exact(0, 0, 0, 16);
    let mut second = exact(0, 0, 11, 11);
    second.query_start = 10;
    second.query_end = 21;
    second.mismatches = Mismatches(1 << 3);
    let ranks = chain(&g.reference, &q, &[first, second]).unwrap();
    // 16 previous, +2 newly covered, -4 for the one-base diagonal shift.
    assert_eq!((ranks[1].parent, ranks[1].score), (0, 14));
}

#[test]
fn coalesced_anchor_keeps_all_marks_unless_a_word_is_clean() {
    let genome = genome(&[random(1, 100)]);
    let queries = [route(ReadRole::R1, &[b'A'; 18])];
    let mut short = exact(0, 0, 44, 12);
    short.sampling = Sampling::WORD_TIES_DROPPED;
    let mut long = exact(0, 0, 44, 18);
    for (mark, expected) in [
        (
            Sampling::WORD_UNEXAMINED,
            Sampling::WORD_UNEXAMINED.union(short.sampling),
        ),
        (Sampling::NONE, Sampling::NONE),
    ] {
        long.sampling = mark;
        let mut seeds = vec![short, long];
        merge(&genome.reference, &queries, &mut seeds).unwrap();
        assert_eq!(seeds.len(), 1);
        assert_eq!(seeds[0].sampling, expected);
    }
}

#[test]
fn truncate_keeps_the_same_hits_in_any_input_order() {
    // Equal score, query, contig and reference start: the cutoff falls
    // inside the tie, so the query start must decide which hits survive.
    let seeds: Vec<_> = (0..19)
        .map(|i| {
            let mut seed = exact(0, 0, 70, 12);
            (seed.query_start, seed.query_end) = (i, i + 12);
            seed
        })
        .collect();
    for step in [1, 7, 18] {
        let mut reordered: Vec<_> = (0..19).map(|i| seeds[i * step % 19]).collect();
        assert!(truncate(&mut reordered, 10));
        reordered.sort_by_key(|s| s.query_start);
        assert_eq!(reordered, seeds[..10]);
    }
}

#[test]
fn full_sequence_support_ranks_even_two_chains() {
    let read = random(203, 56);
    let mut partial = read.clone();
    mutate(&mut partial, 20..56, 1);
    let g = genome(&[partial, read.clone()]);
    let q = [route(ReadRole::R1, &read)];
    // The longer seed is on the worse copy. Only bases outside the seeds
    // distinguish it from the full-length match at the other locus.
    let seeds = [exact(0, 0, 0, 20), exact(0, 1, 0, 12)];
    let ranking = Ranking::new(
        &g.reference,
        &q,
        &seeds,
        observed_lengths(&q),
        SearchPolicy::DEFAULT_MAX_MATE_GAP,
        Selection::default(),
    )
    .unwrap();
    assert_eq!(ranking.order, [1, 0]);
}

/// What the search beside these anchors adds to them.
fn beside(
    genome: &Genome,
    queries: &[SearchRoute; 2],
    seeds: &[CandidateWindow],
) -> Vec<CandidateWindow> {
    let lengths = [queries[0].bases.len(), queries[1].bases.len(), 0];
    let gap = SearchPolicy::DEFAULT_MAX_MATE_GAP;
    let limits = Selection::default();
    let mut ranking =
        Ranking::new(&genome.reference, queries, seeds, lengths, gap, limits).unwrap();
    mate::rescue(&mut ranking, gap).unwrap()
}

#[test]
fn a_mate_without_an_anchor_is_found_beside_the_other() {
    let bases = random(70, 6000);
    let genome = genome(std::slice::from_ref(&bases));
    let mut mate = bases[2300..2360].to_vec();
    mutate(&mut mate, 5..60, 10);
    let queries = pair(&bases[2000..2060], &mate);
    let found = beside(&genome, &queries, &[exact(0, 0, 2000, 60)]);
    let found = on(&found, 1, 0, 2300).expect("mate in the corridor");
    assert!(!found.sampling.marked());
    // The anchor itself is an exact run.
    let span = found.query_start..found.query_end;
    let start = found.support_reference_start as usize;
    assert_eq!(mate[span.clone()], bases[start..start + span.len()]);

    // Either mate can lead.
    let queries = pair(&bases[2000..2060], &bases[2300..2360]);
    let found = beside(&genome, &queries, &[exact(1, 0, 2300, 60)]);
    assert!(on(&found, 0, 0, 2000).is_some());

    // The mate is not a pair with a read beyond the largest gap or
    // downstream of it, and unrelated sequence is no mate at all.
    for (r1, r2) in [(700, &mate[..]), (3700, &mate), (2000, &random(84, 60))] {
        let queries = pair(&bases[r1..r1 + 60], r2);
        assert!(beside(&genome, &queries, &[exact(0, 0, r1, 60)]).is_empty());
    }
}

#[test]
fn mate_rescue_requires_an_exact_word_in_its_search_space() {
    let bases = random(91, 1200);
    let genome = genome(std::slice::from_ref(&bases));
    for (comparison, word) in [
        (ComparisonPolicy::Dna, 8),
        (ComparisonPolicy::Meth(MethConversion::C2T), 10),
        (ComparisonPolicy::Meth(MethConversion::G2A), 10),
    ] {
        for longest in [word - 1, word] {
            let mut mate = bases[540..600].to_vec();
            // Errors break the word on the true diagonal, but leave ample
            // matched information on either side to pass the segment cutoff.
            mutate(&mut mate, longest..60, longest + 1);
            for base in &mut mate {
                match (comparison, *base) {
                    (ComparisonPolicy::Meth(MethConversion::C2T), b'C') => *base = b'T',
                    (ComparisonPolicy::Meth(MethConversion::G2A), b'G') => *base = b'A',
                    _ => {}
                }
            }
            let mut queries = pair(&bases[100..160], &mate);
            for query in &mut queries {
                query.comparison = comparison;
            }
            let found = beside(&genome, &queries, &[exact(0, 0, 100, 60)]);
            assert_eq!(
                on(&found, 1, 0, 540).is_some(),
                longest == word,
                "{comparison:?}, longest exact run: {longest}"
            );
        }
    }
}

#[test]
fn a_mate_beside_unsearched_copies_stays_uncertain() {
    let repeat = random(71, 60);
    let per_mate = SearchPolicy::local_loci();
    let contigs: Vec<_> = (0..=per_mate as u64)
        .map(|i| [random(100 + i, 40), repeat.clone(), random(200 + i, 400)].concat())
        .collect();
    let genome = genome(&contigs);
    let queries = pair(&repeat, &contigs[0][300..360]);
    let seeds: Vec<_> = (0..contigs.len() as u64)
        .map(|contig| exact(0, contig, 40, 60))
        .collect();
    // As many copies as are searched: the only match is the mate.
    let found = beside(&genome, &queries, &seeds[..per_mate]);
    assert_eq!(found.len(), 1);
    assert!(!on(&found, 1, 0, 300).unwrap().sampling.marked());
    // One copy more could hold another.
    let found = beside(&genome, &queries, &seeds);
    assert_eq!(
        on(&found, 1, 0, 300).unwrap().sampling,
        Sampling::MATE_COMPETITORS
    );
}

/// A mate with this many equal copies after the only locus of the other.
fn tandem(copies: usize) -> (Genome, [SearchRoute; 2], [CandidateWindow; 1]) {
    let mate = random(85, 60);
    let mut bases = random(86, 200);
    for i in 0..copies as u64 {
        bases.extend(random(500 + i, 40));
        bases.extend(&mate);
    }
    let mut damaged = mate;
    mutate(&mut damaged, 5..60, 10);
    let queries = pair(&bases[100..160], &damaged);
    (genome(&[bases]), queries, [exact(0, 0, 100, 60)])
}

#[test]
fn equal_copies_of_a_mate_in_one_corridor_compete() {
    let (genome, queries, seeds) = tandem(2);
    let found = beside(&genome, &queries, &seeds);
    assert_eq!(found.len(), 2);
    for start in [240, 340] {
        assert!(!on(&found, 1, 0, start).unwrap().sampling.marked());
    }
    let (genome, queries, seeds) = tandem(SearchPolicy::LOCAL_COPIES + 1);
    let found = beside(&genome, &queries, &seeds);
    assert_eq!(found.len(), SearchPolicy::LOCAL_COPIES);
    assert!(found.iter().all(|a| a.sampling == Sampling::MATE_CORRIDOR));
}

#[test]
fn a_mate_beside_a_sampled_locus_is_uncertain() {
    let (genome, queries, mut seeds) = tandem(1);
    assert!(!beside(&genome, &queries, &seeds)[0].sampling.marked());
    seeds[0].sampling = Sampling::WORD_TIES_DROPPED;
    assert_eq!(
        beside(&genome, &queries, &seeds)[0].sampling,
        Sampling::MATE_CORRIDOR
    );
}

#[test]
fn bases_between_seeds_decide_among_more_copies_than_anchors() {
    // Every copy shares its mate and two exact stretches. Only the bases
    // between them, too damaged in the read for a word, tell the origin.
    let (left, right, mate) = (random(72, 40), random(73, 40), random(74, 60));
    let copies = 2 * SearchPolicy::primary_anchors();
    let contigs: Vec<_> = (0..copies as u64)
        .map(|i| [&left[..], &random(300 + i, 24), &right, &mate].concat())
        .collect();
    let genome = genome(&contigs);
    let origin = copies - 1;
    let mut read = contigs[origin][..104].to_vec();
    mutate(&mut read, 43..64, 5);
    let (anchors, limited) = search(&genome, &pair(&read, &mate));
    assert!(on(&anchors, 0, origin as u64, 0).is_some());
    assert!(on(&anchors, 1, origin as u64, 104).is_some());
    // The other copies lack too much there. A few remain as competitors, and
    // the rest is ruled out rather than cut off by the limit.
    let others = (0..origin)
        .filter(|&c| on(&anchors, 0, c as u64, 0).is_some())
        .count();
    assert_eq!(others, Selection::default().ungated);
    assert!(!limited);
}

/// This many contigs that hold `shared` between unrelated bases.
fn copies(count: u64, seed: u64, shared: &[u8], after: usize) -> Vec<Vec<u8>> {
    (0..count)
        .map(|i| {
            [
                &random(seed + i, 20)[..],
                shared,
                &random(seed + 100 + i, after),
            ]
            .concat()
        })
        .collect()
}

#[test]
fn every_competitor_within_the_gate_is_retained() {
    let read = random(110, 90);
    let gate = Selection::default().gate;
    // A substitution costs its two matched bits and the mismatch.
    let cost = 2 + packed::MISMATCH;
    let near = (gate / cost) as usize;
    let ungated = Selection::default().ungated;
    for (substitutions, retained) in [(near, 3 * ungated), (near + 1, ungated)] {
        let mut copy = read.clone();
        // Within the first half, so that the second half is one seed.
        mutate(&mut copy, 10..10 + 12 * substitutions, 12);
        let mut contigs = vec![[random(111, 20), read.clone(), random(112, 20)].concat()];
        contigs.extend(copies(3 * ungated as u64, 1000, &copy, 20));
        let genome = genome(&contigs);
        let (anchors, limited) = search(&genome, &[route(ReadRole::R1, &read)]);
        assert!(on(&anchors, 0, 0, 20).is_some());
        let found = (1..contigs.len() as u64)
            .filter(|&c| on(&anchors, 0, c, 20).is_some())
            .count();
        assert_eq!(found, retained, "{substitutions} substitutions");
        assert!(!limited);
    }
}

#[test]
fn chains_beyond_the_compared_ones_limit_the_search() {
    let read = random(115, 60);
    let last = COMPARED_CHAINS as u64;
    let genome = genome(&vec![read.clone(); COMPARED_CHAINS + 1]);
    let queries = [route(ReadRole::R1, &read)];
    let seeds: Vec<_> = (0..=last).map(|c| exact(0, c, 0, 60)).collect();
    for (compared, retained) in [(COMPARED_CHAINS, false), (COMPARED_CHAINS + 1, true)] {
        // Room for every chain, so that only the comparison is limited.
        let limits = Selection {
            anchors: seeds.len(),
            compared,
            ..Selection::default()
        };
        let lengths = observed_lengths(&queries);
        let gap = SearchPolicy::DEFAULT_MAX_MATE_GAP;
        let reference = &genome.reference;
        let mut ranking = Ranking::new(reference, &queries, &seeds, lengths, gap, limits).unwrap();
        let (selected, limited) = select(&seeds, &queries, &mut ranking, lengths, limits).unwrap();
        assert_eq!(on(&selected, 0, last, 0).is_some(), retained);
        assert_eq!(limited, !retained);
    }
}

#[test]
fn a_locus_of_one_mate_passes_the_gate_for_what_the_other_may_add() {
    let bases = random(120, 600);
    let (r1, r2) = (&bases[100..160], &bases[300..360]);
    // Exact copies of R1 without any trace of R2.
    let count = 3 * Selection::default().ungated as u64;
    let mut contigs = vec![bases.clone()];
    contigs.extend(copies(count, 2000, r1, 400));
    let genome = genome(&contigs);
    let (anchors, _) = search(&genome, &pair(r1, r2));
    assert!(on(&anchors, 0, 0, 100).is_some() && on(&anchors, 1, 0, 300).is_some());
    assert!((1..=count).all(|c| on(&anchors, 0, c, 20).is_some()));
}

#[test]
fn equally_extended_copies_are_all_retained() {
    let shared = random(74, 80);
    let contigs = [
        [random(75, 50), shared.clone(), random(76, 50)].concat(),
        [random(77, 50), shared.clone(), random(78, 50)].concat(),
    ];
    let genome = genome(&contigs);
    let (anchors, limited) = search(&genome, &[route(ReadRole::R1, &shared)]);
    for contig in 0..2 {
        assert!(on(&anchors, 0, contig, 50).is_some());
    }
    assert!(!limited);
}

#[test]
fn a_repetitive_mate_leaves_room_for_the_other() {
    let repeat = random(79, 60);
    let unique = random(80, 2000);
    let mut contigs = vec![unique.clone()];
    contigs.extend((0..200).map(|i| [random(400 + i, 30), repeat.clone()].concat()));
    let genome = genome(&contigs);
    for swap in [false, true] {
        let mut queries = pair(&unique[500..560], &repeat);
        if swap {
            queries = pair(&repeat, &unique[500..560]);
        }
        let (anchors, _) = search(&genome, &queries);
        assert!(on(&anchors, usize::from(swap), 0, 500).is_some());
        assert!(anchors.iter().any(|a| a.query == usize::from(!swap)));
    }
}

#[test]
fn only_inward_facing_mates_support_each_other() {
    let queries = pair(&[b'A'; 50], &[b'A'; 50]);
    let reference = genome(&[vec![b'A'; 7000]]);
    let supported = |r2| {
        let seeds = [exact(0, 0, 5000, 50), exact(1, 0, r2, 50)];
        let mut chains = chain(&reference.reference, &queries, &seeds).unwrap();
        pair_support(&seeds, &mut chains, &queries, 100, 1000);
        [chains[0].partner, chains[1].partner] == [Some(1), Some(0)]
    };
    assert!(supported(5300));
    // Overlapping mates, and the shortest legal gap beyond the limit.
    assert!(supported(5020));
    assert!(supported(6050));
    assert!(!supported(6051));
    // Facing outward: the end of R2 lies before the start of R1.
    assert!(!supported(4900));
    assert!(!supported(4000));
}

#[test]
fn the_admitted_workspace_follows_the_corridor_up_to_its_limit() {
    let at = |gap| workspace_bytes(300, gap);
    // The packed reference needs no decoded copy. Each diagonal has a mark and a score.
    let diagonal = 1 + std::mem::size_of::<mate::Diagonal>();
    assert_eq!(at(2000) - at(1000), diagonal * 1000);
    assert_eq!(at(SearchPolicy::MAX_LOCAL_GAP), at(1 << 40));
    // Every seed can hold a remembered comparison.
    let seeds = seed_capacity(300);
    let remembered = std::mem::size_of::<Chain>() + std::mem::size_of::<Option<i32>>();
    let selection = 300 * std::mem::size_of::<i32>()
        + COMPARED_CHAINS * std::mem::size_of::<(Reverse<i32>, usize)>();
    assert!(at(0) >= seeds * (std::mem::size_of::<CandidateWindow>() + remembered) + selection);
}

#[test]
fn converted_score_ties_use_each_hits_own_flanks() {
    let seed = b"CGTTAGCG".as_slice();
    for (space, conversion) in [
        (SearchSpace::C2t, MethConversion::C2T),
        (SearchSpace::G2a, MethConversion::G2A),
    ] {
        let with_flank = |flank: &[u8]| {
            [seed, flank]
                .concat()
                .into_iter()
                .map(|b| {
                    if space == SearchSpace::G2a && b != b'N' {
                        complement(b)
                    } else {
                        b
                    }
                })
                .collect::<Vec<_>>()
        };
        let contigs = [with_flank(b"ACGAGGCC"), with_flank(b"TTTTAGAT")];
        let genome = genome_in(&contigs, space);
        let mut query = route(ReadRole::R1, &with_flank(b"ACTTACGN"));
        query.comparison = ComparisonPolicy::Meth(conversion);
        let queries = [query];
        let mut found = Vec::new();
        collect(
            &genome.reference,
            &genome.index,
            0,
            &queries[0],
            Probe::Independent,
            &mut DiscoverState::default(),
            |window| {
                if window.query_start == 0 && window.support_reference_start == 0 {
                    // In the longer hit the first flank base is a mismatch,
                    // but C/T (or G/A) at offset 9 is equivalent.
                    for start in 0..window.query_end {
                        let expected = (start..window.query_end)
                            .filter(|&q| {
                                let digit = space.digit(queries[0].bases[q]);
                                digit.is_none()
                                    || digit != space.digit(contigs[window.contig_id as usize][q])
                            })
                            .count();
                        assert_eq!(
                            window.suffix_mismatches(
                                window.query_end - start,
                                &genome.reference,
                                &queries
                            )? as usize,
                            expected
                        );
                    }
                    found.push((window.contig_id, window.query_end, window.score()));
                }
                Ok(())
            },
        )
        .unwrap();
        // Two matches tie five bases with one mismatch.
        assert!(found.contains(&(0, 10, 10)));
        assert!(found.contains(&(1, 13, 10)));
    }
}

#[test]
fn a_paired_split_keeps_its_shorter_piece_at_every_reference_phase() {
    let bases = random(58319, 400);
    let g = genome(std::slice::from_ref(&bases));
    for conversion in [MethConversion::C2T, MethConversion::G2A] {
        let comparison = ComparisonPolicy::Meth(conversion);
        let index = SearchIndex::converted_for_test(&g.reference, search_space(comparison));
        for start in 10..15 {
            for short_first in [false, true] {
                let mut short = bases[start..start + 50].to_vec();
                short[24] = b'N';
                let long = &bases[200..300];
                let read = if short_first {
                    [short.as_slice(), long].concat()
                } else {
                    [long, short.as_slice()].concat()
                };
                let mut query = route(ReadRole::R1, &read);
                query.comparison = comparison;
                let offset = if short_first { 0 } else { long.len() };
                let mut found = false;
                collect(
                    &g.reference,
                    &index,
                    0,
                    &query,
                    Probe::Paired,
                    &mut DiscoverState::default(),
                    |hit| {
                        found |= hit.diagonal() == start as i128 - offset as i128
                            && hit.query_start >= offset
                            && hit.query_end <= offset + 50;
                        Ok(())
                    },
                )
                .unwrap();
                assert!(found, "{conversion:?} {start} {short_first}");
            }
        }
    }
}

#[test]
fn weaker_converted_hits_do_not_mark_or_displace_the_best_hit() {
    let read = random(816, 106);
    // The word at read offset four starts at position five on the first
    // source. Its 20-base copies exceed the probe budget. In the larger
    // case, two complete windows on the other source must not suppress
    // right-prefix narrowing on this one.
    for count in [64, 256] {
        let mut copies = vec![read[4..24].to_vec(); count];
        copies.push([b"N", &read[..26]].concat());
        copies.push(read[26..].to_vec());
        for conversion in [MethConversion::C2T, MethConversion::G2A] {
            let mut query = route(ReadRole::R1, &read);
            query.comparison = ComparisonPolicy::Meth(conversion);
            let space = search_space(query.comparison);
            let g = genome_in(&copies, space);
            let index = SearchIndex::converted_for_test(&g.reference, space);
            assert_eq!((index.key_len(), index.stride()), (16, 5));
            let mut kept = Vec::new();
            collect(
                &g.reference,
                &index,
                0,
                &query,
                Probe::Independent,
                &mut DiscoverState::default(),
                |hit| {
                    kept.push(hit);
                    Ok(())
                },
            )
            .unwrap();
            assert!(kept.contains(&exact(0, count as u64, 1, 26)));
            assert!(kept
                .iter()
                .all(|hit| hit.contig_id >= count as u64 && !hit.sampling.marked()));
        }
    }
}

#[test]
fn converted_ties_are_marked_before_full_chain_comparison() {
    for (space, conversion, base, counterpart) in [
        (SearchSpace::C2t, MethConversion::C2T, b'C', b'T'),
        (SearchSpace::G2a, MethConversion::G2A, b'G', b'A'),
    ] {
        let mut read = random(816, 52);
        read[26] = base;
        let mut decoy = read.clone();
        decoy[26] = counterpart;
        let mut query = route(ReadRole::R1, &read);
        query.comparison = ComparisonPolicy::Meth(conversion);

        // The small-reference word budget is 8 × (stride + 1) = 16.
        // All copies have the same converted score, including the true copy.
        let mut copies = vec![decoy.clone(); 20];
        copies.push(read.clone());
        {
            let g = genome_in(&copies, space);
            assert_eq!(g.index.stride(), 1);
            let mut kept = Vec::new();
            collect(
                &g.reference,
                &g.index,
                0,
                &query,
                Probe::Independent,
                &mut DiscoverState::default(),
                |hit| {
                    kept.push(hit);
                    Ok(())
                },
            )
            .unwrap();
            assert!(kept
                .iter()
                .any(|hit| hit.contig_id == 20 && hit.query_start <= 26 && hit.query_end > 26));
            assert!(kept
                .iter()
                .all(|hit| hit.sampling == Sampling::WORD_TIES_DROPPED));
        }

        // With only two copies, both survive seed collection; the original
        // bases are still scored when the chains are compared.
        let g = genome_in(&[decoy, read], space);
        let (kept, _) = search(&g, &[query]);
        assert_eq!(kept.first().map(|s| s.contig_id), Some(1));
        assert!(kept.iter().any(|s| s.contig_id == 0));
        assert!(kept.iter().all(|s| !s.sampling.marked()));
    }
}

#[test]
fn a_bare_word_is_enough_for_dense_but_not_sparse_queries_on_a_small_reference() {
    let origin = b"AGTATGAAGAGTTAGTA";
    for (space, comparison) in [
        (DNA, ComparisonPolicy::Dna),
        (
            SearchSpace::C2t,
            ComparisonPolicy::Meth(MethConversion::C2T),
        ),
        (
            SearchSpace::G2a,
            ComparisonPolicy::Meth(MethConversion::G2A),
        ),
    ] {
        // 100 kb selects k=8 for DNA and k=9 in both converted spaces.
        let genome = genome_in(&[origin.to_vec(), vec![b'N'; 100_000]], space);
        let k = genome.index.key_len();
        assert_eq!(
            (k, genome.index.stride()),
            (if space == DNA { 8 } else { 9 }, 1)
        );
        let boundary = 2 * (k + 1);
        for (length, matched, expected) in [
            (boundary - 1, k, true),
            (boundary, k, false),
            (boundary, k + 1, true),
        ] {
            let mut bases = vec![b'N'; length];
            bases[..matched].copy_from_slice(&origin[..matched]);
            let mut query = route(ReadRole::R1, &bases);
            query.comparison = comparison;
            let mut found = false;
            collect(
                &genome.reference,
                &genome.index,
                0,
                &query,
                Probe::Independent,
                &mut DiscoverState::default(),
                |w| {
                    if w.contig_id == 0 && w.query_start == 0 && w.support_reference_start == 0 {
                        found = true;
                    }
                    Ok(())
                },
            )
            .unwrap();
            assert_eq!(found, expected, "{space:?} len={length} matched={matched}");
        }
    }
}

#[cfg(feature = "diagnostics")]
#[test]
fn thinned_hits_are_counted_without_resolving_them() {
    let repeat = random(90, 60);
    let copies = 100;
    let contigs: Vec<_> = (0..copies)
        .map(|i| [random(700 + i, 20), repeat.clone(), random(900 + i, 20)].concat())
        .collect();
    let genome = genome(&contigs);
    // Every word extends over more than two bases. All copies extend equally.
    let period = genome.index.stride() + 1;
    let (mut thinned, mut next, mut found) = (0, 0, 0);
    let mut state = DiscoverState::default();
    genome
        .index
        .matching_words(
            &genome.reference,
            genome.index.word_query(&repeat, max_postings(), false),
            &mut state.scratch,
            |word| {
                let Some(hit) = word.hits.first() else {
                    return Ok(());
                };
                let keep = if hit.score < 3 { 2 } else { PER_WORD };
                let kept = if word.hits.len() <= keep {
                    word.hits.len()
                } else if word.start < next {
                    0
                } else {
                    next = word.start + period;
                    word.hits.len().min(keep * period)
                };
                thinned += word.hits.len() - kept;
                found += kept;
                Ok(())
            },
        )
        .unwrap();
    crate::diagnostics::begin_test();
    let mut emitted = 0;
    let query = route(ReadRole::R1, &repeat);
    let probe = Probe::Independent;
    collect(
        &genome.reference,
        &genome.index,
        0,
        &query,
        probe,
        &mut state,
        |_| {
            emitted += 1;
            Ok(())
        },
    )
    .unwrap();
    assert!(thinned > 1000);
    assert_eq!(crate::diagnostics::search_counts().thinned, thinned as u64);
    assert_eq!(emitted, found);
}

#[test]
fn retained_bases_affect_rank_but_do_not_hide_a_converted_copy() {
    for (conversion, from, to) in [
        (MethConversion::C2T, b'C', b'T'),
        (MethConversion::G2A, b'G', b'A'),
    ] {
        let mut read = random(205, 90);
        read[40..44].fill(from);
        let mut rival = read.clone();
        rival[40..44].fill(to);
        let mut copies = vec![read.clone()];
        // Four ordinary substitutions on different copies outrank the rival.
        for at in 25..29 {
            let mut copy = read.clone();
            copy[at] = complement(read[at]);
            copies.push(copy);
        }
        copies.push(rival);
        let mut distant = read.clone();
        mutate(&mut distant, 30..34, 1);
        copies.push(distant);
        for comparison in [ComparisonPolicy::Meth(conversion), ComparisonPolicy::Dna] {
            let mut query = route(ReadRole::R1, &read);
            query.comparison = comparison;
            let g = genome_in(&copies, query.space());
            let (kept, limited) = search(&g, &[query]);
            assert!(!limited);
            assert_eq!(kept[0].contig_id, 0);
            for c in 1..=4 {
                assert!(on(&kept, 0, c, 0).is_some());
            }
            assert_eq!(
                on(&kept, 0, 5, 0).is_some(),
                comparison != ComparisonPolicy::Dna
            );
            assert!(on(&kept, 0, 6, 0).is_none());
            assert!(kept.iter().all(|a| !a.sampling.marked()));
        }
    }
}

#[test]
fn paired_gate_combines_conversion_support_and_observes_the_anchor_limit() {
    let mut read = random(206, 120);
    for at in [24, 84] {
        read[at..at + 2].fill(b'C');
    }
    let mut queries = pair(&read[..60], &read[60..]);
    for query in &mut queries {
        query.comparison = ComparisonPolicy::Meth(MethConversion::C2T);
    }
    let mut rival = read.clone();
    for at in [24, 84] {
        rival[at..at + 2].fill(b'T');
    }
    let genome = genome_in(&[read, rival], SearchSpace::C2t);
    let seeds = [
        exact(0, 0, 0, 60),
        exact(1, 0, 60, 60),
        exact(0, 1, 0, 60),
        exact(1, 1, 60, 60),
    ];
    let lengths = observed_lengths(&queries);
    for anchors in [2, 3, 4] {
        let limits = Selection {
            anchors,
            ungated: 0,
            gate: 0,
            ..Selection::default()
        };
        let mut ranking =
            Ranking::new(&genome.reference, &queries, &seeds, lengths, 0, limits).unwrap();
        let (kept, limited) = select(&seeds, &queries, &mut ranking, lengths, limits).unwrap();
        assert_eq!(kept.len(), anchors);
        assert_eq!(limited, anchors < 4);
        assert_eq!(kept[0].contig_id, 0);
        assert_eq!(kept[0].sampling.marked(), anchors == 2);
        assert_eq!(kept[1].sampling.marked(), limited);
    }
}
