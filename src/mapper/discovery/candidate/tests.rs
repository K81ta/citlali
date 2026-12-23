//! Each search mechanism on a small reference with known copies.
use super::*;
use crate::fragment::ObservedBlock;
use crate::mapper::align::MethConversion;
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
    let index = SearchIndex::open(&artifact, DNA, reference.reference_id()).unwrap();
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
        quality: vec![40; bases.len()],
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

fn search(genome: &Genome, queries: &[SearchRoute]) -> (Vec<CandidateWindow>, SearchDiagnostics) {
    discover(
        &genome.reference,
        std::slice::from_ref(&genome.index),
        queries,
        SearchPolicy::anchors(),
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
        subsampled: false,
        max_word_conflicts: 0,
    }
}

/// What the search beside these anchors adds to them.
fn beside(
    genome: &Genome,
    queries: &[SearchRoute; 2],
    seeds: &[CandidateWindow],
) -> Vec<CandidateWindow> {
    beside_within(genome, queries, seeds, SearchPolicy::local_anchors())
}

fn beside_within(
    genome: &Genome,
    queries: &[SearchRoute; 2],
    seeds: &[CandidateWindow],
    limit: usize,
) -> Vec<CandidateWindow> {
    let lengths = [queries[0].bases.len(), queries[1].bases.len(), 0];
    let gap = SearchPolicy::DEFAULT_MAX_MATE_GAP;
    let limits = Selection::default();
    let mut ranking =
        Ranking::new(&genome.reference, queries, seeds, lengths, gap, limits).unwrap();
    mate::rescue(&mut ranking, gap, limit).unwrap()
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
    assert!(!found.subsampled);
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
    assert!(!on(&found, 1, 0, 300).unwrap().subsampled);
    // One copy more could hold another.
    let found = beside(&genome, &queries, &seeds);
    assert!(on(&found, 1, 0, 300).unwrap().subsampled);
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
        assert!(!on(&found, 1, 0, start).unwrap().subsampled);
    }
    // One slot cannot show the tie.
    let found = beside_within(&genome, &queries, &seeds, 1);
    assert_eq!(found.len(), 1);
    assert!(found[0].subsampled);

    let (genome, queries, seeds) = tandem(SearchPolicy::LOCAL_COPIES + 1);
    let found = beside(&genome, &queries, &seeds);
    assert_eq!(found.len(), SearchPolicy::LOCAL_COPIES);
    assert!(found.iter().all(|a| a.subsampled));
}

#[test]
fn a_mate_beside_a_sampled_locus_is_uncertain() {
    let (genome, queries, mut seeds) = tandem(1);
    assert!(!beside(&genome, &queries, &seeds)[0].subsampled);
    seeds[0].subsampled = true;
    assert!(beside(&genome, &queries, &seeds)[0].subsampled);
}

#[test]
fn additional_searches_stay_within_the_budget() {
    let (genome, queries, _) = tandem(4);
    // Repeats fill the primary anchors.
    let repeat = random(87, 30);
    let contigs: Vec<_> = (0..200)
        .map(|i| [random(600 + i, 20), repeat.clone()].concat())
        .collect();
    let crowded = self::genome(&contigs);
    let copied = pair(&repeat, &random(88, 60));
    let primary = SearchPolicy::primary_anchors();
    for budget in [
        1,
        primary,
        primary + 1,
        primary + 5,
        SearchPolicy::anchors(),
    ] {
        for (genome, queries) in [(&genome, &queries), (&crowded, &copied)] {
            let (anchors, _) = discover(
                &genome.reference,
                std::slice::from_ref(&genome.index),
                queries,
                budget,
                SearchPolicy::DEFAULT_MAX_MATE_GAP,
            )
            .unwrap();
            assert!(anchors.len() <= budget);
        }
    }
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
    let (anchors, diagnostics) = search(&genome, &pair(&read, &mate));
    assert!(on(&anchors, 0, origin as u64, 0).is_some());
    assert!(on(&anchors, 1, origin as u64, 104).is_some());
    // The other copies lack too much there. A few remain as competitors, and
    // the rest is ruled out rather than cut off by the limit.
    let others = (0..origin)
        .filter(|&c| on(&anchors, 0, c as u64, 0).is_some())
        .count();
    assert_eq!(others, Selection::default().ungated);
    assert!(!diagnostics.anchor_budget_reached);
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
        // Poor bases, so that no few windows end the search before.
        let mut query = route(ReadRole::R1, &read);
        query.quality.fill(8);
        let (anchors, diagnostics) = search(&genome, &[query]);
        assert!(on(&anchors, 0, 0, 20).is_some());
        let found = (1..contigs.len() as u64)
            .filter(|&c| on(&anchors, 0, c, 20).is_some())
            .count();
        assert_eq!(found, retained, "{substitutions} substitutions");
        assert!(!diagnostics.anchor_budget_reached);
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
        let mut diagnostics = SearchDiagnostics::default();
        let selected = select(
            &seeds,
            &queries,
            &mut ranking,
            lengths,
            seeds.len(),
            limits,
            &mut diagnostics,
        )
        .unwrap();
        assert_eq!(on(&selected, 0, last, 0).is_some(), retained);
        assert_eq!(diagnostics.anchor_budget_reached, !retained);
        assert_eq!(diagnostics.limited(), !retained);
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
fn a_neighbourhood_search_needs_information_and_reliable_words() {
    let genome = genome(&[random(130, 400)]);
    let k = genome.index.key_len();
    let starts = |query: &SearchRoute, explained: std::ops::Range<usize>| {
        let packed = PackedQuery::new(query.space(), &query.bases);
        let explained = [(query.owner(), explained)];
        rescue::targets(query, &packed, &genome.index, &explained)
    };
    let any = |starts: Vec<bool>| starts.contains(&true);
    // 23 bases of four letters hold 45 bits beside an anchor, 22 do not.
    let mut query = route(ReadRole::R1, &random(131, 100));
    assert!(any(starts(&query, 0..77)));
    assert!(!any(starts(&query, 0..78)));
    // A converted base holds only one bit.
    let mut converted = route(ReadRole::R1, &[b'T'; 100]);
    converted.comparison = ComparisonPolicy::Meth(MethConversion::C2T);
    assert!(any(starts(&converted, 0..55)));
    assert!(!any(starts(&converted, 0..56)));
    // A whole mate without an anchor needs one sampling period only.
    assert!(any(starts(&route(ReadRole::R1, &random(132, k + 1)), 0..0)));

    // A word of eight bases has at most one error with a probability of 0.81
    // at Phred 10 and 0.73 at Phred 9.
    assert_eq!(k, 8);
    query.quality.fill(10);
    assert!(any(starts(&query, 0..50)));
    query.quality.fill(9);
    assert!(!any(starts(&query, 0..50)));
    // One bad base leaves a word reachable. A second one does not.
    query.quality.fill(40);
    query.quality[60] = 2;
    assert!(starts(&query, 0..50)[51]);
    assert!(starts(&query, 0..55)[56]);
    query.quality[61] = 2;
    assert!(starts(&query, 0..50)[51]);
    assert!(!starts(&query, 0..55)[56]);
}

#[test]
fn a_well_explained_pair_needs_no_neighbourhood_search() {
    let bases = random(140, 600);
    let genome = genome(std::slice::from_ref(&bases));
    let identified = |queries: &[SearchRoute], seeds: &[CandidateWindow]| {
        let lengths = observed_lengths(queries);
        let gap = SearchPolicy::DEFAULT_MAX_MATE_GAP;
        let limits = Selection::default();
        let mut ranking =
            Ranking::new(&genome.reference, queries, seeds, lengths, gap, limits).unwrap();
        pair_identified(&mut ranking).unwrap()
    };
    // Thirty matched bases are 60 bits. Both mates need them.
    for (length, expected) in [(30, true), (29, false)] {
        let queries = pair(&bases[100..160], &bases[300..300 + length]);
        let seeds = [exact(0, 0, 100, 60), exact(1, 0, 300, length)];
        assert_eq!(identified(&queries, &seeds), expected);
        assert!(!identified(&queries, &seeds[..1]));
    }
    // A single read can still continue at another source.
    let single = [route(ReadRole::R1, &bases[100..200])];
    assert!(!identified(&single, &[exact(0, 0, 100, 100)]));
    assert!(!identified(&single, &[]));
}

#[test]
fn equally_extended_copies_are_all_retained() {
    let shared = random(74, 80);
    let contigs = [
        [random(75, 50), shared.clone(), random(76, 50)].concat(),
        [random(77, 50), shared.clone(), random(78, 50)].concat(),
    ];
    let genome = genome(&contigs);
    let (anchors, diagnostics) = search(&genome, &[route(ReadRole::R1, &shared)]);
    for contig in 0..2 {
        assert!(on(&anchors, 0, contig, 50).is_some());
    }
    assert!(!diagnostics.limited());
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
    let supported = |r2| {
        let seeds = [exact(0, 0, 5000, 50), exact(1, 0, r2, 50)];
        let mut chains = chain(&seeds);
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
fn a_short_anchor_that_accounts_for_its_whole_mate_starts_a_rescue() {
    let bases = random(81, 400);
    let genome = genome(std::slice::from_ref(&bases));
    let k = genome.index.key_len();
    let explained = |bases: &[u8], length| {
        let query = route(ReadRole::R1, bases);
        let packed = PackedQuery::new(DNA, bases);
        let seed = exact(0, 0, 100, length);
        rescue::explained(&genome.reference, &query, &packed, seed, k).unwrap()
    };
    // A 25-base mate cannot hold two words with an error between them.
    let mut short = bases[100..125].to_vec();
    short[k] = complement(short[k]);
    assert_eq!(explained(&short, k), Some((0, 0..25)));
    // Neither an anchor of the same length in a mate it does not explain,
    let mut long = bases[100..160].to_vec();
    long[30..].copy_from_slice(&random(82, 30));
    assert_eq!(explained(&long, k), None);
    // nor the length that is enough by itself, depends on the rest.
    assert!(explained(&long, 2 * k).is_some());
}

#[test]
fn the_admitted_workspace_follows_the_corridor_up_to_its_limit() {
    let at = |gap| workspace_bytes(300, gap);
    // Each base has a letter and a diagonal with a mark and a score.
    let diagonal = 1 + std::mem::size_of::<mate::Diagonal>();
    assert_eq!(at(2000) - at(1000), (1 + diagonal) * 1000);
    assert_eq!(at(SearchPolicy::MAX_LOCAL_GAP), at(1 << 40));
    // Every seed can hold a remembered comparison.
    let seeds = seed_capacity(300);
    let remembered = std::mem::size_of::<Chain>() + std::mem::size_of::<Option<i32>>();
    let selection = 300 * std::mem::size_of::<i32>()
        + COMPARED_CHAINS * std::mem::size_of::<(Reverse<i32>, usize)>();
    assert!(at(0) >= seeds * (std::mem::size_of::<CandidateWindow>() + remembered) + selection);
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
    let k = genome.index.key_len();
    // Every word extends over more than two bases. All copies extend equally.
    let period = genome.index.stride() + 1;
    let (mut thinned, mut next, mut found) = (0, 0, 0);
    let mut state = DiscoverState::default();
    genome
        .index
        .matching_words(
            &genome.reference,
            crate::search::batch::WordQuery {
                bases: &repeat,
                limit: max_postings(),
                min_flank: (genome.index.stride() - 1).min(3),
                substitution_starts: None,
            },
            &mut state.scratch,
            |word| {
                let Some(hit) = word.hits.first() else {
                    return Ok(());
                };
                let length = k + usize::from(hit.left + hit.right);
                let keep = if length < k + 3 { 2 } else { PER_WORD };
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

/// What a few windows of each mate show, and the mates that they settle.
fn stage(genome: &Genome, queries: &[SearchRoute]) -> (Vec<CandidateWindow>, [f64; 3], [bool; 3]) {
    let (mut seeds, mut state) = (Vec::new(), DiscoverState::default());
    let index = |_: &SearchRoute| &genome.index;
    let bound = staged::collect(&genome.reference, index, queries, &mut state, &mut seeds).unwrap();
    merge(&mut seeds);
    sort_for_chains(&mut seeds);
    let limits = Selection {
        anchors: 0,
        ..Selection::default()
    };
    let lengths = observed_lengths(queries);
    let gap = SearchPolicy::DEFAULT_MAX_MATE_GAP;
    let mut ranking =
        Ranking::new(&genome.reference, queries, &seeds, lengths, gap, limits).unwrap();
    let settled = staged::settled(bound, &mut ranking).unwrap();
    (seeds, bound, settled)
}

fn settled(genome: &Genome, queries: &[SearchRoute]) -> [bool; 3] {
    let (_, bound, mut settled) = stage(genome, queries);
    // Leave out what the fragment does not have.
    for (settled, bound) in settled.iter_mut().zip(bound) {
        *settled &= bound != f64::INFINITY;
    }
    settled
}

#[test]
fn a_mate_is_settled_by_itself_if_it_fits_one_place() {
    let bases = random(150, 3000);
    let genome = genome(std::slice::from_ref(&bases));
    let (r1, r2) = (&bases[1000..1100], &bases[1300..1400]);
    assert_eq!(settled(&genome, &pair(r1, r2)), [true, true, false]);
    assert_eq!(
        settled(&genome, &[route(ReadRole::R1, r1)]),
        [true, false, false]
    );
    // The unexplained mate is still searched, and found by its exact words.
    let mut damaged = r2.to_vec();
    mutate(&mut damaged, 5..100, 14);
    for queries in [pair(r1, &damaged), pair(r1, &random(151, 100))] {
        assert_eq!(settled(&genome, &queries), [true, false, false]);
    }
    let (anchors, _) = search(&genome, &pair(r1, &damaged));
    assert!(on(&anchors, 0, 0, 1000).is_some() && on(&anchors, 1, 0, 1300).is_some());
    // The overlap of two mates is one query.
    let mut shared = route(ReadRole::R1, r1);
    shared.evidence = RouteEvidence::Physical {
        first: 0,
        observations: Vec::new(),
    };
    assert_eq!(settled(&genome, &[shared]), [false, false, true]);
    // The blocks of a mate in pieces are not added up.
    let blocks = [
        route(ReadRole::R1, r1),
        route(ReadRole::R1, &bases[1100..1200]),
    ];
    assert_eq!(settled(&genome, &blocks), [false; 3]);
}

#[test]
fn windows_without_room_for_a_mismatch_settle_nothing() {
    let bases = random(152, 3000);
    let genome = genome(std::slice::from_ref(&bases));
    let width = genome.index.window_len();
    for (length, expected) in [(4 * width, true), (4 * width - 1, false), (5, false)] {
        let queries = [route(ReadRole::R1, &bases[500..500 + length])];
        let (seeds, _, found) = stage(&genome, &queries);
        assert_eq!(
            (found[0], !seeds.is_empty()),
            (expected, expected),
            "{length}"
        );
    }
    // A mismatch at a poor base costs an unseen place too little.
    let mut query = route(ReadRole::R1, &bases[500..600]);
    query.quality.fill(8);
    assert_eq!(settled(&genome, &[query]), [false; 3]);
    // Good windows do not help if the rest is so poor that even the true
    // place is likely to lose more than they show.
    for (tail, expected) in [(50, true), (75, false)] {
        let mut query = route(ReadRole::R1, &bases[500..570 + tail]);
        query.quality[70..].fill(10);
        assert_eq!(!stage(&genome, &[query]).0.is_empty(), expected, "{tail}");
    }
    // Ambiguous bases leave no room for enough windows.
    let mut read = bases[500..600].to_vec();
    for i in (10..100).step_by(width) {
        read[i] = b'N';
    }
    assert_eq!(settled(&genome, &[route(ReadRole::R1, &read)]), [false; 3]);
}

#[test]
fn repeats_and_close_competitors_are_read_in_full() {
    let bases = random(153, 3000);
    let read = &bases[1000..1100];
    let mate = &bases[1300..1400];
    let with_copy = |substitutions: usize| {
        let mut copy = bases[900..1500].to_vec();
        mutate(&mut copy, 105..105 + 30 * substitutions, 30);
        genome(&[bases.clone(), copy])
    };
    for (substitutions, expected) in [(0, false), (1, false), (2, true), (3, true)] {
        let genome = with_copy(substitutions);
        let expected = [expected, expected, false];
        assert_eq!(
            settled(&genome, &pair(read, mate)),
            expected,
            "{substitutions}"
        );
    }
    // More copies of one mate than can be compared leave the other settled.
    let mut contigs = vec![bases.clone()];
    contigs.extend((0..COMPARED_CHAINS as u64).map(|i| [&random(9000 + i, 20), read].concat()));
    let genome = genome(&contigs);
    assert_eq!(settled(&genome, &pair(read, mate)), [false, true, false]);
}

#[test]
fn many_good_mismatches_of_the_leader_do_not_end_the_search() {
    let bases = random(154, 3000);
    let genome = genome(std::slice::from_ref(&bases));
    let with = |substitutions: usize, tail: u8| {
        // Four windows fit before the substitutions.
        let mut read = bases[500..650].to_vec();
        mutate(&mut read, 70..70 + 10 * substitutions, 10);
        let mut query = route(ReadRole::R1, &read);
        query.quality[110..].fill(tail);
        settled(&genome, &[query])[0]
    };
    assert!(with(1, 40));
    assert!(!with(2, 40) && !with(4, 40));
    // The errors that a poor tail announces excuse one of them at most.
    assert!(with(2, 10));
    assert!(!with(3, 10) && !with(4, 10));
}

#[test]
fn a_leader_with_many_poor_mismatches_does_not_hide_a_better_place() {
    let bases = random(155, 3000);
    let read = bases[500..650].to_vec();
    // The true place has one substitution in each window, a copy none there
    // but many at the poor bases.
    let mut origin = bases.clone();
    mutate(&mut origin, 510..580, 18);
    let copy = |poor: usize| {
        let mut copy = bases[400..750].to_vec();
        mutate(&mut copy, 100 + 80..100 + 80 + 7 * poor, 7);
        copy
    };
    let mut query = route(ReadRole::R1, &read);
    query.quality[80..].fill(11);
    let stopped = |genome: &Genome| settled(genome, std::slice::from_ref(&query))[0];
    // Each of them costs 3.5 units, and the windows bound the rest at 20.
    assert!(stopped(&genome(&[origin.clone(), copy(5)])));
    let genome = genome(&[origin, copy(9)]);
    assert!(!stopped(&genome));
    let (anchors, _) = search(&genome, std::slice::from_ref(&query));
    assert!(on(&anchors, 0, 0, 500).is_some());
}

#[test]
fn an_unseen_place_loses_the_bound() {
    let mut seen = [0; 2];
    for round in 0..20 {
        let read = random(1600 + round, 130);
        // Copies with one to twelve substitutions.
        let contigs: Vec<_> = (0..100_u64)
            .map(|i| {
                let mut copy = read.clone();
                let mut state = 2000 + 200 * round + i;
                for _ in 0..1 + i % 12 {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                    let at = (state >> 33) as usize % copy.len();
                    copy[at] = complement(read[at]);
                }
                [&random(i, 15)[..], &copy, &random(i + 7, 15)].concat()
            })
            .collect();
        let genome = genome(&contigs);
        let mut query = route(ReadRole::R1, &read);
        query.quality[..20].fill(12);
        let quality = query.quality.clone();
        let (seeds, bound, _) = stage(&genome, &[query]);
        assert!(bound[0] > 0.0);
        for (c, contig) in contigs.iter().enumerate() {
            let shown = on(&seeds, 0, c as u64, 15).is_some();
            seen[usize::from(shown)] += 1;
            // Phred 12 costs 3.8 units, a good base 5.
            let lost: f64 = (0..130)
                .filter(|&i| contig[15 + i] != read[i])
                .map(|i| if quality[i] == 12 { 3.79 } else { 5.0 })
                .sum();
            assert!(shown || lost >= bound[0] - 0.1, "{lost} {bound:?}");
        }
    }
    assert!(seen.iter().all(|&n| n > 50), "{seen:?}");
}

// Alpha satellite: the windows showed more copies than can be compared, and
// an equal one among them was dropped in silence.
#[test]
fn a_tie_among_more_copies_than_compared_stays_a_tie() {
    let read = random(160, 100);
    // Most copies differ where no window needs to be.
    let mut contigs = vec![read.clone(), read.clone()];
    for i in 0..COMPARED_CHAINS as u64 + 100 {
        let mut copy = read.clone();
        mutate(&mut copy, 66 + i as usize % 8..100, 7);
        contigs.push(copy);
    }
    let genome = genome(&contigs);
    let queries = [route(ReadRole::R1, &read)];
    assert_eq!(settled(&genome, &queries), [false; 3]);
    let (anchors, _) = search(&genome, &queries);
    assert!((0..2).all(|c| on(&anchors, 0, c, 0).is_some()));
}
