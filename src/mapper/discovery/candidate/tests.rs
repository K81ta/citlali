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
    let mut ranking = Ranking::new(&genome.reference, queries, seeds, lengths, gap).unwrap();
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
    assert!(diagnostics.anchor_budget_reached);
    assert!(on(&anchors, 0, origin as u64, 0).is_some());
    assert!(on(&anchors, 1, origin as u64, 104).is_some());
    // The other copies still fill the rest as competitors.
    assert!((0..origin).any(|c| on(&anchors, 0, c as u64, 0).is_some()));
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
    assert!(at(0) >= seeds * (std::mem::size_of::<CandidateWindow>() + remembered));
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
