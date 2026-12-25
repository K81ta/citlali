//! Tiny exhaustive contract oracle: operation strings first, fragment cuts second.
//!
//! No production alignment recurrence, gap/connection helper, pruning bound or
//! identity-matching state is used to construct the expected answers.
use super::*;
use std::collections::BTreeMap;

type ComponentIdentity = (usize, usize, CanonicalSpan, ComparisonPolicy);
type PlacementIdentity = (RelationKey, Vec<ComponentIdentity>);

fn clip_cost(length: usize, policy: WholeFragmentScorePolicy) -> i64 {
    if length == 0 {
        0
    } else {
        policy.gap_open_cost as i64
    }
}

fn query_only(
    first: usize,
    end: usize,
    boundary: Option<usize>,
    policy: WholeFragmentScorePolicy,
) -> i64 {
    if let Some(cut) = boundary.filter(|&cut| first < cut && cut < end) {
        clip_cost(cut - first, policy) + clip_cost(end - cut, policy)
    } else {
        clip_cost(end - first, policy)
    }
}

fn emission(
    likelihoods: [i64; 4],
    reference: u8,
    comparison: ComparisonPolicy,
    substitution: u64,
) -> i64 {
    let Some(base) = b"ACGT".iter().position(|&base| base == reference) else {
        return 0;
    };
    let max_observed = likelihoods.into_iter().max().unwrap();
    // Size of the winning class in the collapsed alphabet, including
    // unconverted observations. Canonical substitutions are scored below.
    let alphabet = match comparison {
        ComparisonPolicy::Dna => b"ACGT",
        ComparisonPolicy::Meth(crate::mapper::align::MethConversion::C2T) => b"ATGT",
        ComparisonPolicy::Meth(crate::mapper::align::MethConversion::G2A) => b"ACAT",
    };
    let multiplicity = (0..4)
        .filter(|&i| likelihoods[i] == max_observed)
        .map(|i| alphabet.iter().filter(|&&b| b == alphabet[i]).count())
        .max()
        .unwrap();
    let baseline = (((multiplicity as f64).ln() * (1_u64 << 32) as f64).round() as i64)
        .min(max_observed.max(0));
    let likelihoods = likelihoods.map(|v| v - baseline);
    (0..4)
        .map(|latent| {
            let legal = latent == base
                || (comparison
                    == ComparisonPolicy::Meth(crate::mapper::align::MethConversion::C2T)
                    && base == 1
                    && latent == 3)
                || (comparison
                    == ComparisonPolicy::Meth(crate::mapper::align::MethConversion::G2A)
                    && base == 2
                    && latent == 0);
            likelihoods[latent] - if legal { 0 } else { substitution as i64 }
        })
        .max()
        .unwrap()
}

struct Operations<'a> {
    query: &'a [[i64; 4]],
    reference: &'a [u8],
    domain: &'a domain::Domain,
    query_offset: usize,
    policy: WholeFragmentScorePolicy,
    spans: BTreeMap<ComponentIdentity, (i64, usize)>,
}

impl Operations<'_> {
    // Record only paths whose first and last operations are M. Different
    // internal operation strings remain available before identity reduction.
    fn enumerate(&mut self, first: usize, start: usize, q: usize, r: usize, phase: u8, score: i64) {
        if phase == 0 {
            let (reference_start, reference_end) = match self.domain.orientation {
                GenomicOrientation::Forward => (
                    self.domain.start + start as u64,
                    self.domain.start + r as u64,
                ),
                GenomicOrientation::Reverse => {
                    (self.domain.end - r as u64, self.domain.end - start as u64)
                }
            };
            let key = (
                self.query_offset + first,
                self.query_offset + q,
                CanonicalSpan {
                    contig: self.domain.contig,
                    start: reference_start,
                    end: reference_end,
                    orientation: self.domain.orientation,
                },
                self.domain.comparison,
            );
            let entry = self.spans.entry(key).or_insert((score, 0));
            if score > entry.0 {
                *entry = (score, 1);
            } else if score == entry.0 {
                entry.1 += 1;
            }
        }
        if q < self.query.len() && r < self.reference.len() {
            self.enumerate(
                first,
                start,
                q + 1,
                r + 1,
                0,
                score
                    + emission(
                        self.query[q],
                        self.reference[r],
                        self.domain.comparison,
                        self.policy.substitution_cost,
                    ),
            );
        }
        if q < self.query.len() {
            self.enumerate(
                first,
                start,
                q + 1,
                r,
                1,
                score
                    - if phase == 1 {
                        self.policy.gap_extend_cost as i64
                    } else {
                        self.policy.gap_open_cost as i64
                    },
            );
        }
        if r < self.reference.len() {
            self.enumerate(
                first,
                start,
                q,
                r + 1,
                2,
                score
                    - if phase == 2 {
                        self.policy.gap_extend_cost as i64
                    } else {
                        self.policy.gap_open_cost as i64
                    },
            );
        }
    }
}

fn all_components(
    mapper: &Mapper<'_>,
    relation: &Relation,
    domains: &[domain::Domain],
) -> (Vec<Component>, bool) {
    let mut identities = BTreeMap::<ComponentIdentity, i64>::new();
    let mut multiple_optimal_cigars = false;
    for domain in domains {
        let (first, end) = match (relation.boundary, domain.mate) {
            (Some(boundary), 0) => (0, boundary),
            (Some(boundary), _) => (boundary, relation.length),
            (None, _) => (0, relation.length),
        };
        let query: Vec<_> = (first..end)
            .map(|q| {
                let raw = mapper.profiles.likelihood(relation, q, domain.orientation);
                let log_prior = (4_f64.ln() * (1_u64 << 32) as f64).round() as i64;
                let background = (raw.into_iter().max().unwrap() - log_prior).max(0);
                raw.map(|value| value - background)
            })
            .collect();
        let mut reference = mapper
            .reference
            .sequence_by_internal_id(domain.contig, domain.start, domain.end - domain.start)
            .unwrap();
        if domain.orientation == GenomicOrientation::Reverse {
            reference.reverse();
        }
        let mut paths = Operations {
            query: &query,
            reference: &reference,
            domain,
            query_offset: first,
            policy: mapper.policy,
            spans: BTreeMap::new(),
        };
        for (q, &likelihood) in query.iter().enumerate() {
            for (r, &reference_base) in reference.iter().enumerate() {
                paths.enumerate(
                    q,
                    r,
                    q + 1,
                    r + 1,
                    0,
                    emission(
                        likelihood,
                        reference_base,
                        domain.comparison,
                        mapper.policy.substitution_cost,
                    ),
                );
            }
        }
        for (identity, (score, optimal_cigars)) in paths.spans {
            multiple_optimal_cigars |= optimal_cigars > 1;
            identities
                .entry(identity)
                .and_modify(|old| *old = (*old).max(score))
                .or_insert(score);
        }
    }
    (
        identities
            .into_iter()
            .map(|((first, end, span, comparison), score)| Component {
                first,
                end,
                span,
                comparison,
                score,
            })
            .collect(),
        multiple_optimal_cigars,
    )
}

// The unread middle joins one origin only for disjoint, ordered genomic
// spans. Two independent origins (including an overlapping duplication)
// instead pay the same source change as a visible split.
fn joint(left: &Component, right: &Component, boundary: Option<usize>) -> bool {
    if !boundary.is_some_and(|cut| left.end <= cut && right.first >= cut)
        || left.span.contig != right.span.contig
        || left.span.orientation != right.span.orientation
        || left.comparison != right.comparison
    {
        return false;
    }
    let distance = match left.span.orientation {
        GenomicOrientation::Forward => right.span.start.checked_sub(left.span.end),
        GenomicOrientation::Reverse => left.span.start.checked_sub(right.span.end),
    };
    distance.is_some_and(|n| n <= 1000)
}

struct Cuts<'a> {
    components: &'a [Component],
    relation: &'a Relation,
    mapper: &'a Mapper<'a>,
    placements: BTreeMap<PlacementIdentity, Ranked>,
}

impl Cuts<'_> {
    fn junction_background(&self, first: usize, end: usize, comparison: ComparisonPolicy) -> i64 {
        // Test intervals have no configured primers. Score each legal
        // period directly within the interval, with no shared prefix table.
        let bit = (2.0_f64.ln() * (1_u64 << 32) as f64).round() as i64;
        let reward_limit = if comparison == ComparisonPolicy::Dna {
            2 * bit
        } else {
            bit
        };
        let observed = |q| {
            self.mapper
                .profiles
                .likelihood(self.relation, q, GenomicOrientation::Forward)
                .into_iter()
                .enumerate()
                .max_by_key(|&(_, s)| s)
                .unwrap()
        };
        let mut best = 0;
        for period in 1..=((end - first) / 2).min((self.mapper.floor / (2 * bit)) as usize) {
            let gamma = 2 * (usize::BITS - period.leading_zeros()) - 1;
            let gain = (first + period..end)
                .map(|q| {
                    let (predicted, predicted_support) = observed(q - period);
                    let (call, support) = observed(q);
                    if predicted_support <= 0 || support <= 0 {
                        0
                    } else if call == predicted {
                        support.min(reward_limit)
                    } else {
                        support.min(reward_limit) - self.mapper.policy.substitution_cost as i64
                    }
                })
                .sum::<i64>();
            best =
                best.max(gain - i64::from(gamma) * bit - self.mapper.policy.gap_open_cost as i64);
        }
        best
    }

    fn enumerate(
        &mut self,
        prefix: &mut Vec<Component>,
        score: i64,
        recognition: i64,
        explained: usize,
    ) {
        if !prefix.is_empty() {
            let completed = score
                - query_only(
                    explained,
                    self.relation.length,
                    self.relation.boundary,
                    self.mapper.policy,
                );
            let genomic = completed - recognition;
            let reported = if genomic <= self.mapper.floor {
                genomic
            } else {
                completed
            };
            let key = (
                self.relation.identity,
                prefix.iter().map(Component::identity).collect(),
            );
            self.placements.insert(
                key,
                Ranked {
                    score: reported,
                    relation: self.relation.identity,
                    components: prefix.clone(),
                },
            );
        }
        for component in self.components {
            if component.first < explained {
                continue;
            }
            let source_cost = if prefix
                .last()
                .is_some_and(|previous| !joint(previous, component, self.relation.boundary))
            {
                self.mapper.policy.segment_open_cost as i64
            } else {
                0
            };
            let spans_unread_middle = self
                .relation
                .boundary
                .is_some_and(|cut| explained <= cut && cut <= component.first);
            let intervening = if prefix.is_empty() || spans_unread_middle {
                -query_only(
                    explained,
                    component.first,
                    self.relation.boundary,
                    self.mapper.policy,
                )
            } else {
                self.junction_background(explained, component.first, component.comparison)
            };
            let next_score = score + component.score - source_cost + intervening;
            prefix.push(*component);
            self.enumerate(
                prefix,
                next_score,
                recognition + intervening.max(0),
                component.end,
            );
            prefix.pop();
        }
    }
}

fn all_placements(
    mapper: &Mapper<'_>,
    relation: &Relation,
    domains: &[domain::Domain],
) -> (Vec<Ranked>, bool) {
    let (components, multiple_optimal_cigars) = all_components(mapper, relation, domains);
    let mut cuts = Cuts {
        components: &components,
        relation,
        mapper,
        placements: BTreeMap::new(),
    };
    cuts.enumerate(&mut Vec::new(), 0, 0, 0);
    let mut placements: Vec<_> = cuts.placements.into_values().collect();
    placements.sort_by(|a, b| b.score.cmp(&a.score).then_with(|| a.cmp_identity(b)));
    (placements, multiple_optimal_cigars)
}

fn groups(placement: &Ranked, relation: &Relation) -> Vec<std::ops::Range<usize>> {
    let mut groups = Vec::<std::ops::Range<usize>>::new();
    for (index, piece) in placement.components.iter().enumerate() {
        if index > 0 && joint(&placement.components[index - 1], piece, relation.boundary) {
            groups.last_mut().unwrap().end = index + 1;
        } else {
            groups.push(index..index + 1);
        }
    }
    groups
}

fn preserves_source(
    mapper: &Mapper<'_>,
    selected: &Ranked,
    selected_relation: &Relation,
    group: std::ops::Range<usize>,
    alternative: &Ranked,
    alternative_relation: &Relation,
) -> bool {
    groups(alternative, alternative_relation)
        .into_iter()
        .any(|other| {
            group.len() == other.len()
                && selected.components[group.clone()]
                    .iter()
                    .zip(&alternative.components[other])
                    .all(|(selected, alternative)| {
                        selected.span == alternative.span
                            && selected.comparison == alternative.comparison
                            && (selected.first..selected.end)
                                .map(|q| mapper.profiles.atom(selected_relation, q))
                                .eq((alternative.first..alternative.end)
                                    .map(|q| mapper.profiles.atom(alternative_relation, q)))
                    })
        })
}

fn assert_confidence(
    mapper: &Mapper<'_>,
    selected: &Ranked,
    relation: &Relation,
    objective_witnesses: &[Ranked],
) {
    // Form the retained identity union independently of the production pooling
    // order. Equal-score objective representatives may be any legal identity.
    let identity = |placement: &Ranked| {
        (
            placement.relation,
            placement
                .components
                .iter()
                .map(|piece| (piece.first, piece.end, piece.span, piece.comparison))
                .collect::<Vec<_>>(),
        )
    };
    let mut distinct = BTreeMap::new();
    for witness in objective_witnesses {
        distinct.insert(identity(witness), witness.clone());
    }
    distinct.remove(&identity(selected));
    let retained: Vec<_> = std::iter::once(selected.clone())
        .chain(distinct.into_values())
        .collect();
    let selected_groups = groups(selected, relation);
    let actual = mapper.component_confidence(
        &retained,
        Overflow::default(),
        relation,
        &selected_groups,
        Default::default(),
    );
    assert_eq!(actual.len(), selected_groups.len());
    for (group_index, group) in selected_groups.iter().enumerate() {
        let mut preserved = 0;
        let mut alone = 0;
        let mut with_others = 0;
        let mut tied = 1;
        let mut scores = Vec::new();
        for witness in retained.iter().skip(1) {
            let other_relation = mapper.profiles.relation(witness.relation);
            let preserved_groups: Vec<_> = selected_groups
                .iter()
                .map(|target| {
                    preserves_source(
                        mapper,
                        selected,
                        relation,
                        target.clone(),
                        witness,
                        &other_relation,
                    )
                })
                .collect();
            if preserved_groups[group_index] {
                preserved += 1;
                continue;
            }
            let changed_groups = preserved_groups.iter().filter(|&&keep| !keep).count();
            if changed_groups == 1
                && groups(witness, &other_relation).len() == selected_groups.len()
            {
                alone += 1;
            } else {
                with_others += 1;
            }
            scores.push(witness.score);
            tied += u64::from(witness.score == selected.score);
        }
        let summary = &actual[group_index].evidence;
        assert_eq!(summary.preserved_competitors, preserved, "source {group:?}");
        assert_eq!(summary.changed_alone_competitors, alone, "source {group:?}");
        assert_eq!(
            summary.changed_with_others_competitors, with_others,
            "source {group:?}"
        );
        assert_eq!(summary.placement.best_score, selected.score);
        assert_eq!(
            summary.placement.best_competitor_score,
            scores.iter().copied().max()
        );
        assert_eq!(summary.placement.observed_competitors, scores.len() as u64);
        assert_eq!(summary.placement.equal_best_candidates, tied);
        assert_eq!(
            summary.placement.competitor_absent_censored,
            scores.is_empty()
        );
    }
}

fn assert_search(actual: Option<Ranked>, eligible: Vec<&Ranked>, context: &str) -> Option<Ranked> {
    match (actual.as_ref(), eligible.first()) {
        (None, None) => (),
        (Some(actual), Some(expected)) => {
            assert_eq!(
                actual.score, expected.score,
                "{context}: actual {:?}, expected {:?}",
                actual.components, expected.components
            );
            let identity = eligible
                .iter()
                .find(|candidate| actual.cmp_identity(candidate).is_eq());
            assert!(
                identity.is_some_and(|candidate| candidate.score == actual.score),
                "{context}: returned identity is excluded, illegal or incorrectly scored: {:?}",
                actual.components
            );
        }
        (actual, expected) => panic!(
            "{context}: actual {:?}, expected {:?}",
            actual.map(|p| p.score),
            expected.map(|p| p.score)
        ),
    }
    actual
}

// Supplying every diagonal isolates the correctness of the recurrence
// from the intentionally lossy index and chain selection.
fn dense_solve(
    mapper: &Mapper<'_>,
    relation: &Relation,
    domains: &[domain::Domain],
) -> Vec<Ranked> {
    let reference_windows = refine::ReferenceWindows::new(mapper, domains, &[]).unwrap();
    let windows = reference_windows.windows(domains, &[]);
    let prepared = refine::PreparedRelation::new(mapper, relation.identity, &windows).unwrap();
    let diagonals = domains
        .iter()
        .map(|d| {
            let q = mate_range(relation, d.mate);
            (1 - q.end as isize..(d.end - d.start) as isize - q.start as isize).collect()
        })
        .collect::<Vec<_>>();
    refine::solve(mapper, &prepared, &windows.basic, &diagonals)
        .unwrap()
        .paths
}

fn fixture_domains(boundary: Option<usize>, comparison: ComparisonPolicy) -> Vec<domain::Domain> {
    let mut domains = Vec::new();
    for mate in 0..if boundary.is_some() { 2 } else { 1 } {
        for contig in 0..2 {
            for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
                domains.push(domain::Domain {
                    mate,
                    contig,
                    orientation,
                    comparison,
                    start: 0,
                    end: 3,
                });
            }
        }
    }
    domains
}

fn write_fastq(path: &std::path::Path, sequence: &[u8], quality: &[u8]) {
    std::fs::write(
        path,
        [b"@oracle\n".as_slice(), sequence, b"\n+\n", quality, b"\n"].concat(),
    )
    .unwrap();
}

#[test]
fn dense_diagonal_search_matches_exhaustive_paths_and_cuts() {
    use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
    use crate::input::{FastqInput, InputReader};
    use crate::mapper::align::MethConversion;

    let temp = tempfile::tempdir().unwrap();
    let fasta = temp.path().join("reference.fa");
    let artifact = temp.path().join("reference");
    std::fs::write(&fasta, b">repeat\nAAA\n>other\nCGT\n").unwrap();
    crate::reference::prepare_reference(&fasta, &artifact).unwrap();
    let reference = CanonicalReference::open(&artifact).unwrap();
    let paths = [temp.path().join("r1.fq"), temp.path().join("r2.fq")];
    let memory = MemoryBudget::new(64 << 20).unwrap();
    let mut saw_multiple_cigars = false;
    let mut saw_multisource = false;
    let mut saw_below_floor = false;
    let mut saw_distinct_tie = false;
    // Tiny fixed windows make every legal internal alignment and every source
    // cut enumerable. Low test penalties make multi-source states observable.
    let production = crate::mapper::policy::ProductionMappingPolicy::for_reference(
        crate::mapper::model::AnalysisMode::Dna,
        16,
    );
    let regular = (production.score, production.validity_floor.score());
    let low = (
        WholeFragmentScorePolicy {
            substitution_cost: 4 << 32,
            gap_open_cost: 1 << 31,
            gap_extend_cost: 1 << 30,
            segment_open_cost: 1 << 31,
        },
        4 << 32,
    );
    let shadowed = (
        WholeFragmentScorePolicy {
            segment_open_cost: (11u64 << 32) / 10,
            ..low.0
        },
        (27i64 << 32) / 10,
    );
    use ComparisonPolicy::{Dna, Meth};
    type Case<'a> = (
        &'a [u8],
        &'a [u8],
        Option<&'a [u8]>,
        ComparisonPolicy,
        (WholeFragmentScorePolicy, i64),
        Option<u64>,
    );
    let cases: [Case<'_>; 11] = [
        (b"AAAA", b"I++I", None, Dna, regular, Some(3)),
        (b"AAAA", b"IIII", None, Dna, regular, None),
        (b"AAAA", b"II+I", None, Dna, regular, None),
        (b"ACGT", b"I!+I", None, Dna, low, None),
        (b"ACAA", b"IIII", None, Dna, low, None),
        // A high-quality mismatch costs less than the production gap/source threshold.
        (b"AAT", b"III", None, Dna, regular, None),
        (b"TTCT", b"IIII", None, Meth(MethConversion::C2T), low, None),
        (b"AG", b"II", Some(b"TT"), Dna, low, None),
        (
            b"TT",
            b"+I",
            Some(b"AG"),
            Meth(MethConversion::G2A),
            low,
            None,
        ),
        (b"CAAAA", b"IIIII", None, Dna, low, None),
        // A periodic insert wins a sparse endpoint but fails the genomic
        // floor. The ordinary genomic witness still clears it.
        (b"AAAAAA", b"IIIIII", None, Dna, shadowed, Some(1)),
    ];
    for (round, (r1, quality, r2, comparison, (policy, floor), single_end)) in
        cases.into_iter().enumerate()
    {
        write_fastq(&paths[0], r1, quality);
        if let Some(r2) = r2 {
            write_fastq(&paths[1], r2, &vec![b'I'; r2.len()]);
        }
        let source = if r2.is_some() {
            FastqInput::paired(paths[0].clone(), paths[1].clone())
        } else {
            FastqInput::single(paths[0].clone())
        };
        let mut reader = InputReader::new(vec![source], 4096).unwrap();
        let batch = reader.next_batch().unwrap().unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
            .interpret(raw)
            .unwrap();
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        let mode = match comparison {
            Dna => AnalysisMode::Dna,
            Meth(MethConversion::C2T) => AnalysisMode::MethDirectional,
            Meth(MethConversion::G2A) => AnalysisMode::MethPbat,
        };
        let mapper = Mapper::new(
            CandidateWindows::empty(evidence, mode),
            evidence,
            &reference,
            policy,
            floor,
            &memory,
            0,
        )
        .unwrap();
        let keys = if r2.is_some() {
            vec![
                RelationKey::Separated,
                RelationKey::Overlap {
                    raw_fragment_length: 3,
                },
            ]
        } else {
            vec![RelationKey::SingleEnd]
        };
        let mut all = Vec::<Ranked>::new();
        let mut witnesses = Vec::<Ranked>::new();
        for &key in &keys {
            let relation = mapper.profiles.relation(key);
            let mut domains = fixture_domains(relation.boundary, comparison);
            if let Some(end) = single_end {
                domains.truncate(1);
                domains[0].end = end;
            }
            let (expected, multiple_cigars) = all_placements(&mapper, &relation, &domains);
            saw_multiple_cigars |= multiple_cigars;
            let actual = dense_solve(&mapper, &relation, &domains);
            let selected = assert_search(
                actual.first().cloned(),
                expected.iter().collect(),
                &format!("round {round}/{key:?}"),
            )
            .unwrap();
            for witness in &actual {
                assert!(
                    expected.iter().any(|candidate| {
                        witness.cmp_identity(candidate).is_eq() && witness.score == candidate.score
                    }),
                    "round {round}/{key:?}: invalid identity or score: {:?} ({})",
                    witness.components,
                    witness.score
                );
            }
            assert_eq!(
                actual.get(1).is_some_and(|p| p.score == selected.score),
                expected.get(1).is_some_and(|p| p.score == selected.score),
                "round {round}/{key:?} distinct best identities"
            );
            let repeated = dense_solve(&mapper, &relation, &domains);
            assert_eq!(actual.len(), repeated.len());
            for (a, b) in actual.iter().zip(repeated.iter()) {
                assert!(a.cmp_identity(b).is_eq() && a.score == b.score);
            }
            saw_below_floor |= actual.iter().skip(1).any(|c| c.score <= mapper.floor);
            saw_distinct_tie |= actual.iter().skip(1).any(|c| c.score == selected.score);
            saw_multisource |= groups(&selected, &relation).len() > 1;
            assert_confidence(&mapper, &selected, &relation, &actual[1..]);
            assert_confidence(&mapper, &selected, &relation, &[]);
            let physical = (0..relation.length)
                .map(|q| {
                    let scores =
                        mapper
                            .profiles
                            .likelihood(&relation, q, GenomicOrientation::Forward);
                    let best = scores.into_iter().max().unwrap();
                    let extra =
                        (best - (4.0_f64.ln() * (1_u64 << 32) as f64).round() as i64).max(0);
                    let collapsed = match comparison {
                        Dna => false,
                        Meth(MethConversion::C2T) => scores[1] == best || scores[3] == best,
                        Meth(MethConversion::G2A) => scores[0] == best || scores[2] == best,
                    };
                    if collapsed {
                        extra / 2
                    } else {
                        extra
                    }
                })
                .sum::<i64>();
            let reference_windows = refine::ReferenceWindows::new(&mapper, &domains, &[]).unwrap();
            let windows = reference_windows.windows(&domains, &[]);
            let prepared = refine::PreparedRelation::new(&mapper, key, &windows).unwrap();
            assert_eq!(physical, prepared.physical_support);
            witnesses.extend(actual.into_iter().map(|mut p| {
                p.score += prepared.physical_support;
                p
            }));
            all.extend(expected.into_iter().map(|mut p| {
                p.score += physical;
                p
            }));
        }
        if keys.len() > 1 {
            all.sort_by_key(|a| std::cmp::Reverse(a.score));
            witnesses.sort_by_key(|a| std::cmp::Reverse(a.score));
            let selected = assert_search(
                witnesses.first().cloned(),
                all.iter().collect(),
                &format!("cross relation {round}"),
            )
            .unwrap();
            let selected_relation = mapper.profiles.relation(selected.relation);
            assert_confidence(&mapper, &selected, &selected_relation, &witnesses[1..]);
        }
    }
    assert!(saw_multiple_cigars);
    assert!(saw_multisource);
    assert!(saw_below_floor);
    assert!(saw_distinct_tie);
}

#[test]
fn separated_overlapping_spans_require_a_source_change() {
    use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
    use crate::input::{FastqInput, InputReader};

    let temp = tempfile::tempdir().unwrap();
    let fasta = temp.path().join("reference.fa");
    let artifact = temp.path().join("reference");
    std::fs::write(&fasta, b">one\nAACC\n").unwrap();
    crate::reference::prepare_reference(&fasta, &artifact).unwrap();
    let reference = CanonicalReference::open(&artifact).unwrap();
    let r1 = temp.path().join("r1.fq");
    let r2 = temp.path().join("r2.fq");
    write_fastq(&r1, b"AACC", b"IIII");
    write_fastq(&r2, b"TT", b"II");
    let mut reader = InputReader::new(vec![FastqInput::paired(r1, r2)], 4096).unwrap();
    let batch = reader.next_batch().unwrap().unwrap();
    let raw = batch.fragment(0).unwrap();
    let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
        .interpret(raw)
        .unwrap();
    let evidence = FragmentEvidenceView::new(raw, &interpretation);
    let policy = WholeFragmentScorePolicy {
        substitution_cost: 4 << 32,
        gap_open_cost: 1 << 31,
        gap_extend_cost: 1 << 30,
        segment_open_cost: 1 << 31,
    };
    let memory = MemoryBudget::new(64 << 20).unwrap();
    let mapper = Mapper::new(
        CandidateWindows::empty(evidence, AnalysisMode::Dna),
        evidence,
        &reference,
        policy,
        0,
        &memory,
        0,
    )
    .unwrap();
    let relation = mapper.profiles.relation(RelationKey::Separated);
    let domains = vec![
        domain::Domain {
            mate: 0,
            contig: 0,
            orientation: GenomicOrientation::Forward,
            comparison: ComparisonPolicy::Dna,
            start: 0,
            end: 4,
        },
        domain::Domain {
            mate: 1,
            contig: 0,
            orientation: GenomicOrientation::Forward,
            comparison: ComparisonPolicy::Dna,
            start: 0,
            end: 2,
        },
    ];
    let (expected, _) = all_placements(&mapper, &relation, &domains);
    let match_score = ((1_u64 << 32) as f64 * ((1.0 - 1e-4) / 0.25_f64).ln()).round() as i64;
    assert_eq!(
        expected[0].score,
        6 * match_score - policy.segment_open_cost as i64
    );
    let selected = assert_search(
        dense_solve(&mapper, &relation, &domains).first().cloned(),
        expected.iter().collect(),
        "separate observations covering common reference bases",
    )
    .unwrap();
    assert_eq!(groups(&selected, &relation).len(), 2);
}

#[test]
fn compatible_mates_extend_the_same_source() {
    use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
    use crate::input::{FastqInput, InputReader};

    let temp = tempfile::tempdir().unwrap();
    let fasta = temp.path().join("reference.fa");
    let artifact = temp.path().join("reference");
    std::fs::write(&fasta, b">one\nAAAA\n").unwrap();
    crate::reference::prepare_reference(&fasta, &artifact).unwrap();
    let reference = CanonicalReference::open(&artifact).unwrap();
    let r1 = temp.path().join("r1.fq");
    let r2 = temp.path().join("r2.fq");
    write_fastq(&r1, b"AA", b"II");
    write_fastq(&r2, b"TT", b"II");
    let mut reader = InputReader::new(vec![FastqInput::paired(r1, r2)], 4096).unwrap();
    let batch = reader.next_batch().unwrap().unwrap();
    let raw = batch.fragment(0).unwrap();
    let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
        .interpret(raw)
        .unwrap();
    let evidence = FragmentEvidenceView::new(raw, &interpretation);
    let policy = WholeFragmentScorePolicy {
        substitution_cost: 4 << 32,
        gap_open_cost: 1 << 31,
        gap_extend_cost: 1 << 30,
        segment_open_cost: 1 << 31,
    };
    let memory = MemoryBudget::new(64 << 20).unwrap();
    let mapper = Mapper::new(
        CandidateWindows::empty(evidence, AnalysisMode::Dna),
        evidence,
        &reference,
        policy,
        0,
        &memory,
        0,
    )
    .unwrap();
    let relation = mapper.profiles.relation(RelationKey::Separated);
    let domains = vec![
        domain::Domain {
            mate: 0,
            contig: 0,
            orientation: GenomicOrientation::Forward,
            comparison: ComparisonPolicy::Dna,
            start: 0,
            end: 2,
        },
        domain::Domain {
            mate: 1,
            contig: 0,
            orientation: GenomicOrientation::Forward,
            comparison: ComparisonPolicy::Dna,
            start: 2,
            end: 4,
        },
    ];
    let (expected, _) = all_placements(&mapper, &relation, &domains);
    let selected = assert_search(
        dense_solve(&mapper, &relation, &domains).first().cloned(),
        expected.iter().collect(),
        "free pair continuation",
    )
    .unwrap();
    let match_score = ((1_u64 << 32) as f64 * ((1.0 - 1e-4) / 0.25_f64).ln()).round() as i64;
    assert_eq!(selected.score, 4 * match_score);
    assert_eq!(groups(&selected, &relation).len(), 1);
    assert_eq!(selected.components.len(), 2);
}

#[test]
fn equal_prefixes_with_different_exit_diagonals_survive_the_same_mate_join() {
    use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
    use crate::input::{FastqInput, InputReader};
    use crate::mapper::policy::ProductionMappingPolicy;

    let left = "CAACTCGTTACCTGCTTAATTGCCAATCTGCTAACGGTGG";
    let right = "CTACGTGTTATGAGCTTATTTCACATAGCTGGAGAAAATT";
    let temp = tempfile::tempdir().unwrap();
    let fasta = temp.path().join("reference.fa");
    let artifact = temp.path().join("reference");
    std::fs::write(
        &fasta,
        format!(">one\n{left}{}{}{right}\n", "CT".repeat(11), "N".repeat(80)),
    )
    .unwrap();
    crate::reference::prepare_reference(&fasta, &artifact).unwrap();
    let reference = CanonicalReference::open(&artifact).unwrap();
    let r1 = temp.path().join("r1.fq");
    let r2 = temp.path().join("r2.fq");
    write_fastq(
        &r1,
        format!("{left}N{}", "CT".repeat(10)).as_bytes(),
        &[b'I'; 61],
    );
    write_fastq(
        &r2,
        b"AATTTTCTCCAGCTATGTGAAATAAGCTCATAACACGTAG",
        &[b'I'; 40],
    );
    let mut reader = InputReader::new(vec![FastqInput::paired(r1, r2)], 4096).unwrap();
    let batch = reader.next_batch().unwrap().unwrap();
    let raw = batch.fragment(0).unwrap();
    let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
        .interpret(raw)
        .unwrap();
    let evidence = FragmentEvidenceView::new(raw, &interpretation);
    let policy = ProductionMappingPolicy::for_reference(AnalysisMode::Dna, 182);
    let memory = MemoryBudget::new(64 << 20).unwrap();
    let mapper = Mapper::new(
        CandidateWindows::empty(evidence, AnalysisMode::Dna),
        evidence,
        &reference,
        policy.score,
        policy.validity_floor.score(),
        &memory,
        0,
    )
    .unwrap();
    let domains = [(0, 0, 62), (1, 142, 182)].map(|(mate, start, end)| domain::Domain {
        mate,
        start,
        end,
        contig: 0,
        orientation: GenomicOrientation::Forward,
        comparison: ComparisonPolicy::Dna,
    });
    let reference_windows = refine::ReferenceWindows::new(&mapper, &domains, &[]).unwrap();
    let windows = reference_windows.windows(&domains, &[]);
    let prepared =
        refine::PreparedRelation::new(&mapper, RelationKey::Separated, &windows).unwrap();
    let paths = refine::solve(
        &mapper,
        &prepared,
        &windows.basic,
        &[vec![-1, 0, 1], vec![-61]],
    )
    .unwrap()
    .paths;
    // 40M1I20M and 40M1D21M both have 60 informative matches
    // and one gap open. They terminate at different reference bases.
    let tied_ends = paths
        .iter()
        .take_while(|p| p.score == paths[0].score)
        .map(|p| {
            assert_eq!(p.components[0].span.start, 0);
            assert_eq!(p.components[1].span.start, 142);
            p.components[0].span.end
        })
        .collect::<BTreeSet<_>>();
    assert_eq!(tied_ends, BTreeSet::from([60, 62]));
}
