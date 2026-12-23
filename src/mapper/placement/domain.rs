//! Fixed, merged reference windows and reference-supported physical geometry.
use super::*;

#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Domain {
    pub mate: u8,
    pub contig: u64,
    pub orientation: GenomicOrientation,
    pub comparison: ComparisonPolicy,
    pub start: u64,
    pub end: u64,
}
impl Domain {
    pub fn span(&self, first: usize, end: usize) -> CanonicalSpan {
        let (start, end) = match self.orientation {
            GenomicOrientation::Forward => (self.start + first as u64, self.start + end as u64),
            GenomicOrientation::Reverse => (self.end - end as u64, self.end - first as u64),
        };
        CanonicalSpan {
            contig: self.contig,
            start,
            end,
            orientation: self.orientation,
        }
    }
    fn group(&self) -> (u8, u64, GenomicOrientation, ComparisonPolicy) {
        (self.mate, self.contig, self.orientation, self.comparison)
    }
}

fn merge(mut windows: Vec<Domain>) -> Vec<Domain> {
    windows.sort_unstable_by_key(|d| (d.group(), d.start, d.end));
    let mut merged: Vec<Domain> = Vec::with_capacity(windows.len());
    for window in windows {
        if let Some(previous) = merged.last_mut() {
            if previous.group() == window.group() && window.start <= previous.end {
                previous.end = previous.end.max(window.end);
                continue;
            }
        }
        merged.push(window);
    }
    merged
}

pub(super) fn discover(
    windows: &CandidateWindows,
    profiles: &Profiles<'_>,
    reference: &CanonicalReference,
    drift: usize,
) -> Vec<Domain> {
    let basic = profiles.relation(profiles.basic_key());
    // Finite candidate corridor near each seed-implied complete observation.
    let slack = drift.min(crate::mapper::policy::SearchPolicy::CORRIDOR_SLACK) as u64;
    merge(
        windows
            .anchors
            .iter()
            .map(|window| {
                let mate = window.mate;
                let query = &window.physical;
                let span = mate_range(&basic, mate);
                let before = (query.start - span.start) as u64;
                let after = (span.end - query.end) as u64;
                let contig = window.contig_id;
                let (start, end) = match window.orientation {
                    GenomicOrientation::Forward => (
                        window
                            .support_reference_start
                            .saturating_sub(before + slack),
                        window.support_reference_end.saturating_add(after + slack),
                    ),
                    GenomicOrientation::Reverse => (
                        window.support_reference_start.saturating_sub(after + slack),
                        window.support_reference_end.saturating_add(before + slack),
                    ),
                };
                Domain {
                    mate,
                    contig,
                    orientation: window.orientation,
                    comparison: window.comparison,
                    start,
                    end: end.min(reference.contigs()[contig as usize].base_length),
                }
            })
            .collect(),
    )
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct LocatedAnchor {
    query: usize,
    coordinate: u64,
    contig: u64,
    orientation: GenomicOrientation,
    comparison: ComparisonPolicy,
}
fn located_anchors(windows: &CandidateWindows) -> Vec<LocatedAnchor> {
    let mut anchors = Vec::with_capacity(windows.anchors.len().saturating_mul(2));
    for window in &windows.anchors {
        let query = &window.physical;
        let (first, last) = match window.orientation {
            GenomicOrientation::Forward => (
                window.support_reference_start,
                window.support_reference_end - 1,
            ),
            GenomicOrientation::Reverse => (
                window.support_reference_end - 1,
                window.support_reference_start,
            ),
        };
        for (query, coordinate) in [(query.start, first), (query.end - 1, last)] {
            anchors.push(LocatedAnchor {
                query,
                coordinate,
                contig: window.contig_id,
                orientation: window.orientation,
                comparison: window.comparison,
            });
        }
    }
    anchors.sort_unstable();
    anchors.dedup();
    anchors
}

pub(super) fn relation_schedule(
    windows: &CandidateWindows,
    profiles: &Profiles<'_>,
    drift: usize,
) -> Vec<(Cost, RelationKey)> {
    let basic = profiles.relation(profiles.basic_key());
    let Some(boundary) = basic.boundary else {
        let upper = if basic.identity == RelationKey::SingleEnd {
            profiles.maximum
        } else {
            profiles.relation_upper(&basic)
        };
        return vec![(upper, basic.identity)];
    };
    let mut schedule = vec![(profiles.maximum, basic.identity)];
    let anchors = located_anchors(windows);
    let left_count = anchors.iter().filter(|a| a.query < boundary).count();
    let mut intervals = Vec::with_capacity(left_count * (anchors.len() - left_count));
    for a in anchors.iter().filter(|a| a.query < boundary) {
        let raw_a = profiles.atom(&basic, a.query).first.raw_offset();
        for b in anchors.iter().filter(|b| {
            b.query >= boundary
                && a.contig == b.contig
                && a.orientation == b.orientation
                && a.comparison == b.comparison
        }) {
            let raw_b = profiles.atom(&basic, b.query).first.raw_offset();
            let delta = match a.orientation {
                GenomicOrientation::Forward => b.coordinate as i128 - a.coordinate as i128,
                GenomicOrientation::Reverse => a.coordinate as i128 - b.coordinate as i128,
            };
            let interval = profiles.overlap_lengths(
                raw_a,
                raw_b,
                delta,
                drift.min(crate::mapper::policy::SearchPolicy::CORRIDOR_SLACK),
            );
            if !interval.is_empty() {
                let exact = profiles.overlap_lengths(raw_a, raw_b, delta, 0).next();
                intervals.push((interval, exact));
            }
        }
    }
    if intervals.is_empty() {
        return schedule;
    }
    intervals.sort_unstable_by_key(|(range, exact)| (range.start, range.end, *exact));
    intervals.dedup();
    // Sorted intervals may cover the same length for many anchor pairs.
    // Score their union once, then apply each interval's unchanged threshold.
    let mut scored_through = 0;
    let lengths = intervals.iter().flat_map(|(range, _)| {
        let uncovered = range.start.max(scored_through)..range.end;
        scored_through = scored_through.max(range.end);
        uncovered
    });
    let support = profiles.overlap_support(lengths);
    let mut proposed = vec![false; support.len()];
    for (range, exact) in intervals {
        if let Some(length) = exact {
            proposed[length] = true;
        }
        let best = support[range.clone()]
            .iter()
            .map(|s| s.agreement)
            .max()
            .unwrap();
        // A separated pair contributes zero raw overlap agreement. Preserve
        // close competitors from this seed pair before canonical scoring.
        let threshold = best.max(0) - Cost::from(crate::mapper::policy::SearchPolicy::OVERLAP_DROP);
        for length in range {
            if support[length].agreement >= threshold {
                proposed[length] = true;
            }
        }
    }
    // Proximity of genomic hits alone also occurs for incidental repeats
    // and separated pairs. Require evidence from both raw observations.
    schedule.reserve_exact(proposed.iter().filter(|&&yes| yes).count());
    for (raw_fragment_length, proposed) in proposed.into_iter().enumerate() {
        let bound = support[raw_fragment_length];
        if proposed && bound.agreement > 0 {
            schedule.push((
                bound.upper,
                RelationKey::Overlap {
                    raw_fragment_length,
                },
            ));
        }
    }
    // The separated relation already has the maximum raw-emission bound.
    schedule[1..].sort_unstable_by_key(|&(upper, key)| (std::cmp::Reverse(upper), key));
    schedule
}

pub(super) fn geometry_bytes(windows: &CandidateWindows, profiles: &Profiles<'_>) -> usize {
    if profiles.basic_key() != RelationKey::Separated {
        return std::mem::size_of::<(Cost, RelationKey)>();
    }
    let anchors = windows.anchors.len();
    // At most two endpoints per seed; 4*A1*A2 <= (A1+A2)^2 compatible
    // cross-mate pairs. The output uses raw lengths, including technical tails.
    anchors
        .saturating_mul(2)
        .saturating_mul(std::mem::size_of::<LocatedAnchor>())
        .saturating_add(
            anchors
                .saturating_mul(anchors)
                .saturating_mul(std::mem::size_of::<(std::ops::Range<usize>, Option<usize>)>()),
        )
        .saturating_add(
            profiles
                .raw_read_length(ReadRole::R1)
                .saturating_add(profiles.raw_read_length(ReadRole::R2))
                .max(1)
                .saturating_mul(
                    std::mem::size_of::<profiles::OverlapSupport>()
                        + std::mem::size_of::<(Cost, RelationKey)>()
                        + 1,
                ),
        )
}

pub(super) fn overlap(domains: &[Domain]) -> Vec<Domain> {
    // Physical projection changes the emission profile, not the discovered
    // canonical reference domain. No surviving seed correspondence is needed.
    merge(
        domains
            .iter()
            .map(|original| Domain {
                mate: 0,
                ..original.clone()
            })
            .collect(),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn window(start: u64, end: u64, mate: u8) -> Domain {
        Domain {
            mate,
            contig: 0,
            orientation: GenomicOrientation::Forward,
            comparison: ComparisonPolicy::Dna,
            start,
            end,
        }
    }

    // Enumerate the actual legal continuous component spans, independent of
    // the merge implementation. This detects gaps accidentally joined for D.
    fn spans(domains: &[Domain]) -> BTreeSet<(u8, CanonicalSpan, ComparisonPolicy)> {
        domains
            .iter()
            .flat_map(|d| {
                (0..(d.end - d.start) as usize).flat_map(move |first| {
                    (first + 1..=(d.end - d.start) as usize)
                        .map(move |end| (d.mate, d.span(first, end), d.comparison))
                })
            })
            .collect()
    }

    #[test]
    fn window_union_preserves_old_legal_spans_and_absent_reference_gaps() {
        let initial = merge(vec![window(2, 5, 0), window(8, 10, 0)]);
        let expanded = merge(vec![
            window(2, 5, 0),
            window(8, 10, 0),
            window(4, 6, 0),
            window(6, 7, 0),
            window(3, 9, 1),
        ]);
        assert!(spans(&initial).is_subset(&spans(&expanded)));
        assert_eq!(
            expanded,
            vec![window(2, 7, 0), window(8, 10, 0), window(3, 9, 1)]
        );
        assert!(!spans(&expanded)
            .iter()
            .any(|(mate, span, _)| { *mate == 0 && span.start < 8 && span.end > 7 }));
        let projected = overlap(&expanded);
        assert_eq!(projected, vec![window(2, 10, 0)]);
    }

    #[test]
    fn profiles_orientation_contigs_and_chemistry_are_distinct_window_groups() {
        let forward = window(2, 6, 0);
        let mut reverse = forward.clone();
        reverse.orientation = GenomicOrientation::Reverse;
        let mut chemical = forward.clone();
        chemical.comparison = ComparisonPolicy::Meth(crate::mapper::align::MethConversion::C2T);
        let mut contig = forward.clone();
        contig.contig = 1;
        let merged = merge(vec![forward, reverse, chemical, contig]);
        assert_eq!(merged.len(), 4);
        assert_eq!(spans(&merged).len(), 40);
    }

    #[test]
    fn increasing_actual_discovery_budget_nests_spans_and_physical_relations() {
        use crate::fragment::{AdapterProfile, FragmentInterpreter};
        use crate::input::{InputReader, InputSource};
        use crate::search::SearchSpace;
        let temp = tempfile::tempdir().unwrap();
        let fasta = temp.path().join("reference.fa");
        let artifact = temp.path().join("reference");
        std::fs::write(&fasta, format!(">one\n{}\n", "ACGTACGTCCCCCCCCN".repeat(3))).unwrap();
        crate::reference::prepare_reference(&fasta, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let index =
            SearchIndex::open(&artifact, SearchSpace::Dna, reference.reference_id()).unwrap();
        let r1 = temp.path().join("r1.fq");
        let r2 = temp.path().join("r2.fq");
        std::fs::write(&r1, b"@pair/1\nACGTCCCC\n+\nIIIIIIII\n").unwrap();
        std::fs::write(&r2, b"@pair/2\nGGGGGGGG\n+\nIIIIIIII\n").unwrap();
        let mut reader = InputReader::new(vec![InputSource::paired(1, r1, r2)], 4096).unwrap();
        let batch = reader.next_batch().unwrap().unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new(AdapterProfile::none())
            .interpret(raw)
            .unwrap();
        let profiles = Profiles::new(FragmentEvidenceView::new(raw, &interpretation));
        assert_eq!(profiles.basic_key(), RelationKey::Separated);
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        let mut previous_spans = BTreeSet::new();
        let mut previous_projected_spans = BTreeSet::new();
        let mut previous_relations = BTreeSet::new();
        for budget in 0..=16 {
            let windows = crate::mapper::discovery::discover_one(
                evidence,
                crate::mapper::discovery::Search::Complete,
                &reference,
                std::slice::from_ref(&index),
                AnalysisMode::Dna,
                crate::mapper::policy::SearchPolicy::default(),
                budget,
                None,
            )
            .unwrap();
            let domains = discover(&windows, &profiles, &reference, 3);
            let current_spans = spans(&domains);
            let current_projected_spans = spans(&overlap(&domains));
            let schedule = relation_schedule(&windows, &profiles, 3);
            assert_eq!(schedule[0], (profiles.maximum, RelationKey::Separated));
            assert!(schedule.windows(2).all(|p| p[0].0 >= p[1].0));
            let raw_length = ReadRole::ALL.map(|role| profiles.raw_read_length(role));
            let support = profiles.overlap_support(1..raw_length.iter().sum());
            for &(upper, key) in &schedule[1..] {
                let RelationKey::Overlap {
                    raw_fragment_length,
                } = key
                else {
                    panic!()
                };
                assert!(support[raw_fragment_length].agreement > 0);
                assert_eq!(upper, profiles.relation_upper(&profiles.relation(key)));
            }
            let current_relations = schedule
                .into_iter()
                .map(|(_, key)| key)
                .collect::<BTreeSet<_>>();
            assert!(previous_spans.is_subset(&current_spans), "budget {budget}");
            assert!(previous_projected_spans.is_subset(&current_projected_spans));
            assert!(previous_relations.is_subset(&current_relations));
            previous_spans = current_spans;
            previous_projected_spans = current_projected_spans;
            previous_relations = current_relations;
        }
        assert!(!previous_spans.is_empty());
        // The C run can share one through four bases. In particular,
        // the least-supported feasible overlap still gets compared.
        for raw_fragment_length in 12..=15 {
            assert!(previous_relations.contains(&RelationKey::Overlap {
                raw_fragment_length
            }));
        }
        assert!(!previous_relations.contains(&RelationKey::Overlap {
            raw_fragment_length: 10
        }));
    }
}
