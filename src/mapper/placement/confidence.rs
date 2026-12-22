//! Assignment and coordinate support among the retained fragment placements.
use super::*;
use crate::mapper::discovery::SeedAnchor;
use crate::mapper::mapq::{margin_phred, SearchDiagnostics};

impl Mapper<'_> {
    pub(super) fn component_confidence(
        &self,
        candidates: &[Ranked],
        relation: &Relation,
        groups: &[std::ops::Range<usize>],
        search: SearchDiagnostics,
    ) -> Vec<crate::fragment_record::ComponentConfidence> {
        use crate::fragment_record::{
            ComponentAssignment, ComponentAssignmentPiece, ComponentConfidence,
            ComponentMapqEvidence, ComponentRawInterval, RawInterval,
        };
        use crate::mapper::mapq::MapqEvidence;
        let selected = &candidates[0];
        let basic = self.profiles.relation(self.profiles.basic_key());
        let subsampled_support =
            |anchors: &[SeedAnchor], length: usize, components: &[Component]| {
                anchors.iter().any(|anchor| {
                    if !anchor.subsampled {
                        return false;
                    }
                    let query = &anchor.physical;
                    // Project the component back into discovery coordinates.
                    // R1 is left-aligned and R2 is right-aligned. A seed extending
                    // into a discarded terminal suffix cannot support this piece.
                    let shift = if anchor.mate == 1 {
                        length - relation.length
                    } else {
                        0
                    };
                    components.iter().any(|component| {
                        component.comparison == anchor.comparison
                            && component.span.orientation == anchor.orientation
                            && component.span.contig == anchor.contig_id
                            && component.first + shift <= query.start
                            && query.end <= component.end + shift
                            && component.span.start <= anchor.support_reference_start
                            && anchor.support_reference_end <= component.span.end
                    })
                })
            };
        let unresolved_competitor =
            |components: &[Component]| match self.confirmed_overlap(relation.identity) {
                Some(overlap) => {
                    subsampled_support(&overlap.windows.anchors, relation.length, components)
                }
                None => subsampled_support(&self.windows.anchors, basic.length, components),
            };
        let mut confidence = Vec::with_capacity(groups.len());
        for group in groups {
            let first = &selected.components[group.start];
            let mut pieces = Vec::with_capacity(group.len());
            let mut physical_atoms = 0;
            let mut seed_supported_atoms = 0;
            for component in &selected.components[group.clone()] {
                let mut raw_intervals = Vec::with_capacity(2);
                for role in ReadRole::ALL {
                    if let Some(raw) = self.profiles.evidence.observation_interval(
                        role,
                        component.first..component.end,
                        relation.length,
                    ) {
                        raw_intervals.push(ComponentRawInterval {
                            role,
                            interval: RawInterval {
                                start: raw.start as u64,
                                end: raw.end as u64,
                            },
                        });
                    }
                }
                physical_atoms += (component.end - component.first) as u64;
                seed_supported_atoms += (component.first..component.end)
                    .filter(|&q| self.profiles.seed_supported(&self.windows, relation, q))
                    .count() as u64;
                pieces.push(ComponentAssignmentPiece {
                    shared_reference_range: None,
                    reference_range: component.span.start..component.span.end,
                    raw_intervals,
                });
            }
            let mut summary = ComponentMapqEvidence {
                placement: MapqEvidence::new(selected.score, None),
                preserved_competitors: 0,
                changed_alone_competitors: 0,
                changed_with_others_competitors: 0,
            };
            summary.placement.physical_atoms = physical_atoms;
            summary.placement.seed_supported_atoms = seed_supported_atoms;
            summary.placement.genomic_sources = 1;
            summary.placement.unresolved_competitor =
                unresolved_competitor(&selected.components[group.clone()])
                    || self.periodic_competitor(relation, &selected.components[group.clone()]);
            confidence.push(ComponentConfidence {
                assignment: ComponentAssignment {
                    chemistry: match first.comparison {
                        ComparisonPolicy::Dna => crate::fragment_record::ChemistryComparison::Dna,
                        ComparisonPolicy::Meth(crate::mapper::align::MethConversion::C2T) => {
                            crate::fragment_record::ChemistryComparison::C2T
                        }
                        ComparisonPolicy::Meth(crate::mapper::align::MethConversion::G2A) => {
                            crate::fragment_record::ChemistryComparison::G2A
                        }
                    },
                    pieces,
                },
                evidence: summary,
            });
        }
        for competitor in candidates.iter().skip(1) {
            let competing_relation = self.profiles.relation(competitor.relation);
            let competing_groups = self.source_groups(&competitor.components, &competing_relation);
            let retained = groups
                .iter()
                .map(|group| {
                    competing_groups.iter().any(|other| {
                        same_source_assignment(
                            &self.profiles,
                            relation,
                            &selected.components[group.clone()],
                            &competing_relation,
                            &competitor.components[other.clone()],
                        )
                    })
                })
                .collect::<Vec<_>>();
            let changed = retained.iter().filter(|&&preserved| !preserved).count();
            for (component, preserved) in confidence.iter_mut().zip(retained) {
                let summary = &mut component.evidence;
                if preserved {
                    summary.preserved_competitors += 1;
                    continue;
                }
                if changed == 1 && competing_groups.len() == groups.len() {
                    summary.changed_alone_competitors += 1;
                } else {
                    summary.changed_with_others_competitors += 1;
                }
                summary.placement.best_competitor_score = Some(
                    summary
                        .placement
                        .best_competitor_score
                        .map_or(competitor.score, |score| score.max(competitor.score)),
                );
                summary.placement.competitor_absent_censored = false;
                summary.placement.observed_competitors += 1;
                if competitor.score == selected.score {
                    summary.placement.equal_best_candidates += 1;
                }
            }
        }
        // Every competitor that keeps the source below the correspondence
        // threshold must share the range.
        let close = candidates[1..]
            .partition_point(|p| !search.sufficient(margin_phred(selected.score, p.score)));
        if close > 0
            && selected.score != candidates[1].score
            && candidates[1..=close]
                .iter()
                .all(|p| p.relation == selected.relation)
        {
            for (group, source) in groups.iter().zip(&mut confidence) {
                // A second path can add an uncertain source without changing
                // the first at all. In that case there is no competing source
                // score, but the whole-fragment margin still shrank.
                if source.evidence.placement.unresolved_competitor {
                    continue;
                }
                for (piece, c) in source
                    .assignment
                    .pieces
                    .iter_mut()
                    .zip(&selected.components[group.clone()])
                {
                    piece.shared_reference_range =
                        self.shared_range(relation, c, &candidates[1..=close]);
                }
            }
        }
        confidence
    }

    /// Identical endpoints and raw assignments give the same internal affine
    /// problem. With different cuts only accept a common diagonal when neither
    /// alignment can afford even the two gap opens required to leave it.
    fn shared_range(
        &self,
        relation: &Relation,
        c: &Component,
        others: &[Ranked],
    ) -> Option<std::ops::Range<u64>> {
        let ungapped = |piece: &Component| {
            let upper: Cost = (piece.first..piece.end)
                .map(|q| {
                    let likelihood = self.profiles.genomic_likelihoods(
                        relation,
                        q,
                        piece.span.orientation,
                        piece.comparison,
                    );
                    Cost::from(likelihood.into_iter().max().unwrap().max(0))
                })
                .sum();
            piece.fixed_diagonal(upper, self.policy)
        };
        let diagonal = |piece: &Component| {
            let start = match piece.span.orientation {
                GenomicOrientation::Forward => i128::from(piece.span.start),
                GenomicOrientation::Reverse => -i128::from(piece.span.end),
            };
            start - piece.first as i128
        };
        let mut shared = c.span.start..c.span.end;
        for other in others {
            let counterpart = other.components.iter().find(|p| {
                c.span.contig == p.span.contig
                    && c.span.orientation == p.span.orientation
                    && c.comparison == p.comparison
                    && diagonal(c) == diagonal(p)
                    && shared.start < p.span.end
                    && p.span.start < shared.end
            })?;
            if c.identity() != counterpart.identity() {
                if !ungapped(c) || !ungapped(counterpart) {
                    return None;
                }
                shared.start = shared.start.max(counterpart.span.start);
                shared.end = shared.end.min(counterpart.span.end);
            }
        }
        Some(shared)
    }
}

pub(super) fn same_component_assignment(
    profiles: &Profiles<'_>,
    left_relation: &Relation,
    left: &Component,
    right_relation: &Relation,
    right: &Component,
) -> bool {
    left.span == right.span
        && left.comparison == right.comparison
        && (left.first..left.end)
            .map(|q| profiles.atom(left_relation, q))
            .eq((right.first..right.end).map(|q| profiles.atom(right_relation, q)))
}

fn same_source_assignment(
    profiles: &Profiles<'_>,
    left_relation: &Relation,
    left: &[Component],
    right_relation: &Relation,
    right: &[Component],
) -> bool {
    left.len() == right.len()
        && left.iter().zip(right).all(|(left, right)| {
            same_component_assignment(profiles, left_relation, left, right_relation, right)
        })
}
