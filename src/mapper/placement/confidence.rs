//! Assignment and coordinate support among the retained fragment placements.
use super::*;
use crate::mapper::discovery::SeedAnchor;
use crate::mapper::mapq::{margin_phred, sufficient};

/// Discovery projects R1 from the left and R2 from the right. Anchors that
/// extend into a discarded terminal suffix cannot support the source.
pub(super) fn supports_source(
    anchor: &SeedAnchor,
    lengths: (usize, usize),
    components: &[Component],
) -> bool {
    let shift = if anchor.mate == 1 {
        lengths.0 - lengths.1
    } else {
        0
    };
    components.iter().any(|c| {
        c.comparison == anchor.comparison
            && c.span.orientation == anchor.orientation
            && c.span.contig == anchor.contig_id
            && c.first + shift <= anchor.physical.start
            && anchor.physical.end <= c.end + shift
            && c.span.start <= anchor.support_reference_start
            && anchor.support_reference_end <= c.span.end
    })
}

impl Mapper<'_> {
    /// Anchors and physical length at discovery for the winning search.
    pub(super) fn confidence_anchors(&self, relation: &Relation) -> (&[SeedAnchor], usize) {
        if let Some(overlap) = self.confirmed_overlap(relation.identity) {
            (&overlap.windows.anchors, relation.length)
        } else {
            let basic = self.profiles.relation(self.profiles.basic_key());
            (&self.windows.anchors, basic.length)
        }
    }

    pub(super) fn component_confidence(
        &self,
        candidates: &[Ranked],
        overflow: Overflow,
        relation: &Relation,
        groups: &[std::ops::Range<usize>],
        search_limited: bool,
    ) -> Vec<crate::fragment_record::ComponentConfidence> {
        use crate::fragment_record::{
            ComponentAssignment, ComponentAssignmentPiece, ComponentConfidence,
            ComponentMapqEvidence, ComponentRawInterval, RawInterval,
        };
        use crate::mapper::mapq::MapqEvidence;
        let selected = &candidates[0];
        let (anchors, discovery_length) = self.confidence_anchors(relation);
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
            let source = &selected.components[group.clone()];
            summary.placement.unresolved_competitor = anchors.iter().any(|a| {
                a.sampling.marked()
                    && supports_source(a, (discovery_length, relation.length), source)
            }) || self
                .periodic_competitor(relation, source);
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
        let ungapped = if candidates.len() > 1 {
            self.ungapped_components(relation, &selected.components)
        } else {
            Vec::new()
        };
        for competitor in candidates.iter().skip(1) {
            let competing_relation = self.profiles.relation(competitor.relation);
            let competing_groups = self.source_groups(&competitor.components, &competing_relation);
            let retained = groups
                .iter()
                .map(|group| {
                    let source = &selected.components[group.clone()];
                    self.keeps_locus(relation, source, &ungapped[group.clone()], competitor)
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
                summary.placement.observed_competitors += 1;
                if competitor.score == selected.score {
                    summary.placement.equal_best_candidates += 1;
                }
            }
        }
        // A base counts only where every close competitor places it at the same
        // coordinate. Whether the MAPQ of its source is high does not matter:
        // a competitor at the same locus can still move some of the bases.
        let distant = |score| sufficient(margin_phred(selected.score, score), search_limited);
        let close = &candidates[1..];
        let close = &close[..close.partition_point(|p| !distant(p.score))];
        let is_close = |score: Option<i64>| score.is_some_and(|score| !distant(score));
        let coarse_close = is_close(last_place(candidates));
        let unchecked_close =
            is_close(overflow.unchecked_score) || (overflow.coarse_all && coarse_close);
        let checked_close = is_close(overflow.checked_score);
        if close.is_empty() {
            // Those left out with a known score are behind a full list.
            debug_assert!(!is_close(overflow.unchecked_score) && !checked_close);
            return confidence;
        }
        for (index, (group, summary)) in groups.iter().zip(&mut confidence).enumerate() {
            let source = &selected.components[group.clone()];
            // A close one that was left out may change this source. If there
            // are more sources than bits, `coarse_all` is set instead.
            let coarse_changed = (overflow.coarse_changed.checked_shr(index as u32))
                .is_some_and(|sources| sources & 1 != 0);
            if unchecked_close || (coarse_close && coarse_changed) {
                continue;
            }
            // The best competitor that changes any base of the source is
            // always kept. If it is close, others like it may be missing. If
            // not, all those that were left out have the same assignment.
            if checked_close
                && !close
                    .iter()
                    .all(|p| self.keeps_assignment(relation, source, p))
            {
                continue;
            }
            let pieces = summary.assignment.pieces.iter_mut();
            for ((piece, c), &ungapped) in pieces.zip(source).zip(&ungapped[group.clone()]) {
                piece.shared_reference_range = self.shared_range(relation, c, ungapped, close);
            }
        }
        confidence
    }

    /// Whether another placement puts at least half of the aligned bases of
    /// each mate of a source at the same reference coordinates. The mates are
    /// counted apart, so that a unique one does not vouch for the other.
    pub(super) fn keeps_locus(
        &self,
        relation: &Relation,
        source: &[Component],
        ungapped: &[bool],
        other: &Ranked,
    ) -> bool {
        let competing = self.profiles.relation(other.relation);
        let mut aligned = [0; 2];
        let mut common = [0; 2];
        for (c, &ungapped) in source.iter().zip(ungapped) {
            for (total, role) in aligned.iter_mut().zip(ReadRole::ALL) {
                *total += self.mate_atoms(relation, c, role).len();
            }
            for p in &other.components {
                let atoms = self.common_atoms(relation, c, ungapped, &competing, p);
                for (total, atoms) in common.iter_mut().zip(atoms) {
                    *total += atoms.len();
                }
            }
        }
        common.iter().zip(aligned).all(|(n, total)| 2 * n >= total)
    }

    /// Whether another placement aligns the same bases of a source between
    /// the same ends.
    pub(super) fn keeps_assignment(
        &self,
        relation: &Relation,
        source: &[Component],
        other: &Ranked,
    ) -> bool {
        let competing = self.profiles.relation(other.relation);
        source.iter().all(|c| {
            (other.components.iter())
                .any(|p| same_component_assignment(&self.profiles, relation, c, &competing, p))
        })
    }

    /// The atoms of a component that hold a base of this mate.
    fn mate_atoms(
        &self,
        relation: &Relation,
        c: &Component,
        role: ReadRole,
    ) -> std::ops::Range<usize> {
        let atoms = self.profiles.mate_atoms(relation, role);
        let first = c.first.max(atoms.start);
        first..c.end.min(atoms.end).max(first)
    }

    /// The atoms of `c` whose base of R1, and of R2, is at the same reference
    /// coordinate in a component of another placement.
    ///
    /// A witness has no coordinates inside a component. They are known if the
    /// alignment cannot have a gap. Otherwise, components have a base in
    /// common only if they pose the same alignment problem.
    fn common_atoms(
        &self,
        relation: &Relation,
        c: &Component,
        ungapped: bool,
        competing: &Relation,
        other: &Component,
    ) -> [std::ops::Range<usize>; 2] {
        let none = [0..0, 0..0];
        if c.span.contig != other.span.contig
            || c.span.orientation != other.span.orientation
            || c.comparison != other.comparison
            || c.span.start >= other.span.end
            || other.span.start >= c.span.end
        {
            return none;
        }
        if same_component_assignment(&self.profiles, relation, c, competing, other) {
            return ReadRole::ALL.map(|role| self.mate_atoms(relation, c, role));
        }
        let diagonal = |piece: &Component| {
            let start = match piece.span.orientation {
                GenomicOrientation::Forward => i128::from(piece.span.start),
                GenomicOrientation::Reverse => -i128::from(piece.span.end),
            };
            start - piece.first as i128
        };
        // R1 counts from the start of the fragment and R2 from its end, so
        // another fragment length moves the atoms of R2.
        let shifts = [0, relation.length as i128 - competing.length as i128];
        let same = shifts.map(|shift| diagonal(other) - shift == diagonal(c));
        if same == [false; 2] || !ungapped || !self.ungapped(competing, other) {
            return none;
        }
        [0, 1].map(|mate| {
            if !same[mate] {
                return 0..0;
            }
            let atoms = self.mate_atoms(relation, c, ReadRole::ALL[mate]);
            let within = |q: usize| {
                (q as i128 + shifts[mate]).clamp(atoms.start as i128, atoms.end as i128) as usize
            };
            within(other.first)..within(other.end)
        })
    }

    /// Whether no optimal alignment of a component can leave its diagonal,
    /// because it could not afford the two gaps that this takes.
    pub(super) fn ungapped(&self, relation: &Relation, c: &Component) -> bool {
        let upper: Cost = (c.first..c.end)
            .map(|q| {
                let likelihood = self.profiles.genomic_likelihoods(
                    relation,
                    q,
                    c.span.orientation,
                    c.comparison,
                );
                Cost::from(likelihood.into_iter().max().unwrap().max(0))
            })
            .sum();
        c.fixed_diagonal(upper, self.policy)
    }

    pub(super) fn ungapped_components(
        &self,
        relation: &Relation,
        components: &[Component],
    ) -> Vec<bool> {
        (components.iter())
            .map(|c| self.ungapped(relation, c))
            .collect()
    }

    /// The longest interval of a component in which every other placement has
    /// the same bases at the same coordinates. Where the mates overlap, this
    /// must hold for both.
    fn shared_range(
        &self,
        relation: &Relation,
        c: &Component,
        ungapped: bool,
        others: &[Ranked],
    ) -> Option<std::ops::Range<u64>> {
        let mates = ReadRole::ALL.map(|role| self.mate_atoms(relation, c, role));
        let mut shared = vec![true; c.end - c.first];
        for other in others {
            let competing = self.profiles.relation(other.relation);
            let common: Vec<_> = (other.components.iter())
                .map(|p| self.common_atoms(relation, c, ungapped, &competing, p))
                .collect();
            for (q, shared) in (c.first..c.end).zip(&mut shared) {
                *shared &= (0..2).all(|mate| {
                    !mates[mate].contains(&q) || common.iter().any(|atoms| atoms[mate].contains(&q))
                });
            }
        }
        let mut longest = 0..0;
        let mut first = 0;
        for run in shared.chunk_by(|a, b| a == b) {
            let end = first + run.len();
            if run[0] && run.len() > longest.len() {
                longest = first..end;
            }
            first = end;
        }
        // All of a component can be shared even if it has gaps. A part of it
        // is only known without them.
        if longest.len() == shared.len() {
            return Some(c.span.start..c.span.end);
        }
        let (start, end) = (longest.start as u64, longest.end as u64);
        (!longest.is_empty()).then(|| match c.span.orientation {
            GenomicOrientation::Forward => c.span.start + start..c.span.start + end,
            GenomicOrientation::Reverse => c.span.end - end..c.span.end - start,
        })
    }
}

/// Whether two components align the same bases between the same ends. Only
/// then do they pose the same alignment problem, with the same score.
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
