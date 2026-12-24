//! Snapshot of the ranked witnesses for the placement benchmark.
use super::*;
use crate::diagnostics::{
    ComponentTrace, PlacementTrace, SpanTrace, WitnessReadTrace, WitnessTrace,
};

fn relation_name(key: RelationKey) -> String {
    match key {
        RelationKey::SingleEnd => "single_end".to_owned(),
        RelationKey::Separated => "separated".to_owned(),
        RelationKey::Overlap {
            raw_fragment_length,
        } => format!("overlap:{raw_fragment_length}"),
    }
}

impl Mapper<'_> {
    pub(super) fn trace_candidates(&self, ranked: &[Ranked]) {
        crate::diagnostics::placement(|| PlacementTrace {
            selected_relation: ranked.first().map(|r| relation_name(r.relation)),
            witnesses: ranked
                .iter()
                .map(|r| {
                    let relation = self.profiles.relation(r.relation);
                    WitnessTrace {
                        score: r.score,
                        relation: relation_name(r.relation),
                        components: r
                            .components
                            .iter()
                            .map(|c| self.trace_witness_span(c, &relation))
                            .collect(),
                    }
                })
                .collect(),
            ..Default::default()
        });
    }

    fn trace_witness_span(&self, c: &Component, relation: &Relation) -> SpanTrace {
        let diagonal = c.end - c.first == (c.span.end - c.span.start) as usize && {
            let upper = (c.first..c.end)
                .map(|q| {
                    let scores = self.profiles.genomic_likelihoods(
                        relation,
                        q,
                        c.span.orientation,
                        c.comparison,
                    );
                    Cost::from(scores.into_iter().max().unwrap().max(0))
                })
                .sum();
            c.fixed_diagonal(upper, self.policy)
        };
        let reads = ReadRole::ALL.map(|role| {
            let range = self.profiles.evidence.observation_interval(
                role,
                c.first..c.end,
                relation.length,
            )?;
            // A competing overlap can trim different offsets from the selected relation.
            let start = range.clone().find(|&q| relation.retains(role, q))?;
            let end = range.rev().find(|&q| relation.retains(role, q))? + 1;
            let reference_at_start = diagonal
                .then(|| crate::fragment::physical_position(role, start, relation.length))
                .flatten()
                .map(|q| {
                    let offset = (q - c.first) as u64;
                    match c.span.orientation {
                        GenomicOrientation::Forward => c.span.start + offset,
                        GenomicOrientation::Reverse => c.span.end - 1 - offset,
                    }
                });
            Some(WitnessReadTrace {
                start,
                end,
                reference_at_start,
            })
        });
        SpanTrace::new(c.span, c.comparison, reads)
    }

    pub(super) fn trace_components(
        &self,
        confidence: &[crate::fragment_record::ComponentConfidence],
        selected: &Ranked,
        relation: &Relation,
        groups: &[std::ops::Range<usize>],
    ) {
        let (anchors, discovery_length) = self.confidence_anchors(relation);
        let compacted = self.confirmed_overlap(relation.identity).is_some();
        let components = confidence
            .iter()
            .zip(groups)
            .map(|(c, group)| {
                let source = &selected.components[group.clone()];
                let mut marked = crate::mapper::discovery::Sampling::NONE;
                let mut unmarked = false;
                for a in anchors.iter().filter(|a| {
                    confidence::supports_source(a, (discovery_length, relation.length), source)
                }) {
                    marked = marked.union(a.sampling);
                    unmarked |= !a.sampling.marked();
                }
                ComponentTrace {
                    unresolved_competitor: c.evidence.placement.unresolved_competitor,
                    marked_anchor_reasons: marked.reasons(),
                    unmarked_anchor_support: (!compacted).then_some(unmarked),
                    // Evaluate independently even if an anchor already set the cap.
                    periodic_competitor: self.periodic_competitor(relation, source),
                }
            })
            .collect();
        crate::diagnostics::components(components);
    }
}
