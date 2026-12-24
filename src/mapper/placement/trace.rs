//! Snapshot of the ranked witnesses for the placement benchmark.
use super::*;
use crate::diagnostics::{ComponentTrace, PlacementTrace, SpanTrace, WitnessTrace};

fn relation_name(key: RelationKey) -> String {
    match key {
        RelationKey::SingleEnd => "single_end".to_owned(),
        RelationKey::Separated => "separated".to_owned(),
        RelationKey::Overlap {
            raw_fragment_length,
        } => format!("overlap:{raw_fragment_length}"),
    }
}

pub(super) fn candidates(ranked: &[Ranked]) {
    crate::diagnostics::placement(PlacementTrace {
        selected_relation: ranked.first().map(|r| relation_name(r.relation)),
        witnesses: ranked
            .iter()
            .map(|r| WitnessTrace {
                score: r.score,
                relation: relation_name(r.relation),
                components: r
                    .components
                    .iter()
                    .map(|c| SpanTrace::new(c.span, c.comparison))
                    .collect(),
            })
            .collect(),
        ..Default::default()
    });
}

impl Mapper<'_> {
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
