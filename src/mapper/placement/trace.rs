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
        let components = confidence
            .iter()
            .zip(groups)
            .map(|(c, group)| ComponentTrace {
                unresolved_competitor: c.evidence.placement.unresolved_competitor,
                periodic_competitor: self
                    .periodic_competitor(relation, &selected.components[group.clone()]),
            })
            .collect();
        crate::diagnostics::components(components);
    }
}
