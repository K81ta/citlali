//! Bisulfite strand QC from mapped fragments, before duplicate grouping.
use crate::fragment_record::{
    ChemistryComparison, FragmentRecord, GenomicOrientation, MappingState,
    MIN_CORRESPONDENCE_QUALITY,
};
use crate::report::BisulfiteStrandCounts;

/// One compact vote per mapped methylation fragment, independent of the
/// number of sources, mates, and output records.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub(super) enum BisulfiteStrand {
    Ot,
    Ctot,
    Ctob,
    Ob,
    Unclassified,
}

impl BisulfiteStrand {
    pub(super) fn vote(record: &FragmentRecord) -> Option<Self> {
        use ChemistryComparison::{Dna, C2T, G2A};
        use GenomicOrientation::{Forward, Reverse};
        if record.state != MappingState::Mapped {
            return None;
        }
        let segments = record
            .representative
            .as_ref()
            .map(|r| r.segments.as_slice());
        let vote = match (segments, record.component_confidence.as_slice()) {
            (Some([segment]), [source])
                if !record.equal_best_distinct_identity
                    && record
                        .projected_mapq(None)
                        .is_some_and(|q| q >= MIN_CORRESPONDENCE_QUALITY) =>
            {
                // Saved orientation is in the R1 frame, even when only R2 maps.
                match (segment.orientation, source.assignment.chemistry) {
                    (Forward, C2T) => Self::Ot,
                    (Reverse, C2T) => Self::Ctot,
                    (Forward, G2A) => Self::Ctob,
                    (Reverse, G2A) => Self::Ob,
                    (_, Dna) => Self::Unclassified,
                }
            }
            _ => Self::Unclassified,
        };
        Some(vote)
    }
}

impl BisulfiteStrandCounts {
    pub(super) fn observe(&mut self, vote: BisulfiteStrand) {
        let count = match vote {
            BisulfiteStrand::Ot => &mut self.ot,
            BisulfiteStrand::Ctot => &mut self.ctot,
            BisulfiteStrand::Ctob => &mut self.ctob,
            BisulfiteStrand::Ob => &mut self.ob,
            BisulfiteStrand::Unclassified => &mut self.unclassified,
        };
        *count += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment_record::{
        ComponentAssignment, ComponentConfidence, ComponentMapqEvidence, FragmentRelation,
        MapqEvidence, RawTemplateRead, RepresentativeAlignment, RepresentativeSegment,
    };

    #[test]
    fn one_vote_per_mapped_fragment_including_unclassified_placements() {
        assert_eq!(size_of::<Option<BisulfiteStrand>>(), 1);
        use BisulfiteStrand::{Ctot, Unclassified};
        use ChemistryComparison::{C2T, G2A};
        use GenomicOrientation::{Forward, Reverse};
        let source = |chemistry| {
            let mut placement = MapqEvidence::new(0, None);
            placement.aligned_atoms = 30;
            placement.seed_supported_atoms = 30;
            ComponentConfidence {
                assignment: ComponentAssignment {
                    chemistry,
                    pieces: vec![],
                },
                evidence: ComponentMapqEvidence {
                    placement,
                    preserved_competitors: 0,
                    changed_alone_competitors: 0,
                    changed_with_others_competitors: 0,
                },
            }
        };
        let segment = |orientation| RepresentativeSegment {
            contig_id: 0,
            orientation,
            reference_range: 0..30,
            columns: vec![],
        };
        // The tally uses the selected sources and confidence, not traceback columns.
        let mut record = FragmentRecord {
            ordinal: 0,
            qname: b"pair".to_vec(),
            r1: RawTemplateRead {
                sequence: vec![],
                quality: vec![],
                template_intervals: vec![],
            },
            r2: None,
            annotations: vec![],
            physical: Default::default(),
            state: MappingState::Mapped,
            equal_best_distinct_identity: false,
            search_limited: false,
            representative: Some(RepresentativeAlignment {
                relation: FragmentRelation::SingleEnd,
                objective_score: 0,
                query_only_insertions: vec![],
                segments: vec![segment(Reverse)],
                transitions: vec![],
            }),
            all_best: None,
            mapq_evidence: Some(source(C2T).evidence.placement),
            component_confidence: vec![source(C2T)],
        };

        assert_eq!(BisulfiteStrand::vote(&record), Some(Ctot));
        record.search_limited = true;
        assert_eq!(record.projected_mapq(None), Some(30));
        assert_eq!(BisulfiteStrand::vote(&record), Some(Ctot));
        record.mapq_evidence.as_mut().unwrap().unresolved_competitor = true;
        assert_eq!(record.projected_mapq(None), Some(19));
        assert_eq!(BisulfiteStrand::vote(&record), Some(Unclassified));
        record.mapq_evidence.as_mut().unwrap().unresolved_competitor = false;
        record.search_limited = false;
        record.equal_best_distinct_identity = true;
        assert_eq!(BisulfiteStrand::vote(&record), Some(Unclassified));
        record.equal_best_distinct_identity = false;
        let mapq = record.mapq_evidence.take();
        assert_eq!(BisulfiteStrand::vote(&record), Some(Unclassified));
        record.mapq_evidence = mapq;

        record
            .representative
            .as_mut()
            .unwrap()
            .segments
            .push(segment(Forward));
        record.component_confidence.push(source(G2A));
        assert_eq!(BisulfiteStrand::vote(&record), Some(Unclassified));
        record.state = MappingState::Unmapped;
        record.representative = None;
        assert_eq!(BisulfiteStrand::vote(&record), None);
    }
}
