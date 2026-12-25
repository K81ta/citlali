//! Bisulfite strand QC from selected sources, before duplicate grouping.
use crate::fragment_record::{
    ChemistryComparison, FragmentRecord, GenomicOrientation, MIN_CORRESPONDENCE_QUALITY,
};
use crate::report::{BisulfiteStrandCounts, BisulfiteStrandReport};

impl BisulfiteStrandReport {
    pub(super) fn observe(&mut self, record: &FragmentRecord) {
        let Some(alignment) = &record.representative else {
            return;
        };
        let split = alignment.segments.len() > 1;
        let counts = if split {
            &mut self.split_sources
        } else {
            &mut self.single_source_fragments
        };
        for (index, (segment, source)) in alignment
            .segments
            .iter()
            .zip(&record.component_confidence)
            .enumerate()
        {
            // Orientation is in the R1 frame, even when this source has only R2.
            let mapq = record.projected_mapq(split.then_some(index));
            counts.observe(segment.orientation, source.assignment.chemistry, mapq);
        }
    }

    pub(super) fn join(&mut self, other: Self) {
        self.single_source_fragments
            .join(other.single_source_fragments);
        self.split_sources.join(other.split_sources);
    }
}

impl BisulfiteStrandCounts {
    fn observe(
        &mut self,
        orientation: GenomicOrientation,
        chemistry: ChemistryComparison,
        mapq: Option<u8>,
    ) {
        use ChemistryComparison::{Dna, C2T, G2A};
        use GenomicOrientation::{Forward, Reverse};
        if mapq.is_none_or(|q| q < MIN_CORRESPONDENCE_QUALITY) {
            self.unclassified += 1;
            return;
        }
        let count = match (orientation, chemistry) {
            (Forward, C2T) => &mut self.ot,
            (Reverse, C2T) => &mut self.ctot,
            (Forward, G2A) => &mut self.ctob,
            (Reverse, G2A) => &mut self.ob,
            (_, Dna) => &mut self.unclassified,
        };
        *count += 1;
    }

    fn join(&mut self, other: Self) {
        self.ot += other.ot;
        self.ctot += other.ctot;
        self.ctob += other.ctob;
        self.ob += other.ob;
        self.unclassified += other.unclassified;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment_record::{
        ComponentAssignment, ComponentConfidence, ComponentMapqEvidence, FragmentRelation,
        MappingState, MapqEvidence, RawTemplateRead, RepresentativeAlignment,
        RepresentativeSegment,
    };

    #[test]
    fn separates_fragment_and_split_source_denominators() {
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

        let mut counts = BisulfiteStrandReport::default();
        counts.observe(&record); // CTOT, single source
        record.mapq_evidence = None;
        counts.observe(&record); // no reported fragment MAPQ
        record
            .representative
            .as_mut()
            .unwrap()
            .segments
            .push(segment(Forward));
        record.component_confidence.push(source(G2A));
        let mut another_block = BisulfiteStrandReport::default();
        another_block.observe(&record); // CTOT and CTOB, split (source MAPQ)
        record.equal_best_distinct_identity = true;
        another_block.observe(&record); // two unclassified sources
        record.representative = None;
        another_block.observe(&record); // no placement does not change either row
        counts.join(another_block);

        assert_eq!(counts.single_source_fragments.ctot, 1);
        assert_eq!(counts.single_source_fragments.unclassified, 1);
        assert_eq!(counts.split_sources.ctot, 1);
        assert_eq!(counts.split_sources.ctob, 1);
        assert_eq!(counts.split_sources.unclassified, 2);
    }
}
