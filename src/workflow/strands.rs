//! Bisulfite strand QC from mapped fragments, before duplicate grouping.
use crate::fragment_record::{
    ChemistryComparison, FragmentRecord, GenomicOrientation, MIN_CORRESPONDENCE_QUALITY,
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
    pub(super) fn vote(
        record: &FragmentRecord<impl std::ops::Deref<Target = [u8]>>,
    ) -> Option<Self> {
        use ChemistryComparison::{Dna, C2T, G2A};
        use GenomicOrientation::{Forward, Reverse};
        let vote = match &record.sources[..] {
            [] => return None,
            [source]
                if !record.equal_best_distinct_identity
                    && source.mapq >= MIN_CORRESPONDENCE_QUALITY =>
            {
                // Saved orientation is in the R1 frame, even when only R2 maps.
                match (source.orientation, source.chemistry) {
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
    use crate::fragment_record::{AlignedInterval, AlignedOp, AlignedSource, RawTemplateRead};

    #[test]
    fn one_vote_per_mapped_fragment_including_unclassified_placements() {
        assert_eq!(size_of::<Option<BisulfiteStrand>>(), 1);
        use BisulfiteStrand::{Ctot, Unclassified};
        use ChemistryComparison::{C2T, G2A};
        use GenomicOrientation::{Forward, Reverse};
        let source = |orientation, chemistry| AlignedSource {
            contig_id: 0,
            orientation,
            chemistry,
            mapq: 30,
            tied: false,
            state_dependent: false,
            has_shared_coordinates: false,
            acceptance: None,
            intervals: vec![AlignedInterval {
                op: AlignedOp::Match { certain: false },
                length: 30,
                read_start: [Some(0), None],
                reference_start: 0,
            }],
        };
        // The tally uses the selected sources and their confidence alone.
        let mut record = FragmentRecord {
            ordinal: 0,
            qname: b"read".to_vec(),
            r1: RawTemplateRead {
                sequence: vec![b'A'; 30],
                quality: vec![b'I'; 30],
                template_end: 30,
            },
            r2: None,
            physical: Default::default(),
            equal_best_distinct_identity: false,
            search_limited: true,
            mapq: 30,
            sources: vec![source(Reverse, C2T)],
        };

        assert_eq!(BisulfiteStrand::vote(&record), Some(Ctot));
        record.sources[0].mapq = 19;
        assert_eq!(BisulfiteStrand::vote(&record), Some(Unclassified));
        record.sources[0].mapq = 20;
        assert_eq!(BisulfiteStrand::vote(&record), Some(Ctot));
        record.equal_best_distinct_identity = true;
        assert_eq!(BisulfiteStrand::vote(&record), Some(Unclassified));
        record.equal_best_distinct_identity = false;

        record.sources.push(source(Forward, G2A));
        assert_eq!(BisulfiteStrand::vote(&record), Some(Unclassified));
        record.sources.clear();
        assert_eq!(BisulfiteStrand::vote(&record), None);
    }
}
