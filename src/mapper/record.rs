//! Borrowed FASTQ record and optional evidence for the selected placement.
use super::align::{ComparisonPolicy, MethConversion};
#[cfg(any(test, feature = "diagnostics"))]
use super::{mapq::MapqEvidence, model::SegmentTransitionKind};
use crate::fragment::{FragmentEvidenceView, FragmentExtent};
use crate::fragment_record::{
    ChemistryComparison, FragmentRecord, PhysicalFragmentFacts, PhysicalResolution, RawTemplateRead,
};
use crate::input::{ReadRole, ReadView};

pub(super) fn chemistry_comparison(value: ComparisonPolicy) -> ChemistryComparison {
    match value {
        ComparisonPolicy::Dna => ChemistryComparison::Dna,
        ComparisonPolicy::Meth(MethConversion::C2T) => ChemistryComparison::C2T,
        ComparisonPolicy::Meth(MethConversion::G2A) => ChemistryComparison::G2A,
    }
}

/// What led to the confidence of a record. Only the outcome is saved.
#[cfg(any(test, feature = "diagnostics"))]
#[derive(Debug, Clone)]
pub(crate) struct PlacementEvidence {
    /// Absent for an unmapped fragment.
    pub fragment: Option<MapqEvidence>,
    /// In the order of the sources of the record.
    pub sources: Vec<MapqEvidence>,
    pub transitions: Vec<SegmentTransitionKind>,
}

pub(super) fn build_record_shell<'a>(
    evidence: FragmentEvidenceView<'a, '_>,
) -> FragmentRecord<&'a [u8]> {
    let raw = evidence.raw();
    let extent = evidence.extent();
    let r1 = raw.r1();
    let r2 = raw.read(ReadRole::R2);
    let resolution = if r2.is_none() {
        PhysicalResolution::SingleEnd
    } else {
        match extent {
            FragmentExtent::Direct(_) => PhysicalResolution::DirectOverlap,
            FragmentExtent::Reference(_) => PhysicalResolution::ReferenceSupported,
            FragmentExtent::Adapter(_) | FragmentExtent::AdapterOnly(_) => {
                PhysicalResolution::AdapterSupported
            }
            FragmentExtent::Open => PhysicalResolution::Unresolved,
        }
    };
    let copy_read = |read: ReadView<'a>, role| RawTemplateRead {
        sequence: read.sequence(),
        quality: read.quality(),
        template_end: evidence.template_offsets(role).end as u64,
    };
    FragmentRecord {
        ordinal: evidence.ordinal(),
        qname: r1.identity(),
        r1: copy_read(r1, ReadRole::R1),
        r2: r2.map(|read| copy_read(read, ReadRole::R2)),
        physical: PhysicalFragmentFacts {
            resolution,
            fragment_length: extent.length().map(|length| length as u64),
        },
        equal_best_distinct_identity: false,
        search_limited: false,
        mapq: 0,
        sources: Vec::new(),
    }
}
