//! Mapping-specific physical atoms and genomic orientation of raw evidence.
use crate::fragment::FragmentEvidenceView;
use crate::input::ReadRole;
use crate::mapper::align::{ObservationOrientation, RawBaseObservation};
use crate::mapper::alignment_semantics::prepare_likelihoods;
use crate::mapper::model::GenomicOrientation;

pub(super) fn raw_likelihood(
    evidence: FragmentEvidenceView<'_, '_>,
    id: RawObservationId,
) -> [i64; 4] {
    if evidence.mapping_eligible(id.mate(), id.raw_offset()) {
        prepare_likelihoods(&[raw_observation(evidence, id, GenomicOrientation::Forward)])
    } else {
        [0; 4]
    }
}

pub(super) fn raw_likelihood_upper(likelihood: [i64; 4]) -> i128 {
    i128::from(*likelihood.iter().max().unwrap()).max(0)
}

/// The optimistic placement bound can be checked without allocating a profile.
pub(super) fn can_exceed_floor(evidence: FragmentEvidenceView<'_, '_>, floor: i64) -> bool {
    let mut maximum = 0_i128;
    for role in ReadRole::ALL {
        for offset in evidence.template_offsets(role) {
            maximum += raw_likelihood_upper(raw_likelihood(
                evidence,
                RawObservationId::new(role, offset),
            ));
            if maximum > i128::from(floor) {
                return true;
            }
        }
    }
    false
}

pub(crate) fn raw_observation(
    evidence: FragmentEvidenceView<'_, '_>,
    raw: RawObservationId,
    orientation: GenomicOrientation,
) -> RawBaseObservation {
    // Placement atoms retain IDs from the fragment's bounded Template evidence.
    let read = evidence.read(raw.mate()).unwrap();
    let raw_base = read.sequence()[raw.raw_offset];
    let phred = read.quality()[raw.raw_offset] - b'!';
    let physical = match raw.mate() {
        ReadRole::R1 => ObservationOrientation::AsObserved,
        ReadRole::R2 => ObservationOrientation::ReverseComplement,
    };
    let orientation = match (physical, orientation) {
        (ObservationOrientation::AsObserved, GenomicOrientation::Forward)
        | (ObservationOrientation::ReverseComplement, GenomicOrientation::Reverse) => {
            ObservationOrientation::AsObserved
        }
        (ObservationOrientation::ReverseComplement, GenomicOrientation::Forward)
        | (ObservationOrientation::AsObserved, GenomicOrientation::Reverse) => {
            ObservationOrientation::ReverseComplement
        }
    };
    RawBaseObservation::new(raw_base, phred, orientation)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct RawObservationId {
    mate_code: u8,
    pub(crate) raw_offset: usize,
}

impl RawObservationId {
    pub(crate) const fn new(role: ReadRole, raw_offset: usize) -> Self {
        Self {
            mate_code: role as u8,
            raw_offset,
        }
    }

    pub(crate) const fn mate(self) -> ReadRole {
        if self.mate_code == 0 {
            ReadRole::R1
        } else {
            ReadRole::R2
        }
    }

    pub(crate) const fn raw_offset(self) -> usize {
        self.raw_offset
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct EvidenceAtom {
    pub(crate) first: RawObservationId,
    second: Option<RawObservationId>,
}

impl EvidenceAtom {
    pub(crate) fn single(raw: RawObservationId) -> Self {
        Self {
            first: raw,
            second: None,
        }
    }

    pub(crate) fn pair(left: RawObservationId, right: RawObservationId) -> Self {
        Self {
            first: left,
            second: Some(right),
        }
    }

    pub(crate) const fn second(self) -> Option<RawObservationId> {
        self.second
    }

    pub(crate) fn observations(self) -> impl Iterator<Item = RawObservationId> {
        [Some(self.first), self.second].into_iter().flatten()
    }
}
