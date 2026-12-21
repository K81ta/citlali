//! Borrowed raw observations and their one reference-independent interpretation.

use super::{FragmentInterpretation, PhysicalOrigin, RawProvenanceInterval};
use crate::input::{FragmentId, FragmentView, ReadRole, ReadView};

#[derive(Clone, Copy)]
pub(crate) struct ObservedBlock {
    pub(crate) role: ReadRole,
    pub(crate) start: usize,
    pub(crate) end: usize,
}

impl ObservedBlock {
    pub(crate) const fn len(self) -> usize {
        self.end - self.start
    }
}

#[derive(Clone, Copy)]
pub(crate) struct FragmentEvidenceView<'a, 'i> {
    raw: FragmentView<'a>,
    interpretation: &'i FragmentInterpretation,
    resolved_overlap: Option<usize>,
}

impl<'a, 'i> FragmentEvidenceView<'a, 'i> {
    pub(crate) const fn new(
        raw: FragmentView<'a>,
        interpretation: &'i FragmentInterpretation,
    ) -> Self {
        Self {
            raw,
            interpretation,
            resolved_overlap: None,
        }
    }

    pub(crate) const fn raw(self) -> FragmentView<'a> {
        self.raw
    }

    pub(crate) fn fragment_id(self) -> FragmentId {
        self.raw.id()
    }

    pub(crate) fn global_ordinal(self) -> u64 {
        self.raw.global_ordinal()
    }

    pub(crate) fn annotations(self) -> &'i [RawProvenanceInterval] {
        &self.interpretation.annotations
    }

    pub(crate) fn read(self, role: ReadRole) -> Option<ReadView<'a>> {
        match role {
            ReadRole::R1 => Some(self.raw.r1()),
            ReadRole::R2 => self.raw.read(ReadRole::R2),
        }
    }

    pub(crate) fn terminal_start(self, role: ReadRole) -> Option<usize> {
        self.resolved_overlap.map_or_else(
            || self.interpretation.terminal_start(role),
            |length| {
                self.read(role)
                    .and_then(|read| (length < read.sequence().len()).then_some(length))
            },
        )
    }

    pub(crate) fn physical_origin(self) -> PhysicalOrigin {
        self.interpretation.physical_origin
    }

    pub(crate) fn overlap_adapter_conflict(self) -> bool {
        self.interpretation.overlap_adapter_conflict
    }

    pub(crate) fn physical_overlap(self) -> Option<usize> {
        self.resolved_overlap
            .or(self.interpretation.physical_overlap)
    }

    pub(crate) fn has_end_trim(self) -> bool {
        self.interpretation.primer_lengths != [0; 2]
            || self.interpretation.trim_lengths_3p != [0; 2]
    }

    fn own_primer_length(self, role: ReadRole) -> usize {
        self.interpretation.primer_lengths[role.index()]
    }

    pub(crate) fn primer_position(self, role: ReadRole, raw_offset: usize) -> bool {
        raw_offset < self.own_primer_length(role)
            || self.physical_overlap().is_some_and(|length| {
                raw_offset < length
                    && length - 1 - raw_offset < self.own_primer_length(role.other())
            })
    }

    /// Reference-supported relation resolution uses the same physical owner
    /// for finalization and record capture as direct inference.
    pub(crate) fn for_physical_overlap(self, length: usize) -> Self {
        Self {
            resolved_overlap: Some(length),
            ..self
        }
    }

    pub(crate) fn resolved_terminal_annotations(
        self,
    ) -> impl Iterator<Item = RawProvenanceInterval> + use<'a, 'i> {
        let length = self
            .resolved_overlap
            .filter(|_| self.interpretation.physical_overlap.is_none());
        ReadRole::ALL.into_iter().filter_map(move |role| {
            let start = length?;
            let end = self.read(role)?.sequence().len();
            RawProvenanceInterval::terminal_technical(role, start, end)
        })
    }

    pub(crate) fn trim_mask(self, length: Option<usize>) -> super::FragmentEndMask {
        super::FragmentEndMask::new(
            ReadRole::ALL.map(|role| self.template_offsets(role).end as u64),
            length.map(|n| n as u64),
            self.interpretation.primer_lengths.map(|n| n as u64),
            self.interpretation.trim_lengths_3p.map(|n| n as u64),
        )
    }

    pub(crate) fn mapping_eligible(self, role: ReadRole, raw_offset: usize) -> bool {
        if self.has_end_trim() {
            self.trim_mask(self.physical_overlap())
                .retains(role, raw_offset as u64)
        } else {
            raw_offset < self.template_offsets(role).end
        }
    }

    /// Project raw physical R1/R2 observations into fragment query positions.
    pub(crate) fn physical_observations(
        self,
    ) -> impl Iterator<Item = (usize, Option<usize>, Option<usize>)> + 'a {
        let length = self.physical_overlap().unwrap_or(0);
        let ends = ReadRole::ALL.map(|role| self.template_offsets(role).end);
        (0..length).map(move |q| {
            let [r1, r2] = super::observation_offsets(q, length, ends);
            (q, r1, r2)
        })
    }

    pub(crate) fn template_observation_count(self) -> usize {
        self.template_offsets(ReadRole::R1).len() + self.template_offsets(ReadRole::R2).len()
    }

    pub(crate) fn template_offsets(self, role: ReadRole) -> std::ops::Range<usize> {
        // Primer and technical annotations affect use of individual observations.
        // Only a terminal suffix shortens the prefix retained for the template.
        0..self
            .terminal_start(role)
            .unwrap_or_else(|| self.read(role).map_or(0, |read| read.sequence().len()))
    }

    /// A physical piece intersects each read's template prefix in at most one
    /// interval. R2's raw coordinates run in the opposite direction.
    pub(crate) fn observation_interval(
        self,
        role: ReadRole,
        physical: std::ops::Range<usize>,
        length: usize,
    ) -> Option<std::ops::Range<usize>> {
        let raw = match role {
            ReadRole::R1 => physical,
            ReadRole::R2 => length - physical.end..length - physical.start,
        };
        let clipped = raw.start..raw.end.min(self.template_offsets(role).end);
        (!clipped.is_empty()).then_some(clipped)
    }

    pub(crate) fn mapping_blocks(self, role: ReadRole) -> std::option::IntoIter<ObservedBlock> {
        // Used only before overlap is resolved; each mate supplies its own search interval.
        let end = self
            .template_offsets(role)
            .end
            .saturating_sub(self.interpretation.trim_lengths_3p[role.index()]);
        let start = self.own_primer_length(role).min(end);
        (start < end)
            .then_some(ObservedBlock { role, start, end })
            .into_iter()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment::{AdapterProfile, FragmentInterpreter, ProvenanceKind};
    use crate::input::{InputReader, InputSource};
    use std::fs;

    #[test]
    fn borrowed_evidence_retains_raw_read_identity_and_primer_provenance() {
        let dir = tempfile::tempdir().unwrap();
        let r1 = dir.path().join("r1.fq");
        let r2 = dir.path().join("r2.fq");
        fs::write(&r1, b"@frag/1\nAACCGGTT\n+\nIIIIIIII\n").unwrap();
        fs::write(&r2, b"@frag/2\nTTGGCCAA\n+\nIIIIIIII\n").unwrap();
        let batch = InputReader::new(vec![InputSource::paired(7, &r1, &r2)], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();
        let annotations = vec![RawProvenanceInterval {
            role: ReadRole::R1,
            raw_range: 4..6,
            kind: ProvenanceKind::Primer,
        }];
        let annotation_pointer = annotations.as_ptr();
        let interpretation = FragmentInterpreter::new(AdapterProfile::none())
            .interpret(raw, annotations)
            .unwrap();
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        assert_eq!(evidence.fragment_id(), raw.id());
        assert_eq!(evidence.global_ordinal(), raw.global_ordinal());
        assert_eq!(evidence.annotations().as_ptr(), annotation_pointer);
        for role in ReadRole::ALL {
            let observed = evidence.read(role).unwrap();
            let original = raw.read(observed.role()).unwrap();
            assert_eq!(observed.header().as_ptr(), original.header().as_ptr());
            assert_eq!(observed.sequence().as_ptr(), original.sequence().as_ptr());
            assert_eq!(observed.quality().as_ptr(), original.quality().as_ptr());
            assert_eq!(evidence.template_offsets(role), 0..8);
        }
        assert_eq!(raw.r1().sequence(), b"AACCGGTT");
        assert_eq!(raw.read(ReadRole::R2).unwrap().sequence(), b"TTGGCCAA");
        assert!(evidence.mapping_eligible(ReadRole::R1, 4));
    }
}
