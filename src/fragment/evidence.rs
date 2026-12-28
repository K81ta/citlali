//! Borrowed raw observations and the currently selected fragment interpretation.

use super::{FragmentEndMask, FragmentExtent, FragmentInterpretation};
use crate::input::{FragmentView, ReadRole, ReadView};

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
    mapping_mask: FragmentEndMask,
}

impl<'a, 'i> FragmentEvidenceView<'a, 'i> {
    pub(crate) fn new(raw: FragmentView<'a>, interpretation: &'i FragmentInterpretation) -> Self {
        let mut view = Self {
            raw,
            interpretation,
            mapping_mask: FragmentEndMask::default(),
        };
        view.mapping_mask = view.compute_mask(view.physical_overlap());
        view
    }

    pub(crate) const fn raw(self) -> FragmentView<'a> {
        self.raw
    }

    pub(crate) fn ordinal(self) -> u64 {
        self.raw.ordinal()
    }

    pub(crate) fn read(self, role: ReadRole) -> Option<ReadView<'a>> {
        match role {
            ReadRole::R1 => Some(self.raw.r1()),
            ReadRole::R2 => self.raw.read(ReadRole::R2),
        }
    }

    pub(crate) fn terminal_start(self, role: ReadRole) -> Option<usize> {
        let end = self.extent().end(role)?;
        (end < self.read(role)?.sequence().len()).then_some(end)
    }

    pub(crate) fn extent(self) -> FragmentExtent {
        self.interpretation.extent
    }

    pub(crate) fn physical_overlap(self) -> Option<usize> {
        // An adapter match can establish the length of a single-end fragment,
        // but there is no mate overlap to search or project.
        self.extent()
            .length()
            .filter(|_| self.raw.reads().len() == 2)
    }

    pub(crate) fn has_end_trim(self) -> bool {
        self.interpretation.primer_lengths != [0; 2]
            || self.interpretation.trim_lengths_3p != [0; 2]
    }

    /// Selecting the same input length preserves its evidence source. Only an
    /// open pair with observations on both mates can propose a reference overlap.
    pub(crate) fn resolved_interpretation(self, length: usize) -> FragmentInterpretation {
        let extent = match self.extent() {
            FragmentExtent::Open => FragmentExtent::Reference(length),
            known => {
                debug_assert_eq!(known.length(), Some(length));
                known
            }
        };
        FragmentInterpretation {
            extent,
            ..*self.interpretation
        }
    }

    fn compute_mask(self, length: Option<usize>) -> FragmentEndMask {
        FragmentEndMask::new(
            ReadRole::ALL.map(|role| self.template_offsets(role).end as u64),
            // An adapter shows the fragment end of a single read as well.
            ReadRole::ALL.map(|role| {
                length
                    .or_else(|| self.terminal_start(role))
                    .map(|n| n as u64)
            }),
            self.interpretation.primer_lengths.map(|n| n as u64),
            &[(
                self.interpretation.trim_lengths_3p.map(|n| n as u64),
                self.interpretation.end_3p,
            )],
        )
    }

    pub(crate) fn trim_mask(self, length: Option<usize>) -> FragmentEndMask {
        if length == self.physical_overlap() {
            self.mapping_mask
        } else {
            self.compute_mask(length)
        }
    }

    pub(crate) fn mapping_eligible(self, role: ReadRole, raw_offset: usize) -> bool {
        self.mapping_mask.retains(role, raw_offset as u64)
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
        let read_len = self.read(role).map_or(0, |read| read.sequence().len());
        0..self
            .extent()
            .end(role)
            .map_or(read_len, |end| end.min(read_len))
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
        let range = self.mapping_mask.range(role);
        let (start, end) = (range.start as usize, range.end as usize);
        (start < end)
            .then_some(ObservedBlock { role, start, end })
            .into_iter()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
    use crate::input::{FastqInput, InputReader};
    use std::fs;

    #[test]
    fn borrowed_evidence_retains_raw_read_identity() {
        let dir = tempfile::tempdir().unwrap();
        let r1 = dir.path().join("r1.fq");
        let r2 = dir.path().join("r2.fq");
        fs::write(&r1, b"@frag/1\nAACCGGTT\n+\nIIIIIIII\n").unwrap();
        fs::write(&r2, b"@frag/2\nTTGGCCAA\n+\nIIIIIIII\n").unwrap();
        let batch = InputReader::new(vec![FastqInput::paired(&r1, &r2)], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([MateAdapter::None; 2]).interpret(raw);
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        assert_eq!(evidence.ordinal(), raw.ordinal());
        assert_eq!(evidence.extent(), FragmentExtent::Open);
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
