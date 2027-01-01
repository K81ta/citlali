//! Borrowed raw observations and the currently selected fragment interpretation.

use super::{FragmentEndMask, FragmentExtent, FragmentInterpretation};
use crate::input::{FragmentView, ReadRole, ReadView};

#[derive(Clone, Copy)]
pub(crate) struct FragmentEvidenceView<'a, 'i> {
    raw: FragmentView<'a>,
    interpretation: &'i FragmentInterpretation,
    mapping_mask: FragmentEndMask,
}

impl<'a, 'i> FragmentEvidenceView<'a, 'i> {
    pub(crate) fn new(raw: FragmentView<'a>, interpretation: &'i FragmentInterpretation) -> Self {
        // FragmentEndMask already clips each read to its physical end.
        // Only a paired spacing can establish an end beyond the observed read.
        let r2 = raw.read(ReadRole::R2);
        let lengths = [
            raw.r1().sequence().len(),
            r2.map_or(0, |read| read.sequence().len()),
        ];
        let ends = ReadRole::ALL.map(|role| {
            interpretation
                .extent
                .end(role)
                .filter(|&end| r2.is_some() || end < lengths[role.index()])
                .map(|end| end as u64)
        });
        let mut mapping_mask = FragmentEndMask::new(
            lengths.map(|n| n as u64),
            ends,
            interpretation.primer_lengths.map(|n| n as u64),
            &[(
                interpretation.trim_lengths_3p.map(|n| n as u64),
                interpretation.end_3p,
            )],
        );
        // Keep instrument no-calls outside the observed span. Every path
        // must use the same cycles when charging a terminal clip.
        for read in raw.reads() {
            let (lo, hi) = &mut mapping_mask.0[read.role().index()];
            let missing = |i: u64| {
                read.sequence()[i as usize].eq_ignore_ascii_case(&b'N')
                    && read.quality()[i as usize] == b'!'
            };
            while *lo < *hi && missing(*lo) {
                *lo += 1;
            }
            while *lo < *hi && missing(*hi - 1) {
                *hi -= 1;
            }
        }
        Self {
            raw,
            interpretation,
            mapping_mask,
        }
    }

    pub(crate) const fn raw(self) -> FragmentView<'a> {
        self.raw
    }

    pub(crate) fn ordinal(self) -> u64 {
        self.raw.ordinal()
    }

    pub(crate) fn read(self, role: ReadRole) -> Option<ReadView<'a>> {
        self.raw.read(role)
    }

    #[cfg(test)]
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

    #[cfg(test)]
    pub(crate) fn resolved_interpretation(self, length: usize) -> FragmentInterpretation {
        self.interpretation.with_reference_length(length)
    }

    pub(crate) const fn mapping_mask(self) -> FragmentEndMask {
        self.mapping_mask
    }

    #[cfg(test)]
    pub(crate) fn mapping_eligible(self, role: ReadRole, raw_offset: usize) -> bool {
        self.mapping_mask.retains(role, raw_offset as u64)
    }

    /// R1 cycle x corresponds to R2 cycle spacing - 1 - x. The coordinate
    /// is signed, but both raw offsets always index the original reads.
    #[cfg(test)]
    pub(crate) fn observations_at(
        self,
        spacing: usize,
    ) -> impl ExactSizeIterator<Item = (i64, [Option<usize>; 2])> {
        let [a, b] = ReadRole::ALL.map(|role| self.template_offsets(role).end as i64);
        let n = spacing as i64;
        let start = 0.min(n - b);
        let len = (a.max(n) - start) as usize;
        (0..len).map(move |k| {
            let x = start + k as i64;
            let y = n - 1 - x;
            (
                x,
                [
                    (0..a).contains(&x).then_some(x as usize),
                    (0..b).contains(&y).then_some(y as usize),
                ],
            )
        })
    }

    #[cfg(test)]
    pub(crate) fn physical_observations(
        self,
    ) -> impl Iterator<Item = (i64, Option<usize>, Option<usize>)> {
        self.observations_at(self.physical_overlap().unwrap())
            .map(|(pos, [a, b])| (pos, a, b))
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
