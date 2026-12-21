//! Raw fragment interpretation before reference search.
//!
//! Raw FASTQ observations remain immutable. Declared structure and provenance
//! constrain direct physical overlap and adapter inference before search.

use std::cmp::min;
use std::ops::Range;
use std::str::FromStr;

use crate::input::{FragmentView, ReadRole};

mod evidence;
pub(crate) use evidence::{FragmentEvidenceView, ObservedBlock};
mod physical;
pub(crate) use physical::PhysicalOrigin;

pub mod adapters;
pub use adapters::AdapterCandidateSource;

pub(super) const ADAPTER_MIN_ALIGNED_BASES: usize = 6;
const ADAPTER_MAX_MISMATCHES: usize = 2;
const ADAPTER_MAX_MISMATCH_RATE_PER_THOUSAND: u16 = 100;

/// Raw observations for a position in fragment order. For separated mates
/// the placement query concatenates the two observed spans, without padding.
pub(crate) fn observation_offsets(
    position: usize,
    length: usize,
    [first, second]: [usize; 2],
) -> [Option<usize>; 2] {
    let opposed = length - 1 - position;
    [
        (position < first).then_some(position),
        (opposed < second).then_some(opposed),
    ]
}

/// A shorter proposed fragment may discard the raw anchor at either read's end.
pub(crate) fn physical_position(role: ReadRole, raw_offset: usize, length: usize) -> Option<usize> {
    (raw_offset < length).then(|| match role {
        ReadRole::R1 => raw_offset,
        ReadRole::R2 => length - 1 - raw_offset,
    })
}

/// End settings name raw mate coordinates; masking is a property of the
/// underlying fragment position. A mate can project its mask onto the other
/// only when their physical relationship is known.
#[derive(Clone, Copy)]
pub(crate) struct FragmentEndMask {
    length: Option<u64>,
    end: [u64; 2],
    first: [u64; 2],
    stop: [u64; 2],
}

impl FragmentEndMask {
    pub(crate) fn new(
        template_ends: [u64; 2],
        length: Option<u64>,
        five: [u64; 2],
        three: [u64; 2],
    ) -> Self {
        let end = template_ends.map(|n| n.min(length.unwrap_or(u64::MAX)));
        Self {
            length,
            end,
            first: five,
            stop: std::array::from_fn(|i| end[i].saturating_sub(three[i])),
        }
    }

    pub(crate) fn retains(self, role: ReadRole, offset: u64) -> bool {
        let i = role.index();
        if offset < self.first[i] || offset >= self.stop[i] {
            return false;
        }
        // Passing the local stop also establishes offset < fragment length.
        self.length.is_none_or(|length| {
            let opposite = length - 1 - offset;
            opposite >= self.first[1 - i]
                && (opposite >= self.end[1 - i] || opposite < self.stop[1 - i])
        })
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ProvenanceKind {
    Primer,
    Technical,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RawProvenanceInterval {
    pub role: ReadRole,
    pub raw_range: Range<usize>,
    pub kind: ProvenanceKind,
}

impl RawProvenanceInterval {
    pub(crate) fn terminal_technical(
        role: ReadRole,
        start: usize,
        read_len: usize,
    ) -> Option<Self> {
        (start < read_len).then_some(Self {
            role,
            raw_range: start..read_len,
            kind: ProvenanceKind::Technical,
        })
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PrimerInterval {
    pub role: ReadRole,
    pub start: u32,
    pub end: u32,
}

impl FromStr for PrimerInterval {
    type Err = String;

    fn from_str(value: &str) -> Result<Self, Self::Err> {
        let (role, range) = value
            .split_once(':')
            .ok_or("Primer interval must use ROLE:START-END syntax")?;
        let role = match role.to_ascii_lowercase().as_str() {
            "r1" => ReadRole::R1,
            "r2" => ReadRole::R2,
            _ => return Err("Primer interval role must be r1 or r2".to_owned()),
        };
        let (start, end) = range
            .split_once('-')
            .ok_or("Primer interval must use ROLE:START-END syntax")?;
        let start = start.parse::<u32>().map_err(|_| "invalid Primer START")?;
        let end = end.parse::<u32>().map_err(|_| "invalid Primer END")?;
        if start >= end {
            return Err("Primer interval must have START < END".to_owned());
        }
        Ok(Self { role, start, end })
    }
}

#[cfg(test)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct AdapterProfile<'a> {
    pub r1: Option<&'a [u8]>,
    pub r2: Option<&'a [u8]>,
}

#[cfg(test)]
impl AdapterProfile<'_> {
    pub const fn none() -> Self {
        Self { r1: None, r2: None }
    }
}

pub(crate) struct FragmentInterpretation {
    terminal_starts: [Option<usize>; 2],
    physical_overlap: Option<usize>,
    physical_origin: PhysicalOrigin,
    overlap_adapter_conflict: bool,
    annotations: Vec<RawProvenanceInterval>,
    primer_lengths: [usize; 2],
    trim_lengths_3p: [usize; 2],
}

impl FragmentInterpretation {
    fn terminal_start(&self, role: ReadRole) -> Option<usize> {
        self.terminal_starts[role.index()]
    }
}

#[derive(Debug, Clone, Copy)]
pub struct FragmentInterpreter<'a> {
    adapters: AdapterCandidateSource<'a>,
    primer_lengths: [usize; 2],
    primer_intervals: &'a [PrimerInterval],
    trim_lengths_3p: [usize; 2],
}

impl<'a> FragmentInterpreter<'a> {
    pub(crate) fn workspace_bytes(fragment: FragmentView<'_>, annotation_capacity: usize) -> usize {
        let observations = fragment.r1().sequence().len().saturating_add(
            fragment
                .read(ReadRole::R2)
                .map_or(0, |read| read.sequence().len()),
        );
        // The raw overlap profiles and terminal lists coexist during inference.
        observations
            .saturating_mul(
                4 * std::mem::size_of::<usize>() + std::mem::size_of::<physical::OverlapBase>(),
            )
            .saturating_add(
                annotation_capacity.saturating_mul(std::mem::size_of::<RawProvenanceInterval>()),
            )
            .saturating_add(512)
    }

    #[cfg(test)]
    pub const fn new(adapters: AdapterProfile<'a>) -> Self {
        Self::new_with_source(AdapterCandidateSource::Explicit(adapters))
    }

    pub const fn new_with_source(adapters: AdapterCandidateSource<'a>) -> Self {
        Self {
            adapters,
            primer_lengths: [0; 2],
            primer_intervals: &[],
            trim_lengths_3p: [0; 2],
        }
    }

    pub(crate) fn with_primer_lengths(mut self, primer_lengths: [u32; 2]) -> Self {
        self.primer_lengths = primer_lengths.map(|length| length as usize);
        self
    }

    pub(crate) fn with_trim_lengths_3p(mut self, trim_lengths: [u32; 2]) -> Self {
        self.trim_lengths_3p = trim_lengths.map(|length| length as usize);
        self
    }

    pub fn with_primer_intervals(mut self, primer_intervals: &'a [PrimerInterval]) -> Self {
        self.primer_intervals = primer_intervals;
        self
    }

    pub(crate) const fn primer_intervals(&self) -> &'a [PrimerInterval] {
        self.primer_intervals
    }

    pub(crate) fn interpret(
        &self,
        fragment: FragmentView<'_>,
        mut annotations: Vec<RawProvenanceInterval>,
    ) -> Result<FragmentInterpretation, String> {
        if !self.primer_intervals.is_empty() {
            annotations.reserve_exact(self.primer_intervals.len());
            for interval in self.primer_intervals {
                let read = fragment
                    .read(interval.role)
                    .ok_or("Primer interval read is absent")?;
                if interval.end as usize > read.sequence().len() {
                    return Err("Primer interval exceeds read length".to_owned());
                }
                annotations.push(RawProvenanceInterval {
                    role: interval.role,
                    raw_range: interval.start as usize..interval.end as usize,
                    kind: ProvenanceKind::Primer,
                });
            }
        }
        let (physical_overlap, terminal_starts, physical_origin, overlap_adapter_conflict) =
            physical::infer(fragment, self.adapters, self.primer_lengths);
        for role in ReadRole::ALL {
            if let (Some(start), Some(read)) = (terminal_starts[role.index()], fragment.read(role))
            {
                if let Some(interval) =
                    RawProvenanceInterval::terminal_technical(role, start, read.sequence().len())
                {
                    annotations.reserve_exact(1);
                    annotations.push(interval);
                }
            }
        }
        Ok(FragmentInterpretation {
            terminal_starts,
            physical_overlap,
            physical_origin,
            overlap_adapter_conflict,
            annotations,
            primer_lengths: self.primer_lengths,
            trim_lengths_3p: self.trim_lengths_3p,
        })
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct EndAlignment {
    aligned_bases: usize,
    mismatches: usize,
    ambiguous: usize,
}

impl EndAlignment {
    fn accepts(self) -> bool {
        self.aligned_bases >= ADAPTER_MIN_ALIGNED_BASES
            && self.ambiguous == 0
            && self.mismatches <= ADAPTER_MAX_MISMATCHES
            && mismatch_rate_per_thousand(self.mismatches, self.aligned_bases)
                <= ADAPTER_MAX_MISMATCH_RATE_PER_THOUSAND
    }
}

fn compare_ungapped(
    left: &[u8],
    left_start: usize,
    right: &[u8],
    right_start: usize,
    aligned_bases: usize,
) -> EndAlignment {
    debug_assert!(left_start + aligned_bases <= left.len());
    debug_assert!(right_start + aligned_bases <= right.len());
    let mut mismatches = 0usize;
    let mut ambiguous = 0usize;
    for offset in 0..aligned_bases {
        match (
            definite_base(left[left_start + offset]),
            definite_base(right[right_start + offset]),
        ) {
            (Some(a), Some(b)) if a == b => {}
            (Some(_), Some(_)) => mismatches += 1,
            _ => ambiguous += 1,
        }
    }
    EndAlignment {
        aligned_bases,
        mismatches,
        ambiguous,
    }
}

fn for_each_adapter_match(
    read: &[u8],
    adapters: AdapterCandidateSource<'_>,
    role: ReadRole,
    mut visit: impl FnMut(usize),
) {
    if read.len() < ADAPTER_MIN_ALIGNED_BASES {
        return;
    }
    adapters.for_each_candidate(role, |_, adapter| {
        if adapter.len() < ADAPTER_MIN_ALIGNED_BASES {
            return;
        }
        for read_start in 0..read.len() {
            let aligned_bases = min(read.len() - read_start, adapter.len());
            if aligned_bases < ADAPTER_MIN_ALIGNED_BASES {
                continue;
            }
            let prefix = compare_ungapped(read, read_start, adapter, 0, ADAPTER_MIN_ALIGNED_BASES);
            if prefix.ambiguous > 0 || prefix.mismatches > ADAPTER_MAX_MISMATCHES {
                continue;
            }
            let suffix = compare_ungapped(
                read,
                read_start + ADAPTER_MIN_ALIGNED_BASES,
                adapter,
                ADAPTER_MIN_ALIGNED_BASES,
                aligned_bases - ADAPTER_MIN_ALIGNED_BASES,
            );
            let alignment = EndAlignment {
                aligned_bases: prefix.aligned_bases + suffix.aligned_bases,
                mismatches: prefix.mismatches + suffix.mismatches,
                ambiguous: prefix.ambiguous + suffix.ambiguous,
            };
            if alignment.accepts() {
                visit(read_start);
            }
        }
    });
}

fn mismatch_rate_per_thousand(mismatches: usize, aligned_bases: usize) -> u16 {
    if aligned_bases == 0 {
        return 1000;
    }
    ((mismatches.saturating_mul(1000) / aligned_bases).min(1000)) as u16
}

fn definite_base(base: u8) -> Option<u8> {
    let base = base.to_ascii_uppercase();
    adapters::is_adapter_base(base).then_some(base)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::input::{InputReader, InputSource};
    use std::fs;

    #[test]
    fn end_masks_project_only_via_resolved_fragment_coordinates() {
        let mask = |length| FragmentEndMask::new([40, 20], length, [0, 0], [4, 0]);
        // Only F=46 places R2 offset 8 at R1 offset 37 in the 3′ mask.
        assert!(!mask(Some(46)).retains(ReadRole::R2, 8));
        assert!(mask(Some(64)).retains(ReadRole::R2, 8));
        assert!(mask(None).retains(ReadRole::R2, 8));
        assert!(!mask(None).retains(ReadRole::R1, 37));
        // A template shorter than the trim retains no positions, without
        // treating technical suffixes as templates or shifting the other end.
        assert!(!mask(Some(2)).retains(ReadRole::R2, 0));
    }

    #[test]
    fn raw_ambiguous_bases_do_not_supply_terminal_adapter_evidence() {
        let adapter = b"ACGTCAGTGA";
        let source = AdapterCandidateSource::Explicit(AdapterProfile {
            r1: Some(adapter),
            r2: None,
        });
        let read = b"GGGGGacgtcagtga";
        let mut starts = Vec::new();
        for_each_adapter_match(read, source, ReadRole::R1, |start| starts.push(start));
        assert_eq!(starts, [5]);

        for symbol in b"NRYSWKMBDHVnryswkmbdhv" {
            // Exercise both the prefix filter and the remaining comparison.
            for offset in [0, 7] {
                let mut ambiguous_read = read.to_vec();
                ambiguous_read[5 + offset] = *symbol;
                assert_eq!(
                    compare_ungapped(&ambiguous_read, 5, adapter, 0, 10),
                    EndAlignment {
                        aligned_bases: 10,
                        mismatches: 0,
                        ambiguous: 1,
                    }
                );
                starts.clear();
                for_each_adapter_match(&ambiguous_read, source, ReadRole::R1, |start| {
                    starts.push(start)
                });
                assert!(
                    starts.is_empty(),
                    "symbol {} at adapter offset {offset}",
                    char::from(*symbol)
                );
            }
        }
    }

    #[test]
    fn configured_primer_intervals_are_validated_on_interpreter() {
        let dir = tempfile::tempdir().unwrap();
        let r1 = dir.path().join("r1.fq");
        fs::write(&r1, b"@frag\nAACCGGTT\n+\nIIIIIIII\n").unwrap();
        let batch = InputReader::new(vec![InputSource::single(1, &r1)], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();

        let valid = ["r1:1-4".parse::<PrimerInterval>().unwrap()];
        let interpretation = FragmentInterpreter::new(AdapterProfile::none())
            .with_primer_intervals(&valid)
            .interpret(raw, Vec::new())
            .unwrap();
        assert_eq!(
            interpretation.annotations,
            vec![RawProvenanceInterval {
                role: ReadRole::R1,
                raw_range: 1..4,
                kind: ProvenanceKind::Primer,
            }]
        );

        let too_long = ["r1:0-9".parse::<PrimerInterval>().unwrap()];
        let error = FragmentInterpreter::new(AdapterProfile::none())
            .with_primer_intervals(&too_long)
            .interpret(raw, Vec::new())
            .err()
            .unwrap();
        assert_eq!(error, "Primer interval exceeds read length");

        let absent_mate = ["r2:0-4".parse::<PrimerInterval>().unwrap()];
        let error = FragmentInterpreter::new(AdapterProfile::none())
            .with_primer_intervals(&absent_mate)
            .interpret(raw, Vec::new())
            .err()
            .unwrap();
        assert_eq!(error, "Primer interval read is absent");
    }
}
