//! Raw fragment interpretation before reference search.
//!
//! Raw FASTQ observations remain immutable. Declared structure and provenance
//! constrain direct physical overlap and adapter inference before search.

use std::cmp::min;
use std::ops::Range;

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

/// Where 3′ lengths start.
#[derive(
    Debug,
    Clone,
    Copy,
    Default,
    PartialEq,
    Eq,
    serde::Serialize,
    serde::Deserialize,
    clap::ValueEnum,
)]
#[serde(rename_all = "snake_case")]
pub enum End3p {
    // The last template base of every read.
    #[default]
    Read,
    // The end of the fragment. A read whose fragment end is unknown is not cut.
    Fragment,
}

/// The bases of each read that its own two end settings keep. A base of the
/// other mate at the same place of the fragment has its own settings.
#[derive(Clone, Copy)]
pub(crate) struct FragmentEndMask([(u64, u64); 2]);

impl FragmentEndMask {
    /// `three` holds successive 3′ lengths. Each starts where the previous
    /// one stops.
    pub(crate) fn new(
        template_ends: [u64; 2],
        fragment_ends: [Option<u64>; 2],
        five: [u64; 2],
        three: &[([u64; 2], End3p)],
    ) -> Self {
        Self(std::array::from_fn(|i| {
            let mut stop = template_ends[i].min(fragment_ends[i].unwrap_or(u64::MAX));
            let mut total = 0;
            for (lengths, end) in three {
                total += lengths[i];
                stop = match end {
                    End3p::Read => stop.saturating_sub(lengths[i]),
                    End3p::Fragment => fragment_ends[i]
                        .map_or(stop, |fragment| stop.min(fragment.saturating_sub(total))),
                };
            }
            (five[i], stop)
        }))
    }

    pub(crate) fn retains(self, role: ReadRole, offset: u64) -> bool {
        let (start, stop) = self.0[role.index()];
        start <= offset && offset < stop
    }

    pub(crate) fn range(self, role: ReadRole) -> Range<u64> {
        let (start, stop) = self.0[role.index()];
        start.min(stop)..stop
    }
}

/// Bases past the physical end of the fragment: adapter read-through.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RawProvenanceInterval {
    pub role: ReadRole,
    pub raw_range: Range<usize>,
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
        })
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
    end_3p: End3p,
}

impl FragmentInterpretation {
    /// The same reads with the length of the fragment left open. Only an
    /// overlap inferred from the reads alone can be withdrawn: a repeat
    /// shared by both inner ends looks the same. An adapter is independent
    /// evidence of the end.
    pub(crate) fn without_direct_overlap(&self) -> Option<Self> {
        (self.physical_origin == PhysicalOrigin::Direct).then(|| Self {
            terminal_starts: [None; 2],
            physical_overlap: None,
            physical_origin: PhysicalOrigin::Unresolved,
            overlap_adapter_conflict: false,
            annotations: Vec::new(),
            primer_lengths: self.primer_lengths,
            trim_lengths_3p: self.trim_lengths_3p,
            end_3p: self.end_3p,
        })
    }

    fn terminal_start(&self, role: ReadRole) -> Option<usize> {
        self.terminal_starts[role.index()]
    }
}

#[derive(Debug, Clone, Copy)]
pub struct FragmentInterpreter<'a> {
    adapters: AdapterCandidateSource<'a>,
    primer_lengths: [usize; 2],
    trim_lengths_3p: [usize; 2],
    end_3p: End3p,
}

impl<'a> FragmentInterpreter<'a> {
    pub(crate) fn workspace_bytes(fragment: FragmentView<'_>) -> usize {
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
            trim_lengths_3p: [0; 2],
            end_3p: End3p::Read,
        }
    }

    pub(crate) fn with_primer_lengths(mut self, primer_lengths: [u32; 2]) -> Self {
        self.primer_lengths = primer_lengths.map(|length| length as usize);
        self
    }

    pub(crate) fn with_trim_lengths_3p(mut self, trim_lengths: [u32; 2], end: End3p) -> Self {
        self.trim_lengths_3p = trim_lengths.map(|length| length as usize);
        self.end_3p = end;
        self
    }

    pub(crate) fn interpret(
        &self,
        fragment: FragmentView<'_>,
    ) -> Result<FragmentInterpretation, String> {
        let mut annotations = Vec::new();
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
            end_3p: self.end_3p,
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

    fn kept(
        template_ends: [u64; 2],
        fragment: Option<u64>,
        five: [u64; 2],
        three: &[([u64; 2], End3p)],
    ) -> [Range<u64>; 2] {
        let mask = FragmentEndMask::new(template_ends, [fragment; 2], five, three);
        ReadRole::ALL.map(|role| {
            let range = mask.range(role);
            for offset in 0..60 {
                assert_eq!(mask.retains(role, offset), range.contains(&offset));
            }
            range
        })
    }

    #[test]
    fn three_prime_lengths_start_at_the_read_or_at_a_known_fragment_end() {
        use End3p::{Fragment, Read};
        for (case, ends, fragment, read, at_fragment) in [
            (
                "both read to the end",
                [40, 40],
                Some(40),
                [30, 30],
                [30, 30],
            ),
            (
                "R1 stops 3 bases short",
                [37, 40],
                Some(40),
                [27, 30],
                [30, 30],
            ),
            ("both stop inside", [40, 40], Some(64), [30, 30], [40, 40]),
            ("unknown length", [40, 20], None, [30, 10], [40, 20]),
            ("read past the end", [40, 40], Some(25), [15, 15], [15, 15]),
            ("shorter than the length", [6, 6], Some(6), [0, 0], [0, 0]),
            ("single-end", [40, 0], Some(40), [30, 0], [30, 0]),
        ] {
            for (end, expected) in [(Read, read), (Fragment, at_fragment)] {
                let found = kept(ends, fragment, [0; 2], &[([10; 2], end)]);
                assert_eq!(found, expected.map(|stop| 0..stop), "{case}, {end:?}");
            }
        }
    }

    #[test]
    fn each_read_end_excludes_only_bases_of_its_own_read() {
        let all = [0..40, 0..40];
        let end = End3p::Fragment;
        for i in 0..2 {
            let mut one = [0; 2];
            one[i] = 10;
            let mut expected = all.clone();
            expected[i] = 10..40;
            assert_eq!(kept([40; 2], Some(40), one, &[([0; 2], end)]), expected);
            expected[i] = 0..30;
            assert_eq!(kept([40; 2], Some(40), [0; 2], &[(one, end)]), expected);
        }
    }

    #[test]
    fn ignore_starts_where_trim_stops_for_every_choice_of_end() {
        use End3p::{Fragment, Read};
        let stops = |template, fragment, trim, ignore| {
            [0, 4].map(|length| {
                let three = [([6; 2], trim), ([length; 2], ignore)];
                kept([template; 2], fragment, [0; 2], &three)[0].end
            })
        };
        // The fragment end is known, and the read stops at it.
        for (trim, ignore) in [
            (Read, Read),
            (Read, Fragment),
            (Fragment, Read),
            (Fragment, Fragment),
        ] {
            assert_eq!(stops(40, Some(40), trim, ignore), [34, 30]);
        }
        // The read stops far inside the fragment, or its end is unknown.
        for fragment in [Some(80), None] {
            assert_eq!(stops(40, fragment, Read, Read), [34, 30]);
            assert_eq!(stops(40, fragment, Read, Fragment), [34, 34]);
            assert_eq!(stops(40, fragment, Fragment, Read), [40, 36]);
            assert_eq!(stops(40, fragment, Fragment, Fragment), [40, 40]);
        }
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
    fn only_an_overlap_without_an_adapter_can_be_withdrawn() {
        let interpretation = |origin| FragmentInterpretation {
            terminal_starts: [Some(30), None],
            physical_overlap: Some(40),
            physical_origin: origin,
            overlap_adapter_conflict: false,
            annotations: Vec::new(),
            primer_lengths: [6, 0],
            trim_lengths_3p: [0, 4],
            end_3p: End3p::Fragment,
        };
        for origin in [PhysicalOrigin::Adapter, PhysicalOrigin::Unresolved] {
            assert!(interpretation(origin).without_direct_overlap().is_none());
        }
        let open = interpretation(PhysicalOrigin::Direct)
            .without_direct_overlap()
            .unwrap();
        assert_eq!(open.physical_overlap, None);
        assert_eq!(open.terminal_starts, [None; 2]);
        assert_eq!(
            (open.primer_lengths, open.trim_lengths_3p, open.end_3p),
            ([6, 0], [0, 4], End3p::Fragment)
        );
    }
}
