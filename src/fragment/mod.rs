//! Raw fragment interpretation before reference search.
//!
//! Raw FASTQ observations remain immutable. Raw mate overlap and adapter evidence
//! establish geometry before alignment and methylation masks are applied.

use std::ops::Range;

use crate::input::{FragmentView, ReadRole};

mod evidence;
pub(crate) use evidence::FragmentEvidenceView;
mod physical;
pub use physical::OverlapScratch;

pub mod adapters;
use adapters::MateAdapter;

pub(super) const ADAPTER_MIN_ALIGNED_BASES: usize = 6;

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
#[derive(Clone, Copy, Default)]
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

/// An established length has exactly one source. Without a shared extent,
/// a mate consisting entirely of adapter can still have its own terminal bound.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum FragmentExtent {
    Direct(usize),
    Adapter(usize),
    Reference(usize),
    AdapterOnly(ReadRole),
    Open,
}

impl FragmentExtent {
    pub(crate) fn length(self) -> Option<usize> {
        match self {
            Self::Direct(n) | Self::Adapter(n) | Self::Reference(n) => Some(n),
            Self::Open | Self::AdapterOnly(_) => None,
        }
    }

    fn end(self, role: ReadRole) -> Option<usize> {
        match self {
            Self::AdapterOnly(adapter) => (role == adapter).then_some(0),
            known => known.length(),
        }
    }
}

#[derive(Clone, Copy)]
pub(crate) struct FragmentInterpretation {
    extent: FragmentExtent,
    provisional_dna: Option<usize>,
    primer_lengths: [usize; 2],
    trim_lengths_3p: [usize; 2],
    end_3p: End3p,
}

impl FragmentInterpretation {
    /// Evaluate this possible DNA overlap alongside placements for which
    /// the physical length is still unknown.
    pub(crate) fn take_provisional_dna(&mut self) -> Option<usize> {
        self.provisional_dna.take()
    }

    /// A reference overlap supplies a missing length, preserving any input evidence.
    pub(crate) fn with_reference_length(mut self, length: usize) -> Self {
        if self.extent == FragmentExtent::Open {
            self.extent = FragmentExtent::Reference(length);
        } else {
            debug_assert_eq!(self.extent.length(), Some(length));
        }
        self
    }

    pub(crate) fn length(self) -> Option<usize> {
        self.extent.length()
    }

    /// The overlap measures the spacing of the supplied 5′ origins. Either
    /// origin can be internal after preprocessing. Open the ends only for
    /// distinct flanks on both sides. A single tail or uncalled padding is
    /// consistent with read-through. Compare in sequencing orientation,
    /// using only differences that survive both C/T and G/A conversion.
    /// An independently detected adapter always takes precedence.
    pub(crate) fn resolve_ends(mut self, raw: FragmentView<'_>) -> Self {
        let purine = |base| definite_base(base).map(|b| matches!(b, b'A' | b'G'));
        if let FragmentExtent::Direct(n) | FragmentExtent::Reference(n) = self.extent
            && let Some(r2) = raw.read(ReadRole::R2)
            && let [Some(a), Some(b)] = [raw.r1(), r2].map(|r| r.sequence().get(n..))
            && a.iter()
                .zip(b)
                .take(ADAPTER_MIN_ALIGNED_BASES)
                .any(|(&x, &y)| matches!((purine(x), purine(y)), (Some(i), Some(j)) if i != j))
        {
            self.extent = FragmentExtent::Open;
        }
        self
    }

    /// Only a direct overlap can be withdrawn: a repeat shared by both inner
    /// ends looks the same. An adapter is independent evidence of the end.
    pub(crate) fn without_direct_overlap(&self) -> Option<Self> {
        matches!(self.extent, FragmentExtent::Direct(_)).then_some(Self {
            extent: FragmentExtent::Open,
            ..*self
        })
    }
}

#[derive(Debug, Clone, Copy)]
pub struct FragmentInterpreter<'a> {
    adapters: [MateAdapter<'a>; 2],
    primer_lengths: [usize; 2],
    trim_lengths_3p: [usize; 2],
    end_3p: End3p,
}

impl<'a> FragmentInterpreter<'a> {
    pub(crate) fn workspace_bytes(fragment: FragmentView<'_>) -> usize {
        let Some(r2) = fragment.read(ReadRole::R2) else {
            return 0;
        };
        OverlapScratch::required_bytes(fragment.r1().sequence().len(), r2.sequence().len())
            .saturating_add(512)
    }

    pub const fn new(adapters: [MateAdapter<'a>; 2]) -> Self {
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

    #[cfg(test)]
    pub(crate) fn interpret_meth(&self, fragment: FragmentView<'_>) -> FragmentInterpretation {
        self.interpret_meth_with_scratch(fragment, &mut OverlapScratch::default())
    }

    pub(crate) fn interpret_meth_with_scratch(
        &self,
        fragment: FragmentView<'_>,
        scratch: &mut OverlapScratch,
    ) -> FragmentInterpretation {
        let (extent, provisional_dna) = physical::infer::<true>(fragment, self.adapters, scratch);
        FragmentInterpretation {
            extent,
            provisional_dna,
            primer_lengths: self.primer_lengths,
            trim_lengths_3p: self.trim_lengths_3p,
            end_3p: self.end_3p,
        }
    }

    #[cfg(test)]
    pub(crate) fn interpret(&self, fragment: FragmentView<'_>) -> FragmentInterpretation {
        self.interpret_with_scratch(fragment, &mut OverlapScratch::default())
    }

    pub(crate) fn interpret_with_scratch(
        &self,
        fragment: FragmentView<'_>,
        scratch: &mut OverlapScratch,
    ) -> FragmentInterpretation {
        let (extent, provisional_dna) = physical::infer::<false>(fragment, self.adapters, scratch);
        FragmentInterpretation {
            extent,
            provisional_dna,
            primer_lengths: self.primer_lengths,
            trim_lengths_3p: self.trim_lengths_3p,
            end_3p: self.end_3p,
        }
    }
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
    fn only_an_overlap_without_an_adapter_can_be_withdrawn() {
        let interpretation = |extent| FragmentInterpretation {
            extent,
            provisional_dna: None,
            primer_lengths: [6, 0],
            trim_lengths_3p: [0, 4],
            end_3p: End3p::Fragment,
        };
        for extent in [
            FragmentExtent::Adapter(40),
            FragmentExtent::Open,
            FragmentExtent::Reference(40),
        ] {
            assert!(interpretation(extent).without_direct_overlap().is_none());
        }
        let open = interpretation(FragmentExtent::Direct(40))
            .without_direct_overlap()
            .unwrap();
        assert_eq!(open.extent, FragmentExtent::Open);
        assert_eq!(
            (open.primer_lengths, open.trim_lengths_3p, open.end_3p),
            ([6, 0], [0, 4], End3p::Fragment)
        );
    }
}
