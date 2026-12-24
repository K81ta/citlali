//! Production needs one bit: could an unexamined copy of this anchor compete?
//! Only the benchmark build distinguishes which discovery limits set it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(in crate::mapper) struct Sampling(u8);

impl Sampling {
    pub(in crate::mapper) const NONE: Self = Self(0);
    pub(super) const WORD_UNEXAMINED: Self = Self::kind(0);
    pub(super) const WORD_TIES_DROPPED: Self = Self::kind(1);
    pub(super) const HIT_LIMIT: Self = Self::kind(2);
    pub(super) const MATE_CORRIDOR: Self = Self::kind(3);
    pub(super) const MATE_COMPETITORS: Self = Self::kind(4);

    const fn kind(index: u8) -> Self {
        Self(if cfg!(feature = "diagnostics") {
            1 << index
        } else {
            1
        })
    }

    pub(super) fn when(self, condition: bool) -> Self {
        if condition {
            self
        } else {
            Self::NONE
        }
    }

    pub(in crate::mapper) fn marked(self) -> bool {
        self != Self::NONE
    }

    pub(in crate::mapper) fn union(self, other: Self) -> Self {
        Self(self.0 | other.0)
    }

    // Coalescing overlapping words on one diagonal clears the mark if any
    // contributing word was fully examined, just as for the boolean flag.
    pub(super) fn coalesced(self, other: Self) -> Self {
        self.union(other).when(self.marked() && other.marked())
    }

    #[cfg(feature = "diagnostics")]
    pub(in crate::mapper) fn reasons(self) -> Vec<&'static str> {
        [
            (Self::WORD_UNEXAMINED, "word_occurrences_unexamined"),
            (Self::WORD_TIES_DROPPED, "equally_good_word_hits_dropped"),
            (Self::HIT_LIMIT, "total_hit_limit"),
            (
                Self::MATE_CORRIDOR,
                "sampled_mate_locus_or_corridor_copies_dropped",
            ),
            (
                Self::MATE_COMPETITORS,
                "competing_mate_locus_or_pair_omitted",
            ),
        ]
        .into_iter()
        .filter_map(|(bit, label)| (self.0 & bit.0 != 0).then_some(label))
        .collect()
    }
}
