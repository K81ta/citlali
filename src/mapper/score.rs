//! Shared numeric policy for finite-domain placement and selected-identity alignment.

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct WholeFragmentScorePolicy {
    pub substitution_cost: u64,
    pub gap_open_cost: u64,
    pub gap_extend_cost: u64,
    pub segment_open_cost: u64,
}

impl WholeFragmentScorePolicy {
    pub(crate) fn gap_cost(self, length: usize) -> i64 {
        if length == 0 {
            0
        } else {
            (self.gap_open_cost + (length as u64 - 1) * self.gap_extend_cost) as i64
        }
    }

    /// Between observed matches a restart can skip any number of bases.
    /// More expensive single gaps cannot improve the sparse path.
    pub(crate) fn competitive_gap(self) -> usize {
        self.segment_open_cost
            .checked_sub(self.gap_open_cost)
            .map_or(0, |budget| 1 + (budget / self.gap_extend_cost) as usize)
    }

    /// A terminal run may contain a second, unidentifiable source. Its
    /// length is not evidence for mapping it to an arbitrary genomic copy.
    pub(crate) fn clip_cost(self, length: usize) -> i64 {
        if length == 0 {
            0
        } else {
            self.gap_open_cost as i64
        }
    }
}
