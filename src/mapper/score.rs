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

    pub const fn validate(self) -> Result<Self, &'static str> {
        if self.gap_extend_cost == 0 {
            return Err("gap-extension cost must be greater than zero");
        }
        if self.gap_open_cost < self.gap_extend_cost {
            return Err("gap-open cost must be at least gap-extension cost");
        }
        if self.substitution_cost > i64::MAX as u64 {
            return Err("substitution cost exceeds score range");
        }
        if self.gap_open_cost == 0 {
            return Err("gap-open cost must be greater than zero");
        }
        if self.segment_open_cost == 0 {
            return Err("segment-open cost must be greater than zero");
        }
        Ok(self)
    }
}
