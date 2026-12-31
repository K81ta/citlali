use super::Arm;
use crate::search::meth::{MethIndex, TagRun};

pub(crate) const INLINE: usize = 16;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum State {
    Pending,
    Scored,
    Pruned,
    OutsideContig,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Candidate {
    pub(crate) projected_start: i64,
    pub(crate) arm: Arm,
    pub(crate) score: i32,
    // Positive removes a prefix, negative removes a suffix.
    pub(crate) trim: i8,
    pub(crate) state: State,
}

impl Candidate {
    fn new(projected_start: i64, arm: Arm) -> Self {
        Self {
            projected_start,
            arm,
            score: 0,
            trim: 0,
            state: State::Pending,
        }
    }
}

#[derive(Default)]
pub(crate) struct Table {
    inline: [Option<Candidate>; INLINE],
    seen: [u64; 2],
    used: usize,
    verified: usize,
    overflow: Vec<Candidate>,
    pub(crate) unresolved: bool,
}

impl Table {
    pub(super) fn heap_bytes(&self) -> usize {
        crate::runtime::memory::vec_bytes(&self.overflow)
    }

    pub(crate) fn clear(&mut self) {
        self.seen.fill(0);
        self.used = 0;
        self.verified = 0;
        self.overflow.clear();
        self.unresolved = false;
    }

    pub(super) fn len(&self) -> usize {
        self.used + self.overflow.len()
    }

    pub(crate) fn iter(&self) -> impl Iterator<Item = &Candidate> {
        self.inline[..self.used]
            .iter()
            .flatten()
            .chain(&self.overflow)
    }

    pub(crate) fn pending(&mut self) -> impl Iterator<Item = &mut Candidate> {
        // The ring consumes the entire suffix before inserting more starts.
        let from = self.verified;
        self.verified = self.len();
        self.inline[from.min(INLINE)..self.used]
            .iter_mut()
            .flatten()
            .chain(&mut self.overflow[from.saturating_sub(INLINE)..])
    }

    /// Adjacent diagonals remain separate, even when they share a read arm.
    pub(crate) fn insert(&mut self, start: i64, arm: Arm, capacity: usize) -> bool {
        // Tag runs arrive in coordinate order. Most starts are new.
        // A bucket collision still requires the exact arm and start.
        let word = (start as usize >> 6) & 1;
        let bit = 1u64 << (start as usize & 63);
        if self.seen[word] & bit != 0
            && self
                .iter()
                .any(|c| c.projected_start == start && c.arm == arm)
        {
            return false;
        }
        if self.used + self.overflow.len() >= capacity {
            self.unresolved = true;
            return false;
        }
        self.seen[word] |= bit;
        let item = Candidate::new(start, arm);
        if self.used < INLINE {
            self.inline[self.used] = Some(item);
            self.used += 1;
        } else {
            self.overflow.push(item);
        }
        true
    }
}

#[derive(Default)]
pub(crate) struct Repeats {
    rarest: [Option<TagRun>; 2],
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct Rescue {
    pub(crate) exhausted: bool,
    pub(crate) uncertain: bool,
}

impl Repeats {
    pub(super) fn rarest_count(&self) -> usize {
        self.rarest[0].as_ref().map_or(0, |r| r.range.len())
    }

    pub(super) fn has_pair(&self) -> bool {
        self.rarest[1].is_some()
    }

    pub(crate) fn consider(&mut self, run: TagRun) {
        if run.range.is_empty() {
            return;
        }
        let mut next = Some(run);
        for slot in &mut self.rarest {
            if slot
                .as_ref()
                .is_none_or(|r| r.range.len() > next.as_ref().unwrap().range.len())
            {
                std::mem::swap(slot, &mut next);
                if next.is_none() {
                    break;
                }
            }
        }
    }

    /// Only called when no nonempty run was examined in full. Even an
    /// exhaustive intersection cannot bound copies which broke one key.
    /// Retain a representative for low-MAPQ / ZT:i:1 handling downstream.
    pub(crate) fn rescue(
        &self,
        index: &MethIndex,
        mut probe_budget: usize,
        candidate_cap: usize,
        mut emit: impl FnMut(i64),
    ) -> crate::search::Result<Rescue> {
        let Some(first) = &self.rarest[0] else {
            return Ok(Rescue::default());
        };
        let (count, exhausted) = if let Some(second) = &self.rarest[1] {
            index.intersect_tag_runs(
                first.clone(),
                second.clone(),
                &mut probe_budget,
                candidate_cap,
                &mut emit,
            )?
        } else {
            (0, false)
        };
        if count == 0 {
            // A single representative is independent of the intersection budget.
            emit(index.projected_at(first.range.start, first.read_offset)?);
        }
        Ok(Rescue {
            exhausted,
            uncertain: true,
        })
    }
}

#[test]
fn a_seen_bucket_cannot_coalesce_distinct_starts_or_arms() {
    use super::{ChemistryComparison::Dna, GenomicOrientation::*};
    let mut table = Table::default();
    for _ in 0..2 {
        for orientation in [Forward, Reverse] {
            let arm = Arm {
                orientation,
                chemistry: Dna,
            };
            for k in -2..14 {
                assert!(table.insert(k * 128, arm, 32));
                assert!(!table.insert(k * 128, arm, 32));
            }
        }
        assert_eq!(table.pending().count(), 32);
        assert!(!table.unresolved);
        table.clear();
    }
}
