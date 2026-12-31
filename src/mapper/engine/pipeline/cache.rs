//! Only the first lookup for an arm and start can be observed. A later
//! trace still spends display credit, even when the first result was empty.
use super::*;

#[derive(Default)]
pub(super) struct Cache {
    charged: usize,
    rows: Vec<Row>,
}

struct Row {
    start: i64,
    arm: u8,
    score: i16,
    read: u16,
    reference: u64,
    len: u16,
    packed: Box<[u8]>,
}

impl Row {
    // Band::finish produces only certain matches, insertions and deletions.
    // Store four operations per byte. No replay of the DP is needed.
    fn new(arm: usize, start: i64, hit: Option<&Hit>) -> Self {
        const _: () = assert!(2 * MAX_BASES <= i16::MAX as usize);
        let ops = hit.map_or(&[][..], |h| h.ops.as_slice());
        debug_assert_eq!(ops.is_empty(), hit.is_none());
        debug_assert!(ops.len() <= banded_sw::max_ops(MAX_BASES));
        let mut packed = vec![0; ops.len().div_ceil(4)];
        for (i, op) in ops.iter().enumerate() {
            let bits = match *op {
                MATCH => 0,
                AlignedOp::Insertion => 1,
                AlignedOp::Deletion => 2,
                AlignedOp::Match { certain: false } => 3,
            };
            packed[i / 4] |= bits << (2 * (i % 4));
        }
        Self {
            arm: arm as u8,
            start,
            score: hit.map_or(0, |h| h.score as i16),
            read: hit.map_or(0, |h| h.read.start as u16),
            reference: hit.map_or(0, |h| h.reference.start),
            len: ops.len() as u16,
            packed: packed.into_boxed_slice(),
        }
    }

    fn hit(&self) -> Option<Hit> {
        if self.len == 0 {
            return None;
        }
        let read = usize::from(self.read);
        let (mut end, mut past) = (read, self.reference);
        let ops = (0..usize::from(self.len))
            .map(|i| {
                let op = match (self.packed[i / 4] >> (2 * (i % 4))) & 3 {
                    0 => MATCH,
                    1 => AlignedOp::Insertion,
                    2 => AlignedOp::Deletion,
                    _ => AlignedOp::Match { certain: false },
                };
                end += usize::from(op != AlignedOp::Deletion);
                past += u64::from(op != AlignedOp::Insertion);
                op
            })
            .collect();
        Some(Hit {
            score: i32::from(self.score),
            read: read..end,
            reference: self.reference..past,
            ops,
        })
    }
}

impl Cache {
    pub(super) fn len(&self) -> usize {
        self.charged
    }

    fn find(&self, arm: usize, start: i64) -> Result<usize, usize> {
        self.rows
            .binary_search_by_key(&(arm as u8, start), |r| (r.arm, r.start))
    }

    pub(super) fn lookup(&self, arm: usize, start: i64) -> Option<Option<Hit>> {
        self.find(arm, start).ok().map(|i| self.rows[i].hit())
    }

    pub(super) fn record(&mut self, origin: AffineOrigin, hit: Option<&Hit>, count: usize) {
        self.charged += 1;
        if let Err(i) = self.find(origin.idx, origin.start) {
            if self.rows.len() == self.rows.capacity() {
                // A replaced pruned candidate has the very same start.
                // The set of distinct keys only grows during refinement.
                debug_assert!(count > self.rows.len());
                self.rows.reserve_exact(count - self.rows.len());
            }
            self.rows.insert(i, Row::new(origin.idx, origin.start, hit));
        }
    }

    pub(super) fn bytes(count: usize, n: usize) -> usize {
        count * (size_of::<Row>() + banded_sw::max_ops(n).div_ceil(4))
    }

    pub(super) fn pair_bytes(one: usize, total: usize, bases: usize) -> usize {
        // ceil(max_ops(n) / 4) = ceil((n + W) / 3). The larger
        // coefficient belongs on the longer read. Round each row up.
        let n = bases.min(MAX_BASES);
        let m = (bases - n).min(MAX_BASES);
        total * size_of::<Row>() + (one * n + (total - one) * m + total * (banded_sw::W + 2)) / 3
    }

    pub(super) fn growth(count: usize) -> usize {
        count * size_of::<Row>()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn repeated_closures_keep_first_result_but_spend_display_credit() {
        let hit = Hit {
            score: 51,
            read: 5..10,
            reference: 90..95,
            ops: vec![
                MATCH,
                AlignedOp::Insertion,
                MATCH,
                MATCH,
                AlignedOp::Deletion,
                MATCH,
            ],
        };
        for display in [4, 8] {
            for first in [None, Some(&hit)] {
                let later = if first.is_none() { Some(&hit) } else { None };
                let mut cache = Cache::default();
                let mut origin = AffineOrigin {
                    idx: 0,
                    start: -3,
                    diagonal: i32::MIN,
                    high: true,
                };
                cache.record(origin, first, display);
                for charged in 2..=display + 2 {
                    cache.record(origin, later, display);
                    assert_eq!(cache.len(), charged);
                    assert_eq!(cache.lookup(0, -3), Some(first.cloned()));
                    assert_eq!(cache.lookup(1, -3), None);
                    assert_eq!(cache.rows.len(), 1);
                }
                origin.idx = 1;
                for start in -3..=20 {
                    origin.start = start;
                    cache.record(origin, Some(&hit), 25);
                    assert_eq!(cache.lookup(1, start), Some(Some(hit.clone())));
                }
                let occupied = cache.rows.capacity() * size_of::<Row>()
                    + cache.rows.iter().map(|r| r.packed.len()).sum::<usize>();
                assert!(occupied <= Cache::bytes(25, 10));
            }
        }
    }

    #[test]
    fn unequal_mate_lengths_fit_the_combined_trace_allowance() {
        for n in 0..=MAX_BASES {
            for m in 0..=n {
                let separate = Cache::bytes(7, n) + Cache::bytes(3, m);
                assert!(separate <= Cache::pair_bytes(7, 10, n + m));
            }
        }
    }
}
