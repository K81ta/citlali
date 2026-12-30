use super::{Arm, GenomicOrientation, MAX_BASES};
use crate::search::meth::{for_each_key, symbol, SyncmerKey};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) enum Status {
    #[default]
    Pending,
    BrokenZeroHits,
    ExaminedComplete,
    CappedRepeat,
}

#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Key {
    low: u32,
    // From high to low: two key bits, five for (span - 17), nine for start.
    metadata: u16,
    pub(super) min_quality: u8,
    pub(crate) status: Status,
}

const _: () = assert!(MAX_BASES <= 512);

impl Key {
    fn metadata(start: usize, end: usize, permuted: u64) -> u16 {
        debug_assert!(end <= MAX_BASES && (17..=34).contains(&(end - start)));
        ((permuted >> 32) as u16) << 14 | ((end - start - 17) as u16) << 9 | start as u16
    }

    fn new(key: SyncmerKey, quality: &[u8]) -> Self {
        let end = key.dependency_end();
        Self {
            low: key.permuted as u32,
            metadata: Self::metadata(key.start, end, key.permuted),
            min_quality: *quality[key.start..end].iter().min().unwrap(),
            status: Status::Pending,
        }
    }

    pub(crate) fn permuted(self) -> u64 {
        u64::from(self.low) | (u64::from(self.metadata >> 14) << 32)
    }

    pub(crate) fn start(self) -> usize {
        usize::from(self.metadata & 0x1ff)
    }

    pub(crate) fn dependency_end(self) -> usize {
        self.start() + 17 + usize::from((self.metadata >> 9) & 31)
    }

    #[cfg(test)]
    pub(super) fn interval(start: usize, end: usize, status: Status) -> Self {
        Self {
            metadata: Self::metadata(start, end, 0),
            status,
            ..Self::default()
        }
    }
}

/// Recover seed spans in reference-facing order without widening the
/// hot ring key. The terminal partial Huffman symbol is dependency only.
pub(super) fn matched_spans(query: &super::verify::Prepared) -> Vec<(usize, usize)> {
    let mut symbols = [0; MAX_BASES];
    let n = query.bases().len();
    let space = query.arm.space();
    for (dst, &b) in symbols.iter_mut().zip(query.bases()) {
        *dst = symbol(space, b);
    }
    let mut spans = Vec::new();
    for_each_key(space, &symbols[..n], n, |k| {
        spans.push((k.start, k.start + usize::from(k.matched_bp)))
    });
    spans
}

const INLINE: usize = 32;

#[derive(Default)]
pub(crate) struct Keys {
    inline: [Key; INLINE],
    len: usize,
    long: Vec<Key>,
    pub(super) deferred: Vec<(usize, std::ops::Range<usize>)>,
    // At most one key starts per four bases. One bit per key records
    // overlap with any interval already contributing to the certificate.
    covered: u128,
    pending: u128,
    // The highest reliability class still in flight.
    preferred: u128,
}

impl Keys {
    pub(super) fn heap_bytes(&self) -> usize {
        crate::runtime::memory::vec_bytes(&self.long)
            + crate::runtime::memory::vec_bytes(&self.deferred)
    }

    /// Conversion is idempotent, so oriented raw and converted reads work
    /// identically. Positive code lengths make dependency ends monotone in
    /// start order. Keep that order for the DP, and select probes by index.
    pub(crate) fn prepare(&mut self, arm: Arm, bases: &[u8], quality: &[u8]) {
        assert!(bases.len() <= MAX_BASES && bases.len() == quality.len());
        self.len = 0;
        self.covered = 0;
        self.pending = 0;
        self.preferred = 0;
        self.long.clear();
        self.deferred.clear();
        let mut symbols = [0; MAX_BASES];
        for (dst, &base) in symbols.iter_mut().zip(bases) {
            *dst = symbol(arm.space(), base);
        }
        for_each_key(arm.space(), &symbols[..bases.len()], bases.len(), |key| {
            let item = Key::new(key, quality);
            if self.len < INLINE {
                self.inline[self.len] = item;
            } else {
                if self.len == INLINE {
                    self.long.extend_from_slice(&self.inline);
                }
                self.long.push(item);
            }
            self.pending |= 1 << self.len;
            self.len += 1;
        });
    }

    /// A refundable change cannot force an edit unless its context
    /// also lies inside the same key. Keep these weights for subsequent
    /// posting plans and for the overlap geometry.
    pub(super) fn neutral_weights(&mut self, query: &super::verify::Prepared) {
        use super::fragment::Column;
        let bases = query.bases();
        let chem = query.arm.chemistry;
        let mut free = [0u16; MAX_BASES + 1];
        for (i, &b) in bases.iter().enumerate() {
            let possible = Column::refundable(chem, b) && Column::context(bases, i, chem) == 0;
            free[i + 1] = free[i] + u16::from(possible);
        }
        for key in self.items_mut() {
            let (l, r) = (key.start(), key.dependency_end());
            if free[l] != free[r]
                || Column::context(bases, l, chem) < 0
                || Column::context(bases, r - 1, chem) > 0
            {
                key.min_quality = 0;
            }
        }
    }

    fn items_mut(&mut self) -> &mut [Key] {
        if self.len > INLINE {
            &mut self.long
        } else {
            &mut self.inline[..self.len]
        }
    }

    #[cfg(test)]
    /// The worst possible symbol change in the entire dependency,
    /// including the context used for key selection, controls its proof.
    pub(super) fn order_by_cost(&mut self, costs: &[u8]) {
        for k in self.items_mut() {
            k.min_quality = *costs[k.start()..k.dependency_end()].iter().min().unwrap();
        }
    }

    pub(crate) fn items(&self) -> &[Key] {
        if self.len > INLINE {
            &self.long
        } else {
            &self.inline[..self.len]
        }
    }

    pub(crate) fn has_pending(&self) -> bool {
        self.pending != 0
    }

    pub(crate) fn mark(&mut self, i: usize, status: Status) {
        debug_assert_ne!(status, Status::Pending);
        self.pending &= !(1 << i);
        self.preferred &= self.pending;
        if matches!(status, Status::ExaminedComplete | Status::BrokenZeroHits) {
            let keys = self.items();
            let key = keys[i];
            // The bounded dependency span limits each walk to eight
            // neighbours, independent of the read length.
            let mut left = i;
            let mut right = i + 1;
            while left > 0 && keys[left - 1].dependency_end() > key.start() {
                left -= 1;
            }
            while right < keys.len() && keys[right].start() < key.dependency_end() {
                right += 1;
            }
            self.covered |= (u128::MAX << left) & (u128::MAX >> (128 - right));
        }
        self.items_mut()[i].status = status;
    }

    /// Prefer independent evidence among equally reliable keys. Distance
    /// from the physical 5' end breaks ties, never excludes a key.
    pub(crate) fn next(&mut self, arm: Arm) -> Option<usize> {
        if self.pending == 0 {
            return None;
        }
        if self.preferred == 0 {
            let mut best = 0;
            let mut group = 0;
            let mut pending = self.pending;
            let keys = self.items();
            while pending != 0 {
                let i = pending.trailing_zeros() as usize;
                pending &= pending - 1;
                let q = keys[i].min_quality;
                if q > best {
                    best = q;
                    group = 0;
                }
                if q == best {
                    group |= 1 << i;
                }
            }
            self.preferred = group;
        }
        let disjoint = self.preferred & !self.covered;
        let choices = if disjoint != 0 {
            disjoint
        } else {
            self.preferred
        };
        if arm.orientation == GenomicOrientation::Forward {
            return Some(127 - choices.leading_zeros() as usize);
        }
        // Monotone ends. Preserve the last-index tie break for equal ends.
        let first = choices.trailing_zeros() as usize;
        let keys = self.items();
        let mut last = first;
        for i in first + 1..keys.len() {
            if keys[i].dependency_end() != keys[first].dependency_end() {
                break;
            }
            if choices & (1 << i) != 0 {
                last = i;
            }
        }
        Some(last)
    }
}
