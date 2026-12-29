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

const INLINE: usize = 32;

#[derive(Default)]
pub(crate) struct Keys {
    inline: [Key; INLINE],
    len: usize,
    long: Vec<Key>,
    // At most one key starts per four bases. One bit per key records
    // overlap with any interval already contributing to the certificate.
    covered: u128,
}

impl Keys {
    pub(super) fn heap_bytes(&self) -> usize {
        crate::runtime::memory::vec_bytes(&self.long)
    }

    /// Conversion is idempotent, so oriented raw and converted reads work
    /// identically. Positive code lengths make dependency ends monotone in
    /// start order. Keep that order for the DP, and select probes by index.
    pub(crate) fn prepare(&mut self, arm: Arm, bases: &[u8], quality: &[u8]) {
        assert!(bases.len() <= MAX_BASES && bases.len() == quality.len());
        self.len = 0;
        self.covered = 0;
        self.long.clear();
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
            self.len += 1;
        });
    }

    pub(crate) fn items(&self) -> &[Key] {
        if self.len > INLINE {
            &self.long
        } else {
            &self.inline[..self.len]
        }
    }

    pub(crate) fn has_pending(&self) -> bool {
        self.items().iter().any(|k| k.status == Status::Pending)
    }

    pub(crate) fn mark(&mut self, i: usize, status: Status) {
        if matches!(status, Status::ExaminedComplete | Status::BrokenZeroHits) {
            let keys = self.items();
            let key = keys[i];
            let left = keys.partition_point(|k| k.dependency_end() <= key.start());
            let right = keys.partition_point(|k| k.start() < key.dependency_end());
            self.covered |= (u128::MAX << left) & (u128::MAX >> (128 - right));
        }
        if self.len > INLINE {
            self.long[i].status = status;
        } else {
            self.inline[i].status = status;
        }
    }

    /// Prefer independent evidence among equally reliable keys. Distance
    /// from the physical 5' end breaks ties, never excludes a key.
    pub(crate) fn next(&self, arm: Arm, len: usize) -> Option<usize> {
        self.items()
            .iter()
            .enumerate()
            .filter(|(_, k)| k.status == Status::Pending)
            .max_by_key(|&(i, k)| {
                let disjoint = self.covered & (1 << i) == 0;
                let distance = match arm.orientation {
                    GenomicOrientation::Forward => k.start(),
                    GenomicOrientation::Reverse => len - k.dependency_end(),
                };
                (k.min_quality, disjoint, distance)
            })
            .map(|(i, _)| i)
    }
}
