//! A key carries the quality of its entire dependency, including any
//! partial terminal symbol used in selecting the syncmer.
use super::{Arm, MAX_BASES};
use crate::search::meth::{for_each_key, symbol};

#[derive(Clone, Copy, Debug)]
pub(super) struct Key {
    pub(super) permuted: u64,
    pub(super) start: usize,
    #[cfg(any(test, feature = "diagnostics"))]
    pub(super) end: usize,
    pub(super) quality: u8,
}

#[derive(Default)]
pub(super) struct Keys(Vec<Key>);

impl Keys {
    pub(super) fn prepare(&mut self, arm: Arm, bases: &[u8], weights: &[u8]) {
        assert!(bases.len() <= MAX_BASES && bases.len() == weights.len());
        self.0.clear();
        let mut symbols = [0; MAX_BASES];
        for (dst, &base) in symbols.iter_mut().zip(bases) {
            *dst = symbol(arm.space(), base);
        }
        for_each_key(arm.space(), &symbols[..bases.len()], bases.len(), |k| {
            let end = k.dependency_end();
            self.0.push(Key {
                start: k.start,
                #[cfg(any(test, feature = "diagnostics"))]
                end,
                permuted: k.permuted,
                quality: *weights[k.start..end].iter().min().unwrap(),
            });
        });
    }

    pub(super) fn items(&self) -> &[Key] {
        &self.0
    }
}
