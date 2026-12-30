//! The duplicate state of each fragment, known only after molecule grouping.

use crate::runtime::memory::MemoryCredit;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum DuplicateState {
    Unresolved = 0,
    Singleton = 1,
    /// The fragment of a group that is kept.
    Representative = 2,
    Duplicate = 3,
}

impl DuplicateState {
    pub(super) const fn zd_tag(self) -> &'static [u8] {
        match self {
            Self::Unresolved => b"ZDZunresolved\0",
            Self::Singleton => b"ZDZsingleton\0",
            Self::Representative | Self::Duplicate => b"ZDZresolved_group\0",
        }
    }
}

/// Two bits for each fragment, in input order.
///
/// BAM output takes this table by value, so it cannot start before grouping has
/// finished it. Without grouping the table is empty.
#[derive(Default)]
pub(crate) struct DuplicateStates {
    states: Vec<u8>,
    _credit: Option<MemoryCredit>,
}

impl DuplicateStates {
    pub(super) const fn bytes(fragments: u64) -> u64 {
        fragments.div_ceil(4)
    }

    /// All fragments start as unresolved. `credit` covers `bytes`.
    pub(super) fn new(bytes: usize, credit: MemoryCredit) -> Self {
        Self {
            states: vec![0; bytes],
            _credit: Some(credit),
        }
    }

    /// Sets the state of a fragment, once.
    pub(crate) fn set(&mut self, ordinal: u64, state: DuplicateState) {
        debug_assert_eq!(self.get(ordinal), DuplicateState::Unresolved);
        self.states[(ordinal / 4) as usize] |= (state as u8) << (ordinal % 4 * 2);
    }

    pub(super) fn get(&self, ordinal: u64) -> DuplicateState {
        let states = usize::try_from(ordinal / 4)
            .ok()
            .and_then(|index| self.states.get(index));
        match states.map_or(0, |states| states >> (ordinal % 4 * 2) & 3) {
            0 => DuplicateState::Unresolved,
            1 => DuplicateState::Singleton,
            2 => DuplicateState::Representative,
            _ => DuplicateState::Duplicate,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::runtime::memory::MemoryBudget;

    #[test]
    fn states_keep_apart_in_their_bytes_and_default_to_unresolved() {
        use DuplicateState::{Duplicate, Representative, Singleton, Unresolved};
        let budget = MemoryBudget::new(3).unwrap();
        let bytes = DuplicateStates::bytes(9) as usize;
        let mut states = DuplicateStates::new(bytes, budget.reserve_now(bytes).unwrap());
        assert_eq!(budget.snapshot().current_bytes, 3);
        let expected = [
            Duplicate,
            Unresolved,
            Representative,
            Singleton,
            Singleton,
            Duplicate,
            Duplicate,
            Representative,
            Singleton,
        ];
        for (ordinal, state) in (0..).zip(expected) {
            if state != Unresolved {
                states.set(ordinal, state);
            }
        }
        for (ordinal, state) in (0..).zip(expected) {
            assert_eq!(states.get(ordinal), state);
        }
        drop(states);
        assert_eq!(budget.snapshot().current_bytes, 0);
        assert_eq!(DuplicateStates::default().get(u64::MAX), Unresolved);
    }
}
