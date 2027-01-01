//! The duplicate state of each fragment, known only after molecule grouping.

use super::{
    join::{JoinCodec, JoinEntry, JoinSorter},
    BamOutputError,
};
use crate::runtime::external_sort::{ExternalSortConfig, ExternalSorter, SpillDiskTracker};
use crate::runtime::memory::Capacity;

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

/// Grouping disabled, two bits per fragment, or a stream of sparse assignments.
#[derive(Default)]
pub(crate) struct DuplicateStates<'a> {
    fragments: u64,
    states: Vec<u8>,
    pub(super) join: Option<Box<JoinSorter<'a>>>,
}

impl<'a> DuplicateStates<'a> {
    pub(super) fn new(
        fragments: u64,
        capacity: Capacity,
        config: &ExternalSortConfig,
        tracker: &'a SpillDiskTracker,
    ) -> Result<Self, BamOutputError> {
        let bytes = fragments.div_ceil(4);
        if bytes <= capacity.limit_bytes() as u64 {
            return Ok(Self {
                fragments,
                states: vec![0; bytes as usize],
                join: None,
            });
        }
        // Assignments persist while other output streams finish. Keep them
        // in the duplicate slot until BAM becomes the sole writer.
        let join = ExternalSorter::new(JoinCodec, config, &capacity, tracker)?;
        Ok(Self {
            fragments,
            states: Vec::new(),
            join: Some(Box::new(join)),
        })
    }

    pub(crate) fn set(&mut self, ordinal: u64, state: DuplicateState) -> Result<(), String> {
        if ordinal >= self.fragments || state == DuplicateState::Unresolved {
            return Err(format!(
                "invalid duplicate assignment for fragment {ordinal} of {}",
                self.fragments
            ));
        }
        if let Some(join) = &mut self.join {
            return join
                .push(JoinEntry::State(ordinal, state))
                .map_err(|e| e.to_string());
        }
        if self.get(ordinal) != DuplicateState::Unresolved {
            return Err(format!("duplicate assignment for fragment {ordinal}"));
        }
        self.states[(ordinal / 4) as usize] |= (state as u8) << (ordinal % 4 * 2);
        Ok(())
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

    #[test]
    fn states_keep_apart_in_their_bytes_and_default_to_unresolved() {
        use DuplicateState::{Duplicate, Representative, Singleton, Unresolved};
        let capacity = Capacity::new(3).unwrap();
        let tracker = SpillDiskTracker::new();
        let config = ExternalSortConfig {
            temp_root: Default::default(),
            run_budget_divisor: 1,
            merge_fan_in: 2,
        };
        let mut states = DuplicateStates::new(9, capacity, &config, &tracker).unwrap();
        assert_eq!(states.states.capacity(), 3);
        assert!(states.set(9, Singleton).is_err());
        assert!(states.set(u64::MAX, Singleton).is_err());
        assert!(states.set(0, Unresolved).is_err());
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
                states.set(ordinal, state).unwrap();
                assert!(states.set(ordinal, Duplicate).is_err());
            }
        }
        for (ordinal, state) in (0..).zip(expected) {
            assert_eq!(states.get(ordinal), state);
        }
        drop(states);
        assert_eq!(tracker.high_water_bytes(), 0);
        assert_eq!(DuplicateStates::default().get(u64::MAX), Unresolved);
    }
}
