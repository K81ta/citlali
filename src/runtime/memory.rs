//! Immutable limits for independent stage workspaces. No shared mutable state.
use std::error::Error;
use std::fmt;

pub(crate) fn vec_bytes<T>(values: &Vec<T>) -> usize {
    values.capacity() * size_of::<T>()
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum MemoryError {
    Configuration(String),
    MemoryRequestTooLarge {
        requested_bytes: usize,
        limit_bytes: usize,
    },
}

impl fmt::Display for MemoryError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Configuration(message) => write!(f, "invalid memory configuration: {message}"),
            Self::MemoryRequestTooLarge {
                requested_bytes,
                limit_bytes,
            } => write!(
                f,
                "memory request of {requested_bytes} bytes exceeds the {limit_bytes}-byte budget"
            ),
        }
    }
}

impl Error for MemoryError {}

/// The maximum simultaneous storage of one owner. Entry points partition the
/// available bytes before creating owners. Checking a limit never waits.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Capacity(usize);

impl Capacity {
    pub fn new(bytes: usize) -> Result<Self, MemoryError> {
        if bytes == 0 {
            return Err(MemoryError::Configuration(
                "memory budget must be greater than zero".into(),
            ));
        }
        Ok(Self(bytes))
    }

    pub fn limit_bytes(&self) -> usize {
        self.0
    }

    pub fn check(&self, bytes: usize) -> Result<(), MemoryError> {
        if bytes > self.0 {
            return Err(MemoryError::MemoryRequestTooLarge {
                requested_bytes: bytes,
                limit_bytes: self.0,
            });
        }
        Ok(())
    }

    pub(crate) fn after(self, fixed: usize) -> Result<Self, String> {
        self.check(fixed).map_err(|e| e.to_string())?;
        Self::new(self.0 - fixed).map_err(|e| e.to_string())
    }

    pub(crate) fn share(self, count: usize) -> Result<Self, String> {
        Self::new(self.0 / count).map_err(|e| e.to_string())
    }
}

// The mapper regression fixture remains in the independently maintained engine.
#[cfg(test)]
pub(crate) use Capacity as MemoryBudget;

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn fixed_and_disjoint_workspaces_fit_without_rounding_up() {
        let capacity = Capacity::new(101).unwrap();
        let available = capacity.after(12).unwrap();
        let part = available.share(3).unwrap();
        assert_eq!(part.limit_bytes(), 29);
        assert!(part.check(29).is_ok());
        assert!(part.check(30).is_err());
        assert!(capacity.after(usize::MAX).is_err());
        assert!(capacity.share(102).is_err());
    }
}
