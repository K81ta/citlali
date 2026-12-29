//! Shared machine-memory admission and credit accounting.

use std::error::Error;
use std::fmt;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, OnceLock};
use std::time::Duration;

const CANCEL_POLL: Duration = Duration::from_millis(10);

pub(crate) fn vec_bytes<T>(values: &Vec<T>) -> usize {
    values.capacity() * size_of::<T>()
}

pub(crate) fn btree_bytes<K, V>(entries: usize) -> usize {
    const {
        assert!(std::mem::align_of::<K>() <= 16);
        assert!(std::mem::align_of::<V>() <= 16);
    }
    if entries == 0 {
        return 0;
    }
    // Rust 1.100.1 BTree nodes: eleven slots, twelve links; every non-root node
    // has at least five entries. Leaf metadata occupies twelve bytes; the
    // 32-byte allowance also covers key/value padding through alignment 16.
    // The twelve eight-byte edges add no final padding at alignment 16.
    let node = 32usize
        .saturating_add(
            11usize
                .saturating_mul(std::mem::size_of::<K>().saturating_add(std::mem::size_of::<V>())),
        )
        .saturating_add(12 * std::mem::size_of::<usize>());
    (entries.saturating_sub(1) / 5 + 1).saturating_mul(node)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MemoryBudgetSnapshot {
    pub limit_bytes: usize,
    pub current_bytes: usize,
    pub peak_bytes: usize,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum MemoryError {
    Configuration(String),
    MemoryRequestTooLarge {
        requested_bytes: usize,
        reserved_progress_bytes: usize,
        limit_bytes: usize,
    },
    MemoryUnavailable {
        requested_bytes: usize,
        reserved_progress_bytes: usize,
        current_bytes: usize,
        limit_bytes: usize,
    },
    CounterOverflow(&'static str),
    Cancelled,
}

impl fmt::Display for MemoryError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Configuration(message) => write!(f, "invalid memory configuration: {message}"),
            Self::MemoryRequestTooLarge {
                requested_bytes,
                reserved_progress_bytes,
                limit_bytes,
            } => write!(
                f,
                "memory request of {requested_bytes} bytes with {reserved_progress_bytes} bytes reserved for progress exceeds the {limit_bytes}-byte budget"
            ),
            Self::MemoryUnavailable {
                requested_bytes,
                reserved_progress_bytes,
                current_bytes,
                limit_bytes,
            } => write!(
                f,
                "memory request of {requested_bytes} bytes with {current_bytes} bytes live and {reserved_progress_bytes} bytes reserved for progress cannot be admitted under the {limit_bytes}-byte budget"
            ),
            Self::CounterOverflow(name) => write!(f, "memory {name} overflow"),
            Self::Cancelled => write!(f, "memory operation cancelled"),
        }
    }
}

impl Error for MemoryError {}

#[derive(Clone)]
pub struct MemoryBudget {
    inner: Arc<MemoryBudgetInner>,
}

struct MemoryBudgetInner {
    sort_threads: usize,
    sort_pool: OnceLock<Option<rayon::ThreadPool>>,
    limit: AtomicUsize,
    state: Mutex<MemoryBudgetState>,
    changed: Condvar,
}

#[derive(Default)]
struct MemoryBudgetState {
    current: usize,
    peak: usize,
    waiters: usize,
}

impl MemoryBudgetState {
    fn try_charge(&mut self, bytes: usize, needed: usize, limit: usize) -> bool {
        if !self
            .current
            .checked_add(needed)
            .is_some_and(|total| total <= limit)
        {
            return false;
        }
        // The admission amount includes the requested bytes and progress reserve.
        self.current += bytes;
        self.peak = self.peak.max(self.current);
        true
    }
}

impl MemoryBudget {
    pub fn new(limit_bytes: usize) -> Result<Self, MemoryError> {
        Self::with_sort_threads(limit_bytes, 1)
    }

    pub(crate) fn with_sort_threads(
        limit_bytes: usize,
        sort_threads: usize,
    ) -> Result<Self, MemoryError> {
        if limit_bytes == 0 {
            return Err(MemoryError::Configuration(
                "memory budget must be greater than zero".to_owned(),
            ));
        }
        Ok(Self {
            inner: Arc::new(MemoryBudgetInner {
                sort_threads,
                sort_pool: OnceLock::new(),
                limit: AtomicUsize::new(limit_bytes),
                state: Mutex::new(MemoryBudgetState::default()),
                changed: Condvar::new(),
            }),
        })
    }

    /// All runs in this output stage share the same workers, even if BAM
    /// and methylation are finalized concurrently. Small runs never call this.
    pub(super) fn sort_pool(&self) -> Option<&rayon::ThreadPool> {
        if self.inner.sort_threads <= 1 {
            return None;
        }
        self.inner
            .sort_pool
            .get_or_init(|| {
                // Sorting is optional. Limit its stacks to 1/32 of the remaining
                // budget, leaving room for mandatory sinks and merge heads.
                const STACK: usize = 512 * 1024;
                let mut state = self
                    .inner
                    .state
                    .lock()
                    .expect("memory budget mutex poisoned");
                let limit = self.limit_bytes();
                let threads = self
                    .inner
                    .sort_threads
                    .min((limit - state.current) / (32 * STACK));
                if threads < 2 {
                    return None;
                }
                let pool = rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .stack_size(STACK)
                    .build()
                    .ok()?;
                // The pool lives as long as this budget. A MemoryCredit stored
                // inside it would hold the budget itself alive in an Arc cycle.
                let bytes = threads * STACK;
                assert!(state.try_charge(bytes, bytes, limit));
                Some(pool)
            })
            .as_ref()
    }

    pub fn limit_bytes(&self) -> usize {
        self.inner.limit.load(Ordering::Relaxed)
    }

    /// Hand memory released by a completed stage to the remaining consumers.
    /// Called at a stage boundary with no concurrent allocations or waiters.
    pub(crate) fn grow_to(&self, bytes: usize) {
        self.inner.limit.fetch_max(bytes, Ordering::Relaxed);
    }

    pub fn snapshot(&self) -> MemoryBudgetSnapshot {
        let state = self
            .inner
            .state
            .lock()
            .expect("memory budget mutex poisoned");
        MemoryBudgetSnapshot {
            limit_bytes: self.limit_bytes(),
            current_bytes: state.current,
            peak_bytes: state.peak,
        }
    }

    pub fn reserve(&self, bytes: usize) -> Result<MemoryCredit, MemoryError> {
        self.acquire_internal(bytes, 0, None)?
            .ok_or(MemoryError::Cancelled)
    }

    // Synchronous consumers can retain the credits needed to wake their own waiter.
    // They must fail admission rather than wait for a release after this call returns.
    pub(crate) fn reserve_now(&self, bytes: usize) -> Result<MemoryCredit, MemoryError> {
        if let Some(credit) = self.try_acquire_now(bytes, 0)? {
            return Ok(credit);
        }
        let snapshot = self.snapshot();
        Err(MemoryError::MemoryUnavailable {
            requested_bytes: bytes,
            reserved_progress_bytes: 0,
            current_bytes: snapshot.current_bytes,
            limit_bytes: snapshot.limit_bytes,
        })
    }

    #[cfg(test)]
    fn acquire_cancelable(
        &self,
        bytes: usize,
        reserve_bytes: usize,
        cancelled: &AtomicBool,
    ) -> Result<Option<MemoryCredit>, MemoryError> {
        self.acquire_internal(bytes, reserve_bytes, Some(cancelled))
    }

    pub(crate) fn try_acquire_now(
        &self,
        bytes: usize,
        reserve_bytes: usize,
    ) -> Result<Option<MemoryCredit>, MemoryError> {
        let (needed, limit_bytes) = self.check_request(bytes, reserve_bytes)?;
        if bytes == 0 {
            return Ok(Some(self.make_credit(0)));
        }

        let mut state = self
            .inner
            .state
            .lock()
            .expect("memory budget mutex poisoned");
        if !state.try_charge(bytes, needed, limit_bytes) {
            return Ok(None);
        }
        drop(state);
        Ok(Some(self.make_credit(bytes)))
    }

    fn check_request(
        &self,
        bytes: usize,
        reserve_bytes: usize,
    ) -> Result<(usize, usize), MemoryError> {
        let needed = bytes
            .checked_add(reserve_bytes)
            .ok_or(MemoryError::CounterOverflow("admission size"))?;
        let limit_bytes = self.limit_bytes();
        if needed > limit_bytes {
            return Err(MemoryError::MemoryRequestTooLarge {
                requested_bytes: bytes,
                reserved_progress_bytes: reserve_bytes,
                limit_bytes,
            });
        }
        Ok((needed, limit_bytes))
    }

    fn make_credit(&self, bytes: usize) -> MemoryCredit {
        MemoryCredit {
            budget: self.clone(),
            bytes,
        }
    }

    fn acquire_internal(
        &self,
        bytes: usize,
        reserve_bytes: usize,
        cancelled: Option<&AtomicBool>,
    ) -> Result<Option<MemoryCredit>, MemoryError> {
        let (needed, limit_bytes) = self.check_request(bytes, reserve_bytes)?;
        if bytes == 0 {
            return Ok(Some(self.make_credit(0)));
        }

        let mut state = self
            .inner
            .state
            .lock()
            .expect("memory budget mutex poisoned");
        loop {
            if cancelled.is_some_and(|flag| flag.load(Ordering::Acquire)) {
                return Ok(None);
            }
            if state.try_charge(bytes, needed, limit_bytes) {
                drop(state);
                return Ok(Some(self.make_credit(bytes)));
            }

            state.waiters = state
                .waiters
                .checked_add(1)
                .ok_or(MemoryError::CounterOverflow("waiter count"))?;
            let (mut next, _) = self
                .inner
                .changed
                .wait_timeout(state, CANCEL_POLL)
                .expect("memory budget mutex poisoned");
            debug_assert!(next.waiters > 0);
            next.waiters -= 1;
            state = next;
        }
    }

    fn release(&self, bytes: usize) {
        if bytes == 0 {
            return;
        }
        let mut state = self
            .inner
            .state
            .lock()
            .expect("memory budget mutex poisoned");
        debug_assert!(state.current >= bytes);
        state.current -= bytes;
        if state.waiters != 0 {
            self.inner.changed.notify_all();
        }
    }
}

pub(crate) struct MemoryAccount {
    pub(crate) budget: MemoryBudget,
    pub(crate) progress_reserve_bytes: usize,
    pub(crate) accounted_bytes: usize,
}

impl MemoryAccount {
    pub(crate) fn new(budget: &MemoryBudget, progress_reserve_bytes: usize) -> Self {
        Self {
            budget: budget.clone(),
            progress_reserve_bytes,
            accounted_bytes: 0,
        }
    }

    pub(crate) fn absorb(&mut self, mut credit: MemoryCredit) {
        debug_assert!(Arc::ptr_eq(&self.budget.inner, &credit.budget.inner));
        self.accounted_bytes = self.accounted_bytes.saturating_add(credit.bytes);
        credit.bytes = 0;
    }

    pub(crate) fn split_off_bytes(&mut self, bytes: usize) -> Option<MemoryCredit> {
        if bytes > self.accounted_bytes {
            return None;
        }
        self.accounted_bytes -= bytes;
        Some(MemoryCredit {
            budget: self.budget.clone(),
            bytes,
        })
    }

    /// Keep a live buffer's high-water reservation across smaller uses.
    pub(crate) fn ensure_at_least(&mut self, required_bytes: usize) -> Result<(), MemoryError> {
        self.ensure(required_bytes.max(self.accounted_bytes))
    }

    /// Admit `required_bytes` against the total budget without keeping the
    /// progress reserve free. Restores the reserve before returning.
    pub(crate) fn ensure_strict(&mut self, required_bytes: usize) -> Result<(), MemoryError> {
        let reserve = std::mem::replace(&mut self.progress_reserve_bytes, 0);
        let result = self.ensure(required_bytes);
        self.progress_reserve_bytes = reserve;
        result
    }

    pub(crate) fn ensure(&mut self, required_bytes: usize) -> Result<(), MemoryError> {
        if required_bytes < self.accounted_bytes {
            let release = self.accounted_bytes - required_bytes;
            self.accounted_bytes = required_bytes;
            self.budget.release(release);
            return Ok(());
        }
        if required_bytes == self.accounted_bytes {
            return Ok(());
        }
        let additional = required_bytes - self.accounted_bytes;
        match self
            .budget
            .try_acquire_now(additional, self.progress_reserve_bytes)?
        {
            Some(credit) => {
                self.absorb(credit);
                Ok(())
            }
            None => {
                let snapshot = self.budget.snapshot();
                Err(MemoryError::MemoryUnavailable {
                    requested_bytes: additional,
                    reserved_progress_bytes: self.progress_reserve_bytes,
                    current_bytes: snapshot.current_bytes,
                    limit_bytes: snapshot.limit_bytes,
                })
            }
        }
    }
}

impl Drop for MemoryAccount {
    fn drop(&mut self) {
        self.budget.release(self.accounted_bytes);
    }
}

pub struct MemoryCredit {
    budget: MemoryBudget,
    bytes: usize,
}

impl MemoryCredit {
    pub const fn bytes(&self) -> usize {
        self.bytes
    }

    pub(crate) fn split_off_bytes(&mut self, bytes: usize) -> Option<MemoryCredit> {
        if bytes > self.bytes {
            return None;
        }
        self.bytes -= bytes;
        Some(MemoryCredit {
            budget: self.budget.clone(),
            bytes,
        })
    }
}

impl Drop for MemoryCredit {
    fn drop(&mut self) {
        self.budget.release(self.bytes);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::mpsc;
    use std::thread;
    use std::time::Instant;

    fn wait_for_waiters(budget: &MemoryBudget, expected: usize) {
        let deadline = Instant::now() + Duration::from_secs(1);
        loop {
            let waiters = budget
                .inner
                .state
                .lock()
                .expect("memory budget mutex poisoned")
                .waiters;
            if waiters == expected {
                return;
            }
            assert!(Instant::now() < deadline);
            thread::yield_now();
        }
    }

    #[test]
    fn credit_release_and_split_preserve_exact_accounting() {
        let budget = MemoryBudget::new(128).unwrap();
        let mut credit = budget.reserve(90).unwrap();
        let split = credit.split_off_bytes(40).unwrap();
        assert_eq!(credit.bytes(), 50);
        assert_eq!(split.bytes(), 40);
        assert_eq!(budget.snapshot().current_bytes, 90);
        drop(split);
        drop(credit);
        assert_eq!(budget.snapshot().current_bytes, 0);

        let mut account = MemoryAccount::new(&budget, 8);
        for required in [10, 25, 90, 60, 5] {
            account.ensure(required).unwrap();
            assert_eq!(budget.snapshot().current_bytes, required);
            assert_eq!(account.accounted_bytes, required);
        }
        assert!(matches!(
            account.ensure(121),
            Err(MemoryError::MemoryUnavailable { .. })
        ));
        assert_eq!(budget.snapshot().current_bytes, 5);
        let transferred = account.split_off_bytes(5).unwrap();
        assert_eq!(account.accounted_bytes, 0);
        assert_eq!(budget.snapshot().current_bytes, 5);
        let mut resumed = MemoryAccount::new(&budget, 8);
        resumed.absorb(transferred);
        resumed.ensure(20).unwrap();
        assert_eq!(budget.snapshot().current_bytes, 20);
        drop(resumed);
        drop(account);
        assert_eq!(budget.snapshot().current_bytes, 0);
    }

    #[test]
    fn progress_reserve_is_kept_available() {
        let budget = MemoryBudget::new(100).unwrap();
        let held = budget.reserve(80).unwrap();
        assert!(matches!(budget.try_acquire_now(10, 11), Ok(None)));
        drop(held);
        let credit = budget.try_acquire_now(10, 11).unwrap().unwrap();
        assert_eq!(credit.bytes(), 10);
    }

    #[test]
    fn ensure_strict_spends_only_the_progress_reserve_and_restores_it() {
        let budget = MemoryBudget::new(100).unwrap();
        let mut account = MemoryAccount::new(&budget, 30);
        account.ensure(70).unwrap();
        assert!(matches!(
            account.ensure(90),
            Err(MemoryError::MemoryUnavailable { .. })
        ));
        account.ensure_strict(90).unwrap();
        assert_eq!(account.accounted_bytes, 90);
        assert_eq!(account.progress_reserve_bytes, 30);
        assert_eq!(budget.snapshot().current_bytes, 90);
        assert!(matches!(
            account.ensure_strict(101),
            Err(MemoryError::MemoryUnavailable { .. })
        ));
        assert_eq!(account.accounted_bytes, 90);
        assert_eq!(account.progress_reserve_bytes, 30);
    }

    #[test]
    fn cancelled_waiter_leaves_without_consuming_credit() {
        let budget = MemoryBudget::new(100).unwrap();
        let held = budget.reserve(100).unwrap();
        let cancelled = Arc::new(AtomicBool::new(false));
        let worker_budget = budget.clone();
        let worker_cancelled = Arc::clone(&cancelled);
        let (tx, rx) = mpsc::channel();
        let worker = thread::spawn(move || {
            tx.send(
                worker_budget
                    .acquire_cancelable(1, 0, &worker_cancelled)
                    .map(|value| value.is_none()),
            )
            .unwrap();
        });
        wait_for_waiters(&budget, 1);
        cancelled.store(true, Ordering::Release);
        assert!(rx.recv_timeout(Duration::from_secs(1)).unwrap().unwrap());
        worker.join().unwrap();
        drop(held);
        assert_eq!(budget.snapshot().current_bytes, 0);
    }

    #[test]
    fn progress_reservation_waits_for_drain_without_consuming_reserved_headroom() {
        let budget = MemoryBudget::new(256).unwrap();
        let held = budget.reserve(192).unwrap();
        let worker_budget = budget.clone();
        let worker = thread::spawn(move || {
            worker_budget
                .acquire_internal(64, 32, None)
                .unwrap()
                .unwrap()
        });
        wait_for_waiters(&budget, 1);
        assert_eq!(budget.snapshot().current_bytes, 192);
        drop(held);

        let credit = worker.join().unwrap();
        assert_eq!(credit.bytes(), 64);
        assert_eq!(budget.snapshot().current_bytes, 64);
        assert_eq!(budget.snapshot().peak_bytes, 192);
        drop(credit);
        assert_eq!(budget.snapshot().current_bytes, 0);
    }
}
