//! Per-slot search storage, persistent worker buffers and the largest
//! live finish phase. All sizes include vector capacities, not just len.
use super::*;
use crate::mapper::engine::ring::RING_SLOTS;

fn pool(limit: usize) -> usize {
    limit.next_power_of_two() * size_of::<Hypothesis>()
        + Choices::path_limit(limit)
        + limit * 8 * size_of::<[Option<i32>; 2]>()
}

// A projection consumes one start. Neutral ranking can also nominate
// the opposite conversion at that same start. The two reads share the
// refinement quota and, outside neutral search, the continuation budget.
struct Starts {
    initial: usize,
    arms: usize,
    neutral: bool,
    domain: usize,
}

impl Starts {
    fn new(neutral: bool, n: usize, base_count: u64, inject: usize) -> Self {
        // Keep the entire ring table, alternate and injection allowance.
        // A window without anchors can only fill an empty table up to cap.
        // Further starts are unique within an arm: consume verifies the
        // contig, and anchored windows check x < end <= base_count before
        // subtracting the read offset. No trust in unchecked postings is
        // needed for the initial table or the unanchored intersection.
        Self {
            initial: config().candidate_cap + 1 + inject,
            arms: if neutral { 4 } else { 2 },
            neutral,
            domain: usize::try_from(base_count)
                .unwrap_or(usize::MAX)
                .saturating_add(n),
        }
    }

    fn projections(&self, starts: usize) -> usize {
        starts * if self.neutral { 2 } else { 1 }
    }

    fn count(&self, ends: usize, budget: usize) -> usize {
        let arms = ends * self.arms;
        arms * self.initial + budget.min(arms.saturating_mul(self.domain))
    }

    fn paired(&self, ends: usize) -> usize {
        let discovery = if self.neutral {
            ends * self.arms * arm_budget() + 2 * arm_budget()
        } else {
            // Non-neutral refinement only spends unused discovery credit.
            continuation_budget()
        };
        self.count(ends, discovery + ends * self.arms * config().probe_budget)
    }

    fn single(&self, joint: bool) -> usize {
        self.count(
            1,
            continuation_budget() + if joint { 2 * arm_budget() } else { 0 },
        )
    }

    fn windows(&self) -> usize {
        let share = if self.neutral {
            arm_budget()
        } else {
            continuation_budget()
        };
        let initial = self.arms * self.initial;
        let all = 2 * initial
            + if self.neutral {
                2 * self.arms * share
            } else {
                share
            };
        let windows = postings::window_bytes(
            all,
            initial + continuation_budget(),
            self.initial + share,
            config().probe_budget + share,
        );
        // Full posting runs finish before either anchor list is built.
        windows.max(posting(self.initial, share))
    }
}

fn posting(arm: usize, extra: usize) -> usize {
    // Old capacity beside the replacement plus sorted prior starts and
    // the surviving postings waiting to be appended.
    arm * (size_of::<Candidate>() + size_of::<i64>()) + extra * size_of::<Candidate>()
}

// The resolver runs once, on the pass containing all nominated flanks.
// Its output moves into pending, including the nested operation vectors.
fn pending(n: usize) -> usize {
    residual::limit() * (residual::resolution_bytes(n) + size_of::<Option<i32>>())
}

fn placement(starts: usize, projections: usize, n: usize) -> usize {
    let diagonals = mate_limit() + 16.max(scaled(8, 4));
    let finalists =
        diagonals.next_power_of_two() * size_of::<Finalist>() + 16 * Corridor::trace_bytes(n);
    let origins = mate_limit() * size_of::<Option<AffineOrigin>>();
    let compact = mate_limit() * size_of::<(Hypothesis, Option<AffineOrigin>)>();
    let spans = MAX_KEYS.next_power_of_two() * size_of::<(usize, usize)>();
    let growing = diagonals.next_power_of_two() / 2 * size_of::<Finalist>();
    let plan = starts * size_of::<Plan>() + compact.max(spans).max(growing);
    let resolve = diagonals.next_power_of_two() * size_of::<Diagonal>()
        + residual::workspace_bytes(diagonals, n);
    // Stable projection sort borrows at most one equally sized array.
    (projections * size_of::<Projection>()).max(finalists + origins + plan.max(resolve))
}

impl Pipeline {
    /// Per live batch slot, retained buffers, then transient finish work.
    pub(crate) fn workspace_bytes(
        mode: AnalysisMode,
        bases: usize,
        mates: usize,
        gap: u64,
        base_count: u64,
    ) -> (usize, usize, usize) {
        let paired = mates == 2;
        let neutral = mode == AnalysisMode::Meth;
        let arms = if neutral { 4 } else { 2 };
        let cap = config().candidate_cap;
        let n = bases.min(MAX_BASES);
        let (inject, truth) = injections(bases, arms);
        let starts = Starts::new(neutral, n, base_count, inject);
        let search = size_of::<Search>()
            + starts.initial * size_of::<Candidate>()
            + MAX_KEYS * (size_of::<Key>() + size_of::<Run>());
        let per_read = size_of::<Query>()
            + arms * search
            + size_of::<Prepared>()
            + size_of::<(usize, usize)>()
            + size_of::<Option<i32>>();
        let slot = (size_of::<Job>() + mates * per_read)
            .saturating_add(bases.saturating_mul(size_of::<Raw>() + 2))
            .saturating_add(if paired {
                fragment::Joint::workspace_bytes(bases)
            } else {
                0
            })
            .saturating_add(truth);
        let ring = cap.next_power_of_two() * size_of::<Candidate>()
            + MAX_KEYS.next_power_of_two() * (size_of::<Key>() + size_of::<Run>());
        let batch = (RING_SLOTS - 2) * ring;
        let pairs = 4 * witnesses() * size_of::<Pair>();
        let resident =
            size_of::<Self>() + 3 * ring + Corridor::workspace_bytes(paired.then_some(gap)) + pairs;
        let mate = pool(mate_limit());
        let fragment = pool(fragment_limit());
        // Merge and masking can hold an input, its copy and a growing
        // output. Long reads have only ungapped runs, but can share an
        // output with a short gapped mate during insertion masking.
        let short = bases.min(mates * MAX_BASES);
        let columns = banded_sw::max_ops(short) + 2 * banded_sw::W;
        let paths = 4 * columns * size_of::<AlignedInterval>() + 16 * size_of::<AlignedSource>();
        let display = cache::Cache::bytes(if neutral { 8 } else { 4 }, n);
        let alone = starts.single(paired);
        let extra = (alone - arms * starts.initial) * size_of::<Candidate>();
        // A joint query can be placed again while the old hits survive.
        // Non-separated projections are released before planning traces.
        let discovery = posting(
            starts.initial + continuation_budget(),
            continuation_budget(),
        );
        let sort = 2 * starts.projections(alone) * size_of::<Projection>();
        let solo = extra
            + display
            + mates * mate
            + discovery.max(sort).max(placement(alone, 0, n) + paths);
        let total = if paired { starts.paired(2) } else { alone };
        let reporting = bases
            .saturating_mul(3 * size_of::<Range<u64>>())
            .saturating_add(paths + if paired { fragment } else { mate })
            .saturating_add((bases - short).saturating_mul(4 * size_of::<AlignedInterval>()))
            .saturating_add(diagnostics(total.max(alone), bases, arms));
        if !paired {
            return (
                slot,
                resident,
                batch
                    .max(solo)
                    .max(reporting.saturating_add(extra + display)),
            );
        }

        let one = starts.paired(1);
        let projections = starts.projections(total);
        let live = (total - 2 * arms * starts.initial) * size_of::<Candidate>();
        let lists = projections * size_of::<Projection>() + total * size_of::<Deferred>();
        // Put as many starts as possible on the longer read. The
        // operation bound is affine in length before byte rounding.
        let cache = cache::Cache::pair_bytes(one, total, bases);
        let queues = |count| 2 * count * size_of::<Deferred>() + pending(n);
        // The first pair price sees two replay queues and only the
        // display caches. Subsequently closure has drained both queues
        // before a single mate can be replaced.
        let queued = (queues(total) + pending(n) + 2 * display).max(queues(one) + cache);
        let price = queued + pairs::workspace_bytes(projections) + paths;
        let near = (starts.projections(one) + one) * size_of::<(GenomicOrientation, i64, i32)>();
        let close = cache
            + pairs::pricing_bytes()
            + near
            + paths
            + mate
            + (cache::Cache::growth(one) + queues(one)).max(queues(total) + pending(n));
        let initial = 2 * display
            + queues(total)
            + pending(n)
            + paths
            + placement(one, starts.projections(one), n);
        let replace = pairs::pricing_bytes()
            + mate
            + paths
            + posting(one, 2 * arm_budget())
                .max(placement(one, starts.projections(one), n) + queues(one))
            + cache;
        let joined = slot.saturating_add(solo).saturating_add(queued);
        let rescue = cache
            + mate
            + paths
            + pairs::pricing_bytes()
            + Corridor::growth_bytes(gap).max(placement(0, 0, n));
        let product = fragment
            + pairs::pricing_bytes()
            + paths
            + geometry::workspace_bytes(bases)
            + fragment_limit() * size_of::<Hypothesis>();
        // Paths stores the original overlap and all later winners in
        // one fragment pool. Cached shared scores and the independent
        // shortlists occupy three mate pools.
        #[cfg(feature = "diagnostics")]
        let rescued = if crate::diagnostics::active() {
            (2 * mate_limit()).next_power_of_two() * size_of::<crate::diagnostics::AnchorTrace>()
        } else {
            0
        };
        #[cfg(not(feature = "diagnostics"))]
        let rescued = 0;
        let history = bases
            .saturating_add(1)
            .saturating_mul(2 * size_of::<Insert>())
            .saturating_add(3 * mate_limit().next_power_of_two() * size_of::<Scan>() + rescued);
        let restart = initial
            .max(price)
            .max(close)
            .max(replace)
            .max(joined)
            .max(rescue);
        // Both endpoint lists retire before materializing the product.
        let solve = history
            .saturating_add(fragment + 3 * mate)
            .saturating_add(product.max(lists.saturating_add(restart)));
        let work = slot
            .saturating_add(live)
            .saturating_add(solve.max(starts.windows()).max(reporting))
            // The first merged search may win after a full reopen.
            .saturating_add(extra);
        (slot, resident, batch.max(work).max(solo))
    }
}
#[cfg(not(feature = "diagnostics"))]
fn injections(_: usize, _: usize) -> (usize, usize) {
    (0, 0)
}
#[cfg(feature = "diagnostics")]
fn injections(bases: usize, arms: usize) -> (usize, usize) {
    // Each injected start needs its own disjoint eight-base truth run.
    if !crate::diagnostics::active() {
        return (0, 0);
    }
    let count = arms * (bases / 8);
    (
        bases.min(MAX_BASES) / 8,
        // At most two vectors. The old and new allocations overlap
        // during growth. Long reads also copy starts into a tile list.
        count
            .max(8)
            .saturating_mul(3 * size_of::<TruthAnchor>() + size_of::<i64>()),
    )
}

#[cfg(not(feature = "diagnostics"))]
fn diagnostics(_: usize, _: usize, _: usize) -> usize {
    0
}
#[cfg(feature = "diagnostics")]
fn diagnostics(starts: usize, bases: usize, arms: usize) -> usize {
    use crate::diagnostics::{AnchorTrace, ComponentTrace, SpanTrace, WitnessTrace};
    if !crate::diagnostics::active() {
        return 0;
    }
    // One rescue per new mate hit. Extending this Vec can hold its
    // old allocation, a replacement, and the incoming trace together.
    let rescued = (2 * mate_limit()).next_power_of_two();
    let anchors = starts + arms * (bases / 8);
    let new = (rescued + anchors).max(2 * rescued);
    (rescued + anchors)
        .saturating_add(new)
        .saturating_mul(size_of::<AnchorTrace>())
        .saturating_add(
            fragment_limit() * (3 * size_of::<WitnessTrace>() + 6 * size_of::<SpanTrace>() + 64)
                + 8 * size_of::<ComponentTrace>()
                + 4096,
        )
}

#[test]
fn probe_credit_is_private_but_refinement_is_shared() {
    let meth = Starts::new(true, 75, u64::MAX, 0);
    assert_eq!((meth.single(false), meth.single(true)), (4612, 6660));
    assert_eq!((meth.paired(1), meth.paired(2)), (8708, 15368));
    let dna = Starts::new(false, 75, u64::MAX, 0);
    assert_eq!((dna.paired(1), dna.paired(2)), (5378, 6660));
    // Even an empty reference cannot shrink the unchecked initial table.
    let small = Starts::new(true, 75, 0, 9);
    assert_eq!(small.paired(2), 8 * (128 + 1 + 9 + 75));
    assert_eq!(
        small.windows(),
        Starts::new(true, 75, u64::MAX, 9).windows()
    );
}

#[test]
fn reference_span_only_limits_transient_additions() {
    for (m, length, ends, gap) in [
        (AnalysisMode::Dna, 8, 1, 1000),
        (AnalysisMode::Dna, 200, 2, 1000),
        (AnalysisMode::Dna, 768, 2, 4096),
        (AnalysisMode::MethDirectional, 150, 2, 1000),
        (AnalysisMode::Meth, 150, 1, 1000),
        (AnalysisMode::Meth, 60, 2, 1000),
        (AnalysisMode::Meth, 300, 2, 1000),
        (AnalysisMode::Meth, 768, 2, 4096),
        (AnalysisMode::Meth, 768, 2, 4097),
        (AnalysisMode::Meth, 770, 2, 4097),
    ] {
        let estimate = |reference| Pipeline::workspace_bytes(m, length, ends, gap, reference);
        let (slot, worker, full) = estimate(1_000_000);
        assert_eq!(estimate(u64::MAX), (slot, worker, full));
        let (small_slot, small_worker, small) = estimate(100);
        assert_eq!((slot, worker), (small_slot, small_worker));
        assert!(small <= full);
        if ends == 2 {
            assert!(small < full);
        }
        eprintln!("{m:?} bases={length} ends={ends} gap={gap} slot={slot} worker={worker} finish={full} small_finish={small}");
    }
}
