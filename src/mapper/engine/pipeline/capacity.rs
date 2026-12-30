//! Heap capacities held by a worker, including temporary growth. Query
//! profiles, key scheduling and flank shortlists are fixed stack arrays.
use super::*;
use crate::mapper::engine::{ring::RING_SLOTS, verify::Evidence};

fn pool(limit: usize) -> usize {
    // Up to three sources per mate. Bound vectors grow to at most
    // eight pairs of exclusions, independently of path storage.
    limit.next_power_of_two() * size_of::<Hypothesis>()
        + Choices::path_limit(limit)
        + limit * 8 * size_of::<[Option<i32>; 2]>()
}

impl Pipeline {
    /// Per live batch slot, retained buffers, then transient finish work.
    /// A separated retry and its re-merged consensus can coexist
    /// with the original job. Only one query is extended at a time.
    pub(crate) fn workspace_bytes(
        mode: AnalysisMode,
        bases: usize,
        mates: usize,
        gap: u64,
    ) -> (usize, usize, usize) {
        let paired = mates == 2;
        let neutral = mode == AnalysisMode::Meth;
        let arms = if neutral { 4 } else { 2 };
        let cap = config().candidate_cap;
        let n = bases.min(MAX_BASES);
        let (inject, truth) = injections(bases, arms);
        let candidates = cap + 1 + inject;
        let search = size_of::<Search>()
            + candidates * size_of::<Candidate>()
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
        // The table, long keys and deferred tag ranges double. Include
        // one more slot for the old allocation during growth.
        let ring = (RING_SLOTS + 1)
            * (cap.next_power_of_two() * size_of::<Candidate>()
                + MAX_KEYS.next_power_of_two() * (size_of::<Key>() + size_of::<Run>()));
        let extension = if neutral {
            arms * arm_budget()
        } else {
            continuation_budget()
        };
        let refine = if paired { 2 * arm_budget() } else { 0 };
        let job_extra = if neutral {
            mates * extension
        } else {
            extension
        } + refine;
        let joint_extra = extension + refine;
        let per_query = arms * candidates + joint_extra;
        let seeds = per_query * size_of::<(usize, i64, i32, usize)>();
        let projections = per_query * if neutral { 2 } else { 1 } * size_of::<Projection>();
        let pairs = 4 * witnesses() * size_of::<Pair>();
        let resident = size_of::<Self>()
            + ring
            + Corridor::workspace_bytes(paired.then_some(gap))
            + seeds
            + projections
            + pairs;
        let live = job_extra + if paired { 2 * joint_extra } else { 0 };
        let retry = if paired { slot.saturating_mul(2) } else { 0 };
        let mate = pool(mate_limit());
        let fragment = pool(fragment_limit());
        // Original, separated mates, consensus and a replacement being
        // merged. A second consensus and the final product both admit
        // the full fragment limit, including singleton witnesses.
        let pools = if paired {
            5 * mate + 2 * fragment
        } else {
            mate
        };
        // Price guarded ends only for the two mate lists. Both original
        // lists outlive their guarded copies.
        let guards = if paired {
            2 * (Choices::path_limit(mate_limit())
                + mate_limit() * size_of::<Option<AlignedSource>>())
        } else {
            0
        };
        let grow = seeds
            .max(projections)
            .max(pairs)
            .max(fragment_limit() * size_of::<Hypothesis>());
        let posting = (joint_extra + candidates + extension.max(refine)) * size_of::<Candidate>()
            + (candidates + joint_extra) * size_of::<i64>()
            + 8 * size_of::<RepeatPlan>();
        // Up to sixteen finalists, plus contig edge fragments or
        // local diagonals from the bounded set of rescued hits.
        let diagonals = mate_limit() + 16.max(scaled(8, 4));
        let affine = diagonals.next_power_of_two()
            * (size_of::<(usize, i64, Evidence, Option<Hit>)>() + size_of::<Diagonal>())
            + 16 * Corridor::trace_bytes(n)
            + residual::workspace_bytes(diagonals, n);
        // A transient joined or repartitioned path coexists with its
        // inputs. Long queries have only ungapped, projected matches.
        let columns = 2 * (bases.min(2 * MAX_BASES) + 2 * banded_sw::W);
        let paths = 4 * columns * size_of::<AlignedInterval>()
            + 16 * size_of::<AlignedSource>()
            + geometry::workspace_bytes(bases);
        let reporting = bases
            .saturating_mul(3 * size_of::<Range<u64>>())
            .saturating_add(paths)
            .saturating_add(diagnostics(
                arms * mates * candidates + job_extra,
                bases,
                arms,
            ));
        let phase = grow.max(posting).max(affine + paths).max(reporting);
        let work = retry
            .saturating_add(live * size_of::<Candidate>() + pools + guards)
            .saturating_add(phase);
        (slot, resident, work)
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
        count.max(4).saturating_mul(3 * size_of::<TruthAnchor>()),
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
    let anchors = starts + arms * (bases / 8) + 4 * mate_limit();
    // The completed trace transfers to the diagnostic collector.
    anchors
        .saturating_mul(4 * size_of::<AnchorTrace>())
        .saturating_add(
            fragment_limit() * (3 * size_of::<WitnessTrace>() + 6 * size_of::<SpanTrace>() + 64)
                + 8 * size_of::<ComponentTrace>()
                + 4096,
        )
}
