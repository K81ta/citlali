//! Reserve the batch of physical observations separately from scratch used
//! to align one fragment. No allowance scales with the number of genomic
//! copies of a syncmer or the width of the unobserved insert.
use super::seeds::{Anchor, Partner, Seed};
use super::*;

pub(super) fn shared_paths() -> usize {
    pairs::shared_limit() * (2 * size_of::<AlignedSource>() + 8 * size_of::<AlignedInterval>())
}

impl Pipeline {
    pub(crate) fn workspace_bytes(
        mode: AnalysisMode,
        bases: usize,
        mates: usize,
        gap: u64,
        base_count: u64,
    ) -> (usize, usize, usize) {
        let paired = mates == 2;
        let arms = if mode == AnalysisMode::Meth { 4 } else { 2 };
        let n = bases.min(MAX_BASES);
        // At most one key in four consecutive positions, and a second
        // representation of a physical overlap may contribute its own keys.
        let spans = if paired { 3 } else { 1 };
        let keys = (bases / 4 + mates) * arms * spans;
        let slot = size_of::<Job>()
            + spans.next_power_of_two() * size_of::<Query>()
            + spans * 4 * size_of::<Prepared>()
            + bases * (size_of::<Raw>() + 2) * mates
            + keys.max(4).next_power_of_two() * size_of::<Seed>()
            + if paired {
                fragment::Joint::workspace_bytes(bases)
            } else {
                0
            };
        let resident = size_of::<Self>() + Corridor::workspace_bytes(paired.then_some(gap));
        let anchors = seeds::capacity() * (arms / 2);
        let sampled = seeds::samples().min((base_count as usize).saturating_mul(arms * spans));
        let scratch = (seeds::postings() + 2 * seeds::capacity() + sampled)
            .max((seeds::postings() + 2 * seeds::capacity()).next_power_of_two());
        // A proposal and its partner live together only during selection.
        // Keep room for the window deque or the rank order and seen mask.
        let discovery = scratch
            * (size_of::<Anchor>() + size_of::<Partner>() + 2 * size_of::<usize>())
            + 2 * anchors * size_of::<[usize; 4]>()
            + 2 * bases;
        let bands = align::bands();
        let projections = if mode == AnalysisMode::Meth {
            2 * anchors
        } else {
            anchors
        };
        let trace = bands
            * (2 * Corridor::trace_bytes(n)
                + size_of::<Hit>()
                + size_of::<super::super::verify::Evidence>());
        let plans = anchors
            * (size_of::<align::Trial>()
                + size_of::<Anchor>()
                + size_of::<Partner>()
                + 4 * size_of::<usize>());
        let regular = size_of::<Hypothesis>() * 2
            + size_of::<AlignedSource>()
            + 3 * size_of::<AlignedInterval>();
        let paths = projections * regular
            + 2 * bands * (regular + banded_sw::max_ops(n) * size_of::<AlignedInterval>());
        let resolve = residual::workspace_bytes(bands + scaled(16, 4), n) + trace + plans;
        // One in-place agreement mask and at most one final range per
        // observed column, even when every close rival changes the mask.
        let reporting = bases * (size_of::<bool>() + size_of::<Range<u64>>()) + paths;
        let extra = if paired {
            let materialize =
                shared_paths() + 2 * banded_sw::max_ops(n) * size_of::<AlignedInterval>();
            paths + materialize + Corridor::growth_bytes(gap)
        } else {
            0
        };
        let work =
            paths + extra + discovery.max(resolve).max(reporting) + diagnostics(bases, anchors);
        (slot, resident, work)
    }
}
#[cfg(not(feature = "diagnostics"))]
fn diagnostics(_: usize, _: usize) -> usize {
    0
}

#[cfg(feature = "diagnostics")]
fn diagnostics(bases: usize, anchors: usize) -> usize {
    use crate::diagnostics::{AnchorTrace, SpanTrace, WitnessTrace};
    if !crate::diagnostics::active() {
        return 0;
    }
    (bases + anchors) * 4 * size_of::<AnchorTrace>()
        + (anchors + align::bands().pow(2))
            * 8
            * (size_of::<WitnessTrace>() + 4 * size_of::<SpanTrace>())
}
