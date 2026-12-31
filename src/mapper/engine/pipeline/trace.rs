//! Diagnostics reflect the nominations and paths actually examined.
use super::*;
use crate::diagnostics::{
    self as diag, AnchorOrigin, AnchorTrace, PlacementTrace, SpanTrace, WitnessTrace,
};
pub(super) struct TruthAnchor {
    pub(super) arm: Arm,
    pub(super) start: i64,
    pub(super) contig: u64,
    query: Range<usize>,
}

impl Query {
    // A truth block nominates a missing diagonal, never a score. Require the
    // same eight contiguous compatible bases as the diagnostic seed contract.
    pub(super) fn inject(
        &mut self,
        truth: &crate::diagnostics::TrueFragment,
        ctx: MapperRunContext<'_>,
    ) {
        let n = self.raw.len();
        for &policy in ctx.mode.comparisons() {
            for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
                if !ctx.mode.allows(policy, orientation) {
                    continue;
                }
                let arm = Arm {
                    orientation,
                    chemistry: crate::mapper::record::chemistry_comparison(policy),
                };
                let mut previous = None;
                let mut run = 0;
                for i in 0..n {
                    let reverse = orientation == GenomicOrientation::Reverse;
                    let j = if reverse { n - 1 - i } else { i };
                    let [r1, r2] = self.raw[j];
                    let first = r1.map(|x| x as usize);
                    let second = r2.and_then(|x| truth.length.checked_sub(x as usize + 1));
                    let physical = match (first, second) {
                        (Some(a), b) if r2.is_some() && b != Some(a) => None,
                        _ => first.or(second),
                    };
                    let here = physical.and_then(|x| truth.locate(x, orientation, policy));
                    let Some((id, pos)) = here else {
                        run = 0;
                        continue;
                    };
                    let base = if reverse {
                        crate::output::complement_base(self.bases[j])
                    } else {
                        self.bases[j]
                    };
                    let digit = arm.space().digit(base);
                    if digit.is_none()
                        || ctx
                            .reference
                            .base_by_internal_id(id, pos)
                            .ok()
                            .and_then(|b| arm.space().digit(b))
                            != digit
                    {
                        run = 0;
                        continue;
                    }
                    if previous != Some((id, pos)) {
                        run = 0;
                    }
                    previous = Some((id, pos + 1));
                    run += 1;
                    if run != 8 {
                        continue;
                    }
                    let start =
                        (ctx.reference.contigs()[id as usize].base_offset + pos) as i64 - i as i64;
                    if self
                        .injected
                        .iter()
                        .any(|a| a.arm == arm && a.start == start)
                    {
                        continue;
                    }
                    self.injected.push(TruthAnchor {
                        arm,
                        start,
                        contig: id,
                        query: i - 7..i + 1,
                    });
                }
            }
        }
    }
}

pub(super) fn anchors(job: &Job<'_>, reference: &CanonicalReference) {
    if !diag::active() {
        return;
    }
    let mut anchors = Vec::with_capacity(job.anchors.len());
    for a in &job.anchors {
        let part = &job.parts[a.part];
        let (origin, query) = if let Some([start, end]) = a.seed {
            (AnchorOrigin::Primary, start..end)
        } else {
            let injected = part
                .injected
                .iter()
                .find(|i| i.start == a.start && i.arm == a.arm && i.contig == a.contig as u64)
                .expect("an injected projection has a supporting truth interval");
            (AnchorOrigin::Injected, injected.query.clone())
        };
        let c = &reference.contigs()[a.contig];
        let start = (a.start + query.start as i64) as u64 - c.base_offset;
        let end = start + query.len() as u64;
        let raw = if a.arm.orientation == GenomicOrientation::Reverse {
            part.raw.len() - query.end..part.raw.len() - query.start
        } else {
            query
        };
        let reads = ReadRole::ALL.map(|r| {
            let mut cycles = part.raw[raw.clone()].iter().filter_map(|x| x[r.index()]);
            let first = u64::from(cycles.next()?);
            let last = cycles.next_back().map_or(first, u64::from);
            Some(first.min(last)..first.max(last) + 1)
        });
        anchors.push(AnchorTrace {
            origin,
            contig: diag::contig_name(a.contig as u64),
            support_reference_start: start,
            support_reference_end: end,
            reads,
            orientation: diag::strand(a.arm.orientation),
            comparison: diag::chemistry_name(a.arm.chemistry),
        });
    }
    let count = anchors.len();
    diag::anchors(anchors);
    let overlap = job
        .anchors
        .iter()
        .filter(|a| job.parts[a.part].joint.is_some())
        .count();
    diag::searched([count, overlap, usize::from(job.open.is_some()) + 1]);
}

/// Capture exactly the winner and the distinct competitors used for MAPQ.
/// Each reference run carries its own original cycles. An unobserved span
/// never appears as coverage, even when both ends belong to a single source.
pub(in crate::mapper::engine) fn placement<'a>(
    evidence: FragmentEvidenceView<'_, '_>,
    best: &'a Hypothesis,
    rivals: impl Iterator<Item = &'a Hypothesis>,
) {
    if !diag::active() {
        return;
    }
    let relation = |length| {
        if let Some(n) = length {
            format!("overlap:{n}")
        } else if evidence.raw().reads().len() == 1 {
            "single_end".into()
        } else {
            "separated".into()
        }
    };
    let mut witnesses = std::iter::once(best)
        .chain(rivals)
        .map(|h| WitnessTrace {
            score: crate::mapper::mapq::fixed_score(h.score),
            relation: relation(h.overlap_length()),
            components: h
                .sources
                .iter()
                .flat_map(|s| {
                    s.intervals
                        .iter()
                        .filter(|i| i.is_match())
                        .map(move |i| SpanTrace::new(s, i))
                })
                .collect(),
        })
        .collect::<Vec<_>>();
    // Keep the selected representative first on a tie.
    witnesses[1..].sort_unstable_by_key(|h| Reverse(h.score));
    diag::placement(|| PlacementTrace {
        selected_relation: Some(relation(
            best.overlap_length().or(evidence.physical_overlap()),
        )),
        witnesses,
        ..Default::default()
    });
}
