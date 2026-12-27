//! Project verified columns back onto the original raw reads.
use super::*;
use crate::fragment_record::{
    AlignedInterval, AlignedOp, AlignedSource, BaseAcceptance, CapturedFragmentRecord,
};
use crate::mapper::finalizer::{build_record_shell, chemistry_comparison};
use crate::mapper::mapq::{
    ComponentAssignment, ComponentAssignmentPiece, ComponentConfidence, FragmentConfidence,
    MapqEvidence,
};
use std::ops::Range;

impl Arm {
    fn reference(self) -> Range<u64> {
        let start = self.start + self.clips[0] as u64;
        start..start + self.aligned() as u64
    }
}

impl Hit {
    pub(in crate::mapper) fn capture(
        self,
        evidence: FragmentEvidenceView<'_, '_>,
    ) -> CapturedFragmentRecord {
        let Candidate {
            orientation,
            comparison,
            contig,
            arms: [left, right],
        } = self.best;
        let reverse = orientation == GenomicOrientation::Reverse;
        let [a, b] = self.blocks;
        // The left read starts at its retained 5' offset. The right read's
        // first reference column is the last retained raw base on that read.
        let length = evidence.physical_overlap().or_else(|| {
            let distance = right.start - left.start;
            (distance < left.len as u64).then(|| {
                let (l, r) = if reverse { (b, a) } else { (a, b) };
                l.start + distance as usize + r.end
            })
        });
        let resolved = length.map(|f| evidence.resolved_interpretation(f));
        let evidence = resolved
            .as_ref()
            .map_or(evidence, |i| FragmentEvidenceView::new(evidence.raw(), i));
        let mut record = build_record_shell(evidence);
        let chemistry = chemistry_comparison(comparison);
        let mut intervals = Vec::with_capacity(3);
        let mut pieces = Vec::with_capacity(2);
        if let Some(f) = length {
            let (span, start, clips) = if let Some(union) = self.union {
                let [lo, hi] = if reverse {
                    [left.clips[1], left.clips[0]]
                } else {
                    left.clips
                };
                (
                    union.start + lo..union.end - hi,
                    left.reference().start,
                    [0..f, 0..f],
                )
            } else {
                // Independently scored arms can clip inside the overlap.
                // A clipped observation must not return through its partner.
                let (l, r) = if reverse { (b, a) } else { (a, b) };
                let lraw = l.start + left.clips[0]..(l.end - left.clips[1]).min(f);
                let rraw = r.start + right.clips[1]..r.end - right.clips[0];
                let lo = lraw.start.min(f - rraw.end);
                let hi = lraw.end.max(f - rraw.start);
                let start = left.start + (lo - l.start) as u64;
                if reverse {
                    (f - hi..f - lo, start, [rraw, lraw])
                } else {
                    (lo..hi, start, [lraw, rraw])
                }
            };
            let raw = ReadRole::ALL.map(|role| {
                let mut range = evidence.observation_interval(role, span.clone(), f)?;
                let keep = &clips[role.index()];
                range.start = range.start.max(keep.start);
                range.end = range.end.min(keep.end);
                (!range.is_empty()).then_some(range)
            });
            let mut cuts = [
                span.start, span.end, span.start, span.end, span.start, span.end,
            ];
            if let Some(r) = &raw[0] {
                cuts[2..4].copy_from_slice(&[r.start, r.end]);
            }
            if let Some(r) = &raw[1] {
                cuts[4..].copy_from_slice(&[f - r.end, f - r.start]);
            }
            cuts.sort_unstable();
            if reverse {
                cuts.reverse();
            }
            for pair in cuts.windows(2) {
                if pair[0] == pair[1] {
                    continue;
                }
                let (p, offset) = if reverse {
                    (pair[0] - 1, span.end - pair[0])
                } else {
                    (pair[0], pair[0] - span.start)
                };
                let read_start = [0, 1].map(|i| {
                    let q = if i == 0 { p } else { f - 1 - p };
                    raw[i].as_ref()?.contains(&q).then_some(q as u32)
                });
                if read_start != [None; 2] {
                    intervals.push(AlignedInterval {
                        op: AlignedOp::Match { certain: true },
                        length: pair[0].abs_diff(pair[1]) as u32,
                        read_start,
                        reference_start: start + offset as u64,
                    });
                }
            }
            pieces.push(ComponentAssignmentPiece {
                reference_range: start..start + span.len() as u64,
                shared_reference_range: None,
                raw_intervals: raw,
            });
        } else {
            for block in self.blocks {
                let i = block.role.index();
                let rev = orientation.reverses(block.role);
                let arm = if rev { right } else { left };
                let [lo, hi] = if rev {
                    [arm.clips[1], arm.clips[0]]
                } else {
                    arm.clips
                };
                let raw = block.start + lo..block.end - hi;
                let mut read_start = [None; 2];
                read_start[i] = Some(if rev { raw.end - 1 } else { raw.start } as u32);
                intervals.push(AlignedInterval {
                    op: AlignedOp::Match { certain: true },
                    length: raw.len() as u32,
                    read_start,
                    reference_start: arm.reference().start,
                });
                let mut raw_intervals = [None, None];
                raw_intervals[i] = Some(raw);
                pieces.push(ComponentAssignmentPiece {
                    reference_range: arm.reference(),
                    shared_reference_range: None,
                    raw_intervals,
                });
            }
        }
        let atoms = intervals.iter().map(|i| u64::from(i.length)).sum();
        let score = i64::from(self.best.score()) * HALF_NAT;
        let ev = MapqEvidence::tier1(
            score,
            score - i64::from(self.margin) * HALF_NAT,
            atoms,
            self.rivals,
        );
        let component = ComponentConfidence {
            assignment: ComponentAssignment { chemistry, pieces },
            evidence: ev,
        };
        let confidence = FragmentConfidence {
            tied: self.margin == 0,
            search_limited: true,
            evidence: ev,
            reads: [Some(&record.r1), record.r2.as_ref()],
        };
        record.search_limited = true;
        record.equal_best_distinct_identity = self.margin == 0;
        record.mapq = confidence.mapq();
        let mut source = AlignedSource {
            contig_id: contig,
            orientation,
            chemistry,
            mapq: confidence.source_mapq(&component),
            tied: self.margin == 0,
            has_shared_coordinates: false,
            state_dependent: false,
            acceptance: confidence.acceptance(&component),
            intervals,
        };
        if self.shared_arms != [true; 2] && source.acceptance.is_some() {
            // A coordinate covered by both mates requires both observations
            // to stay fixed. Ordinary Tier 1 acceptance is always unrestricted
            // when present, and its duplicate-key evidence stays unchanged.
            let shared: Vec<_> = source
                .intervals
                .iter()
                .filter(|interval| {
                    ReadRole::ALL.into_iter().all(|role| {
                        interval.read_start[role.index()].is_none()
                            || self.shared_arms[usize::from(orientation.reverses(role))]
                    })
                })
                .map(|interval| interval.reference_start..interval.reference_end())
                .collect();
            #[cfg(feature = "diagnostics")]
            crate::diagnostics::trace_state_dependent(&source, &shared);
            source.state_dependent = shared.is_empty();
            source.acceptance = (!shared.is_empty()).then_some(BaseAcceptance::Shared(shared));
        }
        record.sources = vec![source];
        CapturedFragmentRecord::from_mapper(
            record,
            #[cfg(any(test, feature = "diagnostics"))]
            crate::mapper::finalizer::PlacementEvidence {
                fragment: Some(ev),
                sources: vec![component],
                transitions: vec![],
            },
        )
    }
}
