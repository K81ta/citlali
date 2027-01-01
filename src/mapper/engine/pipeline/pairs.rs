//! Compare actual fragment paths. For disjoint intervals a row and column
//! maximum preserve the closest competitor moving each observed span.
//! Overlaps have a joint edit cost and are explicitly aligned as one path.
use super::*;

pub(super) fn shared_limit() -> usize {
    scaled(128, 4)
}

/// Disjoint alternatives refer to their measured spans. A complex
/// traceback partnered with many copies is stored once. Only one
/// complete competitor at a time needs a materialized interval list.
pub(super) struct Product {
    left: Vec<Hypothesis>,
    right: Vec<Hypothesis>,
    rows: Vec<(i32, usize, usize, bool)>,
}
impl Product {
    fn path(left: &Hypothesis, right: &Hypothesis, score: i32, same: bool) -> Hypothesis {
        let mut sources =
            Vec::with_capacity(left.sources.len() + right.sources.len() - usize::from(same));
        if same {
            let (a, prefix) = left.sources.split_last().unwrap();
            let (b, suffix) = right.sources.split_first().unwrap();
            sources.extend_from_slice(prefix);
            let (first, last) = if a.orientation == GenomicOrientation::Forward {
                (a, b)
            } else {
                (b, a)
            };
            let mut intervals = Vec::with_capacity(first.intervals.len() + last.intervals.len());
            intervals.extend_from_slice(&first.intervals);
            intervals.extend_from_slice(&last.intervals);
            sources.push(emit::source(a.contig_id, source_arm(a), intervals));
            sources.extend_from_slice(suffix);
        } else {
            sources.extend_from_slice(&left.sources);
            sources.extend_from_slice(&right.sources);
        }
        Hypothesis::new(score, sources)
    }
    pub(super) fn rivals(&self) -> impl Iterator<Item = Hypothesis> + '_ {
        self.rows
            .iter()
            .map(|&(score, i, j, same)| Self::path(&self.left[i], &self.right[j], score, same))
    }
}

// A mask changes contributors only at the two boundaries of each raw
// range. Emit the same maximal runs as a column walk, including guards
// and gaps between retained runs. Their allocation also prices shared paths.
fn mask_matches(s: &mut AlignedSource, mask: crate::fragment::FragmentEndMask) -> Option<bool> {
    let mut kept: Vec<AlignedInterval> = Vec::new();
    let mut shared = false;
    for i in &s.intervals {
        if !i.is_match() {
            return None;
        }
        let [a, b] = ReadRole::ALL.map(|role| {
            let reverse = s.orientation.reverses(role);
            let Some(raw) = i.read_range(role, reverse) else {
                return 0..0;
            };
            let allowed = mask.range(role);
            let lo = allowed.start.clamp(raw.start, raw.end);
            let hi = allowed.end.clamp(raw.start, raw.end);
            if reverse {
                (raw.end - hi) as u32..(raw.end - lo) as u32
            } else {
                (lo - raw.start) as u32..(hi - raw.start) as u32
            }
        });
        let mut cuts = [a.start, a.end, b.start, b.end];
        cuts.sort_unstable();
        for pair in cuts.windows(2) {
            let (k, end) = (pair[0], pair[1]);
            if k == end || (!a.contains(&k) && !b.contains(&k)) {
                continue;
            }
            let [x, y] = emit::raw_at(s, i, k);
            let raw = [x.filter(|_| a.contains(&k)), y.filter(|_| b.contains(&k))];
            shared |= raw.iter().all(Option::is_some);
            let pos = i.reference_start + u64::from(k);
            if let Some(prev) = kept.last_mut()
                && prev.reference_end() == pos
                && prev.op == i.op
                && prev.read_start.map(|x| x.is_some()) == raw.map(|x| x.is_some())
            {
                prev.length += end - k;
            } else {
                kept.push(AlignedInterval {
                    op: i.op,
                    length: end - k,
                    reference_start: pos,
                    read_start: raw,
                });
            }
        }
    }
    if kept.is_empty() {
        return None;
    }
    s.intervals = kept;
    Some(shared)
}

impl Job<'_> {
    pub(super) fn merge(
        &self,
        left: &Hypothesis,
        right: &Hypothesis,
    ) -> Option<(FragmentInterpretation, Vec<AlignedSource>)> {
        let (length, mut sources) = overlap::merge(left, right)?;
        if self
            .span_interpretation()
            .length()
            .is_some_and(|n| n != length)
        {
            return None;
        }
        let inferred = self
            .span_interpretation()
            .with_reference_length(length)
            .resolve_ends(self.raw);
        let mask = FragmentEvidenceView::new(self.raw, &inferred).mapping_mask();
        // A split seen by just one end must lie outside the other
        // end's available observations, even before alignment clips.
        if (left.sources.len() > 1) != (right.sources.len() > 1) {
            let role = if left.sources.len() > 1 {
                ReadRole::R2
            } else {
                ReadRole::R1
            };
            let other = if role == ReadRole::R2 { right } else { left };
            let end = other.sources[0]
                .read_ranges(role)
                .map(|(_, r)| r.end)
                .max()?;
            if end != mask.range(role).end {
                return None;
            }
        }
        // Reference agreement can establish a fragment end that was
        // unknown when the seeds were taken. Apply that mask before
        // scoring any copy of this alignment.
        if ReadRole::ALL.iter().any(|&role| {
            let allowed = mask.range(role);
            sources.iter().any(|s| {
                s.read_ranges(role)
                    .any(|(_, r)| r.start < allowed.start || r.end > allowed.end)
            })
        }) {
            let mut shared = false;
            for s in &mut sources {
                shared |= mask_matches(s, mask)?;
            }
            if !shared {
                return None;
            }
        }
        Some((inferred, sources))
    }

    pub(super) fn combine(
        &self,
        ctx: MapperRunContext<'_>,
        gap: u64,
        spans: [Choices; 2],
    ) -> Choices {
        let [mut left, mut right] = spans;
        let mut result = Choices {
            limited: self.limited || left.limited || right.limited,
            ..Choices::default()
        };
        if left.hits.is_empty() || right.hits.is_empty() {
            result.hits = if left.hits.is_empty() {
                right.hits
            } else {
                left.hits
            };
            return result;
        }
        let discordant = -residual::separated_cost(ctx.reference.base_count(), gap);
        // complete ranks each span in descending score order. Within each
        // agreement class the first eligible partner is the maximum, including
        // the original first-on-ties rule. Emit the union in (i, j) order.
        debug_assert!([&left, &right]
            .iter()
            .all(|s| s.hits.is_sorted_by_key(|h| Reverse(h.score))));
        let mut cols = vec![[false; 2]; right.hits.len()];
        let mut rows = Vec::new();
        let limit = shared_limit();
        let mut attempts = 0;
        let mut bytes = super::capacity::shared_paths();
        for (i, l) in left.hits.iter().enumerate() {
            let mut row = [false; 2];
            let a = l.sources.last().unwrap();
            for (j, r) in right.hits.iter().enumerate() {
                let b = &r.sources[0];
                // Source orientation can change at a junction. Conversion
                // on the fragment axis must agree across that junction.
                if source_arm(a).original_conversion() != source_arm(b).original_conversion() {
                    continue;
                }
                let concordant = agreement(a, b, gap);
                let mut merged = false;
                if overlap::possible(l, r) {
                    if attempts == limit || bytes == 0 {
                        result.limited = true;
                        // Do not fabricate a discordance for a shared
                        // path whose joint edit cost was never examined.
                        if !concordant {
                            continue;
                        }
                    } else {
                        attempts += 1;
                        if let Some((geometry, sources)) = self.merge(l, r) {
                            let evidence = FragmentEvidenceView::new(self.raw, &geometry);
                            let path =
                                Hypothesis::new(fragment::score(ctx, evidence, &sources), sources);
                            bytes = bytes.saturating_sub(path.path_bytes());
                            result.hits.push(path);
                            merged = true;
                        }
                    }
                }
                if merged && !concordant {
                    continue;
                }
                let k = usize::from(concordant);
                if !row[k] || !cols[j][k] {
                    row[k] = true;
                    cols[j][k] = true;
                    rows.push((
                        fragment::disjoint(l.score, r.score, concordant, discordant),
                        i,
                        j,
                        concordant,
                    ));
                }
            }
        }
        if let Some(max) = rows.iter().map(|x| x.0).max() {
            // The leading sum must also compete with the independently
            // measured overlaps and orphans. Materialize ties for their
            // canonical order, keeping every other plan for emission.
            let (winner, path) = rows
                .iter()
                .enumerate()
                .filter(|(_, row)| row.0 == max)
                .map(|(k, &(score, i, j, same))| {
                    (k, Product::path(&left.hits[i], &right.hits[j], score, same))
                })
                .min_by(|(_, a), (_, b)| emit::compare(ctx.reference, a, b))
                .unwrap();
            rows.swap_remove(winner);
            result.hits.push(path);
            if !rows.is_empty() {
                result.product.push(Product {
                    left: left.hits.clone(),
                    right: right.hits.clone(),
                    rows,
                });
            }
        }
        // A missing observation span earns nothing. Keep the complete
        // measured set, including late rivals to an orphaned split.
        result.hits.append(&mut left.hits);
        result.hits.append(&mut right.hits);
        result.rank(ctx.reference);
        result
    }
}

impl Pipeline {
    /// A supported arm identifies a concrete window for a missing mate
    /// or for the inner remainder of a split. A window is visited once.
    pub(super) fn complete(
        &mut self,
        job: &Job<'_>,
        ctx: MapperRunContext<'_>,
        gap: u64,
        found: &mut [Choices; 2],
        outer: &[Vec<Diagonal<'_>>],
        events: &mut Events,
    ) {
        let [left, right] = found;
        // Both directions use the same initial evidence. No proposal
        // made inside a window can seed or suppress another window.
        let lengths = [left.hits.len(), right.hits.len()];
        let mut searched = [false; 2];
        for first in [true, false] {
            let (own, mate) = if first {
                (&mut *left, &*right)
            } else {
                (&mut *right, &*left)
            };
            let q = &job.separated()[usize::from(!first)];
            let initial = &mate.hits[..lengths[usize::from(first)]];
            if q.raw.len() > MAX_BASES || initial.is_empty() {
                continue;
            }
            let mut windows = Vec::new();
            for h in initial {
                let anchor = if first {
                    &h.sources[0]
                } else {
                    h.sources.last().unwrap()
                };
                let arm = source_arm(anchor);
                let (before, edge) = inward_edge(anchor, first);
                let key = (anchor.contig_id, arm, edge);
                if windows.contains(&key) {
                    continue;
                }
                let fits = |s: &AlignedSource| {
                    if first {
                        agreement(s, anchor, gap)
                    } else {
                        agreement(anchor, s, gap)
                    }
                };
                let connected = own.hits[..lengths[usize::from(!first)]].iter().any(|o| {
                    let inner = if first {
                        o.sources.last().unwrap()
                    } else {
                        &o.sources[0]
                    };
                    fits(inner)
                        || (if first {
                            overlap::possible(o, h) && job.merge(o, h).is_some()
                        } else {
                            overlap::possible(h, o) && job.merge(h, o).is_some()
                        })
                });
                if connected {
                    continue;
                }
                if windows.len() == scaled(2, 4) {
                    own.limited = true;
                    break;
                }
                windows.push(key);
                searched[usize::from(!first)] = true;
                events.corridor |= self.local_split(
                    q,
                    own,
                    ctx,
                    (first, &outer[usize::from(!first)]),
                    anchor,
                    gap,
                );
                let Some(query) = q.arms.iter().find(|p| p.arm == arm) else {
                    continue;
                };
                let c = &ctx.reference.contigs()[anchor.contig_id as usize];
                let pos =
                    c.base_offset + corridor_start((before, edge), q.raw.len(), c.base_length);
                let hits = self.corridor.rescue(
                    ctx.reference,
                    search_index(ctx, arm),
                    query,
                    pos,
                    gap,
                    Some(before),
                );
                for hit in hits {
                    let score = hit_score(query, hit);
                    if score < MIN_PLACEMENT_SCORE || score <= own.floor {
                        continue;
                    }
                    let Some(s) = q.hit_source(ctx.reference, arm, hit) else {
                        continue;
                    };
                    if !fits(&s) {
                        continue;
                    }
                    let before = own.hits.len();
                    own.offer(score, vec![s]);
                    if own.hits.len() > before {
                        events.corridor = true;
                        #[cfg(feature = "diagnostics")]
                        crate::diagnostics::rescued(
                            &own.hits[before].sources[0],
                            if first { ReadRole::R1 } else { ReadRole::R2 },
                        );
                    }
                }
                own.limited |= self.corridor.limited;
            }
        }
        // An existing path can gain score through absorb. Keep the original
        // prefixes intact until both directions have finished.
        for (span, changed) in found.iter_mut().zip(searched) {
            if changed {
                span.rank(ctx.reference);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment::FragmentEndMask;

    #[test]
    fn projected_mask_preserves_each_cycle_and_guard_in_both_directions() {
        for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
            let arm = Arm {
                orientation,
                chemistry: ChemistryComparison::Dna,
            };
            for shared_only in [true, false] {
                let raw = |k| {
                    let x = if orientation == GenomicOrientation::Forward {
                        k
                    } else {
                        7 - k
                    };
                    [
                        (shared_only || x < 6).then_some(x),
                        (shared_only || x >= 2).then_some(7 - x),
                    ]
                };
                let original = emit::source(
                    0,
                    arm,
                    [0, 2, 4, 6]
                        .map(|k| AlignedInterval {
                            op: AlignedOp::Match { certain: k < 4 },
                            length: 2,
                            reference_start: 100 + u64::from(k),
                            read_start: raw(k),
                        })
                        .to_vec(),
                );
                for a in 0..=8 {
                    for b in 0..=8 {
                        for end in 0..=8 {
                            let mask = FragmentEndMask::new([end, 8], [None; 2], [a, b], &[]);
                            let expected = (0..8)
                                .filter_map(|k| {
                                    let cycles = ReadRole::ALL.map(|role| {
                                        raw(k)[role.index()]
                                            .filter(|&x| mask.retains(role, u64::from(x)))
                                    });
                                    (cycles != [None, None]).then_some((
                                        100 + u64::from(k),
                                        k < 4,
                                        cycles,
                                    ))
                                })
                                .collect::<Vec<_>>();
                            let mut source = original.clone();
                            let shared = mask_matches(&mut source, mask);
                            if expected.is_empty() {
                                assert_eq!(shared, None);
                                continue;
                            }
                            assert_eq!(
                                shared,
                                Some(expected.iter().any(|x| x.2.iter().all(Option::is_some)))
                            );
                            let mut actual = Vec::new();
                            for run in &source.intervals {
                                for k in 0..run.length {
                                    actual.push((
                                        run.reference_start + u64::from(k),
                                        run.is_certain(),
                                        emit::raw_at(&source, run, k),
                                    ));
                                }
                            }
                            assert_eq!(actual, expected);
                        }
                    }
                }
            }
        }
    }
}
