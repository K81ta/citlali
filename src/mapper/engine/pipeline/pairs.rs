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
        let mut sources = left.sources.clone();
        let mut tail = right.sources.iter().cloned();
        if same {
            let last = sources.last_mut().unwrap();
            let next = tail.next().unwrap();
            if last.orientation == GenomicOrientation::Forward {
                last.intervals.extend(next.intervals);
            } else {
                last.intervals.splice(0..0, next.intervals);
            }
        }
        sources.extend(tail);
        Hypothesis::new(score, sources)
    }
    pub(super) fn rivals(&self) -> impl Iterator<Item = Hypothesis> + '_ {
        self.rows
            .iter()
            .map(|&(score, i, j, same)| Self::path(&self.left[i], &self.right[j], score, same))
    }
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
        // unknown when the seeds were taken. Project each raw cycle
        // through that mask before scoring *any* copy of this alignment.
        if ReadRole::ALL.iter().any(|&role| {
            let allowed = mask.range(role);
            sources.iter().any(|s| {
                s.read_ranges(role)
                    .any(|(_, r)| r.start < allowed.start || r.end > allowed.end)
            })
        }) {
            for s in &mut sources {
                if !s.intervals.iter().all(AlignedInterval::is_match) {
                    return None;
                }
                let mut kept: Vec<AlignedInterval> = Vec::new();
                for i in &s.intervals {
                    for k in 0..i.length {
                        let mut raw = emit::raw_at(s, i, k);
                        for role in ReadRole::ALL {
                            raw[role.index()] =
                                raw[role.index()].filter(|&x| mask.retains(role, u64::from(x)));
                        }
                        if raw == [None, None] {
                            continue;
                        }
                        let pos = i.reference_start + u64::from(k);
                        if let Some(prev) = kept.last_mut()
                            && prev.reference_end() == pos
                            && prev.op == i.op
                            && prev.read_start.map(|x| x.is_some()) == raw.map(|x| x.is_some())
                        {
                            prev.length += 1;
                        } else {
                            kept.push(AlignedInterval {
                                op: i.op,
                                length: 1,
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
            }
            if !sources
                .iter()
                .flat_map(|s| &s.intervals)
                .any(|i| i.read_start.iter().all(Option::is_some))
            {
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
        let discordant = -residual::global_split(ctx.mode, ctx.reference.base_count());
        let empty = [None::<(usize, usize, usize)>; 2];
        let mut rows = vec![empty; left.hits.len()];
        let mut cols = vec![empty; right.hits.len()];
        let mut attempts = 0;
        let mut bytes = super::capacity::shared_paths();
        for (i, l) in left.hits.iter().enumerate() {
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
                    if attempts == shared_limit() || bytes == 0 {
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
                // Keep both maximizing witnesses for each observed span.
                // Any omitted sum is dominated by representatives retaining
                // the exact raw tuples both on its left and on its right.
                if rows[i][k].is_none_or(|(_, old, _)| r.score > right.hits[old].score) {
                    rows[i][k] = Some((i, j, k));
                }
                if cols[j][k].is_none_or(|(old, _, _)| l.score > left.hits[old].score) {
                    cols[j][k] = Some((i, j, k));
                }
            }
        }
        let mut pairs = rows
            .into_iter()
            .chain(cols)
            .flatten()
            .flatten()
            .collect::<Vec<_>>();
        pairs.sort_unstable();
        pairs.dedup();
        if !pairs.is_empty() {
            let mut rows = pairs
                .into_iter()
                .map(|(i, j, k)| {
                    let same = k == 1;
                    (
                        fragment::disjoint(
                            left.hits[i].score,
                            right.hits[j].score,
                            same,
                            discordant,
                        ),
                        i,
                        j,
                        same,
                    )
                })
                .collect::<Vec<_>>();
            // The leading sum must also compete with the independently
            // measured overlaps and orphans. Materialize ties for their
            // canonical order, keeping every other plan for emission.
            let max = rows.iter().map(|x| x.0).max().unwrap();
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
        for first in [true, false] {
            let (own, mate) = if first {
                (&mut *left, &*right)
            } else {
                (&mut *right, &*left)
            };
            let q = &job.separated()[usize::from(!first)];
            if q.raw.len() > MAX_BASES || mate.hits.is_empty() {
                continue;
            }
            let mut windows = Vec::new();
            for h in &mate.hits[..lengths[usize::from(first)]] {
                let anchor = if first {
                    &h.sources[0]
                } else {
                    h.sources.last().unwrap()
                };
                let arm = source_arm(anchor);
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
                let (before, edge) = inward_edge(anchor, first);
                let key = (anchor.contig_id, arm, edge);
                if windows.contains(&key) {
                    continue;
                }
                if windows.len() == scaled(2, 4) {
                    own.limited = true;
                    break;
                }
                windows.push(key);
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
                    let Some(s) = q.hit_source(ctx.reference, arm, hit) else {
                        continue;
                    };
                    if !fits(&s) {
                        continue;
                    }
                    if score >= MIN_PLACEMENT_SCORE {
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
                }
                own.limited |= self.corridor.limited;
            }
        }
        left.rank(ctx.reference);
        right.rank(ctx.reference);
    }
}
