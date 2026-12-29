//! Close only margins that can still change a decision.
use super::*;

impl Query {
    pub(super) fn physical_bound(&self, ctx: MapperRunContext<'_>, a: &Search) -> (i32, i32) {
        if let Some(pair) = a.physical.get() {
            return pair;
        }
        let mut scratch = [fragment::Column::default(); MAX_BASES];
        let p = self.profile(ctx, a.arm, &mut scratch);
        let pair = (p.baseline, p.loss(a.arm, &a.keys));
        a.physical.set(Some(pair));
        pair
    }

    pub(super) fn refine(
        &mut self,
        ctx: MapperRunContext<'_>,
        targets: [i32; 2],
        required: i32,
        budget: &mut usize,
        quota: &mut usize,
    ) -> SearchResult<bool> {
        let mut changed = false;
        let keyless = self.keyless_orientation();
        for i in 0..self.arms.len() {
            let a = &self.arms[i];
            if !a.decision.capped || a.decision.overflow {
                continue;
            }
            let mut scratch = [fragment::Column::default(); MAX_BASES];
            let joint = self.joint.is_some();
            let profile = if joint {
                Some(self.profile(ctx, a.arm, &mut scratch))
            } else if ctx.mode != AnalysisMode::Meth {
                Some(fragment::Profile::marginal(
                    &mut scratch,
                    self.phred.iter().map(|&q| COSTS[usize::from(q)]),
                    residual::global_split(ctx.mode, ctx.reference.base_count()),
                ))
            } else {
                None
            };
            let baseline = profile.as_ref().map_or(0, |p| p.baseline);
            let loss = if joint {
                a.physical
                    .get()
                    .map_or_else(|| profile.as_ref().unwrap().loss(a.arm, &a.keys), |x| x.1)
            } else {
                profile
                    .as_ref()
                    .map_or(a.decision.exhausted_cost, |p| p.loss(a.arm, &a.keys))
            };
            let a = &mut self.arms[i];
            if joint {
                a.physical.set(Some((baseline, loss)));
            } else {
                changed |= a.decision.exhausted_cost != loss;
                a.decision.exhausted_cost = loss;
            }
            if loss - baseline >= required || *budget == 0 || a.decision.repeat_count > *budget {
                continue;
            }
            a.price(ctx, true);
            let plan = a.select(
                if keyless { None } else { profile.as_ref() },
                targets,
                *budget,
            );
            if plan.selected == 0 {
                continue;
            }
            let query = prepare_query(a.arm, &self.bases, &self.phred, &COSTS);
            let floor = (2 * self.bases.len() as i32 - required - baseline - STABLE).max(24);
            let spent = a.consume(ctx, &self.bases, &query, &plan, floor, quota)?;
            *budget -= spent;
            if floor > 24 && spent != 0 {
                self.screened = self.screened.max(Some(floor - 1));
            }
            if let Some(p) = profile
                && a.decision.capped
            {
                let updated = p.loss(a.arm, &a.keys);
                if joint {
                    a.physical.set(Some((baseline, updated)));
                } else {
                    a.decision.exhausted_cost = updated;
                }
            }
            changed = true;
        }
        Ok(changed)
    }
}
impl Choices {
    // No new finalist or flank. Only the discovery ceiling changed.
    fn refresh(&mut self, q: &Query) {
        self.omitted = self.omitted.max(q.screened);
        self.unseen = self.omitted;
        self.copies = 0;
        for a in &q.arms {
            let d = a.decision;
            if d.capped {
                self.copies = self.copies.saturating_add(d.repeat_count);
            }
            if d.capped || d.overflow {
                self.unseen = self.unseen.max(Some(q.perfect() - d.exhausted_cost));
            }
        }
        self.one_edit = false;
        if self.hits.first().is_some_and(|h| h.score < q.perfect()) && q.keyless_orientation() {
            self.unseen = Some(q.perfect());
            self.certified = false;
        }
        if let (Some(best), Some(bound)) = (self.hits.first(), self.unseen.as_mut()) {
            if (self.hits.get(1).is_some_and(|h| h.score == *bound) && best.score - *bound <= 8)
                || q.arms
                    .iter()
                    .any(|s| s.decision.capped && s.decision.exhausted_cost <= 8)
            {
                self.one_edit = true;
                *bound = (*bound).max(best.score - MARGIN + 1);
            }
        }
    }
}
impl Pipeline {
    #[allow(clippy::too_many_arguments)]
    pub(super) fn refine_pair(
        &mut self,
        job: &mut Job<'_>,
        placements: &mut [Choices; 2],
        ctx: MapperRunContext<'_>,
        events: &mut Events,
        gap: u64,
        previous: Option<(&Job<'_>, &Choices)>,
        budget: &mut usize,
    ) -> SearchResult<()> {
        if placements.iter().all(|x| !x.hits.is_empty()) {
            let left = &placements[0].hits[0];
            let right = &placements[1].hits[0];
            let overlap = overlap::possible(left, right);
            let incumbent = left.score + right.score
                - if overlap || adjacent(left, right, gap) {
                    0
                } else {
                    residual::global_split(ctx.mode, ctx.reference.base_count())
                };
            let score = previous
                .and_then(|(_, p)| p.hits.first())
                .map_or(incumbent, |h| h.score.max(incumbent));
            let required = job.parts[0].perfect() + job.parts[1].perfect() - score + MARGIN;
            let deficits: [i32; 2] = std::array::from_fn(|m| {
                let c = &placements[m];
                job.parts[m].perfect() - c.hits[0].score.max(c.unseen.unwrap_or(i32::MIN))
            });
            let mut quota = 2 * arm_budget();
            for (m, (q, c)) in job.parts.iter_mut().zip(placements).enumerate() {
                if c.unseen.is_none_or(|u| u <= q.perfect() - required) {
                    continue;
                }
                let before = q.arms.iter().map(|s| s.candidates.len()).sum::<usize>();
                let target = (required - deficits[1 - m]).max(9);
                let changed = q.refine(ctx, [target; 2], required, budget, &mut quota)?;
                if changed {
                    if before == q.arms.iter().map(|s| s.candidates.len()).sum::<usize>() {
                        c.refresh(q);
                    } else {
                        *c = self.place(q, ctx, events)?;
                    }
                }
            }
        }
        Ok(())
    }
}

impl Job<'_> {
    // A placement certificate for a merged read only covers its insert.
    // A different nominated diagonal can put one end beside the other,
    // including the case where the merged placement contains an indel.
    // Check the two complete raw windows before reopening the full search.
    pub(super) fn alternate_insert(
        &self,
        open: FragmentInterpretation,
        choices: &Choices,
        ctx: MapperRunContext<'_>,
        gap: u64,
    ) -> bool {
        let [q] = self.parts.as_slice() else {
            return false;
        };
        let Some(best) = choices.hits.first() else {
            return false;
        };
        let [source] = best.sources.as_slice() else {
            return false;
        };
        if q.bases.len() > MAX_BASES || q.single_role {
            return false;
        }
        let arm = source_arm(source);
        let c = &ctx.reference.contigs()[source.contig_id as usize];
        let origin = c.base_offset;
        let first = origin + source.intervals[0].reference_start;
        let end = origin + source.intervals.last().unwrap().reference_end();
        let left = usize::from(arm.orientation == GenomicOrientation::Reverse);
        let mask = FragmentEvidenceView::new(self.raw, &open).mapping_mask();
        let lengths = ReadRole::ALL.map(|m| {
            let r = mask.range(m);
            r.end - r.start
        });
        let a = lengths[left];
        let b = lengths[1 - left];
        let n = q.bases.len() as u64;
        if a.max(b) > n || a + b <= n || end - first < a.max(b) {
            return false;
        }
        // A gapped path can shift all the projected starts of a flank.
        // If it costs as much as an independent origin, let both ends
        // nominate their own diagonals before settling the geometry.
        if source.intervals.iter().any(|i| !i.is_match())
            && 2 * (a + b) as i32 - best.score
                >= residual::global_split(ctx.mode, ctx.reference.base_count())
        {
            return true;
        }
        let probes = std::cell::OnceCell::new();
        let verify = |x: u64, y: u64| {
            let prepared = probes.get_or_init(|| {
                let other = Job::new(self.raw, open);
                let parts = &other.parts;
                if parts.len() != 2
                    || parts[left].bases.len() as u64 != a
                    || parts[1 - left].bases.len() as u64 != b
                {
                    return None;
                }
                let reads = [parts[left].prepare(arm), parts[1 - left].prepare(arm)];
                Some((other, reads))
            });
            let Some((other, reads)) = prepared else {
                return false;
            };
            let mut limit = (2 * (a + b) as i32 - best.score + MARGIN - 1).max(0);
            let shared = x + a > y;
            for (q, start) in reads.iter().zip([x, y]) {
                let neutral = ctx.mode == AnalysisMode::Meth;
                let Outcome::Complete(ev) = q.verify(
                    ctx.reference,
                    start as i64,
                    if neutral { u32::MAX } else { limit as u32 },
                ) else {
                    return false;
                };
                let cost = if neutral {
                    2 * q.bases().len() as i32
                        - residual::neutral_score(q, start as i64, &ev, ctx.reference)
                } else {
                    ev.cost as i32
                };
                // Disjoint losses add. For an overlap a shared edit may
                // refund either marginal cost. Keep both separate ceilings.
                if cost > limit {
                    return false;
                }
                if !shared {
                    limit -= cost;
                }
            }
            if !shared {
                return true;
            }
            let hit = |m: usize, pos| {
                let part = &other.parts[m];
                let source = part.source(ctx.reference, arm, pos, 0..part.raw.len(), &[])?;
                Some(Hypothesis {
                    score: 0,
                    sources: vec![source],
                    unseen: None,
                    split_bounds: vec![],
                })
            };
            let (Some(first), Some(second)) = (hit(0, [x, y][left]), hit(1, [y, x][left])) else {
                return false;
            };
            let Some((_, sources)) = overlap::merge(&first, &second) else {
                return false;
            };
            let evidence = FragmentEvidenceView::new(self.raw, &open);
            fragment::score(ctx, evidence, &sources) > best.score - MARGIN
        };
        for s in &q.arms {
            if s.arm.orientation != arm.orientation {
                continue;
            }
            for hit in &s.candidates {
                let Ok(p) = u64::try_from(hit.projected_start) else {
                    continue;
                };
                if p < origin || p + n > origin + c.base_length {
                    continue;
                }
                let y = p + n - b;
                if (p + n < end && (end - p).saturating_sub(a + b) <= gap && verify(p, end - b))
                    || (p > first
                        && (p + n - first).saturating_sub(a + b) <= gap
                        && verify(first, y))
                {
                    return true;
                }
            }
        }
        false
    }
}
