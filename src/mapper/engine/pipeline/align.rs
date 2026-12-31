//! Verify the fragment proposals, sharing each observed diagonal between
//! all its partners. No endpoint ranking is truncated before pricing the
//! fragment. The bounded affine work list is also shared by both spans.
use super::super::verify::{FlankProfile, NeutralProfile};
use super::*;

pub(super) fn bands() -> usize {
    scaled(16, 4)
}

#[derive(Clone, Copy)]
pub(super) struct Trial {
    anchor: usize,
    read: usize,
    score: i32,
    flank: [u32; 2],
    potential: i32,
}

impl Query {
    fn project(
        &self,
        ctx: MapperRunContext<'_>,
        evidence: Option<FragmentEvidenceView<'_, '_>>,
        arm: Arm,
        start: i64,
        score: i32,
        found: &mut Choices,
    ) {
        if score < 24 {
            return;
        }
        if let Some(source) = self.source(ctx.reference, arm, start as u64, 0..self.raw.len(), &[])
        {
            let physical = if let (Some(joint), Some(e)) = (&self.joint, evidence) {
                if joint.canonical() && joint.clip_fee(e.mapping_mask()) == 0 {
                    joint.perfect()
                        - joint
                            .projection_loss(ctx, arm, start as u64, [self.perfect() - score, 0])
                            .into_iter()
                            .sum::<i32>()
                } else {
                    fragment::score(ctx, e, std::slice::from_ref(&source))
                }
            } else {
                score
            };
            found.offer(physical, vec![source]);
        }
    }

    fn measure_long(&self, ctx: MapperRunContext<'_>, arm: Arm, start: i64) -> Option<i32> {
        let mut total = 0;
        for (offset, tile) in self.tiles(arm) {
            let pos = start.checked_add(offset as i64)?;
            let ev = tile.verify(ctx.reference, pos)?;
            total += if ctx.mode == AnalysisMode::Meth {
                residual::neutral_score(&tile, pos, &ev, ctx.reference)
            } else {
                2 * tile.bases().len() as i32 - ev.cost as i32
            };
        }
        Some(total)
    }
}

impl Job<'_> {
    fn evidence(&self, m: usize) -> Option<FragmentEvidenceView<'_, '_>> {
        self.parts[m].joint.as_ref().map(|_| {
            FragmentEvidenceView::new(self.raw, self.open.as_ref().unwrap_or(&self.interpretation))
        })
    }

    /// The cheap projection used to rank a dense posting set and the
    /// measured diagonals used for affine scheduling share the same
    /// comparison, physical rewards and half-read scores.
    fn scan(
        &self,
        ctx: MapperRunContext<'_>,
        anchors: &[seeds::Anchor],
        mut visit: impl FnMut(Trial, i32),
    ) {
        let mut cursor = crate::search::ContigCursor::new(ctx.reference);
        for (m, q) in self.parts.iter().enumerate() {
            let n = q.raw.len();
            let neutral = ctx.mode == AnalysisMode::Meth;
            if n > MAX_BASES {
                for (id, a) in anchors.iter().enumerate().filter(|(_, a)| a.part == m) {
                    let score = q.measure_long(ctx, a.arm, a.start).unwrap_or(i32::MIN);
                    let other = if neutral {
                        q.measure_long(
                            ctx,
                            Arm {
                                chemistry: opposite(a.arm.chemistry),
                                ..a.arm
                            },
                            a.start,
                        )
                        .unwrap_or(i32::MIN)
                    } else {
                        i32::MIN
                    };
                    visit(
                        Trial {
                            anchor: id,
                            read: 0,
                            score,
                            flank: [u32::MAX; 2],
                            potential: score.max(0),
                        },
                        other,
                    );
                }
                continue;
            }
            for (idx, read) in q.arms.iter().enumerate() {
                let mut profile = std::cell::OnceCell::new();
                let flank = FlankProfile::new(read);
                let arm = read.arm;
                let reverse = arm.orientation == GenomicOrientation::Reverse;
                let mut rewards = [2 * (n / 2) as i32, 2 * n.div_ceil(2) as i32];
                if q.joint.is_some() {
                    for (i, raw) in q.raw.iter().enumerate() {
                        if raw.iter().all(Option::is_some) {
                            let offset = if reverse { n - 1 - i } else { i };
                            rewards[usize::from(offset >= n / 2)] += 2;
                        }
                    }
                }
                for (id, a) in anchors
                    .iter()
                    .enumerate()
                    .filter(|(_, a)| a.part == m && a.arm == arm)
                {
                    // Overlap the two ends of a future reference window
                    // with scoring this one. An out-of-bounds hint is a no-op.
                    if let Some(next) = anchors.get(id + 8)
                        && let Ok(x) = u64::try_from(next.start)
                    {
                        ctx.reference.prefetch(x);
                        ctx.reference.prefetch(x + n as u64 - 1);
                    }
                    let start = a.start;
                    let ranked = if neutral {
                        profile.get_or_init(|| NeutralProfile::new(read, ctx.reference));
                        profile.get_mut().unwrap().rank(start).or_else(|| {
                            let ev = read.verify(ctx.reference, start)?;
                            let other = q
                                .arms
                                .iter()
                                .find(|r| r.arm.orientation == arm.orientation && r.arm != arm)
                                .unwrap();
                            let o = other.verify(ctx.reference, start)?;
                            let mut ev = ev;
                            residual::neutralize(read, start, &mut ev, ctx.reference);
                            let left = ev.prefix_cost(read, n / 2);
                            Some((
                                [
                                    q.perfect() - ev.cost as i32,
                                    residual::neutral_score(other, start, &o, ctx.reference),
                                ],
                                [left, ev.cost - left],
                            ))
                        })
                    } else {
                        flank
                            .score(ctx.reference, &mut cursor, start)
                            .map(|f| ([q.perfect() - (f[0] + f[1]) as i32, i32::MIN], f))
                    };
                    let ([score, other], costs) = ranked.unwrap_or_else(|| {
                        let c = &ctx.reference.contigs()[a.contig];
                        let mut ev = read.partial(
                            ctx.reference,
                            start,
                            c.base_offset..c.base_offset + c.base_length,
                        );
                        if neutral {
                            residual::neutralize(read, start, &mut ev, ctx.reference);
                        }
                        let left = ev.prefix_cost(read, n / 2);
                        ([i32::MIN; 2], [left, ev.cost - left])
                    });
                    let mut costs = costs.map(|v| v as i32);
                    if let Some(j) = &q.joint
                        && j.canonical()
                        && score != i32::MIN
                    {
                        costs = j.projection_loss(ctx, arm, start as u64, costs);
                    }
                    let [left, right] = [rewards[0] - costs[0], rewards[1] - costs[1]];
                    let potential = left.max(0) + right.max(0);
                    if reverse {
                        costs.reverse();
                    }
                    visit(
                        Trial {
                            anchor: id,
                            read: idx,
                            score,
                            flank: costs.map(|v| v.max(0) as u32),
                            potential,
                        },
                        other,
                    );
                }
            }
        }
    }

    pub(super) fn rank_dense(&self, ctx: MapperRunContext<'_>, votes: &mut [seeds::Anchor]) {
        let mut scores = vec![0; votes.len()];
        self.scan(ctx, votes, |t, _| scores[t.anchor] = t.potential as u32);
        for (a, score) in votes.iter_mut().zip(scores) {
            a.support = score;
        }
    }
    fn diagonals(&self, ctx: MapperRunContext<'_>, found: &mut [Choices; 3]) -> Vec<Trial> {
        let mut trials = Vec::with_capacity(self.anchors.len());
        self.scan(ctx, &self.anchors, |t, other| {
            let a = self.anchors[t.anchor];
            let q = &self.parts[a.part];
            let evidence = self.evidence(a.part);
            q.project(ctx, evidence, a.arm, a.start, t.score, &mut found[a.part]);
            if ctx.mode == AnalysisMode::Meth {
                q.project(
                    ctx,
                    evidence,
                    Arm {
                        chemistry: opposite(a.arm.chemistry),
                        ..a.arm
                    },
                    a.start,
                    other,
                    &mut found[a.part],
                );
            }
            trials.push(t);
        });
        trials
    }

    fn schedule(
        &self,
        ctx: MapperRunContext<'_>,
        trials: &[Trial],
        gap: u64,
        found: &mut [Choices; 3],
    ) -> Vec<usize> {
        // Re-evaluate the partner after measuring every candidate
        // diagonal. Seed support alone need not predict its best partner.
        let mut partners = vec![seeds::Partner::default(); trials.len()];
        let mut top = found
            .iter()
            .flat_map(|c| &c.hits)
            .map(|h| h.score)
            .max()
            .unwrap_or(0);
        let potential = |i: usize| trials[i].potential;
        let spans = self.separated();
        if spans.len() == 2 {
            let offset = self.parts.len() - 2;
            let left = trials.partition_point(|t| self.anchors[t.anchor].part < offset);
            let right = trials.partition_point(|t| self.anchors[t.anchor].part <= offset);
            for i in left..right {
                let a = self.anchors[trials[i].anchor];
                let reverse = a.arm.orientation == GenomicOrientation::Reverse;
                let range = seeds::distance(spans, reverse, gap);
                for j in right..trials.len() {
                    let b = self.anchors[trials[j].anchor];
                    let delta = b.start - a.start;
                    if a.arm != b.arm || a.contig != b.contig || !range.contains(&delta) {
                        continue;
                    }
                    let inner = (if reverse { -delta } else { delta })
                        - spans[usize::from(reverse)].raw.len() as i64;
                    if (0..=gap as i64).contains(&inner)
                        && trials[i].score >= 24
                        && trials[j].score >= 24
                    {
                        top = top.max(trials[i].score + trials[j].score);
                    }
                    for (x, y) in [(i, j), (j, i)] {
                        let partner_key = |k: usize| {
                            let a = self.anchors[trials[k].anchor];
                            (potential(k), a.support, Reverse(a.location(ctx.reference)))
                        };
                        if partners[x]
                            .index
                            .is_none_or(|k| partner_key(y) > partner_key(k))
                        {
                            partners[x] = seeds::Partner {
                                index: Some(y),
                                value: potential(y) as u32,
                            };
                        }
                    }
                }
            }
        }
        self.consider_splits(ctx, &mut partners, |i| {
            (self.anchors[trials[i].anchor], potential(i) as u32)
        });
        let full = spans.iter().map(Query::perfect).sum::<i32>().max(
            self.parts
                .first()
                .and_then(|q| q.joint.as_ref())
                .map_or(0, fragment::Joint::perfect),
        );
        let target = full.saturating_sub(top) + crate::mapper::mapq::SATURATING_GAP;
        let profiles = [const { std::cell::OnceCell::new() }; 12];
        let mut work = Vec::with_capacity(trials.len());
        for (i, t) in trials.iter().enumerate() {
            let a = self.anchors[t.anchor];
            let q = &self.parts[a.part];
            if q.raw.len() > MAX_BASES || t.score == q.perfect() {
                continue;
            }
            let query = &q.arms[t.read];
            let loss = profiles[4 * a.part + t.read]
                .get_or_init(|| blocks::Blocks::new(query, ctx.mode))
                .loss(ctx.reference, a.start, target);
            // A block can exclude only a local continuous path. Do not
            // use this screen to discard supported breakpoint flanks.
            if q.joint.is_none()
                && loss >= target
                && target <= residual::global_split(ctx.mode, ctx.reference.base_count())
            {
                continue;
            }
            let score = potential(i) + partners[i].value as i32;
            work.push((i, score, loss));
        }
        let quality = |&(i, score, loss): &(usize, i32, i32)| {
            (
                Reverse(score),
                loss,
                Reverse(self.anchors[trials[i].anchor].support),
            )
        };
        let location = |i: usize| {
            let a = self.anchors[trials[i].anchor];
            (a.location(ctx.reference), a.part, i)
        };
        work.sort_unstable_by(|x, y| {
            quality(x)
                .cmp(&quality(y))
                .then_with(|| location(x.0).cmp(&location(y.0)))
        });
        if work.len() <= bands() {
            return work.into_iter().map(|w| w.0).collect();
        }
        found[0].limited = true;
        // Blend whole-fragment and directional flank nominations within
        // one budget. A long clean wing can nominate a real split even
        // when its complete diagonal is implausible.
        let mut selected = Vec::with_capacity(bands());
        let mut eligible = vec![false; trials.len()];
        for w in &work {
            eligible[w.0] = true;
        }
        let admit = |selected: &mut Vec<usize>, i: usize, limit: usize| {
            if selected.contains(&i) {
                return;
            }
            let partner = partners[i]
                .index
                .filter(|&j| eligible[j] && !selected.contains(&j));
            if selected.len() + 1 + usize::from(partner.is_some()) <= limit {
                selected.push(i);
                selected.extend(partner);
            }
        };
        for w in &work {
            admit(&mut selected, w.0, bands() / 2);
        }
        // The index in work already expresses the complete tie-break.
        // Rank the flanks without rebuilding the genomic order on each pass.
        let mut order = (0..work.len()).collect::<Vec<_>>();
        for side in [0, 1] {
            order.sort_unstable_by_key(|&rank| (trials[work[rank].0].flank[side], rank));
            for &rank in &order {
                admit(&mut selected, work[rank].0, bands() * (3 + side) / 4);
            }
        }
        for w in work {
            admit(&mut selected, w.0, bands());
        }
        selected
    }
}

impl Pipeline {
    pub(super) fn align(
        &mut self,
        job: &Job<'_>,
        ctx: MapperRunContext<'_>,
        gap: u64,
        events: &mut Events,
    ) -> [Choices; 3] {
        self.corridor.neutral = ctx.mode == AnalysisMode::Meth;
        let mut found = Default::default();
        let trials = job.diagonals(ctx, &mut found);
        let selected = job.schedule(ctx, &trials, gap, &mut found);
        let mut finalists: [Vec<Diagonal<'_>>; 3] = Default::default();
        let profiles = [const { std::cell::OnceCell::new() }; 12];
        for i in selected {
            let t = trials[i];
            let a = job.anchors[t.anchor];
            let m = a.part;
            let q = &job.parts[m];
            let query = &q.arms[t.read];
            let profile = profiles[4 * m + t.read].get_or_init(|| banded_sw::Profile::new(query));
            let h = self
                .corridor
                .align_in(ctx.reference, query, profile, a.start, a.contig);
            if let Some(hit) = &h {
                let other = banded_sw::alternate_start(
                    ctx.reference,
                    query,
                    hit,
                    profile,
                    &mut self.corridor.scratch,
                );
                for hit in std::iter::once(hit).chain(other.as_ref()) {
                    let (score, delta) = hit_scores(ctx, query, hit);
                    let Some(source) = q.hit_source(ctx.reference, a.arm, hit) else {
                        continue;
                    };
                    for flip in [false, true] {
                        if flip && ctx.mode != AnalysisMode::Meth {
                            continue;
                        }
                        let mut s = source.clone();
                        let mut actual = score;
                        if flip {
                            s.chemistry = opposite(a.arm.chemistry);
                            actual += delta;
                        }
                        if actual < 24 {
                            continue;
                        }
                        if let Some(e) = job.evidence(m) {
                            actual = fragment::score(ctx, e, std::slice::from_ref(&s));
                        }
                        found[m].offer(actual, vec![s]);
                    }
                }
            }
            let c = &ctx.reference.contigs()[a.contig];
            let ev = query.partial(
                ctx.reference,
                a.start,
                c.base_offset..c.base_offset + c.base_length,
            );
            finalists[m].push(Diagonal {
                query,
                projected_start: a.start,
                evidence: ev,
                local: false,
            });
        }
        for (m, q) in job.parts.iter().enumerate() {
            Self::resolve_into(q, ctx, job.evidence(m), &finalists[m], &mut found[m]);
            found[m].rank(ctx.reference);
        }
        if job.separated().len() == 2 {
            let offset = job.parts.len() - 2;
            self.complete(
                job,
                ctx,
                gap,
                (&mut found[offset..offset + 2]).try_into().unwrap(),
                &finalists[offset..],
                events,
            );
        }
        found
    }
    fn resolve_into(
        q: &Query,
        ctx: MapperRunContext<'_>,
        evidence: Option<FragmentEvidenceView<'_, '_>>,
        diags: &[Diagonal<'_>],
        result: &mut Choices,
    ) {
        let limited = residual::resolve(ctx.reference, ctx.mode, diags, |score, pieces| {
            let Some(sources) = pieces
                .iter()
                .map(|(arm, h)| q.hit_source(ctx.reference, *arm, h))
                .collect::<Option<Vec<_>>>()
            else {
                return;
            };
            if ctx.mode == AnalysisMode::Meth {
                let mut other = sources.clone();
                let mut flipped = score;
                for (s, (arm, h)) in other.iter_mut().zip(pieces) {
                    s.chemistry = opposite(s.chemistry);
                    let read = q.arms.iter().find(|d| d.arm == *arm).unwrap();
                    flipped += residual::opposite_delta(read, h, ctx.reference);
                }
                result.offer_path(ctx, evidence, flipped, other);
            }
            result.offer_path(ctx, evidence, score, sources);
        });
        result.limited |= limited;
    }

    /// An inner clip can be too short to own a syncmer. Vote with just
    /// that clip, then rescore its projection against the original query.
    pub(super) fn local_split(
        &mut self,
        q: &Query,
        found: &mut Choices,
        ctx: MapperRunContext<'_>,
        (first, outer): (bool, &[Diagonal<'_>]),
        anchor: &AlignedSource,
        gap: u64,
    ) -> bool {
        let role = if first { ReadRole::R1 } else { ReadRole::R2 };
        let n = q.raw.len();
        // A retained affine leader may span the entire read. A second
        // outer flank can still pair with a locally verified inner arm.
        let end = q.raw[if first { n - 1 } else { 0 }][role.index()].unwrap() as u64 + 1;
        let Some(extra) = found.hits.iter().find_map(|h| {
            let main = if first {
                h.sources.first()?
            } else {
                h.sources.last()?
            };
            let last = main.read_ranges(role).map(|(_, r)| r.end).max()?;
            let extra = end.saturating_sub(last) as usize;
            (extra >= residual::MIN_ARM && extra + residual::MIN_ARM <= n).then_some(extra)
        }) else {
            return false;
        };
        let r = if first { n - extra..n } else { 0..extra };
        let arm = source_arm(anchor);
        // The candidate here is only the clipped tail. Its projected
        // start at the gap limit differs from that of the whole read.
        let contig = &ctx.reference.contigs()[anchor.contig_id as usize];
        let pos = contig.base_offset
            + corridor_start(inward_edge(anchor, first), extra, contig.base_length);
        let sub = prepare_query(arm, &q.bases[r.clone()], &q.phred[r.clone()], &COSTS);
        let index = search_index(ctx, arm);
        let hits = self
            .corridor
            .rescue(ctx.reference, index, &sub, pos, gap, None);
        let prepare = |arm| q.arms.iter().find(|a| a.arm == arm);
        let Some(query) = prepare(arm) else {
            return false;
        };
        let mut diags = Vec::new();
        let offset = if arm.orientation == GenomicOrientation::Forward {
            r.start
        } else {
            n - r.end
        };
        for h in hits {
            let start = h.reference.start as i64 - h.read.start as i64 - offset as i64;
            if h.score >= 24 {
                diags.push(Diagonal {
                    query,
                    projected_start: start,
                    evidence: query.partial(
                        ctx.reference,
                        start,
                        contig.base_offset..contig.base_offset + contig.base_length,
                    ),
                    local: true,
                });
            }
        }
        found.limited |= self.corridor.limited;
        if diags.is_empty() {
            return false;
        }
        // Only new junctions with the already measured outer arms.
        diags.extend_from_slice(outer);
        let mut local = Choices::default();
        Self::resolve_into(q, ctx, None, &diags, &mut local);
        let mut rescued = false;
        found.limited |= local.limited;
        for h in local.hits {
            if h.sources.len() == 2 {
                found.offer(h.score, h.sources);
                rescued = true;
            }
        }
        rescued
    }
}
