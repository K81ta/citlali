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
    flank: [i32; 2],
    potential: i32,
}

fn directional(mode: AnalysisMode) -> bool {
    matches!(mode, AnalysisMode::MethDirectional | AnalysisMode::MethPbat)
}

impl Trial {
    fn diagonal<'a>(
        self,
        job: &'a Job<'_>,
        ctx: MapperRunContext<'_>,
        a: seeds::Anchor,
    ) -> Diagonal<'a> {
        let query = &job.parts[a.part].arms[self.read];
        let c = &ctx.reference.contigs()[a.contig];
        let bounds = c.base_offset..c.base_offset + c.base_length;
        // An overhanging projection has no packed comparison.
        let evidence = query
            .verify(ctx.reference, a.start)
            .filter(|_| bounds.contains(&(a.start as u64)))
            .unwrap_or_else(|| query.partial(ctx.reference, a.start, bounds));
        Diagonal {
            query,
            projected_start: a.start,
            evidence,
            local: false,
        }
    }
}

impl Query {
    /// The second observation of a column doubles its reward only when
    /// the whole fragment is scored.
    fn repeated(&self) -> i32 {
        self.joint
            .as_ref()
            .map_or(0, |j| j.perfect() - self.perfect())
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
    /// The cheap projection used to rank a dense posting set and the
    /// measured diagonals used for affine scheduling share the same
    /// comparison, physical rewards and half-read scores.
    fn scan(
        &self,
        ctx: MapperRunContext<'_>,
        anchors: &[seeds::Anchor],
        mut visit: impl FnMut(Trial),
    ) {
        let mut cursor = crate::search::ContigCursor::new(ctx.reference);
        for (m, q) in self.parts.iter().enumerate() {
            let n = q.raw.len();
            let neutral = ctx.mode == AnalysisMode::Meth;
            if n > MAX_BASES {
                for (id, a) in anchors.iter().enumerate().filter(|(_, a)| a.part == m) {
                    let score = q.measure_long(ctx, a.arm, a.start).unwrap_or(i32::MIN);
                    visit(Trial {
                        anchor: id,
                        read: 0,
                        score,
                        flank: [i32::MAX; 2],
                        potential: score.max(0),
                    });
                }
                continue;
            }
            for (idx, read) in q.arms.iter().enumerate() {
                let mut matching = anchors
                    .iter()
                    .enumerate()
                    .filter(|(_, a)| a.part == m && a.arm == read.arm)
                    .peekable();
                if matching.peek().is_none() {
                    continue;
                }
                let mut profile = neutral.then(|| NeutralProfile::new(read, ctx.reference));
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
                for (id, a) in matching {
                    // Overlap the two ends of a future reference window
                    // with scoring this one. An out-of-bounds hint is a no-op.
                    if let Some(next) = anchors.get(id + 8)
                        && let Ok(x) = u64::try_from(next.start)
                    {
                        ctx.reference.prefetch(x);
                        ctx.reference.prefetch(x + n as u64 / 2);
                        ctx.reference.prefetch(x + n as u64 - 1);
                    }
                    let start = a.start;
                    let ranked = if let Some(profile) = &mut profile {
                        profile.rank(start).or_else(|| {
                            let mut ev = read.verify(ctx.reference, start)?;
                            residual::neutralize(read, start, &mut ev, ctx.reference);
                            let left = ev.prefix_cost(read, n / 2);
                            Some((q.perfect() - ev.cost as i32, [left, ev.cost - left]))
                        })
                    } else {
                        flank
                            .score(ctx.reference, &mut cursor, start)
                            .map(|f| (q.perfect() - (f[0] + f[1]) as i32, f))
                    };
                    let (score, costs) = ranked.unwrap_or_else(|| {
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
                        (i32::MIN, [left, ev.cost - left])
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
                    visit(Trial {
                        anchor: id,
                        read: idx,
                        score,
                        flank: costs,
                        potential,
                    });
                }
            }
        }
    }

    pub(super) fn rank_dense(&self, ctx: MapperRunContext<'_>, votes: &mut [seeds::Anchor]) {
        let mut scores = vec![0; votes.len()];
        self.scan(ctx, votes, |t| scores[t.anchor] = t.potential as u32);
        for (a, score) in votes.iter_mut().zip(scores) {
            a.support = score;
        }
    }
    fn schedule(
        &self,
        ctx: MapperRunContext<'_>,
        anchors: &[seeds::Anchor],
        trials: &[Trial],
        gap: u64,
        found: &mut [Choices; 3],
        mut top: i32,
    ) -> Vec<usize> {
        // Re-evaluate the partner after measuring every candidate
        // diagonal. Seed support alone need not predict its best partner.
        let mut partners = vec![seeds::Partner::default(); trials.len()];
        let potential = |i: usize| trials[i].potential;
        let spans = self.separated();
        if spans.len() == 2 {
            let offset = self.parts.len() - 2;
            let left = trials.partition_point(|t| anchors[t.anchor].part < offset);
            let right = trials.partition_point(|t| anchors[t.anchor].part <= offset);
            for i in left..right {
                let a = anchors[trials[i].anchor];
                let reverse = a.arm.orientation == GenomicOrientation::Reverse;
                let range = seeds::distance(spans, reverse, gap);
                for j in right..trials.len() {
                    let b = anchors[trials[j].anchor];
                    let delta = b.start - a.start;
                    if a.arm != b.arm || a.contig != b.contig || !range.contains(&delta) {
                        continue;
                    }
                    let inner = (if reverse { -delta } else { delta })
                        - spans[usize::from(reverse)].raw.len() as i64;
                    if (0..=gap as i64).contains(&inner)
                        && trials[i].score >= MIN_PLACEMENT_SCORE
                        && trials[j].score >= MIN_PLACEMENT_SCORE
                    {
                        top = top.max(trials[i].score + trials[j].score);
                    }
                    for (x, y) in [(i, j), (j, i)] {
                        let partner_key = |k: usize| {
                            let a = anchors[trials[k].anchor];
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
        self.consider_splits(ctx, gap, &mut partners, |i| {
            (anchors[trials[i].anchor], potential(i) as u32)
        });
        // Do not raise top with a merge of overlapping ends: the flank
        // heuristic below cannot bound a path that crosses an indel.
        // For each open end allow a perfect mate and an inner clip refund.
        // This floor only bounds comparisons between completed placements.
        // Dropping a clip can remove a local split seed or change the order
        // in which nearby searches use their limited slots.
        let margin = crate::mapper::mapq::SATURATING_GAP;
        let active = &mut found[..self.parts.len()];
        for choices in active.iter_mut() {
            choices.floor = top - margin;
        }
        if let [left, right] = spans {
            let offset = active.len() - 2;
            active[offset].floor -= right.perfect() + residual::CLIP_OPEN;
            active[offset + 1].floor -= left.perfect() + residual::CLIP_OPEN;
        }
        for choices in active {
            choices.hits.retain(|h| h.score > choices.floor);
        }
        let full = spans.iter().map(Query::perfect).sum::<i32>().max(
            self.parts
                .first()
                .and_then(|q| q.joint.as_ref())
                .map_or(0, fragment::Joint::perfect),
        );
        let target = full.saturating_sub(top) + margin;
        let split = residual::global_split(ctx.mode, ctx.reference.base_count());
        let profiles = [const { std::cell::OnceCell::new() }; 12];
        let mut work = Vec::with_capacity(trials.len());
        let tolerance = if directional(ctx.mode) {
            banded_sw::GAP_OPEN
        } else {
            0
        };
        for (i, t) in trials.iter().enumerate() {
            let a = anchors[t.anchor];
            let q = &self.parts[a.part];
            if q.raw.len() > MAX_BASES {
                continue;
            }
            // Complete short spans have passed the verifier's contig check.
            // Allocate their intervals only after both ends set the floor.
            let choices = &mut found[a.part];
            if q.joint.is_none() && t.score >= MIN_PLACEMENT_SCORE && t.score > choices.floor {
                let c = &ctx.reference.contigs()[a.contig];
                let all = 0..q.raw.len();
                let source =
                    q.ungapped_at(c, a.arm, a.start as u64 - c.base_offset, all.clone(), all);
                choices.add(t.score, vec![source]);
            }
            // Directional libraries tolerate one gap opening on a projection.
            if t.score >= q.perfect() - tolerance {
                continue;
            }
            let score = potential(i) + partners[i].value as i32;
            // Keep unmeasured overhangs and a clean flank. A short indel can
            // shift one side of an otherwise well supported projection.
            if directional(ctx.mode)
                && t.score != i32::MIN
                && score < top - margin
                && t.flank[0].min(t.flank[1]) > margin
            {
                continue;
            }
            let query = &q.arms[t.read];
            let loss = profiles[4 * a.part + t.read]
                .get_or_init(|| blocks::Blocks::new(query, ctx.mode))
                .loss(ctx.reference, a.start, target);
            // A block can exclude only a local continuous path. Do not
            // use this screen to discard supported breakpoint flanks.
            if q.joint.is_none() && loss >= target && target <= split {
                continue;
            }
            work.push((i, score, loss));
        }
        let quality = |&(i, score, loss): &(usize, i32, i32)| {
            (
                Reverse(score),
                loss,
                Reverse(anchors[trials[i].anchor].support),
            )
        };
        let location = |i: usize| {
            let a = anchors[trials[i].anchor];
            (a.location(ctx.reference), a.part, i)
        };
        work.sort_unstable_by(|x, y| {
            quality(x)
                .cmp(&quality(y))
                .then_with(|| location(x.0).cmp(&location(y.0)))
        });
        let budget = bands();
        if work.len() <= budget {
            return work.into_iter().map(|w| w.0).collect();
        }
        found[0].limited = true;
        // Blend whole-fragment and directional flank nominations within
        // one budget. A long clean wing can nominate a real split even
        // when its complete diagonal is implausible.
        let mut selected = Vec::with_capacity(budget);
        let mut available = vec![false; trials.len()];
        for w in &work {
            available[w.0] = true;
        }
        let admit = |selected: &mut Vec<usize>, available: &mut [bool], i: usize, limit: usize| {
            if !available[i] {
                return;
            }
            let partner = partners[i].index.filter(|&j| available[j]);
            if selected.len() + 1 + usize::from(partner.is_some()) <= limit {
                selected.push(i);
                available[i] = false;
                if let Some(j) = partner {
                    selected.push(j);
                    available[j] = false;
                }
            }
        };
        for w in &work {
            if selected.len() == budget / 2 {
                break;
            }
            admit(&mut selected, &mut available, w.0, budget / 2);
        }
        // The index in work already expresses the complete tie-break.
        // Rank the flanks without rebuilding the genomic order on each pass.
        let mut order = Vec::with_capacity(work.len() - selected.len());
        for (rank, &(i, _, _)) in work.iter().enumerate() {
            if available[i] {
                let t = trials[i];
                let d = t.diagonal(self, ctx, anchors[t.anchor]);
                order.push((rank, residual::flank_scores(&d, ctx.mode, ctx.reference)));
            }
        }
        for side in [0, 1] {
            order.sort_unstable_by_key(|&(rank, scores)| {
                (
                    Reverse(scores[side]),
                    trials[work[rank].0].flank[side].max(0),
                    rank,
                )
            });
            let limit = budget * (3 + side) / 4;
            for &(rank, _) in &order {
                if selected.len() == limit {
                    break;
                }
                admit(&mut selected, &mut available, work[rank].0, limit);
            }
        }
        // The last flank visited every eligible index at full budget.
        // Any rejected pair needed two slots with only one remaining.
        // Admitting another index would have filled that final slot.
        selected
    }
}

impl Pipeline {
    pub(super) fn align(
        &mut self,
        job: &Job<'_>,
        anchors: &[seeds::Anchor],
        ctx: MapperRunContext<'_>,
        gap: u64,
        events: &mut Events,
    ) -> [Choices; 3] {
        self.corridor.neutral = ctx.mode == AnalysisMode::Meth;
        let mut found: [Choices; 3] = Default::default();
        if anchors.is_empty() {
            return found;
        }
        let joint = job.parts.first().and_then(|q| q.joint.as_ref());
        let evidence = joint.map(|_| FragmentEvidenceView::new(job.raw, &job.interpretation));
        let observation = |m: usize| evidence.filter(|_| job.parts[m].joint.is_some());
        let exact = joint
            .zip(evidence)
            .filter(|(j, e)| j.canonical() && j.clip_fee(e.mapping_mask()) == 0);
        let mut top = 0;
        let mut trials = Vec::with_capacity(anchors.len());
        job.scan(ctx, anchors, |t| {
            trials.push(t);
            if t.score < MIN_PLACEMENT_SCORE {
                return;
            }
            let a = anchors[t.anchor];
            let q = &job.parts[a.part];
            let short = q.raw.len() <= MAX_BASES;
            if short && q.joint.is_none() {
                top = top.max(t.score);
                return;
            }
            // A tiled verification can straddle contigs. Check the entire
            // path before it contributes to the scheduling threshold.
            let all = 0..q.raw.len();
            let Some(source) = q.ungapped(ctx.reference, a.arm, a.start as u64, all.clone(), all)
            else {
                return;
            };
            let score = if let Some((j, _)) = exact.filter(|_| q.joint.is_some()) {
                // Short scans already corrected both flanks. A tiled span
                // has only its representative score at this point.
                let loss: i32 = if short {
                    t.flank.into_iter().sum()
                } else {
                    j.projection_loss(ctx, a.arm, a.start as u64, [q.perfect() - t.score, 0])
                        .into_iter()
                        .sum()
                };
                j.perfect() - loss
            } else {
                observation(a.part).map_or(t.score, |e| {
                    fragment::score(ctx, e, std::slice::from_ref(&source))
                })
            };
            top = top.max(score);
            found[a.part].add(score, vec![source]);
        });
        let selected = job.schedule(ctx, anchors, &trials, gap, &mut found, top);
        let mut finalists: [Vec<Diagonal<'_>>; 3] = Default::default();
        let profiles = [const { std::cell::OnceCell::new() }; 12];
        for i in selected {
            let t = trials[i];
            let a = anchors[t.anchor];
            let m = a.part;
            let q = &job.parts[m];
            finalists[m].push(t.diagonal(job, ctx, a));
            // Keep clips and splits for near matches. Skipping affine
            // alignment below two gap opens is a speed heuristic: even a
            // single gap can improve some of these paths. Include ties at
            // the cutoff in the affine search.
            if directional(ctx.mode) && t.score > q.perfect() - 2 * banded_sw::GAP_OPEN {
                continue;
            }
            let query = &q.arms[t.read];
            let profile = profiles[4 * m + t.read].get_or_init(|| banded_sw::Profile::new(query));
            let h = self.corridor.align_in(
                ctx.reference,
                query,
                profile,
                a.start,
                a.contig,
                found[m].floor - q.repeated(),
            );
            if let Some(hit) = &h {
                let other = banded_sw::alternate_start(
                    ctx.reference,
                    query,
                    hit,
                    profile,
                    &mut self.corridor.scratch,
                );
                for hit in std::iter::once(hit).chain(other.as_ref()) {
                    let score = hit_score(query, hit);
                    if score < MIN_PLACEMENT_SCORE || (q.joint.is_none() && score <= found[m].floor)
                    {
                        continue;
                    }
                    let Some(source) = q.hit_source(ctx.reference, a.arm, hit) else {
                        continue;
                    };
                    let score = observation(m).map_or(score, |e| {
                        fragment::score(ctx, e, std::slice::from_ref(&source))
                    });
                    found[m].offer(score, vec![source]);
                }
            }
        }
        for (m, q) in job.parts.iter().enumerate() {
            Self::resolve_into(q, ctx, observation(m), &finalists[m], &mut found[m]);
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
        // Distinct diagonals give each combination of arms its own identity,
        // and only this pass joins sources. A lone clip can still repeat an
        // affine path. A window can also propose the same local arm twice.
        let local = diags.iter().any(|d| d.local);
        let minimum = result.floor - q.repeated();
        let visit = |score, pieces: &[residual::Piece]| {
            if score < MIN_PLACEMENT_SCORE {
                return;
            }
            let Some(sources) = pieces
                .iter()
                .map(|p| {
                    let (read, certain) = (p.read.clone(), p.certain.clone());
                    q.ungapped(ctx.reference, p.arm, p.start, read, certain)
                })
                .collect::<Option<Vec<_>>>()
            else {
                return;
            };
            let score = evidence.map_or(score, |e| fragment::score(ctx, e, &sources));
            if local || sources.len() == 1 {
                result.offer(score, sources);
            } else {
                result.add(score, sources);
            }
        };
        result.limited |= residual::resolve(ctx.reference, ctx.mode, diags, minimum, visit);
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
            if h.score >= MIN_PLACEMENT_SCORE {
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
