//! Gather the seed costs for the whole molecule before spending any posting
//! or alignment budget. R2 is already in fragment order, so the two spans
//! must agree on both comparison and orientation.
use super::*;
use crate::search::meth::TagRun;
use std::collections::VecDeque;
use std::ops::RangeInclusive;

pub(super) fn capacity() -> usize {
    scaled(192, 4)
}

pub(super) fn postings() -> usize {
    scaled(2048, 4)
}

pub(super) fn samples() -> usize {
    scaled(8192, 4)
}

// Keep exact projections independent of either near-match class.
// Per conversion there are two arms and at most four views (both
// separate ends, the overlap and its alternate), each scanning at most
// two disjoint keys.
const CLASSES: usize = 3;
const SCANS: usize = 2;
const COPIES: usize = 8;
pub(super) fn whole_limit(mode: AnalysisMode) -> usize {
    if mode == AnalysisMode::Dna {
        0
    } else {
        2 * 4 * SCANS * CLASSES * COPIES
    }
}

pub(super) struct Seed {
    part: usize,
    arm: Arm,
    key: u64,
    weight: u32,
    run: TagRun,
    loaded: bool,
    views: [bool; 2],
    end: usize,
}

/// The number of pairwise disjoint read intervals, up to a limit. Taking
/// the earliest end first gives the largest such set. One changed base can
/// affect only one of its members.
fn disjoint<'s>(seeds: impl Iterator<Item = &'s Seed> + Clone, limit: usize) -> usize {
    let mut start = 0;
    (0..limit)
        .take_while(|_| {
            let rest = seeds.clone().filter(|s| s.run.read_offset >= start);
            let end = rest.map(|s| s.end).min();
            start = end.unwrap_or(start);
            end.is_some()
        })
        .count()
}

/// A necessary condition for a whole-span hit. Inspect one packed word
/// away from the seed. Shift the query window by one base for an odd
/// address so both phases use a single unaligned eight-byte load.
struct SpanFilter {
    offset: usize,
    accept: [u64; 2],
}

impl SpanFilter {
    fn new(read: &Prepared, mode: AnalysisMode, right_seed: bool) -> Self {
        let bases = read.bases();
        let offset = if right_seed {
            0
        } else {
            bases.len().saturating_sub(17)
        };
        let accept = std::array::from_fn(|phase| {
            let Some(window) = bases.get(offset + phase..offset + phase + 16) else {
                return u64::MAX;
            };
            let mut word = 0u64;
            for &base in window {
                let mut mask = super::super::verify::accepted(base, read.arm.chemistry);
                // Allow the other chemistry's possible refunds even without
                // CpG context. Only the full verifier can award them.
                if mode == AnalysisMode::Meth {
                    match (read.arm.chemistry, base) {
                        (ChemistryComparison::C2T, b'A') => mask |= 4,
                        (ChemistryComparison::G2A, b'T') => mask |= 2,
                        _ => {}
                    }
                }
                word = (word << 4) | u64::from(mask);
            }
            word.to_be()
        });
        Self { offset, accept }
    }

    #[inline]
    fn possible(&self, reference: &CanonicalReference, start: i64, limit: usize) -> bool {
        let x = start.wrapping_add(self.offset as i64) as u64;
        let Some(bytes) = reference
            .packed_bases()
            .get(x.div_ceil(2) as usize..)
            .and_then(|b| b.first_chunk::<8>())
        else {
            return true;
        };
        // Ambiguous reference codes may intersect the mask, never causing
        // a false rejection. Each empty intersection proves one error.
        let hits =
            crate::reference::occupied(u64::from_ne_bytes(*bytes) & self.accept[(x & 1) as usize]);
        hits.count_ones() as usize + limit >= 16
    }
}

impl Seed {
    fn visit(
        read: &Prepared,
        part: usize,
        offset: usize,
        alternate: bool,
        mut visit: impl FnMut(Self),
    ) {
        read.visit_keys(|k| {
            // Include a split terminal symbol in the dependency.
            let end = k.dependency_end();
            let quality = read.penalties()[k.start..end].iter().min().unwrap();
            visit(Self {
                part,
                arm: read.arm,
                key: k.permuted,
                weight: u32::from(*quality),
                run: TagRun {
                    read_offset: offset + k.start,
                    range: 0..0,
                },
                loaded: false,
                views: [!alternate, alternate],
                end: offset + end,
            });
        });
    }

    fn half(&self, len: usize) -> usize {
        usize::from(self.run.read_offset + self.end >= len)
    }

    fn priority(&self) -> (u32, usize, Reverse<u32>, usize) {
        let n = self.run.range.len();
        // One lost quality class is worth a factor of two in frequency.
        (
            n.ilog2() + 8 - self.weight,
            n,
            Reverse(self.weight),
            self.run.read_offset,
        )
    }

    // Only the bounded set of full-span matches joins the ordinary
    // votes. It adds no support: the posting can also occur in a join
    // or sample, and dense ranking measures each distinct start.
    fn extend(
        &self,
        ctx: MapperRunContext<'_>,
        read: &Prepared,
        votes: &mut Vec<Anchor>,
    ) -> SearchResult<usize> {
        let index = search_index(ctx, self.arm);
        let total = self.run.range.len();
        let n = total.min(samples() * 8);
        let mut counts = [0; CLASSES];
        let mut limit = CLASSES - 1;
        let filter = SpanFilter::new(read, ctx.mode, self.half(read.bases().len()) == 1);

        const BATCH: usize = 32;
        let mut starts = [0; BATCH];
        for begin in (0..n).step_by(BATCH) {
            let batch = &mut starts[..(n - begin).min(BATCH)];
            // Preserve the first error in posting order. An earlier exact
            // match may fill the quota before the failed row is needed.
            let mut ready = 0;
            let loaded: SearchResult<()> = batch.iter_mut().try_for_each(|slot| {
                let i = self.run.range.start + sample_offset(begin + ready, total, n);
                *slot = index.projected_at(i, self.run.read_offset)?;
                ctx.reference
                    .prefetch(slot.wrapping_add(filter.offset as i64) as u64);
                ready += 1;
                Ok(())
            });
            for (j, &start) in batch[..ready].iter().enumerate() {
                if !filter.possible(ctx.reference, start, limit) {
                    continue;
                }
                let Some(mut ev) = read.verify(ctx.reference, start) else {
                    continue;
                };
                if ctx.mode == AnalysisMode::Meth {
                    residual::neutralize(read, start, &mut ev, ctx.reference);
                }
                let errors = ev.mismatches.iter().map(|m| m.count_ones()).sum::<u32>() as usize;
                if errors < CLASSES && counts[errors] < COPIES {
                    counts[errors] += 1;
                    votes.push(Anchor {
                        support: 0,
                        ..self.vote(start, ctx)
                    });
                    if counts[0] == COPIES {
                        return Ok(begin + j + 1);
                    }
                    // Only classes with room left can add another vote.
                    while counts[limit] == COPIES {
                        limit -= 1;
                    }
                }
            }
            loaded?;
        }
        Ok(n)
    }

    fn vote(&self, start: i64, ctx: MapperRunContext<'_>) -> Anchor {
        let x = (start + self.run.read_offset as i64) as u64;
        let contig = ctx
            .reference
            .contigs()
            .partition_point(|c| c.base_offset <= x)
            - 1;
        self.at(start, contig, ctx)
    }

    fn at(&self, start: i64, contig: usize, ctx: MapperRunContext<'_>) -> Anchor {
        let information = (ctx.reference.base_count().max(1).ilog2() + 1)
            .saturating_sub(self.run.range.len().ilog2())
            .max(1);
        Anchor {
            start,
            contig,
            part: self.part,
            arm: self.arm,
            support: self.weight * information,
            #[cfg(feature = "diagnostics")]
            seed: trace::Support::Primary([self.run.read_offset, self.end]),
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Anchor {
    pub(super) start: i64,
    pub(super) contig: usize,
    pub(super) part: usize,
    pub(super) arm: Arm,
    pub(super) support: u32,
    #[cfg(feature = "diagnostics")]
    pub(super) seed: trace::Support,
}

impl Anchor {
    /// A clipped projection can start before its contig. Break ties using
    /// the contig that supplied the seed, as the affine alignment does.
    pub(super) fn location(
        self,
        reference: &CanonicalReference,
    ) -> ([u8; 16], i64, u8, u8, &str, u64) {
        let c = &reference.contigs()[self.contig];
        (
            c.m5,
            self.start - c.base_offset as i64,
            self.arm.orientation as u8,
            self.arm.chemistry as u8,
            &c.name,
            c.base_length,
        )
    }

    fn key(self) -> (u8, u8, usize, usize, i64) {
        (
            self.arm.orientation as u8,
            self.arm.chemistry as u8,
            self.contig,
            self.part,
            self.start,
        )
    }
}

impl Pipeline {
    /// Batch directory and bucket prefetches. No start is selected in this
    /// pass, including for the shortest or most unique observation.
    pub(crate) fn search(
        &mut self,
        jobs: &mut [Job<'_>],
        ctx: MapperRunContext<'_>,
    ) -> SearchResult<()> {
        for job in &mut *jobs {
            for (part, q) in job.parts.iter_mut().enumerate() {
                if q.bases.len() <= MAX_BASES {
                    q.arms
                        .reserve_exact(if ctx.mode == AnalysisMode::Meth { 4 } else { 2 });
                }
                for &policy in ctx.mode.comparisons() {
                    for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
                        if !ctx.mode.allows(policy, orientation) {
                            continue;
                        }
                        let arm = Arm {
                            orientation,
                            chemistry: crate::mapper::record::chemistry_comparison(policy),
                        };
                        let index = search_index(ctx, arm);
                        let mut collect = |read: &Prepared, offset: usize, alternate: bool| {
                            Seed::visit(read, part, offset, alternate, |seed| {
                                index.prefetch_dir(seed.key);
                                job.seeds.push(seed);
                            });
                        };
                        let n = q.bases.len();
                        if n <= MAX_BASES {
                            let read = q.prepare(arm);
                            collect(&read, 0, false);
                            if let Some((bases, qualities)) = q
                                .joint
                                .as_ref()
                                .and_then(|j| j.alternate(arm, &q.bases, &q.phred))
                            {
                                let alternate = prepare_query(arm, &bases, &qualities, &COSTS);
                                collect(&alternate, 0, true);
                                if ctx.mode != AnalysisMode::Dna {
                                    q.alternates.push(alternate);
                                }
                            }
                            q.arms.push(read);
                        } else {
                            for (offset, tile) in q.tiles(arm) {
                                collect(&tile, offset, false);
                            }
                        }
                    }
                }
            }
        }
        for job in &mut *jobs {
            if job.open.is_some() {
                job.seeds
                    .sort_unstable_by_key(|s| (s.arm.chemistry as u8, s.key));
            }
            for group in job
                .seeds
                .chunk_by_mut(|a, b| a.arm.chemistry == b.arm.chemistry && a.key == b.key)
            {
                let seed = &mut group[0];
                let index = search_index(ctx, seed.arm);
                seed.run.range = index.bucket_range(seed.key);
                index.prefetch_bucket(&seed.run.range);
            }
        }
        for job in jobs {
            // Reversible overlap and the original end masks often share
            // an entire key. Its tag interval is independent of the offset.
            for group in job
                .seeds
                .chunk_by_mut(|a, b| a.arm.chemistry == b.arm.chemistry && a.key == b.key)
            {
                let seed = &group[0];
                let index = search_index(ctx, seed.arm);
                let range = index.isolate_tag_range(seed.run.range.clone(), index.tag(seed.key));
                for seed in group {
                    seed.run.range = range.clone();
                }
            }
            #[cfg(feature = "diagnostics")]
            if let Some(truth) = crate::diagnostics::TrueFragment::find(job.raw.r1().identity()) {
                for q in &mut job.parts {
                    q.inject(&truth, ctx);
                }
            }
        }
        Ok(())
    }
}

// A positive distance is in reference order. Accept an overhang for a
// shifted diagonal or a masked cycle. The actual aligned edges, not this
// nomination window, enforce the gap limit.
pub(super) fn distance(parts: &[Query], reverse: bool, gap: u64) -> RangeInclusive<i64> {
    let wing = 2 * banded_sw::W as i64;
    let n = parts[usize::from(reverse)].raw.len() as i64;
    let far = gap.min(i64::MAX as u64) as i64;
    let hi = far.saturating_add(n).saturating_add(wing);
    if reverse {
        -hi..=wing
    } else {
        -wing..=hi
    }
}

/// A partner index only has meaning in the array being ranked. It must
/// not travel with the selected anchor into the next round of scoring.
#[derive(Clone, Copy, Default)]
pub(super) struct Partner {
    pub(super) index: Option<usize>,
    pub(super) value: u32,
}

fn mates(votes: &[Anchor], partners: &mut [Partner], parts: &[Query], offset: usize, gap: u64) {
    // Within a strand and contig the window moves monotonically. A deque
    // supplies its strongest partner without enumerating a dense product.
    let mut base = 0;
    for group in votes.chunk_by(|x, y| x.arm == y.arm && x.contig == y.contig) {
        let skip = group.partition_point(|a| a.part < offset);
        let group = &group[skip..];
        base += skip;
        if group.is_empty() {
            continue;
        }
        let pivot = group.partition_point(|a| a.part == offset);
        let (left, right) = group.split_at(pivot);
        let from = base;
        base += group.len();
        if left.is_empty() || right.is_empty() {
            continue;
        }
        let delta = distance(
            parts,
            group[0].arm.orientation == GenomicOrientation::Reverse,
            gap,
        );
        let (lo, hi) = (*delta.start(), *delta.end());
        let mut sweep =
            |own: &[Anchor], other: &[Anchor], from: usize, first: usize, low: i64, high: i64| {
                let mut active = VecDeque::<usize>::new();
                let mut end = 0;
                for (i, a) in own.iter().enumerate() {
                    let min = a.start.saturating_add(low);
                    let max = a.start.saturating_add(high);
                    while end < other.len() && other[end].start <= max {
                        while active
                            .back()
                            .is_some_and(|&i| other[i].support < other[end].support)
                        {
                            active.pop_back();
                        }
                        active.push_back(end);
                        end += 1;
                    }
                    while active.front().is_some_and(|&i| other[i].start < min) {
                        active.pop_front();
                    }
                    if let Some(&j) = active.front() {
                        partners[from + i] = Partner {
                            index: Some(first + j),
                            value: other[j].support,
                        };
                    }
                }
            };
        sweep(left, right, from, from + pivot, lo, hi);
        sweep(right, left, from + pivot, from, -hi, -lo);
    }
}

/// One posting in each disjoint stratum, retaining the two endpoints.
/// The SplitMix64 finalizer scatters phases of periodic repeats using
/// only the stratum number. No sequence, strand or worker enters the mix.
fn sample_offset(i: usize, total: usize, n: usize) -> usize {
    if n == total || i == 0 {
        return i;
    }
    if i + 1 == n {
        return total - 1;
    }
    let boundary = |k: usize| (k as u128 * total as u128 / n as u128) as usize;
    let start = boundary(i);
    let width = boundary(i + 1) - start;
    let mut z = i as u64;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^= z >> 31;
    start + ((z as u128 * width as u128) >> 64) as usize
}

/// Join long lists in place. In particular, two repetitive ends do not
/// require an independently successful nomination on either side.
fn repetitive(
    job: &Job<'_>,
    seeds: &mut [Seed],
    ctx: MapperRunContext<'_>,
    gap: u64,
    votes: &mut Vec<Anchor>,
) -> SearchResult<usize> {
    let mut groups: [[Vec<usize>; 3]; 2] = Default::default();
    for (i, s) in seeds.iter().enumerate() {
        let k = usize::from(s.arm.orientation == GenomicOrientation::Reverse);
        groups[k][s.part].push(i);
    }
    let mut probes = 0;
    let mut seen = Vec::new();
    // A vote belongs to one seed at one start, regardless of how many
    // partners rediscover the posting.
    let mut offer = |votes: &mut Vec<Anchor>, id: usize, x: i64| {
        let s = &seeds[id];
        if s.loaded {
            return;
        }
        if let Err(i) = seen.binary_search(&(id, x)) {
            seen.insert(i, (id, x));
            votes.push(s.vote(x, ctx));
        }
    };
    let offset = job.parts.len() - job.separated().len();
    let eligible = |row: &&[Vec<usize>; 3]| {
        let pair = &row[offset..offset + 2];
        pair.iter().all(|v| !v.is_empty()) && pair.iter().flatten().any(|&i| !seeds[i].loaded)
    };
    let classes = groups.iter().filter(eligible).count();
    for row in groups.iter().filter(eligible) {
        let (left, right) = (&row[offset], &row[offset + 1]);
        // Reserve part of the budget for each allowed comparison. Visit
        // successive pairs of rare keys together before the cross terms,
        // so a damaged first key on both ends cannot hide the second pair.
        let mut remaining = scaled(8192, 4) / classes;
        let end = votes.len() + (capacity() + capacity() / 2) / classes;
        let a0 = &seeds[left[0]];
        let index = search_index(ctx, a0.arm);
        let delta = distance(
            job.separated(),
            a0.arm.orientation == GenomicOrientation::Reverse,
            gap,
        );
        let mut attempts = 0;
        'pairs: for rank in 0..left.len().max(right.len()) {
            let combinations =
                std::iter::once((rank, rank)).chain((0..rank).flat_map(|k| [(rank, k), (k, rank)]));
            for (l, r) in combinations {
                let (Some(&i), Some(&j)) = (left.get(l), right.get(r)) else {
                    continue;
                };
                let (a, b) = (&seeds[i], &seeds[j]);
                if a.loaded && b.loaded {
                    continue;
                }
                if remaining == 0 || votes.len() + 2 > end {
                    break 'pairs;
                }
                let quantum = if attempts == 0 && left.len() > 1 && right.len() > 1 {
                    remaining / 2
                } else {
                    remaining
                };
                let mut credit = quantum;
                attempts += 1;
                join::join(
                    index,
                    ctx.reference,
                    [&a.run, &b.run],
                    delta.clone(),
                    &mut credit,
                    |x, y| {
                        offer(votes, i, x);
                        offer(votes, j, y);
                        votes.len() + 2 <= end
                    },
                )?;
                probes += quantum - credit;
                remaining -= quantum - credit;
            }
        }
    }
    // Sample spans without a complete posting list. In methylation
    // searches the join above and whole-span checks below also inspect
    // the long lists. DNA and tiled reads have no whole-span pass.
    let mut lanes = groups
        .iter()
        .flatten()
        .filter_map(|v| {
            let part = seeds[*v.first()?].part;
            if ctx.mode != AnalysisMode::Dna
                && job.parts[part].raw.len() <= MAX_BASES
                && v.iter().any(|&i| seeds[i].loaded)
            {
                return None;
            }
            v.iter().copied().find(|&i| !seeds[i].loaded)
        })
        .collect::<Vec<_>>();
    lanes.sort_unstable_by_key(|&i| (seeds[i].run.range.len(), i));
    let mut remaining = samples();
    let count = lanes.len();
    let mut available = lanes
        .iter()
        .map(|&i| seeds[i].run.range.len())
        .sum::<usize>();
    available = available.min(remaining);
    votes.reserve_exact(available + whole_limit(ctx.mode));
    // Views with identical strata need only one index walk. Reuse the
    // posting's contig even if the projection crosses a contig boundary.
    // At most one lane per orientation and part.
    let mut complete = [None; 2 * 3];
    for (k, id) in lanes.into_iter().enumerate() {
        let seed = &seeds[id];
        let index = search_index(ctx, seed.arm);
        let n = seed.run.range.len().min(remaining / (count - k));
        let begin = votes.len();
        let key = (seed.arm.chemistry, seed.key, n);
        let source = complete[..k]
            .iter()
            .flatten()
            .find(|&&(other, _, _)| other == key)
            .copied();
        let mut cursor = seen.partition_point(|&(j, _)| j < id);
        for i in 0..n {
            let anchor = if let Some((_, first, offset)) = source {
                let previous: Anchor = votes[first + i];
                seed.at(
                    previous.start + offset - seed.run.read_offset as i64,
                    previous.contig,
                    ctx,
                )
            } else {
                let offset = sample_offset(i, seed.run.range.len(), n);
                let x = index.projected_at(seed.run.range.start + offset, seed.run.read_offset)?;
                seed.vote(x, ctx)
            };
            while cursor < seen.len() && seen[cursor] < (id, anchor.start) {
                cursor += 1;
            }
            if seen.get(cursor) != Some(&(id, anchor.start)) {
                votes.push(anchor);
            }
        }
        if source.is_none() && votes.len() - begin == n {
            complete[k] = Some((key, begin, seed.run.read_offset as i64));
        }
        seeds[id].loaded = n == seed.run.range.len();
        remaining -= n;
        probes += n;
    }
    Ok(probes)
}

impl Job<'_> {
    /// The same fragment can also use two sources. Its best such partner
    /// is common to every projection of a span in the same conversion.
    /// Price the change of source once, just as in the final product.
    pub(super) fn consider_splits(
        &self,
        ctx: MapperRunContext<'_>,
        gap: u64,
        partners: &mut [Partner],
        at: impl Fn(usize) -> (Anchor, u32),
    ) {
        if self.separated().len() != 2 {
            return;
        }
        let first = self.parts.len() - 2;
        let cost = residual::separated_cost(ctx.reference.base_count(), gap) as u32;
        let mut best = [[Partner::default(); 3]; 3];
        for i in 0..partners.len() {
            let (a, score) = at(i);
            if a.part < first || score <= cost {
                continue;
            }
            let other = first + 1 - (a.part - first);
            let slot = &mut best[other][a.arm.original_conversion() as usize];
            let value = score - cost;
            let key = |x: Anchor| x.location(ctx.reference);
            if value > slot.value
                || (value == slot.value && slot.index.is_some_and(|j| key(a) < key(at(j).0)))
            {
                *slot = Partner {
                    index: Some(i),
                    value,
                };
            }
        }
        for (i, partner) in partners.iter_mut().enumerate() {
            let a = at(i).0;
            let split = best[a.part][a.arm.original_conversion() as usize];
            if split.value > partner.value {
                *partner = split;
            }
        }
    }

    // Reading a full span costs far more than reading a posting. Scan the
    // least frequent keys only until two disjoint regions of the read were
    // searched. Fully loaded runs count, as they already offer every
    // projection to selection. So does a key without any posting. It often
    // marks a changed region, but does not prove a difference from every
    // copy. This only limits the work and is not a completeness guarantee.
    // Tiled long reads do not have a single prepared span.
    fn whole_span(
        &self,
        ctx: MapperRunContext<'_>,
        seeds: &[Seed],
        absent: &[Seed],
        votes: &mut Vec<Anchor>,
    ) -> SearchResult<usize> {
        let mut probes = 0;
        let before = votes.len();
        let conversion = seeds[0].arm.original_conversion();
        for (part, q) in self.parts.iter().enumerate() {
            for (view, reads) in [&q.arms, &q.alternates].into_iter().enumerate() {
                for read in reads
                    .iter()
                    .filter(|r| r.arm.original_conversion() == conversion)
                {
                    let own = |s: &&Seed| s.part == part && s.arm == read.arm && s.views[view];
                    let mut open = seeds.iter().filter(own).filter(|s| !s.loaded);
                    let Some(candidate) = open.next() else {
                        continue;
                    };
                    let loaded = seeds.iter().filter(own).filter(|s| s.loaded);
                    let (first, next) = if loaded.clone().next().is_none() {
                        probes += candidate.extend(ctx, read, votes)?;
                        (Some(candidate), open.next())
                    } else {
                        (None, Some(candidate))
                    };
                    let Some(next) = next else { continue };
                    let known = loaded.chain(first);
                    if disjoint(known.clone().chain(absent.iter().filter(own)), SCANS) == SCANS {
                        continue;
                    }
                    // The known set is now fixed and has no disjoint pair.
                    // A second scan must be disjoint from at least one member.
                    let mut earliest_end = usize::MAX;
                    let mut latest_start = 0;
                    for s in known {
                        earliest_end = earliest_end.min(s.end);
                        latest_start = latest_start.max(s.run.read_offset);
                    }
                    if let Some(seed) = std::iter::once(next)
                        .chain(open)
                        .find(|s| earliest_end <= s.run.read_offset || s.end <= latest_start)
                    {
                        probes += seed.extend(ctx, read, votes)?;
                    }
                }
            }
        }
        debug_assert!(votes.len() - before <= whole_limit(ctx.mode));
        Ok(probes)
    }

    // A changed base can turn a key into a rare one of another locus, so
    // frequency alone may prefer only misplaced keys. Keep the keys of each
    // view in frequency/quality order until as many are pairwise disjoint as
    // there are error classes. A copy in any of these classes then retains
    // one of them. If no such set exists, keep every key. The posting budget
    // still limits what we read, so this is not a completeness guarantee.
    fn select_keys<'s>(&self, seeds: &'s mut [Seed]) -> &'s mut [Seed] {
        if seeds.iter().map(|s| s.run.range.len()).sum::<usize>() <= capacity() {
            return seeds;
        }
        let mut covered = [[[false; 2]; 3]; 2];
        let mut kept = 0;
        for i in 0..seeds.len() {
            let seed = &seeds[i];
            let mut keep = self.parts[seed.part].raw.len() > MAX_BASES;
            let views = &mut covered[seed.arm.orientation as usize][seed.part];
            for (v, done) in views.iter_mut().enumerate() {
                if seed.views[v] && !*done {
                    let own = seeds[..kept].iter().filter(|s| {
                        s.arm.orientation == seed.arm.orientation
                            && s.part == seed.part
                            && s.views[v]
                    });
                    *done = disjoint(own, CLASSES) == CLASSES;
                    keep |= !*done;
                }
            }
            if keep {
                seeds.swap(i, kept);
                kept += 1;
            }
        }
        &mut seeds[..kept]
    }

    pub(super) fn nominate(
        &mut self,
        ctx: MapperRunContext<'_>,
        gap: u64,
        events: &mut Events,
    ) -> SearchResult<()> {
        let mut seeds = std::mem::take(&mut self.seeds);
        #[cfg(feature = "diagnostics")]
        let words = seeds.len();
        // In shared sequence both representations often select the same
        // key. Retain its most reliable occurrence once.
        seeds.sort_unstable_by_key(|s| {
            (
                s.run.range.is_empty(),
                s.arm.orientation as u8,
                s.arm.chemistry as u8,
                s.part,
                s.run.read_offset,
                s.key,
                Reverse(s.weight),
            )
        });
        seeds.dedup_by(|a, b| {
            let same = a.arm == b.arm
                && a.part == b.part
                && a.run.read_offset == b.run.read_offset
                && a.key == b.key;
            if same {
                b.views[0] |= a.views[0];
                b.views[1] |= a.views[1];
            }
            same
        });
        let present = seeds.partition_point(|s| !s.run.range.is_empty());
        let (seeds, absent) = seeds.split_at_mut(present);
        seeds.sort_unstable_by_key(|s| {
            (
                s.arm.original_conversion() as u8,
                s.priority(),
                s.arm.orientation as u8,
                s.arm.chemistry as u8,
                s.part,
                s.key,
            )
        });
        // Each original conversion has the same posting and nomination
        // budget. A key present only in the opposite conversion cannot
        // change which occurrences we read, even in a dense repeat.
        let occurrences = seeds.iter().map(|s| s.run.range.len()).sum::<usize>();
        let mut nominated = 0;
        let mut _probes = 0;
        for group in
            seeds.chunk_by_mut(|a, b| a.arm.original_conversion() == b.arm.original_conversion())
        {
            let group = if ctx.mode == AnalysisMode::Dna {
                group
            } else {
                self.select_keys(group)
            };
            let mut votes = Vec::new();
            let mut remaining = postings();
            for s in &mut *group {
                let n = s.run.range.len();
                if n > remaining {
                    continue;
                }
                s.loaded = true;
                remaining -= n;
                let index = search_index(ctx, s.arm);
                for i in s.run.range.clone() {
                    votes.push(s.vote(index.projected_at(i, s.run.read_offset)?, ctx));
                }
            }
            _probes += votes.len();
            let repetitive_runs = group.iter().any(|s| !s.loaded);
            if repetitive_runs {
                events.long_postings = true;
                _probes += repetitive(self, group, ctx, gap, &mut votes)?;
            }
            // Only ordinary postings establish completeness. A sampled
            // run that fit in full also needs no separate verification.
            nominated += votes.len();
            if repetitive_runs && ctx.mode != AnalysisMode::Dna {
                _probes += self.whole_span(ctx, group, absent, &mut votes)?;
            }
            self.select(ctx, gap, events, votes);
        }
        self.limited |= nominated < occurrences;
        #[cfg(feature = "diagnostics")]
        crate::diagnostics::words(
            [words, occurrences, nominated, _probes],
            nominated < occurrences,
        );
        #[cfg(feature = "diagnostics")]
        {
            let before = self.anchors.len();
            for (part, q) in self.parts.iter_mut().enumerate() {
                for a in q.injected.drain(..) {
                    if self.anchors.iter().any(|v| {
                        v.part == part
                            && v.arm == a.arm
                            && v.start == a.start
                            && v.contig == a.contig as usize
                    }) {
                        continue;
                    }
                    self.anchors.push(Anchor {
                        start: a.start,
                        contig: a.contig as usize,
                        arm: a.arm,
                        part,
                        support: 0,
                        seed: trace::Support::Injected(a.query),
                    });
                }
            }
            // Injection is in query order. Preserve that order within conversions.
            if self.anchors.len() != before {
                self.anchors
                    .sort_by_key(|a| a.arm.original_conversion() as u8);
            }
        }
        for a in &self.anchors {
            if let Ok(start) = u64::try_from(a.start) {
                ctx.reference.prefetch(start);
            }
        }
        Ok(())
    }

    fn select(
        &mut self,
        ctx: MapperRunContext<'_>,
        gap: u64,
        events: &mut Events,
        mut votes: Vec<Anchor>,
    ) {
        votes.sort_unstable_by_key(|v| v.key());
        votes.dedup_by(|a, b| {
            if a.key() != b.key() {
                return false;
            }
            b.support = b.support.saturating_add(a.support);
            true
        });
        let spans = self.separated();
        let limit = capacity();
        let dense = votes.len() > limit;
        if dense {
            self.rank_dense(ctx, &mut votes);
        }
        let mut partners = Vec::new();
        if spans.len() == 2 && (dense || events.joined == Some(false)) {
            partners.resize(votes.len(), Partner::default());
            mates(&votes, &mut partners, spans, self.parts.len() - 2, gap);
            if events.joined == Some(false) {
                events.joined = Some(partners.iter().any(|p| p.index.is_some()));
            }
        }
        if !dense {
            self.anchors.extend(votes);
            return;
        }
        self.limited = true;
        #[cfg(feature = "diagnostics")]
        crate::diagnostics::anchor_budget_reached();
        // Admit both endpoints of a proposal atomically. Affine
        // scheduling will recompute partners from the measured scores.
        self.consider_splits(ctx, gap, &mut partners, |i| (votes[i], votes[i].support));
        let mut order = (0..votes.len()).collect::<Vec<_>>();
        let strength = |i: usize| {
            let a = votes[i];
            let b = partners.get(i).map_or(0, |p| p.value);
            (
                Reverse(a.support.saturating_add(b)),
                Reverse(a.support.min(b)),
            )
        };
        let location = |i: usize| {
            let a = votes[i];
            (a.location(ctx.reference), a.part, i)
        };
        let compare = |&i: &usize, &j: &usize| {
            strength(i)
                .cmp(&strength(j))
                .then_with(|| location(i).cmp(&location(j)))
        };
        let end = self.anchors.len() + limit;
        // Index is the final tie-break. The first limit distinct indices
        // fill the budget unless a two-end proposal needs the last slot.
        order.select_nth_unstable_by(limit, compare);
        let (head, tail) = order.split_at_mut(limit);
        head.sort_unstable_by(compare);
        self.anchors.reserve(limit);
        if partners.is_empty() {
            self.anchors.extend(head.iter().map(|&i| votes[i]));
            return;
        }
        let mut kept = vec![false; votes.len()];
        for &i in head.iter() {
            let ids = [Some(i), partners[i].index];
            let add = ids.iter().flatten().filter(|&&k| !kept[k]).count();
            if self.anchors.len() + add > end {
                continue;
            }
            for k in ids.into_iter().flatten() {
                if !kept[k] {
                    kept[k] = true;
                    self.anchors.push(votes[k]);
                }
            }
            if self.anchors.len() == end {
                return;
            }
        }
        // Only one slot remains. Find the first proposal that adds one
        // endpoint, comparing by proposal rank even when i is already kept.
        debug_assert_eq!(self.anchors.len() + 1, end);
        let last = tail
            .iter()
            .filter_map(|&i| {
                let mut missing = [Some(i), partners[i].index]
                    .into_iter()
                    .flatten()
                    .filter(|&k| !kept[k]);
                let k = missing.next()?;
                missing.next().is_none().then_some((i, k))
            })
            .min_by(|a, b| compare(&a.0, &b.0));
        if let Some((_, k)) = last {
            self.anchors.push(votes[k]);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::tests::{pair, TEMPLATE};
    use super::*;
    use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
    use crate::search::{SearchIndex, SearchSpace};

    #[test]
    fn seed_offsets_and_weights_cover_the_entire_key_dependency() {
        use crate::search::meth::{
            for_each_dna_syncmer_key, for_each_syncmer_key, huff_sym_from_ascii, SyncmerKey,
        };
        let end_of =
            |k: &SyncmerKey| k.start + usize::from(k.matched_bp) + usize::from(k.split_terminal);
        let bases = crate::mapper::engine::tests::dna(MAX_BASES);
        for (orientation, chemistry) in [
            (GenomicOrientation::Forward, ChemistryComparison::C2T),
            (GenomicOrientation::Reverse, ChemistryComparison::G2A),
            (GenomicOrientation::Reverse, ChemistryComparison::Dna),
        ] {
            let arm = Arm {
                orientation,
                chemistry,
            };
            for n in [MAX_BASES, 300, 256, 100, 70] {
                let symbols: Vec<_> = bases[..n]
                    .iter()
                    .map(|&b| match chemistry {
                        ChemistryComparison::Dna => SearchSpace::Dna.digit(b).unwrap(),
                        _ => huff_sym_from_ascii(arm.space(), b),
                    })
                    .collect();
                let mut expected = Vec::new();
                if chemistry == ChemistryComparison::Dna {
                    for_each_dna_syncmer_key(&symbols, n, |k| expected.push(k));
                } else {
                    for_each_syncmer_key(&symbols, n, |k| expected.push(k));
                }
                if n == 256 {
                    assert!(expected.len() > 32);
                }
                let last = expected.last().unwrap();
                if n == MAX_BASES {
                    assert!(last.start > 255);
                }
                let mut quality = vec![40; n];
                quality[end_of(last) - 1] = 0;
                let mut raw = bases[..n].to_vec();
                let mut phred = quality.clone();
                if orientation == GenomicOrientation::Reverse {
                    raw = raw
                        .into_iter()
                        .rev()
                        .map(crate::output::complement_base)
                        .collect();
                    phred.reverse();
                }
                let read = Prepared::new(arm, &raw, &phred, &COSTS);
                let mut actual = Vec::new();
                Seed::visit(&read, 1, 19, true, |s| {
                    actual.push((s.run.read_offset, s.key, s.end, s.weight))
                });
                let expected: Vec<_> = expected
                    .iter()
                    .map(|k| {
                        let end = end_of(k);
                        let q = *quality[k.start..end].iter().min().unwrap();
                        (
                            19 + k.start,
                            k.permuted,
                            19 + end,
                            u32::from(COSTS[usize::from(q)]),
                        )
                    })
                    .collect();
                assert_eq!(actual, expected);
            }
        }
    }

    #[test]
    fn ranked_partners_match_the_cartesian_windows() {
        let batch = pair(TEMPLATE, 70, &[]);
        let raw = batch.fragment(0).unwrap();
        let interpreter =
            FragmentInterpreter::new([MateAdapter::None; 2]).with_primer_lengths([0, 5]);
        let job = Job::new(raw, interpreter.interpret_meth(raw));
        let parts = job.separated();
        assert_eq!(parts.len(), 2);
        for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
            let arm = Arm {
                orientation,
                chemistry: ChemistryComparison::Dna,
            };
            for offset in [0, 1] {
                let wing = 2 * banded_sw::W as i64;
                for shift in [
                    -1000,
                    -120,
                    -76 - wing,
                    -75 - wing,
                    0,
                    80 + wing,
                    81 + wing,
                    120,
                    1000,
                ] {
                    let mut votes = Vec::new();
                    for contig in [0, 1] {
                        for part in 0..=offset + 1 {
                            for (start, support) in [(0, 2), (10, 5), (40, 5), (60, 1)] {
                                votes.push(Anchor {
                                    arm,
                                    contig,
                                    part,
                                    support,
                                    start: start + if part > offset { shift } else { 0 },
                                    #[cfg(feature = "diagnostics")]
                                    seed: trace::Support::Primary([0, 1]),
                                });
                            }
                        }
                    }
                    let delta = match orientation {
                        GenomicOrientation::Forward => -wing..=70 + 10 + wing,
                        GenomicOrientation::Reverse => -(65 + 10 + wing)..=wing,
                    };
                    let expected: Vec<_> = votes
                        .iter()
                        .map(|a| {
                            votes
                                .iter()
                                .enumerate()
                                .filter(|(_, b)| {
                                    if a.part < offset
                                        || b.part < offset
                                        || a.part == b.part
                                        || a.contig != b.contig
                                    {
                                        return false;
                                    }
                                    let d = if a.part == offset {
                                        b.start - a.start
                                    } else {
                                        a.start - b.start
                                    };
                                    delta.contains(&d)
                                })
                                .min_by_key(|(i, b)| (Reverse(b.support), *i))
                                .map(|(i, _)| i)
                        })
                        .collect();
                    let mut partners = vec![Partner::default(); votes.len()];
                    mates(&votes, &mut partners, parts, offset, 10);
                    assert!(partners.iter().map(|p| p.index).eq(expected));
                }
            }
        }
    }

    #[test]
    fn support_must_be_independent_in_each_span_orientation_and_view() {
        let pair = pair(TEMPLATE, 70, &[]);
        let raw = pair.fragment(0).unwrap();
        let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
        let job = Job::new(raw, interpreter.interpret_meth(raw));
        assert_eq!(job.parts.len(), 2);
        let key = |key, part, start, count, views, reverse| Seed {
            part,
            key,
            arm: if reverse {
                Arm {
                    chemistry: ChemistryComparison::G2A,
                    orientation: GenomicOrientation::Reverse,
                }
            } else {
                Arm {
                    chemistry: ChemistryComparison::C2T,
                    orientation: GenomicOrientation::Forward,
                }
            },
            weight: 8,
            run: TagRun {
                read_offset: start,
                range: 0..count,
            },
            end: start + 20,
            loaded: false,
            views,
        };
        let primary = [true, false];
        let many = capacity() + 1;
        let alternate = [false, true];
        // Position 10 affects each of the first four keys, and position 60
        // the next one. Only key 10 leaves the primary view with evidence
        // after any two changes. The alternate view then still needs key 12.
        let mut seeds = [
            key(0, 0, 0, 1, primary, false),
            key(1, 0, 1, 2, primary, false),
            key(2, 0, 3, many, primary, false),
            key(3, 0, 4, many + 1, [true, true], false),
            key(4, 1, 0, many + 1, primary, false),
            key(5, 0, 50, many + 1, primary, false),
            key(6, 0, 5, many + 1, primary, true),
            key(7, 1, 1, many + 1, primary, false),
            key(8, 0, 7, many + 1, primary, false),
            key(9, 0, 49, many + 1, alternate, false),
            key(10, 0, 25, many + 1, primary, false),
            key(11, 0, 28, 1, primary, false),
            key(12, 0, 28, many + 1, [true, true], false),
            key(13, 0, 27, 1, [true, true], false),
            key(14, 1, 2, many + 1, primary, false),
        ];
        let kept = job.select_keys(&mut seeds);
        // The second part has no three disjoint keys, so it keeps them all.
        assert_eq!(
            kept.iter().map(|s| s.key).collect::<Vec<_>>(),
            [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14]
        );
    }

    #[test]
    fn span_filter_preserves_both_phases_and_refundable_errors() {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("reference.fa");
        let root = dir.path().join("index");
        let genome = b"CG".repeat(40);
        std::fs::write(&fasta, [b">a\n".as_slice(), &genome, b"\n"].concat()).unwrap();
        crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        for chemistry in [ChemistryComparison::C2T, ChemistryComparison::G2A] {
            let arm = Arm {
                orientation: GenomicOrientation::Forward,
                chemistry,
            };
            for start in [0, 1, 46, 47] {
                for len in [16, 17, 32, 33] {
                    let mut bases = genome[start..start + len].to_vec();
                    for b in &mut bases {
                        *b = match (chemistry, *b) {
                            (ChemistryComparison::C2T, b'G') => b'A',
                            (ChemistryComparison::G2A, b'C') => b'T',
                            _ => *b,
                        };
                    }
                    for errors in 0..CLASSES {
                        bases[..errors].fill(b'N');
                        let read = Prepared::new(arm, &bases, &[30; 33][..len], &COSTS);
                        for right in [false, true] {
                            let filter = SpanFilter::new(&read, AnalysisMode::Meth, right);
                            assert!(filter.possible(&reference, start as i64, errors));
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn whole_span_respects_the_same_conversion_evidence_as_scoring() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("index");
        let fasta = dir.path().join("reference.fa");
        let target = &TEMPLATE[..90];

        let genome = [target, b"CGCGCG"].concat();
        std::fs::write(&fasta, [b">a\n".as_slice(), &genome, b"\n"].concat()).unwrap();
        crate::reference::prepare_reference(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let indexes = [SearchSpace::C2t, SearchSpace::G2a]
            .map(|space| SearchIndex::open(&root, space, &reference).unwrap());
        let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
        let ctx = MapperRunContext {
            reference: &reference,
            index: &indexes,
            mode: AnalysisMode::Meth,
            interpreter,
        };

        let mut observed = Vec::new();
        for suffix in [b"CGCGCG", b"CACACA"] {
            let seq = [target, suffix].concat();
            let batch = pair(&seq, seq.len(), &[]);
            let raw = batch.fragment(0).unwrap();
            let mut job = Job::new(raw, interpreter.interpret_meth(raw));
            Pipeline::default()
                .search(std::slice::from_mut(&mut job), ctx)
                .unwrap();
            let seed = job
                .seeds
                .iter()
                .find(|s| {
                    s.arm.chemistry == ChemistryComparison::C2T
                        && s.arm.orientation == GenomicOrientation::Forward
                        && s.end < 90
                        && s.run.range.len() == 1
                })
                .unwrap();
            let read = job.parts[seed.part]
                .arms
                .iter()
                .find(|r| r.arm == seed.arm)
                .unwrap();
            let ev = read.verify(&reference, 0).unwrap();
            let score = residual::neutral_score(read, 0, &ev, &reference);
            let mut votes = vec![];
            seed.extend(ctx, read, &mut votes).unwrap();
            assert_eq!(votes.len(), 1);
            assert_eq!(votes[0].start, 0);
            observed.push((seed.key, score));
            // A directional library cannot explain these mismatches by
            // switching the conversion at CpGs.
            let directional = MapperRunContext {
                mode: AnalysisMode::MethDirectional,
                ..ctx
            };
            votes.clear();
            seed.extend(directional, read, &mut votes).unwrap();
            assert_eq!(votes.len(), usize::from(suffix == b"CGCGCG"));
        }
        assert_eq!(observed[0], observed[1]);
    }

    #[test]
    fn near_copies_cannot_fill_the_exact_projection_budget() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("index");
        let fasta = dir.path().join("reference.fa");
        let target = &TEMPLATE[..90];
        let mut near = target.to_vec();
        near[0] = b'A';
        near.push(b'N');
        let decoys = near.repeat(COPIES + 1);
        std::fs::write(
            &fasta,
            [b">a\n".as_slice(), &decoys, target, b"\n"].concat(),
        )
        .unwrap();
        crate::reference::prepare_reference(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let indexes = [SearchSpace::C2t, SearchSpace::G2a]
            .map(|space| SearchIndex::open(&root, space, &reference).unwrap());
        let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
        let ctx = MapperRunContext {
            reference: &reference,
            index: &indexes,
            mode: AnalysisMode::MethDirectional,
            interpreter,
        };
        let batch = pair(target, target.len(), &[]);
        let raw = batch.fragment(0).unwrap();
        let mut job = Job::new(raw, interpreter.interpret_meth(raw));
        Pipeline::default()
            .search(std::slice::from_mut(&mut job), ctx)
            .unwrap();
        let seed = job
            .seeds
            .iter()
            .find(|s| {
                s.arm.chemistry == ChemistryComparison::C2T
                    && s.arm.orientation == GenomicOrientation::Forward
                    && s.run.range.len() == COPIES + 2
            })
            .unwrap();
        let read = job.parts[seed.part]
            .arms
            .iter()
            .find(|r| r.arm == seed.arm)
            .unwrap();
        let mut votes = Vec::new();
        assert_eq!(seed.extend(ctx, read, &mut votes).unwrap(), COPIES + 2);
        assert_eq!(votes.len(), COPIES + 1);
        assert_eq!(votes.last().unwrap().start, decoys.len() as i64);
        assert!(votes.iter().all(|a| a.support == 0));
    }

    #[test]
    fn strata_cover_every_phase_without_overlap_or_resampling() {
        for n in [1, 2, 3, 101, 8192] {
            for total in [n, n + 1, n * 2 + 1, n * 31, usize::MAX] {
                let boundary = |i: usize| (i as u128 * total as u128 / n as u128) as usize;
                for i in 0..n {
                    let offset = sample_offset(i, total, n);
                    assert!((boundary(i)..boundary(i + 1)).contains(&offset));
                    if n == total {
                        assert_eq!(offset, i);
                    }
                }
            }
        }
        for period in [2, 3, 4, 7, 31] {
            let mut counts = vec![0; period];
            for i in 0..8192 {
                counts[sample_offset(i, 8192 * period, 8192) % period] += 1;
            }
            for count in counts {
                assert!(count > 8192 / period / 2 && count < 8192 / period * 2);
            }
        }
    }
}
