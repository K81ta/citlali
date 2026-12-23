//! Look up a few windows of each mate completely before the full search. A
//! placement that they do not show has a mismatch in every one of them. If the
//! best place seen loses less than that, none of the others can beat it. How
//! far they stay behind it is a judgement, because it leaves out mismatches
//! that the base qualities can account for.
use super::packed::Scan;
use super::*;
use std::sync::LazyLock;

/// Windows of each mate. More of them cost more than they settle.
const WINDOWS: usize = 4;
/// Natural-log score of 60 Phred, where MAPQ ends. An unseen placement that is
/// so much worse than the best one cannot lower it.
const LEAD: f64 = 60.0 / 4.343;
/// Cost of a mismatch at a reliable base in the fragment score.
const MISMATCH_COST: f64 = 5.0;
/// Mismatches at bases below this quality are no sign of another origin.
const TRUSTED_QUALITY: u8 = 20;
/// Bits that a mismatch loses, with those of the match.
const MISMATCH_BITS: i32 = 2 + packed::MISMATCH;
/// Bits that stand for one unit of the fragment score.
const BITS_PER_UNIT: f64 = MISMATCH_BITS as f64 / MISMATCH_COST;
/// Bits that a competitor lacks after two mismatches. With a closer one, the
/// margin is so small that it matters whether the full search meets a limit.
const CLOSE_BITS: i32 = 2 * MISMATCH_BITS;

/// Cost of a mismatch at a base of this quality, and the average loss of a
/// correct placement by the errors that the quality announces.
fn losses(quality: u8) -> (f64, f64) {
    static LOSSES: LazyLock<[(f64, f64); 61]> = LazyLock::new(|| {
        std::array::from_fn(|q| {
            let error = 10_f64.powf(-(q as f64) / 10.0).min(0.75);
            let cost = ((1.0 - error) / (error / 3.0)).ln().min(MISMATCH_COST);
            (cost, error * cost)
        })
    });
    LOSSES[usize::from(quality).min(60)]
}

fn mismatch_cost(quality: u8) -> f64 {
    losses(quality).0
}

fn announced_loss(quality: &[u8]) -> f64 {
    quality.iter().map(|&q| losses(q).1).sum()
}

/// Score that a mismatch in this stretch costs at least.
fn least_cost(quality: &[u8]) -> f64 {
    mismatch_cost(quality.iter().copied().min().unwrap_or(0))
}

pub(super) fn workspace_bytes(symbols: usize) -> usize {
    symbols.saturating_add(1).saturating_mul(
        (WINDOWS + 1) * std::mem::size_of::<u32>() + std::mem::size_of::<Option<u32>>(),
    )
}

#[derive(Default)]
struct Plan {
    /// Postings of the word at each start.
    counts: Vec<Option<u32>>,
    /// Least cost of 0, 1, ... windows within the first bases.
    costs: Vec<u32>,
}

impl Plan {
    /// First bases of the disjoint windows with the least postings, as many
    /// as wanted if they fit.
    fn windows(&mut self, quality: &[u8], width: usize, stride: usize) -> Vec<usize> {
        const NONE: u32 = u32::MAX;
        let columns = quality.len() + 1;
        let Self { counts, costs } = self;
        costs.clear();
        costs.resize((WINDOWS + 1) * columns, NONE);
        costs[..columns].fill(0);
        for end in width..columns {
            let first = end - width;
            for w in 1..=WINDOWS {
                costs[w * columns + end] = costs[w * columns + end - 1];
            }
            // The words at both ends cover the window.
            let last = first + width + counts.len() - columns;
            if counts[first].is_none() || counts[last].is_none() {
                continue;
            }
            // Each word takes a cache line and the scan of its postings. A
            // frequent one takes a search, and can leave the window unusable.
            let limit = max_postings() as u32;
            let postings = counts[first..first + stride].iter().flatten();
            let work =
                postings.map(|&n| 8 + n.min(limit) + if n > limit { 100 + n / 64 } else { 0 });
            // Prefer bases that tell copies apart.
            let doubt = MISMATCH_COST - least_cost(&quality[first..end]);
            let cost = work.sum::<u32>() + (200.0 * doubt) as u32;
            for w in 1..=WINDOWS {
                let before = costs[(w - 1) * columns + first];
                if before != NONE {
                    let best = &mut costs[w * columns + end];
                    *best = cost.saturating_add(before).min(*best);
                }
            }
        }
        let mut end = columns - 1;
        let mut chosen = Vec::with_capacity(WINDOWS);
        for row in costs.chunks_exact(columns).skip(1).rev() {
            if row[end] == NONE {
                continue;
            }
            while row[end - 1] == row[end] {
                end -= 1;
            }
            end -= width;
            chosen.push(end);
        }
        chosen
    }
}

/// Add the occurrences of a few windows of each mate to the seeds. The least
/// score that an unseen placement of each mate loses, or 0 for a mate that
/// the windows cannot settle. A mate without a query needs no search.
pub(super) fn collect<'a>(
    reference: &CanonicalReference,
    index_for: impl Fn(&SearchRoute) -> &'a SearchIndex,
    queries: &[SearchRoute],
    state: &mut DiscoverState,
    seeds: &mut Vec<CandidateWindow>,
) -> Result<[f64; 3], MapperError> {
    let mut bound = [f64::INFINITY; 3];
    for (i, query) in queries.iter().enumerate() {
        let route = |q: &SearchRoute| (q.owner(), q.orientation, q.comparison);
        let windows = WINDOWS.min(query.bases.len() / index_for(query).window_len());
        // The windows that fit must leave room for a mismatch of the best
        // place, and for the errors to expect in a poor read. The blocks of a
        // mate that is not in one piece would have to be added up.
        let most = windows as f64 * MISMATCH_COST;
        if most < LEAD + MISMATCH_COST
            || most < announced_loss(&query.quality)
            || queries[..i]
                .iter()
                .any(|other| route(other) == route(query))
        {
            bound[query.owner()] = 0.0;
        }
    }
    let mut plan = Plan::default();
    for (id, query) in queries.iter().enumerate() {
        let owner = query.owner();
        if bound[owner] == 0.0 {
            continue;
        }
        let index = index_for(query);
        let (k, width) = (index.key_len(), index.window_len());
        index.survey(&query.bases, &mut state.scratch, &mut plan.counts);
        let windows = plan.windows(&query.quality, width, index.stride());
        let cost = |first: usize| least_cost(&query.quality[first..first + width]);
        let mut reached: f64 = windows.iter().map(|&first| cost(first)).sum();
        if reached >= LEAD {
            for &first in &windows {
                index.prefetch_window(first, max_postings(), &state.scratch);
            }
        }
        let mut cursor = crate::search::batch::ContigCursor::new(reference);
        for &first in &windows {
            if reached < LEAD {
                break;
            }
            let complete = index
                .window(
                    reference,
                    first,
                    max_postings(),
                    &state.scratch,
                    &mut state.diagnostics.seed_occurrences,
                    |start, hit| {
                        let (contig, position) = cursor.locate(hit.global, k)?;
                        seeds.push(CandidateWindow {
                            query: id,
                            contig_id: contig,
                            query_start: start - usize::from(hit.left),
                            query_end: start + k + usize::from(hit.right),
                            support_reference_start: position - u64::from(hit.left),
                            support_reference_end: position + k as u64 + u64::from(hit.right),
                            subsampled: false,
                            max_word_conflicts: 0,
                        });
                        Ok(())
                    },
                )
                .map_err(MapperError::Search)?;
            if !complete {
                reached -= cost(first);
            }
            // A copy beyond the chains compared base by base would be lost in
            // silence. The cap also keeps the seeds within their capacity.
            if seeds.len() > COMPARED_CHAINS {
                merge(seeds);
                if seeds.len() > COMPARED_CHAINS {
                    reached = 0.0;
                }
            }
        }
        if reached < LEAD {
            bound[owner] = 0.0;
            seeds.retain(|s| queries[s.query].owner() != owner);
        } else {
            bound[owner] = bound[owner].min(reached);
        }
    }
    Ok(bound)
}

/// Mates that need no further search: the leading place explains them so well
/// that every unseen one is worse by the lead. With a close competitor there
/// is no such mate.
pub(super) fn settled(
    bound: [f64; 3],
    ranking: &mut Ranking<'_>,
) -> Result<[bool; 3], MapperError> {
    let mut settled = bound.map(|bound| bound == f64::INFINITY);
    let Some(&first) = ranking.order.first() else {
        return Ok(settled);
    };
    let owner = |ranking: &Ranking<'_>, i: usize| ranking.queries[ranking.seeds[i].query].owner();
    let mut leader = [None; 3];
    for i in std::iter::once(first).chain(ranking.chains[first].partner) {
        leader[owner(ranking, i)] = Some(i);
    }
    let most = ranking.paired_bits(first)?;
    for n in 1..ranking.order.len() {
        let i = ranking.order[n];
        if ranking.paired_bits(i)? + CLOSE_BITS <= most {
            break;
        }
        let Some(leader) = leader[owner(ranking, i)] else {
            continue;
        };
        let (a, b) = (&ranking.seeds[i], &ranking.seeds[leader]);
        if (a.query, a.contig_id) != (b.query, b.contig_id)
            || (a.diagonal() - b.diagonal()).unsigned_abs() > SearchPolicy::CORRIDOR_SLACK as u128
        {
            return Ok(settled);
        }
    }
    for i in leader.into_iter().flatten() {
        let owner = owner(ranking, i);
        settled[owner] = bound[owner] > 0.0 && leads(ranking, i, bound[owner])?;
    }
    Ok(settled)
}

/// Whether a mate fits the diagonal of a seed so well that no place that loses
/// this bound can score better, and none is likely to come close.
fn leads(ranking: &Ranking<'_>, i: usize, bound: f64) -> Result<bool, MapperError> {
    let seed = &ranking.seeds[i];
    let route = &ranking.queries[seed.query];
    let query = &ranking.packed[seed.query];
    let contig = &ranking.reference.contigs()[seed.contig_id as usize];
    let length = route.bases.len();
    let start = seed.diagonal();
    if start < 0 || start + length as i128 > i128::from(contig.base_length) {
        return Ok(false);
    }
    let mut scan = Losses {
        query,
        quality: &route.quality,
        all: Stretch::default(),
        trusted: Stretch::default(),
    };
    let first = (0, contig.base_offset + start as u64);
    let bases = ranking.reference.packed_bases();
    query
        .scan(bases, first, length, false, &mut scan)
        .map_err(MapperError::Search)?;
    let perfect = f64::from(query.perfect(0..length));
    let [all, trusted] =
        [scan.all, scan.trusted].map(|stretch| (perfect - stretch.best) / BITS_PER_UNIT);
    // The errors that the base qualities announce excuse one good-quality
    // mismatch at most, or a poor read could excuse many.
    let excused = announced_loss(&route.quality).min(MISMATCH_COST);
    Ok(all <= bound && trusted - excused <= bound - LEAD)
}

/// Bits of the best stretch of a diagonal. A tail of foreign bases loses no
/// more than it could have matched.
#[derive(Default)]
struct Stretch {
    gain: f64,
    best: f64,
}

impl Stretch {
    fn add(&mut self, bits: f64) {
        self.gain = (self.gain + bits).max(0.0);
        self.best = self.best.max(self.gain);
    }
}

struct Losses<'a> {
    query: &'a PackedQuery<'a>,
    quality: &'a [u8],
    all: Stretch,
    /// Without the mismatches at bases of low quality.
    trusted: Stretch,
}

impl Scan for Losses<'_> {
    fn matches(&mut self, _: usize, _: usize, bits: i32) {
        self.all.add(f64::from(bits));
        self.trusted.add(f64::from(bits));
    }

    fn mismatch(&mut self, at: usize) -> bool {
        let quality = self.quality[at];
        let own = f64::from(self.query.perfect(at..at + 1));
        let lost = own - mismatch_cost(quality) * BITS_PER_UNIT;
        self.all.add(lost);
        self.trusted
            .add(if quality < TRUSTED_QUALITY { own } else { lost });
        false
    }
}
