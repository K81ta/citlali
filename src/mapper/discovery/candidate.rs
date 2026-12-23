//! Seed discovery for one physical fragment, across all legal orientations.
mod mate;
mod packed;
mod rescue;
#[cfg(test)]
mod tests;
mod windows;

use self::packed::{Conserved, PackedQuery};
use super::SearchRoute;
use crate::input::ReadRole;
use crate::mapper::align::{ComparisonPolicy, MethConversion};
use crate::mapper::error::MapperError;
use crate::mapper::mapq::SearchDiagnostics;
use crate::mapper::policy::{scaled, SearchPolicy};
use crate::reference::CanonicalReference;
use crate::search::{SearchIndex, SearchSpace};
use std::cmp::Reverse;

pub(crate) const fn search_space(comparison: ComparisonPolicy) -> SearchSpace {
    match comparison {
        ComparisonPolicy::Dna => SearchSpace::Dna,
        ComparisonPolicy::Meth(MethConversion::C2T) => SearchSpace::C2t,
        ComparisonPolicy::Meth(MethConversion::G2A) => SearchSpace::G2a,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct CandidateWindow {
    pub query: usize,
    pub contig_id: u64,
    pub query_start: usize,
    pub query_end: usize,
    pub support_reference_start: u64,
    pub support_reference_end: u64,
    pub subsampled: bool,
    // An extended word is at most 31 bases. Merged words overlap, so a
    // sum would count the same incompatible observation repeatedly.
    max_word_conflicts: u8,
}

impl CandidateWindow {
    fn diagonal(&self) -> i128 {
        i128::from(self.support_reference_start) - self.query_start as i128
    }

    /// An anchor on a true diagonal that discovery did not retain.
    #[cfg(feature = "diagnostics")]
    pub(super) fn injected(
        query: usize,
        query_range: std::ops::Range<usize>,
        (contig_id, reference_start): (u64, u64),
        retained: &[Self],
    ) -> Option<Self> {
        let window = Self {
            query,
            contig_id,
            query_start: query_range.start,
            query_end: query_range.end,
            support_reference_start: reference_start,
            support_reference_end: reference_start + query_range.len() as u64,
            subsampled: false,
            max_word_conflicts: 0,
        };
        let known = retained
            .iter()
            .any(|a| (a.query, a.contig_id, a.diagonal()) == (query, contig_id, window.diagonal()));
        (!known).then_some(window)
    }
}

#[derive(Clone, Copy)]
struct Chain {
    first: usize,
    parent: usize,
    score: i64,
    partner: Option<usize>,
}

impl Chain {
    fn paired_score(self, chains: &[Chain]) -> i64 {
        self.score + self.partner.map_or(0, |i| chains[i].score)
    }
}

const PER_WORD: usize = 8;
// Independent queries spend one allowance on low-copy words and another
// on periodic probes. Paired queries pool these slots across both mates.
const ANCHORS_PER_BASE: usize = 2 * PER_WORD;
const MAX_POSTINGS: usize = 256;
/// Reads of the reference are announced this many comparisons before.
const PREFETCH_LEAD: usize = 12;
const COMPARED_CHAINS: usize = 512;

/// How many chains a search retains.
#[derive(Clone, Copy)]
struct Selection {
    anchors: usize,
    /// Leading chains compared base by base when they exceed the anchors.
    compared: usize,
    /// Bits that a competitor may lack to the best chain on the same bases.
    gate: i32,
    /// Competitors retained before the gate applies.
    ungated: usize,
}

impl Selection {
    /// The search that proposes the placements.
    fn complete() -> Self {
        Self {
            anchors: SearchPolicy::primary_anchors(),
            compared: COMPARED_CHAINS,
            gate: 20,
            ungated: 4,
        }
    }

    /// The search for a challenge to a known placement.
    const CHALLENGE: Self = Self {
        anchors: 32,
        compared: 128,
        gate: 30,
        ungated: 0,
    };
}

/// Matched bits of each mate that identify a locus without a search for
/// further sources, far more than a position in a genome takes.
const IDENTIFIED_BITS: i32 = 60;

fn max_postings() -> usize {
    scaled(MAX_POSTINGS, 16)
}

fn anchors_per_base() -> usize {
    scaled(ANCHORS_PER_BASE, 4)
}

fn seed_capacity(symbols: usize) -> usize {
    // After compaction, leave enough space for a full posting list and
    // amortize the sort over a number of hits proportional to query length.
    symbols
        .saturating_mul(anchors_per_base())
        .saturating_add(max_postings().max(symbols.saturating_mul(PER_WORD)))
}

/// Working storage is reused across fragments in a discovery group. Only
/// the selected anchors and their raw observation IDs survive discovery.
pub(super) fn workspace_bytes(symbols: usize, max_mate_gap: u64) -> usize {
    let per_seed = std::mem::size_of::<CandidateWindow>()
        + std::mem::size_of::<Chain>()
        + std::mem::size_of::<PairEnd>()
        + std::mem::size_of::<(u64, u64, usize)>()
        + std::mem::size_of::<usize>()
        + std::mem::size_of::<bool>()
        + std::mem::size_of::<Option<i32>>();
    let contexts = max_postings()
        * (std::mem::size_of::<crate::search::batch::WordHit>()
            + std::mem::size_of::<(usize, usize)>());
    // Query digits, keys, packed bases, covered positions, the best bits at
    // each position and neighbourhood starts. Only a bounded set of distinct
    // extra diagonals survives streaming selection.
    contexts
        .saturating_add(COMPARED_CHAINS * std::mem::size_of::<(Reverse<i32>, usize)>())
        .saturating_add(mate::workspace_bytes(symbols, max_mate_gap))
        .saturating_add(
            SearchPolicy::anchors() * std::mem::size_of::<(usize, std::ops::Range<usize>)>(),
        )
        .saturating_add(seed_capacity(symbols).saturating_mul(per_seed))
        .saturating_add(symbols.saturating_mul(12))
        .saturating_add(
            SearchPolicy::rescue_anchors() * std::mem::size_of::<(i32, CandidateWindow)>(),
        )
}

enum Probe<'a> {
    Independent,
    Paired,
    Neighbourhood(&'a [bool]),
}

#[derive(Default)]
struct DiscoverState {
    diagnostics: SearchDiagnostics,
    scratch: crate::search::batch::SearchScratch,
}

fn collect(
    reference: &CanonicalReference,
    index: &SearchIndex,
    id: usize,
    query: &SearchRoute,
    probe: Probe<'_>,
    state: &mut DiscoverState,
    mut consume: impl FnMut(CandidateWindow) -> crate::search::Result<()>,
) -> Result<(), MapperError> {
    let k = index.key_len();
    let min_flank = (index.stride() - 1).min(3);
    // A neighbourhood probes k * (radix - 1) keys per start. Share
    // the posting work across those keys.
    let (substitution_starts, limit) = match probe {
        Probe::Neighbourhood(starts) => (Some(starts), max_postings() / 32),
        _ => (None, max_postings()),
    };
    let period = index.stride() + 1;
    let mut next_probe = 0;
    let discriminating = match query.space() {
        SearchSpace::Dna => None,
        SearchSpace::C2t => Some(b'C'),
        SearchSpace::G2a => Some(b'G'),
    };
    let mut cursor = crate::search::batch::ContigCursor::new(reference);
    let mut ranked = Vec::with_capacity(if discriminating.is_some() { limit } else { 0 });

    index
        .matching_words(
            reference,
            crate::search::batch::WordQuery {
                bases: &query.bases,
                limit,
                min_flank,
                substitution_starts,
            },
            &mut state.scratch,
            |word| {
                state.diagnostics.seed_occurrences += word.occurrences as u64;
                state.diagnostics.unlocated_occurrences += word.unexamined() as u64;
                let Some(sample) = word.hits.first() else {
                    return Ok(());
                };
                let length = k + usize::from(sample.left) + usize::from(sample.right);
                let mut keep = if length < k + 3 { 2 } else { PER_WORD };
                if word.hits.len() > keep {
                    if word.start < next_probe {
                        #[cfg(feature = "diagnostics")]
                        crate::diagnostics::thinned(word.hits.len());
                        return Ok(());
                    }
                    // Advance one residue on the reference sampling grid in
                    // a run of repeated words. A multiple of the stride would
                    // repeatedly select copies with the same read offset.
                    next_probe = word.start + period;
                    keep *= period;
                }
                // Many indistinguishable copies on either end may have
                // just one compatible pair. Join before thinning those hits.
                if matches!(probe, Probe::Paired) {
                    keep = word.hits.len();
                }
                let high_copy = word.hits.len() > keep;
                #[cfg(feature = "diagnostics")]
                crate::diagnostics::thinned(word.hits.len().saturating_sub(keep));
                let mut emit = |hit: crate::search::batch::WordHit, conflicts, tied_omissions| {
                    let (contig, position) = cursor.locate(hit.global, k)?;
                    consume(CandidateWindow {
                        query: id,
                        contig_id: contig,
                        query_start: word.start - usize::from(hit.left),
                        query_end: word.start + k + usize::from(hit.right),
                        support_reference_start: position - u64::from(hit.left),
                        support_reference_end: position + k as u64 + u64::from(hit.right),
                        subsampled: word.unexamined() > 0 || tied_omissions,
                        max_word_conflicts: conflicts,
                    })
                };
                let Some(base) = discriminating else {
                    // Without a collapsed alphabet, ranking would compare (0, i)
                    // for every hit. The original order is already that rank.
                    for &hit in word.hits.iter().take(keep) {
                        emit(hit, 0, high_copy)?;
                    }
                    return Ok(());
                };
                ranked.clear();
                if let [_] = word.hits {
                    ranked.push((0, 0));
                } else {
                    // C and G that survived conversion distinguish some copies
                    // of the same transformed word. Inspect them before thinning.
                    // Equally long flanks can divide differently on both sides.
                    let mut left = sample.left;
                    let conserved = |left: u8| {
                        let start = word.start - usize::from(left);
                        Conserved::new(&query.bases[start..start + length], base)
                    };
                    let mut bases = conserved(left);
                    for (i, hit) in word.hits.iter().enumerate() {
                        if let Some(later) = word.hits.get(i + PREFETCH_LEAD) {
                            reference.prefetch(later.global - u64::from(later.left));
                        }
                        if hit.left != left {
                            left = hit.left;
                            bases = conserved(left);
                        }
                        let first = hit.global - u64::from(hit.left);
                        ranked.push((bases.conflicts(reference, first)?, i));
                    }
                }
                if high_copy {
                    ranked.sort_unstable();
                }
                let tied_omissions = ranked.len() > keep && ranked[keep].0 == ranked[0].0;
                for &(conflicts, i) in ranked.iter().take(keep) {
                    emit(word.hits[i], conflicts, tied_omissions)?;
                }
                Ok(())
            },
        )
        .map_err(MapperError::Search)
}

fn merge(seeds: &mut Vec<CandidateWindow>) {
    seeds.sort_unstable_by_key(|s| (s.query, s.contig_id, s.diagonal() as i64, s.query_start));
    let mut count = 0;
    for i in 0..seeds.len() {
        let seed = seeds[i];
        if count > 0 {
            let last = &mut seeds[count - 1];
            if (last.query, last.contig_id) == (seed.query, seed.contig_id)
                && last.diagonal() == seed.diagonal()
                && last.query_end >= seed.query_start
            {
                last.query_end = last.query_end.max(seed.query_end);
                last.support_reference_end =
                    last.support_reference_end.max(seed.support_reference_end);
                last.subsampled &= seed.subsampled;
                last.max_word_conflicts = last.max_word_conflicts.max(seed.max_word_conflicts);
                continue;
            }
        }
        seeds[count] = seed;
        count += 1;
    }
    seeds.truncate(count);
}

/// Chain compatible words using newly covered bases, never scoring their
/// overlap twice. This rank allocates candidate work, not mapping scores.
fn chain(seeds: &[CandidateWindow]) -> Vec<Chain> {
    let mut chains: Vec<Chain> = Vec::with_capacity(seeds.len());
    for (i, seed) in seeds.iter().enumerate() {
        let length = seed.query_end - seed.query_start;
        let mut best = Chain {
            first: seed.query_start,
            parent: i,
            score: length as i64,
            partner: None,
        };
        for j in (i.saturating_sub(48)..i).rev() {
            let other = &seeds[j];
            if (seed.query, seed.contig_id) != (other.query, other.contig_id)
                || other.support_reference_end + 64 < seed.support_reference_start
            {
                break;
            }
            if other.query_end >= seed.query_end
                || other.query_start >= seed.query_start
                || other.support_reference_start >= seed.support_reference_start
            {
                continue;
            }
            let dr = seed.support_reference_end - other.support_reference_end;
            let dq = (seed.query_end - other.query_end) as u64;
            let gap = dr.abs_diff(dq);
            if gap > SearchPolicy::CORRIDOR_SLACK as u64 {
                continue;
            }
            let gain = dr.min(dq).min(length as u64) as i64;
            let score = chains[j].score + gain - if gap > 0 { 3 + gap as i64 } else { 0 };
            if score > best.score {
                best.score = score;
                best.parent = j;
                best.first = chains[j].first;
            }
        }
        chains.push(best);
    }
    chains
}

/// Reference position of the outermost base of a mate, as its seed implies.
fn outer(seed: &CandidateWindow, query: &SearchRoute) -> i128 {
    if query.reverse() {
        seed.diagonal() + (query.offset() + query.bases.len()) as i128 - 1
    } else {
        seed.diagonal() - query.offset() as i128
    }
}

// Field order is the deterministic scan order. A seed index resolves exact ties.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct PairEnd {
    group: (u64, crate::mapper::model::GenomicOrientation, SearchSpace),
    outer: i128,
    reverse: bool,
    seed: usize,
}

/// Join the two sets of observations before selecting the retained genomic
/// origins. Sliding maxima avoid enumerating a Cartesian product in repeats.
fn pair_support(
    seeds: &[CandidateWindow],
    chains: &mut [Chain],
    queries: &[SearchRoute],
    template_bases: usize,
    max_mate_gap: u64,
) {
    // Project the two outermost bases once per seed, before ordering them.
    // Negative gaps allow overlap or unresolved read-through.
    let limit = template_bases as i128 + i128::from(max_mate_gap) - 1;
    let mut order: Vec<_> = seeds
        .iter()
        .enumerate()
        .map(|(i, seed)| {
            let query = &queries[seed.query];
            let reverse = query.reverse();
            PairEnd {
                group: (seed.contig_id, query.orientation, query.space()),
                outer: outer(seed, query),
                reverse,
                seed: i,
            }
        })
        .collect();
    order.sort_unstable();
    let mut active = std::collections::VecDeque::<usize>::with_capacity(seeds.len());
    for forward in [true, false] {
        active.clear();
        for (offset, end) in order.iter().enumerate() {
            while active.front().is_some_and(|&j| {
                end.group != order[j].group || (end.outer - order[j].outer).abs() > limit
            }) {
                active.pop_front();
            }
            if end.reverse != forward {
                while active
                    .back()
                    .is_some_and(|&j| chains[order[j].seed].score <= chains[end.seed].score)
                {
                    active.pop_back();
                }
                active.push_back(offset);
            } else if let Some(&j) = active.front() {
                chains[end.seed].partner = Some(order[j].seed);
            }
        }
        if forward {
            order.reverse();
        }
    }
}

/// Every seed as the end of its best chain, best first.
struct Ranking<'a> {
    reference: &'a CanonicalReference,
    queries: &'a [SearchRoute],
    packed: Vec<PackedQuery<'a>>,
    seeds: &'a [CandidateWindow],
    chains: Vec<Chain>,
    order: Vec<usize>,
    bits: Vec<Option<i32>>,
}

impl<'a> Ranking<'a> {
    fn new(
        reference: &'a CanonicalReference,
        queries: &'a [SearchRoute],
        seeds: &'a [CandidateWindow],
        lengths: [usize; 3],
        max_mate_gap: u64,
        limits: Selection,
    ) -> Result<Self, MapperError> {
        let mut chains = chain(seeds);
        if lengths[0] != 0 && lengths[1] != 0 {
            pair_support(
                seeds,
                &mut chains,
                queries,
                lengths[0] + lengths[1],
                max_mate_gap,
            );
        }
        // Best first, by the paired score, the own score, fewer conflicts, the
        // longer span and the seed. A chain has a positive score of at most
        // the length of its query, so two halves of a word order the scores.
        let descending = |high: i64, low: i64| !((high as u64) << 32 | low as u64);
        let mut ranks: Vec<_> = (0..seeds.len())
            .map(|i| {
                let c = chains[i];
                (
                    descending(c.paired_score(&chains), c.score),
                    descending(
                        i64::from(u8::MAX - seeds[i].max_word_conflicts),
                        (seeds[i].query_end - c.first) as i64,
                    ),
                    i,
                )
            })
            .collect();
        ranks.sort_unstable();
        let order: Vec<_> = ranks.into_iter().map(|(_, _, i)| i).collect();
        let mut ranking = Self {
            reference,
            queries,
            packed: queries
                .iter()
                .map(|q| PackedQuery::new(q.space(), &q.bases))
                .collect(),
            seeds,
            chains,
            order,
            bits: vec![None; seeds.len()],
        };
        if ranking.order.len() > limits.anchors {
            ranking.compare(limits.compared)?;
        }
        Ok(ranking)
    }

    /// Matched bits of the chain that ends in this seed, base by base.
    fn bits(&mut self, i: usize) -> Result<i32, MapperError> {
        if let Some(bits) = self.bits[i] {
            return Ok(bits);
        }
        let query = &self.packed[self.seeds[i].query];
        let parent = |j: usize| self.chains[j].parent;
        let bits = rescue::assess(self.reference, query, self.seeds, parent, i)
            .map_err(MapperError::Search)?;
        self.bits[i] = Some(bits);
        Ok(bits)
    }

    /// Announce a later comparison of a chain and its partner.
    fn prefetch(&self, i: usize) {
        for i in std::iter::once(i).chain(self.chains[i].partner) {
            if self.bits[i].is_none() {
                let seed = &self.seeds[i];
                let contig = &self.reference.contigs()[seed.contig_id as usize];
                self.reference
                    .prefetch(contig.base_offset + seed.support_reference_start);
            }
        }
    }

    fn paired_bits(&mut self, i: usize) -> Result<i32, MapperError> {
        let partner = self.chains[i].partner.map_or(Ok(0), |j| self.bits(j))?;
        Ok(self.bits(i)? + partner)
    }

    /// More chains than anchors: compare the leading ones over all bases.
    fn compare(&mut self, limit: usize) -> Result<(), MapperError> {
        let count = self.order.len().min(limit);
        let mut leading = Vec::with_capacity(count);
        for n in 0..count {
            if let Some(&later) = self.order.get(n + PREFETCH_LEAD) {
                self.prefetch(later);
            }
            let i = self.order[n];
            leading.push((Reverse(self.paired_bits(i)?), i));
        }
        leading.sort_by_key(|&(bits, _)| bits);
        for (slot, (_, i)) in self.order.iter_mut().zip(leading) {
            *slot = i;
        }
        Ok(())
    }
}

fn select(
    seeds: &[CandidateWindow],
    queries: &[SearchRoute],
    ranking: &mut Ranking<'_>,
    lengths: [usize; 3],
    budget: usize,
    limits: Selection,
    diagnostics: &mut SearchDiagnostics,
) -> Result<Vec<CandidateWindow>, MapperError> {
    let mut selected = Vec::with_capacity(budget);
    let primary_limit = budget.min(limits.anchors);
    let mut chosen = vec![false; seeds.len()];
    let mut coverage = lengths.map(|length| vec![0_u8; length]);
    let covered = |chain: Chain, i: usize| {
        let seed = seeds[i];
        let query = &queries[seed.query];
        (
            query.owner(),
            query.observed_range(chain.first, seed.query_end),
        )
    };
    // The paired bits of the best retained chain at each position, and those
    // of a mate without a mismatch.
    let mut best = lengths.map(|length| vec![0_i32; length]);
    let mut perfect = [0; 3];
    for (query, packed) in queries.iter().zip(&ranking.packed) {
        let whole = &mut perfect[query.owner()];
        *whole = packed.perfect(0..query.bases.len()).max(*whole);
    }
    let mut competitors = 0;
    // Reserve the first pass for still unexplained physical intervals.
    // The second admits competing origins and longer redundant evidence, if
    // they come close to what is retained on the same bases.
    for pass in 0..2 {
        for n in 0..ranking.order.len() {
            let i = ranking.order[n];
            if chosen[i] {
                continue;
            }
            if pass == 1 && n >= limits.compared {
                // Never compared base by base, so a competitor can be missed.
                diagnostics.anchor_budget_reached = true;
                break;
            }
            let chain = ranking.chains[i];
            let (owner, span) = covered(chain, i);
            if (pass == 0 || chain.paired_score(&ranking.chains) < 26)
                && coverage[owner][span.clone()]
                    .iter()
                    .filter(|&&n| n == pass)
                    .take(SearchPolicy::MIN_SEED)
                    .count()
                    < SearchPolicy::MIN_SEED
            {
                continue;
            }
            let bits = ranking.paired_bits(i)?;
            if pass == 1 {
                // The other mate may still be found beside this chain.
                let reach = match (chain.partner, owner) {
                    (None, 0) => bits + perfect[1],
                    (None, 1) => bits + perfect[0],
                    _ => bits,
                };
                let close = best[owner][span]
                    .iter()
                    .filter(|&&best| best - reach <= limits.gate)
                    .take(SearchPolicy::MIN_SEED)
                    .count();
                if close < SearchPolicy::MIN_SEED && competitors >= limits.ungated {
                    continue;
                }
                competitors += 1;
            }
            // Keep the witness for a paired rank. Otherwise equally ranked
            // copies of one mate can crowd out all competitors on the other.
            for mut j in std::iter::once(i).chain(chain.partner) {
                let (owner, span) = covered(ranking.chains[j], j);
                for best in &mut best[owner][span.clone()] {
                    *best = bits.max(*best);
                }
                if chosen[j] {
                    continue;
                }
                for n in &mut coverage[owner][span] {
                    *n = n.saturating_add(1);
                }
                while !chosen[j] {
                    if selected.len() == primary_limit {
                        diagnostics.anchor_budget_reached = true;
                        return Ok(selected);
                    }
                    chosen[j] = true;
                    selected.push(seeds[j]);
                    if ranking.chains[j].parent == j {
                        break;
                    }
                    j = ranking.chains[j].parent;
                }
            }
        }
    }
    Ok(selected)
}

/// Merge the seeds and put them in the order of the chains.
fn arrange(seeds: &mut Vec<CandidateWindow>) {
    merge(seeds);
    seeds.sort_unstable_by_key(|s| (s.query, s.contig_id, s.support_reference_end, s.query_end));
}

/// Observed positions of each mate and of a resolved fragment.
fn observed_lengths(queries: &[SearchRoute]) -> [usize; 3] {
    let mut lengths = [0; 3];
    for query in queries {
        let length = &mut lengths[query.owner()];
        *length = (*length).max(query.offset() + query.bases.len());
    }
    lengths
}

fn index_for<'a>(indexes: &'a [SearchIndex], query: &SearchRoute) -> &'a SearchIndex {
    indexes
        .iter()
        .find(|index| index.space() == query.space())
        .expect("validated search components")
}

/// Find the loci that share an exact stretch with the reads. This does not
/// propose placements. It only tells whether a known one has a competitor.
pub(super) fn discover_challenge(
    reference: &CanonicalReference,
    indexes: &[SearchIndex],
    queries: &[SearchRoute],
    budget: usize,
    max_mate_gap: u64,
) -> Result<(Vec<CandidateWindow>, SearchDiagnostics), MapperError> {
    let limits = Selection::CHALLENGE;
    let mut diagnostics = SearchDiagnostics::default();
    let mut seeds = Vec::new();
    for (id, query) in queries.iter().enumerate() {
        windows::collect(reference, index_for(indexes, query), id, query, &mut seeds)?;
    }
    arrange(&mut seeds);
    let lengths = observed_lengths(queries);
    let mut ranking = Ranking::new(reference, queries, &seeds, lengths, max_mate_gap, limits)?;
    let selected = select(
        &seeds,
        queries,
        &mut ranking,
        lengths,
        budget,
        limits,
        &mut diagnostics,
    )?;
    diagnostics.retained_anchors = selected.len() as u64;
    Ok((selected, diagnostics))
}

/// Whether the leading chain already explains both mates, or the fragment
/// that they resolve, well enough to identify a locus.
fn pair_identified(ranking: &mut Ranking<'_>) -> Result<bool, MapperError> {
    let Some(&first) = ranking.order.first() else {
        return Ok(false);
    };
    let other = match ranking.chains[first].partner {
        Some(other) => other,
        None if ranking.queries[ranking.seeds[first].query].owner() == 2 => first,
        None => return Ok(false),
    };
    Ok(ranking.bits(first)?.min(ranking.bits(other)?) >= IDENTIFIED_BITS)
}

pub(super) fn discover(
    reference: &CanonicalReference,
    indexes: &[SearchIndex],
    queries: &[SearchRoute],
    budget: usize,
    max_mate_gap: u64,
) -> Result<(Vec<CandidateWindow>, SearchDiagnostics), MapperError> {
    let mut state = DiscoverState::default();
    let count = queries.iter().map(|q| q.bases.len()).sum::<usize>();
    let paired = queries.iter().any(|q| q.role() == Some(ReadRole::R1))
        && queries.iter().any(|q| q.role() == Some(ReadRole::R2));
    let limit = anchors_per_base() * count;
    let capacity = if paired { seed_capacity(count) } else { limit };
    let mut seeds = Vec::with_capacity(capacity);
    let mut truncated = false;
    for (id, query) in queries.iter().enumerate() {
        collect(
            reference,
            index_for(indexes, query),
            id,
            query,
            if paired {
                Probe::Paired
            } else {
                Probe::Independent
            },
            &mut state,
            |seed| {
                if seeds.len() == capacity {
                    merge(&mut seeds);
                    if seeds.len() > limit {
                        truncated = true;
                        seeds.select_nth_unstable_by_key(limit, |s| {
                            (
                                Reverse(s.query_end - s.query_start),
                                s.max_word_conflicts,
                                s.query,
                                s.contig_id,
                                s.support_reference_start,
                            )
                        });
                        seeds.truncate(limit);
                    }
                }
                seeds.push(seed);
                Ok(())
            },
        )?;
    }
    arrange(&mut seeds);
    if truncated {
        #[cfg(feature = "diagnostics")]
        crate::diagnostics::seed_limit_reached();
        for seed in &mut seeds {
            seed.subsampled = true;
        }
    }
    let lengths = observed_lengths(queries);
    let limits = Selection::complete();
    let mut ranking = Ranking::new(reference, queries, &seeds, lengths, max_mate_gap, limits)?;
    let mut selected = select(
        &seeds,
        queries,
        &mut ranking,
        lengths,
        budget,
        limits,
        &mut state.diagnostics,
    )?;
    #[cfg(feature = "diagnostics")]
    let primary = selected.len();
    // The neighbourhood search keeps its slots. Both draw on the same budget.
    let additional = budget.saturating_sub(SearchPolicy::primary_anchors());
    let extra = additional.min(SearchPolicy::rescue_anchors());
    let local = (additional - extra).min(SearchPolicy::local_anchors());
    if local > 0 {
        selected.extend(mate::rescue(&mut ranking, max_mate_gap, local)?);
    }
    let mut explained = Vec::with_capacity(selected.len());
    if extra > 0 && !pair_identified(&mut ranking)? {
        for &seed in &selected {
            let query = &queries[seed.query];
            let k = index_for(indexes, query).key_len();
            explained.extend(
                rescue::explained(reference, query, &ranking.packed[seed.query], seed, k)
                    .map_err(MapperError::Search)?,
            );
        }
    }
    #[cfg(feature = "diagnostics")]
    let mut rescue_trace = crate::diagnostics::RescueTrace {
        eligible_primary_anchors: explained.len() as u64,
        ..Default::default()
    };
    if !explained.is_empty() {
        let mut rescue = rescue::Rescue::new(reference, &selected, extra);
        for (id, query) in queries.iter().enumerate() {
            let index = index_for(indexes, query);
            let starts = rescue::targets(query, &ranking.packed[id], index, &explained);
            if !starts.iter().any(|&x| x) {
                continue;
            }
            #[cfg(feature = "diagnostics")]
            {
                rescue_trace.ran = true;
            }
            let k = index.key_len();
            // A low-ranked exact word can support the same short arm as a
            // neighbouring key. They compete for the same additional slots.
            for seed in seeds
                .iter()
                .filter(|s| s.query == id && s.query_end - s.query_start < 2 * k)
            {
                if starts[seed.query_start.saturating_sub(k - 1)..seed.query_end]
                    .iter()
                    .any(|&x| x)
                {
                    rescue
                        .offer(*seed, &ranking.packed[id], k)
                        .map_err(MapperError::Search)?;
                }
            }
            collect(
                reference,
                index,
                id,
                query,
                Probe::Neighbourhood(&starts),
                &mut state,
                |s| rescue.offer(s, &ranking.packed[id], k),
            )?;
            rescue
                .finish(&ranking.packed[id], k)
                .map_err(MapperError::Search)?;
        }
        state.diagnostics.anchor_budget_reached |= rescue.truncated;
        #[cfg(feature = "diagnostics")]
        {
            rescue_trace.truncated = rescue.truncated;
        }
        selected.extend(rescue.ranked.into_iter().map(|(_, s)| s));
    }
    #[cfg(feature = "diagnostics")]
    {
        rescue_trace.anchors_added = (selected.len() - primary) as u64;
        crate::diagnostics::rescue(rescue_trace);
    }
    state.diagnostics.retained_anchors = selected.len() as u64;
    Ok((selected, state.diagnostics))
}
