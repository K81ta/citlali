//! Seed discovery for one physical fragment, across all legal orientations.
mod assess;
mod mate;
mod packed;
#[cfg(test)]
mod tests;

use self::packed::{Conserved, PackedQuery};
use super::{Sampling, SearchRoute};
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
    pub sampling: Sampling,
    mismatches: Mismatches,
    // An extended word is at most 31 bases. Merged words overlap, so a
    // sum would count the same incompatible observation repeatedly.
    max_word_conflicts: u8,
}

/// Bit zero is the last base in the window. Exact windows need no positions,
/// and a long merged window can still have all of its errors near the end.
/// Only when a mismatch moves past the 31 stored positions is its position
/// dropped. The total remains exact, and a partial count can still be read
/// from the query and reference as before.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
struct Mismatches(u32);

impl Mismatches {
    const COUNT_ONLY: u32 = 1 << 31;

    fn total(self) -> u32 {
        if self.0 < Self::COUNT_ONLY {
            self.0.count_ones()
        } else {
            self.0 ^ Self::COUNT_ONLY
        }
    }

    fn mask(self) -> Option<u32> {
        (self.0 < Self::COUNT_ONLY).then_some(self.0)
    }

    fn suffix(mask: u32, n: usize) -> u32 {
        mask & ((1 << n.min(31)) - 1)
    }

    fn append(
        self,
        other: Self,
        length: usize,
        count_added: impl FnOnce() -> crate::search::Result<u32>,
    ) -> crate::search::Result<Self> {
        // A shift must not move an error into the count-only marker.
        if length < self.0.leading_zeros() as usize {
            if let Some(mask) = other.mask() {
                return Ok(Self((self.0 << length) | Self::suffix(mask, length)));
            }
        }
        Ok(Self(Self::COUNT_ONLY | (self.total() + count_added()?)))
    }
}

impl CandidateWindow {
    fn diagonal(&self) -> i128 {
        i128::from(self.support_reference_start) - self.query_start as i128
    }

    fn score(&self) -> i64 {
        (self.query_end - self.query_start) as i64 - 3 * i64::from(self.mismatches.total())
    }

    /// Mismatches in the newly covered end of a seed. Only a partial
    /// count in a merged window that has lost its mask needs a comparison.
    fn suffix_mismatches(
        &self,
        n: usize,
        reference: &CanonicalReference,
        queries: &[SearchRoute],
    ) -> crate::search::Result<u32> {
        let len = self.query_end - self.query_start;
        if let Some(mask) = self.mismatches.mask() {
            return Ok(if mask == 0 {
                0
            } else {
                Mismatches::suffix(mask, n).count_ones()
            });
        }
        let mismatches = self.mismatches.total();
        if n == 0 || n == len {
            return Ok(if n == 0 { 0 } else { mismatches });
        }
        // Compare whichever is shorter: the new suffix or its complement.
        let split = self.query_end - n;
        let prefix = len - n < n;
        let range = if prefix {
            self.query_start..split
        } else {
            split..self.query_end
        };
        let query = &queries[self.query];
        let space = query.space();
        let global =
            reference.contigs()[self.contig_id as usize].base_offset + self.support_reference_start;
        let mut count = 0;
        for q in range {
            let r = global + (q - self.query_start) as u64;
            let y = reference
                .base_at(r)
                .map_err(|e| crate::search::SearchError::Invalid(e.to_string()))?;
            let x = space.digit(query.bases[q]);
            if x.is_none() || x != space.digit(y) {
                count += 1;
                if count == mismatches {
                    break;
                }
            }
        }
        Ok(if prefix { mismatches - count } else { count })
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
            sampling: Sampling::NONE,
            mismatches: Mismatches::default(),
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

impl Default for Selection {
    fn default() -> Self {
        Self {
            anchors: SearchPolicy::primary_anchors(),
            compared: COMPARED_CHAINS,
            gate: 20,
            ungated: 4,
        }
    }
}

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
    // While seeds are sorted, a copy of them and the keys take the place of
    // the chains and all that follows.
    let per_seed = std::mem::size_of::<CandidateWindow>()
        + std::mem::size_of::<Chain>()
        + std::mem::size_of::<PairEnd>()
        + std::mem::size_of::<u128>()
        + std::mem::size_of::<usize>()
        + std::mem::size_of::<bool>()
        + std::mem::size_of::<Option<i32>>();
    let contexts = max_postings()
        * (std::mem::size_of::<crate::search::batch::WordHit>()
            + std::mem::size_of::<(usize, usize)>());
    // Query digits, keys, packed bases, covered positions and the best bits
    // at each position.
    contexts
        .saturating_add(COMPARED_CHAINS * std::mem::size_of::<(Reverse<i32>, usize)>())
        .saturating_add(mate::workspace_bytes(symbols, max_mate_gap))
        .saturating_add(seed_capacity(symbols).saturating_mul(per_seed))
        .saturating_add(symbols.saturating_mul(11))
}

enum Probe {
    Independent,
    Paired,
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
    probe: Probe,
    state: &mut DiscoverState,
    mut consume: impl FnMut(CandidateWindow) -> crate::search::Result<()>,
) -> Result<(), MapperError> {
    let k = index.key_len();
    let min_flank_score = (index.stride() - 1).min(3);
    let limit = max_postings();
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
                min_flank_score,
            },
            &mut state.scratch,
            |word| {
                state.diagnostics.seed_occurrences += word.occurrences as u64;
                state.diagnostics.unlocated_occurrences += word.unexamined() as u64;
                let Some(sample) = word.hits.first() else {
                    return Ok(());
                };
                let mut keep = if sample.score < 3 { 2 } else { PER_WORD };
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
                        sampling: Sampling::WORD_UNEXAMINED
                            .when(word.unexamined() > 0)
                            .union(Sampling::WORD_TIES_DROPPED.when(tied_omissions)),
                        mismatches: Mismatches(hit.mismatch_mask(k)),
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
                    // A tied score can come from different extents on either side.
                    let mut span = (sample.left, sample.right);
                    let conserved = |(left, right): (u8, u8)| {
                        let start = word.start - usize::from(left);
                        let end = word.start + k + usize::from(right);
                        Conserved::new(&query.bases[start..end], base)
                    };
                    let mut bases = conserved(span);
                    for (i, hit) in word.hits.iter().enumerate() {
                        if let Some(later) = word.hits.get(i + PREFETCH_LEAD) {
                            reference.prefetch(later.global - u64::from(later.left));
                        }
                        if (hit.left, hit.right) != span {
                            span = (hit.left, hit.right);
                            bases = conserved(span);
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

/// Seeds by query, position in the whole reference and offset in the query.
/// Small integers with the index of their seed sort faster than the seeds.
fn ordered(
    reference: &CanonicalReference,
    seeds: &[CandidateWindow],
    place: impl Fn(&CandidateWindow) -> (i128, usize),
) -> impl Iterator<Item = CandidateWindow> {
    const POSITION_BITS: u32 = 44;
    let mut keys: Vec<_> = seeds
        .iter()
        .enumerate()
        .map(|(i, seed)| {
            let (position, offset) = place(seed);
            let contig = &reference.contigs()[seed.contig_id as usize];
            // A read can begin before the first contig.
            let position = position + i128::from(contig.base_offset) + (1 << (POSITION_BITS - 1));
            debug_assert!(position >> POSITION_BITS == 0 && offset.max(i) >> 32 == 0);
            ((seed.query as u128) << POSITION_BITS | position as u128) << 64
                | (offset as u128) << 32
                | i as u128
        })
        .collect();
    keys.sort_unstable();
    keys.into_iter().map(|key| seeds[key as u32 as usize])
}

fn merge(
    reference: &CanonicalReference,
    queries: &[SearchRoute],
    seeds: &mut Vec<CandidateWindow>,
) -> crate::search::Result<()> {
    let capacity = Vec::with_capacity(seeds.capacity());
    let unmerged = std::mem::replace(seeds, capacity);
    for seed in ordered(reference, &unmerged, |s| (s.diagonal(), s.query_start)) {
        if let Some(last) = seeds.last_mut() {
            if (last.query, last.contig_id) == (seed.query, seed.contig_id)
                && last.diagonal() == seed.diagonal()
                && last.query_end >= seed.query_start
            {
                if seed.query_end > last.query_end {
                    let extension = seed.query_end - last.query_end;
                    if last.mismatches.0 == 0 {
                        // On the same diagonal, the shared part cannot have
                        // errors if the earlier window is exact.
                        last.mismatches = seed.mismatches;
                    } else {
                        last.mismatches =
                            last.mismatches.append(seed.mismatches, extension, || {
                                seed.suffix_mismatches(extension, reference, queries)
                            })?;
                    }
                    last.query_end = seed.query_end;
                }
                last.support_reference_end =
                    last.support_reference_end.max(seed.support_reference_end);
                last.sampling = last.sampling.coalesced(seed.sampling);
                last.max_word_conflicts = last.max_word_conflicts.max(seed.max_word_conflicts);
                continue;
            }
        }
        seeds.push(seed);
    }
    Ok(())
}

/// Keep the best merged seeds, and return whether any were dropped.
fn truncate(seeds: &mut Vec<CandidateWindow>, limit: usize) -> bool {
    if seeds.len() <= limit {
        return false;
    }
    // The order decides between equal seeds. In the whole reference, a read
    // that begins before its contig comes before the end of the previous one.
    seeds.sort_unstable_by_key(|s| (s.query, s.contig_id, s.diagonal() as i64, s.query_start));
    seeds.select_nth_unstable_by_key(limit, |s| {
        (
            Reverse(s.score()),
            s.max_word_conflicts,
            s.query,
            s.contig_id,
            s.support_reference_start,
        )
    });
    seeds.truncate(limit);
    true
}

/// Chain compatible words using newly covered bases, never scoring their
/// overlap twice. This rank allocates candidate work, not mapping scores.
fn chain(
    reference: &CanonicalReference,
    queries: &[SearchRoute],
    seeds: &[CandidateWindow],
) -> crate::search::Result<Vec<Chain>> {
    let mut chains: Vec<Chain> = Vec::with_capacity(seeds.len());
    for (i, seed) in seeds.iter().enumerate() {
        let length = seed.query_end - seed.query_start;
        let mut best = Chain {
            first: seed.query_start,
            parent: i,
            score: seed.score(),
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
            let upper = chains[j].score + gain - if gap > 0 { 3 + gap as i64 } else { 0 };
            if upper <= best.score {
                continue;
            }
            let score =
                upper - 3 * i64::from(seed.suffix_mismatches(gain as usize, reference, queries)?);
            if score > best.score {
                best.score = score;
                best.parent = j;
                best.first = chains[j].first;
            }
        }
        chains.push(best);
    }
    Ok(chains)
}

/// Reference position of the outermost base of a mate, as its seed implies.
fn outer(seed: &CandidateWindow, query: &SearchRoute) -> i128 {
    if query.reverse() {
        seed.diagonal() + (query.offset() + query.bases.len()) as i128 - 1
    } else {
        seed.diagonal() - query.offset() as i128
    }
}

/// The outer end of a mate by contig, orientation, space, position, strand and
/// seed, in one integer that sorts without branches. A seed index resolves exact ties.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct PairEnd(u128);

impl PairEnd {
    /// Positions fit these bits once moved by half their range, even those of a
    /// read that begins before its contig.
    const POSITION_BITS: u32 = 48;

    fn new(seed: usize, contig: u64, query: &SearchRoute, outer: i128) -> Self {
        let position = (outer + (1 << (Self::POSITION_BITS - 1))) as u128;
        debug_assert!(position >> Self::POSITION_BITS == 0);
        let group =
            (u128::from(contig) << 1 | query.orientation as u128) << 2 | query.space() as u128;
        let place = (group << Self::POSITION_BITS | position) << 1 | u128::from(query.reverse());
        Self(place << 32 | seed as u128)
    }

    fn seed(self) -> usize {
        self.0 as u32 as usize
    }

    fn reverse(self) -> bool {
        self.0 >> 32 & 1 != 0
    }

    fn place(self) -> u128 {
        self.0 >> 33
    }

    fn joins(self, other: Self, limit: u128) -> bool {
        self.place() >> Self::POSITION_BITS == other.place() >> Self::POSITION_BITS
            && self.place().abs_diff(other.place()) <= limit
    }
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
    let limit = template_bases as u128 + u128::from(max_mate_gap) - 1;
    let mut order: Vec<_> = seeds
        .iter()
        .enumerate()
        .map(|(i, seed)| {
            let query = &queries[seed.query];
            PairEnd::new(i, seed.contig_id, query, outer(seed, query))
        })
        .collect();
    order.sort_unstable();
    let mut active = std::collections::VecDeque::<usize>::with_capacity(seeds.len());
    for forward in [true, false] {
        active.clear();
        for (offset, end) in order.iter().enumerate() {
            while active.front().is_some_and(|&j| !end.joins(order[j], limit)) {
                active.pop_front();
            }
            let score = |end: PairEnd| chains[end.seed()].score;
            if end.reverse() != forward {
                while active
                    .back()
                    .is_some_and(|&j| score(order[j]) <= score(*end))
                {
                    active.pop_back();
                }
                active.push_back(offset);
            } else if let Some(&j) = active.front() {
                chains[end.seed()].partner = Some(order[j].seed());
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
        let mut chains = chain(reference, queries, seeds).map_err(MapperError::Search)?;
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
        // the length of its query, far below the bits of its field.
        const LENGTH_BITS: u32 = 29;
        let mut ranks: Vec<_> = (0..seeds.len())
            .map(|i| {
                let c = chains[i];
                let (score, span) = (c.paired_score(&chains), seeds[i].query_end - c.first);
                debug_assert!(score >> LENGTH_BITS == 0 && span >> LENGTH_BITS == 0);
                let scores = (score as u128) << LENGTH_BITS | c.score as u128;
                let conflicts = u128::from(u8::MAX - seeds[i].max_word_conflicts);
                let rank = (scores << 8 | conflicts) << LENGTH_BITS | span as u128;
                !rank << 32 | i as u128
            })
            .collect();
        ranks.sort_unstable();
        let order: Vec<_> = ranks.into_iter().map(|rank| rank as u32 as usize).collect();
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
        let bits = assess::assess(self.reference, query, self.seeds, parent, i)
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

/// Observed positions of each mate and of a resolved fragment.
fn observed_lengths(queries: &[SearchRoute]) -> [usize; 3] {
    let mut lengths = [0; 3];
    for query in queries {
        let length = &mut lengths[query.owner()];
        *length = (*length).max(query.offset() + query.bases.len());
    }
    lengths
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
    let index_for = |query: &SearchRoute| {
        indexes
            .iter()
            .find(|index| index.space() == query.space())
            .expect("validated search components")
    };
    for (id, query) in queries.iter().enumerate() {
        collect(
            reference,
            index_for(query),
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
                    merge(reference, queries, &mut seeds)?;
                    truncated |= truncate(&mut seeds, limit);
                }
                seeds.push(seed);
                Ok(())
            },
        )?;
    }
    merge(reference, queries, &mut seeds).map_err(MapperError::Search)?;
    if truncated {
        #[cfg(feature = "diagnostics")]
        crate::diagnostics::seed_limit_reached();
        for seed in &mut seeds {
            seed.sampling = seed.sampling.union(Sampling::HIT_LIMIT);
        }
    }
    // Assigned rather than shadowed, to free the unsorted seeds.
    seeds = ordered(reference, &seeds, |s| {
        (s.support_reference_end.into(), s.query_end)
    })
    .collect();
    let lengths = observed_lengths(queries);
    let limits = Selection::default();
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
    let local = budget
        .saturating_sub(SearchPolicy::primary_anchors())
        .min(SearchPolicy::local_anchors());
    if local > 0 {
        selected.extend(mate::rescue(&mut ranking, max_mate_gap, local)?);
    }
    #[cfg(feature = "diagnostics")]
    crate::diagnostics::rescued(selected.len() - primary);
    state.diagnostics.retained_anchors = selected.len() as u64;
    Ok((selected, state.diagnostics))
}
