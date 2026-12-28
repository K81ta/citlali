//! Unrestricted placement fallback using the shared Format-5 syncmer index.
//!
//! Keeps 4-letter placement and conversion-rival rescoring authoritative downstream,
//! while extending deduplicated diagonals symmetrically in 3-letter space and retaining
//! conversion-equivalent rivals through selection.

use super::candidate::{
    self,
    assess::assess,
    mate,
    packed::{PackedQuery, Scan, MISMATCH},
    CandidateWindow, Chain, Mismatches, Ranking, Selection,
};
use super::{Sampling, SearchRoute};
use crate::input::ReadRole;
use crate::mapper::error::MapperError;
use crate::mapper::policy::{scaled, SearchPolicy};
use crate::reference::CanonicalReference;
use crate::search::meth::MethScratch;
use crate::search::ContigCursor;
use crate::search::SearchIndex;

/// Lost bits that end symmetric ungapped extension (matches `assess.rs`).
const ASSESSED_DROP: i32 = 24;

#[derive(Clone, Copy)]
struct RawHit {
    query: usize,
    contig_id: u64,
    query_start: usize,
    matched_bp: u8,
    ref_start: u64,
    sampling: Sampling,
}

impl RawHit {
    #[inline]
    fn diagonal(self) -> i128 {
        i128::from(self.ref_start) - self.query_start as i128
    }

    #[inline]
    fn query_end(self) -> usize {
        self.query_start + usize::from(self.matched_bp)
    }

    #[inline]
    fn ref_end(self) -> u64 {
        self.ref_start + u64::from(self.matched_bp)
    }
}

struct SymmetricExtend {
    gain: i32,
    best_gain: i32,
    best_len: usize,
    mm: u32,
    best_mm: u32,
}

impl SymmetricExtend {
    #[inline]
    fn new() -> Self {
        Self {
            gain: 0,
            best_gain: 0,
            best_len: 0,
            mm: 0,
            best_mm: 0,
        }
    }
}

impl Scan for SymmetricExtend {
    #[inline]
    fn matches(&mut self, at: usize, count: usize, bits: i32) {
        self.gain += bits;
        if self.gain > self.best_gain {
            self.best_gain = self.gain;
            self.best_len = at + count;
            self.best_mm = self.mm;
        }
    }

    #[inline]
    fn mismatches(&mut self, _: usize, count: usize) -> bool {
        self.gain -= MISMATCH * count as i32;
        self.mm += count as u32;
        self.best_gain - self.gain >= ASSESSED_DROP
    }
}

struct CountMismatches(u32);

impl Scan for CountMismatches {
    #[inline]
    fn matches(&mut self, _: usize, _: usize, _: i32) {}

    #[inline]
    fn mismatches(&mut self, _: usize, count: usize) -> bool {
        self.0 += count as u32;
        false
    }
}

// Raw hits live in a separate buffer from the retained, merged windows.
// Keep room for one full posting list, including diagnostic overrides.
fn raw_capacity(symbols: usize) -> usize {
    (candidate::anchors_per_base().saturating_mul(symbols)).max(candidate::max_postings())
}

/// Working memory upper bound for shared discovery across one template.
pub(super) fn workspace_bytes(symbols: usize, max_mate_gap: u64) -> usize {
    let seed_limit = candidate::anchors_per_base().saturating_mul(symbols);
    let raw_cap = raw_capacity(symbols);
    // Each flush may append a full batch to the previous truncated output.
    // The old and new windows coexist with the ordering keys during merging.
    let merged_peak = seed_limit.saturating_add(raw_cap);
    let merge = merged_peak.saturating_mul(2 * size_of::<CandidateWindow>() + size_of::<u128>());
    // PairEnd and rank keys are u128. The active queue and order use usize.
    // Allow for the leading-chain sort and its temporary buffer as well.
    let per_seed = size_of::<CandidateWindow>()
        + size_of::<Chain>()
        + size_of::<u128>()
        + size_of::<usize>()
        + size_of::<bool>()
        + 2 * size_of::<Option<i32>>()
        + 2 * size_of::<(i32, usize)>();
    let ranking = seed_limit
        .saturating_mul(per_seed)
        .saturating_add(symbols.saturating_mul(size_of::<u8>() + 2 * size_of::<i32>()))
        .saturating_add(mate::workspace_bytes(symbols, max_mate_gap));
    // MethScratch symbols, coverage, QueryKey, BucketRange and MatchRange, including
    // capacity growth, plus the largest posting sample.
    let meth_scratch = symbols
        .saturating_mul(2 * (1 + 1 + 24 + 16 + 16))
        .saturating_add(
            candidate::max_postings()
                .max(scaled(SearchPolicy::COMMON_SAMPLE, 16))
                .saturating_mul(size_of::<u64>()),
        );
    // Each nonempty route has at least one symbol. Both packed representations
    // store a nibble per base (rounded up per route) and eight padding bytes.
    let packed = symbols.saturating_mul(2 * (size_of::<PackedQuery>() + 1 + 8));
    raw_cap
        .saturating_mul(size_of::<RawHit>())
        .saturating_add(meth_scratch)
        .saturating_add(packed)
        .saturating_add(merge.max(ranking))
}

fn extend_side(
    reference: &CanonicalReference,
    packed: &PackedQuery<'_>,
    contig_id: u64,
    query_pos: usize,
    ref_pos: u64,
    reverse: bool,
) -> Result<(usize, u32), MapperError> {
    let contig = &reference.contigs()[contig_id as usize];
    let room = if reverse {
        query_pos.min(ref_pos as usize)
    } else {
        (packed.bases().len() - query_pos).min((contig.base_length - ref_pos) as usize)
    };
    if room == 0 {
        return Ok((0, 0));
    }
    let mut ext = SymmetricExtend::new();
    packed
        .scan(
            reference.packed_bases(),
            (query_pos, contig.base_offset + ref_pos),
            room,
            reverse,
            &mut ext,
        )
        .map_err(MapperError::Search)?;
    Ok((ext.best_len, ext.best_mm))
}

fn count_suffix_mismatches(
    reference: &CanonicalReference,
    packed: &PackedQuery<'_>,
    contig_id: u64,
    query_start: usize,
    ref_start: u64,
    len: usize,
) -> Result<u32, MapperError> {
    if len == 0 {
        return Ok(0);
    }
    let contig = &reference.contigs()[contig_id as usize];
    let mut mm = CountMismatches(0);
    packed
        .scan(
            reference.packed_bases(),
            (query_start, contig.base_offset + ref_start),
            len,
            false,
            &mut mm,
        )
        .map_err(MapperError::Search)?;
    Ok(mm.0)
}

fn flush_raw_hits(
    reference: &CanonicalReference,
    sym_packed: &[PackedQuery<'_>],
    raw_hits: &mut Vec<RawHit>,
    seeds: &mut Vec<CandidateWindow>,
    limit: usize,
) -> Result<bool, MapperError> {
    if raw_hits.is_empty() {
        return Ok(false);
    }
    // Bound capacity by the retained windows plus one batch even when a
    // normal Vec growth step would double the allocation.
    seeds.reserve_exact(raw_hits.len());
    raw_hits.sort_unstable_by_key(|h| (h.query, h.contig_id, h.diagonal(), h.query_start));
    let mut current: Option<CandidateWindow> = None;
    for hit in raw_hits.drain(..) {
        if let Some(cur) = current.as_mut() {
            if cur.query == hit.query
                && cur.contig_id == hit.contig_id
                && cur.diagonal() == hit.diagonal()
                && hit.query_start <= cur.query_end
            {
                if hit.query_end() <= cur.query_end {
                    cur.sampling = cur.sampling.coalesced(hit.sampling);
                    continue;
                }
                // `hit` matches in 3-letter space across `cur.query_end..hit.query_end()`,
                // so only the new right extension can introduce mismatches.
                let (right_len, right_mm) = extend_side(
                    reference,
                    &sym_packed[hit.query],
                    hit.contig_id,
                    hit.query_end(),
                    hit.ref_end(),
                    false,
                )?;
                cur.query_end = hit.query_end() + right_len;
                cur.support_reference_end = hit.ref_end() + right_len as u64;
                cur.mismatches = Mismatches::from_total(cur.mismatches.total() + right_mm);
                cur.sampling = cur.sampling.coalesced(hit.sampling);
                continue;
            }
            seeds.push(*cur);
        }
        let (left_len, left_mm) = extend_side(
            reference,
            &sym_packed[hit.query],
            hit.contig_id,
            hit.query_start,
            hit.ref_start,
            true,
        )?;
        let (right_len, right_mm) = extend_side(
            reference,
            &sym_packed[hit.query],
            hit.contig_id,
            hit.query_end(),
            hit.ref_end(),
            false,
        )?;
        current = Some(CandidateWindow {
            query: hit.query,
            contig_id: hit.contig_id,
            query_start: hit.query_start - left_len,
            query_end: hit.query_end() + right_len,
            support_reference_start: hit.ref_start - left_len as u64,
            support_reference_end: hit.ref_end() + right_len as u64,
            sampling: hit.sampling,
            mismatches: Mismatches::from_total(left_mm + right_mm),
        });
    }
    if let Some(cur) = current {
        seeds.push(cur);
    }
    merge_windows(reference, sym_packed, seeds)?;
    Ok(candidate::truncate(seeds, limit))
}

fn merge_windows(
    reference: &CanonicalReference,
    sym_packed: &[PackedQuery<'_>],
    seeds: &mut Vec<CandidateWindow>,
) -> Result<(), MapperError> {
    if seeds.len() <= 1 {
        return Ok(());
    }
    let unmerged = std::mem::replace(seeds, Vec::with_capacity(seeds.capacity()));
    for seed in candidate::ordered(reference, &unmerged, |s| (s.diagonal(), s.query_start)) {
        if let Some(last) = seeds.last_mut() {
            if last.query == seed.query
                && last.contig_id == seed.contig_id
                && last.diagonal() == seed.diagonal()
                && last.query_end >= seed.query_start
            {
                if seed.query_end > last.query_end {
                    let added = count_suffix_mismatches(
                        reference,
                        &sym_packed[last.query],
                        last.contig_id,
                        last.query_end,
                        last.support_reference_end,
                        seed.query_end - last.query_end,
                    )?;
                    last.query_end = seed.query_end;
                    last.support_reference_end = seed.support_reference_end;
                    last.mismatches = Mismatches::from_total(last.mismatches.total() + added);
                }
                last.sampling = last.sampling.coalesced(seed.sampling);
                continue;
            }
        }
        seeds.push(seed);
    }
    Ok(())
}

fn conv_bits(
    reference: &CanonicalReference,
    sym_packed: &[PackedQuery<'_>],
    seeds: &[CandidateWindow],
    ranking: &Ranking<'_>,
    cache: &mut [Option<i32>],
    i: usize,
) -> Result<i32, MapperError> {
    if let Some(bits) = cache[i] {
        return Ok(bits);
    }
    let query = &sym_packed[seeds[i].query];
    let bits = assess(reference, query, seeds, |j| ranking.chains[j].parent, i)
        .map_err(MapperError::Search)?;
    cache[i] = Some(bits);
    Ok(bits)
}

pub(super) fn paired_conv_bits(
    reference: &CanonicalReference,
    sym_packed: &[PackedQuery<'_>],
    seeds: &[CandidateWindow],
    ranking: &Ranking<'_>,
    cache: &mut [Option<i32>],
    i: usize,
) -> Result<i32, MapperError> {
    let partner = ranking.chains[i].partner.map_or(Ok(0), |j| {
        conv_bits(reference, sym_packed, seeds, ranking, cache, j)
    })?;
    Ok(conv_bits(reference, sym_packed, seeds, ranking, cache, i)? + partner)
}

/// Select chains using the standard 4-letter gate plus symmetric 3-letter
/// conversion-rival protection so methylated/unmethylated rivals survive into `state.rs`.
fn select_meth(
    reference: &CanonicalReference,
    seeds: &[CandidateWindow],
    queries: &[SearchRoute],
    sym_packed: &[PackedQuery<'_>],
    ranking: &mut Ranking<'_>,
    lengths: [usize; 3],
    limits: Selection,
) -> Result<(Vec<CandidateWindow>, bool), MapperError> {
    let mut selected = Vec::with_capacity(SearchPolicy::anchors());
    let mut chosen = vec![false; seeds.len()];
    let mut coverage = lengths.map(|length| vec![0_u8; length]);
    let mut best = lengths.map(|length| vec![0_i32; length]);
    let mut best_conv = lengths.map(|length| vec![0_i32; length]);
    let mut conv_cache = vec![None; seeds.len()];
    let mut perfect = [0_i32; 3];
    let mut perfect_conv = [0_i32; 3];
    for (i, query) in queries.iter().enumerate() {
        let owner = query.owner();
        let span = 0..query.bases.len();
        perfect[owner] = ranking.packed[i].perfect(span.clone()).max(perfect[owner]);
        perfect_conv[owner] = sym_packed[i].perfect(span).max(perfect_conv[owner]);
    }
    let covered = |chain: Chain, i: usize| {
        let seed = seeds[i];
        let query = &queries[seed.query];
        (
            query.owner(),
            query.observed_range(chain.first, seed.query_end),
        )
    };
    let mut competitors = 0usize;
    for pass in 0..2 {
        for n in 0..ranking.order.len() {
            let i = ranking.order[n];
            if chosen[i] {
                continue;
            }
            if pass == 1 && n >= limits.compared {
                return Ok((selected, true));
            }
            let chain = ranking.chains[i];
            let (owner, span) = covered(chain, i);
            if pass == 0
                && coverage[owner][span.clone()]
                    .iter()
                    .filter(|&&c| c == 0)
                    .take(SearchPolicy::MIN_SEED)
                    .count()
                    < SearchPolicy::MIN_SEED
            {
                continue;
            }
            let bits = ranking.paired_bits(i)?;
            let mut cached_conv = None;
            if pass == 1 {
                let reach = match (chain.partner, owner) {
                    (None, 0) => bits + perfect[1],
                    (None, 1) => bits + perfect[0],
                    _ => bits,
                };
                let close = best[owner][span.clone()]
                    .iter()
                    .filter(|&&b| b - reach <= limits.gate)
                    .take(SearchPolicy::MIN_SEED)
                    .count()
                    >= SearchPolicy::MIN_SEED;
                if !close && competitors >= limits.ungated {
                    let cbits = paired_conv_bits(
                        reference,
                        sym_packed,
                        seeds,
                        ranking,
                        &mut conv_cache,
                        i,
                    )?;
                    cached_conv = Some(cbits);
                    let reach_conv = match (chain.partner, owner) {
                        (None, 0) => cbits + perfect_conv[1],
                        (None, 1) => cbits + perfect_conv[0],
                        _ => cbits,
                    };
                    let close_conv = best_conv[owner][span]
                        .iter()
                        .filter(|&&b| b - reach_conv <= limits.gate)
                        .take(SearchPolicy::MIN_SEED)
                        .count()
                        >= SearchPolicy::MIN_SEED;
                    if !close_conv {
                        continue;
                    }
                }
                competitors += 1;
            }
            let cbits = match cached_conv {
                Some(cbits) => cbits,
                None => {
                    paired_conv_bits(reference, sym_packed, seeds, ranking, &mut conv_cache, i)?
                }
            };
            for mut j in std::iter::once(i).chain(chain.partner) {
                let (owner, span) = covered(ranking.chains[j], j);
                for b in &mut best[owner][span.clone()] {
                    *b = bits.max(*b);
                }
                for b in &mut best_conv[owner][span.clone()] {
                    *b = cbits.max(*b);
                }
                if chosen[j] {
                    continue;
                }
                for c in &mut coverage[owner][span] {
                    *c = c.saturating_add(1);
                }
                while !chosen[j] {
                    if selected.len() == limits.anchors {
                        return Ok((selected, true));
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
    Ok((selected, false))
}

/// A short template or periodic sequence may have no 17-base syncmer.
/// Scan a bounded reference directly for shorter exact support. This path
/// uses the canonical packed bases, never a second on-disk index.
fn rescue_short_support(
    reference: &CanonicalReference,
    queries: &[SearchRoute],
    hits: &mut Vec<CandidateWindow>,
) -> bool {
    use crate::reference::packed_base_at;
    const MAX_SCAN: u64 = 2 << 20;
    // On very small references we can also afford to cover internal
    // periodic intervals that lack syncmers but have seeded flanks.
    const MAX_SUPPLEMENT: u64 = 4096;
    if !hits.is_empty() && reference.base_count() > MAX_SUPPLEMENT {
        return false;
    }
    if reference.base_count() > MAX_SCAN {
        return true;
    }
    // Require one more base than the information needed to locate a
    // reference position. Random 8-mers flood larger references and can
    // crowd a genuine mate out of the corridor search.
    let position_bits = u64::BITS - reference.base_count().saturating_sub(1).leading_zeros();
    let k = (position_bits.div_ceil(2) as usize + 1).max(SearchPolicy::MIN_SEED);
    let mask = (1_u32 << (2 * k)) - 1;
    hits.reserve_exact(
        queries
            .iter()
            .map(|q| q.bases.len() * candidate::anchors_per_base())
            .sum(),
    );
    let mut limited = false;
    for (query, route) in queries.iter().enumerate() {
        // Link offsets by low bits of the exact word. The full-word comparison
        // below disambiguates collisions before any hit can be emitted.
        let mut first = [usize::MAX; 1024];
        let mut entries = Vec::with_capacity(route.bases.len());
        for (start, bases) in route.bases.windows(k).enumerate() {
            let Some(key) = bases.iter().try_fold(0_u32, |word, &base| {
                route
                    .space()
                    .digit(base)
                    .map(|d| (word << 2) | u32::from(d))
            }) else {
                continue;
            };
            let head = &mut first[key as usize & 1023];
            entries.push((key, start, *head));
            *head = entries.len() - 1;
        }
        if entries.is_empty() {
            continue;
        }
        let from = hits.len();
        let limit = from + route.bases.len() * candidate::anchors_per_base();
        #[cfg(feature = "diagnostics")]
        let mut examined = vec![(0_usize, 0_usize); route.bases.len()];
        'contigs: for (id, contig) in reference.contigs().iter().enumerate() {
            let mut word = 0_u32;
            let mut valid = 0;
            for i in 0..contig.base_length {
                let code = packed_base_at(reference.packed_bases(), contig.base_offset + i);
                if !code.is_power_of_two() {
                    valid = 0;
                    continue;
                }
                word = ((word << 2) | code.trailing_zeros()) & mask;
                valid += 1;
                if valid < k {
                    continue;
                }
                let mut link = first[word as usize & 1023];
                while let Some(&(key, offset, next)) = entries.get(link) {
                    link = next;
                    if key != word {
                        continue;
                    }
                    #[cfg(feature = "diagnostics")]
                    {
                        examined[offset].0 += 1;
                        examined[offset].1 += usize::from(hits.len() < limit);
                    }
                    if hits.len() == limit {
                        for hit in &mut hits[from..] {
                            hit.sampling =
                                Sampling::WORD_UNEXAMINED.union(Sampling::WORD_TIES_DROPPED);
                        }
                        limited = true;
                        break 'contigs;
                    }
                    hits.push(CandidateWindow {
                        query,
                        contig_id: id as u64,
                        query_start: offset,
                        query_end: offset + k,
                        support_reference_start: i + 1 - k as u64,
                        support_reference_end: i + 1,
                        mismatches: Mismatches::default(),
                        sampling: Sampling::NONE,
                    });
                }
            }
        }
        #[cfg(feature = "diagnostics")]
        for (_, offset, _) in entries {
            let (seen, kept) = examined[offset];
            crate::diagnostics::WordTally::default().finish(seen, seen, kept);
        }
    }
    limited
}

pub(super) fn discover(
    reference: &CanonicalReference,
    indexes: &[SearchIndex],
    queries: &[SearchRoute],
    max_mate_gap: u64,
) -> Result<(Vec<CandidateWindow>, bool), MapperError> {
    let count = queries.iter().map(|q| q.bases.len()).sum::<usize>();
    if count == 0 || queries.is_empty() {
        return Ok((Vec::new(), false));
    }
    let paired = queries.iter().any(|q| q.role() == Some(ReadRole::R1))
        && queries.iter().any(|q| q.role() == Some(ReadRole::R2));
    let seed_limit = candidate::anchors_per_base() * count;
    let raw_cap = raw_capacity(count);
    let post_limit = candidate::max_postings();
    let sample = scaled(SearchPolicy::COMMON_SAMPLE, 16);

    let sym_packed: Vec<PackedQuery<'_>> = queries
        .iter()
        .map(|q| PackedQuery::new_symmetric(q.space(), &q.bases))
        .collect();
    let mut meth_scratch = MethScratch::default();
    let mut raw_hits = Vec::with_capacity(raw_cap);
    let mut seeds = Vec::with_capacity(if paired { raw_cap } else { seed_limit });
    let mut unexamined = false;
    let mut truncated = false;
    let mut cursor = ContigCursor::new(reference);

    for (id, query) in queries.iter().enumerate() {
        let index = indexes
            .iter()
            .find(|index| index.space() == query.space())
            .expect("validated Format-5 search component");
        index
            .matching_meth_seeds(
                &query.bases,
                post_limit,
                sample,
                &mut meth_scratch,
                |word| {
                    let word_unexamined = word.unexamined() > 0;
                    unexamined |= word_unexamined;
                    let sampling = Sampling::WORD_UNEXAMINED.when(word_unexamined);
                    let matched_bp = usize::from(word.matched_bp);
                    for &global in word.globals {
                        let (contig_id, ref_start) = cursor.locate(global, matched_bp)?;
                        if raw_hits.len() == raw_cap {
                            truncated |= flush_raw_hits(
                                reference,
                                &sym_packed,
                                &mut raw_hits,
                                &mut seeds,
                                seed_limit,
                            )
                            .map_err(|e| crate::search::SearchError::Invalid(e.to_string()))?;
                        }
                        raw_hits.push(RawHit {
                            query: id,
                            contig_id,
                            query_start: word.start,
                            matched_bp: word.matched_bp,
                            ref_start,
                            sampling,
                        });
                    }
                    Ok(())
                },
            )
            .map_err(MapperError::Search)?;
    }

    truncated |= flush_raw_hits(
        reference,
        &sym_packed,
        &mut raw_hits,
        &mut seeds,
        seed_limit,
    )?;
    let dna = queries[0].space() == crate::search::SearchSpace::Dna;
    if dna {
        let previous = seeds.len();
        unexamined |= rescue_short_support(reference, queries, &mut seeds);
        if previous != seeds.len() {
            // Short rescues provide only exact support. Let the placement
            // solver extend them without treating flanking Ns as seeds.
            merge_windows(reference, &sym_packed, &mut seeds)?;
            truncated |= candidate::truncate(&mut seeds, seed_limit);
        }
    }
    if truncated {
        #[cfg(feature = "diagnostics")]
        crate::diagnostics::seed_limit_reached();
        for seed in &mut seeds {
            seed.sampling = seed.sampling.union(Sampling::HIT_LIMIT);
        }
    }
    if seeds.is_empty() {
        return Ok((Vec::new(), unexamined));
    }

    seeds = candidate::ordered(reference, &seeds, |s| {
        (s.support_reference_end.into(), s.query_end)
    })
    .collect();
    let lengths = candidate::observed_lengths(queries);
    let limits = Selection::default();
    let mut ranking = Ranking::new(reference, queries, &seeds, lengths, max_mate_gap, limits)?;
    let (mut selected, anchor_budget_reached) = if dna {
        candidate::select(&seeds, queries, &mut ranking, lengths, limits)?
    } else {
        select_meth(
            reference,
            &seeds,
            queries,
            &sym_packed,
            &mut ranking,
            lengths,
            limits,
        )?
    };
    #[cfg(feature = "diagnostics")]
    let primary = selected.len();
    if paired && dna {
        selected.extend(mate::rescue(&mut ranking, max_mate_gap)?);
    } else if paired {
        selected.extend(mate::rescue_symmetric(
            &mut ranking,
            &sym_packed,
            max_mate_gap,
        )?);
    }
    #[cfg(feature = "diagnostics")]
    crate::diagnostics::rescued(selected.len() - primary);
    #[cfg(feature = "diagnostics")]
    if anchor_budget_reached {
        crate::diagnostics::anchor_budget_reached();
    }
    Ok((selected, unexamined || anchor_budget_reached))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment::ObservedBlock;
    use crate::mapper::align::{ComparisonPolicy, MethConversion};
    use crate::mapper::discovery::RouteEvidence;
    use crate::mapper::model::GenomicOrientation;
    use crate::search::SearchSpace;

    fn fixture(contigs: &[Vec<u8>]) -> (CanonicalReference, SearchIndex) {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("input.fa");
        let root = dir.path().join("ref");
        let mut text = Vec::new();
        for (id, seq) in contigs.iter().enumerate() {
            text.extend(format!(">c{id}\n").bytes());
            text.extend_from_slice(seq);
            text.push(b'\n');
        }
        std::fs::write(&fasta, text).unwrap();
        crate::reference::prepare_reference(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let index = SearchIndex::open(&root, SearchSpace::C2t, &reference).unwrap();
        (reference, index)
    }

    #[test]
    fn symmetric_extension_crosses_retained_c_runs_in_both_directions() {
        let query = b"AGATAGGTACCCCCCGGATAGTA";
        let target = query.map(|b| if b == b'C' { b'T' } else { b });
        let (reference, _) = fixture(&[target.to_vec()]);
        let packed = PackedQuery::new_symmetric(SearchSpace::C2t, query);
        for (start, reverse) in [(0, false), (query.len(), true)] {
            assert_eq!(
                extend_side(&reference, &packed, 0, start, start as u64, reverse).unwrap(),
                (query.len(), 0)
            );
        }
    }

    #[test]
    fn conversion_rival_survives_after_four_better_scoring_decoys() {
        let bases = b"GTAGTTCACTAGCGGATCCTGTCGCAGTACGTTGCTACGATGCCATCAGGCCGATATAGCAGTAGGTGCCAAAAGATCATAACCGTCGTACAGTGG".to_vec();
        let mut contigs = vec![bases.clone()];
        for pos in [25, 38, 52, 67] {
            let mut decoy = bases.clone();
            decoy[pos] = if bases[pos] == b'A' { b'G' } else { b'A' };
            contigs.push(decoy);
        }
        let mut rival = bases.clone();
        for c in rival.iter_mut().filter(|b| **b == b'C').skip(3).take(6) {
            *c = b'T';
        }
        contigs.push(rival);
        let (reference, index) = fixture(&contigs);
        let query = SearchRoute {
            evidence: RouteEvidence::Raw(ObservedBlock {
                role: ReadRole::R1,
                start: 0,
                end: bases.len(),
            }),
            orientation: GenomicOrientation::Forward,
            comparison: ComparisonPolicy::Meth(MethConversion::C2T),
            bases,
        };
        let (selected, limited) = discover(
            &reference,
            &[index],
            &[query],
            SearchPolicy::DEFAULT_MAX_MATE_GAP,
        )
        .unwrap();
        assert!(!limited);
        let ids: Vec<_> = selected.iter().map(|w| w.contig_id).collect();
        assert_eq!(ids.first(), Some(&0));
        assert_eq!(ids.iter().position(|&id| id == 5), Some(5), "{ids:?}");
        assert_eq!(selected[5].mismatches.total(), 0);
    }
}
