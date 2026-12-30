//! Rescue an arm near a known mate. Each worker owns its scratch buffers.
//! Short words rank diagonals, never certify a placement or absence.
use super::banded_sw::{convert, Band, Profile, Trace, W};
use super::{keys::Keys, verify::Prepared, ChemistryComparison, MAX_BASES};
use crate::fragment_record::AlignedOp;
use crate::mapper::policy::scaled;
use crate::reference::CanonicalReference;
use crate::search::SearchIndex;
use std::cmp::Reverse;
use std::ops::Range;

const LOCAL: u64 = crate::mapper::policy::MAX_LOCAL_GAP;
const POSTINGS_PER_KEY: usize = 256;
const KEEP_WITHIN: i32 = 12;

#[derive(Clone, Copy)]
pub(super) struct CopyScope<'a> {
    pub(super) floor: i32,
    pub(super) retained: &'a [u64],
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Hit {
    pub(crate) score: i32,
    /// Offsets along the reference-facing query.
    pub(crate) read: Range<usize>,
    /// Absolute offsets into the canonical reference.
    pub(crate) reference: Range<u64>,
    pub(crate) ops: Vec<AlignedOp>,
}

impl Hit {
    fn new(trace: Trace, offset: u64) -> Self {
        Self {
            score: trace.score,
            read: trace.read,
            reference: offset + trace.reference.start as u64..offset + trace.reference.end as u64,
            ops: trace.ops,
        }
    }
}

#[derive(Default)]
pub(crate) struct Corridor {
    converted: Vec<u8>,
    heads: Vec<u16>,
    votes: Vec<u16>,
    peaks: Vec<(Reverse<u16>, u64)>,
    screens: Vec<(Reverse<i32>, u64)>,
    postings: Vec<u64>,
    pub(super) scratch: Vec<u8>,
    hits: Vec<Hit>,
    dp_calls: u64,
}

fn contig(reference: &CanonicalReference, pos: u64) -> Option<(usize, Range<u64>)> {
    let contigs = reference.contigs();
    let i = contigs
        .partition_point(|c| c.base_offset <= pos)
        .checked_sub(1)?;
    let c = &contigs[i];
    let end = c.base_offset + c.base_length;
    (pos < end).then_some((i, c.base_offset..end))
}

#[inline]
fn words<const K: usize, const RADIX: usize>(sequence: &[u8], mut visit: impl FnMut(usize, usize)) {
    let modulus = RADIX.pow(K as u32);
    let mut key = 0;
    let mut length = 0;
    for (i, &symbol) in sequence.iter().enumerate() {
        if usize::from(symbol) > RADIX {
            length = 0;
            key = 0;
            continue;
        }
        key = (key * RADIX + usize::from(symbol - 1)) % modulus;
        length += 1;
        if length >= K {
            visit(i + 1 - K, key);
        }
    }
}

impl Corridor {
    pub(super) fn workspace_bytes(gap: Option<u64>) -> usize {
        // The direct affine verifier also runs for unpaired reads.
        let count = gap.map_or(0, |g| (2 * g.min(LOCAL) + 1) as usize);
        let scratch = 2 * MAX_BASES * (2 * W + 1) + 2 * (count + MAX_BASES + 2 * W);
        let Some(gap) = gap else { return scratch };
        let far = if gap > LOCAL {
            super::certificate::MAX_KEYS * POSTINGS_PER_KEY
        } else {
            0
        };
        let heads = (1 << 16) * size_of::<u16>();
        let peaks = count.max(far) * size_of::<(Reverse<u16>, u64)>();
        let screens = count.div_ceil(W).max(scaled(16, 4)) * size_of::<(Reverse<i32>, u64)>();
        let hits = scaled(8, 4) * (size_of::<Hit>() + Self::trace_bytes(MAX_BASES));
        // Only one vector can grow at once.
        scratch
            + heads
            + far * size_of::<u64>()
            + count * size_of::<u16>()
            + peaks
            + screens
            + hits
            + heads.max(peaks)
    }

    pub(super) fn trace_bytes(length: usize) -> usize {
        4 * (length + W) * size_of::<AlignedOp>()
    }

    pub(super) fn heap_bytes(&self) -> usize {
        use crate::runtime::memory::vec_bytes;
        vec_bytes(&self.converted)
            + vec_bytes(&self.heads)
            + vec_bytes(&self.votes)
            + vec_bytes(&self.peaks)
            + vec_bytes(&self.screens)
            + vec_bytes(&self.postings)
            + vec_bytes(&self.scratch)
            + vec_bytes(&self.hits)
            + self.hits.iter().map(|h| vec_bytes(&h.ops)).sum::<usize>()
    }

    pub(crate) fn dp_calls(&self) -> u64 {
        self.dp_calls
    }

    fn decode(
        &mut self,
        reference: &CanonicalReference,
        id: usize,
        window: Range<u64>,
        chemistry: ChemistryComparison,
    ) -> bool {
        // Translate packed pairs directly into the alignment alphabet.
        const fn table(chemistry: ChemistryComparison) -> [[u8; 2]; 256] {
            let mut pairs = crate::reference::BASE_PAIRS;
            let mut i = 0;
            while i < 512 {
                let base = &mut pairs[i / 2][i % 2];
                if *base != 0 {
                    *base = convert(*base, chemistry);
                }
                i += 1;
            }
            pairs
        }
        use ChemistryComparison::*;
        self.converted.clear();
        let start = window.start - reference.contigs()[id].base_offset;
        reference
            .append_sequence(
                id as u64,
                start,
                window.end - window.start,
                &mut self.converted,
                match chemistry {
                    Dna => &const { table(Dna) },
                    G2A => &const { table(G2A) },
                    C2T => &const { table(C2T) },
                },
            )
            .is_ok()
    }

    /// A single projected seed may overhang either edge of a contig.
    pub(super) fn align(
        &mut self,
        reference: &CanonicalReference,
        query: &Prepared,
        profile: &Profile,
        projected_start: i64,
    ) -> Option<Hit> {
        self.align_above(reference, query, profile, projected_start, 0)
    }

    pub(super) fn align_above(
        &mut self,
        reference: &CanonicalReference,
        query: &Prepared,
        profile: &Profile,
        projected_start: i64,
        floor: i32,
    ) -> Option<Hit> {
        let n = query.bases().len() as i64;
        let end = projected_start.saturating_add(n + W as i64);
        let begin = projected_start.saturating_sub(W as i64).max(0) as u64;
        if end <= 0 || begin >= reference.base_count() {
            return None;
        }
        let mid =
            (projected_start.saturating_add(n / 2).max(0) as u64).min(reference.base_count() - 1);
        let (id, bounds) = contig(reference, mid)?;
        let origin = begin.max(bounds.start);
        if !self.decode(
            reference,
            id,
            origin..bounds.end.min(end as u64),
            query.arm.chemistry,
        ) {
            return None;
        }
        let band = Band::new(
            profile,
            &self.converted,
            (projected_start - origin as i64) as isize,
        );
        self.dp_calls += 1;
        let score = band.score(floor);
        if score < floor {
            return None;
        }
        band.finish(score, &mut self.scratch)
            .map(|t| Hit::new(t, origin))
    }

    // Direct-address local words, with linked lists of all occurrences
    // in the query. Clear only the touched slots between fragments.
    fn vote<const K: usize, const RADIX: usize>(
        &mut self,
        profile: &Profile,
        first: u64,
        count: usize,
    ) -> u16 {
        let size = RADIX.pow(K as u32);
        if self.heads.len() < size {
            self.heads.reserve_exact(size - self.heads.len());
            self.heads.resize(size, 0);
        }
        let mut next = [0u16; MAX_BASES];
        let mut touched = [0u16; MAX_BASES];
        let mut used = 0;
        words::<K, RADIX>(profile.bases(), |i, key| {
            next[i] = self.heads[key];
            if next[i] == 0 {
                touched[used] = key as u16;
                used += 1;
            }
            self.heads[key] = (i + 1) as u16;
        });
        self.votes.clear();
        self.votes.reserve_exact(count);
        self.votes.resize(count, 0);
        words::<K, RADIX>(&self.converted, |j, key| {
            let mut link = self.heads[key];
            while link != 0 {
                let i = usize::from(link - 1);
                if let Some(vote) = self.votes.get_mut(j.wrapping_sub(i)) {
                    *vote += 1;
                }
                link = next[i];
            }
        });
        for &key in &touched[..used] {
            self.heads[usize::from(key)] = 0;
        }
        let best = self.votes.iter().copied().max().unwrap_or(0);
        let floor = (best / 4).clamp(1, 4);
        self.peaks.clear();
        self.peaks.reserve_exact(count);
        for (d, &votes) in self.votes.iter().enumerate() {
            if votes >= floor {
                self.peaks.push((Reverse(votes), first + d as u64));
            }
        }
        best
    }

    // For large gaps, bound the search by binary-searching the sorted
    // coordinates *within* each Format-5 tag. Never decode a genome-sized span.
    fn distant_peaks(&mut self, index: &SearchIndex, query: &Prepared, starts: Range<u64>) {
        self.peaks.clear();
        self.postings.clear();
        if index.space() != query.arm.space() {
            return;
        }

        let mut keys = Keys::default();
        keys.prepare(query.arm, query.bases(), query.quality());
        self.postings
            .reserve_exact(keys.items().len() * POSTINGS_PER_KEY);
        for key in keys.items() {
            let bits = key.permuted();
            let run = index.isolate_tag_range(index.bucket_range(bits), index.tag(bits));
            let lower = |position: u64| {
                let mut range = run.clone();
                while !range.is_empty() {
                    let mid = range.start + range.len() / 2;
                    if index.coord_at(mid) < position {
                        range.start = mid + 1;
                    } else {
                        range.end = mid;
                    }
                }
                range.start
            };
            let offset = key.start() as u64;
            let lo = lower(starts.start + offset);
            let hi = lower(starts.end + offset);
            // Bound work per key even for near-homopolymer queries.
            self.postings.extend(
                index
                    .iter_coords(lo..hi.min(lo + POSTINGS_PER_KEY))
                    .filter_map(|p| p.checked_sub(offset)),
            );
        }
        self.postings.sort_unstable();
        self.peaks.reserve_exact(self.postings.len());
        for run in self.postings.chunk_by(|a, b| a == b) {
            self.peaks.push((Reverse(run.len() as u16), run[0]));
        }
    }

    /// Check every full-length diagonal in the inclusive local corridor.
    /// The sparse SW vote below cannot rule out an unvoted repeat.
    /// Return only the best two distinct coordinates on the concordant side, which
    /// suffice to establish the winning score and the closest competitor.
    /// Keep overlapping starts separate from concordant witnesses.
    pub(super) fn local_copies(
        reference: &CanonicalReference,
        query: &Prepared,
        edge: u64,
        gap: u64,
        neutral: bool,
        before: bool,
        scope: CopyScope<'_>,
    ) -> (impl Iterator<Item = (i32, u64)> + use<>, Option<i32>) {
        let scan = Self::scan_copies(reference, query, edge, gap, neutral, before, scope);
        (scan.0.into_iter().filter(|&(score, _)| score >= 24), scan.1)
    }

    #[inline(always)]
    fn scan_copies(
        reference: &CanonicalReference,
        query: &Prepared,
        edge: u64,
        gap: u64,
        neutral: bool,
        before: bool,
        scope: CopyScope<'_>,
    ) -> ([(i32, u64); 2], Option<i32>) {
        let CopyScope { floor, retained } = scope;
        let mut copies = [(23, 0); 2];
        // The inward edge is exclusive on the right. Locate its last
        // covered base even when the next contig begins at that edge.
        let inside = edge.saturating_sub(u64::from(!before));
        let Some((_, bounds)) = contig(reference, inside) else {
            return (copies, None);
        };
        let n = query.bases().len() as u64;
        if gap > LOCAL || bounds.end - bounds.start < n {
            return (copies, None);
        }
        let perfect = 2 * n as i32;
        let costs = super::verify::CostProfile::new(query);
        let past = bounds.end - n + 1;
        // For a preceding query, x + n <= edge is disjoint. Form the
        // first overlapping start before clamping it to the contig.
        let (range, overlap) = if before {
            let split = edge.saturating_sub(n - 1).max(bounds.start);
            (
                edge.saturating_sub(n + gap).max(bounds.start)..split,
                split..(edge + 1).min(past),
            )
        } else {
            (
                edge..(edge + gap + 1).min(past),
                edge.saturating_sub(n).max(bounds.start)..edge.min(past),
            )
        };
        let mut best_overlap = None;
        let mut cursor = crate::search::ContigCursor::new(reference);
        let hits = &mut copies;
        for (range, overlaps) in [(range, false), (overlap, true)] {
            for pos in range {
                let threshold = if overlaps {
                    best_overlap.unwrap_or(23).max(floor.saturating_sub(12))
                } else {
                    hits[1].0.max(floor - 1)
                };
                let ceiling = (perfect - threshold).max(0) as u32;
                if !costs.can_reach(reference, pos, ceiling, neutral, false) {
                    continue;
                }
                let limit = if neutral { u32::MAX } else { ceiling };
                let super::verify::Outcome::Complete(ev) =
                    query.verify_with_cursor(reference, pos as i64, limit, &mut cursor)
                else {
                    continue;
                };
                let score = if neutral {
                    super::residual::neutral_score(query, pos as i64, &ev, reference)
                } else {
                    perfect - ev.cost as i32
                };
                if overlaps {
                    // A retained start is scored against the anchor in
                    // the pair product. Keep scanning for a distinct start.
                    if score >= 24 && !retained.contains(&pos) {
                        best_overlap = best_overlap.max(Some(score));
                        if score == perfect {
                            break;
                        }
                    }
                } else if score > hits[1].0 {
                    hits[1] = (score, pos);
                    if hits[1].0 > hits[0].0 {
                        hits.swap(0, 1);
                    }
                }
            }
        }
        (copies, best_overlap)
    }

    pub(crate) fn rescue(
        &mut self,
        reference: &CanonicalReference,
        index: &SearchIndex,
        query: &Prepared,
        anchor: u64,
        max_mate_gap: u64,
    ) -> &[Hit] {
        self.rescue_side(reference, index, query, anchor, max_mate_gap, None)
    }

    pub(super) fn rescue_side(
        &mut self,
        reference: &CanonicalReference,
        index: &SearchIndex,
        query: &Prepared,
        anchor: u64,
        max_mate_gap: u64,
        before: Option<bool>,
    ) -> &[Hit] {
        self.hits.clear();
        let Some((id, bounds)) = contig(reference, anchor) else {
            return &self.hits;
        };
        let n = query.bases().len();
        let profile = Profile::new(query);
        let range = |gap| {
            anchor.saturating_sub(gap).max(bounds.start)
                ..anchor.saturating_add(gap).saturating_add(1).min(bounds.end)
        };
        let mut starts = range(max_mate_gap);
        let mut distant = max_mate_gap > LOCAL;
        if distant {
            self.distant_peaks(index, query, starts.clone());
            if self.peaks.is_empty() {
                // A short or broken query can have no Format-5 key at all.
                starts = range(LOCAL);
                distant = false;
            }
        }
        if !distant {
            let window = starts.start..(starts.end - 1 + n as u64).min(bounds.end);
            if !self.decode(reference, id, window, query.arm.chemistry) {
                return &self.hits;
            }
            let count = (starts.end - starts.start) as usize;
            let mut best = if query.arm.chemistry == ChemistryComparison::Dna {
                self.vote::<8, 4>(&profile, starts.start, count)
            } else if n >= 96 {
                self.vote::<10, 3>(&profile, starts.start, count)
            } else {
                0
            };
            if best < 2 && query.arm.chemistry != ChemistryComparison::Dna {
                best = self.vote::<8, 3>(&profile, starts.start, count);
            }
            if best < 2 {
                best = if query.arm.chemistry == ChemistryComparison::Dna {
                    self.vote::<4, 4>(&profile, starts.start, count)
                } else {
                    self.vote::<4, 3>(&profile, starts.start, count)
                };
            }
            if best == 0 {
                // With no exact word, tile the corridor with overlapping bands.
                // This is a heuristic rescue, never an unseen-score bound.
                for start in starts.clone().step_by(W) {
                    self.peaks.push((Reverse(0), start));
                }
            }
        }
        let max_peaks = scaled(16, 4);
        if self.peaks.len() > max_peaks && self.peaks[0].0 != Reverse(0) {
            self.peaks.select_nth_unstable(max_peaks);
            self.peaks.truncate(max_peaks);
        }
        self.peaks.sort_unstable();
        // The mate search will discard every traceback crossing its
        // anchor. Even with gaps, the band can shift a matched column
        // at most W bases from its diagonal. If all such disjoint paths
        // fall below the retention window of one legal diagonal, the
        // entire set of tracebacks can be skipped without changing it.
        if !distant
            && let Some(before) = before
            && let Some(&(_, first)) = self.peaks.first()
        {
            let lost = self
                .peaks
                .iter()
                .map(|&(_, start)| {
                    if before {
                        start.saturating_sub(anchor)
                    } else {
                        anchor.saturating_sub(start)
                    }
                })
                .min()
                .unwrap()
                .saturating_sub(W as u64)
                .min(n as u64);
            let limit = 2 * lost as i32 - KEEP_WITHIN;
            if limit > 0 {
                let offset = (first - starts.start) as usize;
                let diagonal = &self.converted[offset..];
                let mut deficit = 2 * n.saturating_sub(diagonal.len()) as i32;
                for ((&a, &b), &cost) in profile.bases().iter().zip(diagonal).zip(query.penalties())
                {
                    if a != b {
                        deficit += i32::from(cost);
                        if deficit >= limit {
                            break;
                        }
                    }
                }
                if deficit < limit {
                    return &self.hits;
                }
            }
        }
        self.screens.clear();
        self.screens.reserve_exact(self.peaks.len());
        let mut floor = 0;
        for i in 0..self.peaks.len() {
            let (_, start) = self.peaks[i];
            let Some(offset) = self.window_for(
                reference,
                query,
                id,
                bounds.clone(),
                if distant { None } else { Some(starts.start) },
                start,
            ) else {
                continue;
            };
            let band = Band::new(&profile, &self.converted, (start - offset) as isize);
            self.dp_calls += 1;
            let score = band.score(floor);
            if score > 0 {
                floor = floor.max(score - KEEP_WITHIN);
                self.screens.push((Reverse(score), start));
            }
        }
        self.screens.sort_unstable();
        let Some(&(Reverse(best), _)) = self.screens.first() else {
            return &self.hits;
        };
        for i in 0..self.screens.len() {
            let (Reverse(score), start) = self.screens[i];
            if best - score > KEEP_WITHIN || self.hits.len() == scaled(8, 4) {
                break;
            }
            let Some(offset) = self.window_for(
                reference,
                query,
                id,
                bounds.clone(),
                if distant { None } else { Some(starts.start) },
                start,
            ) else {
                continue;
            };
            let d = (start - offset) as usize;
            let trace = Band::new(&profile, &self.converted, d as isize)
                .finish(score, &mut self.scratch)
                .map(|t| Hit::new(t, offset));
            if let Some(hit) = trace {
                debug_assert_eq!(score, hit.score);
                if !self.hits.contains(&hit) {
                    self.hits.push(hit);
                }
            }
        }
        &self.hits
    }

    fn window_for(
        &mut self,
        reference: &CanonicalReference,
        query: &Prepared,
        id: usize,
        bounds: Range<u64>,
        local: Option<u64>,
        start: u64,
    ) -> Option<u64> {
        if let Some(origin) = local {
            return Some(origin);
        }
        let lo = start.saturating_sub(W as u64).max(bounds.start);
        let hi = (start + (query.bases().len() + W) as u64).min(bounds.end);
        self.decode(reference, id, lo..hi, query.arm.chemistry)
            .then_some(lo)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mapper::engine::{Arm, GenomicOrientation};
    use std::sync::OnceLock;

    const ARM: Arm = Arm {
        orientation: GenomicOrientation::Forward,
        chemistry: ChemistryComparison::G2A,
    };

    struct Fixture {
        dna: Vec<u8>,
        reference: CanonicalReference,
        index: SearchIndex,
    }

    fn fixture() -> &'static Fixture {
        static DATA: OnceLock<Fixture> = OnceLock::new();
        DATA.get_or_init(|| {
            let mut state = 119u64;
            let mut dna: Vec<_> = (0..7500)
                .map(|_| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                    b"ACGT"[(state >> 32) as usize % 4]
                })
                .collect();
            dna.copy_within(701..781, 1053);
            dna[1300..1400].fill(b'A');
            let dir = tempfile::tempdir().unwrap();
            let fasta = dir.path().join("test.fa");
            let root = dir.path().join("ref");
            std::fs::write(
                &fasta,
                [
                    b">first\n".as_slice(),
                    &dna[..7000],
                    b"\n>second\n",
                    &dna[7000..],
                    b"\n",
                ]
                .concat(),
            )
            .unwrap();
            crate::reference::prepare_reference(&fasta, &root).unwrap();
            let reference = CanonicalReference::open(&root).unwrap();
            let index = SearchIndex::open(&root, ARM.space(), &reference)
                .unwrap()
                .into_memory_meth();
            Fixture {
                dna,
                reference,
                index,
            }
        })
    }

    fn prepared(raw: &[u8]) -> Prepared {
        Prepared::new(ARM, raw, &vec![35; raw.len()], &[7; 256])
    }

    #[test]
    fn packed_corridor_covers_both_inclusive_edges_and_the_anchor() {
        let f = fixture();
        for chemistry in [
            ChemistryComparison::Dna,
            ChemistryComparison::C2T,
            ChemistryComparison::G2A,
        ] {
            let arm = Arm { chemistry, ..ARM };
            for before in [false, true] {
                for target in [if before { 301 } else { 701 }, 501] {
                    let mut raw = f.dna[target..target + 75].to_vec();
                    raw[16] = if raw[16] == b'A' { b'T' } else { b'A' };
                    let q = Prepared::new(arm, &raw, &[30; 75], &[7; 256]);
                    let neutral = chemistry != ChemistryComparison::Dna;
                    let hits = Corridor::local_copies(
                        &f.reference,
                        &q,
                        if before { 576 } else { 501 },
                        200,
                        neutral,
                        before,
                        CopyScope {
                            floor: 120,
                            retained: &[],
                        },
                    )
                    .0
                    .collect::<Vec<_>>();
                    assert!(hits
                        .iter()
                        .any(|&(score, pos)| pos == target as u64 && score >= 143));
                    assert!(hits.iter().all(|&(_, pos)| if before {
                        (301..=501).contains(&pos)
                    } else {
                        (501..=701).contains(&pos)
                    }));
                }
            }
        }
        let copies = Corridor::local_copies(
            &f.reference,
            &prepared(&f.dna[701..781]),
            957,
            176,
            false,
            true,
            CopyScope {
                floor: 150,
                retained: &[],
            },
        );
        assert!(copies.0.eq([(160, 701)]));
    }

    #[test]
    fn overlapping_copy_limits_confidence_without_becoming_a_concordant_hit() {
        let f = fixture();
        for before in [false, true] {
            let start = if before { 542 } else { 460 };
            let q = prepared(&f.dna[start..start + 75]);
            let (hits, overlap) = Corridor::local_copies(
                &f.reference,
                &q,
                if before { 576 } else { 501 },
                200,
                false,
                before,
                CopyScope {
                    floor: 120,
                    retained: &[],
                },
            );
            assert_eq!(overlap, Some(150));
            assert!(hits.into_iter().all(|(_, x)| x != start as u64));
            let (_, unseen) = Corridor::local_copies(
                &f.reference,
                &q,
                if before { 576 } else { 501 },
                200,
                false,
                before,
                CopyScope {
                    floor: 120,
                    retained: &[start as u64],
                },
            );
            assert!(unseen.is_none_or(|u| u < 150));
        }
    }

    #[test]
    fn overlap_partition_preserves_both_contig_edges_for_either_mate() {
        use GenomicOrientation::{Forward, Reverse};
        let f = fixture();
        for orientation in [Forward, Reverse] {
            for first in [false, true] {
                let before = first == (orientation == Forward);
                for start in [0, 6900, 7000, 7400] {
                    let mut raw = f.dna[start..start + 100].to_vec();
                    if orientation == Reverse {
                        raw.reverse();
                        raw.iter_mut()
                            .for_each(|b| *b = crate::output::complement_base(*b));
                    }
                    let q = Prepared::new(Arm { orientation, ..ARM }, &raw, &[30; 100], &[8; 256]);
                    let edge = start as u64 + if before { 80 } else { 100 };
                    let (mut hits, overlap) = Corridor::local_copies(
                        &f.reference,
                        &q,
                        edge,
                        200,
                        false,
                        before,
                        CopyScope {
                            floor: 120,
                            retained: &[],
                        },
                    );
                    assert_eq!(overlap, Some(200));
                    assert!(hits.all(|(_, pos)| pos != start as u64));
                }
            }
        }
    }

    #[test]
    fn unique_at_inclusive_edge_and_long_gap_posting_lookup() {
        let f = fixture();
        let mut work = Corridor::default();
        let query = prepared(&f.dna[301..451]);
        let hits = work.rescue(&f.reference, &f.index, &query, 101, 200);
        assert_eq!(hits.len(), 1);
        assert_eq!((hits[0].reference.clone(), hits[0].score), (301..451, 300));
        assert!(work.dp_calls() > 0);
        let query = prepared(&f.dna[6501..6621]);
        let hits = work.rescue(&f.reference, &f.index, &query, 80, 6500);
        assert_eq!(hits[0].reference, 6501..6621);
        assert!(!work.postings.is_empty());
        assert!(work.converted.len() <= 120 + 2 * W);
        let hit = work
            .align(&f.reference, &query, &Profile::new(&query), 6502)
            .unwrap();
        assert_eq!(hit.reference, 6501..6621);
    }

    #[test]
    fn band_precheck_keeps_every_rescuable_disjoint_traceback() {
        let f = fixture();
        let mut full = Corridor::default();
        let mut filtered = Corridor::default();
        for start in [301, 701, 1053, 2220, 6910] {
            for n in [56, 80, 150] {
                let mut raw = f.dna[start..start + n].to_vec();
                for variant in [None, Some(0), Some(7)] {
                    if let Some(j) = variant {
                        raw.insert(n / 2 + j, b'C');
                    }
                    let query = prepared(&raw);
                    for shift in [-176, -55, -23, -16, -1, 0, 16, 23, 55, 176] {
                        let anchor = (start as i64 + shift) as u64;
                        let hits = full.rescue(&f.reference, &f.index, &query, anchor, 220);
                        for before in [true, false] {
                            let actual = filtered.rescue_side(
                                &f.reference,
                                &f.index,
                                &query,
                                anchor,
                                220,
                                Some(before),
                            );
                            let allowed = |h: &&Hit| {
                                if before {
                                    h.reference.end <= anchor + raw.len() as u64
                                } else {
                                    h.reference.start >= anchor
                                }
                            };
                            assert!(hits
                                .iter()
                                .filter(allowed)
                                .eq(actual.iter().filter(allowed)));
                        }
                    }
                }
            }
        }
        assert!(filtered.dp_calls() < 2 * full.dp_calls());
    }

    #[test]
    fn recovers_an_indel_and_does_not_bridge_contigs() {
        let f = fixture();
        let mut work = Corridor::default();
        let mut raw = f.dna[2220..2320].to_vec();
        raw.insert(49, b'C');
        let query = prepared(&raw);
        let hits = work.rescue(&f.reference, &f.index, &query, 2400, 420);
        assert_eq!(hits[0].reference, 2220..2320);
        assert!(hits[0].ops.contains(&AlignedOp::Insertion));
        let query = prepared(&f.dna[6960..7040]);
        let hits = work.rescue(&f.reference, &f.index, &query, 6995, 200);
        assert!(!hits.is_empty());
        assert!(hits.iter().all(|h| h.reference.end <= 7000));
    }

    #[test]
    fn keeps_repeat_ties_even_inside_one_band() {
        let f = fixture();
        let mut work = Corridor::default();
        let query = prepared(&f.dna[701..781]);
        let hits = work.rescue(&f.reference, &f.index, &query, 777, 420);
        assert_eq!(hits.len(), 2);
        assert_eq!(hits[0].score, hits[1].score);
        assert_eq!(hits[0].reference, 701..781);
        assert_eq!(hits[1].reference, 1053..1133);
        let query = prepared(&[b'A'; 80]);
        let hits = work.rescue(&f.reference, &f.index, &query, 1300, 100);
        assert_eq!(hits[0].score, 160);
        assert_eq!(hits[1].score, 160);
        assert_ne!(hits[0].reference, hits[1].reference);
    }

    #[test]
    fn pbat_mate_with_no_matching_format_five_seed() {
        let f = fixture();
        let mut raw = f.dna[4141..4216].to_vec();
        for b in &mut raw {
            if *b == b'G' {
                *b = b'A';
            }
        }
        for b in raw.iter_mut().skip(7).step_by(10) {
            *b = if *b == b'T' { b'C' } else { b'T' };
        }
        let query = prepared(&raw);
        let mut work = Corridor::default();
        work.distant_peaks(&f.index, &query, 0..7000);
        assert!(work.postings.is_empty());
        let hits = work.rescue(&f.reference, &f.index, &query, 4350, 500);
        assert_eq!(hits[0].reference, 4141..4216);
        assert_eq!(hits[0].score, 2 * 75 - 7 * 7);
    }

    #[test]
    fn finds_short_chimera_arm_and_falls_back_without_word_votes() {
        let f = fixture();
        let mut work = Corridor::default();
        let query = prepared(&f.dna[4933..4950]);
        let hits = work.rescue(&f.reference, &f.index, &query, 5000, 150);
        assert_eq!(hits[0].reference, 4933..4950);
        let query = prepared(&f.dna[4975..4978]);
        let hits = work.rescue(&f.reference, &f.index, &query, 4975, 0);
        assert_eq!(hits[0].reference, 4975..4978);
        assert_eq!(hits[0].score, 6);
    }
}
