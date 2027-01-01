//! Rescue an arm near a known mate. Each worker owns its scratch buffers.
//! Short words rank diagonals, never certify a placement or absence.
use super::banded_sw::{convert, Band, Profile, Trace, W};
use super::{verify::Prepared, ChemistryComparison, MAX_BASES};
use crate::fragment_record::AlignedOp;
use crate::mapper::policy::scaled;
use crate::reference::CanonicalReference;
use crate::search::SearchIndex;
use std::cmp::Reverse;
use std::ops::Range;

const LOCAL: u64 = crate::mapper::policy::MAX_LOCAL_GAP;
const POSTINGS_PER_KEY: usize = 256;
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
    pub(super) limited: bool,
    pub(super) neutral: bool,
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
        let digit = symbol.trailing_zeros() as usize;
        // A partial DNA call cannot supply an exact word. Converted
        // reference masks still carry their primary symbol in bit zero.
        if digit >= RADIX || (RADIX == 4 && !symbol.is_power_of_two()) {
            length = 0;
            key = 0;
            continue;
        }
        key = (key * RADIX + digit) % modulus;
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
            (MAX_BASES / 4) * POSTINGS_PER_KEY
        } else {
            0
        };
        let heads = (1 << 16) * size_of::<u16>();
        let peaks = count.max(far) * size_of::<(Reverse<u16>, u64)>();
        let hits = scaled(16, 4) * (size_of::<Hit>() + Self::trace_bytes(MAX_BASES));
        // Old rescue allocations are transient, see growth_bytes.
        scratch + heads + far * size_of::<u64>() + count * size_of::<u16>() + peaks + hits
    }

    pub(super) fn growth_bytes(gap: u64) -> usize {
        let count = if gap > LOCAL {
            (MAX_BASES / 4) * POSTINGS_PER_KEY
        } else {
            2 * gap as usize + 1
        };
        ((1 << 16) * size_of::<u16>()).max(count * size_of::<(Reverse<u16>, u64)>())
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
        if reference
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
            .is_err()
        {
            return false;
        }
        if self.neutral {
            // In non-directional data the opposite conversion must be
            // neutral during path selection, including gaps and clips.
            let base = if chemistry == C2T { b'A' } else { b'T' };
            let mask = convert(base, chemistry);
            for (x, code) in window.zip(&mut self.converted) {
                if *code == 1 && super::residual::neutral_base(chemistry, base, x, reference) {
                    *code |= mask;
                }
            }
        }
        true
    }

    #[cfg(test)]
    pub(super) fn align(
        &mut self,
        reference: &CanonicalReference,
        query: &Prepared,
        profile: &Profile,
        projected_start: i64,
    ) -> Option<Hit> {
        self.align_in(
            reference,
            query,
            profile,
            projected_start,
            contig(reference, projected_start.max(0) as u64)?.0,
            0,
        )
    }

    /// A single projected seed may overhang either edge of a contig.
    pub(super) fn align_in(
        &mut self,
        reference: &CanonicalReference,
        query: &Prepared,
        profile: &Profile,
        projected_start: i64,
        id: usize,
        minimum: i32,
    ) -> Option<Hit> {
        let n = query.bases().len() as i64;
        let end = projected_start.saturating_add(n + W as i64);
        let begin = projected_start.saturating_sub(W as i64).max(0) as u64;
        if end <= 0 || begin >= reference.base_count() {
            return None;
        }
        let c = &reference.contigs()[id];
        let bounds = c.base_offset..c.base_offset + c.base_length;
        let origin = begin.max(bounds.start);
        if !self.decode(
            reference,
            id,
            origin..bounds.end.min(end as u64),
            query.arm.chemistry,
        ) {
            return None;
        }
        self.dp_calls += 1;
        Band::align(
            profile,
            &self.converted,
            (projected_start - origin as i64) as isize,
            minimum,
            &mut self.scratch,
        )
        .map(|t| Hit::new(t, origin))
    }

    // Direct-address local words, with linked lists of all occurrences
    // in the query. Clear only the touched slots between fragments.
    fn vote<const RADIX: usize>(&mut self, profile: &Profile, first: u64, count: usize) {
        const K: usize = 8;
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
    }

    // For large gaps, bound the search by binary-searching the sorted
    // coordinates *within* each Format-5 tag. Never decode a genome-sized span.
    fn distant_peaks(&mut self, index: &SearchIndex, query: &Prepared, starts: Range<u64>) {
        self.peaks.clear();
        self.postings.clear();
        if index.space() != query.arm.space() {
            return;
        }

        // Only offsets and tags matter here. Stream them without building
        // a second list of quality-ranked seeds.
        let mut budget = 0;
        query.visit_keys(|key| {
            let bits = key.permuted;
            let run = index.isolate_tag_range(index.bucket_range(bits), index.tag(bits));
            let lower = |mut range: Range<usize>, position: u64| {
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
            let offset = key.start as u64;
            let lo = lower(run.clone(), starts.start + offset);
            let hi = lower(lo..run.end, starts.end + offset);
            self.limited |= hi - lo > POSTINGS_PER_KEY;
            // Grow only for actual hits. Even geometric growth must fit
            // the previous reservation of POSTINGS_PER_KEY per key.
            budget += POSTINGS_PER_KEY;
            let needed = self.postings.len() + (hi - lo).min(POSTINGS_PER_KEY);
            if needed > self.postings.capacity() {
                self.postings
                    .reserve_exact((2 * needed).min(budget) - self.postings.len());
            }
            self.postings.extend(
                index
                    .iter_coords(lo..hi.min(lo + POSTINGS_PER_KEY))
                    .filter_map(|p| p.checked_sub(offset)),
            );
        });
        self.postings.sort_unstable();
        self.peaks.reserve_exact(self.postings.len());
        for run in self.postings.chunk_by(|a, b| a == b) {
            self.peaks.push((Reverse(run.len() as u16), run[0]));
        }
    }

    pub(super) fn rescue(
        &mut self,
        reference: &CanonicalReference,
        index: &SearchIndex,
        query: &Prepared,
        anchor: u64,
        max_mate_gap: u64,
        before: Option<bool>,
    ) -> &[Hit] {
        self.hits.clear();
        self.limited = false;
        let Some((id, bounds)) = contig(reference, anchor) else {
            return &self.hits;
        };
        let n = query.bases().len();
        let profile = Profile::new(query);
        // A disjoint arm may consume only the reference on its own
        // side of the anchor. Clip the searchable window before voting.
        let bounds = match before {
            Some(true) => bounds.start..bounds.end.min(anchor + n as u64),
            Some(false) => anchor..bounds.end,
            None => bounds,
        };
        let range = |gap| {
            let lo = anchor.saturating_sub(gap).max(bounds.start);
            let hi = if before == Some(true) {
                anchor + 1
            } else {
                anchor.saturating_add(gap).saturating_add(1)
            };
            lo..hi.min(bounds.end)
        };
        let mut starts = range(max_mate_gap);
        let mut distant = max_mate_gap > LOCAL;
        if distant {
            self.distant_peaks(index, query, starts.clone());
            if self.peaks.is_empty() {
                // A short or broken query can have no Format-5 key at all.
                self.limited |= starts != range(LOCAL);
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
            if query.arm.chemistry == ChemistryComparison::Dna {
                self.vote::<4>(&profile, starts.start, count);
            } else {
                self.vote::<3>(&profile, starts.start, count);
            }
        }
        let max_peaks = scaled(16, 4);
        if self.peaks.len() > max_peaks {
            self.limited = true;
            self.peaks.select_nth_unstable(max_peaks);
            self.peaks.truncate(max_peaks);
        }
        self.peaks.sort_unstable();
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
            let d = (start - offset) as usize;
            self.dp_calls += 1;
            if let Some(trace) =
                Band::align(&profile, &self.converted, d as isize, 0, &mut self.scratch)
            {
                let hit = Hit::new(trace, offset);
                if !self.hits.contains(&hit) {
                    self.hits.push(hit);
                }
            }
        }
        self.hits
            .sort_unstable_by_key(|h| (Reverse(h.score), h.reference.start, h.reference.end));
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

    #[test]
    fn partial_dna_calls_interrupt_exact_words_without_choosing_one_allele() {
        let mut keys = Vec::new();
        words::<2, 4>(&[1, 2, 5, 4, 8], |i, k| keys.push((i, k)));
        assert_eq!(keys, [(0, 1), (3, 11)]);
        keys.clear();
        words::<2, 3>(&[1, 5, 4], |i, k| keys.push((i, k)));
        assert_eq!(keys, [(0, 0), (1, 2)]);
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
    fn unique_at_inclusive_edge_and_long_gap_posting_lookup() {
        let f = fixture();
        let mut work = Corridor::default();
        let query = prepared(&f.dna[301..451]);
        let hits = work.rescue(&f.reference, &f.index, &query, 101, 200, None);
        assert_eq!(hits.len(), 1);
        assert_eq!((hits[0].reference.clone(), hits[0].score), (301..451, 300));
        assert!(work.dp_calls() > 0);
        let query = prepared(&f.dna[6501..6621]);
        let hits = work.rescue(&f.reference, &f.index, &query, 80, 6500, None);
        assert_eq!(hits[0].reference, 6501..6621);
        assert!(!work.postings.is_empty());
        assert!(work.converted.len() <= 120 + 2 * W);
        let hit = work
            .align(&f.reference, &query, &Profile::new(&query), 6502)
            .unwrap();
        assert_eq!(hit.reference, 6501..6621);
    }

    #[test]
    fn an_incompatible_peak_cannot_consume_the_disjoint_window() {
        let f = fixture();
        let mut work = Corridor::default();
        let query = prepared(&f.dna[301..451]);
        for before in [false, true] {
            let anchor = if before { 501 } else { 101 };
            let hits = work.rescue(&f.reference, &f.index, &query, anchor, 200, Some(before));
            assert!(hits.iter().any(|h| h.reference == (301..451)));
            for hit in hits {
                assert!(if before {
                    hit.reference.end <= anchor + 150
                } else {
                    hit.reference.start >= anchor
                });
            }
        }
    }

    #[test]
    fn recovers_an_indel_and_does_not_bridge_contigs() {
        let f = fixture();
        let mut work = Corridor::default();
        let mut raw = f.dna[2220..2320].to_vec();
        raw.insert(49, b'C');
        let query = prepared(&raw);
        let hits = work.rescue(&f.reference, &f.index, &query, 2400, 420, None);
        assert_eq!(hits[0].reference, 2220..2320);
        assert!(hits[0].ops.contains(&AlignedOp::Insertion));
        let query = prepared(&f.dna[6960..7040]);
        let hits = work.rescue(&f.reference, &f.index, &query, 6995, 200, None);
        assert!(!hits.is_empty());
        assert!(hits.iter().all(|h| h.reference.end <= 7000));
    }

    #[test]
    fn keeps_repeat_ties_even_inside_one_band() {
        let f = fixture();
        let mut work = Corridor::default();
        let query = prepared(&f.dna[701..781]);
        let hits = work.rescue(&f.reference, &f.index, &query, 777, 420, None);
        assert_eq!(hits.iter().filter(|h| h.score == hits[0].score).count(), 2);
        assert_eq!(hits[0].score, hits[1].score);
        assert_eq!(hits[0].reference, 701..781);
        assert_eq!(hits[1].reference, 1053..1133);
        let query = prepared(&[b'A'; 80]);
        let hits = work.rescue(&f.reference, &f.index, &query, 1300, 100, None);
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
        let hits = work.rescue(&f.reference, &f.index, &query, 4350, 500, None);
        assert_eq!(hits[0].reference, 4141..4216);
        assert_eq!(hits[0].score, 2 * 75 - 7 * 7);
    }

    #[test]
    fn a_local_arm_requires_a_matching_word_before_alignment() {
        let f = fixture();
        let mut work = Corridor::default();
        let query = prepared(&f.dna[4933..4950]);
        let hits = work.rescue(&f.reference, &f.index, &query, 5000, 150, None);
        assert_eq!(hits[0].reference, 4933..4950);
        let mut divergent = f.dna[4975..5014].to_vec();
        for base in divergent.iter_mut().skip(7).step_by(8) {
            *base = crate::output::complement_base(*base);
        }
        let calls = work.dp_calls;
        let query = prepared(&divergent);
        let hits = work.rescue(&f.reference, &f.index, &query, 4975, 0, None);
        assert!(hits.is_empty());
        assert_eq!(work.dp_calls, calls);
    }
}
