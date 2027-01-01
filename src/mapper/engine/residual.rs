//! Competition between local clipping, affine alignment and a second
//! genomic origin. Endpoint scores are in physical query
//! order, even when the two arms switch genomic strand.
use super::corridor::Hit;
use super::verify::{Evidence, Prepared};
use super::{Arm, ChemistryComparison, GenomicOrientation};
use crate::fragment_record::AnalysisMode;

use crate::reference::CanonicalReference;
use std::ops::Range;

pub(super) const MIN_ARM: usize = 20;
pub(super) const CLIP_OPEN: i32 = 6;

fn ends(range: Range<usize>, len: usize) -> i32 {
    CLIP_OPEN * (i32::from(range.start > 0) + i32::from(range.end < len))
}

pub(crate) fn clip_cost(hit: &Hit, len: usize) -> i32 {
    ends(hit.read.clone(), len)
}

#[derive(Clone, Copy)]
pub(crate) struct Diagonal<'a> {
    pub(crate) query: &'a Prepared,
    pub(crate) projected_start: i64,
    pub(crate) evidence: Evidence,
    pub(crate) local: bool,
}

const LN_TWO: u64 = 2_977_044_472;
// The same minimum evidence for a second origin applies on either side
// of a sequenced junction and across an unobserved interval (Q32 nats).
const MIN_ORIGIN_COST: u64 = 12 << 32;

/// Given the first arm and conversion, an inward mate can start at up
/// to gap + 1 distances. A separate source has both orientations across
/// the reference. Charge their log ratio without a breakpoint penalty
/// inside the unobserved interval. A small reference cannot on its own
/// justify breaking a molecule. Round up to whole bits, then half-nats.
pub(super) fn separated_cost(bases: u64, gap: u64) -> i32 {
    let bases = bases.max(1);
    let inward = gap.saturating_add(1).min(bases);
    let choices = bases.saturating_mul(2).div_ceil(inward);
    let bits = u64::from(u64::BITS - (choices - 1).leading_zeros());
    (bits * LN_TWO).max(MIN_ORIGIN_COST).div_ceil(1 << 31) as i32
}

/// Charge the reference search, gap opening and junction in Q32 nats,
/// rounding once into the engine's two units per match.
pub(super) fn global_split(mode: AnalysisMode, bases: u64) -> i32 {
    let strands = if mode == AnalysisMode::Meth { 2 } else { 1 };
    let bits = u64::from(u64::BITS - bases.saturating_sub(1).leading_zeros()) + strands;
    let junction = if mode == AnalysisMode::Dna {
        2 << 32
    } else {
        LN_TWO
    };
    ((bits * LN_TWO + (7 << 32)).max(MIN_ORIGIN_COST) + junction).div_ceil(1 << 31) as i32
}

fn bit(mask: &[u64], i: usize) -> bool {
    mask[i / 64] & (1 << (i % 64)) != 0
}

/// Only refund a possible CpG conversion under the *other* chemistry.
/// Unrelated substitutions at a CpG retain their quality penalty.
fn neutral_at(query: &Prepared, i: usize, x: u64, reference: &CanonicalReference) -> bool {
    neutral_base(query.arm.chemistry, query.bases()[i], x, reference)
}

pub(super) fn neutral_base(
    chemistry: ChemistryComparison,
    base: u8,
    x: u64,
    reference: &CanonicalReference,
) -> bool {
    let begin = match (chemistry, base) {
        (ChemistryComparison::G2A, b'T') => x,
        (ChemistryComparison::C2T, b'A') if x > 0 => x - 1,
        _ => return false,
    };
    if begin >= reference.base_count().saturating_sub(1)
        || crate::reference::packed_base_at(reference.packed_bases(), begin) != 2
        || crate::reference::packed_base_at(reference.packed_bases(), begin + 1) != 4
    {
        return false;
    }
    if !reference.may_be_irregular(begin..begin + 2) {
        return true;
    }
    let contigs = reference.contigs();
    let end = contigs.partition_point(|c| c.base_offset <= begin);
    end > 0 && begin + 1 < contigs[end - 1].base_offset + contigs[end - 1].base_length
}

pub(super) fn neutralize(
    query: &Prepared,
    projected_start: i64,
    evidence: &mut Evidence,
    reference: &CanonicalReference,
) {
    for (word, bits) in evidence.mismatches.iter_mut().enumerate() {
        let mut remaining = *bits & query.refundable[word] & !evidence.outside[word];
        while remaining != 0 {
            let i = word * 64 + remaining.trailing_zeros() as usize;
            if neutral_at(query, i, (projected_start + i as i64) as u64, reference) {
                evidence.cost -= u32::from(query.penalties()[i]);
                *bits &= !(1 << (i % 64));
            }
            remaining &= remaining - 1;
        }
    }
}

pub(crate) fn neutral_score(
    query: &Prepared,
    projected_start: i64,
    evidence: &Evidence,
    reference: &CanonicalReference,
) -> i32 {
    let mut ev = *evidence;
    neutralize(query, projected_start, &mut ev, reference);
    query.bases().len() as i32 * 2 - ev.cost as i32
}

fn orient(arm: Arm, len: usize, range: Range<usize>) -> Range<usize> {
    if arm.orientation == GenomicOrientation::Reverse {
        len - range.end..len - range.start
    } else {
        range
    }
}

struct Profile {
    span: Range<usize>,
    score: Box<[i32]>,
    max_prefix: Option<i32>,
    max_suffix: Option<i32>,
}

fn cumulative_scores(
    d: &Diagonal<'_>,
    mode: AnalysisMode,
    reference: &CanonicalReference,
    score: &mut [i32],
) -> Range<usize> {
    let mut span = d.query.bases().len()..0;
    let len = d.query.bases().len();
    let mut evidence = d.evidence;
    if mode == AnalysisMode::Meth {
        neutralize(d.query, d.projected_start, &mut evidence, reference);
    }
    for j in 0..len {
        let i = orient(d.query.arm, len, j..j + 1).start;
        if !bit(&d.evidence.outside, i) {
            span.start = span.start.min(j);
            span.end = j + 1;
        }
        let mismatch = bit(&evidence.mismatches, i);
        score[j + 1] = score[j] + 2
            - if mismatch {
                i32::from(d.query.penalties()[i])
            } else {
                0
            };
    }
    span
}

/// Score the two possible sides of an observed junction in physical order.
/// Scheduling needs only the maxima. The final split decision also retains
/// the cumulative scores to compare compatible breakpoint positions.
fn profile(
    d: &Diagonal<'_>,
    mode: AnalysisMode,
    reference: &CanonicalReference,
    score: &mut [i32],
) -> (Range<usize>, Option<i32>, Option<i32>) {
    let len = d.query.bases().len();
    let span = cumulative_scores(d, mode, reference, score);
    let (mut max_prefix, mut max_suffix) = (None, None);
    // Each breakpoint requires at least MIN_ARM bases and
    // points on each side. Maximize independently, ignoring i <= j
    // when checking each side for sufficient support.
    if len >= 2 * MIN_ARM {
        let last = len - MIN_ARM;
        if span.start == 0 && span.end >= MIN_ARM {
            max_prefix = score[MIN_ARM..=last.min(span.end)]
                .iter()
                .copied()
                .max()
                .filter(|&v| v >= MIN_ARM as i32);
        }
        if span.end == len && span.start <= last {
            max_suffix = score[MIN_ARM.max(span.start)..=last]
                .iter()
                .min()
                .map(|v| score[len] - v)
                .filter(|&v| v >= MIN_ARM as i32);
        }
    }
    (span, max_prefix, max_suffix)
}

pub(super) fn flank_scores(
    d: &Diagonal<'_>,
    mode: AnalysisMode,
    reference: &CanonicalReference,
) -> [i32; 2] {
    let mut score = [0; super::MAX_BASES + 1];
    let (_, left, right) = profile(d, mode, reference, &mut score);
    [left.unwrap_or_default(), right.unwrap_or_default()]
}

impl Profile {
    fn new(d: &Diagonal<'_>, mode: AnalysisMode, reference: &CanonicalReference) -> Self {
        let mut score = vec![0; d.query.bases().len() + 1].into_boxed_slice();
        let (span, max_prefix, max_suffix) = profile(d, mode, reference, &mut score);
        Self {
            span,
            score,
            max_prefix,
            max_suffix,
        }
    }

    fn valid(&self, r: Range<usize>) -> bool {
        self.span.start <= r.start && self.span.end >= r.end
    }
}

// Linear local alignment over the portion within the contig.
fn clip(score: &[i32], span: &Range<usize>, end: usize) -> Option<(i32, Range<usize>)> {
    let mut best = None;
    let mut left = span.start;
    for right in left + MIN_ARM..=end.min(span.end) {
        let start = right - MIN_ARM;
        let cost = |i: usize| score[i] + CLIP_OPEN * i32::from(i > 0);
        if cost(start) < cost(left) {
            left = start;
        }
        let score = score[right] - score[left] - ends(left..right, end);
        if score > 0 && best.as_ref().is_none_or(|(s, _)| *s < score) {
            best = Some((score, left..right));
        }
    }
    best
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Junction {
    score: i32,
    left: usize,
    right: usize,
    fixed_right: usize,
}

/// Maximize A[i] + B[n] - B[j] - split for i <= j, keeping the best
/// prefix so far. An unplaced observation already loses its match reward.
/// The extrema of equally good breakpoints delimit the uncertain overlap.
fn junction(a: &Profile, b: &Profile, n: usize, penalty: i32, min_arm: usize) -> Option<Junction> {
    if a.span.start != 0 || b.span.end < n {
        return None;
    }
    let mut best: Option<Junction> = None;
    let mut prefix = None;
    for j in min_arm..=n.saturating_sub(min_arm) {
        if j <= a.span.end && a.score[j] >= min_arm as i32 {
            let value = a.score[j];
            if prefix.is_none_or(|(v, _)| value > v) {
                prefix = Some((value, j));
            }
        }
        let Some((value, i)) = prefix else { continue };
        let suffix = b.score[n] - b.score[j];
        if j < b.span.start || suffix < min_arm as i32 {
            continue;
        }
        let score = value + suffix - penalty;
        match &mut best {
            Some(found) if found.score == score => {
                // Prefix indices never decrease. The first tied pair
                // already has the leftmost i, and j advances on each tie.
                found.fixed_right = j;
            }
            Some(found) if found.score > score => {}
            _ => {
                best = Some(Junction {
                    score,
                    left: i,
                    right: j,
                    fixed_right: j,
                })
            }
        }
    }
    best
}

/// An ungapped arm in reference order. Its edges and the guarded columns
/// are ranges, so a path costs the same however long the read is.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Piece {
    pub(super) arm: Arm,
    pub(super) read: Range<usize>,
    pub(super) certain: Range<usize>,
    pub(super) start: u64,
}

fn piece(d: &Diagonal<'_>, range: Range<usize>, certain: Range<usize>) -> Piece {
    let arm = d.query.arm;
    let len = d.query.bases().len();
    let read = orient(arm, len, range);
    Piece {
        arm,
        certain: orient(arm, len, certain),
        start: (d.projected_start + read.start as i64) as u64,
        read,
    }
}

pub(super) fn workspace_bytes(diagonals: usize, length: usize) -> usize {
    diagonals * (size_of::<Profile>() + (length + 1) * size_of::<i32>()) + 3 * size_of::<Piece>()
}

/// Arm selection already happened on fragment evidence. Stream each
/// measured path directly into fragment competition. An independent
/// clip or split score cannot decide whether it fits a partner.
pub(super) fn resolve(
    reference: &CanonicalReference,
    mode: AnalysisMode,
    arms: &[Diagonal<'_>],
    minimum: i32,
    mut visit: impl FnMut(i32, &[Piece]),
) -> bool {
    let Some(first) = arms.first() else {
        return false;
    };
    let n = first.query.bases().len();
    let local = arms.iter().any(|d| d.local);
    let global = global_split(mode, reference.base_count());
    let split = 2 * n as i32 - global;
    let mut emit_clip = |d: &Diagonal<'_>, scores: &[i32], span: &Range<usize>| {
        if let Some((score, r)) = clip(scores, span, n)
            && r.len() < n
            && score > minimum
        {
            visit(score, &[piece(d, r.clone(), r)]);
        }
    };
    // Without an eligible junction only independent clips remain.
    // Local rescue emits junctions only. A single diagonal cannot form
    // a two-way split, but the DNA three-way pass may reuse it.
    let triple =
        !local && mode == AnalysisMode::Dna && n >= 3 * MIN_ARM && split - global > minimum;
    if n < 2 * MIN_ARM || split <= minimum || (arms.len() == 1 && !triple) {
        if !local && n > MIN_ARM {
            let mut score = [0; super::MAX_BASES + 1];
            for d in arms {
                let span = cumulative_scores(d, mode, reference, &mut score);
                emit_clip(d, &score, &span);
            }
        }
        return false;
    }
    let profiles: Vec<_> = arms
        .iter()
        .map(|d| {
            let p = Profile::new(d, mode, reference);
            if !local {
                emit_clip(d, &p.score, &p.span);
            }
            p
        })
        .collect();
    for (a, pa) in arms.iter().zip(&profiles) {
        let Some(prefix) = pa.max_prefix else {
            continue;
        };
        for (b, pb) in arms.iter().zip(&profiles) {
            let Some(suffix) = pb.max_suffix else {
                continue;
            };
            if prefix + suffix - global <= minimum
                || (local && a.local == b.local)
                || a.query.arm.original_conversion() != b.query.arm.original_conversion()
                || (a.query.arm == b.query.arm
                    && a.projected_start == b.projected_start
                    && a.evidence == b.evidence)
            {
                continue;
            }
            if let Some(j) = junction(pa, pb, n, global, MIN_ARM) {
                // Guard the two bases beside each extremal breakpoint:
                // chance matches can extend a bisulfite arm across a CpG.
                // A contig boundary constrains how far the opposite arm
                // could extend. Keep the representative CIGAR unchanged.
                let guard = if mode == AnalysisMode::Dna { 0 } else { 2 };
                let left = j.left - guard.min(j.left.saturating_sub(pb.span.start));
                let right = j.fixed_right + guard.min(pa.span.end.saturating_sub(j.fixed_right));
                // An internal run of microhomology can shift a junction
                // without changing its score. Minimize worst displacement
                // for display only when the central cut is itself optimal.
                // Keep uncertainty over the full interval on both arms.
                let mid = j.left.midpoint(j.fixed_right);
                let (end, start) = if j.left == j.right
                    && mid <= pa.span.end
                    && pa.score[mid] >= MIN_ARM as i32
                    && pb.score[n] - pb.score[mid] >= MIN_ARM as i32
                    && pa.score[mid] + pb.score[n] - pb.score[mid] - global == j.score
                {
                    (mid, mid)
                } else {
                    (j.left, j.right)
                };
                visit(
                    j.score,
                    &[piece(a, 0..end, 0..left), piece(b, start..n, right..n)],
                );
            }
        }
    }
    // A strong internal DNA segment can leave two independently seeded
    // flanks. A two-way breakpoint cannot represent that placement. Extend
    // each end of the internal clip, paying for both additional origins.
    if triple {
        // Budget triple junction evaluations before scoring, independently
        // of the number or score of the already measured two-piece paths.
        let mut triples = crate::mapper::policy::scaled(64, 4);
        for (mid, pm) in arms.iter().zip(&profiles) {
            let Some((_, r)) = clip(&pm.score, &pm.span, n) else {
                continue;
            };
            if r.start < MIN_ARM || n - r.end < MIN_ARM {
                continue;
            }
            let middle = pm.score[r.end] - pm.score[r.start];
            for (a, pa) in arms.iter().zip(&profiles) {
                if !pa.valid(0..r.start) || pa.score[r.start] <= global {
                    continue;
                }
                for (b, pb) in arms.iter().zip(&profiles) {
                    let tail = pb.score[n] - pb.score[r.end];
                    if !pb.valid(r.end..n) || tail <= global {
                        continue;
                    }
                    if triples == 0 {
                        return true;
                    }
                    triples -= 1;
                    visit(
                        pa.score[r.start] + middle + tail - 2 * global,
                        &[
                            piece(a, 0..r.start, 0..r.start),
                            piece(mid, r.clone(), r.clone()),
                            piece(b, r.end..n, r.end..n),
                        ],
                    );
                }
            }
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;
    #[derive(Debug, PartialEq, Eq)]
    struct Resolution {
        score: i32,
        pieces: Vec<Piece>,
    }
    fn resolve(
        reference: &CanonicalReference,
        mode: AnalysisMode,
        arms: &[Diagonal<'_>],
    ) -> Vec<Resolution> {
        let mut hits = Vec::new();
        let limited = super::resolve(reference, mode, arms, i32::MIN, |score, pieces| {
            hits.push(Resolution {
                score,
                pieces: pieces.to_vec(),
            })
        });
        assert!(!limited);
        hits.sort_by_key(|h| std::cmp::Reverse(h.score));
        hits
    }
    use crate::fragment_record::AlignedOp;
    use crate::mapper::engine::corridor::Corridor;

    const OT: Arm = Arm {
        orientation: GenomicOrientation::Forward,
        chemistry: ChemistryComparison::C2T,
    };
    const OB: Arm = Arm {
        orientation: GenomicOrientation::Reverse,
        chemistry: ChemistryComparison::G2A,
    };
    const CTOB: Arm = Arm {
        orientation: GenomicOrientation::Forward,
        chemistry: ChemistryComparison::G2A,
    };
    const CTOT: Arm = Arm {
        orientation: GenomicOrientation::Reverse,
        chemistry: ChemistryComparison::C2T,
    };

    fn reference(seq: &[u8]) -> CanonicalReference {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("test.fa");
        let path = dir.path().join("ref");
        std::fs::write(&fasta, [b">chr\n".as_slice(), seq, b"\n"].concat()).unwrap();
        crate::reference::prepare_reference(&fasta, &path).unwrap();
        CanonicalReference::open(&path).unwrap()
    }
    fn query(arm: Arm, seq: &[u8]) -> Prepared {
        Prepared::new(arm, seq, &vec![35; seq.len()], &[8; 256])
    }
    fn verify<'a>(
        reference: &CanonicalReference,
        query: &'a Prepared,
        projected_start: i64,
    ) -> Diagonal<'a> {
        let Some(evidence) = query.verify(reference, projected_start) else {
            panic!("outside fixture")
        };
        Diagonal {
            query,
            projected_start,
            evidence,
            local: false,
        }
    }

    // Enumerate every valid pair independently of the running prefix maximum.
    fn exhaustive_junction(
        a: &Profile,
        b: &Profile,
        n: usize,
        penalty: i32,
        min: usize,
    ) -> Option<Junction> {
        let mut best: Option<Junction> = None;
        for j in min..=n.saturating_sub(min) {
            let suffix = b.score[n] - b.score[j];
            if !b.valid(j..n) || suffix < min as i32 {
                continue;
            }
            for i in min..=j {
                if !a.valid(0..i) || a.score[i] < min as i32 {
                    continue;
                }
                let score = a.score[i] + suffix - penalty;
                match &mut best {
                    Some(h) if h.score == score => {
                        h.left = h.left.min(i);
                        h.fixed_right = j;
                    }
                    Some(h) if h.score > score => {}
                    _ => {
                        best = Some(Junction {
                            score,
                            left: i,
                            right: j,
                            fixed_right: j,
                        })
                    }
                }
            }
        }
        best
    }

    #[test]
    fn split_bounds_preserve_ties_and_microhomology() {
        let reference = reference(&[b'A'; 1024]);
        let mut state = 57_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 32) as usize
        };
        for trial in 0..384 {
            let mode = [
                AnalysisMode::Dna,
                AnalysisMode::Meth,
                AnalysisMode::MethPbat,
            ][trial % 3];
            let n = 38 + next() % 80;
            let cut = n / 2;
            let overlap = next() % 12;
            let q = Prepared::new(OT, &vec![b'A'; n], &vec![35; n], &[6; 256]);
            let mut arms = Vec::new();
            for k in 0..5 {
                let mut d = verify(&reference, &q, 128 * k);
                d.local = trial % 2 == 0 || (k >= 3 && next() % 2 == 0);
                for i in 0..n {
                    let mismatch = match k {
                        0 => i >= cut + overlap,
                        1 => i < cut,
                        2 => i < cut || (trial % 4 < 2 && i == n - 1),
                        _ => next() % 5 == 0,
                    };
                    if mismatch {
                        d.evidence.mismatches[i / 64] |= 1 << (i % 64);
                        d.evidence.cost += 6;
                    }
                    if (k == 3 && i < overlap) || (k == 4 && i >= n - overlap) {
                        d.evidence.outside[i / 64] |= 1 << (i % 64);
                    }
                }
                arms.push(d);
            }
            let profiles: Vec<_> = arms
                .iter()
                .map(|d| Profile::new(d, mode, &reference))
                .collect();
            for pa in &profiles {
                for pb in &profiles {
                    let (cost, min) = (global_split(mode, reference.base_count()), MIN_ARM);
                    let expected = exhaustive_junction(pa, pb, n, cost, min);
                    assert_eq!(junction(pa, pb, n, cost, min), expected);
                    if let Some(j) = expected {
                        assert!(pa.max_prefix.unwrap() + pb.max_suffix.unwrap() - cost >= j.score);
                    }
                }
            }
        }
    }

    #[test]
    fn lower_quality_residual_keeps_its_measured_clipped_path() {
        let reference = reference(&[b'A'; 64]);
        let seq = [[b'A'; 32], [b'G'; 32]].concat();
        for q in [15, 35] {
            let query = Prepared::new(OT, &seq, &[q; 64], &[8; 256]);
            let arms = [verify(&reference, &query, 0)];
            let clip = &resolve(&reference, AnalysisMode::MethDirectional, &arms)[0];
            assert_eq!(clip.score, 58);
            assert_eq!(clip.pieces[0].read, 0..32);
            assert_eq!(ends(clip.pieces[0].read.clone(), 64), 6);
        }
    }

    #[test]
    fn clip_only_pass_keeps_input_order_and_strict_floor() {
        let reference = reference(&[b'A'; 96]);
        let q = query(OT, &[[b'A'; 24].as_slice(), &[b'G'; 8]].concat());
        let mut arms = [verify(&reference, &q, 48), verify(&reference, &q, 0)];
        let clips = |arms: &[Diagonal<'_>], minimum| {
            let mut result = Vec::new();
            let limited = super::resolve(
                &reference,
                AnalysisMode::MethDirectional,
                arms,
                minimum,
                |score, pieces| result.push((score, pieces[0].start, pieces[0].read.clone())),
            );
            assert!(!limited);
            result
        };
        assert_eq!(clips(&arms, 41), [(42, 48, 0..24), (42, 0, 0..24)]);
        assert!(clips(&arms, 42).is_empty());
        arms[1].local = true;
        assert!(clips(&arms, 41).is_empty());
    }

    #[test]
    fn all_clips_survive_a_late_better_candidate() {
        let reference = reference(&[b'A'; 64]);
        let weak = query(OT, &[[b'A'; 32], [b'G'; 32]].concat());
        let strong = query(OT, &[[b'A'; 40].as_slice(), &[b'G'; 24]].concat());
        let mut arms = (0..256)
            .map(|_| verify(&reference, &weak, 0))
            .collect::<Vec<_>>();
        arms.push(verify(&reference, &strong, 0));
        let hits = resolve(&reference, AnalysisMode::MethDirectional, &arms);
        assert_eq!(hits.len(), 257);
        assert_eq!(hits[0].score, 74);
        assert_eq!(hits[256].score, 58);
    }

    #[test]
    fn affine_indel_beats_clipping_and_genomic_split() {
        let seq = b"AGTAGCGAAAGGTACGAAGTTGGAAGTACCCGATAGGGGATCTGTACTACTGACAGCCGTAAGG";
        let reference = reference(&[seq.as_slice(), b"GG"].concat());
        let raw = [&seq[..30], b"A", &seq[30..]].concat();
        let q = query(OT, &raw);
        let hit = Corridor::default()
            .align(
                &reference,
                &q,
                &super::super::banded_sw::Profile::new(&q),
                0,
            )
            .unwrap();
        let a = verify(&reference, &q, 0);
        let b = verify(&reference, &q, 1);
        assert!(hit.ops.contains(&AlignedOp::Insertion));
        assert_eq!(hit.score, (seq.len() * 2) as i32 - 8);
        assert!(resolve(&reference, AnalysisMode::MethDirectional, &[a, b])
            .iter()
            .all(|r| r.score < hit.score));
    }

    #[test]
    fn strand_switches_preserve_xr_and_pay_the_searched_space() {
        for (mode, a, b, suffix, second) in [
            (AnalysisMode::MethDirectional, OT, OB, b'G', b'C'),
            (AnalysisMode::MethPbat, CTOB, CTOT, b'C', b'G'),
        ] {
            let raw = [[b'A'; 32], [suffix; 32]].concat();
            let reference = reference(&[[b'A'; 64], [second; 64], [second; 64]].concat());
            let left = query(a, &raw);
            let right = query(b, &raw);
            assert_eq!(a.original_conversion(), b.original_conversion());
            let mut arms = [
                verify(&reference, &left, 0),
                verify(&reference, &right, 64),
                verify(&reference, &right, 128),
            ];
            for local in [false, true] {
                arms[1].local = local;
                let results = resolve(&reference, mode, &arms);
                let result = &results[0];
                assert_eq!(result.pieces.len(), 2);
                assert_eq!(
                    result.score,
                    128 - global_split(mode, reference.base_count())
                );
                assert_eq!(result.pieces[0].arm, a);
                assert_eq!(result.pieces[1].arm, b);
                assert_eq!(result.pieces[0].read, 0..32);
                assert_eq!(result.pieces[1].read, 0..32);
                assert_eq!(
                    results.iter().filter(|r| r.score == result.score).count(),
                    if local { 1 } else { 2 }
                );
            }
        }
        assert_ne!(OT.original_conversion(), CTOT.original_conversion());
        assert_ne!(OB.original_conversion(), CTOB.original_conversion());
    }

    #[test]
    fn retention_does_not_change_short_arm_eligibility() {
        for (arm, mode, base, retained, converted) in [
            (OT, AnalysisMode::MethDirectional, b'A', b'C', b'T'),
            (CTOB, AnalysisMode::MethPbat, b'C', b'G', b'A'),
        ] {
            let reference = reference(&[[base; 64], [converted; 64]].concat());
            let outcomes = [retained, converted].map(|state| {
                let mut raw = [base; 60];
                raw[30..].fill(converted);
                raw[30..35].fill(state);
                let q = query(arm, &raw);
                let arms = [verify(&reference, &q, 0), verify(&reference, &q, 64)];
                assert!(Profile::new(&arms[1], mode, &reference).valid(30..60));
                let hit = resolve(&reference, mode, &arms).remove(0);
                assert_eq!(hit.pieces.len(), 2);
                (hit.score, hit.pieces)
            });
            assert_eq!(outcomes[0], outcomes[1]);
        }
    }

    #[test]
    fn cpg_refunds_apply_to_both_chemistries() {
        let reference = reference(&b"CG".repeat(20));
        for arm in [OT, CTOB] {
            let q = query(arm, &b"TA".repeat(20));
            let e = verify(&reference, &q, 0).evidence;
            assert!(e.cost > 0);
            assert_eq!(neutral_score(&q, 0, &e, &reference), 80);
        }
    }

    #[test]
    fn non_directional_cpg_flips_do_not_change_chemistry_ranking() {
        let reference = reference(b"ACGACGACGACGACGACGACGACG");
        for motif in [b"ACG", b"ATG", b"ACA"] {
            let seq = motif.repeat(8);
            for arm in [OT, CTOB] {
                let q = query(arm, &seq);
                let evidence = verify(&reference, &q, 0).evidence;
                assert_eq!(neutral_score(&q, 0, &evidence, &reference), 48);
                let mut corridor = Corridor::default();
                corridor.neutral = true;
                let hit = corridor
                    .align(
                        &reference,
                        &q,
                        &crate::mapper::engine::banded_sw::Profile::new(&q),
                        0,
                    )
                    .unwrap();
                assert_eq!(hit.read, 0..24);
                assert_eq!(hit.reference, 0..24);
                assert_eq!(hit.score, 48);
                assert!(hit
                    .ops
                    .iter()
                    .all(|op| matches!(op, AlignedOp::Match { .. })));
            }
        }
        let q = query(OT, &b"AAG".repeat(8));
        let evidence = verify(&reference, &q, 0).evidence;
        assert!(neutral_score(&q, 0, &evidence, &reference) < 48);
    }

    #[test]
    fn neutral_cpg_matches_choose_the_same_gapped_path_during_traceback() {
        let seq = b"CGTACGCGAGCGATCGTGCGATAGTACGAAACGTACTCGATGCGATTCCGATCGAAACG";
        let reference = reference(seq);
        let mut corridor = Corridor::default();
        corridor.neutral = true;
        for (arm, at, converted) in [(OT, 1, b'A'), (CTOB, 0, b'T')] {
            let [retained, changed] = [false, true].map(|change| {
                let mut read = seq.to_vec();
                if change {
                    for (i, pair) in seq.windows(2).enumerate() {
                        if pair == b"CG" {
                            read[i + at] = converted;
                        }
                    }
                }
                read.insert(30, b'C');
                let q = query(arm, &read);
                let profile = crate::mapper::engine::banded_sw::Profile::new(&q);
                corridor.align(&reference, &q, &profile, 0).unwrap()
            });
            assert!(retained.ops.contains(&AlignedOp::Insertion));
            assert_eq!(retained.score, 2 * seq.len() as i32 - 8);
            assert_eq!(retained, changed);
        }
    }

    #[test]
    fn equal_junction_shifts_withhold_the_shared_microhomology() {
        let raw = [[b'A'; 32], [b'G'; 32]].concat();
        let reference = reference(&[&raw[..36], &[b'A'; 28], &[b'G'; 64]].concat());
        let q = query(OT, &raw);
        let arms = [verify(&reference, &q, 0), verify(&reference, &q, 64)];
        let result = &resolve(&reference, AnalysisMode::MethDirectional, &arms)[0];
        assert_eq!(result.pieces.len(), 2);
        // The optimal boundary spans 32..=36. Only the displayed cut
        // moves to 34. No disputed cycle becomes certain.
        assert_eq!(result.pieces[0].read, 0..34);
        assert_eq!(result.pieces[1].read, 34..64);
        let uncertain: Vec<_> = result
            .pieces
            .iter()
            .flat_map(|p| p.read.clone().filter(|i| !p.certain.contains(i)))
            .collect();
        assert_eq!(uncertain, [30, 31, 32, 33, 34, 35, 36, 37]);
    }

    #[test]
    fn a_worse_central_cut_cannot_replace_tied_extremes() {
        let mut a = [b'A'; 64];
        let mut b = [b'A'; 64];
        a[30..32].fill(b'G');
        a[34..].fill(b'G');
        b[..30].fill(b'G');
        b[32..34].fill(b'G');
        let reference = reference(&[a, b].concat());
        let q = Prepared::new(OT, &[b'A'; 64], &[35; 64], &[4; 256]);
        let arms = [verify(&reference, &q, 0), verify(&reference, &q, 64)];
        let result = &resolve(&reference, AnalysisMode::MethDirectional, &arms)[0];
        // Cuts 30 and 34 pay for two substitutions, cut 32 for four.
        assert_eq!(result.pieces[0].read, 0..30);
        assert_eq!(result.pieces[1].read, 30..64);
    }

    #[test]
    fn unplaced_observations_lose_only_their_match_rewards() {
        let raw = [&[b'A'; 29][..], &[b'T'; 5], &[b'G'; 30]].concat();
        let reference = reference(&[[b'A'; 64], [b'G'; 64]].concat());
        let q = query(OT, &raw);
        let arms = [verify(&reference, &q, 0), verify(&reference, &q, 64)];
        let result = &resolve(&reference, AnalysisMode::MethDirectional, &arms)[0];
        assert_eq!(result.pieces.len(), 2);
        assert_eq!(
            result.score,
            (29 + 30) * 2 - global_split(AnalysisMode::MethDirectional, reference.base_count())
        );
        assert_eq!(result.pieces[0].read, 0..29);
        assert_eq!(result.pieces[1].read, 34..64);
    }

    #[test]
    fn unobserved_intervals_charge_relative_search_with_a_common_origin_floor() {
        assert_eq!(separated_cost(1, 0), 24);
        assert_eq!(separated_cost(1 << 17, 1), 24);
        assert_eq!(separated_cost((1 << 17) + 1, 1), 25);
        assert_eq!(separated_cost(3_100_000_000, 1000), 32);
        assert_eq!(separated_cost(3_100_000_000, 0), 46);
        assert_eq!(separated_cost(3_100_000_000, u64::MAX), 24);
    }

    #[test]
    fn split_cost_tracks_reference_size_in_match_units() {
        let mode = AnalysisMode::MethPbat;
        assert_eq!(global_split(mode, 50_818_468), 53);
        assert_eq!(global_split(mode, 3_100_000_000), 62);
    }

    #[test]
    fn sparse_impossible_transitions_do_not_reopen_or_exclude_an_arm() {
        let mut raw = [b'A'; 64];
        raw[32..].fill(b'C');
        let mut dna = raw;
        dna[34..36].fill(b'T');
        let reference = reference(&dna);
        let q = query(OT, &raw);
        let d = verify(&reference, &q, 0);
        let mode = AnalysisMode::MethDirectional;
        assert_eq!(d.evidence.cost, 0);
        assert!(Profile::new(&d, mode, &reference).valid(32..64));
        assert!(resolve(&reference, mode, &[d]).is_empty());
    }
}
