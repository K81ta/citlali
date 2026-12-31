//! Competition between local clipping, affine alignment and a second
//! genomic origin. Endpoint scores are in physical query
//! order, even when the two arms switch genomic strand.
use super::corridor::Hit;
use super::verify::{Evidence, Prepared};
use super::{Arm, ChemistryComparison, GenomicOrientation};
use crate::fragment_record::{AlignedOp, AnalysisMode};

use crate::reference::CanonicalReference;
use std::ops::Range;

const MARGIN: i32 = 6;
pub(super) const MIN_LOCAL_ARM: usize = 20;
const MIN_GLOBAL_ARM: usize = 24;
pub(super) const LOCAL_SPLIT: i32 = 20;
const UNASSIGNED: i32 = 1;
pub(super) const CLIP_OPEN: i32 = 6;

fn ends(range: Range<usize>, len: usize) -> i32 {
    CLIP_OPEN * (i32::from(range.start > 0) + i32::from(range.end < len))
}

pub(crate) fn clip_cost(hit: &Hit, len: usize) -> i32 {
    ends(hit.read.clone(), len)
}

pub(crate) struct Diagonal<'a> {
    pub(crate) query: &'a Prepared,
    pub(crate) projected_start: i64,
    pub(crate) evidence: Evidence,
    pub(crate) local: bool,
    pub(crate) aligned: Option<&'a Hit>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum Class {
    Clip,
    Indel,
    Split,
}

#[derive(Debug, PartialEq, Eq)]
pub(crate) struct Resolution {
    pub(crate) score: i32,
    pub(crate) class: Class,
    pub(crate) pieces: Vec<(Arm, Hit)>,
}

/// Charge the reference search, gap opening and junction in Q32 nats,
/// rounding once into the engine's two units per match.
pub(super) fn global_split(mode: AnalysisMode, bases: u64) -> i32 {
    const LN_TWO: u64 = 2_977_044_472;
    let strands = if mode == AnalysisMode::Meth { 2 } else { 1 };
    let bits = u64::from(u64::BITS - bases.saturating_sub(1).leading_zeros()) + strands;
    let junction = if mode == AnalysisMode::Dna {
        2 << 32
    } else {
        LN_TWO
    };
    ((bits * LN_TWO + (7 << 32)).max(12 << 32) + junction).div_ceil(1 << 31) as i32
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

pub(crate) fn neutral_score(
    query: &Prepared,
    projected_start: i64,
    evidence: &Evidence,
    reference: &CanonicalReference,
) -> i32 {
    let mut score = query.bases().len() as i32 * 2 - evidence.cost as i32;
    for (word, &bits) in evidence.mismatches.iter().enumerate() {
        let mut remaining = bits & query.refundable[word];
        while remaining != 0 {
            let i = word * 64 + remaining.trailing_zeros() as usize;
            if neutral_at(query, i, (projected_start + i as i64) as u64, reference) {
                score += i32::from(query.penalties()[i]);
            }
            remaining &= remaining - 1;
        }
    }
    score
}

/// Score a fixed traceback and its change under the opposite chemistry.
/// Gaps and clips cancel in the delta. Both chemistries refund a converted
/// CpG, but only one needs an adjustment to the original alignment score.
pub(super) fn hit_scores(
    query: &Prepared,
    hit: &Hit,
    reference: &CanonicalReference,
) -> (i32, i32) {
    let (mut i, mut x) = (hit.read.start, hit.reference.start);
    let (mut score, mut delta) = (hit.score, 0);
    let bytes = reference.packed_bases();
    let c2t = query.arm.chemistry == ChemistryComparison::C2T;
    for op in &hit.ops {
        if matches!(op, AlignedOp::Match { .. }) {
            let penalty = i32::from(query.penalties()[i]);
            match (query.bases()[i], crate::reference::packed_base_at(bytes, x)) {
                (b'T', 2) if neutral_base(ChemistryComparison::G2A, b'T', x, reference) => {
                    if !c2t {
                        score += penalty;
                    }
                }
                (b'A', 4) if neutral_base(ChemistryComparison::C2T, b'A', x, reference) => {
                    if c2t {
                        score += penalty;
                    }
                }
                (b'C', 8) | (b'T', 2) => delta += penalty,
                (b'G', 1) | (b'A', 4) => delta -= penalty,
                _ => {}
            }
        }
        i += usize::from(*op != AlignedOp::Deletion);
        x += u64::from(*op != AlignedOp::Insertion);
    }
    (score, if c2t { -delta } else { delta })
}

pub(super) fn opposite_delta(query: &Prepared, hit: &Hit, reference: &CanonicalReference) -> i32 {
    hit_scores(query, hit, reference).1
}

fn xr(arm: Arm) -> bool {
    (arm.orientation == GenomicOrientation::Reverse) ^ (arm.chemistry == ChemistryComparison::G2A)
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

impl Profile {
    fn new(d: &Diagonal<'_>, mode: AnalysisMode, reference: &CanonicalReference) -> Self {
        let mut p = Self {
            span: d.query.bases().len()..0,
            score: vec![0; d.query.bases().len() + 1].into_boxed_slice(),
            max_prefix: None,
            max_suffix: None,
        };
        let len = d.query.bases().len();
        for j in 0..len {
            let i = orient(d.query.arm, len, j..j + 1).start;
            if !bit(&d.evidence.outside, i) {
                p.span.start = p.span.start.min(j);
                p.span.end = j + 1;
            }
            let mismatch = bit(&d.evidence.mismatches, i)
                && !(mode == AnalysisMode::Meth
                    && neutral_at(d.query, i, (d.projected_start + i as i64) as u64, reference));
            p.score[j + 1] = p.score[j] + 2
                - if mismatch {
                    i32::from(d.query.penalties()[i])
                } else {
                    0
                };
        }
        // Both split classes require at least MIN_LOCAL_ARM bases and
        // points on each side. Maximize independently, ignoring i <= j
        // and the nonnegative cost of unassigned bases between them.
        if len >= 2 * MIN_LOCAL_ARM {
            let last = len - MIN_LOCAL_ARM;
            if p.span.start == 0 && p.span.end >= MIN_LOCAL_ARM {
                p.max_prefix = p.score[MIN_LOCAL_ARM..=last.min(p.span.end)]
                    .iter()
                    .copied()
                    .max()
                    .filter(|&v| v >= MIN_LOCAL_ARM as i32);
            }
            if p.span.end == len && p.span.start <= last {
                p.max_suffix = p.score[MIN_LOCAL_ARM.max(p.span.start)..=last]
                    .iter()
                    .min()
                    .map(|v| p.score[len] - v)
                    .filter(|&v| v >= MIN_LOCAL_ARM as i32);
            }
        }
        p
    }

    fn valid(&self, r: Range<usize>) -> bool {
        self.span.start <= r.start && self.span.end >= r.end
    }

    // Linear local alignment over the portion within the contig.
    fn clip(&self, end: usize) -> Option<(i32, Range<usize>)> {
        let mut best = None;
        let mut left = self.span.start;
        for right in left + MIN_LOCAL_ARM..=end.min(self.span.end) {
            let start = right - MIN_LOCAL_ARM;
            let cost = |i: usize| self.score[i] + CLIP_OPEN * i32::from(i > 0);
            if cost(start) < cost(left) {
                left = start;
            }
            let score = self.score[right] - self.score[left] - ends(left..right, end);
            if score > 0 && best.as_ref().is_none_or(|(s, _)| *s < score) {
                best = Some((score, left..right));
            }
        }
        best
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Junction {
    score: i32,
    left: usize,
    right: usize,
    fixed_right: usize,
}

/// max_{i<=j} A[i] + B[n] - B[j] - split - (j-i)*unassigned.
/// Retaining the best A[i]+i*unassigned makes this linear in read length.
/// The extrema of equally good breakpoints delimit the uncertain overlap.
fn junction(a: &Profile, b: &Profile, n: usize, penalty: i32, min_arm: usize) -> Option<Junction> {
    if a.span.start != 0 || b.span.end < n {
        return None;
    }
    let mut best: Option<Junction> = None;
    let mut prefix = None;
    for j in min_arm..=n.saturating_sub(min_arm) {
        if j <= a.span.end && a.score[j] >= min_arm as i32 {
            let value = a.score[j] + j as i32 * UNASSIGNED;
            if prefix.is_none_or(|(v, _)| value > v) {
                prefix = Some((value, j));
            }
        }
        let Some((value, i)) = prefix else { continue };
        let suffix = b.score[n] - b.score[j];
        if j < b.span.start || suffix < min_arm as i32 {
            continue;
        }
        let score = value + suffix - penalty - j as i32 * UNASSIGNED;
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

fn piece(d: &Diagonal<'_>, p: &Profile, range: Range<usize>, fixed: Range<usize>) -> (Arm, Hit) {
    let arm = d.query.arm;
    let len = d.query.bases().len();
    let score = p.score[range.end] - p.score[range.start];
    let read = orient(arm, len, range);
    let fixed = orient(arm, len, fixed);
    let ops = read
        .clone()
        .map(|i| AlignedOp::Match {
            certain: fixed.contains(&i),
        })
        .collect();
    let reference = (d.projected_start + read.start as i64) as u64
        ..(d.projected_start + read.end as i64) as u64;
    (
        arm,
        Hit {
            score,
            read,
            reference,
            ops,
        },
    )
}

/// Each profile column earns at most +2, including after neutral refunds.
/// Junction arms are disjoint, and unassigned columns cost points. The
/// resolver retains every alternative within MARGIN, including equality.
/// Use its own incumbent: the pipeline's whole-read leader is not part of
/// this competition, and a surviving split can affect later mate ranking.
fn split_possible(end: usize, penalty: i32, top: i32) -> bool {
    2 * end as i32 - penalty >= top.saturating_sub(MARGIN)
}

pub(super) fn limit() -> usize {
    crate::mapper::policy::scaled(256, 4)
}

pub(super) fn resolution_bytes(length: usize) -> usize {
    // A split partitions the read, a cloned affine trace holds exactly
    // its own operation count. Only one of those shapes is present.
    size_of::<Resolution>()
        + (3 * size_of::<(Arm, Hit)>() + length * size_of::<AlignedOp>()).max(
            size_of::<(Arm, Hit)>() + super::banded_sw::max_ops(length) * size_of::<AlignedOp>(),
        )
}

pub(super) fn workspace_bytes(diagonals: usize, length: usize) -> usize {
    diagonals * (size_of::<Profile>() + (length + 1) * size_of::<i32>())
        + limit() * resolution_bytes(length)
        + limit() / 2 * size_of::<Resolution>()
}

pub(crate) fn resolve(
    reference: &CanonicalReference,
    mode: AnalysisMode,
    arms: &[Diagonal<'_>],
    discordant: bool,
    blocked: &mut bool,
) -> Vec<Resolution> {
    let Some(lead) = arms.iter().min_by_key(|d| d.evidence.cost) else {
        return Vec::new();
    };
    let n = lead.query.bases().len();
    if !discordant
        && !lead
            .query
            .quality()
            .iter()
            .enumerate()
            .any(|(i, &q)| q >= 20 && bit(&lead.evidence.mismatches, i))
    {
        return Vec::new();
    }
    debug_assert!(arms.iter().all(|d| d.query.bases().len() == n));
    let profiles: Vec<_> = arms
        .iter()
        .map(|d| Profile::new(d, mode, reference))
        .collect();
    resolve_profiles(reference, mode, arms, &profiles, n, blocked)
}

fn resolve_profiles(
    reference: &CanonicalReference,
    mode: AnalysisMode,
    arms: &[Diagonal<'_>],
    profiles: &[Profile],
    n: usize,
    blocked: &mut bool,
) -> Vec<Resolution> {
    let mut choices: Vec<Resolution> = Vec::new();
    let mut omitted = i32::MIN;
    let limit = limit();
    let mut top = i32::MIN;
    let mut offer =
        |top: &mut i32, score: i32, class: Class, make: &dyn Fn() -> Vec<(Arm, Hit)>| {
            if score < top.saturating_sub(MARGIN) {
                return;
            }
            *top = (*top).max(score);
            if choices.len() == limit {
                choices.retain(|r| r.score >= top.saturating_sub(MARGIN));
                if choices.len() == limit {
                    omitted = omitted.max(score);
                    return;
                }
            }
            choices.push(Resolution {
                score,
                class,
                pieces: make(),
            });
        };
    for (d, p) in arms.iter().zip(profiles) {
        if let Some((score, r)) = p.clip(n)
            && r.len() < n
        {
            offer(&mut top, score, Class::Clip, &|| {
                vec![piece(d, p, r.clone(), r.clone())]
            });
        }
        if let Some(hit) = d.aligned
            && hit
                .ops
                .iter()
                .any(|op| !matches!(op, AlignedOp::Match { .. }))
        {
            let score = if mode == AnalysisMode::Meth {
                hit_scores(d.query, hit, reference).0
            } else {
                hit.score
            };
            let score = score - clip_cost(hit, n);
            offer(&mut top, score, Class::Indel, &|| {
                vec![(d.query.arm, hit.clone())]
            });
        }
    }
    let global = global_split(mode, reference.base_count());
    if split_possible(n, global, top)
        || (split_possible(n, LOCAL_SPLIT, top) && arms.iter().any(|a| a.local))
    {
        for (a, pa) in arms.iter().zip(profiles) {
            let Some(pa_max) = pa.max_prefix else {
                continue;
            };
            for (b, pb) in arms.iter().zip(profiles) {
                let Some(pb_max) = pb.max_suffix else {
                    continue;
                };
                let (penalty, min_arm) = if a.local || b.local {
                    (LOCAL_SPLIT, MIN_LOCAL_ARM)
                } else {
                    (global, MIN_GLOBAL_ARM)
                };
                if pa_max + pb_max - penalty < top.saturating_sub(MARGIN)
                    || !split_possible(n, penalty, top)
                    || (mode != AnalysisMode::Dna && xr(a.query.arm) != xr(b.query.arm))
                    || (a.query.arm == b.query.arm
                        && a.projected_start == b.projected_start
                        && a.evidence == b.evidence)
                {
                    continue;
                }
                if let Some(j) = junction(pa, pb, n, penalty, min_arm) {
                    // Guard the two bases beside each extremal breakpoint:
                    // chance matches can extend a bisulfite arm across a CpG.
                    // A contig boundary constrains how far the opposite arm
                    // could extend. Keep the representative CIGAR unchanged.
                    let guard = if mode == AnalysisMode::Dna { 0 } else { 2 };
                    let left = j.left - guard.min(j.left.saturating_sub(pb.span.start));
                    let right =
                        j.fixed_right + guard.min(pa.span.end.saturating_sub(j.fixed_right));
                    // An internal run of microhomology can shift a junction
                    // without changing its score. Minimize worst displacement
                    // for display only when the central cut is itself optimal.
                    // Keep uncertainty over the full interval on both arms.
                    let mid = j.left.midpoint(j.fixed_right);
                    let (end, start) = if j.left == j.right
                        && mid <= pa.span.end
                        && pa.score[mid] >= min_arm as i32
                        && pb.score[n] - pb.score[mid] >= min_arm as i32
                        && pa.score[mid] + pb.score[n] - pb.score[mid] - penalty == j.score
                    {
                        (mid, mid)
                    } else {
                        (j.left, j.right)
                    };
                    offer(&mut top, j.score, Class::Split, &|| {
                        vec![
                            piece(a, pa, 0..end, 0..left),
                            piece(b, pb, start..n, right..n),
                        ]
                    });
                }
            }
        }
    }
    // A strong internal DNA segment can leave two independently seeded
    // flanks. A two-way breakpoint cannot represent that placement. Extend
    // each end of the internal clip, paying for both additional origins.
    if mode == AnalysisMode::Dna && n >= 3 * MIN_GLOBAL_ARM && split_possible(n, 2 * global, top) {
        for (mid, pm) in arms.iter().zip(profiles) {
            let Some((_, r)) = pm.clip(n) else { continue };
            if r.start < MIN_GLOBAL_ARM || n - r.end < MIN_GLOBAL_ARM || r.len() < MIN_GLOBAL_ARM {
                continue;
            }
            let middle = pm.score[r.end] - pm.score[r.start];
            for (a, pa) in arms.iter().zip(profiles) {
                if !pa.valid(0..r.start) || pa.score[r.start] <= global {
                    continue;
                }
                for (b, pb) in arms.iter().zip(profiles) {
                    let tail = pb.score[n] - pb.score[r.end];
                    if !pb.valid(r.end..n) || tail <= global {
                        continue;
                    }
                    let score = pa.score[r.start] + middle + tail - 2 * global;
                    offer(&mut top, score, Class::Split, &|| {
                        vec![
                            piece(a, pa, 0..r.start, 0..r.start),
                            piece(mid, pm, r.clone(), r.clone()),
                            piece(b, pb, r.end..n, r.end..n),
                        ]
                    });
                }
            }
        }
    }
    choices.retain(|r| r.score >= top.saturating_sub(MARGIN));
    *blocked |= omitted != i32::MIN && omitted >= top.saturating_sub(MARGIN);
    // Prefer the simpler explanation for display only. The other tied
    // origins stay in competition when determining accepted coordinates.
    if let Some((index, _)) = choices
        .iter()
        .enumerate()
        .filter(|(_, r)| r.score == top)
        .min_by_key(|(_, r)| r.class)
    {
        // Keep the original swap-remove order of the remaining alternatives.
        let last = choices.len() - 1;
        choices.swap(index, last);
        choices.rotate_right(1);
    }
    choices
}

#[cfg(test)]
mod tests {
    use super::*;
    fn resolve(
        reference: &CanonicalReference,
        mode: AnalysisMode,
        arms: &[Diagonal<'_>],
        discordant: bool,
    ) -> Vec<Resolution> {
        let mut blocked = false;
        let hits = super::resolve(reference, mode, arms, discordant, &mut blocked);
        assert!(!blocked);
        hits
    }
    use crate::mapper::engine::{corridor::Corridor, verify::Outcome};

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
        let Outcome::Complete(evidence) = query.verify(reference, projected_start, u32::MAX) else {
            panic!("outside fixture")
        };
        Diagonal {
            query,
            projected_start,
            evidence,
            local: false,
            aligned: None,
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
                let score = a.score[i] + suffix - penalty - (j - i) as i32 * UNASSIGNED;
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
            let mut profiles: Vec<_> = arms
                .iter()
                .map(|d| Profile::new(d, mode, &reference))
                .collect();
            for (a, pa) in arms.iter().zip(&profiles) {
                for (b, pb) in arms.iter().zip(&profiles) {
                    let (cost, min) = if a.local || b.local {
                        (LOCAL_SPLIT, MIN_LOCAL_ARM)
                    } else {
                        (global_split(mode, reference.base_count()), MIN_GLOBAL_ARM)
                    };
                    let expected = exhaustive_junction(pa, pb, n, cost, min);
                    assert_eq!(junction(pa, pb, n, cost, min), expected);
                    if let Some(j) = expected {
                        assert!(pa.max_prefix.unwrap() + pb.max_suffix.unwrap() - cost >= j.score);
                    }
                }
            }
            // Disable both per-arm filters and their combined ceiling.
            for p in &mut profiles {
                p.max_prefix = Some(2 * n as i32);
                p.max_suffix = Some(2 * n as i32);
            }
            assert_eq!(
                resolve(&reference, mode, &arms, true),
                resolve_profiles(&reference, mode, &arms, &profiles, n, &mut false),
                "trial {trial}",
            );
        }
    }

    #[test]
    fn only_high_quality_residual_or_discordance_opens_the_resolver() {
        let reference = reference(&[b'A'; 64]);
        let seq = [[b'A'; 32], [b'G'; 32]].concat();
        for q in [15, 35] {
            let query = Prepared::new(OT, &seq, &[q; 64], &[8; 256]);
            let arms = [verify(&reference, &query, 0)];
            let find =
                |discordant| resolve(&reference, AnalysisMode::MethDirectional, &arms, discordant);
            if q == 15 {
                assert!(find(false).is_empty());
            }
            let clip = &find(q == 15)[0];
            assert_eq!((clip.class, clip.score), (Class::Clip, 58));
            assert_eq!(clip.pieces[0].1.read, 0..32);
            assert_eq!(clip_cost(&clip.pieces[0].1, 64), 6);
        }
    }

    #[test]
    fn residual_saturation_preserves_a_blocking_witness() {
        let reference = reference(&[b'A'; 64]);
        let query = query(OT, &[[b'A'; 32], [b'G'; 32]].concat());
        let diagonals = (0..=limit())
            .map(|_| verify(&reference, &query, 0))
            .collect::<Vec<_>>();
        let mut blocked = false;
        let hits = super::resolve(
            &reference,
            AnalysisMode::MethDirectional,
            &diagonals,
            false,
            &mut blocked,
        );
        assert!(blocked);
        assert_eq!(hits.len(), limit());
        assert!(hits.iter().all(|h| h.score == 58));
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
        let mut a = verify(&reference, &q, 0);
        a.aligned = Some(&hit);
        let b = verify(&reference, &q, 1);
        let result = &resolve(&reference, AnalysisMode::MethDirectional, &[a, b], false)[0];
        assert_eq!(result.class, Class::Indel);
        assert!(result.pieces[0].1.ops.contains(&AlignedOp::Insertion));
        assert_eq!(result.score, (seq.len() * 2) as i32 - 8);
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
            assert_eq!(xr(a), xr(b));
            let mut arms = [
                verify(&reference, &left, 0),
                verify(&reference, &right, 64),
                verify(&reference, &right, 128),
            ];
            for local in [false, true] {
                arms[1].local = local;
                let results = resolve(&reference, mode, &arms, false);
                let result = &results[0];
                assert_eq!(result.class, Class::Split);
                assert_eq!(
                    result.score,
                    128 - if local {
                        LOCAL_SPLIT
                    } else {
                        global_split(mode, reference.base_count())
                    }
                );
                assert_eq!(result.pieces[0].0, a);
                assert_eq!(result.pieces[1].0, b);
                assert_eq!(result.pieces[0].1.read, 0..32);
                assert_eq!(result.pieces[1].1.read, 0..32);
                assert_eq!(results.len() - 1, usize::from(!local));
            }
        }
        assert_ne!(xr(OT), xr(CTOT));
        assert_ne!(xr(OB), xr(CTOB));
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
                let hit = resolve(&reference, mode, &arms, false).remove(0);
                assert_eq!(hit.class, Class::Split);
                (hit.score, hit.pieces)
            });
            assert_eq!(outcomes[0], outcomes[1]);
        }
    }

    #[test]
    fn cpg_refunds_apply_to_verification_and_seed_weights() {
        use super::super::{
            fragment::{Column, Profile},
            keys::{Key, Status},
        };
        let reference = reference(&b"CG".repeat(20));
        let keys = [
            Key::interval(0, 20, Status::BrokenZeroHits),
            Key::interval(20, 40, Status::ExaminedComplete),
        ];
        for arm in [OT, CTOB] {
            let q = query(arm, &b"TA".repeat(20));
            let e = verify(&reference, &q, 0).evidence;
            assert!(e.cost > 0);
            assert_eq!(neutral_score(&q, 0, &e, &reference), 80);
            let mut scratch = [Column::default(); super::super::MAX_BASES];
            let profile = Profile::single(
                &mut scratch,
                q.bases(),
                q.penalties().iter().copied(),
                Some(arm.chemistry),
                42,
            );
            assert_eq!(profile.disruption(&keys, 0..40, 0), 0);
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
                let hit = Hit {
                    score: 48 - evidence.cost as i32,
                    read: 0..24,
                    reference: 0..24,
                    ops: vec![AlignedOp::Match { certain: true }; 24],
                };
                assert_eq!(hit_scores(&q, &hit, &reference).0, 48);
            }
        }
        let q = query(OT, &b"AAG".repeat(8));
        let evidence = verify(&reference, &q, 0).evidence;
        assert!(neutral_score(&q, 0, &evidence, &reference) < 48);
    }

    #[test]
    fn equal_junction_shifts_withhold_the_shared_microhomology() {
        let raw = [[b'A'; 32], [b'G'; 32]].concat();
        let reference = reference(&[&raw[..36], &[b'A'; 28], &[b'G'; 64]].concat());
        let q = query(OT, &raw);
        let arms = [verify(&reference, &q, 0), verify(&reference, &q, 64)];
        let result = &resolve(&reference, AnalysisMode::MethDirectional, &arms, false)[0];
        assert_eq!(result.class, Class::Split);
        // The optimal boundary spans 32..=36. Only the displayed cut
        // moves to 34. No disputed cycle becomes certain.
        assert_eq!(result.pieces[0].1.read, 0..34);
        assert_eq!(result.pieces[1].1.read, 34..64);
        let uncertain: Vec<_> = result
            .pieces
            .iter()
            .flat_map(|(_, hit)| hit.read.clone().zip(&hit.ops))
            .filter_map(|(i, op)| (*op == AlignedOp::Match { certain: false }).then_some(i))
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
        let result = &resolve(&reference, AnalysisMode::MethDirectional, &arms, false)[0];
        // Cuts 30 and 34 pay for two substitutions, cut 32 for four.
        assert_eq!(result.pieces[0].1.read, 0..30);
        assert_eq!(result.pieces[1].1.read, 30..64);
    }

    #[test]
    fn internal_unassigned_run_is_charged_once_in_physical_order() {
        let raw = [&[b'A'; 29][..], &[b'T'; 5], &[b'G'; 30]].concat();
        let reference = reference(&[[b'A'; 64], [b'G'; 64]].concat());
        let q = query(OT, &raw);
        let arms = [verify(&reference, &q, 0), verify(&reference, &q, 64)];
        let result = &resolve(&reference, AnalysisMode::MethDirectional, &arms, false)[0];
        assert_eq!(result.class, Class::Split);
        assert_eq!(
            result.score,
            (29 + 30) * 2 - global_split(AnalysisMode::MethDirectional, reference.base_count()) - 5
        );
        assert_eq!(result.pieces[0].1.read, 0..29);
        assert_eq!(result.pieces[1].1.read, 34..64);
    }

    #[test]
    fn perfect_split_at_the_margin_remains_eligible() {
        let global = global_split(AnalysisMode::Dna, 3_100_000_000);
        for cost in [LOCAL_SPLIT, global, 2 * global] {
            let ceiling = 2 * 150 - cost;
            assert!(split_possible(150, cost, i32::MIN));
            assert!(split_possible(150, cost, ceiling + 6));
            assert!(!split_possible(150, cost, ceiling + 7));
            // The technical tail cannot finance either arm.
            assert!(!split_possible(149, cost, ceiling + 6));
        }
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
        assert!(resolve(&reference, mode, &[d], false).is_empty());
    }
}
