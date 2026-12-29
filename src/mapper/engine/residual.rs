//! Selective competition between a known technical tail, local clipping,
//! affine alignment and a second genomic origin. Endpoint scores are in
//! physical query order, even when the two arms switch genomic strand.
use super::corridor::Hit;
use super::verify::{Evidence, Prepared};
use super::{Arm, ChemistryComparison, GenomicOrientation, MAX_BASES};
use crate::fragment_record::{AlignedOp, AnalysisMode};

use crate::reference::CanonicalReference;
use std::ops::Range;

const MARGIN: i32 = 6;
pub(super) const MIN_LOCAL_ARM: usize = 20;
const MIN_GLOBAL_ARM: usize = 24;
pub(super) const LOCAL_SPLIT: i32 = 20;
const SHORT_TAIL: usize = 48;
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
    Technical,
    Clip,
    Indel,
    Split,
}

pub(crate) struct Resolution {
    pub(crate) score: i32,
    pub(crate) class: Class,
    pub(crate) pieces: Vec<(Arm, Hit)>,
    pub(crate) alternatives: Vec<Resolution>,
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

/// The extra origin pays its genome-wide search cost plus ceil(log2(n+1))
/// for the representative and its unexamined copies.
pub(crate) fn mate_score(
    concordant: i32,
    discordant: i32,
    unexamined_copies: usize,
    global: i32,
) -> (i32, i32) {
    let bits = usize::BITS - unexamined_copies.leading_zeros();
    (concordant, discordant.saturating_sub(global + bits as i32))
}

fn bit(mask: &[u64], i: usize) -> bool {
    mask[i / 64] & (1 << (i % 64)) != 0
}

/// Only refund a possible CpG conversion under the *other* chemistry.
/// Unrelated substitutions at a CpG retain their quality penalty.
fn neutral_at(query: &Prepared, i: usize, x: u64, reference: &CanonicalReference) -> bool {
    neutral_base(query.arm.chemistry, query.bases()[i], x, reference)
}

fn neutral_base(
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

pub(crate) fn neutral_hit(query: &Prepared, hit: &Hit, reference: &CanonicalReference) -> i32 {
    let (mut i, mut x, mut score) = (hit.read.start, hit.reference.start, hit.score);
    for op in &hit.ops {
        if matches!(op, AlignedOp::Match { .. }) && neutral_at(query, i, x, reference) {
            score += i32::from(query.penalties()[i]);
        }
        i += usize::from(*op != AlignedOp::Deletion);
        x += u64::from(*op != AlignedOp::Insertion);
    }
    score
}

/// Change only the chemistry of a fixed traceback. Gap and clipping costs
/// cancel. At a CpG a converted base gets the same refund in either model.
pub(super) fn opposite_delta(query: &Prepared, hit: &Hit, reference: &CanonicalReference) -> i32 {
    let (mut i, mut x, mut delta) = (hit.read.start, hit.reference.start, 0);
    let bytes = reference.packed_bases();
    for op in &hit.ops {
        if matches!(op, AlignedOp::Match { .. }) {
            let base = crate::reference::packed_base_at(bytes, x);
            let advantage = match (query.bases()[i], base) {
                (b'C', 8) => 1,
                (b'G', 1) => -1,
                (b'T', 2) if neutral_base(ChemistryComparison::G2A, b'T', x, reference) => 0,
                (b'A', 4) if neutral_base(ChemistryComparison::C2T, b'A', x, reference) => 0,
                (b'T', 2) => 1,
                (b'A', 4) => -1,
                _ => 0,
            };
            delta += advantage * i32::from(query.penalties()[i]);
        }
        i += usize::from(*op != AlignedOp::Deletion);
        x += u64::from(*op != AlignedOp::Insertion);
    }
    if query.arm.chemistry == ChemistryComparison::C2T {
        -delta
    } else {
        delta
    }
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

// Do not use retained cytosines to disambiguate paralogs. Only a dense
// cluster of impossible transitions in a short tail suggests an artifact.
fn artifact(len: usize, impossible: usize) -> bool {
    len <= SHORT_TAIL
        && ((impossible >= 3 && impossible * 4 >= len)
            || (impossible >= 5 && impossible * 6 >= len))
}

struct Profile {
    span: Range<usize>,
    score: [i32; MAX_BASES + 1],
    veto: [u16; MAX_BASES + 1],
}

impl Profile {
    fn new(d: &Diagonal<'_>, mode: AnalysisMode, reference: &CanonicalReference) -> Self {
        let mut p = Self {
            span: d.query.bases().len()..0,
            score: [0; MAX_BASES + 1],
            veto: [0; MAX_BASES + 1],
        };
        let len = d.query.bases().len();
        for j in 0..len {
            let i = orient(d.query.arm, len, j..j + 1).start;
            // A partial diagonal marks out-of-contig columns in *both*
            // masks. Unlike an impossible conversion, these are forbidden.
            if !(bit(&d.evidence.mismatches, i) && bit(&d.evidence.veto, i)) {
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
            p.veto[j + 1] = p.veto[j] + u16::from(bit(&d.evidence.veto, i));
        }
        p
    }

    fn valid(&self, r: Range<usize>) -> bool {
        self.span.start <= r.start
            && self.span.end >= r.end
            && !artifact(r.len(), usize::from(self.veto[r.end] - self.veto[r.start]))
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
            if self.valid(left..right) {
                let score = self.score[right] - self.score[left] - ends(left..right, end);
                if score > 0 && best.as_ref().is_none_or(|(s, _)| *s < score) {
                    best = Some((score, left..right));
                }
            }
        }
        best
    }
}

#[derive(Clone, Copy)]
struct Junction {
    score: i32,
    left: usize,
    right: usize,
    fixed_left: usize,
    fixed_right: usize,
}

/// max_{i<=j} A[i] + B[n] - B[j] - split - (j-i)*unassigned.
/// Retaining the best A[i]+i*unassigned makes this linear in read length.
/// The extrema of equally good breakpoints delimit the uncertain overlap.
fn junction(a: &Profile, b: &Profile, n: usize, penalty: i32, min_arm: usize) -> Option<Junction> {
    let mut best: Option<Junction> = None;
    let mut prefix = None;
    for j in min_arm..=n.saturating_sub(min_arm) {
        if a.span.start == 0 && j <= a.span.end && a.score[j] >= min_arm as i32 {
            let value = a.score[j] + j as i32 * UNASSIGNED;
            if prefix.is_none_or(|(v, _)| value > v) {
                prefix = Some((value, j));
            }
        }
        let Some((value, i)) = prefix else { continue };
        let suffix = b.score[n] - b.score[j];
        if j < b.span.start || n > b.span.end || suffix < min_arm as i32 {
            continue;
        }
        let score = value + suffix - penalty - j as i32 * UNASSIGNED;
        match &mut best {
            Some(found) if found.score == score => {
                found.fixed_left = found.fixed_left.min(i);
                found.fixed_right = found.fixed_right.max(j);
            }
            Some(found) if found.score > score => {}
            _ => {
                best = Some(Junction {
                    score,
                    left: i,
                    right: j,
                    fixed_left: i,
                    fixed_right: j,
                })
            }
        }
    }
    // Test the best-supported breakpoint itself. Moving it until the
    // artifact rate falls below threshold would hide the terminal cluster.
    best.filter(|j| a.valid(0..j.left) && b.valid(j.right..n))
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

/// A gapped SW result may leave the verified diagonal. Recheck its aligned
/// columns. Collinear clips and splits use the original veto mask instead.
pub(crate) fn valid_hit(query: &Prepared, hit: &Hit, reference: &CanonicalReference) -> bool {
    let len = hit.read.len();
    if len > SHORT_TAIL || len == query.bases().len() {
        return true;
    }
    let mut impossible_count = 0;
    let (mut i, mut x) = (hit.read.start, hit.reference.start);
    for op in &hit.ops {
        if matches!(op, AlignedOp::Match { .. }) {
            let impossible = match (query.arm.chemistry, query.bases()[i]) {
                (ChemistryComparison::C2T, b'C') => Some(b'T'),
                (ChemistryComparison::G2A, b'G') => Some(b'A'),
                _ => None,
            };
            if let Some(base) = impossible
                && reference.base_at(x).ok() == Some(base)
            {
                impossible_count += 1;
            }
        }
        i += usize::from(*op != AlignedOp::Deletion);
        x += u64::from(*op != AlignedOp::Insertion);
    }
    !artifact(len, impossible_count)
}

/// Each profile column earns at most +2, including after neutral refunds.
/// Junction arms are disjoint, and unassigned columns cost points. The
/// resolver retains every alternative within MARGIN, including equality.
/// Use its own incumbent: the pipeline's whole-read leader is not part of
/// this competition, and a surviving split can affect later mate ranking.
fn split_possible(end: usize, penalty: i32, top: i32) -> bool {
    2 * end as i32 - penalty >= top.saturating_sub(MARGIN)
}

pub(crate) fn resolve(
    reference: &CanonicalReference,
    mode: AnalysisMode,
    arms: &[Diagonal<'_>],
    technical_end: Option<usize>,
    discordant: bool,
) -> Option<Resolution> {
    let lead = arms.iter().min_by_key(|d| d.evidence.cost)?;
    let n = lead.query.bases().len();
    let end = technical_end.unwrap_or(n).min(n);
    if !discordant
        && !lead
            .query
            .quality()
            .iter()
            .enumerate()
            .any(|(i, &q)| q >= 20 && bit(&lead.evidence.mismatches, i))
    {
        return None;
    }
    debug_assert!(arms.iter().all(|d| d.query.bases().len() == n));
    let profiles: Vec<_> = arms
        .iter()
        .map(|d| Profile::new(d, mode, reference))
        .collect();
    let mut choices = Vec::new();
    let mut top = i32::MIN;
    let mut offer =
        |top: &mut i32, score: i32, class: Class, make: &dyn Fn() -> Vec<(Arm, Hit)>| {
            if score < top.saturating_sub(MARGIN) {
                return;
            }
            *top = (*top).max(score);
            choices.push(Resolution {
                score,
                class,
                pieces: make(),
                alternatives: Vec::new(),
            });
        };
    for (d, p) in arms.iter().zip(&profiles) {
        if let Some((score, r)) = p.clip(end)
            && r.len() < n
        {
            let class = if r.start == 0 && r.end == end && end < n {
                Class::Technical
            } else {
                Class::Clip
            };
            offer(&mut top, score, class, &|| {
                vec![piece(d, p, r.clone(), r.clone())]
            });
        }
        if let Some(hit) = d.aligned
            && hit
                .ops
                .iter()
                .any(|op| !matches!(op, AlignedOp::Match { .. }))
            && orient(d.query.arm, n, hit.read.clone()).end <= end
            && (hit.read.len() == n || valid_hit(d.query, hit, reference))
        {
            let score = if mode == AnalysisMode::Meth {
                neutral_hit(d.query, hit, reference)
            } else {
                hit.score
            };
            let score = score - ends(orient(d.query.arm, n, hit.read.clone()), end);
            offer(&mut top, score, Class::Indel, &|| {
                vec![(d.query.arm, hit.clone())]
            });
        }
    }
    let global = global_split(mode, reference.base_count());
    if split_possible(end, global, top)
        || (split_possible(end, LOCAL_SPLIT, top) && arms.iter().any(|a| a.local))
    {
        for (a, pa) in arms.iter().zip(&profiles) {
            for (b, pb) in arms.iter().zip(&profiles) {
                let (penalty, min_arm) = if a.local || b.local {
                    (LOCAL_SPLIT, MIN_LOCAL_ARM)
                } else {
                    (global, MIN_GLOBAL_ARM)
                };
                if !split_possible(end, penalty, top)
                    || (mode != AnalysisMode::Dna && xr(a.query.arm) != xr(b.query.arm))
                    || (a.query.arm == b.query.arm
                        && a.projected_start == b.projected_start
                        && a.evidence == b.evidence)
                {
                    continue;
                }
                if let Some(j) = junction(pa, pb, end, penalty, min_arm) {
                    // Guard the two bases beside each extremal breakpoint:
                    // chance matches can extend a bisulfite arm across a CpG.
                    // A contig boundary constrains how far the opposite arm
                    // could extend. Keep the representative CIGAR unchanged.
                    let guard = if mode == AnalysisMode::Dna { 0 } else { 2 };
                    let left = j.fixed_left - guard.min(j.fixed_left.saturating_sub(pb.span.start));
                    let right =
                        j.fixed_right + guard.min(pa.span.end.saturating_sub(j.fixed_right));
                    offer(&mut top, j.score, Class::Split, &|| {
                        vec![
                            piece(a, pa, 0..j.left, 0..left),
                            piece(b, pb, j.right..end, right..end),
                        ]
                    });
                }
            }
        }
    }
    // A strong internal DNA segment can leave two independently seeded
    // flanks. A two-way breakpoint cannot represent that placement. Extend
    // each end of the internal clip, paying for both additional origins.
    if mode == AnalysisMode::Dna
        && end >= 3 * MIN_GLOBAL_ARM
        && split_possible(end, 2 * global, top)
    {
        for (mid, pm) in arms.iter().zip(&profiles) {
            let Some((_, r)) = pm.clip(end) else { continue };
            if r.start < MIN_GLOBAL_ARM || end - r.end < MIN_GLOBAL_ARM || r.len() < MIN_GLOBAL_ARM
            {
                continue;
            }
            let middle = pm.score[r.end] - pm.score[r.start];
            for (a, pa) in arms.iter().zip(&profiles) {
                if !pa.valid(0..r.start) || pa.score[r.start] <= global {
                    continue;
                }
                for (b, pb) in arms.iter().zip(&profiles) {
                    let tail = pb.score[end] - pb.score[r.end];
                    if !pb.valid(r.end..end) || tail <= global {
                        continue;
                    }
                    let score = pa.score[r.start] + middle + tail - 2 * global;
                    offer(&mut top, score, Class::Split, &|| {
                        vec![
                            piece(a, pa, 0..r.start, 0..r.start),
                            piece(mid, pm, r.clone(), r.clone()),
                            piece(b, pb, r.end..end, r.end..end),
                        ]
                    });
                }
            }
        }
    }
    choices.retain(|r| r.score >= top.saturating_sub(MARGIN));
    // Prefer the simpler explanation for display only. The other tied
    // origins stay in competition when determining accepted coordinates.
    let (index, _) = choices
        .iter()
        .enumerate()
        .filter(|(_, r)| r.score == top)
        .min_by_key(|(_, r)| r.class)?;
    let mut result = choices.swap_remove(index);
    result.alternatives = choices;
    Some(result)
}

#[cfg(test)]
mod tests {
    use super::*;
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
        let Outcome::Complete(evidence) = query.verify(reference, projected_start, u32::MAX, true)
        else {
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

    #[test]
    fn only_high_quality_residual_or_discordance_opens_the_resolver() {
        let reference = reference(&[b'A'; 64]);
        let seq = [[b'A'; 32], [b'G'; 32]].concat();
        for q in [15, 35] {
            let query = Prepared::new(OT, &seq, &[q; 64], &[8; 256]);
            let arms = [verify(&reference, &query, 0)];
            let find = |technical, discordant| {
                resolve(
                    &reference,
                    AnalysisMode::MethDirectional,
                    &arms,
                    technical,
                    discordant,
                )
            };
            if q == 15 {
                assert!(find(None, false).is_none());
            }
            let clip = find(None, q == 15).unwrap();
            assert_eq!((clip.class, clip.score), (Class::Clip, 58));
            assert_eq!(clip.pieces[0].1.read, 0..32);
            assert_eq!(clip_cost(&clip.pieces[0].1, 64), 6);
            let tech = find(Some(32), q == 15).unwrap();
            assert_eq!((tech.class, tech.score), (Class::Technical, 64));
        }
    }

    #[test]
    fn affine_indel_beats_clipping_and_genomic_split() {
        let seq = b"AGTAGCGAAAGGTACGAAGTTGGAAGTACCCGATAGGGGATCTGTACTACTGACAGCCGTAAGG";
        let reference = reference(&[seq.as_slice(), b"GG"].concat());
        let raw = [&seq[..30], b"A", &seq[30..]].concat();
        let q = query(OT, &raw);
        let hit = Corridor::default().align(&reference, &q, 0).unwrap();
        let mut a = verify(&reference, &q, 0);
        a.aligned = Some(&hit);
        let b = verify(&reference, &q, 1);
        let result = resolve(
            &reference,
            AnalysisMode::MethDirectional,
            &[a, b],
            None,
            false,
        )
        .unwrap();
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
                let result = resolve(&reference, mode, &arms, None, false).unwrap();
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
                assert_eq!(result.alternatives.len(), usize::from(!local));
            }
        }
        assert_ne!(xr(OT), xr(CTOT));
        assert_ne!(xr(OB), xr(CTOB));
    }

    #[test]
    fn impossible_primer_or_adapter_bases_cannot_support_a_false_split() {
        for (arm, base, primer, wrong) in [(OT, b'A', b'C', b'T'), (CTOB, b'C', b'G', b'A')] {
            let raw = [[base; 32], [primer; 32]].concat();
            let reference = reference(&[[base; 64], [wrong; 64]].concat());
            let q = query(arm, &raw);
            let mut arms = [verify(&reference, &q, 0), verify(&reference, &q, 64)];
            assert_eq!(arms[1].evidence.veto[0].count_ones(), 32);
            let mode = if arm == OT {
                AnalysisMode::MethDirectional
            } else {
                AnalysisMode::MethPbat
            };
            let find =
                |arms: &[Diagonal<'_>]| resolve(&reference, mode, arms, None, false).unwrap();
            assert_eq!(find(&arms).class, Class::Clip);
            arms[1].evidence.veto.fill(0);
            assert_eq!(find(&arms).class, Class::Split);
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
                assert_eq!(neutral_hit(&q, &hit, &reference), 48);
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
        let result = resolve(
            &reference,
            AnalysisMode::MethDirectional,
            &arms,
            None,
            false,
        )
        .unwrap();
        assert_eq!(result.class, Class::Split);
        let uncertain: Vec<_> = result
            .pieces
            .iter()
            .flat_map(|(_, hit)| hit.read.clone().zip(&hit.ops))
            .filter_map(|(i, op)| (*op == AlignedOp::Match { certain: false }).then_some(i))
            .collect();
        assert_eq!(uncertain, [30, 31, 32, 33, 34, 35, 36, 37]);
    }

    #[test]
    fn internal_unassigned_run_is_charged_once_in_physical_order() {
        let raw = [&[b'A'; 29][..], &[b'T'; 5], &[b'G'; 30]].concat();
        let reference = reference(&[[b'A'; 64], [b'G'; 64]].concat());
        let q = query(OT, &raw);
        let arms = [verify(&reference, &q, 0), verify(&reference, &q, 64)];
        let result = resolve(
            &reference,
            AnalysisMode::MethDirectional,
            &arms,
            None,
            false,
        )
        .unwrap();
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
        assert_eq!(d.evidence.veto[0].count_ones(), 2);
        assert!(Profile::new(&d, mode, &reference).valid(32..64));
        assert!(resolve(&reference, mode, &[d], None, false).is_none());
        assert!(!artifact(8, 2));
        assert!(artifact(20, 5));
        assert!(!artifact(20, 4));
    }

    #[test]
    fn repeat_multiplicity_can_make_concordant_rescue_preferable() {
        assert_eq!(mate_score(100, 134, 0, 32), (100, 102));
        assert_eq!(mate_score(100, 134, 7, 32), (100, 99));
        assert_eq!(mate_score(100, i32::MIN, usize::MAX, 32), (100, i32::MIN));
    }
}
