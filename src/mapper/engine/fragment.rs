//! Score a physical alignment against the original observations. Discovery
//! can use a consensus, but its choice of a representative base is immaterial
//! here. Each aligned observation earns two units before column losses.
use super::{banded_sw, pipeline::COSTS, residual, verify, Arm, GenomicOrientation};
use crate::fragment::FragmentEvidenceView;
use crate::fragment_record::{AlignedOp, AlignedSource, AnalysisMode, ChemistryComparison};
use crate::input::ReadRole;
use crate::mapper::runtime::MapperRunContext;
use crate::reference::packed_base_at;

#[derive(Clone, Copy)]
struct Observation {
    base: u8,
    cost: i32,
}

impl Observation {
    fn new(base: u8, q: u8, chemistry: ChemistryComparison) -> Self {
        let q = if chemistry == ChemistryComparison::Dna && base == b'N' {
            0
        } else {
            q
        };
        Self {
            base,
            cost: i32::from(COSTS[usize::from(q)]),
        }
    }
}

// Use the same equivalence classes for both observations. A CpG
// refund only enlarges the set of reference-compatible molecules.
fn joint_loss(a: Observation, b: Observation, allowed: u8, chemistry: ChemistryComparison) -> i32 {
    let (a_mask, b_mask) = (
        verify::accepted(a.base, chemistry),
        verify::accepted(b.base, chemistry),
    );
    if a_mask & b_mask & allowed != 0 {
        return 0;
    }
    // Minimize separately over the allowed and unrestricted alleles.
    // An unrestricted minimum inside the allowed set already wins.
    let forced = if a_mask & b_mask != 0 {
        0
    } else if a_mask == 0 {
        a.cost + if b_mask == 0 { b.cost } else { 0 }
    } else if b_mask == 0 {
        b.cost
    } else {
        a.cost.min(b.cost)
    };
    let mutation = 8 + forced;
    if allowed == 0 {
        return mutation;
    }
    let score = match (allowed & a_mask != 0, allowed & b_mask != 0) {
        (false, false) => a.cost + b.cost,
        (true, false) => b.cost,
        (false, true) => a.cost,
        (true, true) => a.cost.min(b.cost),
    };
    score.min(mutation)
}

fn allowed_bases(ctx: MapperRunContext<'_>, chemistry: ChemistryComparison, pos: u64) -> u8 {
    let code = packed_base_at(ctx.reference.packed_bases(), pos);
    if !code.is_power_of_two() {
        return 0;
    }
    let mut mask = match (chemistry, code) {
        (ChemistryComparison::C2T, 2 | 8) => 10,
        (ChemistryComparison::G2A, 1 | 4) => 5,
        _ => code,
    };
    if ctx.mode == AnalysisMode::Meth {
        if code == 2 && residual::neutral_base(chemistry, b'T', pos, ctx.reference) {
            mask |= 8;
        }
        if code == 4 && residual::neutral_base(chemistry, b'A', pos, ctx.reference) {
            mask |= 1;
        }
    }
    mask
}

// A regular high-quality agreement costs the same as the representative.
// Store only the exceptions while choosing that representative.
struct Correction {
    offset: u32,
    representative: (u8, u8),
    other: (u8, u8),
}

pub(super) struct Joint {
    len: usize,
    ends: [(u64, u64); 2],
    canonical: bool,
    corrections: Vec<Correction>,
    cuts: [usize; 2],
    last: u8,
}

impl Joint {
    pub(super) fn workspace_bytes(bases: usize) -> usize {
        bases.max(4).saturating_mul(2 * size_of::<Correction>())
    }

    pub(super) fn new() -> Self {
        Self {
            len: 0,
            ends: [(u64::MAX, 0); 2],
            canonical: true,
            corrections: Vec::new(),
            cuts: [0; 2],
            last: 0,
        }
    }

    pub(super) fn push(&mut self, raw: [Option<u32>; 2], rep: (u8, u8), other: Option<(u8, u8)>) {
        let mut reads = 0;
        for (m, offset) in raw.into_iter().enumerate() {
            if let Some(x) = offset {
                reads |= 1 << m;
                self.ends[m].0 = self.ends[m].0.min(u64::from(x));
                self.ends[m].1 = self.ends[m].1.max(u64::from(x) + 1);
            }
        }
        if self.last != reads && self.len != 0 {
            self.cuts[usize::from(self.cuts[0] != 0)] = self.len;
        }
        self.last = reads;
        let regular = |b| matches!(b, b'A' | b'C' | b'G' | b'T');
        self.canonical &= regular(rep.0) && other.is_none_or(|(b, _)| regular(b));
        if let Some(other) = other
            && (rep.0 != other.0 || rep.1 < 30 || !regular(rep.0))
        {
            self.corrections.push(Correction {
                offset: self.len as u32,
                representative: rep,
                other,
            });
        }
        self.len += 1;
    }

    pub(super) fn perfect(&self) -> i32 {
        self.ends
            .iter()
            .map(|&(lo, hi)| 2 * hi.saturating_sub(lo) as i32)
            .sum()
    }

    // A path can avoid the opening charge by dropping an entire
    // observation span, at the expense of all its match rewards.
    pub(super) fn clip_fee(&self, mask: crate::fragment::FragmentEndMask) -> i32 {
        ReadRole::ALL
            .into_iter()
            .map(|role| {
                let (lo, hi) = self.ends[role.index()];
                if lo < hi {
                    let range = mask.range(role);
                    let fee = residual::CLIP_OPEN
                        * (i32::from(lo > range.start) + i32::from(hi < range.end));
                    fee.min(2 * (hi - lo) as i32)
                } else {
                    0
                }
            })
            .sum()
    }

    /// A disagreement can destroy every key in one representation.
    /// Offer the second observation at the very same physical offsets.
    pub(super) fn alternate(
        &self,
        arm: Arm,
        bases: &[u8],
        phred: &[u8],
    ) -> Option<(Vec<u8>, Vec<u8>)> {
        let chemistry = arm.original_conversion();
        let different = |c: &Correction| {
            verify::accepted(c.representative.0, chemistry)
                != verify::accepted(c.other.0, chemistry)
                && matches!(c.other.0, b'A' | b'C' | b'G' | b'T')
        };
        let mut changes = self.corrections.iter().filter(|c| different(c)).peekable();
        changes.peek()?;
        let mut bases = bases.to_vec();
        let mut phred = phred.to_vec();
        for c in changes {
            bases[c.offset as usize] = c.other.0;
            phred[c.offset as usize] = c.other.1;
        }
        Some((bases, phred))
    }

    // Mapping masks are contiguous on each mate. The set of contributors
    // changes at most twice along an ungapped alignment.
    pub(super) fn cuts(&self, reverse: bool) -> [usize; 2] {
        let [a, b] = self.cuts.map(|cut| if cut == 0 { self.len } else { cut });
        if reverse {
            [self.len - b, self.len - a]
        } else {
            [a, b]
        }
    }

    // Return the physical deficit against a perfect molecule. Replace
    // the representative loss exactly once at each exceptional column.
    pub(super) fn projection_loss(
        &self,
        ctx: MapperRunContext<'_>,
        arm: Arm,
        start: u64,
        mut loss: [i32; 2],
    ) -> [i32; 2] {
        debug_assert!(self.canonical);
        if self.corrections.is_empty() {
            return loss;
        }
        let rev = arm.orientation == GenomicOrientation::Reverse;
        let get = |(b, q)| {
            Observation::new(
                if rev {
                    crate::output::complement_base(b)
                } else {
                    b
                },
                q,
                arm.chemistry,
            )
        };
        for site in &self.corrections {
            let k = site.offset as usize;
            let offset = if rev { self.len - 1 - k } else { k };
            let pos = start + offset as u64;
            let allowed = allowed_bases(ctx, arm.chemistry, pos);
            let a = get(site.representative);
            loss[usize::from(offset >= self.len / 2)] +=
                joint_loss(a, get(site.other), allowed, arm.chemistry)
                    - a.cost * i32::from(verify::accepted(a.base, arm.chemistry) & allowed == 0);
        }
        loss
    }

    pub(super) fn canonical(&self) -> bool {
        self.canonical
    }
}

/// A missing mate contributes zero. For a disjoint placement the two
/// cached scores already contain every column, clip and within-read event.
pub(super) fn disjoint(left: i32, right: i32, adjacent: bool, discordant: i32) -> i32 {
    left + right + if adjacent { 0 } else { discordant }
}

/// Accumulating only aligned rewards implements the common observation
/// ceiling minus two for each unplaced or inserted observation. A gap
/// between sources has no affine cost. A change of origin pays once.
pub(super) fn score(
    ctx: MapperRunContext<'_>,
    evidence: FragmentEvidenceView<'_, '_>,
    sources: &[AlignedSource],
) -> i32 {
    evaluate::<false>(ctx, evidence, sources)
}

/// Only observations with a fixed reference correspondence distinguish
/// conversions. Gap, junction and clip prices cancel. A shared
/// column contributes one joint loss under each conversion.
pub(super) fn direction_margin(
    ctx: MapperRunContext<'_>,
    evidence: FragmentEvidenceView<'_, '_>,
    sources: &[AlignedSource],
) -> i32 {
    debug_assert_eq!(ctx.mode, AnalysisMode::Meth);
    evaluate::<true>(ctx, evidence, sources)
}

fn evaluate<const MARGIN: bool>(
    ctx: MapperRunContext<'_>,
    evidence: FragmentEvidenceView<'_, '_>,
    sources: &[AlignedSource],
) -> i32 {
    let mut score = if MARGIN {
        0
    } else {
        -(sources.len().saturating_sub(1) as i32)
            * residual::global_split(ctx.mode, ctx.reference.base_count())
    };
    let mut spans = [(u64::MAX, 0); 2];
    for s in sources {
        let origin = ctx.reference.contigs()[s.contig_id as usize].base_offset;
        let mut gap = None;
        for run in &s.intervals {
            if MARGIN && !run.is_certain() {
                continue;
            }
            if !run.is_match() {
                score -= 2 * run.length as i32;
                if gap != Some(run.op) {
                    score -= banded_sw::GAP_OPEN - 2;
                }
                gap = Some(run.op);
                if run.op == AlignedOp::Deletion {
                    continue;
                }
            } else {
                gap = None;
            }
            let reads = ReadRole::ALL.map(|role| {
                let reverse = s.orientation.reverses(role);
                let range = run.read_range(role, reverse)?;
                if !MARGIN {
                    let span = &mut spans[role.index()];
                    span.0 = span.0.min(range.start);
                    span.1 = span.1.max(range.end);
                }
                Some((evidence.read(role).unwrap(), reverse, range))
            });
            // The affine charge and the observed span already account
            // for a private insertion. Only shared insertions have a loss.
            if run.op == AlignedOp::Insertion && reads.iter().any(Option::is_none) {
                continue;
            }
            for k in 0..u64::from(run.length) {
                let mut obs = reads.iter().flatten().map(|(read, reverse, range)| {
                    let i = if *reverse {
                        range.end - 1 - k
                    } else {
                        range.start + k
                    } as usize;
                    let b = read.sequence()[i].to_ascii_uppercase();
                    let b = if *reverse {
                        crate::output::complement_base(b)
                    } else {
                        b
                    };
                    Observation::new(b, read.quality()[i] - 33, s.chemistry)
                });
                let a = obs.next().unwrap();
                let b = obs.next();
                let loss = |chemistry| {
                    if run.op == AlignedOp::Insertion {
                        return b.map_or(0, |b| joint_loss(a, b, 15, chemistry));
                    }
                    let allowed = allowed_bases(ctx, chemistry, origin + run.reference_start + k);
                    match b {
                        Some(b) => joint_loss(a, b, allowed, chemistry),
                        None => {
                            a.cost * i32::from(verify::accepted(a.base, chemistry) & allowed == 0)
                        }
                    }
                };
                score -= loss(s.chemistry);
                if MARGIN {
                    score += loss(match s.chemistry {
                        ChemistryComparison::C2T => ChemistryComparison::G2A,
                        ChemistryComparison::G2A => ChemistryComparison::C2T,
                        ChemistryComparison::Dna => unreachable!(),
                    });
                } else if run.is_match() {
                    score += if b.is_some() { 4 } else { 2 };
                }
            }
        }
    }
    if MARGIN {
        return score;
    }
    for role in ReadRole::ALL {
        let (lo, hi) = spans[role.index()];
        if lo < hi {
            let mask = evidence.mapping_mask().range(role);
            score -= residual::CLIP_OPEN * (i32::from(lo > mask.start) + i32::from(hi < mask.end));
        }
    }
    score
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mapper::mapq::{fixed_score, MapqEvidence};

    #[test]
    fn a_shared_variant_and_a_disagreement_have_different_margins() {
        let obs = |b, q| Observation::new(b, q, ChemistryComparison::Dna);
        let margin = |a, b| {
            let loss = |allowed| joint_loss(a, b, allowed, ChemistryComparison::Dna);
            MapqEvidence::new(fixed_score(-loss(1)), Some(fixed_score(-loss(2))), 60)
                .mapq(loss(1) == loss(2))
        };
        assert_eq!(margin(obs(b'A', 30), obs(b'A', 30)), 17);
        assert_eq!(margin(obs(b'A', 30), obs(b'C', 30)), 0);
        assert_eq!(margin(obs(b'A', 30), obs(b'C', 20)), 4);
        assert_eq!(
            joint_loss(obs(b'N', 40), obs(b'A', 40), 1, ChemistryComparison::Dna),
            2
        );
    }

    #[test]
    fn only_conversion_equivalent_observations_agree() {
        for (chemistry, bases, mask) in [
            (ChemistryComparison::C2T, b"CT", 10),
            (ChemistryComparison::G2A, b"GA", 5),
        ] {
            let [a, b] = bases.map(|x| Observation::new(x, 30, chemistry));
            assert_eq!(joint_loss(a, a, mask, chemistry), 0);
            assert_eq!(joint_loss(b, b, mask, chemistry), 0);
            assert_eq!(joint_loss(a, b, mask, chemistry), 0);
            assert_eq!(joint_loss(a, b, 15 ^ mask, chemistry), 8);
            let [c, d] = (if mask == 10 { *b"AG" } else { *b"CT" })
                .map(|x| Observation::new(x, 30, chemistry));
            assert_eq!(joint_loss(c, d, 15 ^ mask, chemistry), 8);
        }
    }
}
