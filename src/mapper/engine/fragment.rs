//! Score a physical alignment against the original observations. Discovery
//! can use a consensus, but its choice of a representative base is immaterial
//! here. Each aligned observation earns two units before column losses.
use super::{banded_sw, pipeline::COSTS, residual, verify};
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

mod proof;
use super::{Arm, GenomicOrientation};
pub(super) use proof::Column;
pub(super) use proof::Profile;

pub(super) fn physical(arm: Arm) -> ChemistryComparison {
    use ChemistryComparison::*;
    match (arm.orientation, arm.chemistry) {
        (GenomicOrientation::Reverse, C2T) => G2A,
        (GenomicOrientation::Reverse, G2A) => C2T,
        (_, c) => c,
    }
}

pub(super) fn shared_bound(perfect: [i32; 2], limits: [i32; 2]) -> i32 {
    (limits[0] + perfect[1]).min(limits[1] + perfect[0])
}

pub(super) fn split_ceiling(perfect: [i32; 2], fixed: i32, global: i32, disruption: i32) -> i32 {
    shared_bound(perfect, [perfect[0] - global - disruption, fixed])
}

// A regular high-quality agreement costs the same as the representative.
// Store only the exceptions while choosing that representative.
struct Correction {
    offset: u32,
    representative: (u8, u8),
    other: (u8, u8),
}

impl Correction {
    fn column(&self, chemistry: ChemistryComparison) -> Column {
        // U reverses to A. Relax its forward set to include T as well.
        let obs = |(b, q)| Observation::new(if b == b'U' { b'T' } else { b }, q, chemistry);
        Column::new(
            obs(self.representative),
            Some(obs(self.other)),
            3,
            chemistry,
            false,
        )
    }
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

    fn baseline(&self, chemistry: ChemistryComparison) -> i32 {
        self.corrections
            .iter()
            .map(|c| i32::from(c.column(chemistry).unavoidable))
            .sum()
    }

    pub(super) fn split_limit(&self, ctx: MapperRunContext<'_>) -> i32 {
        use ChemistryComparison::*;
        let loss = |chem| {
            self.corrections
                .iter()
                .map(|c| i32::from(c.column(chem).unavoidable.min(4)))
                .sum::<i32>()
        };
        let prepaid = match ctx.mode {
            AnalysisMode::Dna => loss(Dna),
            AnalysisMode::MethDirectional => loss(C2T),
            AnalysisMode::MethPbat => loss(G2A),
            AnalysisMode::Meth => loss(C2T).min(loss(G2A)),
        };
        self.perfect() - residual::global_split(ctx.mode, ctx.reference.base_count()) - prepaid
    }

    pub(super) fn adjust(&self, bases: &[u8], arm: Arm, neutral: bool, extra: &mut [u8]) {
        let chemistry = physical(arm);
        for site in &self.corrections {
            extra[site.offset as usize] = site.column(chemistry).extra;
        }
        if neutral || !self.canonical {
            for (i, (&b, cost)) in bases.iter().zip(extra).enumerate() {
                if !matches!(b, b'A' | b'C' | b'G' | b'T' | b'U')
                    || (neutral
                        && matches!(
                            (chemistry, b),
                            (ChemistryComparison::C2T, b'A')
                                | (ChemistryComparison::G2A, b'T' | b'U')
                        )
                        && Column::context(bases, i, chemistry) == 0)
                {
                    *cost = 0;
                }
            }
        }
    }

    pub(super) fn fill(&self, arm: Arm, columns: &mut [Column]) {
        for site in &self.corrections {
            columns[site.offset as usize].unavoidable = site.column(physical(arm)).unavoidable;
        }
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

    // Exhaustion of the finite posting domain is distinct from an
    // early certificate. In addition, guard alternative representatives
    // which can change every key at the very same disagreement cost.
    // A conditional opposite-conversion refund alone is not a second
    // representative. Such refunds still relax every pending-key proof.
    pub(super) fn aliases(&self, arm: Arm, keys: &[super::keys::Key]) -> bool {
        let mut free = [false; super::MAX_BASES];
        for site in &self.corrections {
            let c = site.column(physical(arm));
            if c.unavoidable > 0 && c.extra == 0 {
                let offset = site.offset as usize;
                let i = if arm.orientation == GenomicOrientation::Reverse {
                    self.len - 1 - offset
                } else {
                    offset
                };
                free[i] = true;
            }
        }
        !keys.is_empty()
            && keys
                .iter()
                .all(|k| free[k.start()..k.dependency_end()].contains(&true))
    }

    // Return the physical deficit against a perfect molecule. Replace
    // the representative loss exactly once at each exceptional column.
    pub(super) fn projection_loss(
        &self,
        ctx: MapperRunContext<'_>,
        arm: Arm,
        start: u64,
        mut loss: i32,
    ) -> i32 {
        if !self.canonical || self.corrections.is_empty() {
            return loss;
        }
        if loss == 0 {
            return self.baseline(physical(arm));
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
            let pos = start + if rev { self.len - 1 - k } else { k } as u64;
            let allowed = allowed_bases(ctx, arm.chemistry, pos);
            let a = get(site.representative);
            loss += joint_loss(a, get(site.other), allowed, arm.chemistry)
                - a.cost * i32::from(verify::accepted(a.base, arm.chemistry) & allowed == 0);
        }
        loss
    }

    pub(super) fn score(
        &self,
        ctx: MapperRunContext<'_>,
        evidence: FragmentEvidenceView<'_, '_>,
        h: &super::emit::Hypothesis,
    ) -> i32 {
        let n = self.len;
        if self.canonical
            && let [s] = h.sources.as_slice()
            && s.intervals.iter().all(|r| r.is_match())
            && s.intervals.iter().map(|r| r.length as usize).sum::<usize>() == n
        {
            let start = ctx.reference.contigs()[s.contig_id as usize].base_offset
                + s.intervals[0].reference_start;
            let arm = Arm {
                orientation: s.orientation,
                chemistry: s.chemistry,
            };
            let mut result =
                self.perfect() - self.projection_loss(ctx, arm, start, 2 * n as i32 - h.score);
            let mask = evidence.mapping_mask();
            for role in ReadRole::ALL {
                let (lo, hi) = self.ends[role.index()];
                if lo < hi {
                    let range = mask.range(role);
                    result -= residual::CLIP_OPEN
                        * (i32::from(lo > range.start) + i32::from(hi < range.end));
                }
            }
            debug_assert_eq!(result, score(ctx, evidence, &h.sources));
            result
        } else {
            score(ctx, evidence, &h.sources)
        }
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
    let mut score = -(sources.len().saturating_sub(1) as i32)
        * residual::global_split(ctx.mode, ctx.reference.base_count());
    let mut spans = [(u64::MAX, 0); 2];
    for s in sources {
        let origin = ctx.reference.contigs()[s.contig_id as usize].base_offset;
        let mut gap = None;
        for run in &s.intervals {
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
                let span = &mut spans[role.index()];
                span.0 = span.0.min(range.start);
                span.1 = span.1.max(range.end);
                Some((evidence.read(role).unwrap(), reverse, range))
            });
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
                if run.op == AlignedOp::Insertion {
                    if let Some(b) = obs.next() {
                        score -= joint_loss(a, b, 15, s.chemistry);
                    }
                    continue;
                }
                let allowed = allowed_bases(ctx, s.chemistry, origin + run.reference_start + k);
                if let Some(b) = obs.next() {
                    score += 4 - joint_loss(a, b, allowed, s.chemistry);
                } else {
                    score += 2;
                    if verify::accepted(a.base, s.chemistry) & allowed == 0 {
                        score -= a.cost;
                    }
                }
            }
        }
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
    use crate::mapper::{engine::emit::fixed_score, mapq::MapqEvidence};

    #[test]
    fn a_shared_variant_and_a_disagreement_have_different_margins() {
        let obs = |b, q| Observation::new(b, q, ChemistryComparison::Dna);
        let margin = |a, b| {
            let loss = |allowed| joint_loss(a, b, allowed, ChemistryComparison::Dna);
            MapqEvidence::new(fixed_score(-loss(1), 6), Some(fixed_score(-loss(2), 6)), 60)
                .mapq(loss(1) == loss(2))
        };
        assert_eq!(margin(obs(b'A', 30), obs(b'A', 30)), 26);
        assert_eq!(margin(obs(b'A', 30), obs(b'C', 30)), 0);
        assert_eq!(margin(obs(b'A', 30), obs(b'C', 20)), 6);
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
