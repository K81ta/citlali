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

/// The two ends can cover different parts of a consensus. Reverse
/// complementation exchanges the conversion alphabets, so at most two
/// different physical profiles are needed, even for four search arms.
struct Correction {
    offset: u32,
    representative: (u8, u8),
    other: (u8, u8),
}

pub(super) struct Joint {
    first: ChemistryComparison,
    profile: Profile,
    alternative: Option<Profile>,
    ends: [(u64, u64); 2],
    canonical: bool,
    corrections: Vec<Correction>,
    cuts: [usize; 2],
}

impl Joint {
    pub(super) fn workspace_bytes(bases: usize, neutral: bool) -> usize {
        // One prepared cost slice is live at a time. The variable length
        // correction list can double in capacity on its final insertion.
        size_of::<Self>().saturating_add(bases.saturating_mul(
            (1 + usize::from(neutral)) * size_of::<Column>() + 1 + 2 * size_of::<Correction>(),
        ))
    }

    pub(super) fn new(
        ctx: MapperRunContext<'_>,
        evidence: FragmentEvidenceView<'_, '_>,
        raw: &[[Option<u32>; 2]],
        bases: &[u8],
        phred: &[u8],
    ) -> Self {
        use ChemistryComparison::*;
        let first = match ctx.mode {
            AnalysisMode::Dna => Dna,
            AnalysisMode::MethDirectional | AnalysisMode::Meth => C2T,
            AnalysisMode::MethPbat => G2A,
        };
        let global = residual::global_split(ctx.mode, ctx.reference.base_count());
        let neutral = ctx.mode == AnalysisMode::Meth;
        let mut ends = [(u64::MAX, 0); 2];
        let mut canonical = true;
        let mut corrections = Vec::new();
        let mut cuts = [raw.len(); 2];
        let mut ncuts = 0;
        let mut columns = Vec::with_capacity(raw.len());
        let mut second = neutral.then(|| Vec::with_capacity(raw.len()));
        for (i, offsets) in raw.iter().enumerate() {
            let rep = (bases[i], phred[i]);
            let mut reads = 0;
            for (m, &offset) in offsets.iter().enumerate() {
                if let Some(x) = offset {
                    reads |= 1 << m;
                    ends[m].0 = ends[m].0.min(u64::from(x));
                    ends[m].1 = ends[m].1.max(u64::from(x) + 1);
                }
            }
            let other = if let [Some(x), Some(y)] = *offsets {
                let get = |role, j: u32| {
                    let r = evidence.read(role).unwrap();
                    let b = r.sequence()[j as usize].to_ascii_uppercase();
                    let b = if role == ReadRole::R2 {
                        crate::output::complement_base(b)
                    } else {
                        b
                    };
                    (b, r.quality()[j as usize] - 33)
                };
                let left = get(ReadRole::R1, x);
                Some(if left == rep {
                    get(ReadRole::R2, y)
                } else {
                    left
                })
            } else {
                None
            };
            if i > 0 && columns.last().is_some_and(|c: &Column| c.reads != reads) {
                cuts[ncuts] = i;
                ncuts += 1;
            }
            if let Some(other) = other
                && (rep.0 != other.0 || rep.1 < 30)
            {
                corrections.push(Correction {
                    offset: i as u32,
                    representative: rep,
                    other,
                });
            }
            let regular = |b| matches!(b, b'A' | b'C' | b'G' | b'T');
            canonical &= regular(rep.0) && other.is_none_or(|(b, _)| regular(b));
            let column = |alphabet| {
                let obs = |(b, q)| Observation::new(b, q, alphabet);
                // U reverses to A. Giving it T's set also on the
                // forward strand is a relaxation of the scoring alphabet.
                let normalize = |(b, q)| (if b == b'U' { b'T' } else { b }, q);
                let context = if neutral {
                    Column::context(bases, i, alphabet)
                } else {
                    0
                };
                let mut col = Column::new(
                    obs(normalize(rep)),
                    other.map(normalize).map(obs),
                    reads,
                    alphabet,
                    neutral && context == 0,
                );
                col.context = context;
                col
            };
            columns.push(column(first));
            if let Some(second) = &mut second {
                second.push(column(G2A));
            }
        }
        Self {
            first,
            profile: Profile::new(columns, global),
            alternative: second.map(|v| Profile::new(v, global)),
            ends,
            canonical,
            corrections,
            cuts,
        }
    }

    pub(super) fn profile(&self, arm: Arm) -> &Profile {
        if physical(arm) == self.first {
            &self.profile
        } else {
            self.alternative.as_ref().unwrap()
        }
    }

    pub(super) fn perfect(&self) -> i32 {
        self.profile.perfect
    }

    pub(super) fn split_limit(&self) -> i32 {
        let loss = self
            .alternative
            .as_ref()
            .map_or(self.profile.split, |a| a.split.min(self.profile.split));
        self.perfect() - loss
    }

    // Mapping masks on each read are intervals. Thus the set of reads
    // present can change at most twice along a gapless fragment.
    pub(super) fn cuts(&self, reverse: bool) -> [usize; 2] {
        if reverse {
            let n = self.profile.columns.len();
            [n - self.cuts[1], n - self.cuts[0]]
        } else {
            self.cuts
        }
    }

    // A high-quality agreement costs exactly the representative loss:
    // either the allele is accepted, or the shared mutation costs eight.
    // Only disagreements and low-quality representatives need a lookup.
    pub(super) fn score(
        &self,
        ctx: MapperRunContext<'_>,
        evidence: FragmentEvidenceView<'_, '_>,
        h: &super::emit::Hypothesis,
    ) -> i32 {
        let n = self.profile.columns.len();
        if self.canonical
            && let [s] = h.sources.as_slice()
            && s.intervals.iter().all(|r| r.is_match())
            && s.intervals.iter().map(|r| r.length as usize).sum::<usize>() == n
        {
            let mut result = if h.score == 2 * n as i32 {
                self.perfect()
                    - self
                        .profile(Arm {
                            orientation: s.orientation,
                            chemistry: s.chemistry,
                        })
                        .baseline
            } else {
                let start = ctx.reference.contigs()[s.contig_id as usize].base_offset
                    + s.intervals[0].reference_start;
                let rev = s.orientation == GenomicOrientation::Reverse;
                let get = |(b, q)| {
                    Observation::new(
                        if rev {
                            crate::output::complement_base(b)
                        } else {
                            b
                        },
                        q,
                        s.chemistry,
                    )
                };
                let mut score = self.perfect() - (2 * n as i32 - h.score);
                for site in &self.corrections {
                    let k = site.offset as usize;
                    let pos = start + if rev { n - 1 - k } else { k } as u64;
                    let allowed = allowed_bases(ctx, s.chemistry, pos);
                    let a = get(site.representative);
                    let b = get(site.other);
                    score += a.cost
                        * i32::from(verify::accepted(a.base, s.chemistry) & allowed == 0)
                        - joint_loss(a, b, allowed, s.chemistry);
                }
                score
            };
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
