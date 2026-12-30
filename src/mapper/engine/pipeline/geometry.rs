//! Upper bounds by physical insert length. The anchor search covers
//! disjoint placements in its local corridor. Sharing an edit is possible
//! only on a single ordered path through the overlapping observations.
use super::{source_arm, Choices, Query, COSTS, STABLE};
use crate::fragment_record::{AnalysisMode, ChemistryComparison};
use crate::input::ReadRole;
use crate::mapper::engine::{
    fragment, keys::Status, residual, verify, GenomicOrientation, MAX_BASES,
};
use crate::mapper::runtime::MapperRunContext;
use crate::reference::packed_base_at;

#[derive(Clone, Copy)]
pub(super) struct Covered {
    pub(super) length: usize,
    pub(super) bound: Option<i32>,
}

#[derive(Clone, Copy)]
struct Observation {
    mask: u8,
    cost: i32,
}

impl Observation {
    fn new(b: u8, q: u8, mode: AnalysisMode) -> Self {
        use ChemistryComparison::*;
        // Allow either physical alphabet at any column for non-directional
        // data. An ambiguous letter is never forced to mismatch here.
        let mask = match mode {
            AnalysisMode::Dna => verify::accepted(b, Dna),
            AnalysisMode::MethDirectional => verify::accepted(b, C2T),
            AnalysisMode::MethPbat => verify::accepted(b, G2A),
            AnalysisMode::Meth => verify::accepted(b, C2T) | verify::accepted(b, G2A),
        };
        Self {
            mask: if mask == 0 { 15 } else { mask },
            cost: i32::from(COSTS[usize::from(q)]),
        }
    }
}

/// The physical coordinate of R1[i] is i and that of R2[j] is L-1-j.
/// A shared insertion preserves this equality and a deletion consumes
/// neither observation. A shifted path has to use a different L or lose
/// one of the observations. A contiguous shared region may lose a prefix
/// and a suffix, each at two units per base and a clip opening. If the
/// end was already clipped by L, reuse that opening.
fn conflict(
    left: &[Observation],
    right: &[Observation],
    forced: [usize; 2],
    partition: Partition,
    cutoff: i32,
) -> i32 {
    let Partition {
        global,
        shared,
        wing,
        whole,
    } = partition;
    let fee = |n: usize| if n == 0 { 0 } else { residual::CLIP_OPEN };
    let external = forced.map(|n| 2 * n as i32 + fee(n)).iter().sum::<i32>();
    let mut lower = external;
    let mut full = 0;
    let mut prefix = residual::CLIP_OPEN - fee(forced[1]);
    let mut clipped = i32::MAX / 2;
    let mut suffix = i32::MAX / 2;
    let end = residual::CLIP_OPEN - fee(forced[0]);
    for (i, (&a, &b)) in left.iter().zip(right).enumerate() {
        let loss = if a.mask & b.mask == 0 {
            a.cost.min(b.cost)
        } else {
            0
        };
        lower += loss.min(2);
        if lower + wing.min(global) >= cutoff {
            return cutoff;
        }
        if i > 0 {
            suffix = suffix.min(full.min(clipped) + end) + 2;
            clipped = clipped.min(prefix) + loss;
        }
        prefix += 2;
        full += loss;
    }
    // A split can remove internal bases. Relax this to arbitrary omissions
    // at cost two, charging a single junction for the entire path.
    (wing + external + full)
        .max(shared)
        .min(wing + external + clipped.min(suffix))
        .max(whole)
        .min(lower + global)
}

#[derive(Clone, Copy)]
struct Partition {
    global: i32,
    shared: i32,
    wing: i32,
    whole: i32,
}

struct End<'a> {
    query: &'a Query,
    start: usize,
    end: usize,
    bases: Vec<Observation>,
    // Loss in the first k cycles from the physical 5' end. The two arrays
    // have different domains. A retained anchor need not break any keys.
    unknown: Vec<i32>,
    fixed: Vec<i32>,
}

impl<'a> End<'a> {
    fn new(q: &'a Query, c: &Choices, role: ReadRole, ctx: MapperRunContext<'_>) -> Self {
        let m = role.index();
        let n = q.bases.len();
        let start = q.raw[if m == 0 { 0 } else { n - 1 }][m].unwrap() as usize;
        let bases = q
            .bases
            .iter()
            .zip(&q.phred)
            .map(|(&b, &v)| Observation::new(b, v, ctx.mode))
            .collect();
        let mut fixed = vec![0; n + 1];
        if let [s] = c.hits[0].sources.as_slice()
            && let [run] = s.intervals.as_slice()
            && run.is_match()
            && run.length as usize == n
        {
            let offset =
                ctx.reference.contigs()[s.contig_id as usize].base_offset + run.reference_start;
            let arm = source_arm(s);
            let reverse = arm.orientation == GenomicOrientation::Reverse;
            for i in 0..n {
                let physical = if m == 0 { i } else { n - 1 - i };
                let j = if reverse { n - 1 - physical } else { physical };
                let b = q.bases[physical];
                let base = if reverse {
                    crate::output::complement_base(b)
                } else {
                    b
                };
                let pos = offset + j as u64;
                let code = packed_base_at(ctx.reference.packed_bases(), pos);
                let mut extra = i32::from(COSTS[usize::from(q.phred[physical])]);
                if code & verify::accepted(base, arm.chemistry) != 0
                    || (ctx.mode == AnalysisMode::Meth
                        && residual::neutral_base(arm.chemistry, base, pos, ctx.reference))
                    || !matches!(base, b'A' | b'C' | b'G' | b'T')
                {
                    extra = 0;
                }
                fixed[i + 1] = fixed[i] + extra;
            }
        }

        let mut unknown = vec![0; n + 1];
        // Only a missing key-based diagonal must pay for completed keys.
        // A rank truncation, keyless arm or overflow can escape this proof.
        if !q.keyless_orientation()
            && !q.arms.iter().any(|a| a.decision.overflow)
            && q.arms.iter().any(|a| a.decision.capped)
        {
            unknown.fill(i32::MAX);
            for a in q.arms.iter().filter(|a| a.decision.capped) {
                let mut prefix = [0; MAX_BASES + 1];
                let left = (a.arm.orientation == GenomicOrientation::Forward) == (m == 0);
                let mut cursor = 0;
                let mut refundable = [0u16; MAX_BASES + 1];
                let alphabet = fragment::physical(a.arm);
                if ctx.mode == AnalysisMode::Meth {
                    for (p, &base) in q.bases.iter().enumerate() {
                        let potential = matches!(
                            (alphabet, base),
                            (ChemistryComparison::C2T, b'A') | (ChemistryComparison::G2A, b'T')
                        );
                        let free =
                            potential && fragment::Column::context(&q.bases, p, alphabet) == 0;
                        refundable[p + 1] = refundable[p] + u16::from(free);
                    }
                }
                for i in 0..a.keys.len() {
                    let key = a.keys[if left { i } else { a.keys.len() - i - 1 }];
                    if !matches!(
                        key.status,
                        Status::BrokenZeroHits | Status::ExaminedComplete
                    ) {
                        continue;
                    }
                    let (l, r) = if left {
                        (key.start(), key.dependency_end())
                    } else {
                        (n - key.dependency_end(), n - key.start())
                    };
                    if ctx.mode == AnalysisMode::Meth {
                        let (p, qend) = if m == 0 { (l, r) } else { (n - r, n - l) };
                        if refundable[p] != refundable[qend]
                            || fragment::Column::context(&q.bases, p, alphabet) < 0
                            || fragment::Column::context(&q.bases, qend - 1, alphabet) > 0
                        {
                            continue;
                        }
                    }
                    while cursor < r {
                        prefix[cursor + 1] = prefix[cursor];
                        cursor += 1;
                    }
                    // Leave one intervening base. An insertion covering
                    // two keys then costs at least 6+3*4 >= 2*8.
                    let cost = i32::from(COSTS[usize::from(key.min_quality)]);
                    prefix[r] = prefix[r].max(prefix[l.saturating_sub(1)] + cost);
                }
                for (i, d) in unknown.iter_mut().enumerate() {
                    *d = (*d).min(prefix[i.min(cursor)]);
                }
            }
        }
        Self {
            query: q,
            start,
            end: start + n,
            bases,
            unknown,
            fixed,
        }
    }
}

struct Geometry<'a> {
    ends: [End<'a>; 2],
    neutral: bool,
    covered: [Option<Covered>; 2],
    global: i32,
}

pub(super) fn workspace_bytes(bases: usize) -> usize {
    size_of::<Geometry>()
        + bases.min(2 * MAX_BASES) * (size_of::<Observation>() + 2 * size_of::<i32>())
        + 4 * size_of::<i32>()
        + bases.min(MAX_BASES) * size_of::<fragment::Column>()
}

impl Geometry<'_> {
    // A path that can beat the cutoff cannot clip a column farther
    // from either end than the available clip budget. Prepay all such
    // conflicts. Keys touching them can break for free. All remaining
    // disruptions still cost a substitution, an affine gap or a clip.
    fn interior_loss(
        &self,
        offsets: [usize; 2],
        len: usize,
        fixed: Option<(usize, bool)>,
        wings: [i32; 2],
        cutoff: i32,
    ) -> i32 {
        let target = cutoff.min(self.global);
        if self.neutral || target <= 0 {
            return 0;
        }
        let [a, b] = &self.ends;
        let [i, j] = offsets;
        let mut charged = [false; MAX_BASES];
        let mut baseline = 0;
        for (u, slot) in charged[..len].iter_mut().enumerate() {
            let depth = (i + u + 1)
                .min(j + u + 1)
                .min(a.bases.len() - i - u)
                .min(b.bases.len() - j - u);
            if 2 * depth as i32 + residual::CLIP_OPEN < target {
                continue;
            }
            let (p, q) = (a.bases[i + u], b.bases[j + u]);
            if p.mask & q.mask == 0 {
                baseline += p.cost.min(q.cost);
                *slot = true;
            }
        }
        if baseline == 0 || baseline >= target {
            return baseline.min(target);
        }
        let mut extra = 0;
        for (m, e) in self.ends.iter().enumerate() {
            let q = e.query;
            if fixed.is_some_and(|(role, _)| role == m)
                || q.keyless_orientation()
                || q.arms.iter().any(|a| a.decision.overflow)
            {
                continue;
            }
            let mut scratch = [fragment::Column::default(); MAX_BASES];
            let profile = fragment::Profile::marginal(
                &mut scratch,
                e.bases.iter().enumerate().map(|(p, b)| {
                    let u = p.wrapping_sub(offsets[m]);
                    if u < len && charged[u] {
                        0
                    } else {
                        b.cost as u8
                    }
                }),
                self.global,
            );
            let loss = q
                .arms
                .iter()
                .filter(|a| a.decision.capped)
                .map(|a| profile.loss(a.arm, &a.keys))
                .min()
                .unwrap_or(0);
            extra = extra.max(loss + wings[1 - m]);
            if baseline + extra >= target {
                return target;
            }
        }
        // A split may omit the entire interior, but pays its opening.
        (baseline + extra).min(target)
    }

    // At each length the wings are disjoint from each other and from
    // the shared region. Split paths need their own bound because a
    // junction can move the coordinates (and orientation) of a wing.
    fn shared_loss(
        &self,
        perfect: i32,
        fixed: Option<(usize, bool)>,
        deficits: [i32; 2],
        cutoff: i32,
    ) -> i32 {
        let [a, b] = &self.ends;
        let mut answer = cutoff;
        let lo = (a.start + b.start + 1).max(20).max(
            a.end
                .max(b.end)
                .saturating_sub((cutoff.max(0) / 2) as usize),
        );
        for length in (lo..a.end + b.end).rev() {
            let i = length.saturating_sub(a.start + b.end);
            let j = (a.start + b.end).saturating_sub(length);
            let k = (a.bases.len() - i).min(b.bases.len() - j);
            let wings = [i, b.bases.len() - j - k];
            let [x, y] = std::array::from_fn(|m| {
                let e = &self.ends[m];
                match fixed {
                    Some((role, true)) if role == m => e.fixed[wings[m]],
                    Some((role, false)) if role == m => 0,
                    _ => e.unknown[wings[m]],
                }
            });
            // A marginal loss contains no cost from the opposite
            // unshared wing. Take the two possible decompositions.
            let whole = (deficits[0] + y).max(deficits[1] + x);
            let wing = x + y;
            let forced = [a.end.saturating_sub(length), b.end.saturating_sub(length)];
            let exterior = 2 * (forced[0] + forced[1]) as i32;
            if whole.max(wing + exterior).min(self.global + exterior) >= answer {
                continue;
            }
            let common = self
                .covered
                .iter()
                .flatten()
                .filter(|c| c.length == length)
                .map(|c| perfect - c.bound.unwrap_or(0))
                .max()
                .unwrap_or(0);
            let shared = conflict(
                &a.bases[i..i + k],
                &b.bases[j..j + k],
                forced,
                Partition {
                    global: self.global,
                    shared: common,
                    wing,
                    whole,
                },
                answer,
            );
            let shared = if shared < answer {
                shared.max(self.interior_loss([i, j], k, fixed, [x, y], answer))
            } else {
                shared
            };
            answer = answer.min(shared);
            if answer == 0 {
                break;
            }
        }
        answer
    }
}

/// For a singleton winner, a distant partner of the very same anchor
/// changes the fragment but cannot move this source. A different retained
/// anchor, a missing anchor, or a competing overlap may still do so.
pub(super) fn single_limits(
    parts: &[Query],
    found: [&Choices; 2],
    anchored: [bool; 2],
    bounds: [Option<i32>; 2],
    dropped: Option<&super::Discarded>,
    best_pair: i32,
) -> [Option<i32>; 2] {
    std::array::from_fn(|m| {
        let own = found[m];
        let other = found[1 - m];
        let top = own.hits[0].score;
        if top < best_pair {
            return None;
        }
        let mut limit = bounds[m].max(own.unseen).max(other.unseen);
        if let Some(tail) = dropped {
            limit = limit.max(tail.excluding(0, 0)[m]);
        }
        if let Some(u) = other.unseen {
            let p = [parts[m].perfect(), parts[1 - m].perfect()];
            if let Some(next) = own.hits.get(1) {
                limit = limit.max(Some(fragment::shared_bound(p, [next.score, u])));
            }
            let overlap = if anchored[1 - m] && own.clear_lead() {
                other.best_overlap.map(|s| u.min(s))
            } else {
                Some(u)
            };
            limit = limit.max(overlap.map(|score| fragment::shared_bound(p, [top, score])));
        }
        limit
    })
}

/// A single source has one orientation. Keep rank truncations, keyless
/// searches and the one-edit guard unconditioned. A junction can change
/// orientation but must pay at least its opening.
fn by_orientation(q: &Query, c: &Choices, upper: i32, opening: i32) -> [i32; 2] {
    if c.one_edit || q.arms.is_empty() || q.keyless_orientation() {
        return [upper; 2];
    }
    let mut bounds = [c.omitted.unwrap_or(i32::MIN).max(q.perfect() - opening); 2];
    for a in &q.arms {
        let d = a.decision;
        if d.overflow || d.capped {
            let i = usize::from(a.arm.orientation == GenomicOrientation::Reverse);
            bounds[i] = bounds[i].max(q.perfect() - if d.overflow { 0 } else { d.exhausted_cost });
        }
    }
    bounds.map(|u| u.min(upper))
}

fn facing(source: &super::Hypothesis, bounds: [i32; 2], fallback: i32) -> i32 {
    if let [s] = source.sources.as_slice() {
        bounds[usize::from(s.orientation == GenomicOrientation::Reverse)]
    } else {
        fallback
    }
}

fn disjoint_limit(
    parts: &[Query],
    found: [&Choices; 2],
    i: usize,
    unseen: i32,
    anchored: bool,
    discordant: i32,
    global: i32,
) -> i32 {
    let j = 1 - i;
    let mate = found[j];
    let local = global.min(residual::LOCAL_SPLIT);
    let same = by_orientation(&parts[i], found[i], unseen, local);
    // Different orientations pay the discordance penalty. The local
    // corridor already considered the concordant top anchor, if any.
    let mut bound = unseen + mate.hits[0].score.max(mate.unseen.unwrap_or(i32::MIN)) + discordant;
    for h in mate.hits.iter().skip(usize::from(anchored)) {
        if unseen + h.score <= bound {
            break;
        }
        bound = bound.max(facing(h, same, unseen) + h.score);
    }
    if let Some(other) = mate.unseen {
        for (a, b) in same
            .into_iter()
            .zip(by_orientation(&parts[j], mate, other, local))
        {
            bound = bound.max(a + b);
        }
    }
    bound
}

// An omitted verified projection need not disrupt any key. With an
// identified partner it must still overlap the partner on the same
// contig, strand and chemistry. Non-projection and unknown-coordinate
// omissions retain their original unrestricted ceiling.
fn omitted_overlap(
    q: &Query,
    c: &Choices,
    anchors: &[super::Hypothesis],
    ctx: MapperRunContext<'_>,
    floor: i32,
) -> Option<i32> {
    let ceiling = c.omitted?;
    if ceiling <= floor
        || !q.single_role
        || ctx.mode == AnalysisMode::Meth
        || c.unlocated == c.omitted
    {
        return Some(ceiling);
    }
    let mut upper = c.unlocated;
    for a in &q.arms {
        for d in &a.candidates {
            let score = q.perfect() + d.score;
            if d.state != super::State::Scored
                || score > ceiling
                || score <= floor.max(upper.unwrap_or(i32::MIN))
            {
                continue;
            }
            let pos = d.projected_start as u64;
            if anchors.iter().flat_map(|h| &h.sources).any(|s| {
                let base = ctx.reference.contigs()[s.contig_id as usize].base_offset;
                source_arm(s) == a.arm
                    && pos < base + s.intervals.last().unwrap().reference_end()
                    && base + s.intervals[0].reference_start < pos + q.raw.len() as u64
            }) {
                upper = Some(score);
                if score == ceiling {
                    break;
                }
            }
        }
    }
    upper
}

/// A mate can be paired with the anchor, another retained copy, or an
/// unseen copy. Sum scores on disjoint paths. Only a potentially winning
/// shared path needs to inspect the sequences and key intervals.
pub(super) fn bounds(
    parts: &[Query],
    found: [&Choices; 2],
    anchored: [bool; 2],
    covered: [Option<Covered>; 2],
    ctx: MapperRunContext<'_>,
    discordant: i32,
    best: i32,
) -> [Option<i32>; 2] {
    let p = [parts[0].perfect(), parts[1].perfect()];
    let perfect = p[0] + p[1];
    let geometry = std::cell::OnceCell::new();
    std::array::from_fn(|i| {
        let j = 1 - i;
        let unseen = found[i].unseen?;
        let mate = found[j];
        let top = mate.hits[0].score;
        let global = residual::global_split(ctx.mode, ctx.reference.base_count());
        let anchored = anchored[i] && mate.clear_lead();
        let mut bound = disjoint_limit(parts, found, i, unseen, anchored, discordant, global);
        let local = if anchored {
            found[i].best_overlap.map(|s| s.min(unseen))
        } else {
            Some(unseen)
        };
        for (left, right, known) in [
            (local, Some(top), Some((j, true))),
            (
                Some(unseen),
                mate.hits.get(1).map(|h| h.score),
                Some((j, false)),
            ),
            (Some(unseen), mate.unseen, None),
        ] {
            let (Some(x), Some(y)) = (left, right) else {
                continue;
            };
            let relaxed = fragment::shared_bound([p[i], p[j]], [x, y]);
            if relaxed <= bound {
                continue;
            }
            let same = by_orientation(&parts[i], found[i], x, global);
            let directional = match known {
                Some((_, true)) => facing(&mate.hits[0], same, x) + p[j],
                Some((_, false)) => mate.hits[1..]
                    .iter()
                    .map(|h| fragment::shared_bound([p[i], p[j]], [facing(h, same, x), h.score]))
                    .max()
                    .unwrap(),
                None => same
                    .into_iter()
                    .zip(by_orientation(&parts[j], mate, y, global))
                    .map(|(u, v)| fragment::shared_bound([p[i], p[j]], [u, v]))
                    .max()
                    .unwrap(),
            };
            let relaxed = relaxed.min(directional.max(perfect - global));
            if relaxed <= bound {
                continue;
            }
            if parts.iter().any(|q| q.bases.len() > MAX_BASES) || bound >= best {
                bound = bound.max(relaxed);
                continue;
            }
            let g = geometry.get_or_init(|| Geometry {
                ends: ReadRole::ALL.map(|m| End::new(&parts[m.index()], found[m.index()], m, ctx)),
                covered,
                neutral: ctx.mode == AnalysisMode::Meth,
                global: residual::global_split(ctx.mode, ctx.reference.base_count()),
            });
            let mut deficits = [0; 2];
            deficits[i] = p[i] - x;
            deficits[j] = p[j] - y;
            let cutoff = perfect - bound.max(best - STABLE);
            let mut loss = g.shared_loss(perfect, known, deficits, cutoff);
            // Relax only the missing domain. A fixed anchor is not
            // another unknown start, even when a different mate was
            // truncated at the same score.
            if let Some((_, first)) = known {
                let anchors = if first {
                    &mate.hits[..1]
                } else {
                    &mate.hits[1..]
                };
                if let Some(score) = omitted_overlap(&parts[i], found[i], anchors, ctx, p[i] - loss)
                {
                    loss = loss.min(p[i] - score);
                }
            } else {
                for m in 0..2 {
                    if let Some(score) = found[m].omitted {
                        loss = loss.min(p[m] - score);
                    }
                }
            }
            let ceiling = perfect - loss;
            bound = bound.max(relaxed.min(ceiling));
        }
        Some(bound)
    })
}

#[cfg(test)]
mod tests;
