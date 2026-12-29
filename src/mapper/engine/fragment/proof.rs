//! Loss of a physical path which escapes all completed keys. Key offsets
//! refer to the oriented query. Columns always run from R1 towards R2.
use super::{joint_loss, Observation};
use crate::fragment_record::ChemistryComparison;
use crate::mapper::engine::{
    banded_sw,
    keys::{Key, Status},
    residual, Arm, GenomicOrientation, MAX_BASES,
};

#[derive(Debug, Default, Clone, Copy)]
pub(in crate::mapper::engine) struct Column {
    /// R1 and R2 observation bits.
    pub(in crate::mapper::engine) reads: u8,
    /// Minimum sequencing loss, even with an arbitrary reference.
    pub(in crate::mapper::engine) unavoidable: u8,
    /// Additional loss if the indexed representative changes symbol.
    pub(in crate::mapper::engine) extra: u8,
    // The opposite-alphabet refund can depend on a neighbouring base.
    pub(in crate::mapper::engine) context: i8,
}

impl Column {
    pub(super) fn new(
        a: Observation,
        b: Option<Observation>,
        reads: u8,
        chemistry: ChemistryComparison,
        neutral: bool,
    ) -> Self {
        let mask = super::verify::accepted(a.base, chemistry);
        let free = neutral
            && matches!(
                (chemistry, a.base),
                (ChemistryComparison::C2T, b'A') | (ChemistryComparison::G2A, b'T')
            );
        let (unavoidable, extra) = match b {
            None => (0, a.cost),
            Some(b) => {
                let baseline = joint_loss(a, b, 15, chemistry);
                // Minimize over the union of canonical reference classes
                // that break this symbol. A mutation costs at most eight.
                let changed = joint_loss(a, b, 15 ^ mask, chemistry);
                (baseline, (changed - baseline).min(banded_sw::GAP_OPEN))
            }
        };
        // A CpG refund can leave a converted observation free even if it
        // broke a key in the other alphabet. Ambiguities cannot seed.
        let extra = if free || !matches!(a.base, b'A' | b'C' | b'G' | b'T') {
            0
        } else {
            extra
        };
        Self {
            reads,
            unavoidable: unavoidable as u8,
            extra: extra as u8,
            context: 0,
        }
    }

    // In C2T an A can break an indexed symbol for free only at
    // genomic CG. If its predecessor cannot represent C, then either
    // that predecessor changes, or a gap or cut separates the bases.
    // Reverse complementation gives the symmetric rule for G2A.
    pub(in crate::mapper::engine) fn context(
        bases: &[u8],
        i: usize,
        chem: ChemistryComparison,
    ) -> i8 {
        match (chem, bases[i]) {
            (ChemistryComparison::C2T, b'A') if i > 0 && matches!(bases[i - 1], b'A' | b'G') => -1,
            (ChemistryComparison::G2A, b'T')
                if i + 1 < bases.len() && matches!(bases[i + 1], b'T' | b'C') =>
            {
                1
            }
            _ => 0,
        }
    }

    fn reward(self) -> i32 {
        2 * self.reads.count_ones() as i32
    }
}

pub(in crate::mapper::engine) struct Profile<'a> {
    pub(in crate::mapper::engine) columns: &'a [Column],
    pub(in crate::mapper::engine) baseline: i32,
    pub(in crate::mapper::engine) perfect: i32,
    pub(in crate::mapper::engine) split: i32,
}

impl<'a> Profile<'a> {
    /// Charge edits on one read only. A zero weight lets a prepaid
    /// conflict disrupt a key for free, regardless of the allele chosen.
    pub(in crate::mapper::engine) fn marginal(
        scratch: &'a mut [Column; MAX_BASES],
        costs: impl ExactSizeIterator<Item = u8>,
        split: i32,
    ) -> Self {
        let columns = &mut scratch[..costs.len()];
        for (c, extra) in columns.iter_mut().zip(costs) {
            *c = Column {
                reads: 1,
                extra,
                ..Column::default()
            };
        }
        Self {
            perfect: 2 * columns.len() as i32,
            columns,
            baseline: 0,
            split,
        }
    }

    pub(in crate::mapper::engine) fn new(columns: &'a [Column], opening: i32) -> Self {
        let mut perfect = 0;
        let mut baseline = 0;
        let mut split = opening;
        for &c in columns {
            let b = i32::from(c.unavoidable);
            perfect += c.reward();
            baseline += b;
            // Between split arms the resolver can omit observations.
            // Relax the gap to any subset, including either terminal end.
            split += b.min(c.reward());
        }
        Self {
            columns,
            baseline,
            perfect,
            split,
        }
    }

    /// A suffix starting at i and a prefix ending at i open one clip
    /// for each read continuing across the cut. Removing a whole mate
    /// loses its rewards without an opening on that mate.
    fn clip(&self, i: usize) -> i32 {
        if i == 0 || i == self.columns.len() {
            return 0;
        }
        let through = self.columns[i - 1].reads & self.columns[i].reads;
        residual::CLIP_OPEN * through.count_ones() as i32
    }

    /// For the next column, store the cheapest extra loss with the last
    /// disruption at each possible position. At the end of [l,r) discard
    /// states with their last disruption before l. Since both endpoints
    /// are monotone, a later disruption also satisfies every intervening
    /// deadline. Insertions need a second state for the affine extension.
    /// A deletion inside a key can be replaced by a disruption at its
    /// right neighbour for at most the opening cost. Nothing is charged
    /// twice when a two-base insertion touches two adjacent dependencies.
    pub(in crate::mapper::engine) fn loss(&self, arm: Arm, keys: &[Key]) -> i32 {
        let n = self.columns.len();
        debug_assert!(n <= MAX_BASES);
        let reverse = arm.orientation == GenomicOrientation::Reverse;
        let completed = keys.iter().enumerate().filter_map(|(i, _)| {
            let k = keys[if reverse { keys.len() - 1 - i } else { i }];
            matches!(k.status, Status::ExaminedComplete | Status::BrokenZeroHits).then(|| {
                let mut span = if reverse {
                    n - k.dependency_end()..n - k.start()
                } else {
                    k.start()..k.dependency_end()
                };
                span.start -= usize::from(self.columns[span.start].context < 0);
                span.end += usize::from(self.columns[span.end - 1].context > 0);
                span
            })
        });
        self.path_loss(completed)
    }

    fn path_loss(&self, keys: impl Iterator<Item = std::ops::Range<usize>>) -> i32 {
        let mut completed = keys.peekable();
        let mut last = [0i32; MAX_BASES];
        let mut best = 0;
        let mut insertion = i32::MAX / 2;
        let mut prefix = 0;
        let mut result = self.split;
        for (i, &c) in self.columns.iter().enumerate() {
            let open = self.clip(i);
            // Terminate before i. Keys extending into the suffix are hit
            // by the clip itself. A prefix can precede any retained run.
            result = result.min(self.perfect - prefix + best + open);
            // A shared insertion still pays the conflicting observations.
            insertion = insertion.min(best + banded_sw::GAP_OPEN - 2) + c.reward() + 2;
            prefix += c.reward() - i32::from(c.unavoidable);
            last[i] = (best + i32::from(c.extra))
                .min(insertion)
                .min(prefix + self.clip(i + 1));
            best = best.min(last[i]);
            while let Some(k) = completed.next_if(|k| k.end == i + 1) {
                best = *last[k].iter().min().unwrap();
            }
        }
        result.min(self.baseline + best)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mapper::engine::verify::accepted;
    use ChemistryComparison::{Dna, C2T, G2A};

    fn exact(
        a: Observation,
        b: Option<Observation>,
        allowed: u8,
        chem: ChemistryComparison,
    ) -> i32 {
        let penalty = |o: Observation, x| o.cost * i32::from(accepted(o.base, chem) & x == 0);
        match b {
            None => penalty(a, allowed),
            Some(b) => [1, 2, 4, 8]
                .into_iter()
                .map(|x| 8 * i32::from(x & allowed == 0) + penalty(a, x) + penalty(b, x))
                .min()
                .unwrap(),
        }
    }

    #[test]
    fn every_symbol_and_quality_pair_has_a_valid_extra_loss() {
        for (chem, neutral) in [
            (Dna, false),
            (C2T, false),
            (G2A, false),
            (C2T, true),
            (G2A, true),
        ] {
            for &x in b"ACGTRYSWKMBDHVN" {
                for &y in b"ACGTRYSWKMBDHVN" {
                    for qa in (0..=30).step_by(5) {
                        for qb in (0..=30).step_by(5) {
                            let a = Observation::new(x, qa, chem);
                            let b = Observation::new(y, qb, chem);
                            let c = Column::new(a, Some(b), 3, chem, neutral);
                            for &r in b"ACGTN" {
                                let mask = accepted(r, chem);
                                let mut allowed = mask;
                                if neutral && r == b'C' {
                                    allowed |= 8;
                                }
                                if neutral && r == b'G' {
                                    allowed |= 1;
                                }
                                let loss = exact(a, Some(b), allowed, chem);
                                assert_eq!(joint_loss(a, b, allowed, chem), loss);
                                // Shared geometry relies on both marginal ceilings,
                                // including ambiguous calls and CpG refunds.
                                for single in [a, b] {
                                    assert!(loss >= exact(single, None, allowed, chem));
                                }
                                let broken = mask & accepted(x, chem) == 0;
                                assert!(
                                    i32::from(c.unavoidable)
                                        + i32::from(broken) * i32::from(c.extra)
                                        <= loss
                                );
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn adjacent_keys_can_share_an_affine_opening() {
        let p = Profile::new(
            &[Column {
                reads: 1,
                unavoidable: 0,
                extra: 8,
                context: 0,
            }; 34],
            60,
        );
        assert_eq!(p.path_loss([0..17, 17..34].into_iter()), 14);
    }

    #[test]
    fn refunded_symbol_requires_a_neighbour_or_an_edit() {
        for chem in [C2T, G2A] {
            for &x in b"ACGTN" {
                for &y in b"ACGTN" {
                    let bases = [x, y];
                    for i in 0..2 {
                        let direction = Column::context(&bases, i, chem);
                        if direction == 0 {
                            continue;
                        }
                        let j = i.checked_add_signed(direction as isize).unwrap();
                        let cg = b"CG";
                        assert_ne!(
                            accepted(bases[i], chem) & accepted(cg[i], chem),
                            accepted(cg[i], chem)
                        );
                        assert_eq!(accepted(bases[j], chem) & accepted(cg[j], chem), 0);
                    }
                }
            }
        }
    }

    // Enumerate every four-letter reference over six symbols, every
    // retained interval, both orientations and all insert lengths of the
    // two-cycle mates. Each disruption is recorded as a singleton key,
    // a stronger constraint than requiring any hit in a larger interval.
    #[test]
    fn exhaustive_toy_references_bound_clips_gaps_and_junctions() {
        let mut counts = [0u64; 4];
        let complement = crate::output::complement_base;
        for (chem, neutral) in [
            (Dna, false),
            (C2T, false),
            (G2A, false),
            (C2T, true),
            (G2A, true),
        ] {
            for reverse in [false, true] {
                let physical = match (chem, reverse) {
                    (C2T, true) => G2A,
                    (G2A, true) => C2T,
                    _ => chem,
                };
                for (one, two) in [(b"AC", b"GT"), (b"CT", b"GA"), (b"NR", b"TY")] {
                    for n in 1..=4 {
                        let mut reads = Vec::new();
                        let mut columns = Vec::new();
                        for i in 0..n {
                            let a = (i < 2).then(|| Observation::new(one[i], 30, physical));
                            let b = (n - 1 - i < 2)
                                .then(|| Observation::new(two[n - 1 - i], 20, physical));
                            let bits = u8::from(a.is_some()) + 2 * u8::from(b.is_some());
                            let primary = a.or(b).unwrap();
                            let other = a.and(b);
                            columns.push(Column::new(primary, other, bits, physical, neutral));
                            let orient = |o: Observation| Observation {
                                base: if reverse { complement(o.base) } else { o.base },
                                ..o
                            };
                            reads.push((orient(primary), other.map(orient)));
                        }
                        let profile = Profile::new(&columns, 26);
                        let bounds: Vec<_> = (0..1usize << n)
                            .map(|bits| {
                                profile.path_loss(
                                    (0..n).filter(|i| bits & (1 << i) != 0).map(|i| i..i + 1),
                                )
                            })
                            .collect();
                        for word in 0..6usize.pow(4) {
                            let reference: [u8; 4] =
                                std::array::from_fn(|i| b"ACGTNR"[word / 6usize.pow(i as u32) % 6]);
                            let mut scores = [[(0, 0); 4]; 4];
                            for (i, &(a, b)) in reads.iter().enumerate() {
                                for (t, entry) in scores[i].iter_mut().enumerate() {
                                    let x = if reverse { 3 - t } else { t };
                                    let r = reference[x];
                                    let mask = if matches!(r, b'A' | b'C' | b'G' | b'T') {
                                        accepted(r, chem)
                                    } else {
                                        0
                                    };
                                    let mut free = mask;
                                    if neutral && r == b'C' && reference.get(x + 1) == Some(&b'G') {
                                        free |= 8;
                                    }
                                    if neutral && r == b'G' && x > 0 && reference[x - 1] == b'C' {
                                        free |= 1;
                                    }
                                    let broken =
                                        usize::from(accepted(a.base, chem) & mask == 0) << i;
                                    *entry = (exact(a, b, free, chem), broken);
                                }
                            }
                            let segment = |lo: usize, hi: usize, start: usize| {
                                let mut sum = 0;
                                let mut mask = 0;
                                for (j, row) in scores[lo..hi].iter().enumerate() {
                                    let (loss, bit) = row[start + j];
                                    sum += loss;
                                    mask |= bit;
                                }
                                (sum, mask)
                            };
                            for lo in 0..n {
                                for hi in lo + 1..=n {
                                    let mut clip = 0;
                                    let mut absent = 0;
                                    for (i, c) in profile.columns.iter().enumerate() {
                                        if i < lo || i >= hi {
                                            clip += c.reward();
                                            absent |= 1 << i;
                                        }
                                    }
                                    for bit in [1, 2] {
                                        let present = |l: usize, r: usize| {
                                            profile.columns[l..r].iter().any(|c| c.reads & bit != 0)
                                        };
                                        if present(lo, hi) {
                                            clip += 6
                                                * (i32::from(present(0, lo))
                                                    + i32::from(present(hi, n)));
                                        }
                                    }
                                    let mut check = |class: usize, loss: i32, broken: usize| {
                                        counts[class] += 1;
                                        assert!(bounds[broken|absent] <= loss+clip,
                                            "{chem:?} {reverse} {reference:?} {n} {lo}..{hi} {class} {loss} {clip}");
                                    };
                                    for start in 0..=4 - (hi - lo) {
                                        let (loss, mask) = segment(lo, hi, start);
                                        check(0, loss, mask);
                                    }
                                    for cut in lo..hi {
                                        for end in cut + 1..=hi {
                                            let len = end - cut;
                                            if len == hi - lo {
                                                continue;
                                            }
                                            let inserted = (cut..end)
                                                .map(|i| {
                                                    let (a, b) = reads[i];
                                                    profile.columns[i].reward()
                                                        + 2
                                                        + if b.is_some() {
                                                            exact(a, b, 15, chem)
                                                        } else {
                                                            0
                                                        }
                                                })
                                                .sum::<i32>();
                                            for start in 0..=4 - (hi - lo - len) {
                                                let (x, l) = segment(lo, cut, start);
                                                let (y, r) = segment(end, hi, start + cut - lo);
                                                check(
                                                    1,
                                                    6 + inserted + x + y,
                                                    l | r | (((1 << len) - 1) << cut),
                                                );
                                            }
                                        }
                                    }
                                    for cut in lo + 1..hi {
                                        for gap in 1..=4 - (hi - lo) {
                                            for start in 0..=4 - (hi - lo) - gap {
                                                let (x, l) = segment(lo, cut, start);
                                                let (y, r) =
                                                    segment(cut, hi, start + cut - lo + gap);
                                                check(
                                                    2,
                                                    6 + 2 * gap as i32 + x + y,
                                                    l | r | (1 << cut),
                                                );
                                            }
                                        }
                                        for end in cut..hi {
                                            let omitted = profile.columns[cut..end]
                                                .iter()
                                                .map(|c| c.reward())
                                                .sum::<i32>();
                                            for i in 0..=4 - (cut - lo) {
                                                for j in 0..=4 - (hi - end) {
                                                    let (x, l) = segment(lo, cut, i);
                                                    let (y, r) = segment(end, hi, j);
                                                    check(
                                                        3,
                                                        26 + omitted + x + y,
                                                        l | r | (1 << cut),
                                                    );
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        eprintln!("Enumerated placements by path class {counts:?}");
        assert!(counts.iter().all(|&n| n > 0));
    }
}
