//! Recheck only starts that participated in the ordinary ranking.
use super::*;
use crate::mapper::mapq::{margin_phred, sufficient};

impl Hit {
    pub(super) fn convert_retained(
        &self,
        query: &mut Query,
        reference: &CanonicalReference,
    ) -> Result<bool, MapperError> {
        let (retained, converted) = match search_space(self.best.comparison) {
            SearchSpace::C2t => (b'C', b'T'),
            SearchSpace::G2a => (b'G', b'A'),
            SearchSpace::Dna => return Ok(false),
        };
        let reverse = self.best.orientation == GenomicOrientation::Reverse;
        let mut changed = false;
        // Query bases are in fragment order, including the quality-selected
        // observation at each position of a merged overlap.
        let len = self.best.arms.iter().map(|a| a.len).sum::<usize>();
        let mut offset = 0;
        for arm in self.best.arms {
            // The reporting guard hides bases that still contributed to the score.
            let [left, right] = arm.clips.map(|clip| clip.saturating_sub(METH_CLIP_GUARD));
            for i in left..arm.len - right {
                let p = offset + i;
                let base = &mut query.bases[if reverse { len - 1 - p } else { p }];
                if oriented_base(*base, reverse) == retained
                    && reference.base_by_internal_id(self.best.contig, arm.start + i as u64)?
                        == retained
                {
                    *base = oriented_base(converted, reverse);
                    changed = true;
                }
            }
            offset += arm.len;
        }
        Ok(changed)
    }

    pub(super) fn check_rivals(
        &mut self,
        query: &Query,
        reference: &CanonicalReference,
        orientation: GenomicOrientation,
        comparison: ComparisonPolicy,
        group: &mut [Stream],
        starts: &[[u64; 2]],
    ) {
        let arms = query.arms();
        let reverse = orientation == GenomicOrientation::Reverse;
        let n = group.len();
        for (i, stream) in group.iter_mut().enumerate() {
            stream.prepare(
                arms[if reverse { n - 1 - i } else { i }],
                reverse,
                search_space(comparison),
            );
        }
        let offset = reference.contigs()[self.best.contig as usize].base_offset;
        let same_route = orientation == self.best.orientation && comparison == self.best.comparison;
        for pair in starts {
            let fixed =
                [0, 1].map(|i| i < n && same_route && pair[i] == offset + self.best.arms[i].start);
            if fixed[..n].iter().all(|&same| same) {
                continue;
            }
            // Every flip preserves a winner match, including the mismatch
            // pattern used by clipping. Non-tied admitted rivals were already
            // outside the limited-search margin, so a close one gained score.
            let score: i32 = group
                .iter()
                .zip(pair)
                .map(|(stream, &start)| {
                    stream
                        .score(reference.packed_bases(), start)
                        .expect("previously scored definite reference")
                        .score
                })
                .sum();
            if !sufficient(
                margin_phred(
                    i64::from(self.best.score()) * HALF_NAT,
                    i64::from(score) * HALF_NAT,
                ),
                true,
            ) {
                for (shared, same) in self.shared_arms.iter_mut().zip(fixed) {
                    *shared &= same;
                }
            }
        }
    }
}
