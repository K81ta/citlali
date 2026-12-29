//! Exact product ranking for both refinement and final capture.
use super::*;

pub(super) struct Pricing {
    pub(super) ends_a: Vec<Option<AlignedSource>>,
    pub(super) ends_b: Vec<Option<AlignedSource>>,
    pub(super) discordant: i32,
    pub(super) discarded: Option<Discarded>,
}

// A bounded selection can be folded in chunks. Only the row and column
// of the combined maximum require a separate exclusion in the losing tail.
fn combine(current: &mut Option<Discarded>, incoming: Option<Discarded>) {
    let Some(mut next) = incoming else {
        return;
    };
    let Some(top) = current.as_mut() else {
        *current = Some(next);
        return;
    };
    if next.best > top.best {
        std::mem::swap(top, &mut next);
    }
    let other = next.excluding(top.mates[0], top.mates[1]);
    for (bound, alt) in top.alternatives.iter_mut().zip(other) {
        *bound = (*bound).max(alt);
    }
}

impl Job<'_> {
    pub(super) fn merge(
        &self,
        left: &Hypothesis,
        right: &Hypothesis,
    ) -> Option<(usize, Vec<AlignedSource>)> {
        let (length, sources) = overlap::merge(left, right)?;
        let inferred = self.interpretation.with_reference_length(length);
        let mask = FragmentEvidenceView::new(self.raw, &inferred).mapping_mask();
        // A split seen by just one end must lie outside the other
        // end's available observations, even before alignment clips.
        if (left.sources.len() > 1) != (right.sources.len() > 1) {
            let role = if left.sources.len() > 1 {
                ReadRole::R2
            } else {
                ReadRole::R1
            };
            let other = if role == ReadRole::R2 { right } else { left };
            let end = other.sources[0]
                .read_ranges(role)
                .map(|(_, r)| r.end)
                .max()?;
            if end != mask.range(role).end {
                return None;
            }
        }
        // Respect fragment-relative end masks. A path crossing one
        // needs the independently masked consensus search instead.
        for role in ReadRole::ALL {
            let allowed = mask.range(role);
            if sources.iter().any(|s| {
                s.read_ranges(role)
                    .any(|(_, r)| r.start < allowed.start || r.end > allowed.end)
            }) {
                return None;
            }
        }
        Some((length, sources))
    }

    pub(super) fn price_pairs(
        &self,
        ctx: MapperRunContext<'_>,
        gap: u64,
        coextensive: bool,
        [a, b]: [&Choices; 2],
        pairs: &mut Vec<Pair>,
    ) -> Pricing {
        let (q1, q2) = (&self.parts[0], &self.parts[1]);
        // An inward disruption beside a discordant mate may end with
        // chance matches to the next origin, even if that mate is intact.
        let discordant_clip =
            ctx.mode != AnalysisMode::Dna && !adjacent(&a.hits[0], &b.hits[0], gap);
        let guard_a = discordant_clip || inner_clip(&b.hits[0], q2, ReadRole::R2);
        let guard_b = discordant_clip || inner_clip(&a.hits[0], q1, ReadRole::R1);
        // Test disjoint spacing on the same guarded ends that will be
        // emitted. A shared path needs the original observations instead.
        let guarded = |choices: &Choices, q: &Query, role, guard: bool| {
            choices
                .hits
                .iter()
                .map(|h| {
                    (guard && inner_clip(h, q, role)).then(|| {
                        let mut source = h.sources[0].clone();
                        guard_inner(&mut source, role);
                        source
                    })
                })
                .collect::<Vec<_>>()
        };
        let ends_a = guarded(a, q1, ReadRole::R1, guard_a);
        let ends_b = guarded(b, q2, ReadRole::R2, guard_b);
        let evidence = FragmentEvidenceView::new(self.raw, &self.interpretation);
        let global = residual::global_split(ctx.mode, ctx.reference.base_count());
        let copies = a.copies.saturating_add(b.copies);
        // The extra origin pays for the global search and ceil(log2(copies + 1)).
        let discordant = -global - (usize::BITS - copies.leading_zeros()) as i32;
        pairs.clear();
        let keep = 2 * witnesses();
        pairs.reserve_exact((2 * keep).min(a.hits.len() * b.hits.len()));
        let mut discarded = None;
        for (i, left) in a.hits.iter().enumerate() {
            for (j, right) in b.hits.iter().enumerate() {
                if pairs.len() == 2 * keep {
                    combine(&mut discarded, retain_pairs(pairs, keep));
                }
                // A shared edit or junction can refund more than the raw
                // pair's deficit. Rank the exact score before truncation.
                if overlap::possible(left, right)
                    && let Some((_, sources)) = self.merge(left, right)
                {
                    let score = fragment::score(ctx, evidence, &sources);
                    pairs.push((Reverse(score), i, j, true));
                } else {
                    let compatible = !coextensive
                        && agreement(
                            ends_a[i]
                                .as_ref()
                                .unwrap_or_else(|| left.sources.last().unwrap()),
                            ends_b[j].as_ref().unwrap_or(&right.sources[0]),
                            gap,
                        );
                    let score = fragment::disjoint(left.score, right.score, compatible, discordant);
                    pairs.push((Reverse(score), i, j, compatible));
                }
            }
        }
        combine(&mut discarded, retain_pairs(pairs, keep));

        Pricing {
            ends_a,
            ends_b,
            discordant,
            discarded,
        }
    }
}

#[cfg(test)]
#[test]
fn folding_product_tails_preserves_every_mate_exclusion() {
    let mut retained = Vec::new();
    let mut tail = None;
    let mut all = Vec::new();
    for i in 0..39 {
        for j in 0..35 {
            let p = (Reverse(((i * 19 + j * 37) % 67) as i32), i, j, i == j);
            all.push(p);
            retained.push(p);
            if retained.len() == 64 {
                combine(&mut tail, retain_pairs(&mut retained, 32));
            }
        }
    }
    combine(&mut tail, retain_pairs(&mut retained, 32));
    let full = retain_pairs(&mut all, 32).unwrap();
    let actual = tail.unwrap();
    assert_eq!(all, retained);
    for i in 0..39 {
        for j in 0..35 {
            assert_eq!(actual.excluding(i, j), full.excluding(i, j));
        }
    }
}
