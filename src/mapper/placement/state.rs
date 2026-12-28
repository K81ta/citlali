//! Confidence that depends on the methylation state of the read.
use super::confidence::same_component_assignment;
use super::refine::{affine_score, RefinementScratch};
use super::*;
use crate::mapper::align::{AlignmentPolicy, MethConversion};
use crate::mapper::alignment_semantics::{
    emission_upper, gap_band, genomic_likelihoods, iupac_mask, orient_mask, prepare_reference_base,
    EmissionUpper,
};
use crate::mapper::discovery::SeedAnchor;
#[cfg(test)]
use crate::mapper::evidence::RawObservationId;
use crate::mapper::mapq::{margin_phred, sufficient};

/// Scores of one atom against A, C, G, T and an unresolved reference base.
type Row = [i64; 5];

fn span_length(c: &Component) -> usize {
    (c.span.end - c.span.start) as usize
}

/// Atoms of a component in ascending reference order. The finalizer aligns in
/// this order too, so tied gaps fall on the same bases on either strand.
fn atoms_along_reference(c: &Component) -> impl ExactSizeIterator<Item = usize> + '_ {
    (0..c.end - c.first).map(|k| match c.span.orientation {
        GenomicOrientation::Forward => c.first + k,
        GenomicOrientation::Reverse => c.end - 1 - k,
    })
}

#[derive(Default)]
struct AnchorRival {
    close: bool,
    tied: bool,
    moved: [bool; 2],
}

/// Storage shared by all exact comparisons of a fragment.
struct StateScratch {
    rows: Vec<Row>,
    classes: Vec<u8>,
    affine: RefinementScratch,
    memory: MemoryAccount,
}

impl StateScratch {
    fn new(mapper: &Mapper<'_>, n: usize, m: usize) -> Result<Self, MapperError> {
        let mut memory = mapper.scratch_account();
        memory.ensure(n * size_of::<Row>() + m)?;
        Ok(Self {
            rows: Vec::with_capacity(n),
            classes: Vec::with_capacity(m),
            affine: RefinementScratch::default(),
            memory,
        })
    }
}

impl Mapper<'_> {
    /// Change the same raw observations in every placement. Original
    /// acceptance still applies, so only a narrowing margin can remove calls.
    pub(super) fn state_dependent(
        &self,
        candidates: &[Ranked],
        relation: &Relation,
        groups: &[std::ops::Range<usize>],
        overflow: Overflow,
        scratch: &mut FinalizerScratch,
        result: &mut MappingResult,
    ) -> Result<(), MapperError> {
        let (selected, competitors) = candidates.split_first().expect("a selected placement");
        result.state_dependent = vec![false; groups.len()];
        if !selected
            .components
            .iter()
            .any(|c| matches!(c.comparison, ComparisonPolicy::Meth(_)))
            || (competitors.is_empty()
                && self.confidence_anchors(relation).0.len() <= selected.components.len())
        {
            return Ok(());
        }
        let mut memory = self.scratch_account();
        memory.ensure(competitors.len() * size_of::<&Ranked>())?;
        let mut close = Vec::with_capacity(competitors.len());
        let mut scores = None;
        for (index, group) in groups.iter().enumerate() {
            let source = &selected.components[group.clone()];
            let ComparisonPolicy::Meth(conversion) = source[0].comparison else {
                continue;
            };
            let mut source_memory = self.scratch_account();
            let methylated = self.retained_cytosines(
                relation,
                source,
                conversion,
                &mut source_memory,
                group.start,
                scratch,
                &mut result.paths,
            )?;
            if !methylated.contains(&true) {
                continue;
            }
            let scores = match &mut scores {
                Some(scores) => scores,
                None => {
                    let (n, m) = candidates
                        .iter()
                        .flat_map(|p| &p.components)
                        .fold((0usize, 0usize), |(n, m), c| {
                            (n.max(c.end - c.first), m.max(span_length(c)))
                        });
                    scores.insert(StateScratch::new(self, n, m.max(n))?)
                }
            };
            let conversion = match (source[0].span.orientation, conversion) {
                (GenomicOrientation::Forward, same) => same,
                (GenomicOrientation::Reverse, MethConversion::C2T) => MethConversion::G2A,
                (GenomicOrientation::Reverse, MethConversion::G2A) => MethConversion::C2T,
            };
            let mut delta = |relation: &Relation, c: &Component| -> Result<i64, MapperError> {
                Ok(self.rescore_component(relation, c, &methylated, conversion, scores)? - c.score)
            };
            let mut source_deltas = Vec::with_capacity(source.len());
            for s in source {
                source_deltas.push(delta(relation, s)?);
            }
            let source_gain: i64 = source_deltas.iter().sum();
            let best = selected.score + source_gain;
            let mut tied = false;
            close.clear();
            for competitor in competitors {
                let other = self.profiles.relation(competitor.relation);
                let preserved = |c: &Component| {
                    source.iter().position(|s| {
                        same_component_assignment(&self.profiles, relation, s, &other, c)
                    })
                };
                let matters = |gain| {
                    gain > source_gain
                        && !sufficient(
                            margin_phred(best, competitor.score + gain),
                            result.search_limited,
                        )
                };
                // Every retained component has already been refined between
                // fixed ends. Omitted coarse paths have no such baseline.
                let upper = competitor
                    .components
                    .iter()
                    .map(|c| match preserved(c) {
                        Some(i) => source_deltas[i],
                        None => self.gain_bound(&other, c, &methylated, conversion),
                    })
                    .sum();
                if !matters(upper) {
                    continue;
                }
                let mut gain = 0;
                for c in &competitor.components {
                    gain += match preserved(c) {
                        Some(i) => source_deltas[i],
                        None => delta(&other, c)?,
                    };
                }
                if matters(gain) {
                    tied |= competitor.score + gain >= best;
                    close.push(competitor);
                }
            }
            // Replacing just this source leaves all other scores and joins unchanged.
            let source_best = source.iter().map(|c| c.score).sum::<i64>() + source_gain;
            let anchor_rival = self.converted_anchor_rival(
                relation,
                source,
                &source_deltas,
                &methylated,
                conversion,
                source_best,
                result.search_limited,
                scores,
            )?;
            if close.is_empty() && !anchor_rival.close {
                continue;
            }
            tied |= anchor_rival.tied;
            result.state_dependent[index] = true;
            // A truncated witness list cannot certify coordinates for a
            // source that an omitted path could move. On a limited tie a
            // partial source may also have copies outside the search.
            let partial = || {
                !source.iter().any(|c| {
                    ReadRole::ALL.into_iter().any(|role| {
                        let evidence = self.profiles.evidence;
                        evidence.observation_interval(role, c.first..c.end, relation.length)
                            == Some(evidence.template_offsets(role))
                    })
                })
            };
            if result
                .component_confidence
                .get(index)
                .is_some_and(|source| source.evidence.unresolved_competitor)
                || overflow.coarse_all
                || overflow.unchecked_score.is_some()
                || overflow.checked_score.is_some()
                || overflow
                    .coarse_changed
                    .checked_shr(index as u32)
                    .is_some_and(|bits| bits & 1 != 0)
                || ((tied || result.equal_best_distinct_identity)
                    && result.search_limited
                    && partial())
            {
                continue;
            }
            let mut ranges = Vec::with_capacity(source.len());
            for (pos, c) in source.iter().enumerate() {
                if anchor_rival.moved.get(pos).copied().unwrap_or(false) {
                    continue;
                }
                if let Some(range) = self.shared_range(
                    relation,
                    c,
                    self.ungapped(relation, c),
                    close.iter().copied(),
                ) {
                    ranges.push(range);
                }
            }
            if !ranges.is_empty() {
                if result.state_shared.is_empty() {
                    result.state_shared.reserve_exact(groups.len());
                    result.state_shared.resize_with(groups.len(), Vec::new);
                }
                result.state_shared[index] = ranges;
            }
        }
        Ok(())
    }

    /// Extend the seed to the source's query interval. The candidate score
    /// initially carries only the cost of clipping at contig boundaries.
    fn project_state_anchor(
        &self,
        basic: &Relation,
        relation: &Relation,
        s: &Component,
        anchor: &SeedAnchor,
        allow_same: bool,
        out: &mut Vec<Component>,
    ) {
        if !matches!(anchor.comparison, ComparisonPolicy::Meth(_))
            || !mate_range(relation, anchor.mate).contains(&s.first)
        {
            return;
        }
        // Confirmed overlap anchors are already in physical coordinates.
        let q0 = if anchor.raw_role.is_none() {
            anchor.physical.start
        } else {
            let Some(position) = self.profiles.seed_position(
                basic,
                relation,
                anchor.physical.start,
                anchor.raw_role,
            ) else {
                return;
            };
            position
        };
        let contig = anchor.contig_id;
        let length = i128::from(self.reference.contigs()[contig as usize].base_length);
        let orientation = anchor.orientation;
        let (start, end) = match orientation {
            GenomicOrientation::Forward => {
                let diag = i128::from(anchor.support_reference_start) - q0 as i128;
                (diag + s.first as i128, diag + s.end as i128)
            }
            GenomicOrientation::Reverse => {
                let diag = i128::from(anchor.support_reference_end) + q0 as i128;
                (diag - s.end as i128, diag - s.first as i128)
            }
        };
        if start >= length || end <= 0 {
            return;
        }
        let low = (-start).max(0) as usize;
        let high = (end - length).max(0) as usize;
        let (prefix, suffix) = match orientation {
            GenomicOrientation::Forward => (low, high),
            GenomicOrientation::Reverse => (high, low),
        };
        let cand = Component {
            first: s.first + prefix,
            end: s.end - suffix,
            span: CanonicalSpan {
                contig,
                orientation,
                start: start.max(0) as u64,
                end: end.min(length) as u64,
            },
            comparison: anchor.comparison,
            score: -self.policy.clip_cost(prefix) - self.policy.clip_cost(suffix),
        };
        let mut emit = |candidate: Component| {
            if allow_same
                || !same_component_assignment(&self.profiles, relation, s, relation, &candidate)
            {
                out.push(candidate);
            }
        };
        emit(cand);
        // A seed on either side of a net indel fixes only one end of the span.
        let m = span_length(s);
        if s.end - s.first != m {
            let m = m as i128;
            for (lo, hi) in [(start, start + m), (end - m, end)] {
                if lo >= 0 && hi <= length {
                    emit(Component {
                        first: s.first,
                        end: s.end,
                        span: CanonicalSpan {
                            start: lo as u64,
                            end: hi as u64,
                            ..cand.span
                        },
                        score: 0,
                        ..cand
                    });
                }
            }
        }
    }

    /// A competitor can disappear during ordinary ranking before its retained
    /// cytosines are converted. Revisit complete seed diagonals for this source.
    #[allow(clippy::too_many_arguments)]
    fn converted_anchor_rival(
        &self,
        relation: &Relation,
        source: &[Component],
        source_deltas: &[i64],
        methylated: &[bool],
        conversion: MethConversion,
        best: i64,
        limited: bool,
        scratch: &mut StateScratch,
    ) -> Result<AnchorRival, MapperError> {
        let mut result = AnchorRival::default();
        let boundary = match (source, relation.boundary) {
            ([_], _) => None,
            ([left, right], Some(b)) if left.end <= b && right.first >= b => Some(b),
            _ => return Ok(result),
        };
        let basic = self.profiles.relation(self.profiles.basic_key());
        let (anchors, _) = self.confidence_anchors(relation);
        let mut memory = self.scratch_account();
        let capacity = 3 * anchors.len() + if boundary.is_some() { 2 } else { 0 };
        memory.ensure(capacity * size_of::<Component>())?;
        let mut rivals = Vec::with_capacity(capacity);
        if boundary.is_some() {
            // A rescued or gapped winner may have no matching seed diagonal.
            rivals.extend(source.iter().map(|&c| Component { score: 0, ..c }));
        }
        for anchor in anchors {
            let s = &source[if boundary.is_some() {
                usize::from(anchor.mate)
            } else {
                0
            }];
            self.project_state_anchor(&basic, relation, s, anchor, boundary.is_some(), &mut rivals);
        }
        if rivals.is_empty() {
            return Ok(result);
        }
        rivals.sort_unstable_by_key(|c| (c.span.contig, c.identity()));
        rivals.dedup_by_key(|c| c.identity());
        // Invert margin_phred's integer division, including the limited-search
        // allowance in mapq::sufficient. The last insufficient gap is inclusive.
        let need_phred = i128::from(crate::fragment_record::MIN_CORRESPONDENCE_QUALITY)
            + if limited { 10 } else { 0 };
        let max_gap = ((need_phred * (1000_i128 << 32) - 1) / 4343) as i64;
        debug_assert!(!sufficient(margin_phred(max_gap, 0), limited));
        debug_assert!(sufficient(margin_phred(max_gap + 1, 0), limited));
        let target = best.saturating_sub(max_gap);
        let mut score = |c: &Component, needed: i64, stop: Option<i64>| {
            scratch.rows.clear();
            for q in atoms_along_reference(c) {
                scratch.rows.push(self.row(
                    self.profiles.likelihood_swapping(
                        relation,
                        q,
                        c.span.orientation,
                        conversion,
                        methylated,
                    ),
                    c.comparison,
                ));
            }
            self.score_rows(
                c,
                needed - c.score - 1,
                true,
                stop.map(|v| v - c.score),
                scratch,
            )
            .map(|v| v + c.score)
        };
        let Some(boundary) = boundary else {
            for c in &rivals {
                let total = score(c, target, Some(best))?;
                if total >= target {
                    result.close = true;
                    result.moved = [true; 2];
                    result.tied = total >= best;
                    if result.tied {
                        break;
                    }
                }
            }
            return Ok(result);
        };
        let right_upper: i64 = (source[1].first..source[1].end)
            .map(|q| self.profiles.upper(relation, q))
            .sum();
        for group in rivals.chunk_by(|a, b| a.span.contig == b.span.contig) {
            let split = group.partition_point(|c| c.first < boundary);
            for left in &group[..split] {
                let same_left =
                    same_component_assignment(&self.profiles, relation, &source[0], relation, left);
                let mut left_score = same_left.then(|| source[0].score + source_deltas[0]);
                for right in &group[split..] {
                    if !refine::same_separated_source(
                        left,
                        right,
                        relation,
                        self.windows.max_mate_gap,
                    ) {
                        continue;
                    }
                    let same_right = same_component_assignment(
                        &self.profiles,
                        relation,
                        &source[1],
                        relation,
                        right,
                    );
                    if same_left && same_right {
                        continue;
                    }
                    // The left score is reused across partners. A diagonal that
                    // suffices for one pair may underestimate another pair.
                    let first = *match &mut left_score {
                        Some(value) => value,
                        None => left_score.insert(score(left, target - right_upper, None)?),
                    };
                    if first + right_upper < target {
                        break;
                    }
                    let second = if same_right {
                        source[1].score + source_deltas[1]
                    } else {
                        let stop = if result.tied { target } else { best };
                        score(right, target - first, Some(stop - first))?
                    };
                    let total = first + second;
                    if total >= target {
                        result.close = true;
                        result.tied |= total >= best;
                        result.moved[0] |= !same_left;
                        result.moved[1] |= !same_right;
                        if result.tied && result.moved == [true; 2] {
                            return Ok(result);
                        }
                    }
                }
            }
        }
        Ok(result)
    }

    fn scratch_account(&self) -> MemoryAccount {
        MemoryAccount::new(&self.memory.budget, self.memory.progress_reserve_bytes)
    }

    /// Only change observations matching the winning reference C (G on the
    /// opposite strand). A C at reference T can be a true variant. Mates
    /// that disagree must not exchange their states.
    #[allow(clippy::too_many_arguments)]
    fn retained_cytosines(
        &self,
        relation: &Relation,
        source: &[Component],
        conversion: MethConversion,
        memory: &mut MemoryAccount,
        first_component: usize,
        scratch: &mut FinalizerScratch,
        paths: &mut SelectedPaths,
    ) -> Result<Vec<bool>, MapperError> {
        let longest = source.iter().map(|s| s.end - s.first).max().unwrap_or(0);
        memory.ensure(
            self.profiles.len() * size_of::<bool>()
                + longest * size_of::<Option<u64>>()
                + source.len() * size_of::<i64>(),
        )?;
        let base = match conversion {
            MethConversion::C2T => b'C',
            MethConversion::G2A => b'G',
        };
        let expected = iupac_mask(base).unwrap();
        let mut observations = vec![false; self.profiles.len()];
        for (index, s) in source.iter().enumerate() {
            let coordinates =
                self.aligned_coordinates(relation, s, first_component + index, scratch, paths)?;
            for (q, coordinate) in (s.first..s.end).zip(coordinates) {
                let Some(coordinate) = coordinate else {
                    continue;
                };
                for raw in self.profiles.atom(relation, q).observations() {
                    if !relation.retains(raw.mate(), raw.raw_offset()) {
                        continue;
                    }
                    let observation = crate::mapper::evidence::raw_observation(
                        self.profiles.evidence,
                        raw,
                        s.span.orientation,
                    );
                    let observed = iupac_mask(observation.raw_base).expect("validated observation");
                    if orient_mask(observed, observation.orientation) == expected
                        && self
                            .profiles
                            .evidence
                            .mapping_eligible(raw.mate(), raw.raw_offset())
                        && self
                            .reference
                            .base_by_internal_id(s.span.contig, coordinate)?
                            == base
                    {
                        observations[self.profiles.observation_index(raw)] = true;
                    }
                }
            }
        }
        Ok(observations)
    }

    /// The reference coordinate of each atom of a component on its
    /// displayed path, or `None` for an inserted atom.
    fn aligned_coordinates(
        &self,
        relation: &Relation,
        s: &Component,
        index: usize,
        scratch: &mut FinalizerScratch,
        paths: &mut SelectedPaths,
    ) -> Result<Vec<Option<u64>>, MapperError> {
        let likelihoods = |q| {
            self.profiles
                .genomic_likelihoods(relation, q, s.span.orientation, s.comparison)
        };
        let (n, m) = (s.end - s.first, span_length(s));
        // Most sources have no gap and need neither the reference nor a table.
        if n == m
            && gap_band(
                n,
                m,
                emission_upper((s.first..s.end).map(likelihoods)),
                s.score,
                self.policy.gap_open_cost,
                self.policy.gap_extend_cost,
            ) == (0, 0)
        {
            return Ok((0..n as u64)
                .map(|i| {
                    Some(match s.span.orientation {
                        GenomicOrientation::Forward => s.span.start + i,
                        GenomicOrientation::Reverse => s.span.end - 1 - i,
                    })
                })
                .collect());
        }
        let mut memory = self.scratch_account();
        memory.ensure(m)?;
        let reference = self.reference_bases(s.span)?;
        let atoms =
            atoms_along_reference(s).map(|q| (self.profiles.atom(relation, q), likelihoods(q)));
        let policy = AlignmentPolicy {
            substitution_cost: self.policy.substitution_cost,
            comparison: s.comparison,
            gap_open_cost: self.policy.gap_open_cost,
            gap_extend_cost: self.policy.gap_extend_cost,
        };
        let columns = paths.reconstruct(
            index,
            scratch,
            atoms,
            &reference,
            s.span.start,
            policy,
            s.score,
            &memory,
        )?;
        let mut coordinates = Vec::with_capacity(n);
        coordinates.extend(
            columns
                .iter()
                .filter(|c| c.atom.is_some())
                .map(|c| c.reference_coordinate),
        );
        if s.span.orientation == GenomicOrientation::Reverse {
            coordinates.reverse();
        }
        Ok(coordinates)
    }

    /// An atom can be inserted (zero gain) or use one reference class.
    /// Maximizing each independently bounds even a changed optimal path.
    fn gain_bound(
        &self,
        relation: &Relation,
        c: &Component,
        mask: &[bool],
        conversion: MethConversion,
    ) -> i64 {
        (c.first..c.end)
            .filter(|&q| {
                self.profiles
                    .atom(relation, q)
                    .observations()
                    .any(|raw| mask[self.profiles.observation_index(raw)])
            })
            .map(|q| {
                let old = self.row(
                    self.profiles.likelihood(relation, q, c.span.orientation),
                    c.comparison,
                );
                let new = self.row(
                    self.profiles.likelihood_swapping(
                        relation,
                        q,
                        c.span.orientation,
                        conversion,
                        mask,
                    ),
                    c.comparison,
                );
                new.into_iter()
                    .zip(old)
                    .map(|(new, old)| new - old)
                    .fold(0, i64::max)
            })
            .sum()
    }

    /// The optimal score of a component between its fixed ends if the given
    /// observations had been read in the other state.
    fn rescore_component(
        &self,
        relation: &Relation,
        c: &Component,
        methylated: &[bool],
        fragment_conversion: MethConversion,
        scratch: &mut StateScratch,
    ) -> Result<i64, MapperError> {
        let changed = |q| {
            self.profiles
                .atom(relation, q)
                .observations()
                .any(|raw| methylated[self.profiles.observation_index(raw)])
        };
        if !(c.first..c.end).any(changed) {
            return Ok(c.score);
        }
        let rows = &mut scratch.rows;
        rows.clear();
        // The present path loses at most this much, which bounds the optimum
        // from below.
        let mut loss = 0;
        for q in atoms_along_reference(c) {
            let row = self.row(
                self.profiles.likelihood_swapping(
                    relation,
                    q,
                    c.span.orientation,
                    fragment_conversion,
                    methylated,
                ),
                c.comparison,
            );
            if changed(q) {
                let read = self.row(
                    self.profiles.likelihood(relation, q, c.span.orientation),
                    c.comparison,
                );
                loss += read
                    .into_iter()
                    .zip(row)
                    .map(|(old, new)| old - new)
                    .max()
                    .unwrap()
                    .max(0);
            }
            rows.push(row);
        }
        self.score_rows(c, c.score - loss, false, None, scratch)
    }

    /// A lower bound for a retained path, or one below the lowest score
    /// of interest for a projected rival. Scores below that floor may tie it.
    fn score_rows(
        &self,
        c: &Component,
        mut lower: i64,
        projected: bool,
        short_circuit_at: Option<i64>,
        scratch: &mut StateScratch,
    ) -> Result<i64, MapperError> {
        let n = c.end - c.first;
        let m = span_length(c);
        let StateScratch {
            rows,
            classes,
            affine,
            memory,
        } = scratch;
        classes.clear();
        self.reference
            .append_sequence(c.span.contig, c.span.start, m as u64, classes, |base| {
                prepare_reference_base(base).score_class()
            })?;
        if n == m {
            let diagonal = rows
                .iter()
                .zip(classes.iter())
                .map(|(row, &class)| row[usize::from(class)])
                .sum();
            if short_circuit_at.is_some_and(|stop| diagonal >= stop) {
                return Ok(diagonal);
            }
            lower = lower.max(diagonal);
        }
        let mut upper = EmissionUpper::default();
        for row in rows.iter() {
            upper.include(row.iter().copied().max().unwrap());
        }
        if projected && upper.score <= lower {
            return Ok(lower);
        }
        let band = gap_band(
            n,
            m,
            upper,
            lower,
            self.policy.gap_open_cost,
            self.policy.gap_extend_cost,
        );
        if band == (0, 0) {
            return Ok(lower);
        }
        let width = classes.capacity();
        let bytes = rows.capacity() * size_of::<Row>() + width + RefinementScratch::bytes(width);
        if memory.accounted_bytes < bytes {
            memory.ensure(bytes)?;
            *affine = RefinementScratch::new(width);
        }
        Ok(affine_score(
            affine,
            rows,
            m,
            |r| usize::from(classes[r]),
            band,
            self.policy,
        ))
    }

    fn row(&self, likelihoods: [i64; 4], comparison: ComparisonPolicy) -> Row {
        let likelihoods = genomic_likelihoods(likelihoods, comparison);
        b"ACGTN".map(|base| {
            prepare_reference_base(base).score(
                likelihoods,
                comparison,
                self.policy.substitution_cost,
            )
        })
    }

    fn reference_bases(&self, span: CanonicalSpan) -> Result<Vec<u8>, MapperError> {
        Ok(self.reference.sequence_by_internal_id(
            span.contig,
            span.start,
            span.end - span.start,
        )?)
    }

    /// Reference classes of a span in ascending order. The scores are oriented
    /// instead of the bases, so nothing is complemented.
    #[cfg(test)]
    fn reference_classes(&self, span: CanonicalSpan) -> Result<Vec<u8>, MapperError> {
        let mut bases = self.reference_bases(span)?;
        for base in &mut bases {
            *base = prepare_reference_base(*base).score_class();
        }
        Ok(bases)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
    use crate::input::{FastqInput, InputReader};
    use crate::mapper::finalizer::left_align_exhaustively;
    use GenomicOrientation::{Forward, Reverse};
    use MethConversion::{C2T, G2A};

    const ALIGNED: usize = 0;
    const INSERTION: usize = 1;
    const DELETION: usize = 2;

    /// Cheap gaps, so that short alignments use them.
    const CHEAP_GAPS: WholeFragmentScorePolicy = WholeFragmentScorePolicy {
        substitution_cost: 4 << 32,
        gap_open_cost: 2 << 32,
        gap_extend_cost: 1 << 31,
        segment_open_cost: 1 << 31,
    };

    fn open_reference(contigs: &[&[u8]]) -> CanonicalReference {
        let temp = tempfile::tempdir().unwrap();
        let fasta = temp.path().join("reference.fa");
        let artifact = temp.path().join("reference");
        let text: String = contigs
            .iter()
            .enumerate()
            .map(|(i, s)| format!(">c{i}\n{}\n", std::str::from_utf8(s).unwrap()))
            .collect();
        std::fs::write(&fasta, text).unwrap();
        crate::reference::prepare_reference(&fasta, &artifact).unwrap();
        CanonicalReference::open(&artifact).unwrap()
    }

    /// Run `check` on a mapper of one or two reads with their qualities.
    fn with_mapper<T>(
        reference: &CanonicalReference,
        reads: &[(Vec<u8>, Vec<u8>)],
        policy: WholeFragmentScorePolicy,
        budget: &MemoryBudget,
        check: impl FnOnce(&mut Mapper<'_>) -> T,
    ) -> T {
        let temp = tempfile::tempdir().unwrap();
        let paths: Vec<_> = reads
            .iter()
            .enumerate()
            .map(|(i, (bases, quality))| {
                let path = temp.path().join(format!("r{i}.fq"));
                let record = [b"@r\n", bases.as_slice(), b"\n+\n", quality, b"\n"].concat();
                std::fs::write(&path, record).unwrap();
                path
            })
            .collect();
        let source = match paths.as_slice() {
            [r1] => FastqInput::single(r1),
            [r1, r2] => FastqInput::paired(r1, r2),
            _ => unreachable!(),
        };
        let batch = InputReader::new(vec![source], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([MateAdapter::None; 2]).interpret(raw);
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        let windows = CandidateWindows::empty(evidence, AnalysisMode::Meth);
        check(&mut Mapper::new(windows, evidence, reference, policy, 0, budget, 0).unwrap())
    }

    fn budget() -> MemoryBudget {
        MemoryBudget::new(64 << 20).unwrap()
    }

    /// Every alignment of a component as its score, its operations from the
    /// last to the first, and the coordinates of its atoms. Paths run along
    /// the ascending reference, or along the fragment if `along_fragment`.
    struct Paths<'a> {
        mapper: &'a Mapper<'a>,
        relation: &'a Relation,
        component: Component,
        along_fragment: bool,
        operations: Vec<usize>,
        coordinates: Vec<Option<u64>>,
        best: Option<(i64, Vec<usize>, Vec<Option<u64>>)>,
    }
    impl Paths<'_> {
        fn best(
            mapper: &Mapper<'_>,
            relation: &Relation,
            component: Component,
        ) -> (i64, Vec<usize>, Vec<Option<u64>>) {
            Self::best_along(mapper, relation, component, false)
        }

        fn best_along(
            mapper: &Mapper<'_>,
            relation: &Relation,
            component: Component,
            along_fragment: bool,
        ) -> (i64, Vec<usize>, Vec<Option<u64>>) {
            let mut paths = Paths {
                mapper,
                relation,
                component,
                along_fragment,
                operations: Vec::new(),
                coordinates: Vec::new(),
                best: None,
            };
            paths.visit(0, 0, 0);
            let (score, operations, mut coordinates) = paths.best.unwrap();
            if component.span.orientation == Reverse && !along_fragment {
                coordinates.reverse();
            }
            (score, operations, coordinates)
        }

        fn visit(&mut self, q: usize, r: usize, score: i64) {
            let c = self.component;
            let (n, m) = (c.end - c.first, span_length(&c));
            let previous = self.operations.last().copied();
            if (q, r) == (n, m) {
                if previous == Some(ALIGNED) {
                    let operations: Vec<_> = self.operations.iter().rev().copied().collect();
                    let better = self.best.as_ref().is_none_or(|(best, order, _)| {
                        score > *best || score == *best && operations < *order
                    });
                    if better {
                        self.best = Some((score, operations, self.coordinates.clone()));
                    }
                }
                return;
            }
            if q < n && r < m {
                let (atom, coordinate) = match (c.span.orientation, self.along_fragment) {
                    (Forward, _) => (c.first + q, c.span.start + r as u64),
                    (Reverse, false) => (c.end - 1 - q, c.span.start + r as u64),
                    (Reverse, true) => (c.first + q, c.span.end - 1 - r as u64),
                };
                let base = self
                    .mapper
                    .reference
                    .base_by_internal_id(c.span.contig, coordinate)
                    .unwrap();
                let likelihoods = self.mapper.profiles.genomic_likelihoods(
                    self.relation,
                    atom,
                    c.span.orientation,
                    c.comparison,
                );
                let emission = prepare_reference_base(base).score(
                    likelihoods,
                    c.comparison,
                    self.mapper.policy.substitution_cost,
                );
                self.operations.push(ALIGNED);
                self.coordinates.push(Some(coordinate));
                self.visit(q + 1, r + 1, score + emission);
                self.coordinates.pop();
                self.operations.pop();
            }
            if previous.is_none() {
                return;
            }
            let gap = |operation| {
                if previous == Some(operation) {
                    self.mapper.policy.gap_extend_cost as i64
                } else {
                    self.mapper.policy.gap_open_cost as i64
                }
            };
            let (insertion, deletion) = (gap(INSERTION), gap(DELETION));
            if q < n {
                self.operations.push(INSERTION);
                self.coordinates.push(None);
                self.visit(q + 1, r, score - insertion);
                self.coordinates.pop();
                self.operations.pop();
            }
            if r < m {
                self.operations.push(DELETION);
                self.visit(q, r + 1, score - deletion);
                self.operations.pop();
            }
        }
    }

    fn random(state: &mut u64, n: usize) -> usize {
        *state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (*state >> 33) as usize % n
    }

    /// The other state of a convertible base, as the sequencer reads it.
    fn other_state(base: u8, role: ReadRole, fragment_conversion: MethConversion) -> u8 {
        match (fragment_conversion, role) {
            (C2T, ReadRole::R1) | (G2A, ReadRole::R2) => match base {
                b'C' => b'T',
                b'T' => b'C',
                other => other,
            },
            (C2T, ReadRole::R2) | (G2A, ReadRole::R1) => match base {
                b'G' => b'A',
                b'A' => b'G',
                other => other,
            },
        }
    }

    #[test]
    fn coordinates_and_changed_scores_match_all_enumerated_paths() {
        let mut state = 71;
        let [mut inserted, mut deleted, mut compensated, mut mixed, mut lost, mut gained, mut shifted] =
            [0_usize; 7];
        let contig: Vec<u8> = (0..60)
            .map(|_| b"ACGT"[random(&mut state, 4)])
            .chain(*b"ACGNCGTACG")
            .collect();
        let reference = open_reference(&[&contig]);
        let budget = budget();
        for round in 0..240 {
            let bases = 4 + random(&mut state, 4);
            let start = random(&mut state, contig.len() - 7) as u64;
            let span = CanonicalSpan {
                contig: 0,
                start,
                end: start + bases as u64,
                orientation: [Forward, Reverse][round % 2],
            };
            let comparison = ComparisonPolicy::Meth([C2T, G2A][round / 2 % 2]);
            let fragment_conversion = [C2T, G2A][round / 4 % 2];
            // Half of the rounds use two mates that overlap by up to five
            // bases and often disagree.
            let lengths: &[usize] = if round / 8 % 2 == 0 { &[7] } else { &[6, 6] };
            let reads: Vec<(Vec<u8>, Vec<u8>)> = lengths
                .iter()
                .map(|&n| {
                    (0..n)
                        .map(|_| {
                            (
                                b"ACGT"[random(&mut state, 4)],
                                b"5?I"[random(&mut state, 3)],
                            )
                        })
                        .unzip()
                })
                .collect();
            let mut swapped = Vec::new();
            let mut changed = reads.clone();
            for (role, read) in ReadRole::ALL.into_iter().zip(&mut changed) {
                for (offset, base) in read.0.iter_mut().enumerate() {
                    if random(&mut state, 3) == 0 {
                        swapped.push(RawObservationId::new(role, offset));
                        *base = other_state(*base, role, fragment_conversion);
                    }
                }
            }
            let key = if lengths.len() == 1 {
                RelationKey::SingleEnd
            } else {
                RelationKey::Overlap {
                    raw_fragment_length: 7,
                }
            };
            let mut component = Component {
                first: round / 16 % 2,
                end: 7 - round / 32 % 2,
                span,
                comparison,
                score: 0,
            };
            let expected = with_mapper(&reference, &changed, CHEAP_GAPS, &budget, |mapper| {
                Paths::best(mapper, &mapper.profiles.relation(key), component).0
            });
            with_mapper(&reference, &reads, CHEAP_GAPS, &budget, |mapper| {
                let relation = mapper.profiles.relation(key);
                let (score, operations, coordinates) = Paths::best(mapper, &relation, component);
                component.score = score;
                let actual = mapper
                    .aligned_coordinates(
                        &relation,
                        &component,
                        0,
                        &mut FinalizerScratch::new(),
                        &mut SelectedPaths::default(),
                    )
                    .unwrap();
                let displayed = left_aligned(mapper, &relation, &component, &coordinates);
                shifted += usize::from(displayed != coordinates);
                assert_eq!(actual, displayed, "{round}");
                let mut mask = vec![false; mapper.profiles.len()];
                for &raw in &swapped {
                    mask[mapper.profiles.observation_index(raw)] = true;
                }
                let upper = mapper.gain_bound(&relation, &component, &mask, fragment_conversion);
                assert!(expected - score <= upper, "round {round}");
                assert_eq!(
                    mapper
                        .rescore_component(
                            &relation,
                            &component,
                            &mask,
                            fragment_conversion,
                            &mut StateScratch::new(mapper, 7, 7).unwrap()
                        )
                        .unwrap(),
                    expected,
                    "{round}"
                );
                let has = |operation| operations.contains(&operation);
                inserted += usize::from(has(INSERTION) && !has(DELETION));
                deleted += usize::from(has(DELETION) && !has(INSERTION));
                compensated +=
                    usize::from(has(INSERTION) && has(DELETION) && actual.len() == bases);
                mixed += (component.first..component.end)
                    .filter(|&q| {
                        let raw: Vec<_> = mapper
                            .profiles
                            .atom(&relation, q)
                            .observations()
                            .map(|raw| swapped.contains(&raw))
                            .collect();
                        raw.len() == 2 && raw[0] != raw[1]
                    })
                    .count();
                gained += usize::from(expected > score);
                lost += usize::from(expected < score);
            });
        }
        let seen = [inserted, deleted, compensated, mixed, lost, gained, shifted];
        assert!(seen.iter().all(|&n| n >= 5), "{seen:?}");
        assert_eq!(budget.snapshot().current_bytes, 0);
    }

    /// The displayed path for the optimal one of a component. Both give the
    /// coordinates in fragment order.
    fn left_aligned(
        mapper: &Mapper<'_>,
        relation: &Relation,
        c: &Component,
        optimal: &[Option<u64>],
    ) -> Vec<Option<u64>> {
        let along_reference = |path: &[Option<u64>]| {
            let mut path = path.to_vec();
            if c.span.orientation == Reverse {
                path.reverse();
            }
            path
        };
        let classes = mapper.reference_classes(c.span).unwrap();
        let rows: Vec<_> = atoms_along_reference(c)
            .map(|q| {
                let read = mapper.profiles.likelihood(relation, q, c.span.orientation);
                mapper.row(read, c.comparison)
            })
            .collect();
        let score = |path: &[Option<u64>]| {
            rows.iter()
                .zip(path)
                .filter_map(|(row, p)| {
                    Some(row[usize::from(classes[((*p)? - c.span.start) as usize])])
                })
                .sum()
        };
        let (displayed, _) = left_align_exhaustively(&along_reference(optimal), score);
        along_reference(&displayed)
    }

    /// Force state scoring with a competitor. Compare the complete record
    /// with an independent reconstruction from raw observations.
    fn check_shared_paths(
        mapper: &mut Mapper<'_>,
        relation: &Relation,
        components: &[Component],
        gapped: usize,
    ) -> crate::fragment_record::FragmentRecord {
        use crate::mapper::finalizer::finalize_fragment;
        let budget = mapper.memory.budget.clone();
        let before = budget.snapshot().current_bytes;
        let score = components.iter().map(|c| c.score).sum::<i64>();
        let competitor = ungapped(mapper, relation, 0, 0..2, 0);
        let mut scratch = FinalizerScratch::new();
        let mut capture = |reuse: bool| {
            let found = Witnesses {
                ranked: vec![
                    Ranked {
                        score,
                        relation: relation.identity,
                        components: components.to_vec(),
                    },
                    Ranked {
                        score: score - (32 << 32),
                        relation: relation.identity,
                        components: vec![competitor],
                    },
                ],
                overflow: Overflow::default(),
                search_limited: false,
                unsolved: Unsolved::default(),
                _memory: mapper.scratch_account(),
            };
            scratch.banded_fills = 0;
            scratch.tracebacks = 0;
            let mut result = mapper.conclude(found, &mut scratch).unwrap();
            assert_eq!(scratch.banded_fills, gapped);
            assert_eq!(scratch.tracebacks, gapped);
            if !reuse {
                let held = budget.snapshot().current_bytes;
                result.paths = SelectedPaths::default();
                assert!(budget.snapshot().current_bytes < held);
            }
            scratch.admit_for(&result, &budget, 0).unwrap();
            let record = finalize_fragment(
                mapper.profiles.evidence,
                result,
                mapper.reference,
                mapper.policy,
                &mut scratch,
            )
            .unwrap()
            .into_record();
            let expected = if reuse { gapped } else { 2 * gapped };
            assert_eq!(scratch.banded_fills, expected);
            assert_eq!(scratch.tracebacks, expected);
            scratch.retain_capacity_credit().unwrap();
            assert_eq!(
                budget.snapshot().current_bytes,
                before + scratch.capacity_bytes()
            );
            record
        };
        let actual = capture(true);
        assert_eq!(actual, capture(false));
        actual
    }

    #[test]
    fn gapped_pieces_share_one_traceback_each_across_clips_and_an_ungapped_piece() {
        let reference = open_reference(&[b"TACCGAN", b"AGTT", b"TACGGAT"]);
        let read = b"TACGATNAGTTNATCGTR".to_vec();
        let reads = [(read.clone(), vec![b'I'; read.len()])];
        with_mapper(&reference, &reads, CHEAP_GAPS, &budget(), |mapper| {
            let relation = mapper.profiles.relation(RelationKey::SingleEnd);
            let mut left = ungapped(mapper, &relation, 0, 0..6, 0);
            left.span.end = 7;
            left.score = Paths::best(mapper, &relation, left).0;
            let middle = ungapped(mapper, &relation, 1, 7..11, 0);
            let mut right = ungapped(mapper, &relation, 2, 12..18, 0);
            right.span.end = 7;
            right.span.orientation = Reverse;
            right.comparison = ComparisonPolicy::Meth(G2A);
            right.score = Paths::best(mapper, &relation, right).0;
            let record = check_shared_paths(mapper, &relation, &[left, middle, right], 2);
            assert_eq!(record.sources.len(), 3);
        });
    }

    /// The coordinate of each atom of one component, in fragment order, as the
    /// finalizer displays it.
    fn finalized_coordinates(
        mapper: &mut Mapper<'_>,
        relation: &Relation,
        component: Component,
    ) -> Vec<Option<u64>> {
        let record = check_shared_paths(mapper, relation, &[component], 1);
        let mut finalized: Vec<_> = (record.sources[0].columns().into_iter())
            .filter(|(raw, _)| *raw != [None; 2])
            .collect();
        if component.span.orientation == Reverse {
            finalized.reverse();
        }
        let raws: Vec<_> = (component.first..component.end)
            .map(|q| {
                let atom = mapper.profiles.atom(relation, q);
                ReadRole::ALL.map(|role| {
                    (atom.observations().find(|raw| raw.mate() == role))
                        .map(|raw| raw.raw_offset() as u64)
                })
            })
            .collect();
        let (shown, coordinates): (Vec<_>, Vec<_>) = finalized.into_iter().unzip();
        assert_eq!(shown, raws);
        coordinates
    }

    /// CpGs are looked up on the path of `aligned_coordinates` and withheld on
    /// the path of the finalizer, so both must move an insertion alike.
    #[test]
    fn an_insertion_is_left_aligned_like_the_finalizer_on_both_strands() {
        let reference = open_reference(&[b"TACGCGCGAT"]);
        for comparison in [C2T, G2A].map(ComparisonPolicy::Meth) {
            for orientation in [Forward, Reverse] {
                // One CG too many. Its two poorest bases are the cheapest to
                // insert, but the evidence for that place is negligible.
                let mut read = b"TACGCGCGCGAT".to_vec();
                let mut quality = b"??????::????".to_vec();
                if orientation == Reverse {
                    read = b"ATCGCGCGCGTA".to_vec();
                    quality.reverse();
                }
                let reads = [(read, quality)];
                with_mapper(&reference, &reads, CHEAP_GAPS, &budget(), |mapper| {
                    let relation = mapper.profiles.relation(RelationKey::SingleEnd);
                    let mut component = Component {
                        first: 0,
                        end: 12,
                        span: CanonicalSpan {
                            contig: 0,
                            start: 0,
                            end: 10,
                            orientation,
                        },
                        comparison,
                        score: 0,
                    };
                    let (score, _, optimal) = Paths::best(mapper, &relation, component);
                    component.score = score;
                    let coordinates = mapper
                        .aligned_coordinates(
                            &relation,
                            &component,
                            0,
                            &mut FinalizerScratch::new(),
                            &mut SelectedPaths::default(),
                        )
                        .unwrap();
                    let mut expected: Vec<_> = [Some(0), Some(1), None, None]
                        .into_iter()
                        .chain((2..10).map(Some))
                        .collect();
                    if orientation == Reverse {
                        expected.reverse();
                    }
                    assert_ne!(optimal, expected);
                    assert_eq!(coordinates, expected, "{comparison:?} {orientation:?}");
                    assert_eq!(
                        finalized_coordinates(mapper, &relation, component),
                        expected,
                        "{comparison:?} {orientation:?}"
                    );
                });
            }
        }
    }

    /// Both must also break ties alike.
    #[test]
    fn reverse_strand_tied_deletion_matches_finalizer_representative_path() {
        // The molecule lacks one of the two equal bases. Only one of them
        // belongs to the CpG.
        for (contig, comparison, cpg) in [
            (b"TACCGAT", ComparisonPolicy::Meth(C2T), 3),
            (b"TACGGAT", ComparisonPolicy::Meth(G2A), 3),
        ] {
            let reference = open_reference(&[contig]);
            for orientation in [Forward, Reverse] {
                let read = match orientation {
                    Forward => b"TACGAT".to_vec(),
                    Reverse => b"ATCGTA".to_vec(),
                };
                let reads = [(read, vec![b'I'; 6])];
                with_mapper(&reference, &reads, CHEAP_GAPS, &budget(), |mapper| {
                    let relation = mapper.profiles.relation(RelationKey::SingleEnd);
                    let mut component = Component {
                        first: 0,
                        end: 6,
                        span: CanonicalSpan {
                            contig: 0,
                            start: 0,
                            end: 7,
                            orientation,
                        },
                        comparison,
                        score: 0,
                    };
                    let (score, operations, expected) = Paths::best(mapper, &relation, component);
                    assert_eq!(operations.iter().filter(|&&o| o == DELETION).count(), 1);
                    let (tied, _, along_fragment) =
                        Paths::best_along(mapper, &relation, component, true);
                    assert_eq!(tied, score);
                    if orientation == Reverse {
                        // The other direction puts the gap on the other base.
                        assert_ne!(along_fragment, expected);
                        assert_ne!(
                            along_fragment.contains(&Some(cpg)),
                            expected.contains(&Some(cpg))
                        );
                    }
                    component.score = score;
                    let coordinates = mapper
                        .aligned_coordinates(
                            &relation,
                            &component,
                            0,
                            &mut FinalizerScratch::new(),
                            &mut SelectedPaths::default(),
                        )
                        .unwrap();
                    assert_eq!(coordinates, expected, "{comparison:?} {orientation:?}");
                    let finalized = finalized_coordinates(mapper, &relation, component);
                    assert_eq!(coordinates, finalized, "{comparison:?} {orientation:?}");
                });
            }
        }
    }

    #[test]
    fn a_gapped_path_releases_its_credit_on_success_and_contention() {
        let mut state = 78;
        let contig: Vec<u8> = (0..300).map(|_| b"ACGT"[random(&mut state, 4)]).collect();
        let reference = open_reference(&[&contig]);
        // A deletion of 5 bases and an insertion of 3.
        let read = [
            &contig[40..100],
            &contig[105..160],
            b"GAT",
            &contig[160..240],
        ]
        .concat();
        let reads = [(read.clone(), vec![b'I'; read.len()])];
        let (n, m) = (read.len(), 200);
        let policy =
            crate::mapper::policy::ProductionMappingPolicy::for_reference(AnalysisMode::Meth, 300)
                .score;
        let budget = budget();
        with_mapper(&reference, &reads, policy, &budget, |mapper| {
            let relation = mapper.profiles.relation(RelationKey::SingleEnd);
            let mut component = Component {
                first: 0,
                end: n,
                span: CanonicalSpan {
                    contig: 0,
                    start: 40,
                    end: 240,
                    orientation: Forward,
                },
                comparison: ComparisonPolicy::Meth(C2T),
                score: 0,
            };
            let rows: Vec<_> = (0..n)
                .map(|q| {
                    mapper.row(
                        mapper.profiles.likelihood(&relation, q, Forward),
                        component.comparison,
                    )
                })
                .collect();
            let classes = mapper.reference_classes(component.span).unwrap();
            component.score = affine_score(
                &mut RefinementScratch::new(m),
                &rows,
                m,
                |r| usize::from(classes[r]),
                (n, m),
                policy,
            );
            let coordinates = || {
                mapper.aligned_coordinates(
                    &relation,
                    &component,
                    0,
                    &mut FinalizerScratch::new(),
                    &mut SelectedPaths::default(),
                )
            };
            let before = budget.snapshot();
            let resident = coordinates().unwrap();
            assert_eq!(resident[0], Some(40));
            assert_eq!(resident[n - 1], Some(239));
            assert_eq!(resident.iter().filter(|c| c.is_none()).count(), 3);
            assert_eq!(resident[80], Some(125));

            let after = budget.snapshot();
            assert_eq!(after.current_bytes, before.current_bytes);
            assert!(after.peak_bytes > before.peak_bytes);
            // Leave room for everything but the table.
            let needed = after.peak_bytes - before.current_bytes;
            let held = budget
                .reserve(before.limit_bytes - before.current_bytes - needed + 1)
                .unwrap();
            let filled = budget.snapshot().current_bytes;
            assert!(matches!(
                coordinates(),
                Err(MapperError::Memory(MemoryError::MemoryUnavailable { .. }))
            ));
            assert_eq!(budget.snapshot().current_bytes, filled);
            drop(held);
        });
    }

    #[test]
    fn a_source_without_gaps_needs_no_table_for_the_same_coordinates() {
        let mut state = 80;
        let contig: Vec<u8> = (0..80).map(|_| b"ACGT"[random(&mut state, 4)]).collect();
        let reference = open_reference(&[&contig]);
        let forward = contig[20..60].to_vec();
        let reverse = forward
            .iter()
            .rev()
            .map(|base| match base {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect();
        let budget = budget();
        for (orientation, read) in [(Forward, forward), (Reverse, reverse)] {
            let reads = [(read, vec![b'I'; 40])];
            with_mapper(&reference, &reads, CHEAP_GAPS, &budget, |mapper| {
                let relation = mapper.profiles.relation(RelationKey::SingleEnd);
                let comparison = ComparisonPolicy::Meth(C2T);
                let span = CanonicalSpan {
                    contig: 0,
                    start: 20,
                    end: 60,
                    orientation,
                };
                let mut component = Component {
                    first: 0,
                    end: 40,
                    span,
                    comparison,
                    score: 0,
                };
                let bases = mapper.reference_bases(span).unwrap();
                let atoms: Vec<_> = atoms_along_reference(&component)
                    .map(|q| {
                        let likelihoods = mapper.profiles.genomic_likelihoods(
                            &relation,
                            q,
                            orientation,
                            comparison,
                        );
                        (mapper.profiles.atom(&relation, q), likelihoods)
                    })
                    .collect();
                component.score = atoms
                    .iter()
                    .zip(&bases)
                    .map(|(&(_, likelihoods), &base)| {
                        prepare_reference_base(base).score(
                            likelihoods,
                            comparison,
                            CHEAP_GAPS.substitution_cost,
                        )
                    })
                    .sum();
                let before = budget.snapshot();
                let held = budget
                    .reserve(before.limit_bytes - before.current_bytes)
                    .unwrap();
                let actual = mapper
                    .aligned_coordinates(
                        &relation,
                        &component,
                        0,
                        &mut FinalizerScratch::new(),
                        &mut SelectedPaths::default(),
                    )
                    .unwrap();
                drop(held);
                let mut expected: Vec<_> = (span.start..span.end).map(Some).collect();
                if orientation == Reverse {
                    expected.reverse();
                }
                assert_eq!(actual, expected, "{orientation:?}");
                assert_eq!(
                    actual[0],
                    Some(if orientation == Forward { 20 } else { 59 })
                );
            });
        }
    }

    /// Two copies that differ by TpG for the CpG at 20.
    fn copies() -> (Vec<u8>, Vec<u8>) {
        let original = b"ATTGATAGTTAGGATTATGACGATAGTTTAGATGGATTAGTATAGGTTAA".to_vec();
        let mut copy = original.clone();
        copy[20] = b'T';
        (original, copy)
    }

    fn ungapped(
        mapper: &Mapper<'_>,
        relation: &Relation,
        contig: u64,
        atoms: std::ops::Range<usize>,
        start: u64,
    ) -> Component {
        let mut c = Component {
            first: atoms.start,
            end: atoms.end,
            span: CanonicalSpan {
                contig,
                start,
                end: start + atoms.len() as u64,
                orientation: Forward,
            },
            comparison: ComparisonPolicy::Meth(C2T),
            score: 0,
        };
        c.score = Paths::diagonal(mapper, relation, &c);
        c
    }
    impl Paths<'_> {
        fn diagonal(mapper: &Mapper<'_>, relation: &Relation, c: &Component) -> i64 {
            (c.first..c.end)
                .zip(mapper.reference_classes(c.span).unwrap())
                .map(|(q, class)| {
                    let read = mapper.profiles.likelihood(relation, q, Forward);
                    mapper.row(read, c.comparison)[usize::from(class)]
                })
                .sum()
        }
    }

    /// Judge the first group of the selected components against a competitor
    /// that trails by the smallest possible margin.
    fn is_dependent(
        mapper: &Mapper<'_>,
        relation: &Relation,
        selected: Vec<Component>,
        group: std::ops::Range<usize>,
        competitor: Vec<Component>,
        margin: i64,
    ) -> bool {
        let ranked = |score, components| Ranked {
            score,
            relation: relation.identity,
            components,
        };
        let mut result = MappingResult::unmapped(false);
        mapper
            .state_dependent(
                &[ranked(0, selected), ranked(-margin, competitor)],
                relation,
                std::slice::from_ref(&group),
                Overflow::default(),
                &mut FinalizerScratch::new(),
                &mut result,
            )
            .unwrap();
        result.state_dependent[0]
    }

    #[test]
    fn discordant_mates_change_only_the_retained_observation() {
        for (conversion, reference, r1, r2) in
            [(C2T, b"CC", b"CT", b"GA"), (G2A, b"GG", b"GA", b"CT")]
        {
            let reference = open_reference(&[reference]);
            let reads = [r1, r2].map(|s| (s.to_vec(), vec![b'I'; 2]));
            with_mapper(&reference, &reads, CHEAP_GAPS, &budget(), |mapper| {
                let relation = mapper.profiles.relation(RelationKey::Overlap {
                    raw_fragment_length: 2,
                });
                assert!(mapper.profiles.conflicting_states(&relation));
                let mut source = ungapped(mapper, &relation, 0, 0..2, 0);
                source.comparison = ComparisonPolicy::Meth(conversion);
                source.score = Paths::diagonal(mapper, &relation, &source);
                let mask = mapper
                    .retained_cytosines(
                        &relation,
                        &[source],
                        conversion,
                        &mut mapper.scratch_account(),
                        0,
                        &mut FinalizerScratch::new(),
                        &mut SelectedPaths::default(),
                    )
                    .unwrap();
                assert_eq!(mask, [true, false, true, false]);
                for q in 0..2 {
                    let [a, c, g, t] = mapper
                        .profiles
                        .likelihood_swapping(&relation, q, Forward, conversion, &mask);
                    assert!(if conversion == C2T { t > c } else { a > g });
                }
            });
        }
    }

    #[test]
    fn a_read_c_at_reference_t_is_not_flipped_between_a_and_g_paralogs() {
        let (read, original) = copies();
        let mut other = original.clone();
        assert_eq!(original[19], b'A');
        other[19] = b'G';
        assert_eq!((read[20], original[20]), (b'C', b'T'));
        let reference = open_reference(&[&original, &other]);
        let policy =
            crate::mapper::policy::ProductionMappingPolicy::for_reference(AnalysisMode::Meth, 100)
                .score;
        let quality = vec![b'I'; read.len()];
        with_mapper(
            &reference,
            &[(read, quality)],
            policy,
            &budget(),
            |mapper| {
                let relation = mapper.profiles.relation(RelationKey::SingleEnd);
                let [winner, copy] =
                    [0, 1].map(|id| ungapped(mapper, &relation, id, 0..relation.length, 0));
                let mask = mapper
                    .retained_cytosines(
                        &relation,
                        &[winner],
                        C2T,
                        &mut mapper.scratch_account(),
                        0,
                        &mut FinalizerScratch::new(),
                        &mut SelectedPaths::default(),
                    )
                    .unwrap();
                assert!(!mask.contains(&true));
                let margin = winner.score - copy.score;
                assert!(sufficient(margin_phred(winner.score, copy.score), false));
                assert!(!is_dependent(
                    mapper,
                    &relation,
                    vec![winner],
                    0..1,
                    vec![copy],
                    margin
                ));
            },
        );
    }

    #[test]
    fn a_new_tie_keeps_only_the_shared_mate_unless_the_limited_source_is_partial() {
        let left = b"ACGATATTAGTAGTTAGAAT";
        let right = b"TATTACAGGTAGTTATAATG";
        let mut copy = *right;
        copy[5] = b'T';
        let reference = open_reference(&[&[left.as_slice(), right, &copy].concat()]);
        let r2 = right
            .iter()
            .rev()
            .map(|base| match base {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect();
        let reads = [(left.to_vec(), vec![b'I'; 20]), (r2, vec![b'I'; 20])];
        let policy =
            crate::mapper::policy::ProductionMappingPolicy::for_reference(AnalysisMode::Meth, 100)
                .score;
        with_mapper(&reference, &reads, policy, &budget(), |mapper| {
            let relation = mapper.profiles.relation(RelationKey::Separated);
            let check = |trim: usize, limited, overflow| {
                let first = ungapped(mapper, &relation, 0, trim..20, trim as u64);
                let candidates = [20, 40].map(|start| {
                    let second = ungapped(mapper, &relation, 0, 20..40 - trim, start);
                    Ranked {
                        score: first.score + second.score,
                        relation: relation.identity,
                        components: vec![first, second],
                    }
                });
                let mut result = MappingResult::unmapped(limited);
                mapper
                    .state_dependent(
                        &candidates,
                        &relation,
                        std::slice::from_ref(&(0..2)),
                        overflow,
                        &mut FinalizerScratch::new(),
                        &mut result,
                    )
                    .unwrap();
                assert_eq!(result.state_dependent, [true]);
                result.state_shared
            };
            let full = check(0, true, Overflow::default());
            assert_eq!(full[0].len(), 1);
            assert_eq!(full[0][0], 0..20);
            assert_eq!(check(1, false, Overflow::default())[0][0], 1..20);
            assert!(check(1, true, Overflow::default()).is_empty());
            assert!(check(
                0,
                false,
                Overflow {
                    coarse_all: true,
                    ..Overflow::default()
                }
            )
            .is_empty());
        });
    }

    #[test]
    fn the_same_locus_with_other_ends_gains_nothing() {
        let (original, copy) = copies();
        let reference = open_reference(&[&original, &copy]);
        // The CpG at 20 is the only one, and methylated.
        let read = original[5..45].to_vec();
        let budget = budget();
        let policy =
            crate::mapper::policy::ProductionMappingPolicy::for_reference(AnalysisMode::Meth, 100)
                .score;
        with_mapper(
            &reference,
            &[(read, vec![b'I'; 40])],
            policy,
            &budget,
            |mapper| {
                let relation = mapper.profiles.relation(RelationKey::SingleEnd);
                let at = |contig, atoms: std::ops::Range<usize>| {
                    let start = 5 + atoms.start as u64;
                    ungapped(mapper, &relation, contig, atoms, start)
                };
                let source = at(0, 0..40);
                let mut methylated = vec![false; 40];
                methylated[15] = true;
                assert_eq!(
                    mapper
                        .retained_cytosines(
                            &relation,
                            &[source],
                            C2T,
                            &mut mapper.scratch_account(),
                            0,
                            &mut FinalizerScratch::new(),
                            &mut SelectedPaths::default()
                        )
                        .unwrap(),
                    methylated
                );
                let gain = |c: &Component| {
                    mapper
                        .rescore_component(
                            &relation,
                            c,
                            &methylated,
                            C2T,
                            &mut StateScratch::new(mapper, 40, 40).unwrap(),
                        )
                        .unwrap()
                        - c.score
                };
                assert_eq!(gain(&source), 0);
                // Clipped at either end, up to the CpG and past it.
                for atoms in [1..40, 0..39, 1..39, 15..40, 16..40, 0..16, 0..15] {
                    let same = at(0, atoms.clone());
                    assert_eq!(gain(&same), 0, "{atoms:?}");
                    assert!(
                        !is_dependent(mapper, &relation, vec![source], 0..1, vec![same], 1),
                        "{atoms:?}"
                    );
                }
                // The other copy gains the substitution, and can then win.
                let other = at(1, 0..40);
                let substitution = source.score - other.score;
                assert!(substitution > 0);
                assert_eq!(gain(&other), substitution);
                let judge = |competitor| {
                    is_dependent(
                        mapper,
                        &relation,
                        vec![source],
                        0..1,
                        competitor,
                        substitution,
                    )
                };
                assert!(judge(vec![other]));
                // An independent difference can leave a sufficient margin
                // after the retained base loses all distinguishing power.
                assert!(!is_dependent(
                    mapper,
                    &relation,
                    vec![source],
                    0..1,
                    vec![other],
                    substitution + (5 << 32)
                ));
                assert!(!judge(vec![at(1, 16..40)]));
                // A preserved source next to another arm that changed.
                let (left, right) = (at(0, 0..25), at(0, 25..40));
                let moved = at(1, 25..40);
                for competitor in [vec![left, moved], vec![left]] {
                    assert!(!is_dependent(
                        mapper,
                        &relation,
                        vec![left, right],
                        0..1,
                        competitor,
                        1
                    ));
                }
                assert!(is_dependent(
                    mapper,
                    &relation,
                    vec![left, right],
                    0..1,
                    vec![at(1, 0..25), right],
                    substitution
                ));
            },
        );
    }

    #[test]
    fn a_source_that_gains_itself_cancels_where_it_is_preserved() {
        let mut state = 79;
        let budget = budget();
        let mut seen = 0;
        for _ in 0..60 {
            let mut contig: Vec<u8> = (0..14).map(|_| b"ACGT"[random(&mut state, 4)]).collect();
            contig[3..5].copy_from_slice(b"CG");
            let reference = open_reference(&[&contig]);
            let mut read: Vec<u8> = (0..9).map(|_| b"ACGT"[random(&mut state, 4)]).collect();
            read[3] = b'C';
            let quality = vec![b'I'; read.len()];
            with_mapper(
                &reference,
                &[(read, quality)],
                CHEAP_GAPS,
                &budget,
                |mapper| {
                    let relation = mapper.profiles.relation(RelationKey::SingleEnd);
                    let mut source = ungapped(mapper, &relation, 0, 0..6, 0);
                    source.score = Paths::best(mapper, &relation, source).0;
                    let mut memory = mapper.scratch_account();
                    let methylated = mapper
                        .retained_cytosines(
                            &relation,
                            &[source],
                            C2T,
                            &mut memory,
                            0,
                            &mut FinalizerScratch::new(),
                            &mut SelectedPaths::default(),
                        )
                        .unwrap();
                    let gain = mapper
                        .rescore_component(
                            &relation,
                            &source,
                            &methylated,
                            C2T,
                            &mut StateScratch::new(mapper, 6, 6).unwrap(),
                        )
                        .unwrap()
                        - source.score;
                    if gain == 0 {
                        return;
                    }
                    assert!(gain > 0);
                    seen += 1;
                    let arm = ungapped(mapper, &relation, 0, 6..9, 8);
                    assert!(!is_dependent(
                        mapper,
                        &relation,
                        vec![source],
                        0..1,
                        vec![source, arm],
                        1
                    ));
                },
            );
        }
        assert!(seen >= 3, "{seen}");
    }
}
