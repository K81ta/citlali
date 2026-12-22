//! Confidence that depends on the methylation state of the read.
use super::confidence::same_component_assignment;
use super::*;
use crate::mapper::align::{MethConversion, UNREACHABLE};
use crate::mapper::alignment_semantics::{
    gap_band, genomic_likelihoods, prepare_reference_base, EmissionUpper,
};
use crate::mapper::evidence::RawObservationId;
use crate::mapper::mapq::{margin_phred, SearchDiagnostics};
use crate::runtime::temp_arena::TempArray;

/// Scores of one atom against A, C, G, T and an unresolved reference base.
type Row = [i64; 5];

/// Best scores of the paths that end in a match, an insertion or a deletion.
type Cell = [i64; 3];
const ALIGNED: usize = 0;
const INSERTION: usize = 1;
const DELETION: usize = 2;
const UNREACHED: Cell = [UNREACHABLE; 3];

/// The cells that an optimal affine path between two spans can visit.
struct Band {
    insertions: usize,
    deletions: usize,
    atoms: usize,
    bases: usize,
}
impl Band {
    fn start(&self, q: usize) -> usize {
        q.saturating_sub(self.insertions)
    }
    fn range(&self, q: usize) -> std::ops::RangeInclusive<usize> {
        self.start(q)..=(q + self.deletions).min(self.bases)
    }
    fn stride(&self) -> usize {
        (self.insertions + self.deletions + 1).min(self.bases + 1)
    }
    fn is_diagonal(&self) -> bool {
        (self.insertions, self.deletions) == (0, 0)
    }
}

/// The best predecessor of a cell and its position in `prior`. Ties follow
/// the representative path of the finalizer: match, insertion, deletion.
fn best_parent(prior: Cell, costs: Cell) -> (i64, u8) {
    let mut best = (UNREACHABLE, 0);
    for (parent, (score, cost)) in prior.into_iter().zip(costs).enumerate() {
        if score != UNREACHABLE && score - cost > best.0 {
            best = (score - cost, parent as u8);
        }
    }
    best
}

fn reference_coordinate(span: CanonicalSpan, offset: usize) -> u64 {
    match span.orientation {
        GenomicOrientation::Forward => span.start + offset as u64,
        GenomicOrientation::Reverse => span.end - 1 - offset as u64,
    }
}

fn span_length(c: &Component) -> usize {
    (c.span.end - c.span.start) as usize
}

/// Atoms of a component in ascending reference order. The finalizer aligns in
/// this order too, so tied gaps fall on the same bases on either strand.
fn atoms_along_reference(c: &Component) -> impl Iterator<Item = usize> + '_ {
    (0..c.end - c.first).map(|k| match c.span.orientation {
        GenomicOrientation::Forward => c.first + k,
        GenomicOrientation::Reverse => c.end - 1 - k,
    })
}

fn upper(rows: impl Iterator<Item = Row>) -> EmissionUpper {
    let mut upper = EmissionUpper::default();
    for row in rows {
        upper.include(row.into_iter().max().unwrap());
    }
    upper
}

impl Mapper<'_> {
    /// Tell for each source whether it would lose its confidence if its CpGs
    /// had been read as unmethylated. Where another copy has TpG, a retained
    /// C excludes that copy but T matches both. Only methylated molecules
    /// would then be counted, so the source cannot inform a methylation level.
    ///
    /// Every retained competitor is rescored, also one that overlaps the
    /// source: in a tandem repeat it puts the same read base elsewhere.
    pub(super) fn state_dependent(
        &self,
        candidates: &[Ranked],
        relation: &Relation,
        groups: &[std::ops::Range<usize>],
        search: SearchDiagnostics,
    ) -> Result<Vec<bool>, MapperError> {
        let (selected, competitors) = candidates.split_first().expect("a selected placement");
        let mut dependent = vec![false; groups.len()];
        if competitors.is_empty() {
            return Ok(dependent);
        }
        for (group, dependent) in groups.iter().zip(&mut dependent) {
            let source = &selected.components[group.clone()];
            let ComparisonPolicy::Meth(conversion) = source[0].comparison else {
                continue;
            };
            let mut memory = self.scratch_account();
            let methylated = self.methylated_cpgs(relation, source, conversion, &mut memory)?;
            if methylated.is_empty() {
                continue;
            }
            // Both strands of a fragment see the same change of its bases.
            let conversion = match (source[0].span.orientation, conversion) {
                (GenomicOrientation::Forward, same) => same,
                (GenomicOrientation::Reverse, MethConversion::C2T) => MethConversion::G2A,
                (GenomicOrientation::Reverse, MethConversion::G2A) => MethConversion::C2T,
            };
            let delta = |relation: &Relation, c: &Component| -> Result<i64, MapperError> {
                Ok(self.rescore_component(relation, c, &methylated, conversion)? - c.score)
            };
            let mut source_deltas = Vec::with_capacity(source.len());
            for s in source {
                source_deltas.push(delta(relation, s)?);
            }
            let source_gain: i64 = source_deltas.iter().sum();
            for competitor in competitors {
                let other = self.profiles.relation(competitor.relation);
                let mut gain = 0;
                for c in &competitor.components {
                    let preserved = source.iter().position(|s| {
                        same_component_assignment(&self.profiles, relation, s, &other, c)
                    });
                    gain += match preserved {
                        Some(i) => source_deltas[i],
                        None => delta(&other, c)?,
                    };
                }
                if gain > source_gain
                    && !search.sufficient(margin_phred(
                        selected.score + source_gain,
                        competitor.score + gain,
                    ))
                {
                    *dependent = true;
                    break;
                }
            }
        }
        Ok(dependent)
    }

    fn scratch_account(&self) -> MemoryAccount {
        MemoryAccount::new(&self.memory.budget, self.memory.progress_reserve_bytes)
    }

    /// Observations of the CpGs of a source that were read as methylated,
    /// in order. `memory` keeps the credit of the result.
    fn methylated_cpgs(
        &self,
        relation: &Relation,
        source: &[Component],
        conversion: MethConversion,
        memory: &mut MemoryAccount,
    ) -> Result<Vec<RawObservationId>, MapperError> {
        let atoms: usize = source.iter().map(|s| s.end - s.first).sum();
        let longest = source.iter().map(|s| s.end - s.first).max().unwrap_or(0);
        // Up to two mate observations per atom, and one score change per
        // component for the caller.
        memory.ensure(
            2 * atoms * size_of::<RawObservationId>()
                + longest * size_of::<Option<u64>>()
                + source.len() * size_of::<i64>(),
        )?;
        let mut observations = Vec::with_capacity(2 * atoms);
        let mut coordinates = Vec::with_capacity(longest);
        for s in source {
            self.aligned_coordinates(relation, s, &mut coordinates)?;
            for (q, coordinate) in (s.first..s.end).zip(&coordinates) {
                let Some(coordinate) = *coordinate else {
                    continue;
                };
                let [a, cytosine, g, t] = self.profiles.likelihood(relation, q, s.span.orientation);
                let retained = match conversion {
                    MethConversion::C2T => cytosine > t,
                    MethConversion::G2A => g > a,
                };
                if retained && is_cpg(self.reference, s.span.contig, coordinate, conversion)? {
                    observations.extend(self.profiles.atom(relation, q).observations());
                }
            }
        }
        observations.sort_unstable();
        observations.dedup();
        Ok(observations)
    }

    /// The reference coordinate of each atom of a component on its
    /// representative optimal path, or `None` for an inserted atom.
    fn aligned_coordinates(
        &self,
        relation: &Relation,
        s: &Component,
        out: &mut Vec<Option<u64>>,
    ) -> Result<(), MapperError> {
        let row = |q| {
            self.row(
                self.profiles.likelihood(relation, q, s.span.orientation),
                s.comparison,
            )
        };
        let n = s.end - s.first;
        out.clear();
        let band = self.band(s, upper((s.first..s.end).map(row)), s.score);
        if band.is_diagonal() {
            out.extend((0..n).map(|i| Some(reference_coordinate(s.span, i))));
            return Ok(());
        }
        let mut memory = self.scratch_account();
        memory.ensure(n * size_of::<Row>() + band.bases)?;
        let mut rows = Vec::with_capacity(n);
        rows.extend(atoms_along_reference(s).map(row));
        let classes = self.reference_classes(s.span)?;
        let failed = |error: std::io::Error| MapperError::Invalid(error.to_string());
        let stride = band.stride();
        let mut parents = TempArray::new((n + 1) * stride, Some(&memory)).map_err(failed)?;
        let score = self.affine_score(&rows, &classes, &band, Some(&mut parents))?;
        debug_assert_eq!(score, s.score);

        out.resize(n, None);
        let (mut q, mut r, mut state) = (n, band.bases, ALIGNED);
        while q > 0 {
            let mut code = [0];
            parents
                .read(q * stride + r - band.start(q), &mut code)
                .map_err(failed)?;
            match state {
                ALIGNED => {
                    let offset = match s.span.orientation {
                        GenomicOrientation::Forward => q - 1,
                        GenomicOrientation::Reverse => n - q,
                    };
                    out[offset] = Some(s.span.start + (r - 1) as u64);
                    q -= 1;
                    r -= 1;
                }
                INSERTION => q -= 1,
                _ => r -= 1,
            }
            state = usize::from(code[0] >> (2 * state) & 3);
        }
        Ok(())
    }

    /// The optimal score of a component between its fixed ends if the given
    /// observations had been read in the other state.
    fn rescore_component(
        &self,
        relation: &Relation,
        c: &Component,
        methylated: &[RawObservationId],
        fragment_conversion: MethConversion,
    ) -> Result<i64, MapperError> {
        let changed = |q| {
            self.profiles
                .atom(relation, q)
                .observations()
                .any(|raw| methylated.binary_search(&raw).is_ok())
        };
        if !(c.first..c.end).any(changed) {
            return Ok(c.score);
        }
        let n = c.end - c.first;
        let m = span_length(c);
        let mut memory = self.scratch_account();
        memory.ensure(n * size_of::<Row>() + m)?;
        let mut rows = Vec::with_capacity(n);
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
        let classes = self.reference_classes(c.span)?;
        let mut lower = c.score - loss;
        if n == m {
            let diagonal = rows
                .iter()
                .zip(&classes)
                .map(|(row, &class)| row[usize::from(class)])
                .sum();
            lower = lower.max(diagonal);
        }
        let band = self.band(c, upper(rows.iter().copied()), lower);
        if band.is_diagonal() {
            return Ok(lower);
        }
        self.affine_score(&rows, &classes, &band, None)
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

    fn band(&self, c: &Component, upper: EmissionUpper, score: i64) -> Band {
        let (atoms, bases) = (c.end - c.first, span_length(c));
        let (insertions, deletions) = gap_band(
            atoms,
            bases,
            upper,
            score,
            self.policy.gap_open_cost,
            self.policy.gap_extend_cost,
        );
        Band {
            insertions,
            deletions,
            atoms,
            bases,
        }
    }

    /// Reference classes of a span in ascending order. The scores are oriented
    /// instead of the bases, so nothing is complemented.
    fn reference_classes(&self, span: CanonicalSpan) -> Result<Vec<u8>, MapperError> {
        let mut bases = self.reference.sequence_by_internal_id(
            span.contig,
            span.start,
            span.end - span.start,
        )?;
        for base in &mut bases {
            *base = prepare_reference_base(*base).score_class();
        }
        Ok(bases)
    }

    /// The exact affine optimum in a band. Both ends of the path are matches.
    /// Each byte of `parents` holds the best predecessor of all three states.
    fn affine_score(
        &self,
        rows: &[Row],
        classes: &[u8],
        band: &Band,
        mut parents: Option<&mut TempArray>,
    ) -> Result<i64, MapperError> {
        let stride = band.stride();
        let traced = if parents.is_some() { stride } else { 0 };
        let mut memory = self.scratch_account();
        memory.ensure(2 * stride * size_of::<Cell>() + traced)?;
        let mut last = vec![UNREACHED; stride];
        let mut row = vec![UNREACHED; stride];
        let mut codes = vec![0_u8; traced];
        let open = self.policy.gap_open_cost as i64;
        let extend = self.policy.gap_extend_cost as i64;
        last[0][ALIGNED] = 0;
        for q in 1..=band.atoms {
            row.fill(UNREACHED);
            let (start, previous) = (band.start(q), band.start(q - 1));
            let prior = |r: usize| {
                r.checked_sub(previous)
                    .and_then(|i| last.get(i))
                    .copied()
                    .unwrap_or(UNREACHED)
            };
            for r in band.range(q) {
                let i = r - start;
                let mut code = 0;
                if r > 0 {
                    let emission = rows[q - 1][usize::from(classes[r - 1])];
                    let (score, parent) = best_parent(prior(r - 1), [-emission; 3]);
                    row[i][ALIGNED] = score;
                    code |= parent;
                    let (score, parent) = best_parent(prior(r), [open, extend, open]);
                    row[i][INSERTION] = score;
                    code |= parent << (2 * INSERTION);
                }
                if r > start {
                    let (score, parent) = best_parent(row[i - 1], [open, open, extend]);
                    row[i][DELETION] = score;
                    code |= parent << (2 * DELETION);
                }
                if let Some(slot) = codes.get_mut(i) {
                    *slot = code;
                }
            }
            if let Some(parents) = &mut parents {
                parents
                    .write(q * stride, &codes)
                    .map_err(|error| MapperError::Invalid(error.to_string()))?;
            }
            std::mem::swap(&mut last, &mut row);
        }
        let score = last[band.bases - band.start(band.atoms)][ALIGNED];
        debug_assert_ne!(score, UNREACHABLE);
        Ok(score)
    }
}

/// Whether a coordinate holds the convertible base of a CpG.
pub(crate) fn is_cpg(
    reference: &CanonicalReference,
    contig: u64,
    coordinate: u64,
    conversion: MethConversion,
) -> crate::reference::Result<bool> {
    let base = |p| reference.base_by_internal_id(contig, p);
    Ok(match conversion {
        MethConversion::C2T => {
            base(coordinate)? == b'C'
                && coordinate + 1 < reference.contigs()[contig as usize].base_length
                && base(coordinate + 1)? == b'G'
        }
        MethConversion::G2A => {
            base(coordinate)? == b'G' && coordinate > 0 && base(coordinate - 1)? == b'C'
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment::{AdapterProfile, FragmentInterpreter};
    use crate::input::{InputReader, InputSource};
    use GenomicOrientation::{Forward, Reverse};
    use MethConversion::{C2T, G2A};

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
            [r1] => InputSource::single(1, r1),
            [r1, r2] => InputSource::paired(1, r1, r2),
            _ => unreachable!(),
        };
        let batch = InputReader::new(vec![source], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new(AdapterProfile::none())
            .interpret(raw)
            .unwrap();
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
        let [mut inserted, mut deleted, mut compensated, mut mixed, mut lost, mut gained] =
            [0_usize; 6];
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
                let mut actual = Vec::new();
                mapper
                    .aligned_coordinates(&relation, &component, &mut actual)
                    .unwrap();
                assert_eq!(actual, coordinates, "{round}");
                assert_eq!(
                    mapper
                        .rescore_component(&relation, &component, &swapped, fragment_conversion)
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
        for seen in [inserted, deleted, compensated, mixed, lost, gained] {
            assert!(
                seen >= 5,
                "{:?}",
                [inserted, deleted, compensated, mixed, lost, gained]
            );
        }
        assert_eq!(budget.snapshot().current_bytes, 0);
    }

    /// CpGs are looked up on the path of `aligned_coordinates` and withheld on
    /// the path of the finalizer, so both must break ties alike.
    #[test]
    fn reverse_strand_tied_deletion_matches_finalizer_representative_path() {
        use crate::mapper::finalizer::{finalize_fragment, raw_atom, FinalizerScratch};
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
                    let mut coordinates = Vec::new();
                    mapper
                        .aligned_coordinates(&relation, &component, &mut coordinates)
                        .unwrap();
                    assert_eq!(coordinates, expected, "{comparison:?} {orientation:?}");
                    let actual: Vec<_> = (0..6)
                        .map(|q| raw_atom(mapper.profiles.atom(&relation, q)))
                        .zip(coordinates)
                        .collect();

                    let found = Witnesses {
                        ranked: vec![Ranked {
                            score,
                            relation: RelationKey::SingleEnd,
                            components: vec![component],
                        }],
                        diagnostics: SearchDiagnostics::default(),
                        _memory: mapper.scratch_account(),
                    };
                    let result = mapper.conclude(found).unwrap();
                    let (captured, _) = finalize_fragment(
                        mapper.profiles.evidence,
                        result,
                        &reference,
                        CHEAP_GAPS,
                        &mut FinalizerScratch::new(),
                    )
                    .unwrap();
                    let representative = captured.into_record().representative.unwrap();
                    let mut finalized: Vec<_> = representative.segments[0]
                        .columns
                        .iter()
                        .filter_map(|&(atom, coordinate)| Some((atom?, coordinate)))
                        .collect();
                    if orientation == Reverse {
                        finalized.reverse();
                    }
                    assert_eq!(actual, finalized, "{comparison:?} {orientation:?}");
                });
            }
        }
    }

    #[test]
    fn a_predecessor_table_without_credit_gives_the_same_path() {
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
            let whole = Band {
                insertions: n,
                deletions: m,
                atoms: n,
                bases: m,
            };
            component.score = mapper.affine_score(&rows, &classes, &whole, None).unwrap();
            let mut resident = Vec::new();
            mapper
                .aligned_coordinates(&relation, &component, &mut resident)
                .unwrap();
            assert_eq!(resident[0], Some(40));
            assert_eq!(resident[n - 1], Some(239));
            assert_eq!(resident.iter().filter(|c| c.is_none()).count(), 3);
            assert_eq!(resident[80], Some(125));

            let stride = mapper
                .band(&component, upper(rows.iter().copied()), component.score)
                .stride();
            let table = (n + 1) * stride;
            let spans = n * size_of::<Row>() + m;
            let search = 2 * stride * size_of::<Cell>() + stride;
            assert!(search < table);
            let before = budget.snapshot();
            // Leave room for everything but the table.
            let held = budget
                .reserve(before.limit_bytes - before.current_bytes - spans - table + 1)
                .unwrap();
            let filled = budget.snapshot().current_bytes;
            let mut spilled = Vec::new();
            mapper
                .aligned_coordinates(&relation, &component, &mut spilled)
                .unwrap();
            assert_eq!(spilled, resident);
            let after = budget.snapshot();
            assert_eq!(after.current_bytes, filled);
            assert_eq!(after.peak_bytes, filled + spans + search);
            drop(held);
        });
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
        mapper
            .state_dependent(
                &[ranked(0, selected), ranked(-margin, competitor)],
                relation,
                std::slice::from_ref(&group),
                SearchDiagnostics::default(),
            )
            .unwrap()[0]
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
                let methylated = [RawObservationId::new(ReadRole::R1, 15)];
                assert_eq!(
                    mapper
                        .methylated_cpgs(&relation, &[source], C2T, &mut mapper.scratch_account())
                        .unwrap(),
                    methylated
                );
                let gain = |c: &Component| {
                    mapper
                        .rescore_component(&relation, c, &methylated, C2T)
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
                        .methylated_cpgs(&relation, &[source], C2T, &mut memory)
                        .unwrap();
                    let gain = mapper
                        .rescore_component(&relation, &source, &methylated, C2T)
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
