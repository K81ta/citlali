use std::io;

use super::common::MARGIN;
use super::*;
use crate::runtime::temp_arena::TempArray;

const STATE_COUNT: usize = 3;

// Each cell persists only the all-optimal predecessor transitions. Numeric
// scores remain in two rolling rows, so retained matrix storage is 2 bytes/cell.
struct PredecessorMatrix {
    storage: TempArray,
    stride: usize,
    max_insertions: usize,
}

impl PredecessorMatrix {
    fn new(
        cells: usize,
        memory: Option<&MemoryAccount>,
        scratch_dir: &std::path::Path,
        stride: usize,
        max_insertions: usize,
    ) -> io::Result<Self> {
        let bytes = cells * size_of::<u16>();
        TempArray::new(bytes, memory, scratch_dir).map(|storage| Self {
            storage,
            stride,
            max_insertions,
        })
    }

    fn read(&mut self, cell: usize) -> io::Result<u16> {
        self.storage.read_u16(cell)
    }

    fn write_run(&mut self, first: usize, bytes: &[u8]) -> io::Result<()> {
        self.storage.write(first * size_of::<u16>(), bytes)
    }
}

/// The best score over the three prior states, and all states that attain it.
/// These sums are bounded by the validated whole-span score range.
#[inline]
fn transition(prior: [i64; STATE_COUNT], costs: [i64; STATE_COUNT], target: State) -> (i64, u16) {
    let scores: [i64; STATE_COUNT] = std::array::from_fn(|i| prior[i] - costs[i]);
    let best = scores[0].max(scores[1]).max(scores[2]);
    let parents = u16::from(scores[0] == best)
        | (u16::from(scores[1] == best) << 1)
        | (u16::from(scores[2] == best) << 2);
    (best, parents << (target.index() * STATE_COUNT))
}

pub(super) fn detail_exact_span(
    scratch: &mut FinalizerScratch,
    canonical_start: u64,
    policy: AlignmentPolicy,
    selected_score: i64,
) -> io::Result<ExactDetail> {
    let upper = emission_upper(scratch.atoms.iter().map(|atom| atom.likelihoods));

    let query_len = scratch.atoms.len();
    let reference_len = scratch.reference.len();
    let band = crate::mapper::alignment_semantics::gap_band(
        query_len,
        reference_len,
        upper,
        selected_score,
        policy.gap_open_cost,
        policy.gap_extend_cost,
    );
    if band != (0, 0) {
        return replay_banded(scratch, canonical_start, policy, band, selected_score);
    }

    let mut score = 0_i64;
    let mut columns = Vec::with_capacity(query_len);
    let mut common_correspondence = Vec::with_capacity(query_len);
    for (i, (atom, &base)) in scratch.atoms.iter().zip(&scratch.reference).enumerate() {
        let emission = emission_at(atom.likelihoods, base, policy);
        let coordinate = canonical_start + i as u64;
        score += emission.score;
        columns.push(FinalizedColumn {
            atom: Some(atom.atom),
            reference_coordinate: Some(coordinate),
            event: emission.event,
        });
        common_correspondence.push((atom.atom, Some(coordinate)));
    }
    Ok(ExactDetail {
        score,
        columns,
        optimal_columns: None,
        common_correspondence,
    })
}

/// The displayed path alone: the optimal score, and the coordinate of each atom
/// or `None` for an insertion. The facts common to all optimal paths need a
/// second pass over the table, which this omits.
pub(super) fn representative_exact_span(
    scratch: &mut FinalizerScratch,
    canonical_start: u64,
    policy: AlignmentPolicy,
    selected_score: i64,
) -> io::Result<(i64, Vec<Option<u64>>)> {
    let query_len = scratch.atoms.len();
    let band = crate::mapper::alignment_semantics::gap_band(
        query_len,
        scratch.reference.len(),
        emission_upper(scratch.atoms.iter().map(|atom| atom.likelihoods)),
        selected_score,
        policy.gap_open_cost,
        policy.gap_extend_cost,
    );
    if band == (0, 0) {
        debug_assert_eq!(
            selected_score,
            scratch
                .atoms
                .iter()
                .zip(&scratch.reference)
                .map(|(atom, &base)| emission_at(atom.likelihoods, base, policy).score)
                .sum::<i64>()
        );
        let coordinates = (0..query_len).map(|i| Some(canonical_start + i as u64));
        return Ok((selected_score, coordinates.collect()));
    }
    let (score, mut transitions) = banded_predecessors(scratch, policy, band, selected_score)?;
    let mut coordinates = representative_path(scratch, &mut transitions, canonical_start)?;
    left_align_insertions(
        &scratch.atoms,
        &scratch.reference,
        canonical_start,
        policy,
        &mut coordinates,
        |_| {},
    );
    Ok((score, coordinates))
}

/// The reference offsets inside a band of (insertions, deletions).
fn band_range(
    q: usize,
    (max_insertions, max_deletions): (usize, usize),
    reference_len: usize,
) -> std::ops::RangeInclusive<usize> {
    q.saturating_sub(max_insertions)..=q.saturating_add(max_deletions).min(reference_len)
}

/// The best score of the paths in a band that start and end with a match, and
/// the predecessors of every cell on an optimal path to it. A path of the
/// selected score is known, so a cell that cannot reach that score any more
/// is left out. Optimal cells and their ties always can.
fn banded_predecessors(
    scratch: &mut FinalizerScratch,
    policy: AlignmentPolicy,
    band: (usize, usize),
    selected_score: i64,
) -> io::Result<(i64, PredecessorMatrix)> {
    const DEAD: [i64; STATE_COUNT] = [UNREACHABLE; STATE_COUNT];
    let query_len = scratch.atoms.len();
    let reference_len = scratch.reference.len();
    let rows = query_len + 1;
    let stride = (reference_len + 1).min(band.0.saturating_add(band.1).saturating_add(1));
    let mut transitions = PredecessorMatrix::new(
        rows * stride,
        scratch.memory.as_ref(),
        &scratch.scratch_dir,
        stride,
        band.0,
    )?;
    scratch.row_current.resize(stride, DEAD);
    scratch.row_previous.resize(stride, DEAD);

    let open = policy.gap_open_cost as i64;
    let extend = policy.gap_extend_cost as i64;
    let insert_costs = [open, extend, open];
    let delete_costs = [open, open, extend];
    let bases = b"ACGTN".map(prepare_reference_base);
    // The most that the rows from here on can add.
    let row_upper = |atom: &PreparedAtom| atom.likelihoods.into_iter().fold(0, i64::max);
    let mut remaining: i64 = scratch.atoms.iter().map(row_upper).sum();

    // Write contiguous masks together. The fixed buffer keeps the
    // temporary-store overhead bounded independently of the band width.
    const MASKS_PER_WRITE: usize = 256;
    let mut masks = [[0; size_of::<u16>()]; MASKS_PER_WRITE];
    scratch.row_previous[0] = DEAD;
    scratch.row_previous[0][State::Aligned.index()] = 0;
    // Only this range of reference offsets is valid in the previous row.
    let mut live = 0..1;
    for query_index in 1..rows {
        let atom = &scratch.atoms[query_index - 1];
        let emissions = bases.map(|base| {
            base.score(
                atom.likelihoods,
                policy.comparison,
                policy.substitution_cost,
            )
        });
        remaining -= row_upper(atom);
        let (start, end) = band_range(query_index, band, reference_len).into_inner();
        let previous_start = query_index.saturating_sub(1).saturating_sub(band.0);
        let prior = |r: usize| {
            if live.contains(&r) {
                scratch.row_previous[r - previous_start]
            } else {
                DEAD
            }
        };
        let first = live.start.max(start).max(1);
        let mut next = 0..0;
        let mut diagonal = prior(first - 1);
        let mut left = DEAD;
        let mut cell = query_index * stride + first - start;
        let mut used = 0;
        for reference_offset in first..=end {
            // Beyond the previous row, only a deletion can go on.
            if reference_offset > live.end && left == DEAD {
                break;
            }
            let above = prior(reference_offset);
            let class = scratch.reference[reference_offset - 1].score_class();
            let (aligned, aligned_mask) = transition(diagonal, [0; STATE_COUNT], State::Aligned);
            let (inserted, inserted_mask) = transition(above, insert_costs, State::Insertion);
            let (deleted, deleted_mask) = transition(left, delete_costs, State::Deletion);
            diagonal = above;
            left = [aligned + emissions[usize::from(class)], inserted, deleted];

            // Leaving the final diagonal costs an extension per base at least.
            let away = (rows - 1 - query_index).abs_diff(reference_len - reference_offset) as i64;
            let reach = if away == 0 {
                left[0].max(inserted).max(deleted)
            } else {
                (left[0] - open).max(inserted.max(deleted) - extend) - (away - 1) * extend
            };
            if reach + remaining < selected_score {
                left = DEAD;
            } else {
                if next.is_empty() {
                    next.start = reference_offset;
                }
                next.end = reference_offset + 1;
            }
            scratch.row_current[reference_offset - start] = left;

            masks[used] = (aligned_mask | inserted_mask | deleted_mask).to_le_bytes();
            used += 1;
            if used == MASKS_PER_WRITE {
                transitions.write_run(cell, masks.as_flattened())?;
                cell += used;
                used = 0;
            }
        }
        transitions.write_run(cell, masks[..used].as_flattened())?;
        live = next;
        std::mem::swap(&mut scratch.row_current, &mut scratch.row_previous);
    }

    debug_assert!(live.contains(&reference_len));
    let last_start = *band_range(query_len, band, reference_len).start();
    let best_score = scratch.row_previous[reference_len - last_start][State::Aligned.index()];
    Ok((best_score, transitions))
}

fn replay_banded(
    scratch: &mut FinalizerScratch,
    canonical_start: u64,
    policy: AlignmentPolicy,
    band: (usize, usize),
    selected_score: i64,
) -> io::Result<ExactDetail> {
    let query_len = scratch.atoms.len();
    let reference_len = scratch.reference.len();
    let (best_score, mut transitions) = banded_predecessors(scratch, policy, band, selected_score)?;
    let stride = transitions.stride;
    scratch
        .reference_common
        .resize(query_len, CommonValue::Unset);
    scratch.reference_common.fill(CommonValue::Unset);

    // Reuse the rolling score rows as two rows of reachability flags. Starting
    // from every best terminal state, following the persisted optimal masks
    // visits exactly the global all-best subgraph.
    scratch.row_current.fill([UNREACHABLE; STATE_COUNT]);
    scratch.row_previous.fill([UNREACHABLE; STATE_COUNT]);
    scratch.row_current[reference_len - query_len.saturating_sub(band.0)][State::Aligned.index()] =
        0;

    for query_index in (1..=query_len).rev() {
        let atom_index = query_index - 1;
        let start = *band_range(query_index, band, reference_len).start();
        let previous_start = query_index.saturating_sub(1).saturating_sub(band.0);
        for reference_offset in band_range(query_index, band, reference_len).rev() {
            let index = reference_offset - start;
            let reachable = scratch.row_current[index];
            if reachable == [UNREACHABLE; STATE_COUNT] {
                continue;
            }
            let mask = transitions.read(query_index * stride + index)?;
            for target in State::ALL {
                if reachable[target.index()] == UNREACHABLE {
                    continue;
                }

                match target {
                    State::Aligned if reference_offset > 0 => {
                        let coordinate = canonical_start + (reference_offset - 1) as u64;
                        scratch.reference_common[atom_index].merge(Some(coordinate));
                    }
                    State::Insertion => {
                        scratch.reference_common[atom_index].merge(None);
                    }
                    State::Aligned | State::Deletion => {}
                }

                for parent in State::ALL {
                    if mask & transition_bit(target, parent) == 0 {
                        continue;
                    }
                    match target {
                        State::Aligned => {
                            scratch.row_previous[reference_offset - 1 - previous_start]
                                [parent.index()] = 0;
                        }
                        State::Insertion => {
                            scratch.row_previous[reference_offset - previous_start]
                                [parent.index()] = 0;
                        }
                        State::Deletion => {
                            scratch.row_current[index - 1][parent.index()] = 0;
                        }
                    }
                }
            }
        }

        std::mem::swap(&mut scratch.row_current, &mut scratch.row_previous);
        scratch.row_previous.fill([UNREACHABLE; STATE_COUNT]);
    }

    let optimal = representative_path(scratch, &mut transitions, canonical_start)?;
    let mut coordinates = optimal.clone();
    left_align_insertions(
        &scratch.atoms,
        &scratch.reference,
        canonical_start,
        policy,
        &mut coordinates,
        |atoms| scratch.reference_common[atoms].fill(CommonValue::Conflict),
    );

    let common_correspondence = scratch
        .atoms
        .iter()
        .zip(scratch.reference_common.iter().copied())
        .map(|(atom, choice)| match choice {
            CommonValue::Single(reference) => (atom.atom, reference),
            CommonValue::Conflict => (atom.atom, None),
            CommonValue::Unset => unreachable!("all-best subgraph visits every query atom"),
        })
        .collect();
    Ok(ExactDetail {
        score: best_score,
        columns: path_columns(scratch, canonical_start, policy, &coordinates),
        optimal_columns: (coordinates != optimal)
            .then(|| path_columns(scratch, canonical_start, policy, &optimal)),
        common_correspondence,
    })
}

/// The coordinate of each atom on the representative optimal path, or `None`
/// for an insertion. Ties prefer a match, then an insertion, then a deletion,
/// from the last operation to the first.
fn representative_path(
    scratch: &FinalizerScratch,
    transitions: &mut PredecessorMatrix,
    canonical_start: u64,
) -> io::Result<Vec<Option<u64>>> {
    let mut query_index = scratch.atoms.len();
    let mut reference_offset = scratch.reference.len();
    let mut coordinates = vec![None; query_index];
    let mut state = State::Aligned;
    while query_index > 0 || reference_offset > 0 {
        let index = reference_offset - query_index.saturating_sub(transitions.max_insertions);
        let mask = transitions.read(query_index * transitions.stride + index)?;
        let previous = State::ALL
            .into_iter()
            .find(|parent| mask & transition_bit(state, *parent) != 0)
            .expect("reachable DP cell has an optimal predecessor");
        if state == State::Aligned {
            coordinates[query_index - 1] = Some(canonical_start + (reference_offset - 1) as u64);
        }
        query_index -= usize::from(state != State::Deletion);
        reference_offset -= usize::from(state != State::Insertion);
        state = previous;
    }
    Ok(coordinates)
}

/// Move each insertion to the lowest reference position that the evidence does
/// not reject, and report the atoms whose assignment is uncertain.
///
/// An insertion slides over the matches next to it. It can touch a deletion but
/// not cross it, and a match stays between two insertions. The gap cost stays
/// the same, so only the emissions of the atoms it passes change. A
/// position is plausible if it loses less than `MARGIN` against the optimal
/// path, with all other gaps in place. `withhold` receives every atom between
/// the outermost plausible positions, inserted ones included. The first and the
/// last match never move. Atoms and coordinates ascend along the reference, so
/// both strands of a molecule give the same alignment.
fn left_align_insertions(
    atoms: &[PreparedAtom],
    reference: &[PreparedReferenceBase],
    start: u64,
    policy: AlignmentPolicy,
    coordinates: &mut [Option<u64>],
    mut withhold: impl FnMut(std::ops::Range<usize>),
) {
    let score = |atom: usize, coordinate: u64| {
        let base = reference[(coordinate - start) as usize];
        emission_at(atoms[atom].likelihoods, base, policy).score
    };
    // From the first insertion to the last. A shift to the left changes nothing
    // from the end of the insertion on, so each one is judged on the optimal path.
    let mut previous_end = 0;
    while let Some(matches) = coordinates[previous_end..].iter().position(Option::is_none) {
        let first = previous_end + matches;
        let inserted = coordinates[first..].iter().take_while(|c| c.is_none());
        let length = inserted.count();
        let end = first + length;

        let (mut left, mut gain) = (0, 0);
        for step in 1..matches {
            let passed = first - step;
            let coordinate = coordinates[passed].expect("only matches are passed");
            gain += score(passed + length, coordinate) - score(passed, coordinate);
            if gain > -MARGIN {
                left = step;
            }
            // The match before the passed one separates this insertion from
            // any other. Stop at a deletion between the two.
            if coordinates[passed - 1] != Some(coordinate - 1) {
                break;
            }
        }
        let (mut right, mut gain) = (0, 0);
        for step in 1..coordinates.len() - end {
            let passed = end + step - 1;
            let coordinate = coordinates[passed].expect("only matches are passed");
            let Some(next) = coordinates[passed + 1] else {
                break;
            };
            gain += score(passed - length, coordinate) - score(passed, coordinate);
            if gain > -MARGIN {
                right = step;
            }
            if next != coordinate + 1 {
                break;
            }
        }

        if left + right > 0 {
            withhold(first - left..end + right);
        }
        let shifted = first - left;
        coordinates.copy_within(shifted..first, shifted + length);
        coordinates[shifted..shifted + length].fill(None);
        previous_end = end;
    }
}

/// The columns of a path given by the coordinates of its atoms. A deletion next
/// to an insertion comes first, as on the representative path.
fn path_columns(
    scratch: &FinalizerScratch,
    canonical_start: u64,
    policy: AlignmentPolicy,
    coordinates: &[Option<u64>],
) -> Vec<FinalizedColumn> {
    let mut output = Vec::with_capacity(scratch.atoms.len() + scratch.reference.len());
    let mut next = canonical_start;
    for (i, (atom, &coordinate)) in scratch.atoms.iter().zip(coordinates).enumerate() {
        if i == 0 || coordinates[i - 1].is_some() {
            let matched = coordinates[i..].iter().find_map(|&c| c);
            let matched = matched.expect("a placed piece ends with a match");
            output.extend((next..matched).map(|deleted| FinalizedColumn {
                atom: None,
                reference_coordinate: Some(deleted),
                event: BaseEvent::Deletion,
            }));
            next = matched;
        }
        let event = coordinate.map_or(BaseEvent::Insertion, |coordinate| {
            next = coordinate + 1;
            let base = scratch.reference[(coordinate - canonical_start) as usize];
            emission_at(atom.likelihoods, base, policy).event
        });
        output.push(FinalizedColumn {
            atom: Some(atom.atom),
            reference_coordinate: coordinate,
            event,
        });
    }
    output
}

fn emission_at(
    likelihoods: [i64; 4],
    reference: PreparedReferenceBase,
    policy: AlignmentPolicy,
) -> crate::mapper::alignment_semantics::Emission {
    evaluate_likelihoods(likelihoods, reference, policy)
}

const fn transition_bit(target: State, parent: State) -> u16 {
    1_u16 << (target.index() * STATE_COUNT + parent.index())
}

/// The path and the withheld atoms that `left_align_insertions` must give,
/// from the total score of every complete path with one insertion moved.
#[cfg(test)]
pub(in crate::mapper) fn left_align_exhaustively(
    optimal: &[Option<u64>],
    score: impl Fn(&[Option<u64>]) -> i64,
) -> (Vec<Option<u64>>, Vec<bool>) {
    let consecutive = |path: &[Option<u64>]| {
        path.iter().all(Option::is_some) && path.windows(2).all(|w| w[0].map(|c| c + 1) == w[1])
    };
    let mut displayed = optimal.to_vec();
    let mut withheld = vec![false; optimal.len()];
    let starts = (1..optimal.len()).filter(|&i| optimal[i].is_none() && optimal[i - 1].is_some());
    for first in starts.rev() {
        let length = optimal[first..].iter().take_while(|c| c.is_none()).count();
        let moved = |path: &[Option<u64>], to: usize| {
            let mut path = path.to_vec();
            path.drain(first..first + length);
            path.splice(to..to, std::iter::repeat_n(None, length));
            path
        };
        let mut matches = optimal.to_vec();
        matches.drain(first..first + length);
        let plausible: Vec<_> = (1..matches.len())
            .filter(|&to| {
                to == first
                    || to < first && matches[to - 1].is_some() && consecutive(&matches[to..first])
                    || to > first && matches[to].is_some() && consecutive(&matches[first..to])
            })
            .filter(|&to| score(optimal) - score(&moved(optimal, to)) < MARGIN)
            .collect();
        let (leftmost, rightmost) = (plausible[0], *plausible.last().unwrap());
        if leftmost < rightmost {
            withheld[leftmost..rightmost + length].fill(true);
        }
        displayed = moved(&displayed, leftmost);
    }
    (displayed, withheld)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mapper::align::MethConversion;
    use crate::mapper::evidence::RawObservationId;

    #[derive(Clone)]
    struct Path {
        score: i64,
        coordinates: Vec<Option<u64>>,
    }
    fn emission(likelihood: [i64; 4], base: u8, p: AlignmentPolicy) -> i64 {
        let Some(r) = b"ACGT".iter().position(|&b| b == base) else {
            return 0;
        };
        (0..4)
            .map(|z| {
                let legal = z == r
                    || (p.comparison == ComparisonPolicy::Meth(MethConversion::C2T)
                        && r == 1
                        && z == 3)
                    || (p.comparison == ComparisonPolicy::Meth(MethConversion::G2A)
                        && r == 2
                        && z == 0);
                likelihood[z] - if legal { 0 } else { p.substitution_cost as i64 }
            })
            .max()
            .unwrap()
    }
    // Enumerate operation strings, never production transitions or DP states.
    #[allow(clippy::too_many_arguments)]
    fn enumerate(
        q: usize,
        r: usize,
        last: u8,
        query: &[[i64; 4]],
        reference: &[u8],
        p: AlignmentPolicy,
        path: Path,
        output: &mut Vec<Path>,
    ) {
        if q == query.len() && r == reference.len() {
            if last == b'M' {
                output.push(path);
            }
            return;
        }
        if q < query.len() && r < reference.len() {
            let mut next = path.clone();
            next.score += emission(query[q], reference[r], p);
            next.coordinates.push(Some(r as u64));
            enumerate(q + 1, r + 1, b'M', query, reference, p, next, output);
        }
        // A normalized component starts and ends in M. Outer insertions are
        // independently enumerated in the fragment-composition oracle.
        if q > 0 && r > 0 && q < query.len() {
            let mut next = path.clone();
            next.score -= if last == b'I' {
                p.gap_extend_cost
            } else {
                p.gap_open_cost
            } as i64;
            next.coordinates.push(None);
            enumerate(q + 1, r, b'I', query, reference, p, next, output);
        }
        if q > 0 && r > 0 && r < reference.len() {
            let mut next = path;
            next.score -= if last == b'D' {
                p.gap_extend_cost
            } else {
                p.gap_open_cost
            } as i64;
            enumerate(q, r + 1, b'D', query, reference, p, next, output);
        }
    }
    #[test]
    fn paired_likelihoods_recover_all_three_affine_gap_runs() {
        use crate::mapper::align::ObservationOrientation;
        let reference = b"CGTATAGACCTTCAGTTACCAGTAAAGCGCAAAATCCTTAACAACGTGGGACTACGAACACCAGTATCCACGGATATTTGTTCCCTTAGGGGTCGTCGTCCAGTTGATTATGCTAACCGATGAAAATCTTCGACTGATCTACTGCCCGCCTAAGTATCAGAGGAAGCTGGGC";
        let query = [
            &reference[..43],
            &b"CAG"[..],
            &reference[43..89],
            &reference[93..125],
            b"TC",
            &reference[125..],
        ]
        .concat();
        let mut scratch = FinalizerScratch::new();
        scratch.reference = reference
            .iter()
            .map(|&b| prepare_reference_base(b))
            .collect();
        scratch.atoms = query
            .iter()
            .enumerate()
            .map(|(i, &base)| {
                let count = usize::from(i < 143) + usize::from(i >= query.len() - 141);
                let observation =
                    RawBaseObservation::new(base, 40, ObservationOrientation::AsObserved);
                PreparedAtom {
                    atom: EvidenceAtom::single(RawObservationId::new(
                        crate::input::ReadRole::R1,
                        i,
                    )),
                    likelihoods: prepare_likelihoods(&[observation; 2][..count]),
                }
            })
            .collect();
        let policy = AlignmentPolicy {
            comparison: ComparisonPolicy::Dna,
            substitution_cost: 4 << 32,
            gap_open_cost: 5 << 32,
            gap_extend_cost: 1 << 32,
        };
        // Fixed by independent full-grid scoring on the original synthetic
        // pair (43M3I46M4D32M2I47M, one optimal path).
        let score = 1_541_108_369_234;
        let result = detail_exact_span(&mut scratch, 204, policy, score).unwrap();
        assert_eq!(result.score, score);
        let ops: String = result
            .columns
            .iter()
            .map(|c| match (c.atom, c.reference_coordinate) {
                (Some(_), Some(_)) => 'M',
                (Some(_), None) => 'I',
                (None, Some(_)) => 'D',
                (None, None) => unreachable!(),
            })
            .collect();
        let expected = [
            (43, 'M'),
            (3, 'I'),
            (46, 'M'),
            (4, 'D'),
            (32, 'M'),
            (2, 'I'),
            (47, 'M'),
        ]
        .into_iter()
        .flat_map(|(n, op)| std::iter::repeat_n(op, n))
        .collect::<String>();
        assert_eq!(ops, expected);
    }

    #[test]
    fn spilled_tied_gap_keeps_representative_and_common_correspondence() {
        use crate::runtime::memory::MemoryBudget;
        // Removing one A can be placed anywhere inside the A run.
        let root = tempfile::tempdir().unwrap();
        let run = |name, limit| {
            let dir = root.path().join(name);
            std::fs::create_dir(&dir).unwrap();
            let budget = MemoryBudget::new(limit).unwrap();
            let mut scratch = FinalizerScratch::in_dir(&dir);
            scratch.memory = Some(MemoryAccount::new(&budget, 0));
            scratch.atoms = (0..151)
                .map(|i| PreparedAtom {
                    atom: EvidenceAtom::single(RawObservationId::new(
                        crate::input::ReadRole::R1,
                        i,
                    )),
                    likelihoods: [10, -10, -10, -10],
                })
                .collect();
            scratch.reference = vec![prepare_reference_base(b'A'); 150];
            let policy = AlignmentPolicy {
                comparison: ComparisonPolicy::Dna,
                substitution_cost: 4,
                gap_open_cost: 5,
                gap_extend_cost: 1,
            };
            let result = replay_banded(&mut scratch, 100, policy, (12, 12), 150 * 10 - 5).unwrap();
            assert_eq!(dir.read_dir().unwrap().count(), 0);
            (result, budget.snapshot().peak_bytes)
        };
        let (expected, bytes) = run("resident", 1 << 16);
        assert_eq!(bytes, 152 * 25 * 2);
        assert_eq!(expected.score, 150 * 10 - 5);
        assert!(expected
            .columns
            .iter()
            .any(|c| c.event == BaseEvent::Insertion));
        for (name, limit, charged) in [("buffered", 4096, 4096), ("unbuffered", 1, 0)] {
            let (actual, bytes) = run(name, limit);
            assert_eq!(bytes, charged);
            assert_eq!(actual.score, expected.score);
            assert_eq!(actual.columns, expected.columns);
            assert_eq!(actual.common_correspondence, expected.common_correspondence);
        }
    }

    #[test]
    fn emission_bound_keeps_gap_path_at_exact_score_bound() {
        let reward = 2 * crate::mapper::alignment_semantics::LN_TWO;
        let query = b"ACGCA";
        let reference = b"AGCTA";
        let mut scratch = FinalizerScratch::new();
        scratch.atoms = query
            .iter()
            .enumerate()
            .map(|(q, base)| PreparedAtom {
                atom: EvidenceAtom::single(RawObservationId::new(crate::input::ReadRole::R1, q)),
                likelihoods: b"ACGT".map(|b| if b == *base { reward } else { -8 * reward }),
            })
            .collect();
        scratch.reference = reference
            .iter()
            .map(|&base| prepare_reference_base(base))
            .collect();
        let p = AlignmentPolicy {
            comparison: ComparisonPolicy::Dna,
            substitution_cost: 8 * reward as u64,
            gap_open_cost: reward as u64 / 2,
            gap_extend_cost: reward as u64 / 4,
        };
        // Four matches and exactly one opening of each gap. Both gap
        // directions are needed to attain this bound inside the fixed endpoints.
        let score = 4 * reward - 2 * p.gap_open_cost as i64;
        let result = detail_exact_span(&mut scratch, 0, p, score).unwrap();
        assert_eq!(result.score, score);
        assert_eq!(
            result
                .common_correspondence
                .iter()
                .map(|(_, position)| *position)
                .collect::<Vec<_>>(),
            [Some(0), None, Some(1), Some(2), Some(4)],
        );
    }

    #[test]
    fn insertions_move_left_within_the_margin_and_withhold_what_changes() {
        use crate::mapper::align::ObservationOrientation;
        let mut random = 267_u64;
        let (mut moved, mut fixed, mut several, mut near_deletion) = (0, 0, 0, 0);
        for round in 0..3000 {
            let mut next = |n: u64| {
                random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
                (random >> 33) % n
            };
            // Short alphabets give homopolymers and repeats.
            let alphabet: &[u8] = [b"AA".as_slice(), b"AC", b"CG", b"ACGT"][round % 4];
            let bases = next(12) as usize + 3;
            let reference: Vec<u8> = (0..bases)
                .map(|_| alphabet[next(alphabet.len() as u64) as usize])
                .collect();
            let mut coordinates = Vec::new();
            for r in 0..bases {
                let inner = r > 0 && r + 1 < bases;
                if inner && next(6) == 0 {
                    continue;
                }
                if r > 0 && next(4) == 0 {
                    coordinates.extend(vec![None; next(3) as usize + 1]);
                }
                coordinates.push(Some(100 + r as u64));
            }
            let atoms: Vec<_> = coordinates
                .iter()
                .enumerate()
                .map(|(i, c)| {
                    let base = match c {
                        Some(c) if next(12) > 0 => reference[(c - 100) as usize],
                        _ => alphabet[next(alphabet.len() as u64) as usize],
                    };
                    let quality = [2, 10, 25, 30, 40][next(5) as usize];
                    let observation =
                        RawBaseObservation::new(base, quality, ObservationOrientation::AsObserved);
                    PreparedAtom {
                        atom: EvidenceAtom::single(RawObservationId::new(
                            crate::input::ReadRole::R1,
                            i,
                        )),
                        likelihoods: prepare_likelihoods(&[observation]),
                    }
                })
                .collect();
            let policy = AlignmentPolicy {
                comparison: [
                    ComparisonPolicy::Dna,
                    ComparisonPolicy::Meth(MethConversion::C2T),
                    ComparisonPolicy::Meth(MethConversion::G2A),
                ][round / 4 % 3],
                substitution_cost: 5 << 32,
                gap_open_cost: 7 << 32,
                gap_extend_cost: 1 << 30,
            };
            // Moving an insertion keeps every gap, so the gap costs cancel.
            let score = |path: &[Option<u64>]| {
                atoms
                    .iter()
                    .zip(path)
                    .filter_map(|(atom, c)| {
                        let base = reference[((*c)? - 100) as usize];
                        Some(emission(atom.likelihoods, base, policy))
                    })
                    .sum()
            };
            let (expected, expected_withheld) = left_align_exhaustively(&coordinates, score);
            let prepared: Vec<_> = reference
                .iter()
                .map(|&b| prepare_reference_base(b))
                .collect();
            let mut actual = coordinates.clone();
            let mut withheld = vec![false; atoms.len()];
            left_align_insertions(&atoms, &prepared, 100, policy, &mut actual, |range| {
                withheld[range].fill(true)
            });
            assert_eq!(actual, expected, "round {round}: {coordinates:?}");
            assert_eq!(
                withheld, expected_withheld,
                "round {round}: {coordinates:?}"
            );
            for end in [0, atoms.len() - 1] {
                assert_eq!(actual[end], coordinates[end]);
                assert!(!withheld[end]);
            }
            let insertions = coordinates
                .chunk_by(|a, b| a.is_none() == b.is_none())
                .filter(|run| run[0].is_none())
                .count();
            if actual != coordinates {
                moved += 1;
                several += usize::from(insertions > 1);
                near_deletion += usize::from(coordinates.iter().flatten().count() < bases);
            } else {
                fixed += usize::from(insertions > 0);
            }
        }
        for seen in [moved, fixed, several, near_deletion] {
            assert!(seen > 100, "{:?}", [moved, fixed, several, near_deletion]);
        }
    }

    #[test]
    fn finalizer_matches_all_exhaustive_optimal_operation_strings() {
        // One unit of the small scores exceeds `MARGIN`, so that only exact
        // ties are uncertain.
        const UNIT: i64 = 1 << 34;
        let mut random = 562_u64;
        let mut multiple_optima = 0;
        for round in 0..241 {
            let mut next = || {
                random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
                random >> 32
            };
            // Include the emission-upper-bound fast path for each comparison
            // alongside the general all-optimal DP cases.
            let (query, reference) = if round == 240 {
                // Conflicting high-quality paired observations have negative
                // row maxima. Gap-free matching those maxima is not optimal:
                // two affine runs can avoid the contradictory middle rows.
                let query = [*b"GG", *b"AC", *b"AC", *b"TT"]
                    .map(|pair| {
                        let observations = pair.map(|base| {
                            RawBaseObservation::new(
                                base,
                                40,
                                crate::mapper::align::ObservationOrientation::AsObserved,
                            )
                        });
                        prepare_likelihoods(&observations)
                    })
                    .to_vec();
                (query, b"GAAT".to_vec())
            } else if round < 3 {
                (
                    vec![[5 * UNIT, 0, 0, 0], [0, 5 * UNIT, 0, 0]],
                    b"AC".to_vec(),
                )
            } else {
                let n = (next() % 4 + 2) as usize;
                let m = (next() % 4 + 2) as usize;
                (
                    (0..n)
                        .map(|_| std::array::from_fn(|_| (next() as i64 % 9 - 5) * UNIT))
                        .collect(),
                    (0..m).map(|_| b"ACGTN"[(next() % 5) as usize]).collect(),
                )
            };
            let n = query.len();
            let comparison = [
                ComparisonPolicy::Dna,
                ComparisonPolicy::Meth(MethConversion::C2T),
                ComparisonPolicy::Meth(MethConversion::G2A),
            ][round % 3];
            let p = AlignmentPolicy {
                comparison,
                substitution_cost: if round == 240 {
                    4 << 32
                } else {
                    4 * UNIT as u64
                },
                gap_open_cost: if round == 240 {
                    5 << 32
                } else {
                    3 * UNIT as u64
                },
                gap_extend_cost: if round == 240 { 1 << 32 } else { UNIT as u64 },
            };
            let mut paths = Vec::new();
            enumerate(
                0,
                0,
                b'M',
                &query,
                &reference,
                p,
                Path {
                    score: 0,
                    coordinates: Vec::new(),
                },
                &mut paths,
            );
            let best = paths.iter().map(|p| p.score).max().unwrap();
            let selected_score = if round % 2 == 0 { best } else { paths[0].score };
            paths.retain(|p| p.score == best);
            multiple_optima += usize::from(paths.len() > 1);
            let mut scratch = FinalizerScratch::new();
            scratch.atoms = query
                .iter()
                .enumerate()
                .map(|(q, &likelihoods)| PreparedAtom {
                    atom: EvidenceAtom::single(RawObservationId::new(
                        crate::input::ReadRole::R1,
                        q,
                    )),
                    likelihoods,
                })
                .collect();
            scratch.reference = reference
                .iter()
                .map(|&b| prepare_reference_base(b))
                .collect();
            let actual = detail_exact_span(&mut scratch, 0, p, selected_score).unwrap();
            assert_eq!(actual.score, best);
            if round == 240 {
                assert_eq!(best, -27_724_969_852);
            }
            let representative: Vec<_> = actual
                .columns
                .iter()
                .filter(|c| c.atom.is_some())
                .map(|c| c.reference_coordinate)
                .collect();
            assert!(paths.iter().any(|p| p.coordinates == representative));
            assert_eq!(
                representative_exact_span(&mut scratch, 0, p, selected_score).unwrap(),
                (best, representative)
            );
            for q in 0..n {
                let expected = paths
                    .iter()
                    .all(|p| p.coordinates[q] == paths[0].coordinates[q])
                    .then_some(paths[0].coordinates[q])
                    .flatten();
                assert_eq!(
                    actual.common_correspondence[q].1, expected,
                    "round {round}, atom {q}"
                );
            }
        }
        assert!(multiple_optima > 20);
    }
}
