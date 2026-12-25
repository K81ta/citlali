use crate::mapper::align::{
    AlignmentPolicy, BaseEvent, ComparisonPolicy, MethConversion, ObservationOrientation,
};
use crate::mapper::emission_table::{EMISSION_SCORE_TABLE, MAX_PHRED};
use crate::mapper::model::AnalysisMode;

const BASE_A: u8 = 0b0001;
const BASE_C: u8 = 0b0010;
const BASE_G: u8 = 0b0100;
const BASE_T: u8 = 0b1000;
const BASE_ALL: u8 = BASE_A | BASE_C | BASE_G | BASE_T;
const STATE_BITS: [u8; 4] = [BASE_A, BASE_C, BASE_G, BASE_T];

pub(super) const LN_TWO: i64 = 2_977_044_472;

fn in_converted_class(scores: [i64; 4], best: i64, conversion: MethConversion) -> bool {
    match conversion {
        MethConversion::C2T => scores[1].max(scores[3]) == best,
        MethConversion::G2A => scores[0].max(scores[2]) == best,
    }
}

/// Give both states of a convertible base the same reward for extending
/// an alignment. Under a uniform background the collapsed letter conveys
/// one bit. A retained C/G that conflicts with the canonical reference
/// still incurs a substitution cost, so it can distinguish competing copies.
fn chemistry_likelihoods(mut scores: [i64; 4], comparison: ComparisonPolicy) -> [i64; 4] {
    let ComparisonPolicy::Meth(conversion) = comparison else {
        return scores;
    };
    let best = scores.into_iter().max().unwrap();
    if best > 0 && in_converted_class(scores, best, conversion) {
        for score in &mut scores {
            *score -= best.min(LN_TWO);
        }
    }
    scores
}

/// A bound on the emission sum, with the aggregate deficits below a two-bit
/// and a one-bit reward. These quantities are additive across query intervals.
#[derive(Clone, Copy, Default)]
pub(super) struct EmissionUpper {
    pub(super) score: i128,
    insertion_deficit: i128,
    insertion_deficit_1bit: i128,
}

const LN_TWO_128: i128 = LN_TWO as i128;
const INSERTION_REWARD: i128 = 2 * LN_TWO_128;

impl EmissionUpper {
    pub(super) fn include(&mut self, emission: i64) {
        let score = i128::from(emission.max(0));
        self.score += score;
        self.insertion_deficit += (INSERTION_REWARD - score).max(0);
        self.insertion_deficit_1bit += (LN_TWO_128 - score).max(0);
    }

    pub(super) fn after(self, first: Self) -> Self {
        Self {
            score: self.score - first.score,
            insertion_deficit: self.insertion_deficit - first.insertion_deficit,
            insertion_deficit_1bit: self.insertion_deficit_1bit - first.insertion_deficit_1bit,
        }
    }
}

/// A path with both an insertion and a deletion pays at least two opens.
/// For any reward R >= 0, inserting i bases also forgoes at least i * R minus
/// the total deficit of all observations below R. Two bits suit bases that
/// distinguish four letters, and one bit suits converted bases, which would
/// otherwise add one bit of deficit each. Use the tightest of these two
/// bounds and the gap-only bound, including equality.
pub(super) fn gap_band(
    n: usize,
    m: usize,
    upper: EmissionUpper,
    score: i64,
    open: u64,
    extend: u64,
) -> (usize, usize) {
    let extend = i128::from(extend);
    let net_insertions = n.saturating_sub(m);
    let paired_budget = upper.score
        - i128::from(score)
        - n.abs_diff(m) as i128 * extend
        - 2 * (i128::from(open) - extend);
    let emission_bound = |reward: i128, deficit: i128| {
        (paired_budget + deficit - net_insertions as i128 * reward) / (2 * extend + reward)
    };
    let pairs = (paired_budget / (2 * extend))
        .min(emission_bound(INSERTION_REWARD, upper.insertion_deficit))
        .min(emission_bound(LN_TWO_128, upper.insertion_deficit_1bit))
        .clamp(0, n.min(m) as i128) as usize;
    (pairs + net_insertions, pairs + m.saturating_sub(n))
}

/// Separate the support for a shared physical base from the support for
/// assigning it to a genomic position. Under the uniform latent-base prior
/// a single base can contribute at most Q32 ln(4) to the latter. The
/// surplus is common to all paths through this physical configuration,
/// including within-source insertions, junctions and unaligned ends.
fn raw_surplus(upper: i64) -> i64 {
    (upper - 2 * LN_TWO).max(0)
}

/// Return the single-position genomic bound and the shared observation's
/// contribution to comparing physical lengths. In fragment order a converted
/// class carries one bit instead of two. With either orientation possible,
/// average the two weights before choosing a placement.
pub(super) fn position_support(scores: [i64; 4], mode: AnalysisMode) -> (i64, i64) {
    let best = scores.into_iter().max().unwrap().max(0);
    let extra = raw_surplus(best);
    let agreement = match mode {
        AnalysisMode::MethDirectional if in_converted_class(scores, best, MethConversion::C2T) => {
            extra / 2
        }
        AnalysisMode::MethPbat if in_converted_class(scores, best, MethConversion::G2A) => {
            extra / 2
        }
        AnalysisMode::Meth => extra * 3 / 4,
        _ => extra,
    };
    (best - extra, agreement)
}

pub(super) fn genomic_likelihoods(mut scores: [i64; 4], comparison: ComparisonPolicy) -> [i64; 4] {
    let common = raw_surplus(*scores.iter().max().unwrap());
    for score in &mut scores {
        *score -= common;
    }
    chemistry_likelihoods(scores, comparison)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct PreparedReferenceBase {
    mask: u8,
}

impl PreparedReferenceBase {
    /// Index into the four canonical emissions plus the unresolved, zero-score class.
    pub(crate) fn score_class(self) -> u8 {
        if is_singleton(self.mask) {
            self.mask.trailing_zeros() as u8
        } else {
            4
        }
    }

    pub(crate) fn score(
        self,
        likelihoods: [i64; 4],
        comparison: ComparisonPolicy,
        substitution_cost: u64,
    ) -> i64 {
        // An unresolved assembly position cannot choose a nucleotide that
        // rewards the observations. It supplies no genomic information.
        if !is_singleton(self.mask) {
            return 0;
        }
        let legal_mask = legal_latent_mask(self.mask, comparison);
        STATE_BITS
            .iter()
            .enumerate()
            .map(|(state, bit)| {
                likelihoods[state]
                    - if legal_mask & *bit != 0 {
                        0
                    } else {
                        substitution_cost as i64
                    }
            })
            .max()
            .expect("validated reference mask has a legal latent state")
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Emission {
    pub(crate) event: BaseEvent,
    pub(crate) score: i64,
}

/// Compute joint latent-state log-likelihoods for validated FASTQ observations
/// belonging to one physical nucleotide (at most two mate observations).
pub(crate) fn prepare_likelihoods(
    observations: &[crate::mapper::align::RawBaseObservation],
) -> [i64; 4] {
    let mut likelihoods = [0_i64; 4];
    for observation in observations {
        debug_assert!(observation.phred <= MAX_PHRED);
        let raw_mask = iupac_mask(observation.raw_base).expect("validated IUPAC observation base");
        let mask = orient_mask(raw_mask, observation.orientation);
        let scores = EMISSION_SCORE_TABLE[usize::from(observation.phred)][usize::from(mask)];
        for (total, score) in likelihoods.iter_mut().zip(scores) {
            *total += score;
        }
    }
    likelihoods
}

/// Prepare a decoded canonical reference IUPAC base for scoring.
pub(crate) fn prepare_reference_base(base: u8) -> PreparedReferenceBase {
    PreparedReferenceBase {
        mask: iupac_mask(base).expect("canonical reference IUPAC base"),
    }
}

pub(super) fn emission_upper(likelihoods: impl IntoIterator<Item = [i64; 4]>) -> EmissionUpper {
    let mut upper = EmissionUpper::default();
    for likelihoods in likelihoods {
        let max_emission = likelihoods.into_iter().max().expect("four latent states");
        upper.include(max_emission);
    }
    upper
}

pub(crate) fn evaluate_likelihoods(
    likelihoods: [i64; 4],
    reference: PreparedReferenceBase,
    policy: AlignmentPolicy,
) -> Emission {
    let legal_mask = legal_latent_mask(reference.mask, policy.comparison);
    let score = reference.score(likelihoods, policy.comparison, policy.substitution_cost);

    let max_likelihood = likelihoods.into_iter().max().expect("four latent states");
    let mut best_mask = 0_u8;
    for (state, bit) in STATE_BITS.iter().enumerate() {
        if likelihoods[state] == max_likelihood {
            best_mask |= *bit;
        }
    }

    let event = if !is_singleton(reference.mask) || !is_singleton(best_mask) {
        BaseEvent::Unresolved
    } else if best_mask & reference.mask != 0 {
        BaseEvent::Exact
    } else if best_mask & legal_mask != 0 {
        BaseEvent::ChemistryConsistent
    } else {
        BaseEvent::OtherSubstitution
    };

    Emission { event, score }
}

pub(crate) fn legal_latent_mask(reference_mask: u8, comparison: ComparisonPolicy) -> u8 {
    match comparison {
        ComparisonPolicy::Dna => reference_mask,
        ComparisonPolicy::Meth(MethConversion::C2T) => {
            reference_mask
                | if reference_mask & BASE_C != 0 {
                    BASE_T
                } else {
                    0
                }
        }
        ComparisonPolicy::Meth(MethConversion::G2A) => {
            reference_mask
                | if reference_mask & BASE_G != 0 {
                    BASE_A
                } else {
                    0
                }
        }
    }
}

pub(crate) fn iupac_mask(base: u8) -> Option<u8> {
    match base.to_ascii_uppercase() {
        b'A' => Some(BASE_A),
        b'C' => Some(BASE_C),
        b'G' => Some(BASE_G),
        b'T' | b'U' => Some(BASE_T),
        b'R' => Some(BASE_A | BASE_G),
        b'Y' => Some(BASE_C | BASE_T),
        b'S' => Some(BASE_C | BASE_G),
        b'W' => Some(BASE_A | BASE_T),
        b'K' => Some(BASE_G | BASE_T),
        b'M' => Some(BASE_A | BASE_C),
        b'B' => Some(BASE_C | BASE_G | BASE_T),
        b'D' => Some(BASE_A | BASE_G | BASE_T),
        b'H' => Some(BASE_A | BASE_C | BASE_T),
        b'V' => Some(BASE_A | BASE_C | BASE_G),
        b'N' => Some(BASE_ALL),
        _ => None,
    }
}

pub(crate) fn orient_mask(mask: u8, orientation: ObservationOrientation) -> u8 {
    match orientation {
        ObservationOrientation::AsObserved => mask,
        ObservationOrientation::ReverseComplement => {
            let mut complemented = 0;
            if mask & BASE_A != 0 {
                complemented |= BASE_T;
            }
            if mask & BASE_C != 0 {
                complemented |= BASE_G;
            }
            if mask & BASE_G != 0 {
                complemented |= BASE_C;
            }
            if mask & BASE_T != 0 {
                complemented |= BASE_A;
            }
            complemented
        }
    }
}

fn is_singleton(mask: u8) -> bool {
    mask != 0 && (mask & (mask - 1)) == 0
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mapper::align::RawBaseObservation;

    fn policy(comparison: ComparisonPolicy) -> AlignmentPolicy {
        AlignmentPolicy {
            substitution_cost: 4 * (1_u64 << 32),
            comparison,
            gap_open_cost: 5 * (1_u64 << 32),
            gap_extend_cost: 1_u64 << 32,
        }
    }

    fn formula_score(phred: u8, mask: u8, latent_state: usize) -> i64 {
        let error = 10_f64.powf(-(f64::from(phred)) / 10.0).min(3.0 / 4.0);
        let mut probability = 0.0;
        for observed_state in 0..4 {
            if mask & (1_u8 << observed_state) == 0 {
                continue;
            }
            probability += if observed_state == latent_state {
                1.0 - error
            } else {
                error / 3.0
            };
        }
        let baseline = f64::from(mask.count_ones()) / 4.0;
        ((1_u64 << 32) as f64 * (probability / baseline).ln()).round() as i64
    }

    fn reference(base: u8) -> PreparedReferenceBase {
        PreparedReferenceBase {
            mask: iupac_mask(base).unwrap(),
        }
    }

    #[test]
    fn embedded_table_matches_generation_formula() {
        for phred in 0..=MAX_PHRED {
            for mask in 1_u8..=BASE_ALL {
                for (latent_state, &actual) in EMISSION_SCORE_TABLE[usize::from(phred)]
                    [usize::from(mask)]
                .iter()
                .enumerate()
                {
                    assert_eq!(
                        actual,
                        formula_score(phred, mask, latent_state),
                        "Q={phred} mask={mask:#06b} state={latent_state}"
                    );
                }
            }
        }
    }

    #[test]
    fn q0_q1_and_n_are_zero_evidence() {
        for phred in [0_u8, 1] {
            for mask in 1_u8..=BASE_ALL {
                assert_eq!(
                    EMISSION_SCORE_TABLE[usize::from(phred)][usize::from(mask)],
                    [0; 4]
                );
            }
        }
        for phred in 0..=MAX_PHRED {
            assert_eq!(
                EMISSION_SCORE_TABLE[usize::from(phred)][usize::from(BASE_ALL)],
                [0; 4]
            );
        }
    }

    #[test]
    fn observations_share_one_latent_state_likelihood_vector() {
        let observations = [
            RawBaseObservation::new(b'A', 40, ObservationOrientation::AsObserved),
            RawBaseObservation::new(b'C', 20, ObservationOrientation::AsObserved),
        ];
        let prepared = prepare_likelihoods(&observations);
        for (state, &actual) in prepared.iter().enumerate() {
            assert_eq!(
                actual,
                EMISSION_SCORE_TABLE[40][usize::from(BASE_A)][state]
                    + EMISSION_SCORE_TABLE[20][usize::from(BASE_C)][state]
            );
        }
    }

    #[test]
    fn q0_is_unresolved_with_zero_mapping_base_score() {
        let observations = [RawBaseObservation::new(
            b'A',
            0,
            ObservationOrientation::AsObserved,
        )];
        let prepared = prepare_likelihoods(&observations);
        let emission =
            evaluate_likelihoods(prepared, reference(b'A'), policy(ComparisonPolicy::Dna));
        assert_eq!(emission.score, 0);
        assert_eq!(emission.event, BaseEvent::Unresolved);
    }

    #[test]
    fn shared_substitution_is_charged_once_after_joint_observation_likelihood() {
        let obs = RawBaseObservation::new(b'T', 40, ObservationOrientation::AsObserved);
        let one = prepare_likelihoods(&[obs]);
        let two = prepare_likelihoods(&[obs, obs]);
        let p = policy(ComparisonPolicy::Dna);
        let single = reference(b'C').score(one, p.comparison, p.substitution_cost);
        let joint = reference(b'C').score(two, p.comparison, p.substitution_cost);
        assert_eq!(joint, 2 * single + p.substitution_cost as i64);
        assert_eq!(
            reference(b'C').score(
                two,
                ComparisonPolicy::Meth(MethConversion::C2T),
                p.substitution_cost
            ),
            two[3]
        );
    }

    #[test]
    fn raw_iupac_keeps_observation_likelihood_semantics() {
        let observations = [RawBaseObservation::new(
            b'R',
            30,
            ObservationOrientation::AsObserved,
        )];
        let prepared = prepare_likelihoods(&observations);
        let emission =
            evaluate_likelihoods(prepared, reference(b'A'), policy(ComparisonPolicy::Dna));
        assert!(emission.score > 0);
        assert_eq!(emission.event, BaseEvent::Unresolved);
    }

    #[test]
    fn unresolved_reference_supplies_no_genomic_information() {
        let observations = [
            RawBaseObservation::new(b'A', 40, ObservationOrientation::AsObserved),
            RawBaseObservation::new(b'C', 40, ObservationOrientation::AsObserved),
        ];
        for group in [&observations[..1], &observations[..]] {
            let likelihoods = prepare_likelihoods(group);
            for comparison in [
                ComparisonPolicy::Dna,
                ComparisonPolicy::Meth(MethConversion::C2T),
                ComparisonPolicy::Meth(MethConversion::G2A),
            ] {
                for &base in b"NRYSWKMBDHV" {
                    let emission =
                        evaluate_likelihoods(likelihoods, reference(base), policy(comparison));
                    assert_eq!(
                        emission,
                        Emission {
                            score: 0,
                            event: BaseEvent::Unresolved
                        }
                    );
                }
            }
        }
    }

    #[test]
    fn meth_c_t_and_g_a_have_equal_placement_score() {
        for (comparison, first_base, second_base, canonical) in [
            (
                ComparisonPolicy::Meth(MethConversion::C2T),
                b'C',
                b'T',
                b'C',
            ),
            (
                ComparisonPolicy::Meth(MethConversion::G2A),
                b'G',
                b'A',
                b'G',
            ),
        ] {
            let first_obs = [RawBaseObservation::new(
                first_base,
                40,
                ObservationOrientation::AsObserved,
            )];
            let second_obs = [RawBaseObservation::new(
                second_base,
                40,
                ObservationOrientation::AsObserved,
            )];
            let first = prepare_likelihoods(&first_obs);
            let second = prepare_likelihoods(&second_obs);
            let first = evaluate_likelihoods(first, reference(canonical), policy(comparison));
            let second = evaluate_likelihoods(second, reference(canonical), policy(comparison));
            assert_eq!(first.score, second.score);
            assert_eq!(first.event, BaseEvent::Exact);
            assert_eq!(second.event, BaseEvent::ChemistryConsistent);
        }
    }

    const COMPARISONS: [ComparisonPolicy; 3] = [
        ComparisonPolicy::Dna,
        ComparisonPolicy::Meth(MethConversion::C2T),
        ComparisonPolicy::Meth(MethConversion::G2A),
    ];
    /// Substitution, gap-open and gap-extension costs: the mapper's costs, and
    /// cheap ones under which short spans also have competitive mixed gaps.
    const COSTS: [(u64, u64, u64); 3] = [
        (5 << 32, 7 << 32, 1 << 30),
        (5 << 32, 1 << 31, 1 << 30),
        (4 << 32, 1 << 29, 1 << 29),
    ];

    fn random(state: &mut u64, n: usize) -> usize {
        *state ^= *state << 13;
        *state ^= *state >> 7;
        *state ^= *state << 17;
        (*state % n as u64) as usize
    }

    fn genomic(observations: &[(u8, u8)], comparison: ComparisonPolicy) -> [i64; 4] {
        let observations: Vec<_> = observations
            .iter()
            .map(|&(base, phred)| {
                RawBaseObservation::new(base, phred, ObservationOrientation::AsObserved)
            })
            .collect();
        genomic_likelihoods(prepare_likelihoods(&observations), comparison)
    }

    /// The bound without the one-bit reward.
    fn two_bit_only(upper: EmissionUpper) -> EmissionUpper {
        EmissionUpper {
            insertion_deficit_1bit: i128::MAX / 2,
            ..upper
        }
    }

    /// The best score of any global affine path for each number of inserted
    /// bases, which also fixes the number of deleted bases. No band applies.
    fn best_by_insertions(
        query: &[[i64; 4]],
        reference: &[u8],
        comparison: ComparisonPolicy,
        (substitution, open, extend): (u64, u64, u64),
    ) -> Vec<Option<i64>> {
        let (n, m) = (query.len(), reference.len());
        let (open, extend) = (open as i64, extend as i64);
        // Cells hold the best match, insertion and deletion states.
        let mut table = vec![[None::<i64>; 3]; (n + 1) * (m + 1) * (n + 1)];
        let at = |i: usize, j: usize, inserted: usize| (i * (m + 1) + j) * (n + 1) + inserted;
        table[0][0] = Some(0);
        let best = |cell: [Option<i64>; 3]| cell.into_iter().flatten().max();
        let gap = |cell: [Option<i64>; 3], state: usize| {
            best(cell)
                .map(|score| score - open)
                .max(cell[state].map(|score| score - extend))
        };
        for i in 0..=n {
            for j in 0..=m {
                for inserted in 0..=i {
                    if (i, j) == (0, 0) {
                        continue;
                    }
                    let matched = (i > 0 && j > 0)
                        .then(|| best(table[at(i - 1, j - 1, inserted)]))
                        .flatten()
                        .map(|score| {
                            let base = prepare_reference_base(reference[j - 1]);
                            score + base.score(query[i - 1], comparison, substitution)
                        });
                    let insertion = (i > 0 && inserted > 0)
                        .then(|| gap(table[at(i - 1, j, inserted - 1)], 1))
                        .flatten();
                    let deletion = (j > 0)
                        .then(|| gap(table[at(i, j - 1, inserted)], 2))
                        .flatten();
                    table[at(i, j, inserted)] = [matched, insertion, deletion];
                }
            }
        }
        (0..=n)
            .map(|inserted| best(table[at(n, m, inserted)]))
            .collect()
    }

    #[derive(Default)]
    struct BandCases {
        narrowed: usize,
        attained: usize,
        optimal_with_insertion: usize,
        optimal_with_deletion: usize,
        optimal_with_both: usize,
    }

    /// If a path is optimal or tied for the optimum, its score is the one that
    /// sets the band. Requiring every path to fit the band of its own score
    /// covers all of these paths, and also those above a lower known score.
    fn assert_band_keeps_paths(
        query: &[[i64; 4]],
        reference: &[u8],
        comparison: ComparisonPolicy,
        costs: (u64, u64, u64),
        cases: &mut BandCases,
    ) {
        let (n, m) = (query.len(), reference.len());
        let upper = emission_upper(query.iter().copied());
        let scores = best_by_insertions(query, reference, comparison, costs);
        let optimum = scores.iter().flatten().copied().max().unwrap();
        for (insertions, score) in scores.iter().enumerate() {
            let &Some(score) = score else { continue };
            let deletions = insertions + m - n;
            let band = gap_band(n, m, upper, score, costs.1, costs.2);
            assert!(
                insertions <= band.0 && deletions <= band.1,
                "{comparison:?} {costs:?} {query:?} {reference:?} \
                 {insertions} insertions, {deletions} deletions, band {band:?}"
            );
            let wider = gap_band(n, m, two_bit_only(upper), score, costs.1, costs.2);
            assert!(band.0 <= wider.0 && band.1 <= wider.1);
            if band != wider {
                cases.narrowed += 1;
                cases.attained += usize::from(band == (insertions, deletions));
            }
            if score == optimum {
                cases.optimal_with_insertion += usize::from(insertions > 0);
                cases.optimal_with_deletion += usize::from(deletions > 0);
                cases.optimal_with_both += usize::from(insertions > 0 && deletions > 0);
            }
        }
    }

    impl BandCases {
        fn assert_covered(&self, comparison: ComparisonPolicy) {
            assert!(self.optimal_with_insertion > 0, "{comparison:?}");
            assert!(self.optimal_with_deletion > 0, "{comparison:?}");
            assert!(self.optimal_with_both > 0, "{comparison:?}");
            if comparison != ComparisonPolicy::Dna {
                assert!(self.narrowed > 0, "{comparison:?}");
                assert!(self.attained > 0, "{comparison:?}");
            }
        }
    }

    #[test]
    fn gap_band_keeps_every_optimal_path_of_all_short_spans() {
        const MAX: usize = 3;
        let words = |alphabet: usize| {
            (1..=MAX as u32).flat_map(move |length| {
                (0..alphabet.pow(length)).map(move |word| {
                    (0..length)
                        .map(|k| word / alphabet.pow(k) % alphabet)
                        .collect::<Vec<_>>()
                })
            })
        };
        for comparison in COMPARISONS {
            // The four letters at a high and at a low quality.
            let atoms: [_; 8] = std::array::from_fn(|atom| {
                genomic(&[(b"ACGT"[atom % 4], [40, 3][atom / 4])], comparison)
            });
            let mut cases = BandCases::default();
            for query in words(atoms.len()) {
                let query: Vec<_> = query.into_iter().map(|atom| atoms[atom]).collect();
                for reference in words(4) {
                    let reference: Vec<_> = reference.into_iter().map(|b| b"ACGT"[b]).collect();
                    for costs in COSTS {
                        assert_band_keeps_paths(&query, &reference, comparison, costs, &mut cases);
                    }
                }
            }
            cases.assert_covered(comparison);
        }
    }

    #[test]
    fn gap_band_keeps_every_optimal_path_of_random_spans() {
        let mut state = 0x9e37_79b9_7f4a_7c15;
        for comparison in COMPARISONS {
            let mut cases = BandCases::default();
            for round in 0..600 {
                let length = 8 + random(&mut state, 25);
                // Few letters make repeats, whose gaps have many placements.
                let letters = 2 + random(&mut state, 3);
                let reference: Vec<u8> = (0..length)
                    .map(|_| b"CTGA"[random(&mut state, letters)])
                    .collect();
                let mut bases = reference.clone();
                for _ in 0..random(&mut state, 4) {
                    let at = random(&mut state, bases.len());
                    let size = 1 + random(&mut state, 3);
                    match random(&mut state, 3) {
                        0 => bases[at] = b"ACGT"[random(&mut state, 4)],
                        1 => {
                            let inserted: Vec<_> =
                                (0..size).map(|_| b"ACGT"[random(&mut state, 4)]).collect();
                            bases.splice(at..at, inserted);
                        }
                        _ => {
                            let end = (at + size).min(bases.len());
                            if end - at < bases.len() {
                                bases.drain(at..end);
                            }
                        }
                    }
                }
                let query: Vec<_> = bases
                    .into_iter()
                    .map(|base| {
                        let converted = random(&mut state, 4) != 0;
                        let base = match (comparison, base) {
                            (ComparisonPolicy::Meth(MethConversion::C2T), b'C') if converted => {
                                b'T'
                            }
                            (ComparisonPolicy::Meth(MethConversion::G2A), b'G') if converted => {
                                b'A'
                            }
                            _ => base,
                        };
                        // One or two mates, sometimes with a poor quality.
                        let mates = 1 + random(&mut state, 2);
                        let observations: Vec<_> = (0..mates)
                            .map(|_| (base, [0, 3, 12, 30, 40, 40][random(&mut state, 6)]))
                            .collect();
                        genomic(&observations, comparison)
                    })
                    .collect();
                let costs = COSTS[round % COSTS.len()];
                assert_band_keeps_paths(&query, &reference, comparison, costs, &mut cases);
            }
            cases.assert_covered(comparison);
        }
    }

    #[test]
    fn one_bit_reward_narrows_the_band_of_converted_spans() {
        let (_, open, extend) = COSTS[0];
        for (comparison, pattern) in [
            (ComparisonPolicy::Meth(MethConversion::C2T), b"TA"),
            (ComparisonPolicy::Meth(MethConversion::G2A), b"AT"),
        ] {
            // Half of the 150 bases belong to the converted class.
            let upper =
                emission_upper((0..150).map(|i| genomic(&[(pattern[i % 2], 40)], comparison)));
            for (nats, before, after) in [(20, 13, 5), (30, 33, 13), (40, 41, 22)] {
                let score = upper.score as i64 - (nats << 32);
                let band = |upper| gap_band(150, 150, upper, score, open, extend);
                assert_eq!(band(two_bit_only(upper)), (before, before), "{nats} nats");
                assert_eq!(band(upper), (after, after), "{nats} nats");
            }
        }
        // Unconverted bases carry two bits, so the two-bit reward stays tighter.
        let upper =
            emission_upper((0..150).map(|i| genomic(&[(b"AT"[i % 2], 40)], ComparisonPolicy::Dna)));
        let score = upper.score as i64 - (40 << 32);
        assert_eq!(
            gap_band(150, 150, upper, score, open, extend),
            gap_band(150, 150, two_bit_only(upper), score, open, extend)
        );
    }
}
