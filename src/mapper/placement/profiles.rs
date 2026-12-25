//! Shared raw likelihoods and owner-derived physical relation projections.
use super::*;
use crate::mapper::align::MethConversion;
use crate::mapper::evidence::{raw_likelihood, raw_likelihood_upper, RawObservationId};
struct RawProfile {
    id: RawObservationId,
    likelihood: [i64; 4],
}
impl RawProfile {
    fn new(evidence: FragmentEvidenceView<'_, '_>, role: ReadRole, offset: usize) -> Self {
        let id = RawObservationId::new(role, offset);
        let likelihood = raw_likelihood(evidence, id);
        Self { id, likelihood }
    }

    fn upper(&self) -> Cost {
        raw_likelihood_upper(self.likelihood)
    }
}

/// Raw geometry remains distinct until the selected correspondence is finalized.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum RelationKey {
    SingleEnd,
    Separated,
    Overlap { raw_fragment_length: usize },
}
#[derive(Default, Clone, Copy)]
pub(super) struct OverlapSupport {
    pub upper: Cost,
    pub agreement: Cost,
}

pub(super) struct Profiles<'a> {
    raw: [Vec<RawProfile>; 2],
    pub(super) evidence: FragmentEvidenceView<'a, 'a>,
    pub maximum: Cost,
}
pub(super) struct Relation {
    pub key: FragmentRelation,
    pub identity: RelationKey,
    pub length: usize,
    pub boundary: Option<usize>,
    trim: Option<crate::fragment::FragmentEndMask>,
}
impl Relation {
    pub(super) fn retains(&self, role: ReadRole, offset: usize) -> bool {
        self.trim
            .is_none_or(|mask| mask.retains(role, offset as u64))
    }

    /// A gap across the unobserved middle has no measured insert length.
    pub(super) fn observed_junction(&self, start: usize, end: usize) -> bool {
        start > 0 && end < self.length && !self.boundary.is_some_and(|b| (start..=end).contains(&b))
    }
}

impl<'a> Profiles<'a> {
    pub fn workspace_bytes(n: usize) -> usize {
        n.saturating_mul(std::mem::size_of::<RawProfile>())
    }
    pub fn new(evidence: FragmentEvidenceView<'a, 'a>) -> Self {
        let mut raw = [Vec::new(), Vec::new()];
        let mut maximum: Cost = 0;
        for role in ReadRole::ALL {
            let offsets = evidence.template_offsets(role);
            raw[role.index()].reserve_exact(offsets.len());
            for offset in offsets {
                let profile = RawProfile::new(evidence, role, offset);
                maximum += profile.upper();
                raw[role.index()].push(profile);
            }
        }
        Self {
            raw,
            maximum,
            evidence,
        }
    }
    pub fn len(&self) -> usize {
        self.raw[0].len() + self.raw[1].len()
    }
    pub fn basic_key(&self) -> RelationKey {
        if let Some(raw_fragment_length) = self.evidence.physical_overlap() {
            RelationKey::Overlap {
                raw_fragment_length,
            }
        } else if self.raw[1].is_empty() {
            RelationKey::SingleEnd
        } else {
            RelationKey::Separated
        }
    }
    pub fn raw_read_length(&self, role: ReadRole) -> usize {
        self.evidence
            .read(role)
            .map_or(0, |read| read.sequence().len())
    }
    pub fn overlap_lengths(
        &self,
        raw_a: usize,
        raw_b: usize,
        delta: i128,
        slack: usize,
    ) -> std::ops::Range<usize> {
        let end = self.raw_read_length(ReadRole::R1) + self.raw_read_length(ReadRole::R2);
        // Reference consumption can differ from physical consumption by the
        // fixed domain's costly gap allowance. This support interval is set
        // before either best or distinct-identity search, not from a score
        // obtained by mapping the mates separately.
        let base = delta + raw_a as i128 + raw_b as i128 + 1;
        let minimum = raw_a.max(raw_b) as i128 + 1;
        // The fragment owner retains contiguous raw physical slots before
        // provenance masking. F below the raw read sum has no unobserved
        // middle, so these anchors project to raw_a and F - 1 - raw_b.
        (base - slack as i128).max(minimum).min(end as i128) as usize
            ..(base + slack as i128 + 1).max(minimum).min(end as i128) as usize
    }
    pub fn relation(&self, identity: RelationKey) -> Relation {
        let left = self.raw[0].len();
        let right = self.raw[1].len();
        let (key, length, boundary) = match identity {
            RelationKey::SingleEnd => (FragmentRelation::SingleEnd, left, None),
            RelationKey::Separated => (
                FragmentRelation::Separated,
                left + right,
                (left > 0 && right > 0).then_some(left),
            ),
            RelationKey::Overlap {
                raw_fragment_length,
            } => (
                FragmentRelation::Overlap {
                    r2_start_r1_index: raw_fragment_length.saturating_sub(right),
                },
                raw_fragment_length,
                None,
            ),
        };
        Relation {
            key,
            identity,
            length,
            boundary,
            trim: self.evidence.has_end_trim().then(|| {
                self.evidence.trim_mask(match identity {
                    RelationKey::Overlap {
                        raw_fragment_length,
                    } => Some(raw_fragment_length),
                    _ => None,
                })
            }),
        }
    }

    fn indices(&self, r: &Relation, q: usize) -> [Option<usize>; 2] {
        crate::fragment::observation_offsets(q, r.length, [self.raw[0].len(), self.raw[1].len()])
    }

    /// Retain the same raw observation when testing a different physical overlap.
    pub(super) fn seed_position(
        &self,
        basic: &Relation,
        target: &Relation,
        position: usize,
        role: Option<ReadRole>,
    ) -> Option<usize> {
        if target.identity == basic.identity {
            return Some(position);
        }
        let RelationKey::Overlap {
            raw_fragment_length,
        } = target.identity
        else {
            return None;
        };
        let role = role?;
        let raw = self.indices(basic, position)[role.index()]?;
        target
            .retains(role, raw)
            .then(|| crate::fragment::physical_position(role, raw, raw_fragment_length))
            .flatten()
    }

    pub fn atom(&self, r: &Relation, q: usize) -> EvidenceAtom {
        match self.indices(r, q) {
            [Some(a), Some(b)] => EvidenceAtom::pair(self.raw[0][a].id, self.raw[1][b].id),
            [Some(a), None] => EvidenceAtom::single(self.raw[0][a].id),
            [None, Some(b)] => EvidenceAtom::single(self.raw[1][b].id),
            _ => unreachable!("relation covers its atoms"),
        }
    }
    /// Number of raw observations, whatever part of the reads is used.
    pub(super) fn raw_length(&self) -> usize {
        ReadRole::ALL
            .map(|role| self.raw_read_length(role))
            .iter()
            .sum()
    }
    /// The raw observations at a position, counted through both reads.
    pub(super) fn raw_indices(&self, r: &Relation, q: usize) -> impl Iterator<Item = usize> {
        let second = self.raw_read_length(ReadRole::R1);
        self.atom(r, q)
            .observations()
            .map(move |id| match id.mate() {
                ReadRole::R1 => id.raw_offset(),
                ReadRole::R2 => second + id.raw_offset(),
            })
    }
    pub(super) fn seed_supported(
        &self,
        windows: &CandidateWindows,
        relation: &Relation,
        position: usize,
    ) -> bool {
        self.atom(relation, position)
            .observations()
            .any(|id| relation.retains(id.mate(), id.raw_offset()) && windows.supports(id))
    }

    fn placement_likelihood(&self, relation: &Relation, mate: usize, index: usize) -> [i64; 4] {
        if !relation.retains(ReadRole::ALL[mate], index) {
            return [0; 4];
        }
        self.raw[mate][index].likelihood
    }

    pub fn likelihood(&self, r: &Relation, q: usize, orientation: GenomicOrientation) -> [i64; 4] {
        let mut p = [0; 4];
        let indices = self.indices(r, q);
        for (m, index) in indices.into_iter().enumerate() {
            if let Some(i) = index {
                for (out, x) in p.iter_mut().zip(self.placement_likelihood(r, m, i)) {
                    *out += x;
                }
            }
        }
        if orientation == GenomicOrientation::Reverse {
            p.reverse();
        }
        p
    }
    /// The likelihood of an atom if the observations in `swapped`, which is
    /// sorted, had been read in the other state of a convertible base. The
    /// conversion is that of the fragment strand.
    pub fn likelihood_swapping(
        &self,
        r: &Relation,
        q: usize,
        orientation: GenomicOrientation,
        fragment_conversion: MethConversion,
        swapped: &[RawObservationId],
    ) -> [i64; 4] {
        let mut p = [0; 4];
        for (m, index) in self.indices(r, q).into_iter().enumerate() {
            let Some(i) = index else { continue };
            let mut read = self.placement_likelihood(r, m, i);
            if swapped.binary_search(&self.raw[m][i].id).is_ok() {
                match fragment_conversion {
                    MethConversion::C2T => read.swap(1, 3),
                    MethConversion::G2A => read.swap(0, 2),
                }
            }
            for (out, x) in p.iter_mut().zip(read) {
                *out += x;
            }
        }
        if orientation == GenomicOrientation::Reverse {
            p.reverse();
        }
        p
    }
    pub fn upper(&self, r: &Relation, q: usize) -> i64 {
        self.likelihood(r, q, GenomicOrientation::Forward)
            .into_iter()
            .max()
            .unwrap()
            .max(0)
    }
    pub fn retained(&self, relation: &Relation, q: usize) -> bool {
        relation.trim.is_none_or(|mask| {
            self.atom(relation, q)
                .observations()
                .any(|raw| mask.retains(raw.mate(), raw.raw_offset() as u64))
        })
    }

    pub fn genomic_likelihoods(
        &self,
        r: &Relation,
        q: usize,
        orientation: GenomicOrientation,
        comparison: ComparisonPolicy,
    ) -> [i64; 4] {
        crate::mapper::alignment_semantics::genomic_likelihoods(
            self.likelihood(r, q, orientation),
            comparison,
        )
    }
    /// Physical-length upper bounds are indexed by raw fragment length F.
    /// Raw observations contribute for F > raw_offset. A paired observation
    /// changes exactly one bound, F = R1_offset + R2_offset + 1. The
    /// reference-supported lengths arrive in strictly increasing order.
    pub(super) fn overlap_support(
        &self,
        lengths: impl Iterator<Item = usize>,
    ) -> Vec<OverlapSupport> {
        let limit = self
            .raw_read_length(ReadRole::R1)
            .saturating_add(self.raw_read_length(ReadRole::R2));
        let mut bounds = vec![OverlapSupport::default(); limit];
        let mut counted = [0; 2];
        let mut single = [0; 2];
        let [left, right] = self.raw.each_ref().map(Vec::as_slice);
        for length in lengths {
            let trim = self
                .evidence
                .has_end_trim()
                .then(|| self.evidence.trim_mask(Some(length)));
            // As the fragment grows, the 5′ boundary is fixed and the 3′
            // boundary can only advance. Extend each mate's sum once across
            // newly retained observations, even if some lengths were skipped.
            let [a, b] = ReadRole::ALL.map(|role| {
                let m = role.index();
                let end = length.min(self.raw[m].len());
                let kept = trim.map_or(0..end, |mask| {
                    let r = mask.range(role);
                    (r.start as usize).min(end)..(r.end as usize).min(end)
                });
                single[m] += self.raw[m][counted[m].max(kept.start)..kept.end]
                    .iter()
                    .map(RawProfile::upper)
                    .sum::<Cost>();
                counted[m] = kept.end;
                kept
            });
            bounds[length].upper = single.iter().sum();
            // Replace the two individual bounds by their joint score only
            // where both retained intervals cover the same physical position.
            for i in a.start.max(length - b.end)..a.end.min(length - b.start) {
                let first = &left[i];
                let second = &right[length - 1 - i];
                let first_upper = first.upper();
                let second_upper = second.upper();
                let joint = (0..4)
                    .map(|base| {
                        Cost::from(first.likelihood[base]) + Cost::from(second.likelihood[base])
                    })
                    .max()
                    .unwrap();
                bounds[length].upper += joint.max(0) - first_upper - second_upper;
                // Incremental likelihood supplied by the second observation
                // when both reads constrain the same latent nucleotide.
                bounds[length].agreement += joint - first_upper.max(second_upper);
            }
        }
        bounds
    }
    pub fn relation_upper(&self, r: &Relation) -> Cost {
        (0..r.length).map(|q| Cost::from(self.upper(r, q))).sum()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
    use crate::input::{FastqInput, InputReader};
    use crate::mapper::evidence::can_exceed_floor;

    #[test]
    fn candidate_and_finalized_trim_leave_the_observation_of_the_other_mate() {
        let dir = tempfile::tempdir().unwrap();
        let r1 = dir.path().join("r1.fq");
        let r2 = dir.path().join("r2.fq");
        std::fs::write(&r1, b"@pair/1\nAACCGATT\n+\nIIIIIIII\n").unwrap();
        std::fs::write(&r2, b"@pair/2\nACGTTTCC\n+\nIIIIIIII\n").unwrap();
        let batch = InputReader::new(vec![FastqInput::paired(&r1, &r2)], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
            .with_trim_lengths_3p([2, 0], crate::fragment::End3p::Read)
            .interpret(raw)
            .unwrap();
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        assert_eq!(evidence.physical_overlap(), None);
        let profiles = Profiles::new(evidence);
        let separated = profiles.relation(RelationKey::Separated);
        assert_ne!(
            profiles.likelihood(&separated, 5, GenomicOrientation::Forward),
            [0; 4]
        );
        assert_eq!(
            profiles.likelihood(&separated, 6, GenomicOrientation::Forward),
            [0; 4]
        );

        let overlap = profiles.relation(RelationKey::Overlap {
            raw_fragment_length: 6,
        });
        let chosen = evidence.resolved_interpretation(6);
        let resolved = FragmentEvidenceView::new(raw, &chosen);
        assert_eq!(resolved.template_offsets(ReadRole::R1), 0..6);
        assert!(resolved.mapping_eligible(ReadRole::R1, 3));
        assert!(!resolved.mapping_eligible(ReadRole::R1, 4));
        assert!(resolved.mapping_eligible(ReadRole::R2, 1));
        // Only R2 counts where the 3′ end of R1 is trimmed.
        assert_eq!(
            profiles.likelihood(&overlap, 4, GenomicOrientation::Forward),
            profiles.raw[1][1].likelihood,
        );
        assert!((0..6).all(|q| profiles.retained(&overlap, q)));
        assert_ne!(
            profiles.likelihood(&overlap, 3, GenomicOrientation::Forward),
            profiles.raw[1][2].likelihood,
        );
        assert_eq!(
            profiles.overlap_support(6..7)[6].upper,
            profiles.relation_upper(&overlap)
        );

        // Candidate scoring and finalization after resolving the fragment
        // must use exactly the same 3′ boundaries.
        let finalized = Profiles::new(resolved);
        let fixed = finalized.relation(finalized.basic_key());
        for q in 0..fixed.length {
            assert_eq!(
                profiles.likelihood(&overlap, q, GenomicOrientation::Forward),
                finalized.likelihood(&fixed, q, GenomicOrientation::Forward),
            );
        }
    }

    #[test]
    fn overlap_bounds_match_direct_scoring_for_each_candidate_mask() {
        use crate::fragment::End3p;

        let dir = tempfile::tempdir().unwrap();
        let r1 = dir.path().join("r1.fq");
        let r2 = dir.path().join("r2.fq");
        std::fs::write(&r1, b"@p/1\nAATGCRACTGCA\n+\nII$II!IIIIII\n").unwrap();
        std::fs::write(&r2, b"@p/2\nGGAATNCGT\n+\nIIIIII$II\n").unwrap();
        let mut reader = InputReader::new(vec![FastqInput::paired(r1, r2)], 4096).unwrap();
        let batch = reader.next_batch().unwrap().unwrap();
        let raw = batch.fragment(0).unwrap();
        for (five, three) in [([0, 0], [0, 0]), ([2, 1], [4, 3]), ([0, 10], [3, 0])] {
            for origin in [End3p::Read, End3p::Fragment] {
                let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
                    .with_primer_lengths(five)
                    .with_trim_lengths_3p(three, origin)
                    .interpret(raw)
                    .unwrap();
                let profiles = Profiles::new(FragmentEvidenceView::new(raw, &interpretation));
                let lengths = (1..profiles.len()).filter(|n| n % 4 != 2);
                let support = profiles.overlap_support(lengths.clone());
                for length in lengths {
                    let bound = support[length];
                    let r = profiles.relation(RelationKey::Overlap {
                        raw_fragment_length: length,
                    });
                    let mut agreement = 0;
                    for q in 0..length {
                        let joint = profiles
                            .likelihood(&r, q, GenomicOrientation::Forward)
                            .into_iter()
                            .max()
                            .unwrap();
                        let single = profiles
                            .indices(&r, q)
                            .into_iter()
                            .enumerate()
                            .filter_map(|(m, i)| {
                                Some(
                                    profiles
                                        .placement_likelihood(&r, m, i?)
                                        .into_iter()
                                        .max()
                                        .unwrap(),
                                )
                            })
                            .max()
                            .unwrap();
                        agreement += Cost::from(joint - single);
                    }
                    assert_eq!(
                        (bound.upper, bound.agreement),
                        (profiles.relation_upper(&r), agreement),
                        "{origin:?}, {five:?}, {three:?}, F={length}"
                    );
                }
            }
        }
    }

    #[test]
    fn piece_intervals_and_seed_positions_match_the_raw_observation_walk() {
        let dir = tempfile::tempdir().unwrap();
        let r1 = dir.path().join("r1.fq");
        let r2 = dir.path().join("r2.fq");
        std::fs::write(&r1, b"@pair/1\nAACCG\n+\nIIIII\n").unwrap();
        std::fs::write(&r2, b"@pair/2\nTTTTCCCG\n+\nIIIIIIII\n").unwrap();

        for source in [FastqInput::single(&r1), FastqInput::paired(&r1, &r2)] {
            let batch = InputReader::new(vec![source], 4096)
                .unwrap()
                .next_batch()
                .unwrap()
                .unwrap();
            let raw = batch.fragment(0).unwrap();
            let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
                .with_primer_lengths([1, 0])
                .interpret(raw)
                .unwrap();
            let evidence = FragmentEvidenceView::new(raw, &interpretation);
            if evidence.read(ReadRole::R2).is_some() {
                check(evidence, RelationKey::Separated);
                // A known short insert trims both template prefixes before profiling.
                let chosen = evidence.resolved_interpretation(3);
                check(
                    FragmentEvidenceView::new(raw, &chosen),
                    RelationKey::Overlap {
                        raw_fragment_length: 3,
                    },
                );
            } else {
                check(evidence, RelationKey::SingleEnd);
            }
        }

        fn check(evidence: FragmentEvidenceView<'_, '_>, basic_key: RelationKey) {
            let profiles = Profiles::new(evidence);
            assert_eq!(profiles.basic_key(), basic_key);
            let basic = profiles.relation(basic_key);
            let mut keys = vec![basic.identity];
            if basic.identity == RelationKey::Separated {
                keys.extend(
                    (1..basic.length).map(|raw_fragment_length| RelationKey::Overlap {
                        raw_fragment_length,
                    }),
                );
            }
            for key in keys {
                let target = profiles.relation(key);
                for end in 0..=target.length {
                    for start in 0..=end {
                        for role in ReadRole::ALL {
                            let mut expected: Vec<_> = (start..end)
                                .flat_map(|q| profiles.atom(&target, q).observations())
                                .filter(|id| id.mate() == role)
                                .map(|id| id.raw_offset())
                                .collect();
                            expected.sort_unstable();
                            let offsets: Vec<_> = evidence
                                .observation_interval(role, start..end, target.length)
                                .into_iter()
                                .flatten()
                                .collect();
                            assert_eq!(offsets, expected, "{key:?} {role:?} {start}..{end}");
                        }
                    }
                }
                for q in 0..basic.length {
                    for role in [None, Some(ReadRole::R1), Some(ReadRole::R2)] {
                        let expected = if key == basic.identity {
                            Some(q)
                        } else {
                            profiles
                                .atom(&basic, q)
                                .observations()
                                .find(|id| Some(id.mate()) == role)
                                .and_then(|raw| {
                                    (0..target.length).find(|&p| {
                                        // This fixture trims the first base of R1 only.
                                        (p != 0 || raw.mate() == ReadRole::R2)
                                            && profiles
                                                .atom(&target, p)
                                                .observations()
                                                .any(|id| id == raw)
                                    })
                                })
                        };
                        assert_eq!(
                            profiles.seed_position(&basic, &target, q, role),
                            expected,
                            "{key:?} {role:?} {q}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn reference_displacement_keeps_fixed_indel_slack_and_owner_short_insert_projection() {
        let temp = tempfile::tempdir().unwrap();
        let r1 = temp.path().join("r1.fq");
        let r2 = temp.path().join("r2.fq");
        std::fs::write(&r1, b"@pair/1\nAACCGGTTACGA\n+\nIIIIIIIIIIII\n").unwrap();
        std::fs::write(&r2, b"@pair/2\nTTTTCCCCGGGG\n+\nIIIIIIIIIIII\n").unwrap();
        let mut reader = InputReader::new(vec![FastqInput::paired(r1, r2)], 4096).unwrap();
        let batch = reader.next_batch().unwrap().unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
            .interpret(raw)
            .unwrap();
        let profiles = Profiles::new(FragmentEvidenceView::new(raw, &interpretation));
        let limit = i64::try_from(profiles.maximum).unwrap();
        assert!(can_exceed_floor(profiles.evidence, limit - 1));
        assert!(!can_exceed_floor(profiles.evidence, limit));
        assert!(!can_exceed_floor(profiles.evidence, limit + 1));
        let lengths = |delta, slack| {
            profiles
                .overlap_lengths(2, 3, delta, slack)
                .collect::<BTreeSet<_>>()
        };
        assert_eq!(lengths(3, 0), BTreeSet::from([9]));
        assert_eq!(lengths(3, 2), (7..=11).collect());
        assert_eq!(lengths(-2, 1), BTreeSet::from([4, 5]));
        assert!(lengths(100, 2).is_empty());
        assert!(lengths(3, 0).is_subset(&lengths(3, 2)));
        let key = RelationKey::Overlap {
            raw_fragment_length: 8,
        };
        let relation = profiles.relation(key);
        assert_eq!(relation.length, 8);
        let chosen = profiles.evidence.resolved_interpretation(8);
        let evidence = FragmentEvidenceView::new(profiles.evidence.raw(), &chosen);
        assert_eq!(evidence.terminal_start(ReadRole::R1), Some(8));
        assert_eq!(evidence.terminal_start(ReadRole::R2), Some(8));
        let observations: Vec<_> = (0..relation.length)
            .flat_map(|q| {
                profiles
                    .atom(&relation, q)
                    .observations()
                    .collect::<Vec<_>>()
            })
            .collect();
        assert_eq!(observations.len(), 16);
        assert!(observations.iter().all(|id| id.raw_offset() < 8));
        let joint_upper: Cost = (0..relation.length)
            .map(|q| Cost::from(profiles.upper(&relation, q)))
            .sum();
        assert!(joint_upper <= profiles.maximum);
        let raw_length = ReadRole::ALL.map(|role| profiles.raw_read_length(role));
        let support = profiles.overlap_support(1..raw_length.iter().sum());
        for (length, bound) in support.into_iter().enumerate().skip(1) {
            let relation = profiles.relation(RelationKey::Overlap {
                raw_fragment_length: length,
            });
            assert_eq!(
                bound.upper,
                profiles.relation_upper(&relation),
                "F={length}"
            );
        }
    }

    #[test]
    fn pe150_equal_joint_bounds_do_not_resolve_physical_length() {
        let temp = tempfile::tempdir().unwrap();
        let r1 = temp.path().join("r1.fq");
        let r2 = temp.path().join("r2.fq");
        for (path, base) in [(&r1, b'A'), (&r2, b'T')] {
            std::fs::write(
                path,
                [
                    b"@pair\n".as_slice(),
                    &[base; 150],
                    b"\n+\n",
                    &[b'I'; 150],
                    b"\n",
                ]
                .concat(),
            )
            .unwrap();
        }
        let mut reader = InputReader::new(vec![FastqInput::paired(r1, r2)], 4096).unwrap();
        let batch = reader.next_batch().unwrap().unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
            .interpret(raw)
            .unwrap();
        let profiles = Profiles::new(FragmentEvidenceView::new(raw, &interpretation));
        assert_eq!(profiles.basic_key(), RelationKey::Separated);
        // This is an oracle-only full F sweep: 150 different physical relations
        // retain the same 300 observations and have precisely equal U_F.
        for length in 150..300 {
            let relation = profiles.relation(RelationKey::Overlap {
                raw_fragment_length: length,
            });
            let upper: Cost = (0..relation.length)
                .map(|q| Cost::from(profiles.upper(&relation, q)))
                .sum();
            assert_eq!(upper, profiles.maximum, "F={length}");
        }
        let short = profiles.relation(RelationKey::Overlap {
            raw_fragment_length: 8,
        });
        assert_eq!(short.length, 8);
        let retained = (0..short.length)
            .map(|q| profiles.atom(&short, q).observations().count())
            .sum::<usize>();
        assert_eq!(retained, 16);
        let short_upper: Cost = (0..short.length)
            .map(|q| Cost::from(profiles.upper(&short, q)))
            .sum();
        assert_eq!(short_upper * 300, profiles.maximum * 16);
        // A single exact seed displacement proposes one reference-supported F,
        // even though the emission oracle alone admits all of the above keys.
        let supported: Vec<_> = profiles.overlap_lengths(0, 0, 179, 0).collect();
        assert_eq!(supported, vec![180]);
        let policy = crate::mapper::policy::ProductionMappingPolicy::for_reference(
            crate::mapper::model::AnalysisMode::Dna,
            16,
        );
        let slack = ((profiles.maximum - Cost::from(policy.validity_floor.score()))
            / Cost::from(policy.score.gap_extend_cost)) as usize;
        let broad: Vec<_> = profiles.overlap_lengths(0, 0, 349, slack).collect();
        let viable = broad
            .iter()
            .filter(|&&raw_fragment_length| {
                let relation = profiles.relation(RelationKey::Overlap {
                    raw_fragment_length,
                });
                (0..relation.length)
                    .map(|q| Cost::from(profiles.upper(&relation, q)))
                    .sum::<Cost>()
                    >= profiles.maximum
            })
            .count();
        assert_eq!((broad.len(), viable), (299, 150));
    }

    #[test]
    fn ordinary_pe150_joint_bounds_prune_supported_wrong_overlaps() {
        let temp = tempfile::tempdir().unwrap();
        let mut random = 604_u64;
        let template: Vec<_> = (0..350)
            .map(|_| {
                random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(random >> 62) as usize]
            })
            .collect();
        let second: Vec<_> = template[200..350]
            .iter()
            .rev()
            .map(|base| match base {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                _ => unreachable!(),
            })
            .collect();
        let r1 = temp.path().join("r1.fq");
        let r2 = temp.path().join("r2.fq");
        for (path, sequence) in [(&r1, &template[..150]), (&r2, second.as_slice())] {
            std::fs::write(
                path,
                [
                    b"@pair\n".as_slice(),
                    sequence,
                    b"\n+\n",
                    &[b'I'; 150],
                    b"\n",
                ]
                .concat(),
            )
            .unwrap();
        }
        let mut reader = InputReader::new(vec![FastqInput::paired(r1, r2)], 4096).unwrap();
        let batch = reader.next_batch().unwrap().unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
            .interpret(raw)
            .unwrap();
        let profiles = Profiles::new(FragmentEvidenceView::new(raw, &interpretation));
        assert_eq!(profiles.basic_key(), RelationKey::Separated);
        let policy = crate::mapper::policy::ProductionMappingPolicy::for_reference(
            crate::mapper::model::AnalysisMode::Dna,
            16,
        );
        let slack = ((profiles.maximum - Cost::from(policy.validity_floor.score()))
            / Cost::from(policy.score.gap_extend_cost)) as usize;
        let supported: Vec<_> = profiles.overlap_lengths(0, 0, 349, slack).collect();
        let viable: Vec<_> = supported
            .iter()
            .filter(|&&raw_fragment_length| {
                let relation = profiles.relation(RelationKey::Overlap {
                    raw_fragment_length,
                });
                (0..relation.length)
                    .map(|q| Cost::from(profiles.upper(&relation, q)))
                    .sum::<Cost>()
                    >= profiles.maximum
            })
            .copied()
            .collect();
        assert_eq!(supported.len(), 299);
        // At Q40 a conflicting pair has a negative joint maximum. Reaching
        // the sum of all 300 raw maxima therefore requires retaining every
        // observation and agreement at every shared position. This oracle
        // uses raw sequence correspondence, not production likelihood code.
        let expected: Vec<_> = (150..300)
            .filter(|&length| {
                (length - 150..150).all(|q| template[q] == template[350 - length + q])
            })
            .collect();
        assert_eq!(viable, expected);
    }
}
