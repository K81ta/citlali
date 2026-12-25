//! Reject coordinate claims in unsupported terminal extensions.

use crate::fragment::FragmentEvidenceView;
use crate::fragment_record::GenomicOrientation;
use crate::input::ReadRole;
use crate::mapper::align::RawBaseObservation;
use crate::mapper::alignment_semantics::prepare_reference_base;
use crate::mapper::evidence::EvidenceAtom;
use crate::mapper::model::BaseEvent;
use crate::mapper::policy::SearchPolicy;
use crate::mapper::score::WholeFragmentScorePolicy;
use crate::reference::CanonicalReference;

use super::{atom_likelihoods, common::Certainty, DetailedPlacement, FinalizedColumn};

/// A disruptive edit can leave a short compatible island at a mate's 3′ end.
/// A short island beyond conflicting evidence cannot certify its source
/// if continuing the current source costs as much as opening a new one.
/// Keep the selected CIGAR and defer to an anchored mate where available.
pub(super) fn mask_unanchored_tails(
    evidence: FragmentEvidenceView<'_, '_>,
    placement: &DetailedPlacement,
    reference: &CanonicalReference,
    policy: WholeFragmentScorePolicy,
    observations: &mut Vec<RawBaseObservation>,
    certain: &mut Certainty,
) -> crate::reference::Result<()> {
    let mapped_pieces = || {
        placement
            .segments
            .iter()
            .flat_map(|segment| segment.iter())
            .filter_map(|piece| piece.span.map(|span| (piece, span)))
    };
    if mapped_pieces().all(|(piece, _)| piece.scored_columns().iter().all(|c| compatible(c.event)))
    {
        return Ok(());
    }
    let mut last_mapped = [None; 2];
    for (piece, _) in mapped_pieces() {
        for column in piece.scored_columns() {
            if let (Some(atom), Some(_)) = (column.atom, column.reference_coordinate) {
                for raw in atom.observations() {
                    let end = &mut last_mapped[raw.mate().index()];
                    *end = (*end).max(Some(raw.raw_offset()));
                }
            }
        }
    }
    let clipped = ReadRole::ALL.map(|role| {
        let last_mapped = last_mapped[role.index()];
        last_mapped.map_or(0, |last| {
            evidence.template_offsets(role).end.saturating_sub(last + 1)
        })
    });
    for (piece, span) in mapped_pieces() {
        let columns = piece.scored_columns();
        if columns.iter().all(|column| compatible(column.event)) {
            continue;
        }
        let forward = span.orientation == GenomicOrientation::Forward;
        let comparison = piece.chemistry.expect("placed piece has a comparison");
        let mut substitution_deficit = |atom, coordinate| {
            let likelihoods = atom_likelihoods(evidence, atom, span.orientation, observations);
            let likelihoods = super::genomic_likelihoods(likelihoods, comparison);
            let base =
                prepare_reference_base(reference.base_by_internal_id(span.contig, coordinate)?);
            // Event classes identify candidates for rescoring, but do not
            // impose a full substitution penalty on low-quality evidence.
            let best = likelihoods
                .into_iter()
                .max()
                .expect("four latent states")
                .max(0);
            Ok(best - base.score(likelihoods, comparison, policy.substitution_cost))
        };
        let anchored = [
            terminal_support(
                columns,
                ReadRole::R1,
                forward,
                policy,
                last_mapped[0],
                clipped[0],
                &mut substitution_deficit,
            )?,
            terminal_support(
                columns,
                ReadRole::R2,
                !forward,
                policy,
                last_mapped[1],
                clipped[1],
                &mut substitution_deficit,
            )?,
        ];
        for column in columns {
            let (Some(atom), Some(_)) = (column.atom, column.reference_coordinate) else {
                continue;
            };
            let mut suspect = false;
            let mut supported = false;
            for raw in atom.observations() {
                if let Some((end, disrupted)) = anchored[raw.mate().index()] {
                    if raw.raw_offset() <= end {
                        supported = true;
                    } else if disrupted {
                        suspect = true;
                    }
                }
            }
            if suspect && !supported {
                #[cfg(feature = "diagnostics")]
                crate::diagnostics::masked(
                    crate::diagnostics::Mask::UnanchoredTail,
                    certain.contains(atom),
                );
                certain.withdraw(atom);
            }
        }
    }
    Ok(())
}

fn compatible(event: BaseEvent) -> bool {
    matches!(event, BaseEvent::Exact | BaseEvent::ChemistryConsistent)
}

fn terminal_support(
    columns: &[FinalizedColumn],
    role: ReadRole,
    ascending: bool,
    policy: WholeFragmentScorePolicy,
    last_mapped: Option<usize>,
    terminal_clip: usize,
    mut substitution_deficit: impl FnMut(EvidenceAtom, u64) -> crate::reference::Result<i64>,
) -> crate::reference::Result<Option<(usize, bool)>> {
    let mut previous: Option<(usize, u64)> = None;
    let mut run = 0;
    let mut supported = None;
    let mut disruption = 0_i64;
    for index in 0..columns.len() {
        let column = &columns[if ascending {
            index
        } else {
            columns.len() - 1 - index
        }];
        let (Some(atom), Some(coordinate)) = (column.atom, column.reference_coordinate) else {
            continue;
        };
        let Some(raw) = atom.observations().find(|raw| raw.mate() == role) else {
            continue;
        };
        let offset = raw.raw_offset();
        let contiguous = previous.is_some_and(|(last_offset, last_coordinate)| {
            last_offset + 1 == offset && last_coordinate.abs_diff(coordinate) == 1
        });
        if let Some((last_offset, last_coordinate)) = previous {
            let insertions = offset.saturating_sub(last_offset + 1);
            let deletions = last_coordinate.abs_diff(coordinate).saturating_sub(1) as usize;
            disruption = disruption
                .saturating_add(policy.gap_cost(insertions))
                .saturating_add(policy.gap_cost(deletions));
        }
        if compatible(column.event) {
            if !contiguous {
                run = 0;
            }
            run += 1;
            if run >= SearchPolicy::MIN_SEED {
                supported = Some(offset);
                disruption = 0;
            }
        } else {
            run = 0;
            if column.event == BaseEvent::OtherSubstitution {
                disruption = disruption.saturating_add(substitution_deficit(atom, coordinate)?);
            }
        }
        previous = Some((offset, coordinate));
    }
    if previous.map(|(raw_end, _)| raw_end) != last_mapped {
        return Ok(supported.map(|end| (end, false)));
    }
    // The mapper charges a single clip even for a long unplaced suffix.
    disruption = disruption.saturating_add(policy.clip_cost(terminal_clip));
    Ok(supported.map(|end| (end, disruption >= policy.segment_open_cost as i64)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment_record::AnalysisMode;
    use crate::mapper::evidence::RawObservationId;

    #[test]
    fn compatible_islands_beyond_distal_edits_do_not_extend_the_anchor() {
        let length = SearchPolicy::MIN_SEED + 4;
        let mut columns: Vec<_> = (0..length)
            .map(|offset| FinalizedColumn {
                atom: Some(EvidenceAtom::pair(
                    RawObservationId::new(ReadRole::R1, offset),
                    RawObservationId::new(ReadRole::R2, length - 1 - offset),
                )),
                reference_coordinate: Some(offset as u64),
                event: BaseEvent::ChemistryConsistent,
            })
            .collect();
        columns[SearchPolicy::MIN_SEED].event = BaseEvent::OtherSubstitution;
        let policy =
            crate::mapper::policy::ProductionMappingPolicy::for_reference(AnalysisMode::Dna, 16)
                .score;
        // A lone substitution is compatible with a genuine continuous tail.
        assert_eq!(
            terminal_support(
                &columns,
                ReadRole::R1,
                true,
                policy,
                Some(length - 1),
                0,
                |_, _| Ok(policy.substitution_cost as i64)
            )
            .unwrap(),
            Some((SearchPolicy::MIN_SEED - 1, false))
        );
        columns[SearchPolicy::MIN_SEED + 1].event = BaseEvent::OtherSubstitution;
        assert_eq!(
            terminal_support(
                &columns,
                ReadRole::R1,
                true,
                policy,
                Some(length - 1),
                0,
                |_, _| Ok(policy.substitution_cost as i64)
            )
            .unwrap(),
            Some((SearchPolicy::MIN_SEED - 1, false))
        );
        columns[SearchPolicy::MIN_SEED + 2].event = BaseEvent::OtherSubstitution;
        assert_eq!(
            terminal_support(
                &columns,
                ReadRole::R1,
                true,
                policy,
                Some(length - 1),
                0,
                |_, _| Ok(policy.substitution_cost as i64)
            )
            .unwrap(),
            Some((SearchPolicy::MIN_SEED - 1, true))
        );
        assert_eq!(
            terminal_support(
                &columns,
                ReadRole::R1,
                true,
                policy,
                Some(length - 1),
                0,
                |atom, _| Ok(if atom.first.raw_offset() == SearchPolicy::MIN_SEED {
                    policy.substitution_cost as i64
                } else {
                    3_i64 << 32
                })
            )
            .unwrap(),
            Some((SearchPolicy::MIN_SEED - 1, false))
        );
        // R2 approaches the edits first; its eventual 3′ anchor is intact.
        assert_eq!(
            terminal_support(
                &columns,
                ReadRole::R2,
                false,
                policy,
                Some(length - 1),
                0,
                |_, _| Ok(policy.substitution_cost as i64)
            )
            .unwrap(),
            Some((length - 1, false))
        );
    }

    #[test]
    fn a_single_deletion_does_not_discard_an_anchored_continuous_mates_tail() {
        let policy =
            crate::mapper::policy::ProductionMappingPolicy::for_reference(AnalysisMode::Dna, 16)
                .score;
        let length = SearchPolicy::MIN_SEED + 3;
        let columns: Vec<_> = (0..length)
            .map(|offset| FinalizedColumn {
                atom: Some(EvidenceAtom::single(RawObservationId::new(
                    ReadRole::R1,
                    offset,
                ))),
                reference_coordinate: Some(
                    (offset + usize::from(offset >= SearchPolicy::MIN_SEED)) as u64,
                ),
                event: BaseEvent::Exact,
            })
            .collect();
        for (clipped, disrupted) in [(0, false), (3, true)] {
            assert_eq!(
                terminal_support(
                    &columns,
                    ReadRole::R1,
                    true,
                    policy,
                    Some(length - 1),
                    clipped,
                    |_, _| Ok(policy.substitution_cost as i64)
                )
                .unwrap(),
                Some((SearchPolicy::MIN_SEED - 1, disrupted))
            );
        }
    }
}
