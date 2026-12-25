//! The bases of the selected placement whose coordinates are certain.
use super::*;

/// Whether each raw base, in R1 and in R2, can only belong at its coordinate
/// in the selected placement.
pub(super) struct Certainty([Vec<bool>; 2]);

impl Certainty {
    /// The bases that every optimal alignment puts at the same coordinate.
    pub(super) fn new(
        evidence: FragmentEvidenceView<'_, '_>,
        placement: &DetailedPlacement,
    ) -> Self {
        let mut certain =
            Self(ReadRole::ALL.map(|role| vec![false; evidence.template_offsets(role).end]));
        for piece in placement.segments.iter().flatten() {
            for &(atom, coordinate) in &piece.common_correspondence {
                for raw in atom.observations() {
                    certain.0[raw.mate().index()][raw.raw_offset()] = coordinate.is_some();
                }
            }
        }
        certain
    }

    /// Both bases of an atom are certain, or neither is.
    pub(super) fn contains(&self, atom: EvidenceAtom) -> bool {
        self.0[atom.first.mate().index()][atom.first.raw_offset()]
    }

    pub(super) fn withdraw(&mut self, atom: EvidenceAtom) {
        for raw in atom.observations() {
            self.0[raw.mate().index()][raw.raw_offset()] = false;
        }
    }
}

/// Require 19:1 local likelihood support for an extension.
pub(super) const MARGIN: i64 = 12_646_269_121;

pub(super) fn mask_ambiguous_junctions(
    evidence: FragmentEvidenceView<'_, '_>,
    placement: &DetailedPlacement,
    reference: &CanonicalReference,
    policy: WholeFragmentScorePolicy,
    observations: &mut Vec<RawBaseObservation>,
    certain: &mut Certainty,
) -> crate::reference::Result<()> {
    for (transition, pair) in placement
        .transitions
        .iter()
        .zip(placement.segments.windows(2))
    {
        if *transition != SegmentTransitionKind::ObservedSplit {
            continue;
        }
        // Touching sources may also support a shift of the junction at
        // exactly the same score.
        let (Some(left), Some(right)) = (pair[0].last(), pair[1].first()) else {
            continue;
        };
        for (selected, alternate, left_side) in [(left, right, true), (right, left, false)] {
            let (Some(span), Some(alt_span), Some(chemistry), Some(alt_chemistry)) = (
                selected.span,
                alternate.span,
                selected.chemistry,
                alternate.chemistry,
            ) else {
                continue;
            };
            let alt_forward = alt_span.orientation == GenomicOrientation::Forward;
            let increase = left_side != alt_forward;
            let mut alt_coordinate = if increase {
                Some(alt_span.end)
            } else {
                alt_span.start.checked_sub(1)
            };
            let limit = reference.contigs()[alt_span.contig as usize].base_length;
            let columns = &selected.columns;
            let reverse_columns = left_side == (span.orientation == GenomicOrientation::Forward);
            // Do not remove the entire selected piece, and stop at indels
            // rather than assume a different affine path over a gap.
            for offset in 0..columns.len().saturating_sub(1) {
                let column = &columns[if reverse_columns {
                    columns.len() - 1 - offset
                } else {
                    offset
                }];
                let (Some(atom), Some(coordinate), Some(alt_coordinate_here)) = (
                    column.atom,
                    column.reference_coordinate,
                    alt_coordinate.filter(|&coordinate| coordinate < limit),
                ) else {
                    break;
                };
                let likelihoods = atom_likelihoods(evidence, atom, span.orientation, observations);
                let score = |contig, coordinate, comparison, likelihoods| {
                    let base =
                        prepare_reference_base(reference.base_by_internal_id(contig, coordinate)?);
                    let likelihoods = genomic_likelihoods(likelihoods, comparison);
                    Ok::<_, crate::reference::ReferenceError>(base.score(
                        likelihoods,
                        comparison,
                        policy.substitution_cost,
                    ))
                };
                let mut alt_likelihoods = likelihoods;
                if span.orientation != alt_span.orientation {
                    alt_likelihoods.reverse();
                }
                if score(span.contig, coordinate, chemistry, likelihoods)?
                    != score(
                        alt_span.contig,
                        alt_coordinate_here,
                        alt_chemistry,
                        alt_likelihoods,
                    )?
                {
                    break;
                }
                if (span.contig, coordinate, span.orientation, chemistry)
                    != (
                        alt_span.contig,
                        alt_coordinate_here,
                        alt_span.orientation,
                        alt_chemistry,
                    )
                {
                    #[cfg(feature = "diagnostics")]
                    crate::diagnostics::masked(
                        crate::diagnostics::Mask::MicrohomologyShift,
                        certain.contains(atom),
                    );
                    certain.withdraw(atom);
                }
                alt_coordinate = if increase {
                    alt_coordinate_here.checked_add(1)
                } else {
                    alt_coordinate_here.checked_sub(1)
                };
            }
        }
    }
    Ok(())
}

/// A clipped or inter-source run can absorb an adjacent matching base
/// without paying another open. A coincidental match at that edge is
/// weak evidence of genomic origin, even when the rest of the source
/// is unique. Keep the displayed path, but withhold the affected atoms.
pub(super) fn mask_uncertain_extensions(
    evidence: FragmentEvidenceView<'_, '_>,
    placement: &DetailedPlacement,
    reference: &CanonicalReference,
    policy: WholeFragmentScorePolicy,
    observations: &mut Vec<RawBaseObservation>,
    certain: &mut Certainty,
) -> crate::reference::Result<()> {
    let pieces: Vec<_> = placement.segments.iter().flatten().collect();
    for (i, pair) in pieces.windows(2).enumerate() {
        let (a, b) = (pair[0], pair[1]);
        let (aligned, span, unplaced, tail) = match (a.span, b.span) {
            (Some(span), None) => (a, span, b, true),
            (None, Some(span)) => (b, span, a, false),
            _ => continue,
        };
        let mate = |piece: &DetailedPiece| piece.common_correspondence[0].0.first.mate();
        // Only a run at the end of the fragment or of a separated mate pays
        // for its clip. One between two sources is part of their junction.
        // An unplaced run never holds bases of both separated mates.
        let beyond = if tail {
            pieces.get(i + 2)
        } else {
            i.checked_sub(1).map(|i| &pieces[i])
        };
        let clip_cost = if beyond.is_none_or(|beyond| {
            placement.relation == FragmentRelation::Separated && mate(beyond) != mate(unplaced)
        }) {
            policy.clip_cost(unplaced.common_correspondence.len())
        } else {
            0
        };
        let columns = aligned.scored_columns();
        let reverse = tail == (span.orientation == GenomicOrientation::Forward);
        let comparison = aligned.chemistry.unwrap();
        let contig_length = reference.contigs()[span.contig as usize].base_length;
        let mut score = |atom, coordinate| {
            let likelihoods = atom_likelihoods(evidence, atom, span.orientation, observations);
            let likelihoods = genomic_likelihoods(likelihoods, comparison);
            let base =
                prepare_reference_base(reference.base_by_internal_id(span.contig, coordinate)?);
            Ok::<_, crate::reference::ReferenceError>(base.score(
                likelihoods,
                comparison,
                policy.substitution_cost,
            ))
        };
        let mut margin = 0;
        // By the distance from the edge.
        let mut uncertain = vec![false; columns.len()];
        let edge = |i| &columns[if reverse { columns.len() - 1 - i } else { i }];
        // Unplaced atoms from the one next to the piece.
        let clipped = &unplaced.common_correspondence;
        let clipped =
            (0..clipped.len()).map(|i| clipped[if tail { i } else { clipped.len() - 1 - i }].0);
        // A mismatch farther in can make the whole extension dispensable
        // even after several matching bases at its tip, and so can a gap.
        // Compare every contraction that leaves a piece with a match at its
        // end. The last column is always a match, so it stays.
        let mut dispensable = 0;
        for index in 0..columns.len().saturating_sub(1) {
            let col = edge(index);
            // A deletion lies between two bases, so the next base shows
            // whether the other mate begins.
            if placement.relation == FragmentRelation::Separated
                && (col.atom).is_some_and(|atom| mate(unplaced) != atom.first.mate())
            {
                break;
            }
            let gap = if let (Some(atom), Some(coordinate)) = (col.atom, col.reference_coordinate) {
                margin += score(atom, coordinate)?;
                false
            } else {
                margin -= if index > 0 && edge(index - 1).event == col.event {
                    policy.gap_extend_cost
                } else {
                    policy.gap_open_cost
                } as i64;
                true
            };
            let inner = edge(index + 1);
            let (Some(inner_atom), Some(inner_coordinate)) =
                (inner.atom, inner.reference_coordinate)
            else {
                continue;
            };
            if margin < MARGIN {
                dispensable = index + 1;
                continue;
            }
            if !gap {
                continue;
            }
            // Instead of ending at the gap, the inner match can continue on
            // its diagonal without the gap. In a repeat this keeps the score
            // of the repeat, whichever end of it holds the gap. It can go on
            // into the unplaced run, and saves the clip if it takes all of it.
            // If such an alignment is plausible, the atoms that it clips are
            // uncertain, and so are those that it aligns to another base.
            let mut outside = (0..=index)
                .rev()
                .filter_map(|i| edge(i).atom.map(|atom| (Some(i), atom)))
                .chain(clipped.clone().map(|atom| (None, atom)));
            let mut coordinate = inner_coordinate;
            let mut advantage = margin;
            let mut changed = Vec::new();
            let plausible = loop {
                let Some((column, atom)) = outside.next() else {
                    break advantage - clip_cost < MARGIN;
                };
                let next = if reverse {
                    Some(coordinate + 1).filter(|&next| next < contig_length)
                } else {
                    coordinate.checked_sub(1)
                };
                let Some(next) = next else {
                    break false;
                };
                if placement.relation == FragmentRelation::Separated
                    && atom.first.mate() != inner_atom.first.mate()
                {
                    break false;
                }
                coordinate = next;
                advantage -= score(atom, coordinate)?;
                changed
                    .extend(column.filter(|&i| edge(i).reference_coordinate != Some(coordinate)));
                if advantage < MARGIN {
                    break true;
                }
            };
            if plausible {
                let cut_off = outside.filter_map(|(column, _)| column);
                for i in changed.into_iter().chain(cut_off) {
                    uncertain[i] = true;
                }
            }
        }
        uncertain[..dispensable].fill(true);
        for atom in (0..columns.len())
            .filter(|&i| uncertain[i])
            .filter_map(|i| edge(i).atom)
        {
            #[cfg(feature = "diagnostics")]
            crate::diagnostics::masked(
                crate::diagnostics::Mask::UncertainExtension,
                certain.contains(atom),
            );
            certain.withdraw(atom);
        }
    }
    Ok(())
}

/// Trace the certain CpGs that a source withholds because its confidence rests
/// on methylated reads. They are still marked as certain.
#[cfg(feature = "diagnostics")]
pub(super) fn trace_state_dependent_cpgs(
    placement: &DetailedPlacement,
    reference: &CanonicalReference,
    state_dependent: &[bool],
    certain: &Certainty,
) -> crate::reference::Result<()> {
    let sources = placement.segments.iter().zip(state_dependent);
    for piece in sources.filter(|&(_, &d)| d).flat_map(|(source, _)| source) {
        let (Some(span), Some(ComparisonPolicy::Meth(conversion))) = (piece.span, piece.chemistry)
        else {
            continue;
        };
        for column in &piece.columns {
            let (Some(atom), Some(coordinate)) = (column.atom, column.reference_coordinate) else {
                continue;
            };
            if crate::mapper::placement::is_cpg(reference, span.contig, coordinate, conversion)? {
                crate::diagnostics::masked(
                    crate::diagnostics::Mask::StateDependentCpg,
                    certain.contains(atom),
                );
            }
        }
    }
    Ok(())
}
