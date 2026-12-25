//! Common facts of the selected identity, after local all-optimal replay.
use crate::fragment_record::{AllBestInvariant, RawReferenceInvariant, SamePhysicalInvariant};

use super::*;
use crate::mapper::placement::is_cpg;

fn push_atom_raw_invariants(
    evidence: FragmentEvidenceView<'_, '_>,
    atom: EvidenceAtom,
    contig_id: Option<u64>,
    reference_coordinate: Option<u64>,
    orientation: Option<GenomicOrientation>,
    chemistry: Option<ChemistryComparison>,
    raw_reference: &mut Vec<RawReferenceInvariant>,
) {
    let first = atom.first;
    let second = atom.second();
    let pairs = [
        Some((first, second)),
        second.map(|partner| (partner, Some(first))),
    ];
    for (raw, partner) in pairs.into_iter().flatten() {
        let (primer, technical) = provenance_flags(evidence, raw);
        raw_reference.push(RawReferenceInvariant {
            raw: raw_key(raw),
            contig_id,
            reference_coordinate,
            orientation,
            chemistry,
            same_physical: partner.map_or(SamePhysicalInvariant::Single, |p| {
                SamePhysicalInvariant::Paired(raw_key(p))
            }),
            primer,
            technical,
        });
    }
}

pub(super) fn collect(
    evidence: FragmentEvidenceView<'_, '_>,
    placement: &DetailedPlacement,
    account: Option<&MemoryAccount>,
) -> Result<(AllBestInvariant, Option<MemoryAccount>), crate::mapper::error::MapperError> {
    let mut memory = account.map(|a| MemoryAccount::new(&a.budget, a.progress_reserve_bytes));
    let n = evidence.template_observation_count();
    if let Some(a) = &mut memory {
        a.ensure(n.saturating_mul(1024).saturating_add(4096))?;
    }
    let mut raw_reference = Vec::new();
    for segment in &placement.segments {
        for piece in segment {
            let contig_id = piece.span.map(|s| s.contig);
            let orientation = piece.span.map(|s| s.orientation);
            let chemistry = piece.chemistry.map(chemistry_comparison);
            for &(atom, coordinate) in &piece.common_correspondence {
                push_atom_raw_invariants(
                    evidence,
                    atom,
                    contig_id,
                    coordinate,
                    orientation,
                    chemistry,
                    &mut raw_reference,
                );
            }
        }
    }
    for &atom in &placement.query_only_insertions {
        push_atom_raw_invariants(evidence, atom, None, None, None, None, &mut raw_reference);
    }
    raw_reference.sort_by_key(|r| r.raw);
    Ok((
        AllBestInvariant {
            raw_reference,
            endpoint_boundaries: [None; 2],
        },
        memory,
    ))
}

/// Require 19:1 local likelihood support for a base or extension.
pub(super) const MARGIN: i64 = 12_646_269_121;

/// Under exchangeable non-CpG retention, this is the probability of at
/// least the observed leading run given the arm's total retention. Round up
/// in Q64. The 1% cutoff is a per-edge heuristic, not a mapping probability.
fn unusual_run(total: usize, retained: usize, run: usize) -> bool {
    let mut tail = 1_u128 << 64;
    for i in 0..run {
        tail = (tail * (retained - i) as u128).div_ceil((total - i) as u128);
    }
    tail * 100 < 1_u128 << 64
}

/// A templated junction insert may match the adjacent reference without
/// undergoing conversion. Use other non-CpG observations on the same arm
/// to decide whether the origin of an individual base is uncertain.
fn mask_unconverted_edge(
    evidence: FragmentEvidenceView<'_, '_>,
    piece: &DetailedPiece,
    left: bool,
    reference: &CanonicalReference,
    observations: &mut Vec<RawBaseObservation>,
    common: &mut AllBestInvariant,
) -> crate::reference::Result<()> {
    let Some(ComparisonPolicy::Meth(conversion)) = piece.chemistry else {
        return Ok(());
    };
    let span = piece.span.unwrap();
    let columns = &piece.columns;
    let reverse = left == (span.orientation == GenomicOrientation::Forward);
    let edge = |i| &columns[if reverse { columns.len() - 1 - i } else { i }];
    let contig = &reference.contigs()[span.contig as usize];
    let base = |p| reference.base_at(contig.base_offset + p);
    let (mut total, mut retained) = (0, 0);
    let (mut leading, mut last, mut following) = (0, 0, 0);
    let mut first_converted = None;
    for i in 0..columns.len() {
        let col = edge(i);
        let (Some(atom), Some(pos)) = (col.atom, col.reference_coordinate) else {
            break;
        };
        // Until the first gap, traceback and consensus have the same
        // offset from this edge. Stop where alternative paths disagree.
        let aligned = &piece.common_correspondence;
        if aligned[if reverse { aligned.len() - 1 - i } else { i }]
            .1
            .is_none()
        {
            break;
        }
        let masked = atom
            .observations()
            .all(|raw| !evidence.mapping_eligible(raw.mate(), raw.raw_offset()));
        if masked || col.event == BaseEvent::Unresolved {
            continue;
        }
        if col.event == BaseEvent::OtherSubstitution {
            break;
        }
        let (original, converted) = match conversion {
            MethConversion::C2T
                if base(pos)? == b'C'
                    && pos + 1 < contig.base_length
                    && matches!(base(pos + 1)?, b'A' | b'C' | b'T') =>
            {
                (1, 3)
            }
            MethConversion::G2A
                if base(pos)? == b'G'
                    && pos > 0
                    && matches!(base(pos - 1)?, b'A' | b'G' | b'T') =>
            {
                (2, 0)
            }
            _ => continue,
        };
        let scores = atom_likelihoods(evidence, atom, span.orientation, observations);
        if (scores[original] - scores[converted]).abs() < MARGIN {
            continue;
        }
        total += 1;
        if col.event == BaseEvent::Exact {
            retained += 1;
            match total - retained {
                0 => {
                    leading += 1;
                    last = i;
                }
                1 => following += 1,
                _ => {}
            }
        } else {
            first_converted.get_or_insert(atom);
        }
    }
    // Withhold only bases with a retained witness farther inside the arm.
    // Omitting any one retained observation yields the same tail bound.
    // CpGs never enter that calculation.
    if leading > 0 && unusual_run(total - 1, retained - 1, leading - 1) {
        for i in 0..last {
            #[cfg(feature = "diagnostics")]
            crate::diagnostics::masked(
                crate::diagnostics::Mask::UnconvertedEdge,
                common,
                edge(i).atom.unwrap(),
            );
            invalidate_atom(common, edge(i).atom.unwrap());
        }
    }
    // Only the first conversion can lie inside such a run when its own
    // observation is left out. It joins the two flanking retained runs.
    if following > 0 && unusual_run(total - 1, retained, leading + following) {
        #[cfg(feature = "diagnostics")]
        crate::diagnostics::masked(
            crate::diagnostics::Mask::UnconvertedEdge,
            common,
            first_converted.unwrap(),
        );
        invalidate_atom(common, first_converted.unwrap());
    }
    Ok(())
}

pub(super) fn mask_ambiguous_junctions(
    evidence: FragmentEvidenceView<'_, '_>,
    placement: &DetailedPlacement,
    reference: &CanonicalReference,
    policy: WholeFragmentScorePolicy,
    observations: &mut Vec<RawBaseObservation>,
    common: &mut AllBestInvariant,
) -> crate::reference::Result<()> {
    for (transition, pair) in placement
        .transitions
        .iter()
        .zip(placement.segments.windows(2))
    {
        if *transition != SegmentTransitionKind::ObservedSplit {
            continue;
        }
        let left = pair[0].iter().rfind(|p| p.span.is_some()).unwrap();
        let right = pair[1].iter().find(|p| p.span.is_some()).unwrap();
        mask_unconverted_edge(evidence, left, true, reference, observations, common)?;
        mask_unconverted_edge(evidence, right, false, reference, observations, common)?;
        // Touching sources may also support a shift of the junction at
        // exactly the same score, even without any intervening insert.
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
                        common,
                        atom,
                    );
                    invalidate_atom(common, atom);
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
    common: &mut AllBestInvariant,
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
            crate::diagnostics::masked(crate::diagnostics::Mask::UncertainExtension, common, atom);
            invalidate_atom(common, atom);
        }
    }
    Ok(())
}

/// Withhold the CpGs of sources whose confidence rests on methylated reads.
/// The alignment and its other bases stay as they are.
pub(super) fn mask_state_dependent_cpgs(
    placement: &DetailedPlacement,
    reference: &CanonicalReference,
    state_dependent: &[bool],
    common: &mut AllBestInvariant,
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
            if is_cpg(reference, span.contig, coordinate, conversion)? {
                #[cfg(feature = "diagnostics")]
                crate::diagnostics::masked(
                    crate::diagnostics::Mask::StateDependentCpg,
                    common,
                    atom,
                );
                invalidate_atom(common, atom);
            }
        }
    }
    Ok(())
}

// collect stores an entry for every raw observation of every aligned atom,
// including atoms whose precise reference coordinate remains unresolved.
fn raw_index(common: &AllBestInvariant, raw: RawObservationId) -> usize {
    common
        .raw_reference
        .binary_search_by_key(&raw_key(raw), |r| r.raw)
        .unwrap()
}

pub(super) fn invalidate_atom(common: &mut AllBestInvariant, atom: EvidenceAtom) {
    for raw in atom.observations() {
        let index = raw_index(common, raw);
        let invariant = &mut common.raw_reference[index];
        invariant.contig_id = None;
        invariant.reference_coordinate = None;
        invariant.orientation = None;
        invariant.chemistry = None;
    }
}

fn provenance_flags(evidence: FragmentEvidenceView<'_, '_>, raw: RawObservationId) -> (bool, bool) {
    let primer = evidence.primer_position(raw.mate(), raw.raw_offset());
    let technical = evidence.input_technical(raw.mate(), raw.raw_offset());
    (primer, technical)
}
