//! Detailed alignment for selected exact placement identities.
//!
//! Expand only the selected canonical identity into a representative traceback and
//! the bases that all optimal ones share, constructing `FragmentRecord` directly.

use crate::fragment::{FragmentEvidenceView, FragmentExtent};
use crate::fragment_record::{
    AlignedInterval, AlignedOp, AlignedSource, BaseAcceptance, CapturedFragmentRecord,
    ChemistryComparison, FragmentRecord, GenomicOrientation, PhysicalFragmentFacts,
    PhysicalResolution, RawTemplateRead,
};
use crate::input::{ReadRole, ReadView};
use crate::mapper::align::{
    AlignmentPolicy, ComparisonPolicy, MethConversion, RawBaseObservation, UNREACHABLE,
};
use crate::mapper::alignment_semantics::{
    emission_upper, evaluate_likelihoods, genomic_likelihoods, prepare_likelihoods,
    prepare_reference_base, PreparedReferenceBase,
};
use crate::mapper::error::MapperError;
use crate::mapper::evidence::{raw_observation, EvidenceAtom};
use crate::mapper::mapq::FragmentConfidence;
#[cfg(any(test, feature = "diagnostics"))]
use crate::mapper::mapq::{ComponentConfidence, MapqEvidence};
use crate::mapper::model::{BaseEvent, FragmentRelation, SegmentTransitionKind};
use crate::mapper::placement::{CanonicalSpan, MappingResult, PiecePlacement, Placement};
use crate::mapper::score::WholeFragmentScorePolicy;
use crate::reference::CanonicalReference;
use crate::runtime::memory::{MemoryAccount, MemoryBudget};

mod common;
use common::Certainty;
mod detail;
mod terminal;

use detail::detail_exact_span;
#[cfg(test)]
pub(super) use detail::left_align_exhaustively;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct FinalizedColumn {
    pub atom: Option<EvidenceAtom>,
    pub reference_coordinate: Option<u64>,
    pub event: BaseEvent,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct DetailedPiece {
    pub span: Option<CanonicalSpan>,
    pub score: i64,
    /// The displayed alignment, with its insertions left-aligned.
    pub columns: Vec<FinalizedColumn>,
    /// The optimal alignment, where it differs from the displayed one.
    pub optimal_columns: Option<Vec<FinalizedColumn>>,
    pub common_correspondence: Vec<(EvidenceAtom, Option<u64>)>,
    pub chemistry: Option<ComparisonPolicy>,
}

impl DetailedPiece {
    /// The columns to score. The displayed ones can score up to `MARGIN` less
    /// for each insertion.
    fn scored_columns(&self) -> &[FinalizedColumn] {
        self.optimal_columns.as_ref().unwrap_or(&self.columns)
    }
}

#[derive(Debug)]
pub(super) struct DetailedPlacement {
    pub relation: FragmentRelation,
    pub segments: Vec<Vec<DetailedPiece>>,
    pub transitions: Vec<SegmentTransitionKind>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum State {
    Aligned,
    Insertion,
    Deletion,
}

impl State {
    const ALL: [Self; 3] = [Self::Aligned, Self::Insertion, Self::Deletion];

    const fn index(self) -> usize {
        match self {
            Self::Aligned => 0,
            Self::Insertion => 1,
            Self::Deletion => 2,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum CommonValue<T> {
    Unset,
    Single(T),
    Conflict,
}

impl<T: Copy + Eq> CommonValue<T> {
    fn merge(&mut self, value: T) {
        match *self {
            Self::Unset => *self = Self::Single(value),
            Self::Single(current) if current != value => *self = Self::Conflict,
            Self::Single(_) | Self::Conflict => {}
        }
    }
}

#[derive(Debug, Clone, Copy)]
struct PreparedAtom {
    atom: EvidenceAtom,
    likelihoods: [i64; 4],
}

#[derive(Default)]
pub(crate) struct FinalizerScratch {
    #[cfg(test)]
    pub(super) banded_fills: usize,
    #[cfg(test)]
    pub(super) tracebacks: usize,
    atoms: Vec<PreparedAtom>,
    reference: Vec<PreparedReferenceBase>,
    row_current: Vec<[i64; 3]>,
    row_previous: Vec<[i64; 3]>,
    reference_common: Vec<CommonValue<Option<u64>>>,
    observations: Vec<RawBaseObservation>,
    memory: Option<MemoryAccount>,
}

/// The capacity of a vector after it grows to hold `required` values.
fn grown(capacity: usize, required: usize) -> usize {
    if capacity >= required {
        capacity
    } else {
        capacity.saturating_mul(2).max(required).max(4)
    }
}

impl FinalizerScratch {
    #[cfg(test)]
    pub(crate) fn new() -> Self {
        Self::default()
    }

    pub(crate) fn admit_for(
        &mut self,
        proof: &MappingResult,
        budget: &MemoryBudget,
        progress_reserve_bytes: usize,
    ) -> Result<(), MapperError> {
        let mut query = 0_usize;
        let mut reference = 0_usize;
        let mut placement_units = 0_usize;
        if let Some(placement) = proof.best.as_ref() {
            let mut units = 0_usize;
            for piece in placement
                .segments
                .iter()
                .flat_map(|segment| &segment.pieces)
            {
                let q = piece.assigned_atoms.len();
                let length = piece.span.map_or(0, |s| s.end - s.start);
                let r =
                    usize::try_from(length).map_err(|_| "Finalizer reference length overflow")?;
                query = query.max(q);
                reference = reference.max(r);
                units = units.saturating_add(q).saturating_add(r).saturating_add(1);
            }
            placement_units = placement_units.max(units);
        }
        self.admit_lengths(
            query,
            reference,
            placement_units
                .saturating_mul(512)
                .saturating_sub(proof.paths.column_bytes),
            budget,
            progress_reserve_bytes,
        )
    }

    fn admit_lengths(
        &mut self,
        query: usize,
        reference: usize,
        detail_bytes: usize,
        budget: &MemoryBudget,
        progress_reserve_bytes: usize,
    ) -> Result<(), MapperError> {
        let width = reference.saturating_add(1);
        let bytes = grown(self.atoms.capacity(), query)
            .saturating_mul(std::mem::size_of::<PreparedAtom>())
            .saturating_add(
                grown(self.reference.capacity(), reference)
                    .saturating_mul(std::mem::size_of::<PreparedReferenceBase>()),
            )
            .saturating_add(
                grown(self.row_current.capacity(), width)
                    .saturating_mul(std::mem::size_of::<[i64; 3]>()),
            )
            .saturating_add(
                grown(self.row_previous.capacity(), width)
                    .saturating_mul(std::mem::size_of::<[i64; 3]>()),
            )
            .saturating_add(
                grown(self.reference_common.capacity(), query)
                    .saturating_mul(std::mem::size_of::<CommonValue<Option<u64>>>()),
            )
            .saturating_add(
                grown(self.observations.capacity(), 2)
                    .saturating_mul(std::mem::size_of::<RawBaseObservation>()),
            )
            // Detailed legal-chemistry alternatives, the certainty of the bases
            // and the accumulator coexist during one placement.
            .saturating_add(detail_bytes)
            .saturating_add(4096);
        self.memory
            .get_or_insert_with(|| MemoryAccount::new(budget, progress_reserve_bytes))
            .ensure(bytes)?;
        Ok(())
    }

    pub(crate) fn retain_capacity_credit(&mut self) -> Result<(), MapperError> {
        let bytes = self.capacity_bytes();
        if let Some(memory) = self.memory.as_mut() {
            memory.ensure(bytes)?;
        }
        Ok(())
    }

    pub(crate) fn capacity_bytes(&self) -> usize {
        self.atoms
            .capacity()
            .saturating_mul(std::mem::size_of::<PreparedAtom>())
            .saturating_add(
                self.reference
                    .capacity()
                    .saturating_mul(std::mem::size_of::<PreparedReferenceBase>()),
            )
            .saturating_add(
                self.row_current
                    .capacity()
                    .saturating_mul(std::mem::size_of::<[i64; 3]>()),
            )
            .saturating_add(
                self.row_previous
                    .capacity()
                    .saturating_mul(std::mem::size_of::<[i64; 3]>()),
            )
            .saturating_add(
                self.reference_common
                    .capacity()
                    .saturating_mul(std::mem::size_of::<CommonValue<Option<u64>>>()),
            )
            .saturating_add(
                self.observations
                    .capacity()
                    .saturating_mul(std::mem::size_of::<RawBaseObservation>()),
            )
    }
}

#[derive(Debug)]
struct ExactDetail {
    score: i64,
    columns: Vec<FinalizedColumn>,
    optimal_columns: Option<Vec<FinalizedColumn>>,
    common_correspondence: Vec<(EvidenceAtom, Option<u64>)>,
}

pub(super) fn chemistry_comparison(value: ComparisonPolicy) -> ChemistryComparison {
    match value {
        ComparisonPolicy::Dna => ChemistryComparison::Dna,
        ComparisonPolicy::Meth(MethConversion::C2T) => ChemistryComparison::C2T,
        ComparisonPolicy::Meth(MethConversion::G2A) => ChemistryComparison::G2A,
    }
}

/// What led to the confidence of a record. Only the outcome is saved.
#[cfg(any(test, feature = "diagnostics"))]
#[derive(Debug, Clone)]
pub(crate) struct PlacementEvidence {
    /// Absent for an unmapped fragment.
    pub fragment: Option<MapqEvidence>,
    /// In the order of the sources of the record.
    pub sources: Vec<ComponentConfidence>,
    pub transitions: Vec<SegmentTransitionKind>,
}

pub(super) fn build_record_shell(evidence: FragmentEvidenceView<'_, '_>) -> FragmentRecord {
    borrow_record_shell(evidence).map_bytes(<[u8]>::to_vec)
}

pub(super) fn borrow_record_shell<'a>(
    evidence: FragmentEvidenceView<'a, '_>,
) -> FragmentRecord<&'a [u8]> {
    let raw = evidence.raw();
    let extent = evidence.extent();
    let resolution = if raw.read(ReadRole::R2).is_none() {
        PhysicalResolution::SingleEnd
    } else {
        match extent {
            FragmentExtent::Direct(_) => PhysicalResolution::DirectOverlap,
            FragmentExtent::Reference(_) => PhysicalResolution::ReferenceSupported,
            FragmentExtent::Adapter(_) | FragmentExtent::AdapterOnly(_) => {
                PhysicalResolution::AdapterSupported
            }
            FragmentExtent::Open => PhysicalResolution::Unresolved,
        }
    };
    let copy_read = |read: ReadView<'a>, role| RawTemplateRead {
        sequence: read.sequence(),
        quality: read.quality(),
        template_end: evidence.template_offsets(role).end as u64,
    };
    FragmentRecord {
        ordinal: evidence.ordinal(),
        qname: raw.r1().identity(),
        r1: copy_read(raw.r1(), ReadRole::R1),
        r2: (evidence.read(ReadRole::R2)).map(|read| copy_read(read, ReadRole::R2)),
        physical: PhysicalFragmentFacts {
            resolution,
            fragment_length: extent.length().map(|length| length as u64),
        },
        equal_best_distinct_identity: false,
        search_limited: false,
        mapq: 0,
        sources: Vec::new(),
    }
}

pub(crate) fn finalize_fragment(
    evidence: FragmentEvidenceView<'_, '_>,
    proof: MappingResult,
    reference: &CanonicalReference,
    policy: WholeFragmentScorePolicy,
    scratch: &mut FinalizerScratch,
) -> Result<CapturedFragmentRecord, MapperError> {
    let MappingResult {
        best,
        equal_best_distinct_identity,
        search_limited,
        mapq_evidence,
        component_confidence,
        state_dependent,
        state_shared,
        mut paths,
        ..
    } = proof;
    let Some(first) = best else {
        let record = FragmentRecord {
            equal_best_distinct_identity,
            search_limited,
            ..build_record_shell(evidence)
        };
        return Ok(CapturedFragmentRecord::from_mapper(
            record,
            #[cfg(any(test, feature = "diagnostics"))]
            PlacementEvidence {
                fragment: mapq_evidence,
                sources: Vec::new(),
                transitions: Vec::new(),
            },
        ));
    };

    let resolved = first
        .physical_overlap_length
        .map(|length| evidence.resolved_interpretation(length));
    let evidence = resolved.as_ref().map_or(evidence, |interpretation| {
        FragmentEvidenceView::new(evidence.raw(), interpretation)
    });
    let mut record = FragmentRecord {
        equal_best_distinct_identity,
        search_limited,
        ..build_record_shell(evidence)
    };
    let detailed = detail_placement(evidence, &first, reference, policy, scratch, &mut paths)?;
    // Only methylation evidence asks which bases are certain. BAM records and
    // duplicate keys come from the alignment itself, so DNA mode skips this.
    let certain = if (first.segments.iter())
        .any(|segment| matches!(segment.comparison, ComparisonPolicy::Meth(_)))
    {
        let mut certain = Certainty::new(evidence, &detailed);
        let observations = &mut scratch.observations;
        common::mask_ambiguous_junctions(
            evidence,
            &detailed,
            reference,
            policy,
            observations,
            &mut certain,
        )
        .and_then(|()| {
            common::mask_uncertain_extensions(
                evidence,
                &detailed,
                reference,
                policy,
                observations,
                &mut certain,
            )
        })
        .and_then(|()| {
            terminal::mask_unanchored_tails(
                evidence,
                &detailed,
                reference,
                policy,
                observations,
                &mut certain,
            )
        })
        .map_err(|error| MapperError::Invalid(error.to_string()))?;
        Some(certain)
    } else {
        None
    };

    let fragment = mapq_evidence.expect("a placement has evidence");
    #[cfg(any(test, feature = "diagnostics"))]
    let (fragment, component_confidence) = {
        let mut fragment = fragment;
        let mut component_confidence = component_confidence;
        for (segment, component) in detailed.segments.iter().zip(&mut component_confidence) {
            let aligned = segment
                .iter()
                .flat_map(|piece| &piece.columns)
                .filter(|column| column.atom.is_some() && column.reference_coordinate.is_some())
                .count() as u64;
            component.evidence.aligned_atoms = aligned;
            fragment.aligned_atoms += aligned;
        }
        (fragment, component_confidence)
    };
    let confidence = FragmentConfidence {
        tied: equal_best_distinct_identity,
        search_limited,
        evidence: fragment,
        reads: [Some(&record.r1), record.r2.as_ref()],
    };
    let mapq = confidence.mapq();
    let sources = (detailed.segments.iter())
        .zip(&component_confidence)
        .zip(state_dependent)
        .enumerate()
        .map(|(index, ((segment, component), affected))| {
            let span = (segment.iter())
                .find_map(|piece| piece.span)
                .expect("finalized genomic segment has an anchor");
            let mut source = AlignedSource {
                contig_id: span.contig,
                orientation: span.orientation,
                chemistry: component.assignment.chemistry,
                mapq: confidence.source_mapq(component),
                tied: confidence.source_tied(component),
                state_dependent: false,
                has_shared_coordinates: component.assignment.has_shared_coordinates(),
                acceptance: confidence.acceptance(component),
                intervals: aligned_intervals(segment, certain.as_ref()),
            };
            if affected {
                let shared = state_shared.get(index).map_or(&[][..], Vec::as_slice);
                #[cfg(feature = "diagnostics")]
                crate::diagnostics::trace_state_dependent(&source, shared);
                source.acceptance = intersect_acceptance(source.acceptance, shared);
                source.state_dependent = source.acceptance.is_none();
            }
            source
        })
        .collect();
    record.mapq = mapq;
    record.sources = sources;
    Ok(CapturedFragmentRecord::from_mapper(
        record,
        #[cfg(any(test, feature = "diagnostics"))]
        PlacementEvidence {
            fragment: Some(fragment),
            sources: component_confidence,
            transitions: detailed.transitions,
        },
    ))
}

/// Rescoring can only restrict the coordinates admitted by the observed reads.
fn intersect_acceptance(
    original: Option<BaseAcceptance>,
    shared: &[std::ops::Range<u64>],
) -> Option<BaseAcceptance> {
    let ranges = match original? {
        BaseAcceptance::Unrivaled => shared.to_vec(),
        BaseAcceptance::Shared(ranges) => ranges
            .into_iter()
            .flat_map(|a| {
                shared.iter().filter_map(move |b| {
                    let overlap = a.start.max(b.start)..a.end.min(b.end);
                    (!overlap.is_empty()).then_some(overlap)
                })
            })
            .collect(),
    };
    (!ranges.is_empty()).then_some(BaseAcceptance::Shared(ranges))
}

/// The runs of columns of the aligned pieces. Unaligned bases are left out.
fn aligned_intervals(
    segment: &[DetailedPiece],
    certain: Option<&Certainty>,
) -> Vec<AlignedInterval> {
    let mut intervals = Vec::<AlignedInterval>::new();
    for piece in segment {
        let Some(span) = piece.span else {
            continue;
        };
        let steps = ReadRole::ALL.map(|role| {
            if span.orientation.reverses(role) {
                -1
            } else {
                1
            }
        });
        let mut next_coordinate = span.start;
        for column in &piece.columns {
            let mut read_start = [None; 2];
            for raw in column.atom.into_iter().flat_map(EvidenceAtom::observations) {
                read_start[raw.mate().index()] = Some(raw.raw_offset() as u32);
            }
            let op = match (column.atom, column.reference_coordinate) {
                (Some(atom), Some(_)) => AlignedOp::Match {
                    certain: certain.is_none_or(|certain| certain.contains(atom)),
                },
                (Some(_), None) => AlignedOp::Insertion,
                (None, _) => AlignedOp::Deletion,
            };
            let reference_start = column.reference_coordinate.unwrap_or(next_coordinate);
            next_coordinate = reference_start + u64::from(op != AlignedOp::Insertion);
            let continues = |last: &AlignedInterval| {
                last.op == op
                    && last.reference_end() == reference_start
                    && (last.read_start.iter().zip(read_start).zip(steps)).all(
                        |((&first, now), step)| {
                            first.map(|first| i64::from(first) + step * i64::from(last.length))
                                == now.map(i64::from)
                        },
                    )
            };
            match intervals.last_mut() {
                Some(last) if continues(last) => last.length += 1,
                _ => intervals.push(AlignedInterval {
                    op,
                    length: 1,
                    read_start,
                    reference_start,
                }),
            }
        }
    }
    intervals.shrink_to_fit();
    intervals
}

fn detail_placement(
    evidence: FragmentEvidenceView<'_, '_>,
    placement: &Placement,
    reference: &CanonicalReference,
    policy: WholeFragmentScorePolicy,
    scratch: &mut FinalizerScratch,
    paths: &mut SelectedPaths,
) -> Result<DetailedPlacement, MapperError> {
    // State visits anchored pieces in placement order. Clipped runs have no path.
    let mut component = 0;
    let mut prepared = paths.details.drain(..).peekable();
    let mut segments = Vec::with_capacity(placement.segments.len());
    let mut transitions = Vec::with_capacity(placement.segments.len().saturating_sub(1));
    let mut previous_mate = None;
    for segment in &placement.segments {
        let mut placed = segment.pieces.iter().filter(|piece| piece.span.is_some());
        let Some(first) = placed.next() else {
            continue;
        };
        // Unassigned runs can contain clipped bases from the other mate.
        // Use only the first and last placed observations for the join.
        let current_mate = first.assigned_atoms[0].first.mate();
        if let Some(left) = previous_mate {
            transitions.push(
                if placement.relation == FragmentRelation::Separated
                    && left == ReadRole::R1
                    && current_mate == ReadRole::R2
                {
                    SegmentTransitionKind::UnobservedTransition
                } else {
                    SegmentTransitionKind::ObservedSplit
                },
            );
        }
        previous_mate = Some(
            placed
                .next_back()
                .unwrap_or(first)
                .assigned_atoms
                .last()
                .unwrap()
                .first
                .mate(),
        );
        let mut pieces = Vec::with_capacity(segment.pieces.len());
        for piece in &segment.pieces {
            let cached = piece.span.and_then(|_| {
                let index = component;
                component += 1;
                prepared
                    .next_if(|(i, _)| *i == index)
                    .map(|(_, detail)| detail)
            });
            let detail = match cached {
                Some(detail) => detail,
                None => detail_piece(
                    evidence,
                    piece,
                    reference,
                    segment.comparison,
                    policy,
                    scratch,
                )?,
            };
            pieces.push(DetailedPiece {
                span: piece.span,
                score: detail.score,
                columns: detail.columns,
                optimal_columns: detail.optimal_columns,
                common_correspondence: detail.common_correspondence,
                chemistry: piece.span.map(|_| segment.comparison),
            });
        }
        segments.push(pieces);
    }
    #[cfg(debug_assertions)]
    {
        let detailed_score: i64 = segments
            .iter()
            .flat_map(|pieces| pieces.iter())
            .filter(|piece| piece.span.is_some())
            .map(|piece| piece.score)
            .sum();
        let expected_score: i64 = placement
            .segments
            .iter()
            .flat_map(|segment| segment.pieces.iter())
            .filter(|piece| piece.span.is_some())
            .map(|piece| piece.score)
            .sum();
        debug_assert_eq!(
            detailed_score, expected_score,
            "selected fragment alignment score differs from exact CIGAR reconstruction"
        );
    }
    debug_assert!(prepared.next().is_none());
    Ok(DetailedPlacement {
        relation: placement.relation,
        segments,
        transitions,
    })
}

fn detail_piece(
    evidence: FragmentEvidenceView<'_, '_>,
    piece: &PiecePlacement,
    reference: &CanonicalReference,
    comparison: ComparisonPolicy,
    policy: WholeFragmentScorePolicy,
    scratch: &mut FinalizerScratch,
) -> Result<ExactDetail, MapperError> {
    let Some(span) = piece.span else {
        let atoms = &piece.assigned_atoms;
        return Ok(ExactDetail {
            score: piece.score,
            columns: atoms
                .iter()
                .map(|&atom| FinalizedColumn {
                    atom: Some(atom),
                    reference_coordinate: None,
                    event: BaseEvent::Insertion,
                })
                .collect(),
            optimal_columns: None,
            common_correspondence: atoms.iter().map(|&atom| (atom, None)).collect(),
        });
    };
    let reference_len = span.end - span.start;
    let reference_sequence =
        reference.sequence_by_internal_id(span.contig, span.start, reference_len)?;
    prepare_piece(evidence, piece, &reference_sequence, comparison, scratch);
    let alignment_policy = AlignmentPolicy {
        substitution_cost: policy.substitution_cost,
        comparison,
        gap_open_cost: policy.gap_open_cost,
        gap_extend_cost: policy.gap_extend_cost,
    };
    detail_exact_span(scratch, span.start, alignment_policy, piece.score)
}

/// Gapped pieces already expanded for state scoring, in selected component
/// order. Their columns live through record construction, even when the worker
/// reuses its rolling rows for a different piece.
#[derive(Default)]
pub(super) struct SelectedPaths {
    details: Vec<(usize, ExactDetail)>,
    column_bytes: usize,
    memory: Option<MemoryAccount>,
}

impl SelectedPaths {
    #[allow(clippy::too_many_arguments)]
    pub(super) fn reconstruct(
        &mut self,
        index: usize,
        scratch: &mut FinalizerScratch,
        atoms: impl ExactSizeIterator<Item = (EvidenceAtom, [i64; 4])>,
        reference: &[u8],
        start: u64,
        policy: AlignmentPolicy,
        score: i64,
        memory: &MemoryAccount,
    ) -> Result<&[FinalizedColumn], MapperError> {
        let (n, m) = (atoms.len(), reference.len());
        let account = self.memory.get_or_insert_with(|| {
            MemoryAccount::new(&memory.budget, memory.progress_reserve_bytes)
        });
        let entries = grown(self.details.capacity(), self.details.len() + 1)
            * size_of::<(usize, ExactDetail)>();
        let columns = (n + m) * size_of::<FinalizedColumn>();
        let common = n * size_of::<(EvidenceAtom, Option<u64>)>();
        account.ensure(entries + self.column_bytes + common + 2 * columns)?;
        // The original and normalized coordinates coexist during traceback.
        scratch.admit_lengths(
            n,
            m,
            2 * n * size_of::<Option<u64>>(),
            &memory.budget,
            memory.progress_reserve_bytes,
        )?;
        scratch.atoms.clear();
        scratch
            .atoms
            .extend(atoms.map(|(atom, likelihoods)| PreparedAtom { atom, likelihoods }));
        scratch.reference.clear();
        scratch
            .reference
            .extend(reference.iter().map(|&base| prepare_reference_base(base)));
        let detail = detail_exact_span(scratch, start, policy, score);
        scratch.retain_capacity_credit()?;
        let detail = detail?;
        debug_assert_eq!(detail.score, score);
        self.column_bytes += common + columns * (1 + usize::from(detail.optimal_columns.is_some()));
        self.details.push((index, detail));
        account.ensure(crate::runtime::memory::vec_bytes(&self.details) + self.column_bytes)?;
        Ok(&self.details.last().unwrap().1.columns)
    }
}

fn prepare_piece(
    evidence: FragmentEvidenceView<'_, '_>,
    piece: &PiecePlacement,
    reference: &[u8],
    comparison: ComparisonPolicy,
    scratch: &mut FinalizerScratch,
) {
    let span = piece
        .span
        .expect("only anchored pieces require canonical detail");
    scratch.atoms.clear();
    scratch.reference.clear();
    scratch.atoms.reserve(piece.assigned_atoms.len());
    scratch.reference.reserve(reference.len());

    let mut push_atom = |atom: EvidenceAtom| {
        let likelihoods =
            atom_likelihoods(evidence, atom, span.orientation, &mut scratch.observations);
        let likelihoods = genomic_likelihoods(likelihoods, comparison);
        scratch.atoms.push(PreparedAtom { atom, likelihoods });
    };
    match span.orientation {
        GenomicOrientation::Forward => {
            for atom in piece.assigned_atoms.iter().copied() {
                push_atom(atom);
            }
        }
        GenomicOrientation::Reverse => {
            for atom in piece.assigned_atoms.iter().rev().copied() {
                push_atom(atom);
            }
        }
    }
    scratch
        .reference
        .extend(reference.iter().map(|&base| prepare_reference_base(base)));
}

fn atom_likelihoods(
    evidence: FragmentEvidenceView<'_, '_>,
    atom: EvidenceAtom,
    orientation: GenomicOrientation,
    observations: &mut Vec<RawBaseObservation>,
) -> [i64; 4] {
    observations.clear();
    observations.extend(
        atom.observations()
            .filter(|raw| evidence.mapping_eligible(raw.mate(), raw.raw_offset()))
            .map(|raw| raw_observation(evidence, raw, orientation)),
    );
    if observations.is_empty() {
        [0; 4]
    } else {
        prepare_likelihoods(observations)
    }
}

#[cfg(test)]
mod tests;
