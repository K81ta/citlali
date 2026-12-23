//! Detailed alignment for selected exact placement identities.
//!
//! Expand only the selected canonical identity into a representative traceback and
//! all-optimal common evidence, constructing `FragmentRecord` directly.

use std::io;

use crate::fragment::{FragmentEvidenceView, PhysicalOrigin, RawProvenanceInterval};
use crate::fragment_record::{
    BaseEvent, CapturedFragmentRecord, ChemistryComparison, EditRun, FragmentRecord,
    FragmentRelation, GenomicOrientation, MappingState, ObservationAnnotation,
    PhysicalFragmentFacts, PhysicalResolution, RawAtom, RawInterval, RawObservationKey,
    RawTemplateRead, RepresentativeAlignment, RepresentativeSegment, SegmentTransitionKind,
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
use crate::mapper::evidence::{raw_observation, EvidenceAtom, RawObservationId};
use crate::mapper::placement::{CanonicalSpan, MappingResult, PiecePlacement, Placement};
use crate::mapper::score::WholeFragmentScorePolicy;
use crate::reference::CanonicalReference;
use crate::runtime::memory::{MemoryAccount, MemoryBudget};

mod common;
mod detail;
mod terminal;

use detail::{detail_exact_span, representative_exact_span};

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
    pub columns: Vec<FinalizedColumn>,
    pub common_correspondence: Vec<(EvidenceAtom, Option<u64>)>,
    pub endpoint_boundaries: [Option<u64>; 2],
    pub chemistry: Option<ComparisonPolicy>,
}

#[derive(Debug)]
pub(super) struct DetailedPlacement {
    pub score: i64,
    pub relation: FragmentRelation,
    pub query_only_insertions: Vec<EvidenceAtom>,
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

    fn single(self) -> Option<T> {
        match self {
            Self::Single(value) => Some(value),
            Self::Unset | Self::Conflict => None,
        }
    }
}

#[derive(Debug, Clone, Copy)]
struct PreparedAtom {
    atom: EvidenceAtom,
    likelihoods: [i64; 4],
}

#[derive(Default)]
pub(crate) struct FinalizerScratch<'a> {
    scratch_dir: std::borrow::Cow<'a, std::path::Path>,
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

impl<'a> FinalizerScratch<'a> {
    pub(crate) fn in_dir(dir: &'a std::path::Path) -> Self {
        Self {
            scratch_dir: dir.into(),
            ..Self::default()
        }
    }

    #[cfg(test)]
    pub(crate) fn new() -> Self {
        Self {
            scratch_dir: std::env::temp_dir().into(),
            ..Self::default()
        }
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
            placement_units,
            budget,
            progress_reserve_bytes,
        )
    }

    fn admit_lengths(
        &mut self,
        query: usize,
        reference: usize,
        placement_units: usize,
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
            // Detailed legal-chemistry alternatives, representative/common
            // evidence and the accumulator coexist during one placement.
            .saturating_add(placement_units.saturating_mul(512))
            .saturating_add(4096);
        self.memory
            .get_or_insert_with(|| MemoryAccount::new(budget, progress_reserve_bytes))
            .ensure(bytes)?;
        Ok(())
    }

    /// Admit only what the representative path of one piece uses.
    fn admit_representative_lengths(
        &mut self,
        query: usize,
        reference: usize,
        memory: &MemoryAccount,
    ) -> Result<(), MapperError> {
        let bytes = grown(self.atoms.capacity(), query) * size_of::<PreparedAtom>()
            + grown(self.reference.capacity(), reference) * size_of::<PreparedReferenceBase>()
            + (grown(self.row_current.capacity(), reference + 1)
                + grown(self.row_previous.capacity(), reference + 1))
                * size_of::<[i64; 3]>();
        self.memory
            .get_or_insert_with(|| {
                MemoryAccount::new(&memory.budget, memory.progress_reserve_bytes)
            })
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
    common_correspondence: Vec<(EvidenceAtom, Option<u64>)>,
    endpoint_boundaries: [Option<u64>; 2],
}

pub(super) fn raw_key(raw: RawObservationId) -> RawObservationKey {
    RawObservationKey {
        role: raw.mate(),
        raw_offset: raw.raw_offset() as u64,
    }
}

pub(super) fn raw_atom(atom: EvidenceAtom) -> RawAtom {
    RawAtom::normalized(raw_key(atom.first), atom.second().map(raw_key))
}

pub(super) fn chemistry_comparison(value: ComparisonPolicy) -> ChemistryComparison {
    match value {
        ComparisonPolicy::Dna => ChemistryComparison::Dna,
        ComparisonPolicy::Meth(MethConversion::C2T) => ChemistryComparison::C2T,
        ComparisonPolicy::Meth(MethConversion::G2A) => ChemistryComparison::G2A,
    }
}

fn build_record_shell(
    evidence: FragmentEvidenceView<'_, '_>,
    reference_supported_overlap: bool,
) -> (
    Vec<u8>,
    RawTemplateRead,
    Option<RawTemplateRead>,
    Vec<ObservationAnnotation>,
    PhysicalFragmentFacts,
) {
    let raw = evidence.raw();
    let r1 = raw.r1();
    let physical_origin = evidence.physical_origin();
    // A single read proves the fragment length only if it reaches a unique adapter boundary.
    let physical_length =
        if raw.read(ReadRole::R2).is_none() && physical_origin == PhysicalOrigin::Adapter {
            Some(evidence.template_offsets(ReadRole::R1).end)
        } else {
            evidence.physical_overlap()
        };
    let resolution = if raw.read(ReadRole::R2).is_none() {
        PhysicalResolution::SingleEnd
    } else {
        match physical_origin {
            PhysicalOrigin::Direct => PhysicalResolution::DirectOverlap,
            PhysicalOrigin::Adapter => PhysicalResolution::AdapterSupported,
            PhysicalOrigin::Unresolved if reference_supported_overlap => {
                PhysicalResolution::ReferenceSupported
            }
            PhysicalOrigin::Unresolved => PhysicalResolution::Unresolved,
        }
    };
    let same_physical_observations = physical_length.map_or(0, |length| {
        let first = r1.sequence().len().min(length);
        let second = raw
            .read(ReadRole::R2)
            .map_or(0, |r| r.sequence().len().min(length));
        first.saturating_add(second).saturating_sub(length) as u64
    });
    let physical = PhysicalFragmentFacts {
        resolution,
        fragment_length: physical_length.map(|x| x as u64),
        adapter_read_through: physical_origin == PhysicalOrigin::Adapter,
        overlap_adapter_conflict: evidence.overlap_adapter_conflict(),
        same_physical_observations,
    };
    let copy_read = |read: ReadView<'_>, role: ReadRole| {
        let end = evidence.template_offsets(role).end;
        RawTemplateRead {
            sequence: read.sequence().to_vec(),
            quality: read.quality().to_vec(),
            template_intervals: if end > 0 {
                vec![RawInterval {
                    start: 0,
                    end: end as u64,
                }]
            } else {
                Vec::new()
            },
        }
    };
    let qname = r1.identity().to_vec();
    let r1_copy = copy_read(r1, ReadRole::R1);
    let r2_copy = evidence
        .read(ReadRole::R2)
        .map(|r| copy_read(r, ReadRole::R2));
    let annotations = normalize_annotations(
        evidence.annotations(),
        evidence.resolved_terminal_annotations(),
    );
    (qname, r1_copy, r2_copy, annotations, physical)
}

fn normalize_annotations(
    raw: &[RawProvenanceInterval],
    resolved_terminal: impl Iterator<Item = RawProvenanceInterval>,
) -> Vec<ObservationAnnotation> {
    // The owner can add at most one terminal interval per mate. Exact
    // preallocation keeps retained capacity inside record admission.
    let mut annotations = Vec::with_capacity(raw.len().saturating_add(2));
    annotations.extend(
        raw.iter()
            .cloned()
            .chain(resolved_terminal)
            .filter(|value| !value.raw_range.is_empty())
            .map(|value| ObservationAnnotation {
                role: value.role,
                raw_start: value.raw_range.start as u64,
                raw_end: value.raw_range.end as u64,
            }),
    );
    annotations
}

pub(crate) fn finalize_fragment(
    evidence: FragmentEvidenceView<'_, '_>,
    proof: MappingResult,
    reference: &CanonicalReference,
    policy: WholeFragmentScorePolicy,
    scratch: &mut FinalizerScratch,
) -> Result<(CapturedFragmentRecord, Option<MemoryAccount>), MapperError> {
    let MappingResult {
        best,
        equal_best_distinct_identity,
        search,
        mapq_evidence,
        mut component_confidence,
        state_dependent,
        ..
    } = proof;
    let Some(first) = best else {
        let (qname, r1, r2, annotations, physical) = build_record_shell(evidence, false);
        let record = FragmentRecord {
            fragment_id: evidence.fragment_id(),
            global_ordinal: evidence.global_ordinal(),
            qname,
            r1,
            r2,
            annotations,
            physical,
            state: MappingState::Unmapped,
            equal_best_distinct_identity,
            search,
            representative: None,
            all_best: None,
            mapq_evidence,
            component_confidence: Vec::new(),
        };
        return Ok((CapturedFragmentRecord::from_mapper(record), None));
    };

    let evidence = first
        .physical_overlap_length
        .map_or(evidence, |length| evidence.for_physical_overlap(length));
    let (qname, r1, r2, annotations, physical) =
        build_record_shell(evidence, first.physical_overlap_length.is_some());
    let targets = [
        r1.first_molecule_observation(ReadRole::R1, &annotations),
        r2.as_ref()
            .and_then(|read| read.first_molecule_observation(ReadRole::R2, &annotations)),
    ];
    let detailed = detail_placement(evidence, &first, reference, policy, scratch, targets)?;
    let (mut all_best, memory) = common::collect(evidence, &detailed, scratch.memory.as_ref())?;
    common::mask_ambiguous_junctions(
        evidence,
        &detailed,
        reference,
        policy,
        &mut scratch.observations,
        &mut all_best,
    )
    .map_err(|error| MapperError::Invalid(error.to_string()))?;
    common::mask_uncertain_extensions(
        evidence,
        &detailed,
        reference,
        policy,
        &mut scratch.observations,
        &mut all_best,
    )
    .map_err(|error| MapperError::Invalid(error.to_string()))?;
    terminal::mask_unanchored_tails(
        evidence,
        &detailed,
        reference,
        policy,
        &mut scratch.observations,
        &mut all_best,
    )
    .map_err(|error| MapperError::Invalid(error.to_string()))?;
    common::mask_state_dependent_cpgs(&detailed, reference, &state_dependent, &mut all_best)
        .map_err(|error| MapperError::Invalid(error.to_string()))?;

    // Masks can clear a selected observation. Do not take a new endpoint
    // farther into the read even when a surviving base has a coordinate.
    for (boundary, target) in all_best.endpoint_boundaries.iter_mut().zip(targets) {
        if boundary.is_some()
            && target
                .and_then(|raw| {
                    all_best
                        .raw_reference
                        .binary_search_by_key(&raw, |r| r.raw)
                        .ok()
                })
                .is_none_or(|i| all_best.raw_reference[i].contig_id.is_none())
        {
            *boundary = None;
        }
    }

    let (representative, total_aligned_atoms) =
        build_representative(detailed, &mut component_confidence);
    let mapq_evidence = mapq_evidence.map(|mut features| {
        features.best_score = representative.objective_score;
        features.aligned_atoms = total_aligned_atoms;
        features
    });
    let record = FragmentRecord {
        fragment_id: evidence.fragment_id(),
        global_ordinal: evidence.global_ordinal(),
        qname,
        r1,
        r2,
        annotations,
        physical,
        state: MappingState::Mapped,
        equal_best_distinct_identity,
        search,
        representative: Some(representative),
        all_best: Some(all_best),
        mapq_evidence,
        component_confidence,
    };
    Ok((CapturedFragmentRecord::from_mapper(record), memory))
}

fn build_representative(
    detailed: DetailedPlacement,
    component_confidence: &mut [crate::fragment_record::ComponentConfidence],
) -> (RepresentativeAlignment, u64) {
    let mut segments = Vec::with_capacity(detailed.segments.len());
    let mut total_aligned_atoms = 0_u64;
    for (index, segment_pieces) in detailed.segments.into_iter().enumerate() {
        let first = segment_pieces
            .iter()
            .find_map(|piece| piece.span)
            .expect("finalized genomic segment has an anchor");
        let mut start = first.start;
        let mut end = first.end;
        let column_count: usize = segment_pieces.iter().map(|piece| piece.columns.len()).sum();
        let mut columns = Vec::with_capacity(column_count);
        let mut edit_runs: Vec<EditRun> = Vec::new();
        let mut segment_aligned_atoms = 0_u64;
        for piece in segment_pieces {
            if let Some(span) = piece.span {
                start = start.min(span.start);
                end = end.max(span.end);
            }
            for column in piece.columns {
                let atom = column.atom.map(raw_atom);
                if atom.is_some() && column.reference_coordinate.is_some() {
                    segment_aligned_atoms += 1;
                }
                columns.push((atom, column.reference_coordinate));
                if let Some(last) = edit_runs.last_mut().filter(|run| run.event == column.event) {
                    last.length += 1;
                } else {
                    edit_runs.push(EditRun {
                        event: column.event,
                        length: 1,
                    });
                }
            }
        }
        if let Some(component) = component_confidence.get_mut(index) {
            component.evidence.placement.aligned_atoms = segment_aligned_atoms;
        }
        total_aligned_atoms += segment_aligned_atoms;
        segments.push(RepresentativeSegment {
            contig_id: first.contig,
            orientation: first.orientation,
            reference_range: start..end,
            columns,
            edit_runs,
        });
    }
    let query_only_insertions = detailed
        .query_only_insertions
        .into_iter()
        .map(raw_atom)
        .collect();
    (
        RepresentativeAlignment {
            relation: detailed.relation,
            objective_score: detailed.score,
            query_only_insertions,
            segments,
            transitions: detailed.transitions,
        },
        total_aligned_atoms,
    )
}

fn detail_placement(
    evidence: FragmentEvidenceView<'_, '_>,
    placement: &Placement,
    reference: &CanonicalReference,
    policy: WholeFragmentScorePolicy,
    scratch: &mut FinalizerScratch,
    targets: [Option<RawObservationKey>; 2],
) -> Result<DetailedPlacement, MapperError> {
    let mut segments = Vec::with_capacity(placement.segments.len());
    let mut query_only_insertions = Vec::new();
    for segment in &placement.segments {
        if segment.pieces.iter().all(|p| p.span.is_none()) {
            query_only_insertions.extend(
                segment
                    .pieces
                    .iter()
                    .flat_map(|p| p.assigned_atoms.iter().copied()),
            );
            continue;
        }
        let mut pieces = Vec::with_capacity(segment.pieces.len());
        for piece in &segment.pieces {
            let detail = detail_piece(
                evidence,
                piece,
                reference,
                segment.comparison,
                policy,
                scratch,
                targets,
            )?;
            pieces.push(DetailedPiece {
                span: piece.span,
                score: detail.score,
                columns: detail.columns,
                common_correspondence: detail.common_correspondence,
                endpoint_boundaries: detail.endpoint_boundaries,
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
            .map(|piece| piece.score)
            .sum();
        let expected_score: i64 = placement
            .segments
            .iter()
            .flat_map(|segment| segment.pieces.iter())
            .map(|piece| piece.score)
            .sum();
        debug_assert_eq!(
            detailed_score, expected_score,
            "selected fragment alignment score differs from exact CIGAR reconstruction"
        );
    }
    let transitions = placement
        .segments
        .iter()
        .filter(|s| s.pieces.iter().any(|p| p.span.is_some()))
        .collect::<Vec<_>>()
        .windows(2)
        .map(|pair| {
            // A leading unassigned run can contain the clipped tail
            // of the other mate. Only placed bases establish the join.
            let left = pair[0]
                .pieces
                .iter()
                .rfind(|p| p.span.is_some())
                .unwrap()
                .assigned_atoms
                .last()
                .unwrap()
                .first
                .mate();
            let right = pair[1]
                .pieces
                .iter()
                .find(|p| p.span.is_some())
                .unwrap()
                .assigned_atoms[0]
                .first
                .mate();
            if placement.relation == FragmentRelation::Separated
                && left == ReadRole::R1
                && right == ReadRole::R2
            {
                SegmentTransitionKind::UnobservedTransition
            } else {
                SegmentTransitionKind::ObservedSplit
            }
        })
        .collect();
    Ok(DetailedPlacement {
        score: placement.score,
        relation: placement.relation,
        query_only_insertions,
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
    targets: [Option<RawObservationKey>; 2],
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
            common_correspondence: atoms.iter().map(|&atom| (atom, None)).collect(),
            endpoint_boundaries: [None; 2],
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
    let end_columns = targets.map(|target| {
        let target = target?;
        let index = scratch
            .atoms
            .iter()
            .position(|atom| atom.atom.observations().any(|raw| raw_key(raw) == target))?;
        // R2 runs in the opposite physical direction; edges are in reference order.
        let after =
            (target.role == ReadRole::R2) == (span.orientation == GenomicOrientation::Forward);
        Some((index, u64::from(after)))
    });
    detail_exact_span(
        scratch,
        span.start,
        alignment_policy,
        piece.score,
        end_columns,
    )
    .map_err(|error: io::Error| MapperError::Invalid(error.to_string()))
}

/// The reference coordinate of each atom on the representative path, or `None`
/// for an insertion. Atoms are given and returned along the ascending reference.
/// The caller holds the credit of the result.
pub(super) fn representative_coordinates(
    scratch: &mut FinalizerScratch,
    atoms: impl ExactSizeIterator<Item = (EvidenceAtom, [i64; 4])>,
    reference: &[u8],
    start: u64,
    policy: AlignmentPolicy,
    score: i64,
    memory: &MemoryAccount,
) -> Result<Vec<Option<u64>>, MapperError> {
    scratch.admit_representative_lengths(atoms.len(), reference.len(), memory)?;
    scratch.atoms.clear();
    scratch
        .atoms
        .extend(atoms.map(|(atom, likelihoods)| PreparedAtom { atom, likelihoods }));
    scratch.reference.clear();
    scratch
        .reference
        .extend(reference.iter().map(|&base| prepare_reference_base(base)));
    let (found, coordinates) = representative_exact_span(scratch, start, policy, score)
        .map_err(|error| MapperError::Invalid(error.to_string()))?;
    debug_assert_eq!(found, score);
    Ok(coordinates)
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
