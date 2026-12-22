//! Project fragment-native coordinates and owned read observations into BAM pieces.

use noodles_sam::alignment::record::Flags;

use crate::fragment_record::{
    BaseEvent, ChemistryComparison, ComponentAssignment, FragmentRecord, GenomicOrientation,
    MappingState, RawAtom, RepresentativeAlignment, RepresentativeSegment,
};
use crate::input::ReadRole;
use crate::reference::CanonicalReference;

use super::quantification::Quantification;
use super::sort_record::{
    BamDuplicateState, BamProjectedRecord, ChemistryTag, CigarCode, CigarOp, ProjectedRecord,
};
use super::BamProjection;

#[derive(Clone, Copy)]
struct BamRead<'a> {
    role: ReadRole,
    sequence: &'a [u8],
    quality: &'a [u8],
}

impl BamRead<'_> {
    fn sequence(&self) -> &[u8] {
        self.sequence
    }

    fn quality(&self) -> &[u8] {
        self.quality
    }
}

#[derive(Clone)]
struct DraftRecord {
    segment_index: Option<usize>,
    piece_index: usize,
    ref_id: i32,
    pos: i32,
    end: i32,
    reverse: bool,
    cigar: Vec<CigarOp>,
    nm: Option<u32>,
    md: Option<String>,
    primary: bool,
    mapq: u8,
    qname: Vec<u8>,
    seq: Vec<u8>,
    qual: Vec<u8>,
}

fn project_fragment(
    record: &FragmentRecord,
    reference: &CanonicalReference,
    projection: BamProjection,
) -> Result<Vec<ProjectedRecord>, String> {
    let r1 = BamRead {
        role: ReadRole::R1,
        sequence: &record.r1.sequence,
        quality: &record.r1.quality,
    };
    let r2 = record.r2.as_ref().map(|read| BamRead {
        role: ReadRole::R2,
        sequence: &read.sequence,
        quality: &read.quality,
    });
    let qname = record.qname.clone();
    let state = record.state;
    let best = if matches!(state, MappingState::Unmapped) {
        None
    } else {
        record.representative.as_ref()
    };
    let quant = best
        .filter(|_| projection == BamProjection::Quantification)
        .map(|alignment| Quantification::new(record, alignment));
    let mut geometry = [MateGeometry::default(); 2];
    let mut r1_records = project_mate(
        record,
        reference,
        r1,
        qname.clone(),
        best,
        quant.as_ref(),
        &mut geometry[0],
    )?;
    let mut r2_records = if let Some(r2) = r2 {
        project_mate(
            record,
            reference,
            r2,
            qname,
            best,
            quant.as_ref(),
            &mut geometry[1],
        )?
    } else {
        Vec::new()
    };
    let r1_origin = assign_primary(&mut r1_records, geometry[0].primary);
    let r2_origin = assign_primary(&mut r2_records, geometry[1].primary);
    let component_primary = !(r1_origin && r2_origin);
    for piece in r1_records.iter_mut().chain(&mut r2_records) {
        if let Some(index) = piece.segment_index {
            let source = (!piece.primary || component_primary).then_some(index);
            piece.mapq = record.projected_mapq(source).ok_or(
                "mapped alignment lacks stored placement confidence or evidence for BAM export",
            )?;
        }
    }

    let r1_primary = primary_summary(&r1_records);
    let r2_primary = primary_summary(&r2_records);
    let proper = proper_pair(best, &r1_records, &r2_records, &geometry);
    let tlen = template_lengths(r1_primary.as_ref(), r2_primary.as_ref())?;

    let paired = r2.is_some();
    let r1_sa = sa_strings(&r1_records, reference)?;
    let r2_sa = sa_strings(&r2_records, reference)?;
    let mut output = Vec::with_capacity(r1_records.len() + r2_records.len());
    finalize_mate_records(
        &mut output,
        state,
        record.global_ordinal,
        r1_records,
        ReadRole::R1,
        paired,
        r2_primary.as_ref(),
        proper,
        tlen.0,
        &r1_sa,
        component_primary,
    )?;
    finalize_mate_records(
        &mut output,
        state,
        record.global_ordinal,
        r2_records,
        ReadRole::R2,
        paired,
        r1_primary.as_ref(),
        proper,
        tlen.1,
        &r2_sa,
        component_primary,
    )?;
    // An unmapped mate takes the position of its mapped mate, so that sorting keeps them together.
    if paired && let Some(mapped) = r1_primary.xor(r2_primary) {
        for record in &mut output {
            if !record.mapped() {
                (record.ref_id, record.pos) = (mapped.ref_id, mapped.pos);
            }
            (record.next_ref_id, record.next_pos) = (mapped.ref_id, mapped.pos);
        }
    }
    Ok(output)
}

fn project_mate(
    record: &FragmentRecord,
    reference: &CanonicalReference,
    read: BamRead<'_>,
    qname: Vec<u8>,
    best: Option<&RepresentativeAlignment>,
    quant: Option<&Quantification>,
    geometry: &mut MateGeometry,
) -> Result<Vec<DraftRecord>, String> {
    let mut records = Vec::new();
    let role = read.role;
    if let Some(best) = best {
        for (segment_index, segment) in best.segments.iter().enumerate() {
            let pieces = project_segment_for_mate(
                segment_index,
                segment,
                record,
                reference,
                read,
                quant,
                geometry,
            )?;
            for (piece_index, piece) in pieces.into_iter().enumerate() {
                let reverse = segment.orientation.reverses(role);
                records.push(DraftRecord {
                    segment_index: Some(segment_index),
                    piece_index,
                    ref_id: i32::try_from(segment.contig_id)
                        .map_err(|_| "BAM reference id exceeds i32".to_owned())?,
                    pos: i32::try_from(piece.pos)
                        .map_err(|_| "BAM alignment coordinate exceeds i32".to_owned())?,
                    end: i32::try_from(piece.end)
                        .map_err(|_| "BAM alignment end exceeds i32".to_owned())?,
                    reverse,
                    cigar: piece.cigar,
                    nm: Some(piece.nm),
                    md: Some(piece.md),
                    primary: false,
                    mapq: 0,
                    qname: qname.clone(),
                    seq: oriented_sequence(read.sequence(), reverse)?,
                    qual: oriented_quality(
                        read.quality(),
                        reverse,
                        quant.map(|q| (q.quality(role), piece.raw_range)),
                    )?,
                });
            }
        }
    }
    if records.is_empty() {
        records.push(DraftRecord {
            segment_index: None,
            piece_index: 0,
            ref_id: -1,
            pos: -1,
            end: -1,
            reverse: false,
            cigar: Vec::new(),
            nm: None,
            md: None,
            primary: true,
            mapq: 0,
            qname,
            seq: read.sequence().to_vec(),
            qual: decode_quality(read.quality())?,
        });
    }
    Ok(records)
}

fn assign_primary(records: &mut [DraftRecord], raw: Option<RawPrimary>) -> bool {
    let Some(raw) = raw else { return true };
    let exact = records.iter().position(|r| {
        r.segment_index == Some(raw.segment)
            && i64::from(if r.reverse { r.end - 1 } else { r.pos }) == raw.five_prime as i64
    });
    let winner = exact.or_else(|| {
        records
            .iter()
            .enumerate()
            .filter(|(_, r)| r.segment_index.is_some())
            .max_by_key(|(i, r)| {
                let aligned: u64 = r
                    .cigar
                    .iter()
                    .filter(|op| matches!(op.code, CigarCode::M | CigarCode::I))
                    .map(|op| u64::from(op.len))
                    .sum();
                (
                    r.segment_index == Some(raw.segment),
                    aligned,
                    std::cmp::Reverse(*i),
                )
            })
            .map(|(i, _)| i)
    });
    if let Some(index) = winner {
        records[index].primary = true;
    }
    exact.is_some()
}

#[derive(Clone)]
struct PrimarySummary {
    ref_id: i32,
    pos: i32,
    end: i32,
    reverse: bool,
    cigar: String,
}

fn primary_summary(records: &[DraftRecord]) -> Option<PrimarySummary> {
    records
        .iter()
        .find(|record| record.primary && record.segment_index.is_some())
        .map(|record| PrimarySummary {
            ref_id: record.ref_id,
            pos: record.pos,
            end: record.end,
            reverse: record.reverse,
            cigar: cigar_string(&record.cigar),
        })
}

fn proper_pair(
    best: Option<&RepresentativeAlignment>,
    r1: &[DraftRecord],
    r2: &[DraftRecord],
    geometry: &[MateGeometry; 2],
) -> bool {
    let Some([segment]) = best.map(|alignment| alignment.segments.as_slice()) else {
        return false;
    };
    // Clipping must not turn a discontinuous or outward-order raw pair into a proper pair.
    let [first, second] = geometry;
    if first.pieces != 1 || second.pieces != 1 {
        return false;
    }
    let ([r1], [r2]) = (r1, r2) else { return false };
    if r1.segment_index.is_none() || r2.segment_index.is_none() {
        return false;
    }
    match segment.orientation {
        GenomicOrientation::Forward => first.start <= second.start,
        GenomicOrientation::Reverse => second.start <= first.start,
    }
}

fn template_lengths(
    r1: Option<&PrimarySummary>,
    r2: Option<&PrimarySummary>,
) -> Result<(i32, i32), String> {
    let (Some(r1), Some(r2)) = (r1, r2) else {
        return Ok((0, 0));
    };
    if r1.ref_id != r2.ref_id {
        return Ok((0, 0));
    }
    let left = r1.pos.min(r2.pos);
    let right = r1.end.max(r2.end);
    let span = right
        .checked_sub(left)
        .ok_or_else(|| "template span underflow".to_owned())?;
    if r1.pos <= r2.pos {
        Ok((span, -span))
    } else {
        Ok((-span, span))
    }
}

fn sa_strings(
    records: &[DraftRecord],
    reference: &CanonicalReference,
) -> Result<Vec<Option<String>>, String> {
    let mut output = Vec::with_capacity(records.len());
    for (index, record) in records.iter().enumerate() {
        if record.segment_index.is_none() {
            output.push(None);
            continue;
        }
        let mut sa = String::new();
        for (other_index, other) in records.iter().enumerate() {
            if other_index == index || other.segment_index.is_none() {
                continue;
            }
            let contig = reference
                .contig_by_internal_id(other.ref_id as u64)
                .map_err(|error| error.to_string())?;
            let strand = if other.reverse { '-' } else { '+' };
            let cigar = cigar_string(&other.cigar);
            let nm = other.nm.unwrap_or(0);
            use std::fmt::Write as _;
            write!(
                &mut sa,
                "{},{},{},{},{},{};",
                contig.name,
                i64::from(other.pos) + 1,
                strand,
                cigar,
                other.mapq,
                nm
            )
            .map_err(|_| "failed to format SA tag".to_owned())?;
        }
        output.push((!sa.is_empty()).then_some(sa));
    }
    Ok(output)
}

#[allow(clippy::too_many_arguments)]
fn finalize_mate_records(
    output: &mut Vec<ProjectedRecord>,
    state: MappingState,
    global_ordinal: u64,
    records: Vec<DraftRecord>,
    role: ReadRole,
    paired: bool,
    mate_primary: Option<&PrimarySummary>,
    proper: bool,
    tlen: i32,
    sa: &[Option<String>],
    component_primary: bool,
) -> Result<(), String> {
    for (index, record) in records.into_iter().enumerate() {
        let mapped_record = record.segment_index.is_some();
        let mut flags = Flags::empty();
        if paired {
            flags |= Flags::SEGMENTED;
            flags |= match role {
                ReadRole::R1 => Flags::FIRST_SEGMENT,
                ReadRole::R2 => Flags::LAST_SEGMENT,
            };
        }
        if !mapped_record {
            flags |= Flags::UNMAPPED;
        } else if record.reverse {
            flags |= Flags::REVERSE_COMPLEMENTED;
        }
        if paired {
            if let Some(mate_primary) = mate_primary {
                if mate_primary.reverse {
                    flags |= Flags::MATE_REVERSE_COMPLEMENTED;
                }
            } else {
                flags |= Flags::MATE_UNMAPPED;
            }
        }
        if mapped_record && !record.primary {
            flags |= Flags::SUPPLEMENTARY;
        }
        if proper && record.primary && mapped_record {
            flags |= Flags::PROPERLY_SEGMENTED;
        }

        let (next_ref_id, next_pos) = mate_primary
            .map(|mate| (mate.ref_id, mate.pos))
            .unwrap_or((-1, -1));
        output.push(ProjectedRecord {
            qname: record.qname,
            flag: flags.bits(),
            ref_id: record.ref_id,
            pos: record.pos,
            mapq: record.mapq,
            cigar: record.cigar,
            next_ref_id,
            next_pos,
            tlen: if record.primary { tlen } else { 0 },
            seq: record.seq,
            qual: record.qual,
            nm: record.nm,
            md: record.md,
            sa: sa.get(index).cloned().flatten(),
            mate_cigar: mate_primary.map(|mate| mate.cigar.clone()),
            component_primary: component_primary && record.primary && mapped_record,
            state,
            global_ordinal,
            mate_rank: role as u8,
            segment_rank: match record.segment_index {
                Some(value) => {
                    u32::try_from(value).map_err(|_| "BAM segment rank exceeds u32".to_owned())?
                }
                None => u32::MAX,
            },
            piece_rank: u32::try_from(record.piece_index)
                .map_err(|_| "BAM piece rank exceeds u32".to_owned())?,
        });
    }
    Ok(())
}

#[derive(Clone, Copy, Default)]
struct MateGeometry {
    pieces: usize,
    start: u64,
    primary: Option<RawPrimary>,
}

#[derive(Clone, Copy)]
struct RawPrimary {
    segment: usize,
    aligned: usize,
    five_prime: u64,
}

impl MateGeometry {
    fn add_piece(&mut self, segment: usize, start: u64, last: u64, reverse: bool, aligned: usize) {
        self.pieces += 1;
        self.start = start;
        // Pieces arrive in segment and piece order, the tie-break for raw primary placement.
        if self.primary.is_none_or(|p| aligned > p.aligned) {
            self.primary = Some(RawPrimary {
                segment,
                aligned,
                five_prime: if reverse { last } else { start },
            });
        }
    }
}

struct AlignedPiece {
    raw_range: std::ops::Range<usize>,
    pos: u64,
    end: u64,
    cigar: Vec<CigarOp>,
    nm: u32,
    md: String,
}

#[derive(Clone, Copy)]
pub(super) struct ColumnForMate {
    raw_offset: Option<usize>,
    ref_pos: Option<u64>,
    event: BaseEvent,
    break_before: bool,
    retained: bool,
}

pub(super) fn unassigned_column(
    (atom, reference_pos): &(Option<RawAtom>, Option<u64>),
    assignment: &ComponentAssignment,
) -> bool {
    // Source intervals include affine insertions. Query-only pieces share the
    // insertion event but neither observation of their atoms is assigned.
    reference_pos.is_none()
        && atom.is_some_and(|atom| {
            !assignment
                .pieces
                .iter()
                .flat_map(|piece| &piece.raw_intervals)
                .any(|raw| {
                    raw.role == atom.first.role
                        && (raw.interval.start..raw.interval.end).contains(&atom.first.raw_offset)
                })
        })
}

/// The raw ranges represented by mapped CIGAR pieces, including aligned insertions.
/// A raw cycle covered by any piece is not soft-clipped, even for a split alignment.
pub(crate) fn raw_aligned_spans(record: &FragmentRecord) -> [Vec<std::ops::Range<usize>>; 2] {
    ReadRole::ALL.map(|role| {
        let mut spans = Vec::new();
        if let Some(placement) = &record.representative {
            for (segment, component) in placement.segments.iter().zip(&record.component_confidence)
            {
                for group in column_groups(segment, &component.assignment, role, None) {
                    if group.iter().any(|c| c.ref_pos.is_some())
                        && let Some(span) = raw_span(&group)
                    {
                        spans.push(span);
                    }
                }
            }
        }
        spans
    })
}

fn raw_span(columns: &[ColumnForMate]) -> Option<std::ops::Range<usize>> {
    let mut offsets = columns.iter().filter_map(|c| c.raw_offset);
    let first = offsets.next()?;
    let last = offsets.next_back().unwrap_or(first);
    Some(first.min(last)..first.max(last) + 1)
}

fn column_groups(
    segment: &RepresentativeSegment,
    assignment: &ComponentAssignment,
    role: ReadRole,
    quant: Option<&Quantification>,
) -> Vec<Vec<ColumnForMate>> {
    let events = segment
        .edit_runs
        .iter()
        .flat_map(|run| std::iter::repeat_n(run.event, run.length as usize));
    let reverse = segment.orientation.reverses(role);
    let step: isize = if reverse { -1 } else { 1 };
    let mut columns = Vec::new();
    let mut pending_break = true;
    let mut previous_owner: Option<(usize, usize)> = None;
    for (index, (column, event)) in segment.columns.iter().zip(events).enumerate() {
        let Some(atom) = column.0 else {
            continue; // Deletions are resolved at their right physical flank.
        };
        let owner = atom
            .observations()
            .find(|raw| raw.role == role)
            .filter(|_| !unassigned_column(column, assignment));
        let Some(raw) = owner else {
            previous_owner = None;
            pending_break = true;
            continue;
        };
        // Owned atoms already refer to positions in the corresponding raw read.
        let raw_offset = raw.raw_offset as usize;
        if let Some((left, offset)) = previous_owner
            && left + 1 < index
            && offset.checked_add_signed(step) == Some(raw_offset)
        {
            // Only D columns separate these consecutive physical atoms.
            columns.extend(
                segment.columns[left + 1..index]
                    .iter()
                    .map(|c| ColumnForMate {
                        raw_offset: None,
                        ref_pos: c.1,
                        event: BaseEvent::Deletion,
                        break_before: false,
                        retained: true,
                    }),
            );
        }
        columns.push(ColumnForMate {
            raw_offset: Some(raw_offset),
            ref_pos: column.1,
            event,
            break_before: pending_break,
            retained: quant.is_none_or(|q| q.retains(atom, role)),
        });
        previous_owner = Some((index, raw_offset));
        pending_break = false;
    }

    let mut groups = Vec::<Vec<ColumnForMate>>::new();
    let mut current = Vec::new();
    let mut last_raw = None::<usize>;
    let mut last_ref = None::<u64>;
    for column in columns {
        let raw_break = column.raw_offset.is_some_and(|raw| {
            last_raw.is_some_and(|previous| {
                isize::try_from(previous)
                    .ok()
                    .and_then(|value| value.checked_add(step))
                    .and_then(|value| usize::try_from(value).ok())
                    != Some(raw)
            })
        });
        let ref_break = column.ref_pos.is_some_and(|position| {
            last_ref.is_some_and(|previous| previous.checked_add(1) != Some(position))
        });
        if !current.is_empty() && (column.break_before || raw_break || ref_break) {
            groups.push(std::mem::take(&mut current));
            last_raw = None;
            last_ref = None;
        }
        if let Some(raw) = column.raw_offset {
            last_raw = Some(raw);
        }
        if let Some(position) = column.ref_pos {
            last_ref = Some(position);
        }
        current.push(column);
    }
    if !current.is_empty() {
        groups.push(current);
    }

    groups
}

fn project_segment_for_mate(
    segment_index: usize,
    segment: &RepresentativeSegment,
    record: &FragmentRecord,
    reference: &CanonicalReference,
    read: BamRead<'_>,
    quant: Option<&Quantification>,
    geometry: &mut MateGeometry,
) -> Result<Vec<AlignedPiece>, String> {
    let reverse = segment.orientation.reverses(read.role);
    let groups = column_groups(
        segment,
        &record.component_confidence[segment_index].assignment,
        read.role,
        quant,
    );
    let mut pieces = Vec::new();
    for group in groups {
        if quant.is_none() || group.iter().all(|c| c.retained) {
            if let Some(piece) = build_aligned_piece(segment, reference, read, reverse, &group)? {
                geometry.add_piece(
                    segment_index,
                    piece.pos,
                    piece.end - 1,
                    reverse,
                    piece.raw_range.len(),
                );
                pieces.push(piece);
            }
            continue;
        }
        // This group contains a removed raw observation, so it consumed query before clipping.
        let mut reference_positions = group.iter().filter_map(|c| c.ref_pos);
        if let Some(start) = reference_positions.next() {
            let last = reference_positions.next_back().unwrap_or(start);
            geometry.add_piece(
                segment_index,
                start,
                last,
                reverse,
                group.iter().filter(|c| c.raw_offset.is_some()).count(),
            );
        }
        for retained in group.split(|c| !c.retained) {
            // A deletion requires flanking query observations in this projection.
            let Some(start) = retained.iter().position(|c| c.raw_offset.is_some()) else {
                continue;
            };
            let end = retained
                .iter()
                .rposition(|c| c.raw_offset.is_some())
                .expect("nonempty query");
            if let Some(piece) =
                build_aligned_piece(segment, reference, read, reverse, &retained[start..=end])?
            {
                pieces.push(piece);
            }
        }
    }
    Ok(pieces)
}

fn build_aligned_piece(
    segment: &RepresentativeSegment,
    reference: &CanonicalReference,
    read: BamRead<'_>,
    reverse: bool,
    columns: &[ColumnForMate],
) -> Result<Option<AlignedPiece>, String> {
    let Some(raw_range) = raw_span(columns) else {
        return Ok(None);
    };
    let ref_positions = columns
        .iter()
        .filter_map(|column| column.ref_pos)
        .collect::<Vec<_>>();
    if ref_positions.is_empty() {
        return Ok(None);
    }

    let pos = *ref_positions.first().expect("nonempty reference positions");
    let end = ref_positions
        .last()
        .and_then(|last| last.checked_add(1))
        .ok_or_else(|| "BAM reference end overflow".to_owned())?;
    let span = end
        .checked_sub(pos)
        .ok_or_else(|| "BAM reference span underflow".to_owned())?;
    let reference_bases = reference
        .sequence_by_internal_id(segment.contig_id, pos, span)
        .map_err(|error| error.to_string())?;

    let min_raw = raw_range.start;
    let max_raw = raw_range.end - 1;
    let (left_clip, right_clip) = if reverse {
        (read.sequence().len().saturating_sub(max_raw + 1), min_raw)
    } else {
        (min_raw, read.sequence().len().saturating_sub(max_raw + 1))
    };

    let mut cigar = Vec::<CigarOp>::new();
    push_cigar(&mut cigar, CigarCode::S, left_clip)?;
    for column in columns {
        let code = match column.event {
            BaseEvent::Insertion => CigarCode::I,
            BaseEvent::Deletion => CigarCode::D,
            BaseEvent::Exact
            | BaseEvent::ChemistryConsistent
            | BaseEvent::OtherSubstitution
            | BaseEvent::Unresolved => {
                if column.ref_pos.is_some() {
                    CigarCode::M
                } else {
                    CigarCode::I
                }
            }
        };
        push_cigar(&mut cigar, code, 1)?;
    }
    push_cigar(&mut cigar, CigarCode::S, right_clip)?;
    let read_consumed = cigar
        .iter()
        .filter(|op| matches!(op.code, CigarCode::M | CigarCode::I | CigarCode::S))
        .map(|op| op.len as usize)
        .sum::<usize>();
    if read_consumed != read.sequence().len() {
        return Err(format!(
            "projected CIGAR consumes {read_consumed} read bases but raw read has {}",
            read.sequence().len()
        ));
    }

    let mut nm = 0_u32;
    let mut md = String::new();
    let mut match_count = 0_u32;
    let mut index = 0usize;
    while index < columns.len() {
        let column = columns[index];
        match (column.ref_pos, column.event) {
            (None, _) => {
                nm = nm.checked_add(1).ok_or_else(|| "NM overflow".to_owned())?;
                index += 1;
            }
            (Some(_), BaseEvent::Deletion) => {
                use std::fmt::Write as _;
                write!(&mut md, "{match_count}^").map_err(|_| "MD formatting failed".to_owned())?;
                match_count = 0;
                while index < columns.len() && columns[index].event == BaseEvent::Deletion {
                    let reference_pos = columns[index]
                        .ref_pos
                        .ok_or_else(|| "deletion column lacks reference coordinate".to_owned())?;
                    let base = reference_bases[(reference_pos - pos) as usize];
                    md.push(base.to_ascii_uppercase() as char);
                    nm = nm.checked_add(1).ok_or_else(|| "NM overflow".to_owned())?;
                    index += 1;
                }
            }
            (Some(_), _) => {
                let raw_offset = column
                    .raw_offset
                    .ok_or_else(|| "read-consuming column lacks raw coordinate".to_owned())?;
                let reference_pos = column
                    .ref_pos
                    .ok_or_else(|| "match column lacks reference coordinate".to_owned())?;
                let raw_base = read.sequence()[raw_offset];
                let read_base = if reverse {
                    complement_base(raw_base)
                } else {
                    raw_base
                };
                let reference_base = reference_bases[(reference_pos - pos) as usize];
                if read_base.eq_ignore_ascii_case(&reference_base) {
                    match_count = match_count
                        .checked_add(1)
                        .ok_or_else(|| "MD match count overflow".to_owned())?;
                } else {
                    use std::fmt::Write as _;
                    write!(&mut md, "{match_count}")
                        .map_err(|_| "MD formatting failed".to_owned())?;
                    md.push(reference_base.to_ascii_uppercase() as char);
                    match_count = 0;
                    nm = nm.checked_add(1).ok_or_else(|| "NM overflow".to_owned())?;
                }
                index += 1;
            }
        }
    }
    use std::fmt::Write as _;
    write!(&mut md, "{match_count}").map_err(|_| "MD formatting failed".to_owned())?;
    Ok(Some(AlignedPiece {
        raw_range: min_raw..max_raw + 1,
        pos,
        end,
        cigar,
        nm,
        md,
    }))
}

fn push_cigar(cigar: &mut Vec<CigarOp>, code: CigarCode, len: usize) -> Result<(), String> {
    if len == 0 {
        return Ok(());
    }
    let mut remaining = u64::try_from(len).map_err(|_| "CIGAR length overflow".to_owned())?;
    while remaining != 0 {
        let take = remaining.min((1_u64 << 28) - 1) as u32;
        if let Some(last) = cigar.last_mut() {
            if last.code == code && u64::from(last.len) + u64::from(take) < (1_u64 << 28) {
                last.len += take;
                remaining -= u64::from(take);
                continue;
            }
        }
        cigar.push(CigarOp { len: take, code });
        remaining -= u64::from(take);
    }
    Ok(())
}

fn cigar_string(cigar: &[CigarOp]) -> String {
    let mut output = String::new();
    use std::fmt::Write as _;
    for op in cigar {
        let _ = write!(&mut output, "{}{}", op.len, op.code.as_char());
    }
    output
}

fn decode_quality(quality: &[u8]) -> Result<Vec<u8>, String> {
    quality
        .iter()
        .map(|value| {
            value
                .checked_sub(b'!')
                .ok_or_else(|| "FASTQ quality is below Phred+33 range".to_owned())
        })
        .collect()
}

fn oriented_sequence(sequence: &[u8], reverse: bool) -> Result<Vec<u8>, String> {
    if reverse {
        sequence
            .iter()
            .rev()
            .map(|base| complement_base_checked(*base))
            .collect()
    } else {
        Ok(sequence.to_vec())
    }
}

fn oriented_quality(
    quality: &[u8],
    reverse: bool,
    adjusted: Option<(&[u8], std::ops::Range<usize>)>,
) -> Result<Vec<u8>, String> {
    let mut decoded = decode_quality(quality)?;
    if let Some((adjusted, raw_range)) = adjusted {
        for (base, &phred33) in decoded[raw_range.clone()]
            .iter_mut()
            .zip(&adjusted[raw_range])
        {
            *base = phred33 - b'!';
        }
    }
    if reverse {
        decoded.reverse();
    }
    Ok(decoded)
}

fn complement_base_checked(base: u8) -> Result<u8, String> {
    let complemented = complement_base(base);
    if complemented == 0 {
        Err(format!("invalid IUPAC base 0x{base:02x}"))
    } else {
        Ok(complemented)
    }
}

pub(super) fn complement_base(base: u8) -> u8 {
    let lower = base.is_ascii_lowercase();
    let upper = match base.to_ascii_uppercase() {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' | b'U' => b'A',
        b'R' => b'Y',
        b'Y' => b'R',
        b'S' => b'S',
        b'W' => b'W',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'D' => b'H',
        b'H' => b'D',
        b'V' => b'B',
        b'N' => b'N',
        _ => return 0,
    };
    if lower {
        upper.to_ascii_lowercase()
    } else {
        upper
    }
}

pub(super) fn project_record_fragment(
    record: &FragmentRecord,
    reference: &CanonicalReference,
    projection: BamProjection,
) -> Result<Vec<BamProjectedRecord>, String> {
    let base = project_fragment(record, reference, projection)?;
    let mut chemistry = ChemistryTag::default();
    if let Some(best) = &record.all_best {
        for point in &best.raw_reference {
            if point.reference_coordinate.is_some() {
                chemistry.add(point.chemistry);
            }
        }
    } else {
        chemistry.add(None);
    }
    Ok(base
        .into_iter()
        .map(|alignment| {
            let multi_source = alignment.mapped()
                && record
                    .representative
                    .as_ref()
                    .is_some_and(|best| best.segments.len() > 1);
            let conversion = alignment
                .mapped()
                .then(|| {
                    record.component_confidence[alignment.segment_rank as usize]
                        .assignment
                        .chemistry
                })
                .filter(|chemistry| *chemistry != ChemistryComparison::Dna);
            BamProjectedRecord {
                conversion,
                record: alignment,
                source_id: record.fragment_id.source_id(),
                chemistry,
                duplicate_state: BamDuplicateState::Singleton,
                molecular_observation: None,
                multi_source,
                equal_best: record.equal_best_distinct_identity,
            }
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn primary_template_span_requires_two_mates_on_the_same_contig() {
        let r1 = PrimarySummary {
            ref_id: 0,
            pos: 10,
            end: 26,
            reverse: false,
            cigar: "16M".to_owned(),
        };
        let r2 = PrimarySummary {
            reverse: true,
            ..r1.clone()
        };
        assert_eq!(template_lengths(Some(&r1), Some(&r2)).unwrap(), (16, -16));
        assert_eq!(template_lengths(Some(&r1), None).unwrap(), (0, 0));
        assert_eq!(template_lengths(None, Some(&r2)).unwrap(), (0, 0));
        assert_eq!(
            template_lengths(
                Some(&r1),
                Some(&PrimarySummary {
                    ref_id: 1,
                    ..r2.clone()
                })
            )
            .unwrap(),
            (0, 0)
        );
        let split_primary = PrimarySummary {
            pos: 30,
            end: 46,
            ..r2.clone()
        };
        assert_eq!(
            template_lengths(Some(&r1), Some(&split_primary)).unwrap(),
            (36, -36)
        );
        assert_eq!(
            template_lengths(Some(&split_primary), Some(&r1)).unwrap(),
            (-36, 36)
        );
    }
}

#[cfg(test)]
#[path = "projection_tests.rs"]
mod projection_tests;
