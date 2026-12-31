//! Project fragment-native coordinates and owned read observations into BAM pieces.

use std::mem::take;

use noodles_sam::alignment::record::Flags;

use crate::fragment_record::{
    AlignedInterval, AlignedOp, AlignedSource, ChemistryComparison, FragmentRecord,
    GenomicOrientation,
};
use crate::input::ReadRole;
use crate::output::complement_base;
use crate::reference::CanonicalReference;
use crate::runtime::memory::{vec_bytes, Capacity};

use super::encode::{encode, BamProjectedRecord, CigarCode, CigarOp, ProjectedRecord};
use super::{BamOutputError, BamRecord};

#[derive(Clone, Copy)]
struct BamRead<'a> {
    role: ReadRole,
    sequence: &'a [u8],
    quality: &'a [u8],
}

#[derive(Default)]
struct DraftRecord {
    segment_index: Option<usize>,
    ref_id: i32,
    pos: i32,
    end: i32,
    reverse: bool,
    cigar: Vec<CigarOp>,
    nm: Option<u32>,
    md: String,
    sa: String,
    primary: bool,
    mapq: u8,
}

/// Drafts stay in their slots between fragments. Only the populated prefix of
/// each mate participates in primary selection and supplementary links.
#[derive(Default)]
pub(crate) struct BamProjectionScratch {
    drafts: [Vec<DraftRecord>; 2],
    reference_bases: Vec<u8>,
    encode: BamEncodeScratch,
}

#[derive(Default)]
struct BamEncodeScratch {
    seq: Vec<u8>,
    qual: Vec<u8>,
    mc: [String; 2],
}

impl BamProjectionScratch {
    /// Check the input-dependent expansion before building any draft. A
    /// supplementary record repeats the whole read and the other pieces'
    /// names and CIGARs. Large deletions also require reference and MD
    /// storage even when the raw input is short.
    pub(super) fn admit(
        &mut self,
        record: &FragmentRecord<impl std::ops::Deref<Target = [u8]>>,
        reference: &CanonicalReference,
        read_group: &str,
        capacity: Capacity,
    ) -> Result<(), BamOutputError> {
        let mut needed = 0usize;
        let mut copies = [0usize; 2];
        let mut mate_cigar = [0usize; 2];
        for (role, read) in [
            (ReadRole::R1, Some(&record.r1)),
            (ReadRole::R2, record.r2.as_ref()),
        ] {
            let Some(read) = read else { continue };
            let i = role.index();
            let mut links = 0usize;
            for source in &record.sources {
                let contig = reference
                    .contig_by_internal_id(source.contig_id)
                    .map_err(|e| BamOutputError::Projection(e.to_string()))?;
                for alignment in source.mate_alignments(role) {
                    copies[i] += 1;
                    let span = alignment
                        .last()
                        .unwrap()
                        .reference_end()
                        .saturating_sub(alignment[0].reference_start);
                    let span = usize::try_from(span).unwrap_or(usize::MAX);
                    let ops = alignment.len().saturating_add(2); // terminal clips
                    let cigar = ops.saturating_mul(11); // decimal u32 and operation
                    mate_cigar[i] = mate_cigar[i].max(cigar);
                    links = links
                        .saturating_add(contig.name.len() + 32)
                        .saturating_add(cigar);
                    // Reference, MD in draft and encoded form, and CIGARs.
                    needed = needed
                        .saturating_add(span.saturating_mul(11))
                        .saturating_add(ops.saturating_mul(2 * size_of::<CigarOp>() + 4));
                }
            }
            copies[i] = copies[i].max(1);
            let bases = read.sequence.len();
            let row = 128 + record.qname.len() + read_group.len() + size_of::<BamRecord>();
            needed =
                needed
                    .saturating_add(bases.saturating_mul(2))
                    .saturating_add(copies[i].saturating_mul(
                        row.saturating_add(bases).saturating_add(bases.div_ceil(2)),
                    ))
                    .saturating_add(links.saturating_mul(copies[i] - 1).saturating_mul(3));
        }
        for i in 0..2 {
            needed = needed
                .saturating_add(mate_cigar[1 - i].saturating_mul(copies[i].saturating_add(2)));
        }
        capacity.check(needed).map_err(BamOutputError::Resource)?;
        if self.heap_bytes() > capacity.limit_bytes() - needed {
            *self = Self::default();
        }
        Ok(())
    }

    /// Retained worker storage, excluding the records passed to the sorter.
    pub(crate) fn heap_bytes(&self) -> usize {
        self.reference_bases.capacity()
            + self.encode.seq.capacity()
            + self.encode.qual.capacity()
            + self.encode.mc.iter().map(String::capacity).sum::<usize>()
            + self
                .drafts
                .iter()
                .map(|drafts| {
                    vec_bytes(drafts)
                        + drafts
                            .iter()
                            .map(|draft| {
                                vec_bytes(&draft.cigar) + draft.md.capacity() + draft.sa.capacity()
                            })
                            .sum::<usize>()
                })
                .sum::<usize>()
    }
}

/// The caller validates the read name and accounts for worker scratch and the
/// returned records separately. No intermediate record vector is required.
pub(crate) fn project_and_encode_with_scratch(
    record: &FragmentRecord<impl std::ops::Deref<Target = [u8]>>,
    reference: &CanonicalReference,
    read_group: &str,
    scratch: &mut BamProjectionScratch,
) -> Result<Vec<BamRecord>, BamOutputError> {
    let mut output = Vec::with_capacity(1 + usize::from(record.r2.is_some()));
    project_into(record, reference, scratch, |projected| {
        output.push(encode(projected, read_group)?);
        Ok(())
    })?;
    Ok(output)
}

#[cfg(test)]
pub(super) fn project_record_fragment<'a>(
    record: &'a FragmentRecord,
    reference: &CanonicalReference,
) -> Result<Vec<BamProjectedRecord<&'a [u8]>>, String> {
    let mut output = Vec::with_capacity(1 + usize::from(record.r2.is_some()));
    project_into(
        record,
        reference,
        &mut BamProjectionScratch::default(),
        |projected| {
            output.push(take(projected));
            Ok(())
        },
    )
    .map_err(|error| match error {
        BamOutputError::Projection(message) => message,
        error => error.to_string(),
    })?;
    Ok(output)
}

#[cfg(test)]
fn project_fragment<'a>(
    record: &'a FragmentRecord,
    reference: &CanonicalReference,
) -> Result<Vec<ProjectedRecord<&'a [u8]>>, String> {
    Ok(project_record_fragment(record, reference)?
        .into_iter()
        .map(|p| p.record)
        .collect())
}

fn project_into<'a>(
    record: &'a FragmentRecord<impl std::ops::Deref<Target = [u8]>>,
    reference: &CanonicalReference,
    scratch: &mut BamProjectionScratch,
    mut emit: impl FnMut(&mut BamProjectedRecord<&'a [u8]>) -> Result<(), BamOutputError>,
) -> Result<(), BamOutputError> {
    let reads = [
        Some(BamRead {
            role: ReadRole::R1,
            sequence: &record.r1.sequence,
            quality: &record.r1.quality,
        }),
        record.r2.as_ref().map(|read| BamRead {
            role: ReadRole::R2,
            sequence: &read.sequence,
            quality: &read.quality,
        }),
    ];
    let mut geometry = [MateGeometry::default(); 2];
    let mut counts = [0; 2];
    for read in reads.into_iter().flatten() {
        let i = read.role.index();
        let drafts = &mut scratch.drafts[i];
        for (segment, source) in record.sources.iter().enumerate() {
            append_source(
                segment,
                source,
                reference,
                read,
                &mut geometry[i],
                drafts,
                &mut scratch.reference_bases,
            )
            .map_err(BamOutputError::Projection)?;
        }
        counts[i] = geometry[i].pieces.max(1);
        if geometry[i].pieces == 0 {
            let draft = draft_at(drafts, 0);
            draft.segment_index = None;
            draft.ref_id = -1;
            draft.pos = -1;
            draft.end = -1;
            draft.reverse = false;
            draft.nm = None;
            draft.primary = true;
            draft.mapq = 0;
        }
        let records = &mut drafts[..counts[i]];
        assign_primary(records, geometry[i].primary);
        sa_strings(records, reference).map_err(BamOutputError::Projection)?;
    }
    let [r1, r2] = &mut scratch.drafts;
    let [r1, r2] = [&mut r1[..counts[0]], &mut r2[..counts[1]]];
    let proper = proper_pair(&record.sources, r1, r2, &geometry);
    let [mc1, mc2] = &mut scratch.encode.mc;
    let first = primary_summary(r1, mc1, record.r2.is_some());
    let second = primary_summary(r2, mc2, true);
    let (t1, t2) =
        template_lengths(first.as_ref(), second.as_ref()).map_err(BamOutputError::Projection)?;
    // An unmapped mate takes the position of its mapped mate, including
    // RNEXT and PNEXT on both mates, so sorting keeps them together.
    let shared = if record.r2.is_some() {
        first.xor(second)
    } else {
        None
    };
    for (read, records, mate, tlen) in [(reads[0], r1, second, t1), (reads[1], r2, first, t2)] {
        if let Some(read) = read {
            finalize_mate_records(
                record,
                records,
                read,
                mate,
                shared,
                proper,
                tlen,
                &mut scratch.encode,
                &mut emit,
            )?;
        }
    }
    Ok(())
}

fn draft_at(records: &mut Vec<DraftRecord>, index: usize) -> &mut DraftRecord {
    if index == records.len() {
        records.push(DraftRecord::default());
    }
    let draft = &mut records[index];
    draft.cigar.clear();
    draft.md.clear();
    draft.sa.clear();
    draft
}

fn assign_primary(records: &mut [DraftRecord], raw: Option<RawPrimary>) {
    let Some(raw) = raw else { return };
    // The geometry describes a piece that was projected unchanged.
    let record = records
        .iter_mut()
        .find(|r| {
            r.segment_index == Some(raw.segment)
                && i64::from(if r.reverse { r.end - 1 } else { r.pos }) == raw.five_prime as i64
        })
        .expect("the primary geometry comes from a projected piece");
    record.primary = true;
}

#[derive(Clone, Copy)]
struct PrimarySummary {
    ref_id: i32,
    pos: i32,
    end: i32,
    reverse: bool,
}

fn primary_summary(
    records: &[DraftRecord],
    mc: &mut String,
    paired: bool,
) -> Option<PrimarySummary> {
    mc.clear();
    let record = records
        .iter()
        .find(|record| record.primary && record.segment_index.is_some())?;
    if paired {
        write_cigar(mc, &record.cigar);
    }
    Some(PrimarySummary {
        ref_id: record.ref_id,
        pos: record.pos,
        end: record.end,
        reverse: record.reverse,
    })
}

fn proper_pair(
    sources: &[AlignedSource],
    r1: &[DraftRecord],
    r2: &[DraftRecord],
    geometry: &[MateGeometry; 2],
) -> bool {
    let [source] = sources else { return false };
    let [first, second] = geometry;
    if first.pieces != 1 || second.pieces != 1 {
        return false;
    }
    let ([r1], [r2]) = (r1, r2) else { return false };
    if r1.segment_index.is_none() || r2.segment_index.is_none() {
        return false;
    }
    match source.orientation {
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

fn sa_strings(records: &mut [DraftRecord], reference: &CanonicalReference) -> Result<(), String> {
    use std::fmt::Write as _;
    if records.len() < 2 {
        return Ok(());
    }
    let primary = records.iter().position(|record| record.primary);
    for index in 0..records.len() {
        let mut sa = take(&mut records[index].sa);
        // Supplementary SA tags point to the primary first. A primary
        // skips itself, leaving the supplementary entries in order.
        let ordered = primary
            .into_iter()
            .chain((0..records.len()).filter(|&i| Some(i) != primary));
        for i in ordered {
            let other = &records[i];
            if i == index || other.segment_index.is_none() {
                continue;
            }
            let contig = reference
                .contig_by_internal_id(other.ref_id as u64)
                .map_err(|error| error.to_string())?;
            let strand = if other.reverse { '-' } else { '+' };
            write!(sa, "{},{},{strand},", contig.name, i64::from(other.pos) + 1)
                .expect("writing to a String");
            write_cigar(&mut sa, &other.cigar);
            write!(sa, ",{},{};", other.mapq, other.nm.unwrap_or(0)).expect("writing to a String");
        }
        records[index].sa = sa;
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn finalize_mate_records<'a>(
    fragment: &'a FragmentRecord<impl std::ops::Deref<Target = [u8]>>,
    records: &mut [DraftRecord],
    read: BamRead<'_>,
    mate_primary: Option<PrimarySummary>,
    shared: Option<PrimarySummary>,
    proper: bool,
    tlen: i32,
    scratch: &mut BamEncodeScratch,
    emit: &mut impl FnMut(&mut BamProjectedRecord<&'a [u8]>) -> Result<(), BamOutputError>,
) -> Result<(), BamOutputError> {
    let role = read.role;
    let paired = fragment.r2.is_some();
    let mc = &mut scratch.mc[1 - role.index()];
    let count = records.len();
    for (index, record) in records.iter_mut().enumerate() {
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

        let (next_ref_id, next_pos) = shared
            .or(mate_primary)
            .map(|mate| (mate.ref_id, mate.pos))
            .unwrap_or((-1, -1));
        let (ref_id, pos) = if !mapped_record && shared.is_some() {
            (next_ref_id, next_pos)
        } else {
            (record.ref_id, record.pos)
        };
        orient_sequence(read.sequence, record.reverse, &mut scratch.seq)
            .map_err(BamOutputError::Projection)?;
        orient_quality(read.quality, record.reverse, &mut scratch.qual)
            .map_err(BamOutputError::Projection)?;
        let segment_rank = match record.segment_index {
            Some(value) => u32::try_from(value).map_err(|_| {
                BamOutputError::Projection("BAM segment rank exceeds u32".to_owned())
            })?,
            None => u32::MAX,
        };
        let conversion = record
            .segment_index
            .map(|i| fragment.sources[i].chemistry)
            .filter(|chemistry| *chemistry != ChemistryComparison::Dna);
        let mut projected = BamProjectedRecord {
            conversion,
            multi_source: mapped_record && fragment.sources.len() > 1,
            equal_best: fragment.equal_best_distinct_identity,
            record: ProjectedRecord {
                qname: &fragment.qname[..],
                flag: flags.bits(),
                ref_id,
                pos,
                mapq: record.mapq,
                cigar: take(&mut record.cigar),
                next_ref_id,
                next_pos,
                tlen: if record.primary { tlen } else { 0 },
                seq: take(&mut scratch.seq),
                qual: take(&mut scratch.qual),
                nm: record.nm,
                md: mapped_record.then(|| take(&mut record.md)),
                sa: (!record.sa.is_empty()).then(|| take(&mut record.sa)),
                mate_cigar: mate_primary.map(|_| {
                    if index + 1 == count {
                        take(mc)
                    } else {
                        mc.clone()
                    }
                }),
                ordinal: fragment.ordinal,
                segment_rank,
            },
        };
        // An owning collector takes the fields. Immediate encoding leaves the
        // buffers here so the next piece or fragment can reuse them.
        debug_assert_eq!(projected.record.mapped(), mapped_record);
        let result = emit(&mut projected);
        let fields = projected.record;
        record.cigar = fields.cigar;
        if let Some(md) = fields.md {
            record.md = md;
        }
        if let Some(sa) = fields.sa {
            record.sa = sa;
        }
        scratch.seq = fields.seq;
        scratch.qual = fields.qual;
        if let Some(cigar) = fields.mate_cigar
            && index + 1 == count
        {
            *mc = cigar;
        }
        result?;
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

#[cfg(test)]
fn project_source_for_mate(
    segment_index: usize,
    source: &AlignedSource,
    reference: &CanonicalReference,
    read: BamRead<'_>,
    geometry: &mut MateGeometry,
) -> Result<Vec<DraftRecord>, String> {
    let mut pieces = Vec::new();
    append_source(
        segment_index,
        source,
        reference,
        read,
        geometry,
        &mut pieces,
        &mut Vec::new(),
    )?;
    Ok(pieces)
}

fn append_source(
    segment_index: usize,
    source: &AlignedSource,
    reference: &CanonicalReference,
    read: BamRead<'_>,
    geometry: &mut MateGeometry,
    drafts: &mut Vec<DraftRecord>,
    reference_bases: &mut Vec<u8>,
) -> Result<(), String> {
    let reverse = source.orientation.reverses(read.role);
    for alignment in source.mate_alignments(read.role) {
        let draft = draft_at(drafts, geometry.pieces);
        let aligned = build_aligned_piece(
            source.contig_id,
            reference,
            read,
            reverse,
            alignment,
            draft,
            reference_bases,
        )?;
        geometry.add_piece(
            segment_index,
            draft.pos as u64,
            draft.end as u64 - 1,
            reverse,
            aligned,
        );
        draft.segment_index = Some(segment_index);
        draft.ref_id = i32::try_from(source.contig_id)
            .map_err(|_| "BAM reference id exceeds i32".to_owned())?;
        draft.reverse = reverse;
        draft.primary = false;
        draft.mapq = source.mapq;
    }
    Ok(())
}

fn build_aligned_piece(
    contig_id: u64,
    reference: &CanonicalReference,
    read: BamRead<'_>,
    reverse: bool,
    alignment: &[AlignedInterval],
    draft: &mut DraftRecord,
    reference_bases: &mut Vec<u8>,
) -> Result<usize, String> {
    use std::fmt::Write as _;
    // mate_alignments gives a contiguous run with no terminal deletions.
    // Its two ends delimit the raw read span, including terminal insertions.
    let first = &alignment[0];
    let last = &alignment[alignment.len() - 1];
    let (low, high) = if reverse {
        (last, first)
    } else {
        (first, last)
    };
    let raw = |interval: &AlignedInterval| {
        interval
            .read_range(read.role, reverse)
            .expect("piece ends consume read bases")
    };
    let min_raw = raw(low).start as usize;
    let end_raw = raw(high).end as usize;
    let pos = first.reference_start;
    let end = last.reference_end();
    reference_bases.clear();
    reference
        .append_sequence(
            contig_id,
            pos,
            end - pos,
            reference_bases,
            &crate::reference::BASE_PAIRS,
        )
        .map_err(|error| error.to_string())?;

    let clips = (min_raw, read.sequence.len().saturating_sub(end_raw));
    let (left_clip, right_clip) = if reverse { (clips.1, clips.0) } else { clips };
    let cigar = &mut draft.cigar;
    push_cigar(cigar, CigarCode::S, left_clip)?;
    let mut read_consumed = left_clip + right_clip;
    let mut nm = 0_u32;
    let md = &mut draft.md;
    let mut match_count = 0_u32;
    let format_error = |_| "MD formatting failed".to_owned();
    for interval in alignment {
        let mut add_edits = |edits: u32| {
            nm = nm.checked_add(edits).ok_or("NM overflow")?;
            Ok::<_, String>(())
        };
        let len = interval.length as usize;
        match interval.op {
            // Runs that differ only in their certainty join in the CIGAR.
            AlignedOp::Match { .. } => {
                push_cigar(cigar, CigarCode::M, len)?;
                read_consumed += len;
            }
            AlignedOp::Insertion => {
                push_cigar(cigar, CigarCode::I, len)?;
                read_consumed += len;
                add_edits(interval.length)?;
                continue;
            }
            AlignedOp::Deletion => push_cigar(cigar, CigarCode::D, len)?,
        }
        let bases = &reference_bases[(interval.reference_start - pos) as usize..]
            [..interval.length as usize];
        let Some(raw) = interval.read_range(read.role, reverse) else {
            write!(md, "{match_count}^").map_err(format_error)?;
            match_count = 0;
            md.extend(bases.iter().map(|base| base.to_ascii_uppercase() as char));
            add_edits(interval.length)?;
            continue;
        };
        let raw_bases = read
            .sequence
            .get(raw.start as usize..raw.end as usize)
            .ok_or("projected interval exceeds raw read length")?;
        for (index, &reference_base) in bases.iter().enumerate() {
            let read_base = if reverse {
                complement_base(raw_bases[raw_bases.len() - 1 - index])
            } else {
                raw_bases[index]
            };
            // SAM NM counts only definite A/C/G/T matches. Keep MD
            // consistent with the edit count at ambiguous positions.
            if read_base.eq_ignore_ascii_case(&reference_base)
                && matches!(reference_base, b'A' | b'C' | b'G' | b'T')
            {
                match_count += 1;
            } else {
                write!(md, "{match_count}").map_err(format_error)?;
                md.push(reference_base.to_ascii_uppercase() as char);
                match_count = 0;
                add_edits(1)?;
            }
        }
    }
    push_cigar(cigar, CigarCode::S, right_clip)?;
    if read_consumed != read.sequence.len() {
        return Err(format!(
            "projected CIGAR consumes {read_consumed} read bases but raw read has {}",
            read.sequence.len()
        ));
    }

    write!(md, "{match_count}").map_err(format_error)?;
    draft.pos =
        i32::try_from(pos).map_err(|_| "BAM alignment coordinate exceeds i32".to_owned())?;
    draft.end = i32::try_from(end).map_err(|_| "BAM alignment end exceeds i32".to_owned())?;
    draft.nm = Some(nm);
    Ok((min_raw..end_raw).len())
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

fn write_cigar(output: &mut String, cigar: &[CigarOp]) {
    use std::fmt::Write as _;
    for op in cigar {
        write!(output, "{}{}", op.len, op.code.as_char()).expect("writing to a String");
    }
}

#[cfg(test)]
fn cigar_string(cigar: &[CigarOp]) -> String {
    let mut output = String::new();
    write_cigar(&mut output, cigar);
    output
}

fn orient_sequence(sequence: &[u8], reverse: bool, output: &mut Vec<u8>) -> Result<(), String> {
    output.clear();
    if reverse {
        output.reserve(sequence.len());
        for &base in sequence.iter().rev() {
            output.push(complement_base_checked(base)?);
        }
    } else {
        output.extend_from_slice(sequence);
    }
    Ok(())
}

#[cfg(test)]
fn oriented_sequence(sequence: &[u8], reverse: bool) -> Result<Vec<u8>, String> {
    let mut output = Vec::new();
    orient_sequence(sequence, reverse, &mut output)?;
    Ok(output)
}

fn orient_quality(quality: &[u8], reverse: bool, output: &mut Vec<u8>) -> Result<(), String> {
    output.clear();
    output.reserve(quality.len());
    for &value in quality {
        output.push(
            value
                .checked_sub(b'!')
                .ok_or_else(|| "FASTQ quality is below Phred+33 range".to_owned())?,
        );
    }
    if reverse {
        output.reverse();
    }
    Ok(())
}

fn complement_base_checked(base: u8) -> Result<u8, String> {
    let complemented = complement_base(base);
    if complemented == 0 {
        Err(format!("invalid IUPAC base 0x{base:02x}"))
    } else {
        Ok(complemented)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn worker_reuses_buffers_across_split_unmapped_and_single_end_reads() {
        use crate::fragment_record::{BaseAcceptance, RawTemplateRead};
        let temp = tempfile::tempdir().unwrap();
        let fasta = temp.path().join("ref.fa");
        let prepared = temp.path().join("ref");
        std::fs::write(&fasta, b">chr1\nACGTACGTACGTACGT\n").unwrap();
        crate::reference::test_support::prepare_reference_base(&fasta, &prepared).unwrap();
        let reference = CanonicalReference::open(&prepared).unwrap();
        let read = RawTemplateRead {
            sequence: b"ACGTACGT".to_vec(),
            quality: b"ABCDEFGH".to_vec(),
            template_end: 8,
        };
        let source = |offset: u32| AlignedSource {
            contig_id: 0,
            orientation: GenomicOrientation::Forward,
            chemistry: ChemistryComparison::C2T,
            mapq: 42,
            tied: false,
            state_dependent: false,
            has_shared_coordinates: false,
            acceptance: Some(BaseAcceptance::Unrivaled),
            intervals: vec![AlignedInterval {
                op: AlignedOp::Match { certain: true },
                length: 4,
                read_start: [Some(offset), Some(7 - offset)],
                reference_start: u64::from(offset) * 2,
            }],
        };
        let split = FragmentRecord {
            ordinal: 1,
            qname: b"split".to_vec(),
            r1: read.clone(),
            r2: Some(read),
            physical: Default::default(),
            equal_best_distinct_identity: true,
            search_limited: false,
            mapq: 42,
            sources: vec![source(0), source(4)],
        };
        let mut pair = split.clone();
        pair.sources.truncate(1);
        let mut partial = pair.clone();
        partial.sources[0].intervals[0].read_start[1] = None;
        let mut single = partial.clone();
        single.r2 = None;
        let mut unmapped = pair.clone();
        unmapped.sources.clear();
        let mut scratch = BamProjectionScratch::default();
        for record in [&split, &pair, &partial, &unmapped, &single, &pair, &split] {
            let before = scratch.heap_bytes();
            assert!(matches!(
                scratch.admit(record, &reference, "rg", Capacity::new(1).unwrap()),
                Err(BamOutputError::Resource(_))
            ));
            assert_eq!(scratch.heap_bytes(), before);
            scratch
                .admit(record, &reference, "rg", Capacity::new(1 << 20).unwrap())
                .unwrap();
            let projected = project_record_fragment(record, &reference).unwrap();
            assert!(projected
                .iter()
                .all(|p| std::ptr::eq(p.record.qname, record.qname.as_slice())));
            let expected: Vec<_> = projected.iter().map(|p| encode(p, "rg").unwrap()).collect();
            let actual =
                project_and_encode_with_scratch(record, &reference, "rg", &mut scratch).unwrap();
            assert_eq!(actual, expected);
            assert!(scratch.heap_bytes() > 0);
        }
    }

    #[test]
    fn reverse_sequence_preserves_case_and_checks_iupac_bytes() {
        assert_eq!(oriented_sequence(b"uURy", true).unwrap(), b"rYAa");
        assert_eq!(
            oriented_sequence(b"?", true).unwrap_err(),
            "invalid IUPAC base 0x3f"
        );
    }

    #[test]
    fn primary_template_span_requires_two_mates_on_the_same_contig() {
        let r1 = PrimarySummary {
            ref_id: 0,
            pos: 10,
            end: 26,
            reverse: false,
        };
        let r2 = PrimarySummary {
            reverse: true,
            ..r1
        };
        assert_eq!(template_lengths(Some(&r1), Some(&r2)).unwrap(), (16, -16));
        assert_eq!(template_lengths(Some(&r1), None).unwrap(), (0, 0));
        assert_eq!(template_lengths(None, Some(&r2)).unwrap(), (0, 0));
        assert_eq!(
            template_lengths(Some(&r1), Some(&PrimarySummary { ref_id: 1, ..r2 })).unwrap(),
            (0, 0)
        );
        let split_primary = PrimarySummary {
            pos: 30,
            end: 46,
            ..r2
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
