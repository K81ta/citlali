//! Project fragment-native coordinates and owned read observations into BAM pieces.

use noodles_sam::alignment::record::Flags;

use crate::fragment_record::{
    AlignedInterval, AlignedOp, AlignedSource, ChemistryComparison, FragmentRecord,
    GenomicOrientation,
};
use crate::input::ReadRole;
use crate::reference::CanonicalReference;

use super::encode::{BamProjectedRecord, CigarCode, CigarOp, ProjectedRecord};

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
    let mut geometry = [MateGeometry::default(); 2];
    let mut r1_records = project_mate(record, reference, r1, qname.clone(), &mut geometry[0])?;
    let mut r2_records = if let Some(r2) = r2 {
        project_mate(record, reference, r2, qname, &mut geometry[1])?
    } else {
        Vec::new()
    };
    assign_primary(&mut r1_records, geometry[0].primary);
    assign_primary(&mut r2_records, geometry[1].primary);
    for piece in r1_records.iter_mut().chain(&mut r2_records) {
        if let Some(index) = piece.segment_index {
            piece.mapq = record.sources[index].mapq;
        }
    }

    let r1_primary = primary_summary(&r1_records);
    let r2_primary = primary_summary(&r2_records);
    let proper = proper_pair(&record.sources, &r1_records, &r2_records, &geometry);
    let tlen = template_lengths(r1_primary.as_ref(), r2_primary.as_ref())?;

    let paired = r2.is_some();
    let r1_sa = sa_strings(&r1_records, reference)?;
    let r2_sa = sa_strings(&r2_records, reference)?;
    let mut output = Vec::with_capacity(r1_records.len() + r2_records.len());
    finalize_mate_records(
        &mut output,
        record.ordinal,
        r1_records,
        ReadRole::R1,
        paired,
        r2_primary.as_ref(),
        proper,
        tlen.0,
        &r1_sa,
    )?;
    finalize_mate_records(
        &mut output,
        record.ordinal,
        r2_records,
        ReadRole::R2,
        paired,
        r1_primary.as_ref(),
        proper,
        tlen.1,
        &r2_sa,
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
    geometry: &mut MateGeometry,
) -> Result<Vec<DraftRecord>, String> {
    let mut records = Vec::new();
    let role = read.role;
    for (segment_index, source) in record.sources.iter().enumerate() {
        for piece in project_source_for_mate(segment_index, source, reference, read, geometry)? {
            let reverse = source.orientation.reverses(role);
            records.push(DraftRecord {
                segment_index: Some(segment_index),
                ref_id: i32::try_from(source.contig_id)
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
                qual: oriented_quality(read.quality(), reverse)?,
            });
        }
    }
    if records.is_empty() {
        records.push(DraftRecord {
            segment_index: None,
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

fn sa_strings(
    records: &[DraftRecord],
    reference: &CanonicalReference,
) -> Result<Vec<Option<String>>, String> {
    if records.len() < 2 {
        return Ok(vec![None; records.len()]);
    }
    let primary = records.iter().position(|record| record.primary);
    let mut output = Vec::with_capacity(records.len());
    for (index, record) in records.iter().enumerate() {
        if record.segment_index.is_none() {
            output.push(None);
            continue;
        }
        let mut sa = String::new();
        // Supplementary SA tags point to their primary record first. A primary
        // record skips itself here, leaving its supplementary entries in order.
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
    ordinal: u64,
    records: Vec<DraftRecord>,
    role: ReadRole,
    paired: bool,
    mate_primary: Option<&PrimarySummary>,
    proper: bool,
    tlen: i32,
    sa: &[Option<String>],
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
            ordinal,
            segment_rank: match record.segment_index {
                Some(value) => {
                    u32::try_from(value).map_err(|_| "BAM segment rank exceeds u32".to_owned())?
                }
                None => u32::MAX,
            },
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

/// The alignments of one mate in a source: runs in which neither the raw bases
/// nor the reference coordinates leave a gap. The other mate alone can hold
/// bases between two of them.
fn mate_alignments(source: &AlignedSource, role: ReadRole) -> Vec<Vec<AlignedInterval>> {
    let reverse = source.orientation.reverses(role);
    let mut alignments = Vec::<Vec<AlignedInterval>>::new();
    // Whether the last alignment can go on, and the deletions behind it. They
    // belong to the mate only if its next raw base follows them.
    let mut open = false;
    let mut deletions = Vec::new();
    for &interval in &source.intervals {
        if interval.op == AlignedOp::Deletion {
            deletions.push(interval);
            continue;
        }
        let Some(raw) = interval.read_range(role, reverse) else {
            open = false;
            deletions.clear();
            continue;
        };
        let last = alignments.last_mut().filter(|_| open);
        let continued = last.filter(|alignment| {
            let last = alignment.last().expect("alignments are not empty");
            let last_raw = last
                .read_range(role, reverse)
                .expect("an alignment ends with a base");
            let mut reference_end = last.reference_end();
            for deletion in &deletions {
                if deletion.reference_start != reference_end {
                    return false;
                }
                reference_end = deletion.reference_end();
            }
            reference_end == interval.reference_start
                && if reverse {
                    raw.end == last_raw.start
                } else {
                    raw.start == last_raw.end
                }
        });
        match continued {
            Some(alignment) => {
                alignment.append(&mut deletions);
                alignment.push(interval);
            }
            None => {
                deletions.clear();
                alignments.push(vec![interval]);
            }
        }
        open = true;
    }
    alignments.retain(|alignment| alignment.iter().any(AlignedInterval::is_match));
    alignments
}

fn project_source_for_mate(
    segment_index: usize,
    source: &AlignedSource,
    reference: &CanonicalReference,
    read: BamRead<'_>,
    geometry: &mut MateGeometry,
) -> Result<Vec<AlignedPiece>, String> {
    let reverse = source.orientation.reverses(read.role);
    let mut pieces = Vec::new();
    for alignment in mate_alignments(source, read.role) {
        let piece = build_aligned_piece(source.contig_id, reference, read, reverse, &alignment)?;
        geometry.add_piece(
            segment_index,
            piece.pos,
            piece.end - 1,
            reverse,
            piece.raw_range.len(),
        );
        pieces.push(piece);
    }
    Ok(pieces)
}

fn build_aligned_piece(
    contig_id: u64,
    reference: &CanonicalReference,
    read: BamRead<'_>,
    reverse: bool,
    alignment: &[AlignedInterval],
) -> Result<AlignedPiece, String> {
    use std::fmt::Write as _;
    let raw_ranges = || {
        alignment
            .iter()
            .filter_map(|interval| interval.read_range(read.role, reverse))
    };
    let min_raw = raw_ranges().map(|raw| raw.start).min().unwrap_or(0) as usize;
    let end_raw = raw_ranges().map(|raw| raw.end).max().unwrap_or(0) as usize;
    let pos = alignment[0].reference_start;
    let end = alignment[alignment.len() - 1].reference_end();
    let reference_bases = reference
        .sequence_by_internal_id(contig_id, pos, end - pos)
        .map_err(|error| error.to_string())?;

    let clips = (min_raw, read.sequence().len().saturating_sub(end_raw));
    let (left_clip, right_clip) = if reverse { (clips.1, clips.0) } else { clips };
    let mut cigar = Vec::<CigarOp>::new();
    push_cigar(&mut cigar, CigarCode::S, left_clip)?;
    for interval in alignment {
        let code = match interval.op {
            // Runs that differ only in their certainty join here.
            AlignedOp::Match { .. } => CigarCode::M,
            AlignedOp::Insertion => CigarCode::I,
            AlignedOp::Deletion => CigarCode::D,
        };
        push_cigar(&mut cigar, code, interval.length as usize)?;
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
    let format_error = |_| "MD formatting failed".to_owned();
    for interval in alignment {
        let mut add_edits = |edits: u32| {
            nm = nm.checked_add(edits).ok_or("NM overflow")?;
            Ok::<_, String>(())
        };
        if interval.op == AlignedOp::Insertion {
            add_edits(interval.length)?;
            continue;
        }
        let bases = &reference_bases[(interval.reference_start - pos) as usize..]
            [..interval.length as usize];
        let Some(raw) = interval.read_range(read.role, reverse) else {
            write!(&mut md, "{match_count}^").map_err(format_error)?;
            match_count = 0;
            md.extend(bases.iter().map(|base| base.to_ascii_uppercase() as char));
            add_edits(interval.length)?;
            continue;
        };
        let raw_bases = &read.sequence()[raw.start as usize..raw.end as usize];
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
                write!(&mut md, "{match_count}").map_err(format_error)?;
                md.push(reference_base.to_ascii_uppercase() as char);
                match_count = 0;
                add_edits(1)?;
            }
        }
    }
    write!(&mut md, "{match_count}").map_err(format_error)?;
    Ok(AlignedPiece {
        raw_range: min_raw..end_raw,
        pos,
        end,
        cigar,
        nm,
        md,
    })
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

fn oriented_quality(quality: &[u8], reverse: bool) -> Result<Vec<u8>, String> {
    let mut decoded = decode_quality(quality)?;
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

fn complement_base(base: u8) -> u8 {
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
) -> Result<Vec<BamProjectedRecord>, String> {
    let base = project_fragment(record, reference)?;
    Ok(base
        .into_iter()
        .map(|alignment| {
            let multi_source = alignment.mapped() && record.sources.len() > 1;
            let conversion = alignment
                .mapped()
                .then(|| record.sources[alignment.segment_rank as usize].chemistry)
                .filter(|chemistry| *chemistry != ChemistryComparison::Dna);
            BamProjectedRecord {
                conversion,
                record: alignment,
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
