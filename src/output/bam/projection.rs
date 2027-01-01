//! Project fragment-native coordinates and owned read observations into BAM pieces.

use std::ops::Range;

use noodles_sam::alignment::record::Flags;

use crate::fragment_record::{
    AlignedInterval, AlignedOp, AlignedSource, ChemistryComparison, FragmentRecord,
    GenomicOrientation,
};
use crate::input::ReadRole;
use crate::output::complement_base;
use crate::reference::CanonicalReference;
use crate::runtime::memory::{vec_bytes, Capacity};

use super::encode::{encode, CigarCode, CigarOp, ProjectedRecord};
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
    nm: u32,
    md: String,
    sa_entry: Range<usize>,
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
    mc: String,
    sa: [String; 2],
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
        for role in ReadRole::ALL {
            let Some(read) = record.raw_read(role) else {
                continue;
            };
            let i = role.index();
            let mut links = 0usize;
            for source in &record.sources {
                let contig = &reference.contigs()[source.contig_id as usize];
                for alignment in source.mate_alignments(role) {
                    copies[i] += 1;
                    // Each mate alignment is nonempty and contiguous on the reference.
                    let span = alignment[alignment.len() - 1].reference_end()
                        - alignment[0].reference_start;
                    let span = span as usize;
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
            + self.encode.mc.capacity()
            + self.encode.sa.iter().map(String::capacity).sum::<usize>()
            + self
                .drafts
                .iter()
                .map(|drafts| {
                    vec_bytes(drafts)
                        + drafts
                            .iter()
                            .map(|draft| vec_bytes(&draft.cigar) + draft.md.capacity())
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
    let reads = ReadRole::ALL.map(|role| {
        record.raw_read(role).map(|read| BamRead {
            role,
            sequence: &read.sequence,
            quality: &read.quality,
        })
    });
    let mut geometry = [MateGeometry::default(); 2];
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
        if geometry[i].pieces == 0 {
            let draft = draft_at(drafts, 0);
            draft.segment_index = None;
            draft.ref_id = -1;
            draft.pos = -1;
            draft.end = -1;
            draft.reverse = false;
            draft.nm = 0;
            draft.mapq = 0;
            geometry[i].pieces = 1;
        }
        // One primary-first SA list per mate. Encoding skips the row’s own entry.
        if geometry[i].pieces > 1 {
            let primary = geometry[i].primary;
            let sa = &mut scratch.encode.sa[i];
            sa.clear();
            for j in
                std::iter::once(primary).chain((0..geometry[i].pieces).filter(|&j| j != primary))
            {
                let piece = &mut drafts[j];
                let start = sa.len();
                sa.push_str(&reference.contigs()[piece.ref_id as usize].name);
                sa.push(',');
                sa.push_str(itoa::Buffer::new().format(piece.pos + 1));
                sa.push_str(if piece.reverse { ",-," } else { ",+," });
                write_cigar(sa, &piece.cigar);
                sa.push(',');
                sa.push_str(itoa::Buffer::new().format(piece.mapq));
                sa.push(',');
                sa.push_str(itoa::Buffer::new().format(piece.nm));
                sa.push(';');
                piece.sa_entry = start..sa.len();
            }
        }
    }
    let [r1, r2] = &scratch.drafts;
    let [r1, r2] = [&r1[..geometry[0].pieces], &r2[..geometry[1].pieces]];
    let mut output = Vec::with_capacity(r1.len() + r2.len());
    let first = (!r2.is_empty())
        .then(|| &r1[geometry[0].primary])
        .filter(|r| r.segment_index.is_some());
    let second = r2
        .get(geometry[1].primary)
        .filter(|r| r.segment_index.is_some());
    let proper = proper_pair(&record.sources, r1, r2);
    let (t1, t2) = template_lengths(first, second);
    // An unmapped mate takes the position of its mapped mate, including
    // RNEXT and PNEXT on both mates, so sorting keeps them together.
    let shared = first.xor(second);
    for (read, records, mate, tlen) in [(reads[0], r1, second, t1), (reads[1], r2, first, t2)] {
        if let Some(read) = read {
            finalize_mate_records(
                record,
                records,
                geometry[read.role.index()].primary,
                read,
                mate,
                shared,
                proper,
                tlen,
                &mut scratch.encode,
                read_group,
                &mut output,
            )?;
        }
    }
    Ok(output)
}

fn draft_at(records: &mut Vec<DraftRecord>, index: usize) -> &mut DraftRecord {
    if index == records.len() {
        records.push(DraftRecord::default());
    }
    let draft = &mut records[index];
    draft.cigar.clear();
    draft.md.clear();
    draft
}

fn proper_pair(sources: &[AlignedSource], r1: &[DraftRecord], r2: &[DraftRecord]) -> bool {
    let [source] = sources else { return false };
    let ([r1], [r2]) = (r1, r2) else { return false };
    if r1.segment_index.is_none() || r2.segment_index.is_none() {
        return false;
    }
    match source.orientation {
        GenomicOrientation::Forward => r1.pos <= r2.pos,
        GenomicOrientation::Reverse => r2.pos <= r1.pos,
    }
}

fn template_lengths(r1: Option<&DraftRecord>, r2: Option<&DraftRecord>) -> (i32, i32) {
    let (Some(r1), Some(r2)) = (r1, r2) else {
        return (0, 0);
    };
    if r1.ref_id != r2.ref_id {
        return (0, 0);
    }
    // Mapped endpoints come from nonnegative coordinates checked to fit i32.
    let span = r1.end.max(r2.end) - r1.pos.min(r2.pos);
    if r1.pos <= r2.pos {
        (span, -span)
    } else {
        (-span, span)
    }
}

#[allow(clippy::too_many_arguments)]
fn finalize_mate_records(
    fragment: &FragmentRecord<impl std::ops::Deref<Target = [u8]>>,
    records: &[DraftRecord],
    primary: usize,
    read: BamRead<'_>,
    mate_primary: Option<&DraftRecord>,
    shared: Option<&DraftRecord>,
    proper: bool,
    tlen: i32,
    scratch: &mut BamEncodeScratch,
    read_group: &str,
    output: &mut Vec<BamRecord>,
) -> Result<(), BamOutputError> {
    let role = read.role;
    let paired = fragment.r2.is_some();
    let sa = &scratch.sa[role.index()];
    let mate_cigar = if let Some(mate) = mate_primary {
        scratch.mc.clear();
        write_cigar(&mut scratch.mc, &mate.cigar);
        Some(scratch.mc.as_str())
    } else {
        None
    };
    let mut mate_flags = Flags::empty();
    if paired {
        mate_flags |= Flags::SEGMENTED;
        mate_flags |= match role {
            ReadRole::R1 => Flags::FIRST_SEGMENT,
            ReadRole::R2 => Flags::LAST_SEGMENT,
        };
        match mate_primary {
            Some(mate) if mate.reverse => mate_flags |= Flags::MATE_REVERSE_COMPLEMENTED,
            None => mate_flags |= Flags::MATE_UNMAPPED,
            _ => {}
        }
    }
    if proper {
        mate_flags |= Flags::PROPERLY_SEGMENTED;
    }
    let (next_ref_id, next_pos) = shared
        .or(mate_primary)
        .map_or((-1, -1), |mate| (mate.ref_id, mate.pos));
    let mut orientation = None;
    for (index, record) in records.iter().enumerate() {
        let mapped_record = record.segment_index.is_some();
        let mut flags = mate_flags;
        if !mapped_record {
            flags |= Flags::UNMAPPED;
        } else if record.reverse {
            flags |= Flags::REVERSE_COMPLEMENTED;
        }
        if index != primary {
            flags |= Flags::SUPPLEMENTARY;
        }
        let (ref_id, pos) = if !mapped_record && shared.is_some() {
            (next_ref_id, next_pos)
        } else {
            (record.ref_id, record.pos)
        };
        if orientation != Some(record.reverse) {
            if record.reverse {
                scratch.seq.clear();
                scratch
                    .seq
                    .extend(read.sequence.iter().rev().copied().map(complement_base));
            }
            scratch.qual.clear();
            let scores = read.quality.iter().map(|&q| q - b'!');
            if record.reverse {
                scratch.qual.extend(scores.rev());
            } else {
                scratch.qual.extend(scores);
            }
            orientation = Some(record.reverse);
        }
        let conversion = record
            .segment_index
            .map(|i| fragment.sources[i].chemistry)
            .filter(|chemistry| *chemistry != ChemistryComparison::Dna);
        let projected = ProjectedRecord {
            conversion,
            component: record.segment_index.filter(|_| fragment.sources.len() > 1),
            equal_best: fragment.equal_best_distinct_identity,
            qname: &fragment.qname[..],
            flag: flags.bits(),
            ref_id,
            pos,
            end: record.end,
            mapq: record.mapq,
            cigar: &record.cigar,
            next_ref_id,
            next_pos,
            tlen: if index == primary { tlen } else { 0 },
            seq: if record.reverse {
                &scratch.seq
            } else {
                read.sequence
            },
            qual: &scratch.qual,
            nm: mapped_record.then_some(record.nm),
            md: mapped_record.then_some(record.md.as_str()),
            sa: (records.len() > 1)
                .then(|| (&sa[..record.sa_entry.start], &sa[record.sa_entry.end..])),
            mate_cigar,
            ordinal: fragment.ordinal,
        };
        output.push(encode(&projected, read_group)?);
    }
    Ok(())
}

#[derive(Clone, Copy, Default)]
struct MateGeometry {
    pieces: usize,
    // Slot zero also represents a sole unmapped placeholder.
    primary: usize,
    aligned: usize,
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
        // Strict improvement preserves segment and piece order on ties.
        if aligned > geometry.aligned {
            geometry.primary = geometry.pieces;
            geometry.aligned = aligned;
        }
        draft.segment_index = Some(segment_index);
        draft.ref_id = source.contig_id as i32;
        draft.reverse = reverse;
        draft.mapq = source.mapq;
        geometry.pieces += 1;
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

    // append_sequence checked the interval against a BAM-sized contig.
    draft.pos = pos as i32;
    draft.end = end as i32;
    let clips = (min_raw, read.sequence[end_raw..].len());
    let (left_clip, right_clip) = if reverse { (clips.1, clips.0) } else { clips };
    let cigar = &mut draft.cigar;
    push_cigar(cigar, CigarCode::S, left_clip);
    // At most one contig span plus one read (bounded by FASTQ/archive input).
    let mut nm = 0_u32;
    let md = &mut draft.md;
    let mut match_count = 0_u32;
    for interval in alignment {
        let len = interval.length as usize;
        match interval.op {
            // Runs that differ only in their certainty join in the CIGAR.
            AlignedOp::Match { .. } => {
                push_cigar(cigar, CigarCode::M, len);
            }
            AlignedOp::Insertion => {
                push_cigar(cigar, CigarCode::I, len);
                nm += interval.length;
                continue;
            }
            AlignedOp::Deletion => push_cigar(cigar, CigarCode::D, len),
        }
        let bases = &reference_bases[(interval.reference_start - pos) as usize..]
            [..interval.length as usize];
        let Some(raw) = interval.read_range(read.role, reverse) else {
            md.push_str(itoa::Buffer::new().format(match_count));
            md.push('^');
            match_count = 0;
            md.extend(bases.iter().map(|base| base.to_ascii_uppercase() as char));
            nm += interval.length;
            continue;
        };
        let raw_bases = &read.sequence[raw.start as usize..raw.end as usize];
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
                md.push_str(itoa::Buffer::new().format(match_count));
                md.push(reference_base.to_ascii_uppercase() as char);
                match_count = 0;
                nm += 1;
            }
        }
    }
    push_cigar(cigar, CigarCode::S, right_clip);
    md.push_str(itoa::Buffer::new().format(match_count));
    draft.nm = nm;
    Ok((min_raw..end_raw).len())
}

fn push_cigar(cigar: &mut Vec<CigarOp>, code: CigarCode, mut len: usize) {
    const MAX: usize = (1 << 28) - 1;
    // Full chunks cannot merge with a preceding nonempty operation.
    while len > MAX {
        cigar.push(CigarOp {
            len: MAX as u32,
            code,
        });
        len -= MAX;
    }
    if len == 0 {
        return;
    }
    if let Some(last) = cigar.last_mut()
        && last.code == code
        && last.len as usize + len <= MAX
    {
        last.len += len as u32;
    } else {
        cigar.push(CigarOp {
            len: len as u32,
            code,
        });
    }
}

fn write_cigar(output: &mut String, cigar: &[CigarOp]) {
    for op in cigar {
        output.push_str(itoa::Buffer::new().format(op.len));
        output.push(op.code.as_char());
    }
}

#[cfg(test)]
fn cigar_string(cigar: &[CigarOp]) -> String {
    let mut output = String::new();
    write_cigar(&mut output, cigar);
    output
}

#[cfg(test)]
fn decode_row(row: &BamRecord) -> noodles_sam::alignment::RecordBuf {
    let mut bytes = (row.bytes.len() as u32).to_le_bytes().to_vec();
    bytes.extend_from_slice(&row.bytes);
    let mut reader = noodles_bam::io::Reader::from(bytes.as_slice());
    let mut decoded = noodles_sam::alignment::RecordBuf::default();
    reader
        .read_record_buf(&noodles_sam::Header::default(), &mut decoded)
        .unwrap();
    assert_eq!(
        decoded.alignment_end().map_or(0, usize::from),
        row.end as usize
    );
    decoded
}

#[cfg(test)]
fn project_fragment(
    record: &FragmentRecord,
    reference: &CanonicalReference,
) -> Vec<noodles_sam::alignment::RecordBuf> {
    project_and_encode_with_scratch(
        record,
        reference,
        "rg",
        &mut BamProjectionScratch::default(),
    )
    .unwrap()
    .iter()
    .map(decode_row)
    .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use noodles_core::Position;
    use noodles_sam::alignment::record_buf::data::field::Value;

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
        let mut split_partial = split.clone();
        for source in &mut split_partial.sources {
            source.intervals[0].read_start[1] = None;
        }
        let split_rows = project_fragment(&split_partial, &reference);
        assert_eq!(split_rows.len(), 3);
        assert!(!split_rows[0].flags().is_supplementary());
        assert!(split_rows[1].flags().is_supplementary());
        assert!(split_rows[2].flags().is_unmapped());
        assert!(split_rows[2].data().get(b"ZK").is_none());
        assert_eq!(split_rows[2].data().get(b"MC"), Some(&Value::from("4M4S")));
        let mut pair = split.clone();
        pair.sources.truncate(1);
        let mut partial = pair.clone();
        partial.sources[0].intervals[0].read_start[1] = None;
        let mut single = partial.clone();
        single.r2 = None;
        let mut unmapped = pair.clone();
        unmapped.sources.clear();
        unmapped.equal_best_distinct_identity = false;
        let mut three = pair.clone();
        three.sources[0].intervals = [(0, 0, 2), (2, 6, 3), (5, 13, 3)]
            .map(|(raw, pos, length)| AlignedInterval {
                op: AlignedOp::Match { certain: true },
                length,
                read_start: [Some(raw), Some(7 - raw)],
                reference_start: pos,
            })
            .into();
        // An archive can revisit the same 5′ coordinate. The first longest
        // piece wins even when the earlier, shorter one starts there too.
        for (pos, edits) in [(6, 0), (0, 3)] {
            three.sources[0].intervals[1].reference_start = pos;
            three.validate().unwrap();
            three.validate_bases().unwrap();
            let rows = project_fragment(&three, &reference);
            assert_eq!(rows.len(), 6);
            for (mate, pieces) in rows.as_chunks::<3>().0.iter().enumerate() {
                let strand = if mate == 0 { '+' } else { '-' };
                let a = format!("chr1,1,{strand},2M6S,42,0;");
                let b = format!("chr1,{},{strand},2S3M3S,42,{edits};", pos + 1);
                let c = format!("chr1,14,{strand},5S3M,42,0;");
                for (i, expected) in [format!("{b}{c}"), format!("{a}{c}"), format!("{b}{a}")]
                    .into_iter()
                    .enumerate()
                {
                    let piece = &pieces[i];
                    assert_eq!(piece.data().get(b"SA"), Some(&Value::from(expected)));
                    assert_eq!(piece.data().get(b"MC"), Some(&Value::from("2S3M3S")));
                    assert_eq!(
                        piece.mate_alignment_start(),
                        Position::new(pos as usize + 1)
                    );
                    assert!(!piece.flags().is_properly_segmented());
                    assert_eq!(piece.flags().is_supplementary(), i != 1);
                    assert_eq!(
                        piece.template_length(),
                        if i != 1 {
                            0
                        } else if mate == 0 {
                            3
                        } else {
                            -3
                        }
                    );
                    assert!(piece.data().get(b"ZK").is_none());
                }
            }
        }

        let partial_rows = project_fragment(&partial, &reference);
        assert_eq!(partial_rows[1].alignment_end(), Position::new(1));
        assert_eq!(
            partial_rows[1].alignment_start(),
            partial_rows[0].alignment_start()
        );
        assert_eq!(
            partial_rows[1].data().get(b"MC"),
            Some(&Value::from("4M4S"))
        );
        assert!(partial_rows[0].data().get(b"MC").is_none());
        assert!(partial_rows.iter().all(
            |row| row.template_length() == 0 && row.mate_alignment_start() == Position::new(1)
        ));

        let mut scratch = BamProjectionScratch::default();
        for (record, proper) in [
            (&split, false),
            (&three, false),
            (&split_partial, false),
            (&pair, true),
            (&partial, false),
            (&unmapped, false),
            (&single, false),
            (&pair, true),
            (&split, false),
        ] {
            let before = scratch.heap_bytes();
            assert!(matches!(
                scratch.admit(record, &reference, "rg", Capacity::new(1).unwrap()),
                Err(BamOutputError::Resource(_))
            ));
            assert_eq!(scratch.heap_bytes(), before);
            scratch
                .admit(record, &reference, "rg", Capacity::new(1 << 20).unwrap())
                .unwrap();
            let expected = project_and_encode_with_scratch(
                record,
                &reference,
                "rg",
                &mut BamProjectionScratch::default(),
            )
            .unwrap();
            let actual =
                project_and_encode_with_scratch(record, &reference, "rg", &mut scratch).unwrap();
            assert_eq!(actual, expected);
            for row in actual.iter().map(decode_row) {
                assert_eq!(row.flags().is_properly_segmented(), proper);
                let mut quality: Vec<_> = (32..40).collect();
                if row.flags().is_reverse_complemented() {
                    quality.reverse();
                }
                assert_eq!(row.quality_scores().as_ref(), quality);
            }
            assert!(scratch.heap_bytes() > 0);
        }
    }

    #[test]
    fn cigar_runs_preserve_chunk_boundaries_and_merge_only_when_they_fit() {
        let mut cigar = Vec::new();
        let max = (1 << 28) - 1;
        for len in [0, 1, max - 1, 2, max + 3, 0] {
            push_cigar(&mut cigar, CigarCode::M, len);
        }
        assert_eq!(cigar_string(&cigar), "268435455M2M268435455M3M");
    }

    #[test]
    fn reverse_complement_preserves_iupac_case() {
        let bases: Vec<_> = b"uURy".iter().rev().copied().map(complement_base).collect();
        assert_eq!(bases, b"rYAa");
    }

    #[test]
    fn primary_template_span_requires_two_mates_on_the_same_contig() {
        let draft = |ref_id, pos, end| DraftRecord {
            ref_id,
            pos,
            end,
            ..Default::default()
        };
        let r1 = draft(0, 10, 26);
        let r2 = draft(0, 10, 26);
        let entire = draft(0, 0, i32::MAX);
        assert_eq!(
            template_lengths(Some(&entire), Some(&r2)),
            (i32::MAX, -i32::MAX)
        );
        assert_eq!(template_lengths(Some(&r1), Some(&r2)), (16, -16));
        assert_eq!(template_lengths(Some(&r1), None), (0, 0));
        assert_eq!(template_lengths(None, Some(&r2)), (0, 0));
        assert_eq!(template_lengths(Some(&r1), Some(&draft(1, 10, 26))), (0, 0));
        let split_primary = draft(0, 30, 46);
        assert_eq!(template_lengths(Some(&r1), Some(&split_primary)), (36, -36));
        assert_eq!(template_lengths(Some(&split_primary), Some(&r1)), (-36, 36));
    }
}

#[cfg(test)]
#[path = "projection_tests.rs"]
mod projection_tests;
