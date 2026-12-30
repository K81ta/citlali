//! Binary BAM records, complete but for their duplicate state.

use noodles_sam::alignment::record::Flags;

use crate::fragment_record::ChemistryComparison;

use super::sort_record::BamRecord;
use super::BamOutputError;

/// The bin of a record without a position.
const UNPLACED_BIN: u16 = 4680;
const MAX_QUALITY: u8 = 93;
/// The numbers of the CIGAR operations N and S.
const SKIP: u32 = 3;
const SOFT_CLIP: u32 = 4;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum CigarCode {
    M,
    I,
    D,
    S,
}

impl CigarCode {
    pub(super) const fn as_char(self) -> char {
        match self {
            Self::M => 'M',
            Self::I => 'I',
            Self::D => 'D',
            Self::S => 'S',
        }
    }

    const fn number(self) -> u32 {
        match self {
            Self::M => 0,
            Self::I => 1,
            Self::D => 2,
            Self::S => SOFT_CLIP,
        }
    }

    const fn consumes_reference(self) -> bool {
        matches!(self, Self::M | Self::D)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct CigarOp {
    pub(super) len: u32,
    pub(super) code: CigarCode,
}

// Projection borrows the name until encoding. Owned names remain useful for
// independently constructed records.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(super) struct ProjectedRecord<Q = Vec<u8>> {
    pub(super) qname: Q,
    pub(super) flag: u16,
    pub(super) ref_id: i32,
    pub(super) pos: i32,
    pub(super) mapq: u8,
    pub(super) cigar: Vec<CigarOp>,
    pub(super) next_ref_id: i32,
    pub(super) next_pos: i32,
    pub(super) tlen: i32,
    pub(super) seq: Vec<u8>,
    pub(super) qual: Vec<u8>,
    pub(super) nm: Option<u32>,
    pub(super) md: Option<String>,
    pub(super) sa: Option<String>,
    pub(super) mate_cigar: Option<String>,
    pub(super) ordinal: u64,
    pub(super) segment_rank: u32,
}

impl<Q> ProjectedRecord<Q> {
    pub(super) fn mapped(&self) -> bool {
        self.flag & Flags::UNMAPPED.bits() == 0
    }

    /// Whether the record has a position. An unmapped mate has that of its mapped mate.
    pub(super) fn placed(&self) -> bool {
        self.ref_id >= 0
    }

    /// Exclusive end for indexing a placed record. A zero-span CIGAR
    /// occupies one reference base for bin selection.
    pub(super) fn index_end(&self) -> Result<i64, BamOutputError> {
        let mut end = i64::from(self.pos);
        for op in &self.cigar {
            if op.code.consumes_reference() {
                end = end.checked_add(i64::from(op.len)).ok_or_else(|| {
                    BamOutputError::Projection("CIGAR reference span overflow".to_owned())
                })?;
            }
        }
        Ok(end.max(i64::from(self.pos) + 1))
    }
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(super) struct BamProjectedRecord<Q = Vec<u8>> {
    pub(super) record: ProjectedRecord<Q>,
    pub(super) conversion: Option<ChemistryComparison>,
    pub(super) multi_source: bool,
    pub(super) equal_best: bool,
}

fn long_cigar_placeholder<Q>(
    record: &ProjectedRecord<Q>,
    read_length: u32,
    end: i64,
) -> Result<[u32; 2], BamOutputError> {
    let span = end
        .checked_sub(i64::from(record.pos))
        .ok_or_else(|| BamOutputError::Projection("CIGAR reference span overflow".to_owned()))?;
    if read_length >= 1 << 28 || !(0..1 << 28).contains(&span) {
        return Err(BamOutputError::Projection(
            "long CIGAR read length or reference span exceeds 28 bits".to_owned(),
        ));
    }
    Ok([read_length << 4 | SOFT_CLIP, (span as u32) << 4 | SKIP])
}

/// Encodes a record without its duplicate flag and `ZD` tag. Grouping supplies
/// both later, so the tag comes last.
pub(super) fn encode(
    projected: &BamProjectedRecord<impl AsRef<[u8]>>,
    read_group: &str,
) -> Result<BamRecord, BamOutputError> {
    let error = |message: &str| BamOutputError::Projection(message.to_owned());
    let record = &projected.record;
    let qname = record.qname.as_ref();
    let end = record.index_end()?;
    let read_length =
        u32::try_from(record.seq.len()).map_err(|_| error("read length exceeds BAM u32"))?;
    if record.qual.len() != record.seq.len() || record.qual.iter().any(|&q| q > MAX_QUALITY) {
        return Err(error("invalid BAM base qualities"));
    }
    let name_length =
        u8::try_from(qname.len() + 1).map_err(|_| error("read name exceeds the BAM limit"))?;
    // The fixed fields count at most 65,535 operations. A longer CIGAR moves to
    // the CG tag, and two operations with the same spans take its place.
    let short_cigar = u16::try_from(record.cigar.len()).ok();
    let placeholder = if short_cigar.is_none() {
        Some(long_cigar_placeholder(record, read_length, end)?)
    } else {
        None
    };
    let bin = if record.placed() {
        region_bin(record.pos as u32, (end - 1) as u32)
    } else {
        UNPLACED_BIN
    };

    let texts = [&record.md, &record.sa, &record.mate_cigar];
    let text_bytes: usize = texts.into_iter().flatten().map(|text| text.len() + 4).sum();
    let mut out = Vec::with_capacity(
        // The fixed fields, then the sequence and qualities, then the other tags.
        32 + qname.len()
            + 1
            + record.cigar.len() * 4
            + if short_cigar.is_some() { 0 } else { 16 }
            + record.seq.len()
            + record.seq.len().div_ceil(2)
            + text_bytes
            + read_group.len()
            + 64,
    );
    out.extend(record.ref_id.to_le_bytes());
    out.extend(record.pos.to_le_bytes());
    out.push(name_length);
    out.push(record.mapq);
    out.extend(bin.to_le_bytes());
    out.extend(short_cigar.unwrap_or(2).to_le_bytes());
    out.extend(record.flag.to_le_bytes());
    out.extend(read_length.to_le_bytes());
    out.extend(record.next_ref_id.to_le_bytes());
    out.extend(record.next_pos.to_le_bytes());
    out.extend(record.tlen.to_le_bytes());
    out.extend_from_slice(qname);
    out.push(0);
    if let Some([clip, skip]) = placeholder {
        out.extend(clip.to_le_bytes());
        out.extend(skip.to_le_bytes());
    } else {
        push_cigar(&mut out, &record.cigar);
    }
    out.extend(record.seq.chunks(2).map(|pair| {
        let second = pair.get(1).map_or(0, |&base| base_code(base));
        base_code(pair[0]) << 4 | second
    }));
    out.extend_from_slice(&record.qual);

    if let Some(nm) = record.nm {
        let nm = i32::try_from(nm).map_err(|_| error("NM exceeds BAM i32"))?;
        out.extend(b"NMi");
        out.extend(nm.to_le_bytes());
    }
    for (tag, text) in [b"MD", b"SA", b"MC"].into_iter().zip(texts) {
        if let Some(text) = text {
            push_text(&mut out, tag, text);
        }
    }
    if let Some(chemistry) = projected.conversion {
        let ct = chemistry == ChemistryComparison::C2T;
        let reverse = record.flag & Flags::REVERSE_COMPLEMENTED.bits() != 0;
        push_text(&mut out, b"XG", if ct { "CT" } else { "GA" });
        push_text(&mut out, b"YD", if ct { "f" } else { "r" });
        push_text(&mut out, b"XR", if ct != reverse { "CT" } else { "GA" });
    }
    push_text(&mut out, b"RG", read_group);
    out.extend(b"ZTC");
    out.push(projected.equal_best.into());
    if projected.multi_source {
        use std::io::Write as _;
        write!(out, "ZKZcomponent={}\0", record.segment_rank).expect("writing to a Vec");
    }
    if short_cigar.is_none() {
        out.extend(b"CGBI");
        out.extend((record.cigar.len() as u32).to_le_bytes());
        push_cigar(&mut out, &record.cigar);
    }
    Ok(BamRecord {
        ordinal: record.ordinal,
        end: end as u32,
        bytes: out,
    })
}

fn push_cigar(out: &mut Vec<u8>, cigar: &[CigarOp]) {
    for op in cigar {
        out.extend_from_slice(&(op.len << 4 | op.code.number()).to_le_bytes());
    }
}

fn push_text(out: &mut Vec<u8>, tag: &[u8; 2], text: &str) {
    out.extend(tag);
    out.push(b'Z');
    out.extend(text.as_bytes());
    out.push(0);
}

/// The smallest bin of the BAI scheme that covers both positions. The field is
/// too narrow for the bins beyond the BAI limit, which are cut off.
fn region_bin(first: u32, last: u32) -> u16 {
    for (level, shift) in [14, 17, 20, 23, 26].into_iter().enumerate() {
        if first >> shift == last >> shift {
            let level_start = ((1 << (15 - 3 * level)) - 1) / 7;
            return (level_start + (first >> shift)) as u16;
        }
    }
    0
}

const fn base_code(base: u8) -> u8 {
    const CODES: [u8; 256] = {
        let bases = *b"=ACMGRSVTWYHKDBN";
        let mut codes = [15; 256];
        let mut code = 0;
        while code < bases.len() {
            codes[bases[code] as usize] = code as u8;
            codes[bases[code].to_ascii_lowercase() as usize] = code as u8;
            code += 1;
        }
        codes
    };
    CODES[base as usize]
}

#[cfg(test)]
mod tests {
    use noodles_bam as bam;
    use noodles_core::Position;
    use noodles_sam::alignment::io::Write as _;
    use noodles_sam::alignment::record::cigar::{op::Kind, Op};
    use noodles_sam::alignment::record::data::field::Tag;
    use noodles_sam::alignment::record::MappingQuality;
    use noodles_sam::alignment::record_buf::data::field::Value;
    use noodles_sam::alignment::record_buf::{QualityScores, Sequence};
    use noodles_sam::alignment::RecordBuf;
    use noodles_sam::header::record::value::{map::ReferenceSequence, Map};

    use super::*;

    fn record(cigar: &[(CigarCode, u32)], pos: i32) -> BamProjectedRecord {
        let read: u32 = cigar
            .iter()
            .filter(|(code, _)| *code != CigarCode::D)
            .map(|(_, len)| len)
            .sum();
        let read = if cigar.is_empty() { 5 } else { read as usize };
        BamProjectedRecord {
            conversion: Some(ChemistryComparison::C2T),
            equal_best: true,
            multi_source: true,
            record: ProjectedRecord {
                qname: b"read/1".to_vec(),
                flag: 0,
                ref_id: 1,
                pos,
                mapq: 37,
                cigar: cigar
                    .iter()
                    .map(|&(code, len)| CigarOp { code, len })
                    .collect(),
                next_ref_id: 0,
                next_pos: 70_000,
                tlen: -321,
                seq: (0..read).map(|i| b"ACGTNacgtnRYx="[i % 14]).collect(),
                qual: (0..read).map(|i| (i % 94) as u8).collect(),
                nm: Some(3),
                md: Some("10A5^C7".into()),
                sa: Some("chr1,5,+,9M,60,0;".into()),
                mate_cigar: Some("5M".into()),
                segment_rank: 12,
                ordinal: 9,
            },
        }
    }

    /// The same record as the encoder of noodles writes it.
    fn reference(projected: &BamProjectedRecord) -> Vec<u8> {
        let record = &projected.record;
        let index = |id: i32| usize::try_from(id).ok();
        let position = |pos: i32| index(pos).and_then(|pos| Position::new(pos + 1));
        let text = |text: &str| Value::from(text);
        let mut data: Vec<([u8; 2], Value)> = Vec::new();
        if let Some(nm) = record.nm {
            data.push((*b"NM", Value::Int32(nm as i32)));
        }
        for (tag, value) in [
            (b"MD", &record.md),
            (b"SA", &record.sa),
            (b"MC", &record.mate_cigar),
        ] {
            data.extend(value.as_ref().map(|value| (*tag, text(value))));
        }
        let reverse = record.flag & Flags::REVERSE_COMPLEMENTED.bits() != 0;
        if let Some(conversion) = projected.conversion {
            let (genome, strand, read) = match (conversion, reverse) {
                (ChemistryComparison::C2T, false) => ("CT", "f", "CT"),
                (ChemistryComparison::C2T, true) => ("CT", "f", "GA"),
                (_, false) => ("GA", "r", "GA"),
                (_, true) => ("GA", "r", "CT"),
            };
            data.push((*b"XG", text(genome)));
            data.push((*b"YD", text(strand)));
            data.push((*b"XR", text(read)));
        }
        data.push((*b"RG", text("rg1")));
        data.push((*b"ZT", Value::from(i32::from(projected.equal_best))));
        if projected.multi_source {
            let component = format!("component={}", record.segment_rank);
            data.push((*b"ZK", text(&component)));
        }
        let cigar = record.cigar.iter().map(|op| {
            let kind = match op.code {
                CigarCode::M => Kind::Match,
                CigarCode::I => Kind::Insertion,
                CigarCode::D => Kind::Deletion,
                CigarCode::S => Kind::SoftClip,
            };
            Op::new(kind, op.len as usize)
        });
        let mut sam = RecordBuf::builder()
            .set_name(record.qname.clone())
            .set_flags(Flags::from(record.flag))
            .set_mapping_quality(MappingQuality::new(record.mapq).unwrap())
            .set_cigar(cigar.collect())
            .set_template_length(record.tlen)
            .set_sequence(Sequence::from(record.seq.clone()))
            .set_quality_scores(record.qual.iter().copied().collect::<QualityScores>())
            .set_data(data.into_iter().map(|(t, v)| (Tag::from(t), v)).collect())
            .build();
        *sam.reference_sequence_id_mut() = index(record.ref_id);
        *sam.alignment_start_mut() = position(record.pos);
        *sam.mate_reference_sequence_id_mut() = index(record.next_ref_id);
        *sam.mate_alignment_start_mut() = position(record.next_pos);
        let contig = Map::<ReferenceSequence>::new(((1 << 31) - 1).try_into().unwrap());
        let header = noodles_sam::Header::builder()
            .add_reference_sequence("chr1", contig.clone())
            .add_reference_sequence("chr2", contig)
            .build();
        let mut writer = bam::io::Writer::from(Vec::new());
        writer.write_alignment_record(&header, &sam).unwrap();
        let bytes = writer.into_inner();
        let (length, bytes) = bytes.split_first_chunk().unwrap();
        assert_eq!(u32::from_le_bytes(*length) as usize, bytes.len());
        bytes.to_vec()
    }

    #[test]
    fn records_match_those_of_noodles() {
        use CigarCode::{D, I, M, S};
        let mut records = Vec::new();
        // Odd and even lengths, and both sides of every bin size.
        for shift in [14, 17, 20, 23, 26, 29, 30] {
            for pos in [(1 << shift) - 100, (1 << shift) - 99, 1 << shift] {
                records.push(record(&[(M, 100)], pos));
                records.push(record(&[(S, 4), (M, 60), (I, 1), (D, 9), (M, 30)], pos));
            }
        }
        records.push(record(&[(S, 7)], 1 << 14));
        let mut reverse = record(&[(M, 50)], 5);
        reverse.record.flag = 0x1 | 0x10 | 0x40 | 0x800;
        reverse.multi_source = false;
        reverse.equal_best = false;
        records.push(reverse.clone());
        reverse.conversion = Some(ChemistryComparison::G2A);
        records.push(reverse.clone());
        reverse.record.flag = 0;
        records.push(reverse);
        let mut unmapped = record(&[], 16_384);
        unmapped.conversion = None;
        let fields = &mut unmapped.record;
        fields.flag = 0x1 | 0x4 | 0x80;
        fields.mapq = 0;
        (fields.nm, fields.md, fields.sa, fields.mate_cigar) = (None, None, None, None);
        records.push(unmapped.clone());
        let fields = &mut unmapped.record;
        (fields.ref_id, fields.pos) = (-1, -1);
        (fields.next_ref_id, fields.next_pos, fields.tlen) = (-1, -1, 0);
        records.push(unmapped);
        // One operation below, at and above the limit of the fixed fields.
        for pairs in [32_767, 32_768] {
            let mut cigar = [(M, 1), (D, 1)].repeat(pairs);
            records.push(record(&cigar, 3));
            cigar.push((M, 1));
            records.push(record(&cigar, 3));
        }

        for projected in records {
            let encoded = encode(&projected, "rg1").unwrap();
            assert!(encoded.bytes == reference(&projected), "{projected:?}");
        }
    }

    #[test]
    fn long_cigar_lengths_must_fit_before_shifting() {
        const LIMIT: u32 = 1 << 28;
        let mut record = ProjectedRecord::<Vec<u8>>::default();
        assert_eq!(
            long_cigar_placeholder(&record, LIMIT - 1, i64::from(LIMIT - 1)).unwrap(),
            [0xffff_fff4, 0xffff_fff3]
        );
        for (read, span) in [(LIMIT, 1), (1, i64::from(LIMIT)), (1, 1_i64 << 32), (1, -1)] {
            assert!(matches!(
                long_cigar_placeholder(&record, read, span),
                Err(BamOutputError::Projection(_))
            ));
        }
        record.pos = -1;
        assert!(matches!(
            long_cigar_placeholder(&record, 1, i64::MAX),
            Err(BamOutputError::Projection(_))
        ));
    }

    #[test]
    fn long_cigar_span_is_checked_during_encoding() {
        let mut cigar = [(CigarCode::M, 1), (CigarCode::D, 1)].repeat(32_768);
        cigar[1].1 = (1 << 28) - cigar.len() as u32;
        let mut projected = record(&cigar, 0);
        assert!(encode(&projected, "rg1").unwrap().bytes == reference(&projected));
        projected.record.cigar[1].len += 1;
        assert!(matches!(
            encode(&projected, "rg1"),
            Err(BamOutputError::Projection(_))
        ));
    }

    #[test]
    fn invalid_qualities_and_names_are_rejected() {
        let valid = record(&[(CigarCode::M, 10)], 3);
        let mut quality = valid.clone();
        quality.record.qual[3] = 94;
        let mut length = valid.clone();
        length.record.qual.pop();
        let mut name = valid.clone();
        name.record.qname = vec![b'a'; 254];
        assert!(encode(&name, "rg1").is_ok());
        name.record.qname.push(b'a');
        for invalid in [quality, length, name] {
            assert!(encode(&invalid, "rg1").is_err());
        }
    }
}
