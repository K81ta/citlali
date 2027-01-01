//! Binary BAM records, complete but for their duplicate state.

use noodles_sam::alignment::record::Flags;

use crate::fragment_record::ChemistryComparison;

use super::sort_record::BamRecord;
use super::BamOutputError;

/// The bin of a record without a position.
const UNPLACED_BIN: u16 = 4680;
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
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct CigarOp {
    pub(super) len: u32,
    pub(super) code: CigarCode,
}

/// All variable-length fields borrow the fragment or the projection scratch.
#[derive(Debug)]
pub(super) struct ProjectedRecord<'a> {
    pub(super) qname: &'a [u8],
    pub(super) flag: u16,
    pub(super) ref_id: i32,
    pub(super) pos: i32,
    /// Exclusive reference end before applying the minimum bin width.
    pub(super) end: i32,
    pub(super) mapq: u8,
    pub(super) cigar: &'a [CigarOp],
    pub(super) next_ref_id: i32,
    pub(super) next_pos: i32,
    pub(super) tlen: i32,
    pub(super) seq: &'a [u8],
    pub(super) qual: &'a [u8],
    pub(super) nm: Option<u32>,
    pub(super) md: Option<&'a str>,
    pub(super) sa: Option<(&'a str, &'a str)>,
    pub(super) mate_cigar: Option<&'a str>,
    pub(super) ordinal: u64,
    pub(super) component: Option<usize>,
    pub(super) conversion: Option<ChemistryComparison>,
    pub(super) equal_best: bool,
}

#[cfg(test)]
pub(super) fn cigar_end(pos: i32, cigar: &[CigarOp]) -> i32 {
    pos + cigar
        .iter()
        .filter(|op| matches!(op.code, CigarCode::M | CigarCode::D))
        .map(|op| op.len as i32)
        .sum::<i32>()
}

fn long_cigar_placeholder(read_length: u32, span: i64) -> Result<[u32; 2], BamOutputError> {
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
    record: &ProjectedRecord<'_>,
    read_group: &str,
) -> Result<BamRecord, BamOutputError> {
    let qname = record.qname;
    // The projector checks QNAME. FASTQ and archive readers bound SEQ and
    // validate the matching Phred+33 qualities before projection.
    let read_length = record.seq.len() as u32;
    let name_length = (qname.len() + 1) as u8;
    // A placed unmapped mate occupies one base, including at the i32 limit.
    let end = i64::from(record.end).max(i64::from(record.pos) + 1);
    // The fixed fields count at most 65,535 operations. A longer CIGAR moves to
    // the CG tag, and two operations with the same spans take its place.
    let short_cigar = u16::try_from(record.cigar.len()).ok();
    let placeholder = if short_cigar.is_none() {
        Some(long_cigar_placeholder(
            read_length,
            end - i64::from(record.pos),
        )?)
    } else {
        None
    };
    let bin = if record.ref_id >= 0 {
        region_bin(record.pos as u32, (end - 1) as u32)
    } else {
        UNPLACED_BIN
    };

    let text_bytes = record.md.map_or(0, |s| s.len() + 4)
        + record.sa.map_or(0, |(a, b)| a.len() + b.len() + 4)
        + record.mate_cigar.map_or(0, |s| s.len() + 4);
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
        push_cigar(&mut out, record.cigar);
    }
    out.extend(record.seq.chunks(2).map(|pair| {
        let second = pair.get(1).map_or(0, |&base| base_code(base));
        base_code(pair[0]) << 4 | second
    }));
    out.extend_from_slice(record.qual);

    if let Some(nm) = record.nm {
        let nm = i32::try_from(nm)
            .map_err(|_| BamOutputError::Projection("NM exceeds BAM i32".into()))?;
        out.extend(b"NMi");
        out.extend(nm.to_le_bytes());
    }
    if let Some(md) = record.md {
        push_text(&mut out, b"MD", md);
    }
    if let Some((before, after)) = record.sa {
        out.extend(b"SAZ");
        out.extend_from_slice(before.as_bytes());
        out.extend_from_slice(after.as_bytes());
        out.push(0);
    }
    if let Some(mc) = record.mate_cigar {
        push_text(&mut out, b"MC", mc);
    }
    if let Some(chemistry) = record.conversion {
        let ct = chemistry == ChemistryComparison::C2T;
        let reverse = record.flag & Flags::REVERSE_COMPLEMENTED.bits() != 0;
        push_text(&mut out, b"XG", if ct { "CT" } else { "GA" });
        push_text(&mut out, b"YD", if ct { "f" } else { "r" });
        push_text(&mut out, b"XR", if ct != reverse { "CT" } else { "GA" });
    }
    push_text(&mut out, b"RG", read_group);
    out.extend(b"ZTC");
    out.push(record.equal_best.into());
    if let Some(component) = record.component {
        out.extend_from_slice(b"ZKZcomponent=");
        out.extend_from_slice(itoa::Buffer::new().format(component).as_bytes());
        out.push(0);
    }
    if short_cigar.is_none() {
        out.extend(b"CGBI");
        out.extend((record.cigar.len() as u32).to_le_bytes());
        push_cigar(&mut out, record.cigar);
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

    struct Fixture {
        pos: i32,
        cigar: Vec<CigarOp>,
        seq: Vec<u8>,
        qual: Vec<u8>,
    }

    fn fixture(cigar: &[(CigarCode, u32)], pos: i32) -> Fixture {
        let read: u32 = cigar
            .iter()
            .filter(|(code, _)| *code != CigarCode::D)
            .map(|(_, len)| len)
            .sum();
        let read = if cigar.is_empty() { 5 } else { read as usize };
        Fixture {
            pos,
            cigar: cigar
                .iter()
                .map(|&(code, len)| CigarOp { code, len })
                .collect(),
            seq: (0..read).map(|i| b"ACGTNacgtnRYx="[i % 14]).collect(),
            qual: (0..read).map(|i| (i % 94) as u8).collect(),
        }
    }

    impl Fixture {
        fn record(&self) -> ProjectedRecord<'_> {
            ProjectedRecord {
                conversion: Some(ChemistryComparison::C2T),
                equal_best: true,
                component: Some(12),
                qname: b"read/1",
                flag: 0,
                ref_id: 1,
                pos: self.pos,
                mapq: 37,
                end: cigar_end(self.pos, &self.cigar),
                cigar: &self.cigar,
                next_ref_id: 0,
                next_pos: 70_000,
                tlen: -321,
                seq: &self.seq,
                qual: &self.qual,
                nm: Some(3),
                md: Some("10A5^C7"),
                sa: Some(("chr1,5,+,", "9M,60,0;")),
                mate_cigar: Some("5M"),
                ordinal: 9,
            }
        }
    }

    /// The same record as the encoder of noodles writes it.
    fn reference(record: &ProjectedRecord<'_>) -> Vec<u8> {
        let index = |id: i32| usize::try_from(id).ok();
        let position = |pos: i32| index(pos).and_then(|pos| Position::new(pos + 1));
        let text = |text: &str| Value::from(text);
        let mut data: Vec<([u8; 2], Value)> = Vec::new();
        if let Some(nm) = record.nm {
            data.push((*b"NM", Value::Int32(nm as i32)));
        }
        if let Some(md) = record.md {
            data.push((*b"MD", text(md)));
        }
        if let Some((a, b)) = record.sa {
            data.push((*b"SA", text(&format!("{a}{b}"))));
        }
        if let Some(mc) = record.mate_cigar {
            data.push((*b"MC", text(mc)));
        }
        let reverse = record.flag & Flags::REVERSE_COMPLEMENTED.bits() != 0;
        if let Some(conversion) = record.conversion {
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
        data.push((*b"ZT", Value::from(i32::from(record.equal_best))));
        if let Some(component) = record.component {
            let component = format!("component={component}");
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
            .set_name(record.qname.to_vec())
            .set_flags(Flags::from(record.flag))
            .set_mapping_quality(MappingQuality::new(record.mapq).unwrap())
            .set_cigar(cigar.collect())
            .set_template_length(record.tlen)
            .set_sequence(Sequence::from(record.seq.to_vec()))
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
        let check = |record: &ProjectedRecord<'_>| {
            let encoded = encode(record, "rg1").unwrap();
            assert!(encoded.bytes == reference(record), "{record:?}");
        };
        for shift in [14, 17, 20, 23, 26, 29, 30] {
            for pos in [(1 << shift) - 100, (1 << shift) - 99, 1 << shift] {
                check(&fixture(&[(M, 100)], pos).record());
                check(&fixture(&[(S, 4), (M, 60), (I, 1), (D, 9), (M, 30)], pos).record());
            }
        }
        check(&fixture(&[(S, 7)], 1 << 14).record());
        let mapped = fixture(&[(M, 50)], 5);
        let mut longest_name = mapped.record();
        longest_name.qname = &[b'a'; 254];
        check(&longest_name);
        let mut reverse = mapped.record();
        reverse.flag = 0x1 | 0x10 | 0x40 | 0x800;
        reverse.component = None;
        reverse.equal_best = false;
        check(&reverse);
        reverse.conversion = Some(ChemistryComparison::G2A);
        check(&reverse);
        reverse.flag = 0;
        check(&reverse);
        let empty = fixture(&[], 16_384);
        let mut fields = empty.record();
        fields.conversion = None;
        fields.component = None;
        fields.flag = 0x1 | 0x4 | 0x80;
        fields.mapq = 0;
        (fields.nm, fields.md, fields.sa, fields.mate_cigar) = (None, None, None, None);
        check(&fields);
        (fields.ref_id, fields.pos, fields.end) = (-1, -1, -1);
        (fields.next_ref_id, fields.next_pos, fields.tlen) = (-1, -1, 0);
        check(&fields);
        // One operation below, at and above the limit of the fixed fields.
        for pairs in [32_767, 32_768] {
            let mut cigar = [(M, 1), (D, 1)].repeat(pairs);
            check(&fixture(&cigar, 3).record());
            cigar.push((M, 1));
            check(&fixture(&cigar, 3).record());
        }
    }

    #[test]
    fn zero_reference_span_uses_one_base_even_at_the_coordinate_limit() {
        for cigar in [vec![], vec![(CigarCode::I, 2)], vec![(CigarCode::S, 3)]] {
            let input = fixture(&cigar, i32::MAX);
            let projected = input.record();
            assert_eq!(encode(&projected, "rg1").unwrap().end, 1 << 31);
        }
    }

    #[test]
    fn long_cigar_lengths_must_fit_before_shifting() {
        const LIMIT: u32 = 1 << 28;
        assert_eq!(
            long_cigar_placeholder(LIMIT - 1, i64::from(LIMIT - 1)).unwrap(),
            [0xffff_fff4, 0xffff_fff3]
        );
        for (read, span) in [(LIMIT, 1), (1, i64::from(LIMIT)), (1, 1_i64 << 32), (1, -1)] {
            assert!(matches!(
                long_cigar_placeholder(read, span),
                Err(BamOutputError::Projection(_))
            ));
        }
        assert!(matches!(
            long_cigar_placeholder(1, i64::MAX),
            Err(BamOutputError::Projection(_))
        ));
    }

    #[test]
    fn long_cigar_span_is_checked_during_encoding() {
        let mut cigar = [(CigarCode::M, 1), (CigarCode::D, 1)].repeat(32_768);
        cigar[1].1 = (1 << 28) - cigar.len() as u32;
        let input = fixture(&cigar, 0);
        let projected = input.record();
        assert!(encode(&projected, "rg1").unwrap().bytes == reference(&projected));
        cigar[1].1 += 1;
        let input = fixture(&cigar, 0);
        let projected = input.record();
        assert!(matches!(
            encode(&projected, "rg1"),
            Err(BamOutputError::Projection(_))
        ));
    }

    #[test]
    fn nm_must_fit_the_signed_tag() {
        let input = fixture(&[(CigarCode::M, 10)], 3);
        let mut record = input.record();
        record.nm = Some(i32::MAX as u32 + 1);
        assert!(matches!(
            encode(&record, "rg1"),
            Err(BamOutputError::Projection(_))
        ));
    }
}
