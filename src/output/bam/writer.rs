//! SAM projection encoding, BGZF BAM, and synchronized BAI/CSI output.

use std::fs::File;
use std::io::BufWriter;
use std::path::{Path, PathBuf};

use noodles_bam::{self as bam, bai};
use noodles_bgzf::VirtualPosition;
use noodles_core::Position;
use noodles_csi::{
    self as csi,
    binning_index::{
        index::reference_sequence::{
            bin::Chunk,
            index::{BinnedIndex, LinearIndex},
        },
        Indexer,
    },
};
use noodles_sam::{
    self as sam,
    alignment::{
        io::Write as _,
        record::{
            cigar::{op::Kind as SamCigarKind, Op as SamCigarOp},
            data::field::Tag,
            Flags, MappingQuality,
        },
        record_buf::{
            data::field::Value as SamValue, Cigar as SamCigar, Data as SamData,
            QualityScores as SamQualityScores, RecordBuf, Sequence as SamSequence,
        },
    },
};

use crate::fragment_record::{ChemistryComparison, LibraryMetadata};
use crate::output::bgzf::{BgzfWriter, PendingIndexQueue};
use crate::reference::CanonicalReference;
use crate::runtime::digest::{hex_lower, Sha256Writer};

use super::index::{CSI_DEPTH, CSI_MIN_SHIFT};
use super::sort_record::{BamProjectedRecord, CigarCode, CigarOp, ProjectedRecord};
use super::{io_error, BamIndexKind, BamOutputError, SamPlatform};

const EQUAL_BEST_TAG: Tag = Tag::new(b'Z', b'T');
const DUPLICATE_STATE_TAG: Tag = Tag::new(b'Z', b'D');
const COMPONENT_TAG: Tag = Tag::new(b'Z', b'K');
const READ_GROUP_TAG: Tag = Tag::new(b'R', b'G');

const HTS_WRITE_BUFFER_BYTES: usize = 64 * 1024;
const HTS_CODEC_BUFFER_RESERVATION_BYTES: usize = 128 * 1024 + HTS_WRITE_BUFFER_BYTES;
const HTS_BIN_ENTRY_RESERVATION_BYTES: usize = 256;
// An alignment in an ancestor bin may add its own chunk and split one leaf
// chunk. Include spare capacity and the copies noodles makes during optimization.
pub(super) const HTS_INDEX_CROSSING_RESERVATION_BYTES: usize = 128;

fn read_group_id(library: &LibraryMetadata) -> &str {
    library.read_group.as_deref().unwrap_or("citlali")
}

pub(super) fn hts_base_bytes(
    reference: &CanonicalReference,
    index_kind: BamIndexKind,
) -> Result<usize, BamOutputError> {
    hts_base_bytes_for_lengths(
        reference.contigs().iter().map(|contig| contig.base_length),
        index_kind,
    )
}

fn hts_base_bytes_for_lengths(
    lengths: impl IntoIterator<Item = u64>,
    index_kind: BamIndexKind,
) -> Result<usize, BamOutputError> {
    let (min_shift, depth, has_linear_index) = match index_kind {
        BamIndexKind::Bai => (CSI_MIN_SHIFT, 5_u32, true),
        BamIndexKind::Csi { .. } => (CSI_MIN_SHIFT, CSI_DEPTH, false),
    };
    let overflow =
        || BamOutputError::Configuration("HTS index memory reservation exceeds usize".to_owned());
    let mut bin_entries = 0_u64;
    let mut linear_slots = 0_u64;
    for length in lengths {
        let length = length.max(1);
        for level in 0..=depth {
            let span = 1_u64 << (min_shift + 3 * level);
            bin_entries = bin_entries
                .checked_add(length.div_ceil(span))
                .ok_or_else(overflow)?;
        }
        if has_linear_index {
            let windows = length.div_ceil(1_u64 << min_shift);
            // Noodles grows one Vec<VirtualPosition> per contig with resize.
            // Allow its four-slot minimum and both the old (below windows)
            // and new (at most twice windows) buffers during growth.
            let slots = windows.checked_mul(3).ok_or_else(overflow)?.max(4);
            linear_slots = linear_slots.checked_add(slots).ok_or_else(overflow)?;
        }
    }
    let bin_bytes = usize::try_from(bin_entries)
        .ok()
        .and_then(|entries| entries.checked_mul(HTS_BIN_ENTRY_RESERVATION_BYTES))
        .ok_or_else(overflow)?;
    let linear_bytes = usize::try_from(linear_slots)
        .ok()
        .and_then(|slots| slots.checked_mul(size_of::<VirtualPosition>()))
        .ok_or_else(overflow)?;
    bin_bytes
        .checked_add(linear_bytes)
        .and_then(|bytes| bytes.checked_add(HTS_CODEC_BUFFER_RESERVATION_BYTES))
        .ok_or_else(overflow)
}

pub(super) struct BamWriter {
    path: PathBuf,
    writer: bam::io::Writer<BgzfWriter<BufWriter<Sha256Writer<File>>>>,
    header: sam::Header,
    index: NoodlesIndexBuilder,
    pending_index: PendingIndexQueue<Option<(usize, Position, Position, bool)>>,
    reference_sequence_count: usize,
    records: u64,
    mapped_records: u64,
    read_group: String,
}

#[derive(Debug, Clone, Copy)]
pub(super) struct BamWriterStats {
    pub(super) records: u64,
    pub(super) mapped_records: u64,
    pub(super) bam_sha256: [u8; 32],
    pub(super) index_sha256: [u8; 32],
}

enum NoodlesIndexBuilder {
    Bai(Indexer<LinearIndex>),
    Csi(Indexer<BinnedIndex>),
}

impl NoodlesIndexBuilder {
    fn new(kind: BamIndexKind) -> Self {
        match kind {
            BamIndexKind::Bai => Self::Bai(Indexer::default()),
            BamIndexKind::Csi { .. } => Self::Csi(
                Indexer::new(CSI_MIN_SHIFT as u8, CSI_DEPTH as u8)
                    .expect("fixed CSI geometry is representable"),
            ),
        }
    }

    fn add_record(
        &mut self,
        context: Option<(usize, Position, Position, bool)>,
        chunk: Chunk,
    ) -> Result<(), BamOutputError> {
        let result = match self {
            Self::Bai(indexer) => indexer.add_record(context, chunk),
            Self::Csi(indexer) => indexer.add_record(context, chunk),
        };
        result.map_err(|source| {
            BamOutputError::Projection(format!("BAM index update failed: {source}"))
        })
    }

    fn write(
        self,
        path: &Path,
        reference_sequence_count: usize,
    ) -> Result<[u8; 32], BamOutputError> {
        let digest = match self {
            Self::Bai(indexer) => {
                let index = indexer.build(reference_sequence_count);
                let file =
                    File::create(path).map_err(|source| io_error("create BAI", path, source))?;
                let mut output = buffered_hts_file(file);
                {
                    let mut writer = bai::io::Writer::new(&mut output);
                    writer
                        .write_index(&index)
                        .map_err(|source| io_error("write BAI", path, source))?;
                }
                finish_hts_file(output, "sync BAI", path)?
            }
            Self::Csi(indexer) => {
                let index = indexer.build(reference_sequence_count);
                let file =
                    File::create(path).map_err(|source| io_error("create CSI", path, source))?;
                let mut writer = csi::io::Writer::new(buffered_hts_file(file));
                writer
                    .write_index(&index)
                    .map_err(|source| io_error("write CSI", path, source))?;
                let output = writer
                    .into_inner()
                    .finish()
                    .map_err(|source| io_error("finish CSI BGZF", path, source))?;
                finish_hts_file(output, "sync CSI", path)?
            }
        };
        Ok(digest)
    }
}

fn buffered_hts_file(file: File) -> BufWriter<Sha256Writer<File>> {
    BufWriter::with_capacity(HTS_WRITE_BUFFER_BYTES, Sha256Writer::new(file))
}

fn finish_hts_file(
    output: BufWriter<Sha256Writer<File>>,
    operation: &'static str,
    path: &Path,
) -> Result<[u8; 32], BamOutputError> {
    let output = output
        .into_inner()
        .map_err(|error| io_error(operation, path, error.into_error()))?;
    output
        .get_ref()
        .sync_all()
        .map_err(|source| io_error(operation, path, source))?;
    Ok(output.digest())
}

impl BamWriter {
    pub(super) fn create(
        path: &Path,
        reference: &CanonicalReference,
        library: &LibraryMetadata,
        compression_level: u32,
        worker_count: usize,
        index_kind: BamIndexKind,
        platform: Option<SamPlatform>,
    ) -> Result<Self, BamOutputError> {
        Self::create_with_header(
            path,
            build_sam_header(reference, library, platform)?,
            read_group_id(library),
            compression_level,
            worker_count,
            index_kind,
        )
    }

    fn create_with_header(
        path: &Path,
        header: sam::Header,
        read_group: &str,
        compression_level: u32,
        worker_count: usize,
        index_kind: BamIndexKind,
    ) -> Result<Self, BamOutputError> {
        if compression_level > 9 {
            return Err(BamOutputError::Configuration(
                "compression_level must be in 0..=9".to_owned(),
            ));
        }
        let file = File::create(path).map_err(|source| io_error("create BAM", path, source))?;
        let bgzf = BgzfWriter::new(
            buffered_hts_file(file),
            compression_level,
            worker_count,
            true,
        )
        .map_err(|source| io_error("create BAM BGZF", path, source))?;
        let mut writer = bam::io::Writer::from(bgzf);
        writer
            .write_header(&header)
            .map_err(|source| io_error("write BAM header", path, source))?;
        Ok(Self {
            path: path.to_owned(),
            writer,
            reference_sequence_count: header.reference_sequences().len(),
            header,
            index: NoodlesIndexBuilder::new(index_kind),
            pending_index: PendingIndexQueue::new(),
            records: 0,
            mapped_records: 0,
            read_group: read_group.to_owned(),
        })
    }

    pub(super) fn write_record(
        &mut self,
        projected: BamProjectedRecord,
    ) -> Result<(), BamOutputError> {
        let start = self.writer.get_ref().position();
        let alignment_context = index_alignment_context(&projected.record)?;
        let read_group = &self.read_group;
        let sam_record = projected_to_sam_record(projected, read_group)?;
        self.writer
            .write_alignment_record(&self.header, &sam_record)
            .map_err(|source| io_error("write BAM record", &self.path, source))?;
        let end = self.writer.get_ref().position();
        let index = &mut self.index;
        self.pending_index.push(
            self.writer.get_mut(),
            alignment_context,
            start,
            end,
            |context, chunk| index.add_record(context, chunk),
        )?;
        self.records = self
            .records
            .checked_add(1)
            .ok_or_else(|| BamOutputError::Projection("BAM record counter overflow".to_owned()))?;
        if !sam_record.flags().is_unmapped() {
            self.mapped_records = self.mapped_records.checked_add(1).ok_or_else(|| {
                BamOutputError::Projection("BAM mapped-record counter overflow".to_owned())
            })?;
        }
        Ok(())
    }

    pub(super) fn finish(mut self, index_path: &Path) -> Result<BamWriterStats, BamOutputError> {
        let mut bgzf = self.writer.into_inner();
        bgzf.try_finish()
            .map_err(|source| io_error("finish BAM BGZF", &self.path, source))?;
        let mut index = self.index;
        self.pending_index.drain_all(
            &mut bgzf,
            |context, chunk| index.add_record(context, chunk),
            || BamOutputError::Projection("failed to resolve final BAM index positions".to_owned()),
        )?;
        let output = bgzf.into_inner();
        let bam_sha256 = finish_hts_file(output, "sync BAM", &self.path)?;
        let index_sha256 = index.write(index_path, self.reference_sequence_count)?;
        Ok(BamWriterStats {
            records: self.records,
            mapped_records: self.mapped_records,
            bam_sha256,
            index_sha256,
        })
    }
}

fn build_sam_header(
    reference: &CanonicalReference,
    library: &LibraryMetadata,
    platform: Option<SamPlatform>,
) -> Result<sam::Header, BamOutputError> {
    let mut text = String::from("@HD\tVN:1.6\tSO:coordinate\n");
    use std::fmt::Write as _;
    for contig in reference.contigs() {
        writeln!(
            &mut text,
            "@SQ\tSN:{}\tLN:{}\tM5:{}",
            contig.name,
            contig.base_length,
            hex_lower(&contig.m5)
        )
        .map_err(|_| BamOutputError::Projection("SAM header formatting failed".to_owned()))?;
    }
    let read_group = read_group_id(library);
    write!(&mut text, "@RG\tID:{read_group}")
        .map_err(|_| BamOutputError::Projection("SAM header formatting failed".to_owned()))?;
    for (tag, label) in [
        ("SM", library.sample_label.as_deref()),
        ("LB", library.library_label.as_deref()),
    ] {
        if let Some(label) = label {
            write!(&mut text, "\t{tag}:{label}").map_err(|_| {
                BamOutputError::Projection("SAM header formatting failed".to_owned())
            })?;
        }
    }
    if let Some(platform) = platform {
        text.push_str("\tPL:");
        text.push_str(platform.0);
    }
    text.push('\n');
    writeln!(
        &mut text,
        "@PG\tID:CITLALI\tPN:CITLALI\tVN:{}\tCL:{}",
        crate::version(),
        command_line()
    )
    .map_err(|_| BamOutputError::Projection("SAM header formatting failed".to_owned()))?;
    text.parse::<sam::Header>().map_err(|error| {
        BamOutputError::Projection(format!("SAM header validation failed: {error}"))
    })
}

/// The invocation as one header field. Separators inside arguments become spaces.
fn command_line() -> String {
    std::env::args_os()
        .map(|argument| argument.to_string_lossy().replace(char::is_control, " "))
        .collect::<Vec<_>>()
        .join(" ")
}

fn projected_to_sam_record(
    projected: BamProjectedRecord,
    read_group: &str,
) -> Result<RecordBuf, BamOutputError> {
    let data = projected_data(&projected, read_group)?;
    let record = projected.record;
    let mut builder = RecordBuf::builder()
        .set_name(record.qname)
        .set_flags(Flags::from(record.flag))
        .set_cigar(projected_cigar(&record.cigar))
        .set_template_length(record.tlen)
        .set_sequence(SamSequence::from(record.seq))
        .set_quality_scores(record.qual.into_iter().collect::<SamQualityScores>())
        .set_data(data);
    if record.ref_id >= 0 {
        builder =
            builder.set_reference_sequence_id(usize::try_from(record.ref_id).map_err(|_| {
                BamOutputError::Projection("BAM reference id conversion failed".to_owned())
            })?);
    }
    if record.pos >= 0 {
        builder = builder.set_alignment_start(position_from_zero_based(record.pos, "POS")?);
    }
    let mapq = MappingQuality::new(record.mapq).ok_or_else(|| {
        BamOutputError::Projection(format!("invalid BAM mapping quality {}", record.mapq))
    })?;
    builder = builder.set_mapping_quality(mapq);
    if record.next_ref_id >= 0 {
        builder = builder.set_mate_reference_sequence_id(
            usize::try_from(record.next_ref_id).map_err(|_| {
                BamOutputError::Projection("BAM mate reference id conversion failed".to_owned())
            })?,
        );
    }
    if record.next_pos >= 0 {
        builder =
            builder.set_mate_alignment_start(position_from_zero_based(record.next_pos, "PNEXT")?);
    }
    Ok(builder.build())
}

fn projected_cigar(cigar: &[CigarOp]) -> SamCigar {
    cigar
        .iter()
        .map(|op| {
            let kind = match op.code {
                CigarCode::M => SamCigarKind::Match,
                CigarCode::I => SamCigarKind::Insertion,
                CigarCode::D => SamCigarKind::Deletion,
                CigarCode::S => SamCigarKind::SoftClip,
            };
            SamCigarOp::new(kind, op.len as usize)
        })
        .collect()
}

fn projected_data(
    projected: &BamProjectedRecord,
    read_group: &str,
) -> Result<SamData, BamOutputError> {
    let record = &projected.record;
    let mut fields = Vec::with_capacity(11);
    if let Some(nm) = record.nm {
        fields.push((
            Tag::EDIT_DISTANCE,
            SamValue::Int32(
                i32::try_from(nm)
                    .map_err(|_| BamOutputError::Projection("NM exceeds BAM i32".to_owned()))?,
            ),
        ));
    }
    if let Some(md) = &record.md {
        fields.push((Tag::MISMATCHED_POSITIONS, SamValue::from(md.clone())));
    }
    if let Some(sa) = &record.sa {
        fields.push((Tag::OTHER_ALIGNMENTS, SamValue::from(sa.clone())));
    }
    if let Some(mate_cigar) = &record.mate_cigar {
        fields.push((Tag::MATE_CIGAR, SamValue::from(mate_cigar.clone())));
    }
    if let Some(chemistry) = projected.conversion {
        let ct = chemistry == ChemistryComparison::C2T;
        let reverse = record.flag & Flags::REVERSE_COMPLEMENTED.bits() != 0;
        fields.push((
            Tag::new(b'X', b'G'),
            SamValue::from(if ct { "CT" } else { "GA" }),
        ));
        fields.push((
            Tag::new(b'Y', b'D'),
            SamValue::from(if ct { "f" } else { "r" }),
        ));
        fields.push((
            Tag::new(b'X', b'R'),
            SamValue::from(if ct != reverse { "CT" } else { "GA" }),
        ));
    }
    fields.push((READ_GROUP_TAG, SamValue::from(read_group)));
    fields.push((
        DUPLICATE_STATE_TAG,
        SamValue::from(projected.duplicate_state.tag()),
    ));
    fields.push((
        EQUAL_BEST_TAG,
        SamValue::from(i32::from(projected.equal_best)),
    ));
    if projected.multi_source {
        fields.push((
            COMPONENT_TAG,
            SamValue::from(format!("component={}", record.segment_rank)),
        ));
    }
    Ok(fields.into_iter().collect())
}

fn position_from_zero_based(value: i32, field: &str) -> Result<Position, BamOutputError> {
    let zero_based = usize::try_from(value)
        .map_err(|_| BamOutputError::Projection(format!("mapped BAM {field} is negative")))?;
    let one_based = zero_based
        .checked_add(1)
        .ok_or_else(|| BamOutputError::Projection(format!("BAM {field} overflow")))?;
    Position::try_from(one_based)
        .map_err(|error| BamOutputError::Projection(format!("invalid BAM {field}: {error}")))
}

fn index_alignment_context(
    record: &ProjectedRecord,
) -> Result<Option<(usize, Position, Position, bool)>, BamOutputError> {
    if !record.placed() {
        return Ok(None);
    }
    let reference_sequence_id = usize::try_from(record.ref_id).map_err(|_| {
        BamOutputError::Projection("placed BAM record has negative reference id".to_owned())
    })?;
    let start = position_from_zero_based(record.pos, "POS")?;
    let end = usize::try_from(record.index_end()?)
        .ok()
        .and_then(|value| Position::try_from(value).ok())
        .ok_or_else(|| BamOutputError::Projection("invalid BAM alignment end".to_owned()))?;
    Ok(Some((reference_sequence_id, start, end, record.mapped())))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bai_linear_index_reservation_covers_vector_growth() {
        use noodles_csi::binning_index::index::reference_sequence::index::Index as _;

        // Grow through every window of the largest BAI contig. Check both
        // live storage and a reallocation holding the two capacities at once.
        let len = 1 << 29;
        let windows = len >> CSI_MIN_SHIFT;
        let chunk = Chunk::new(1_u64.into(), 2_u64.into());
        let mut linear = LinearIndex::new();
        for i in 1..=windows {
            let previous = linear.capacity();
            let end = Position::new(i << CSI_MIN_SHIFT).unwrap();
            linear.update(CSI_MIN_SHIFT as u8, 5, end, end, chunk);
            let capacity = linear.capacity();
            let during_growth = capacity + if capacity != previous { previous } else { 0 };
            assert!(during_growth <= (3 * i).max(4));
        }
    }

    #[test]
    fn bai_reserves_linear_slots_separately_from_bins() {
        let window = 1_u64 << CSI_MIN_SHIFT;
        let csi = BamIndexKind::Csi {
            min_shift: CSI_MIN_SHIFT,
            depth: CSI_DEPTH,
        };
        for (length, slots) in [(1, 4), (window, 4), (window + 1, 6), (1 << 29, 3 << 15)] {
            // One extra CSI root bin, but no BAI linear offsets.
            let bai_bytes = hts_base_bytes_for_lengths([length], BamIndexKind::Bai).unwrap();
            let csi_bytes = hts_base_bytes_for_lengths([length], csi).unwrap();
            assert_eq!(
                bai_bytes + HTS_BIN_ENTRY_RESERVATION_BYTES,
                csi_bytes + slots * size_of::<VirtualPosition>(),
            );
        }
        let lengths = [1, window + 1];
        let bai_bytes = hts_base_bytes_for_lengths(lengths, BamIndexKind::Bai).unwrap();
        let csi_bytes = hts_base_bytes_for_lengths(lengths, csi).unwrap();
        assert_eq!(
            bai_bytes + 2 * HTS_BIN_ENTRY_RESERVATION_BYTES,
            csi_bytes + (4 + 6) * size_of::<VirtualPosition>(),
        );
        assert!(
            hts_base_bytes_for_lengths(std::iter::repeat_n(u64::MAX, 64), BamIndexKind::Bai)
                .is_err()
        );
    }

    #[test]
    fn csi_index_retains_a_hit_past_the_bai_coordinate_limit() {
        use noodles_csi::BinningIndex as _;
        let kind = BamIndexKind::Csi {
            min_shift: 14,
            depth: 6,
        };
        let loc = Position::new((1 << 29) + 1).unwrap();
        let chunk = Chunk::new(10_u64.into(), 100_u64.into());
        let mut index = NoodlesIndexBuilder::new(kind);
        index.add_record(Some((0, loc, loc, true)), chunk).unwrap();

        let tmp = tempfile::tempdir().unwrap();
        let path = tmp.path().join("alignments.bam.csi");
        index.write(&path, 1).unwrap();
        let reopened = csi::fs::read(path).unwrap();
        assert_eq!(reopened.query(0, (loc..=loc).into()).unwrap(), [chunk]);
    }

    #[test]
    fn multithreaded_csi_bam_matches_single_threaded_and_supports_region_queries() {
        use crate::output::bam::sort_record::BamDuplicateState;

        let tmp = tempfile::tempdir().unwrap();
        // A real long-contig BAM dictionary needs no equally large FASTA or
        // search index. Every record below lies within the declared bounds.
        let header: sam::Header = format!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{}\n@RG\tID:rg1\tSM:sample1\tLB:lib1\tPL:ILLUMINA\n",
            (1 << 29) + 100_000
        )
        .parse()
        .unwrap();

        let high_pos: i32 = (1 << 29) + 100;
        let make_records = || -> Vec<BamProjectedRecord> {
            // Write 2,500 records so the BGZF stream spans multiple 64 KiB blocks.
            (0..2500_i32)
                .map(|i| BamProjectedRecord {
                    conversion: None,
                    duplicate_state: BamDuplicateState::Singleton,
                    equal_best: false,
                    multi_source: false,
                    record: ProjectedRecord {
                        qname: format!("read-{i:05}").into_bytes(),
                        flag: 0,
                        ref_id: 0,
                        pos: high_pos + i * 10,
                        mapq: 60,
                        cigar: vec![CigarOp {
                            code: CigarCode::M,
                            len: 60,
                        }],
                        next_ref_id: -1,
                        next_pos: -1,
                        tlen: 0,
                        seq: vec![b'A'; 60],
                        qual: vec![30; 60],
                        nm: Some(0),
                        md: Some("60".to_owned()),
                        sa: None,
                        mate_cigar: None,
                        segment_rank: 0,
                        ordinal: i as u64,
                        mate_rank: 0,
                        piece_rank: 0,
                    },
                })
                .collect()
        };

        let kind = BamIndexKind::Csi {
            min_shift: CSI_MIN_SHIFT,
            depth: CSI_DEPTH,
        };
        let mut outputs = Vec::new();
        for workers in [0_usize, 4] {
            let bam_path = tmp.path().join(format!("w{workers}.bam"));
            let csi_path = tmp.path().join(format!("w{workers}.bam.csi"));
            let mut writer =
                BamWriter::create_with_header(&bam_path, header.clone(), "rg1", 6, workers, kind)
                    .unwrap();
            for rec in make_records() {
                writer.write_record(rec).unwrap();
            }
            let stats = writer.finish(&csi_path).unwrap();
            assert_eq!(stats.records, 2500);
            assert_eq!(stats.mapped_records, 2500);
            outputs.push((
                std::fs::read(&bam_path).unwrap(),
                std::fs::read(&csi_path).unwrap(),
                bam_path,
                csi_path,
            ));
        }

        // Compressed BAM and CSI bytes must be identical between single and multithreaded.
        assert_eq!(outputs[0].0, outputs[1].0);
        assert_eq!(outputs[0].1, outputs[1].1);

        // Verify CSI region query past 2^29 bp using noodles_bam::io::IndexedReader.
        let index = csi::fs::read(&outputs[1].3).unwrap();
        let mut reader = bam::io::indexed_reader::Builder::default()
            .set_index(index)
            .build_from_path(&outputs[1].2)
            .unwrap();
        let header = reader.read_header().unwrap();
        let query_start = Position::new((high_pos as usize) + 1 + 1000 * 10).unwrap();
        let query_end = Position::new((high_pos as usize) + 1 + 1005 * 10).unwrap();
        let region = noodles_core::Region::new("chr1", query_start..=query_end);
        let hits: Vec<_> = reader
            .query(&header, &region)
            .unwrap()
            .records()
            .map(Result::unwrap)
            .collect();
        let expected: Vec<_> = (995..=1005).map(|i| format!("read-{i:05}")).collect();
        let names: Vec<_> = hits.iter().map(|r| r.name().unwrap().to_string()).collect();
        assert_eq!(names, expected);

        // The diagnostics CI job enables external validation after installing
        // both tools. The regular Rust test still exercises the full CSI path.
        if let Some(jar) = std::env::var_os("CITLALI_TEST_PICARD_JAR") {
            use std::process::Command;
            let bam_path = &outputs[1].2;
            let indexed = Command::new("samtools")
                .arg("view")
                .arg(bam_path)
                .arg(format!("chr1:{query_start}-{query_end}"))
                .output()
                .unwrap();
            assert!(
                indexed.status.success(),
                "{}",
                String::from_utf8_lossy(&indexed.stderr)
            );
            let text = std::str::from_utf8(&indexed.stdout).unwrap();
            let external: Vec<_> = text
                .lines()
                .map(|line| line.split('\t').next().unwrap())
                .collect();
            assert_eq!(external, expected);

            // No reference sequence is supplied, so this verifies structure
            // and index offsets, not the record's reference-dependent NM.
            // Picard warns about BAI's limit from the dictionary length even
            // when the BAM has CSI. Keep all other validation enabled.
            let valid = Command::new("java")
                .arg("-jar")
                .arg(&jar)
                .args(["ValidateSamFile", "--INPUT"])
                .arg(bam_path)
                .args([
                    "--MODE",
                    "SUMMARY",
                    "--INDEX_VALIDATION_STRINGENCY",
                    "EXHAUSTIVE",
                    "--IGNORE",
                    "REF_SEQ_TOO_LONG_FOR_BAI",
                ])
                .output()
                .unwrap();
            assert!(
                valid.status.success(),
                "{}{}",
                String::from_utf8_lossy(&valid.stdout),
                String::from_utf8_lossy(&valid.stderr)
            );
        }
    }
}
