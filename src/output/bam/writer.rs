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
        index::{
            reference_sequence::{
                bin::Chunk,
                index::{BinnedIndex, LinearIndex},
                Bin,
            },
            Index, ReferenceSequence,
        },
        BinningIndex as _, Indexer, ReferenceSequence as _,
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

use super::duplicate_states::DuplicateState;
use super::sort_record::{BamProjectedRecord, CigarCode, CigarOp, ProjectedRecord};
use super::{io_error, BamIndexKind, BamOutputError, SamPlatform};

const EQUAL_BEST_TAG: Tag = Tag::new(b'Z', b'T');
const DUPLICATE_STATE_TAG: Tag = Tag::new(b'Z', b'D');
const COMPONENT_TAG: Tag = Tag::new(b'Z', b'K');
const READ_GROUP_TAG: Tag = Tag::new(b'R', b'G');

const HTS_WRITE_BUFFER_BYTES: usize = 64 * 1024;
const HTS_CODEC_BUFFER_RESERVATION_BYTES: usize = 128 * 1024 + HTS_WRITE_BUFFER_BYTES;
// The records of one BGZF block that wait for their index entries. A record takes
// at least 38 bytes, and a growing vector at most three times the slots in use.
const HTS_BLOCK_RECORDS_RESERVATION_BYTES: usize =
    3 * (64 * 1024 / 38 + 1) * size_of::<(AlignmentContext, VirtualPosition)>();
// One bin with its chunks, and its copy in the finished index.
const HTS_BIN_ENTRY_RESERVATION_BYTES: usize = 256;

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
    let (min_shift, depth) = index_kind.geometry();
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
        let windows = length.div_ceil(1_u64 << min_shift);
        // Noodles grows one Vec<VirtualPosition> per contig with resize.
        // Allow its four-slot minimum and both the old (below windows)
        // and new (at most twice windows) buffers during growth. CSI output
        // also collects a linear index, from which it takes the bin offsets.
        let slots = windows.checked_mul(3).ok_or_else(overflow)?.max(4);
        linear_slots = linear_slots.checked_add(slots).ok_or_else(overflow)?;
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
        .and_then(|bytes| {
            bytes.checked_add(
                HTS_CODEC_BUFFER_RESERVATION_BYTES + HTS_BLOCK_RECORDS_RESERVATION_BYTES,
            )
        })
        .ok_or_else(overflow)
}

pub(super) struct BamWriter {
    path: PathBuf,
    writer: bam::io::Writer<BgzfWriter<BufWriter<Sha256Writer<File>>>>,
    header: sam::Header,
    index: NoodlesIndexBuilder,
    pending_index: PendingIndexQueue<Option<AlignmentContext>>,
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

/// The contig, the first and last position, and whether the record is mapped.
type AlignmentContext = (usize, Position, Position, bool);

/// Collects a linear index for BAI and CSI alike.
///
/// Records of one BGZF block and contig wait here, so that each of their chunks
/// can end with the last of them. Later records of the block in the same bin then
/// join the chunk, and a bin gains at most one chunk per block. Readers skip the
/// records of other bins. Extending the chunks to the end of the block instead
/// would let them stop within a record, where some readers fail.
struct NoodlesIndexBuilder {
    kind: BamIndexKind,
    indexer: Indexer<LinearIndex>,
    block: Vec<(AlignmentContext, VirtualPosition)>,
    block_end: VirtualPosition,
}

impl NoodlesIndexBuilder {
    fn new(kind: BamIndexKind) -> Self {
        let (min_shift, depth) = kind.geometry();
        Self {
            kind,
            indexer: Indexer::new(min_shift as u8, depth as u8)
                .expect("fixed index geometry is representable"),
            block: Vec::new(),
            block_end: VirtualPosition::default(),
        }
    }

    /// Every record must pass through here, because the indexer also counts them.
    fn add_record(
        &mut self,
        context: Option<AlignmentContext>,
        chunk: Chunk,
    ) -> Result<(), BamOutputError> {
        let Some(context) = context else {
            return self.index(None, chunk);
        };
        if let Some(((contig, ..), start)) = self.block.first()
            && (*contig, start.compressed()) != (context.0, chunk.start().compressed())
        {
            self.finish_block()?;
        }
        self.block.push((context, chunk.start()));
        self.block_end = chunk.end();
        Ok(())
    }

    fn finish_block(&mut self) -> Result<(), BamOutputError> {
        let mut block = std::mem::take(&mut self.block);
        for (context, start) in block.drain(..) {
            self.index(Some(context), Chunk::new(start, self.block_end))?;
        }
        self.block = block;
        Ok(())
    }

    fn index(
        &mut self,
        context: Option<AlignmentContext>,
        chunk: Chunk,
    ) -> Result<(), BamOutputError> {
        self.indexer.add_record(context, chunk).map_err(|source| {
            BamOutputError::Projection(format!("BAM index update failed: {source}"))
        })
    }

    fn write(
        mut self,
        path: &Path,
        reference_sequence_count: usize,
    ) -> Result<[u8; 32], BamOutputError> {
        self.finish_block()?;
        let index = self.indexer.build(reference_sequence_count);
        let digest = match self.kind {
            BamIndexKind::Bai => {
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
            BamIndexKind::Csi { depth, .. } => {
                let index = with_bin_offsets(&index, depth);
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

/// Replaces the linear index by the offsets of the bins, for CSI.
///
/// The offset of a bin is that of the first record overlapping its first window,
/// as in htslib. That record can lie in an ancestor bin. The offsets that noodles
/// collects for CSI cover only the records inside each bin, and make readers miss
/// those that cross into it.
fn with_bin_offsets(index: &Index<LinearIndex>, depth: u32) -> Index<BinnedIndex> {
    let reference_sequences = index
        .reference_sequences()
        .iter()
        .map(|sequence| {
            let offsets = sequence
                .bins()
                .keys()
                .map(|&id| {
                    let offset = sequence.index().get(first_window(id, depth));
                    (id, offset.copied().unwrap_or_default())
                })
                .collect();
            let metadata = sequence.metadata().cloned();
            ReferenceSequence::new(sequence.bins().clone(), offsets, metadata)
        })
        .collect();
    let unplaced = index.unplaced_unmapped_record_count().unwrap_or_default();
    Index::builder()
        .set_min_shift(index.min_shift())
        .set_depth(index.depth())
        .set_reference_sequences(reference_sequences)
        .set_unplaced_unmapped_record_count(unplaced)
        .build()
}

/// The first smallest window that a bin covers.
fn first_window(mut bin: usize, depth: u32) -> usize {
    // Descend through the first children to the deepest level.
    let first_leaf = Bin::max_id(depth as u8 - 1).expect("fixed CSI geometry is representable") + 1;
    while bin < first_leaf {
        bin = 8 * bin + 1;
    }
    bin - first_leaf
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
        state: DuplicateState,
    ) -> Result<(), BamOutputError> {
        let start = self.writer.get_ref().position();
        let alignment_context = index_alignment_context(&projected.record)?;
        let read_group = &self.read_group;
        let sam_record = projected_to_sam_record(projected, state, read_group)?;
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
    state: DuplicateState,
    read_group: &str,
) -> Result<RecordBuf, BamOutputError> {
    let data = projected_data(&projected, state, read_group)?;
    let record = projected.record;
    let mut flags = Flags::from(record.flag);
    flags.set(Flags::DUPLICATE, state == DuplicateState::Duplicate);
    let mut builder = RecordBuf::builder()
        .set_name(record.qname)
        .set_flags(flags)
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
    state: DuplicateState,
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
    fields.push((DUPLICATE_STATE_TAG, SamValue::from(state.tag())));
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
) -> Result<Option<AlignmentContext>, BamOutputError> {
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
    use super::super::index::{CSI_DEPTH, CSI_MIN_SHIFT};
    use super::*;

    const CSI: BamIndexKind = BamIndexKind::Csi {
        min_shift: CSI_MIN_SHIFT,
        depth: CSI_DEPTH,
    };

    fn position(value: usize) -> Position {
        Position::new(value).unwrap()
    }

    fn row(qname: String, contig: i32, pos: i32, cigar: &[(CigarCode, u32)]) -> BamProjectedRecord {
        let cigar: Vec<_> = cigar
            .iter()
            .map(|&(code, len)| CigarOp { code, len })
            .collect();
        BamProjectedRecord {
            conversion: None,
            equal_best: false,
            multi_source: false,
            record: ProjectedRecord {
                qname: qname.into_bytes(),
                flag: if cigar.is_empty() {
                    Flags::UNMAPPED.bits()
                } else {
                    0
                },
                ref_id: contig,
                pos,
                mapq: 60,
                cigar,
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
                ordinal: 0,
                mate_rank: 0,
                piece_rank: 0,
            },
        }
    }

    #[test]
    fn linear_index_reservation_covers_vector_growth() {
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
    fn both_index_kinds_reserve_linear_slots() {
        let window = 1_u64 << CSI_MIN_SHIFT;
        let fixed = |kind| hts_base_bytes_for_lengths([], kind).unwrap();
        for (length, bins, slots) in [
            (1, 6, 4),
            (window, 6, 4),
            (window + 1, 7, 6),
            (1 << 29, 37_449, 3 << 15),
        ] {
            for (kind, levels) in [(BamIndexKind::Bai, 0), (CSI, 1)] {
                assert_eq!(
                    hts_base_bytes_for_lengths([length], kind).unwrap() - fixed(kind),
                    (bins + levels) * HTS_BIN_ENTRY_RESERVATION_BYTES
                        + slots * size_of::<VirtualPosition>(),
                );
            }
        }
        for kind in [BamIndexKind::Bai, CSI] {
            let one = |length| hts_base_bytes_for_lengths([length], kind).unwrap() - fixed(kind);
            assert_eq!(
                hts_base_bytes_for_lengths([1, window + 1], kind).unwrap() - fixed(kind),
                one(1) + one(window + 1)
            );
            assert!(hts_base_bytes_for_lengths(std::iter::repeat_n(u64::MAX, 64), kind).is_err());
        }
    }

    #[test]
    fn records_alternating_between_bins_add_one_chunk_per_block() {
        // Each record that crosses the boundary lies in the parent bin and
        // splits the chunk of the leaf bin.
        const BLOCKS: u64 = 5;
        const RECORDS: u16 = 1000;
        let boundary = 1 << CSI_MIN_SHIFT;
        for kind in [BamIndexKind::Bai, CSI] {
            let mut index = NoodlesIndexBuilder::new(kind);
            for block in 0..BLOCKS {
                for i in 0..RECORDS {
                    let at = |i: u16| VirtualPosition::try_from((block * 9000, i * 60)).unwrap();
                    let end = position(boundary + usize::from(i % 2));
                    index
                        .add_record(
                            Some((0, position(boundary - 50), end, true)),
                            Chunk::new(at(i), at(i + 1)),
                        )
                        .unwrap();
                }
            }
            // The indexer offers no view of its chunks before it merges them.
            let live = |index: &NoodlesIndexBuilder| {
                format!("{:?}", index.indexer).matches("Chunk {").count() as u64
            };
            assert_eq!(live(&index), 2 * (BLOCKS - 1));
            index.finish_block().unwrap();
            assert_eq!(live(&index), 2 * BLOCKS);
            let index = index.indexer.build(1);
            let metadata = index.reference_sequences()[0].metadata().unwrap();
            assert_eq!(metadata.mapped_record_count(), BLOCKS * u64::from(RECORDS));
            assert_eq!(
                metadata.end_position(),
                VirtualPosition::try_from(((BLOCKS - 1) * 9000, RECORDS * 60)).unwrap()
            );
        }
    }

    #[test]
    fn chunks_end_with_the_last_record_of_their_block_and_contig() {
        let at = |block: u64, offset: u16| VirtualPosition::try_from((block, offset)).unwrap();
        let boundary = 1 << CSI_MIN_SHIFT;
        let mut index = NoodlesIndexBuilder::new(BamIndexKind::Bai);
        // Contig, first position, start and end in the file. The third record
        // spans two blocks, and the next contig starts in the second one.
        for (contig, first, start, end) in [
            (0, 1, at(7, 0), at(7, 100)),
            (0, boundary - 10, at(7, 100), at(7, 200)),
            (0, boundary + 1, at(7, 200), at(9, 50)),
            (0, boundary + 2, at(9, 50), at(9, 150)),
            (1, 1, at(9, 150), at(9, 250)),
        ] {
            let context = (contig, position(first), position(first + 40), true);
            index
                .add_record(Some(context), Chunk::new(start, end))
                .unwrap();
        }
        index.finish_block().unwrap();
        let live = format!("{:?}", index.indexer);
        for (start, end) in [
            (at(7, 0), at(9, 50)),
            (at(7, 100), at(9, 50)),
            (at(7, 200), at(9, 150)),
            (at(9, 150), at(9, 250)),
        ] {
            assert!(
                live.contains(&format!("{:?}", Chunk::new(start, end))),
                "{live}"
            );
        }
        assert_eq!(live.matches("Chunk {").count(), 4);
    }

    #[test]
    fn csi_bin_offset_covers_a_record_crossing_into_the_bin() {
        assert_eq!(first_window(0, CSI_DEPTH), 0);
        assert_eq!(first_window(2, CSI_DEPTH), 1 << 15);
        assert_eq!(first_window(37_449 + 5, CSI_DEPTH), 5);

        let boundary = 1 << CSI_MIN_SHIFT;
        let chunk = |block: u64| {
            Chunk::new(
                VirtualPosition::try_from((block, 0)).unwrap(),
                VirtualPosition::try_from((block, 50)).unwrap(),
            )
        };
        for kind in [BamIndexKind::Bai, CSI] {
            let mut index = NoodlesIndexBuilder::new(kind);
            // The first record lies in the parent bin. The others fill enough
            // of the file to keep their leaf bin apart from it.
            for (block, start) in [
                (1000, boundary - 10),
                (200_000, boundary + 5),
                (400_000, boundary + 5),
            ] {
                index
                    .add_record(
                        Some((0, position(start), position(start + 40), true)),
                        chunk(block),
                    )
                    .unwrap();
            }
            let tmp = tempfile::tempdir().unwrap();
            let path = tmp.path().join("index");
            index.write(&path, 1).unwrap();
            let region = (position(boundary + 6)..=position(boundary + 7)).into();
            let chunks = match kind {
                BamIndexKind::Bai => bai::fs::read(path).unwrap().query(0, region),
                BamIndexKind::Csi { .. } => csi::fs::read(path).unwrap().query(0, region),
            };
            let expected: Vec<_> = [1000, 200_000, 400_000].map(chunk).into();
            assert_eq!(chunks.unwrap(), expected);
        }
    }

    #[test]
    fn csi_index_retains_a_hit_past_the_bai_coordinate_limit() {
        let loc = position((1 << 29) + 1);
        let chunk = Chunk::new(10_u64.into(), 100_u64.into());
        let mut index = NoodlesIndexBuilder::new(CSI);
        index.add_record(Some((0, loc, loc, true)), chunk).unwrap();

        let tmp = tempfile::tempdir().unwrap();
        let path = tmp.path().join("alignments.bam.csi");
        index.write(&path, 1).unwrap();
        let reopened = csi::fs::read(path).unwrap();
        assert_eq!(reopened.query(0, (loc..=loc).into()).unwrap(), [chunk]);
    }

    /// Records on two contigs, with many at the bin boundaries of every level,
    /// an empty contig between them, unmapped mates and unplaced reads.
    fn indexed_fixture() -> Vec<BamProjectedRecord> {
        use CigarCode::{D, M};
        let mut state = 1_u32;
        let mut random = move |n: u32| {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (state >> 8) % n
        };
        let mut rows = Vec::new();
        for contig in [0, 2] {
            let mut placed: Vec<_> = (0..6000)
                .map(|_| {
                    let window = random(FIXTURE_LENGTH >> CSI_MIN_SHIFT) << CSI_MIN_SHIFT;
                    // Leave windows without records.
                    let window = if window >> 19 == 1 { 0 } else { window };
                    let near = 150 - random(300) as i32;
                    let pos = (window as i32 + near).clamp(0, FIXTURE_LENGTH as i32 - 40_000);
                    let cigar = match random(20) {
                        0 => vec![],
                        1 => vec![(M, 30), (D, 1 + random(35_000)), (M, 30)],
                        _ => vec![(M, 60)],
                    };
                    (pos, cigar)
                })
                .collect();
            placed.sort_by_key(|(pos, _)| *pos);
            for (pos, cigar) in placed {
                let kind = if cigar.is_empty() { "unmapped" } else { "read" };
                let name = format!("{kind}-{contig}-{}", rows.len());
                rows.push(row(name, contig, pos, &cigar));
            }
        }
        rows.extend((0..UNPLACED).map(|i| row(format!("unplaced-{i}"), -1, -1, &[])));
        rows
    }
    const FIXTURE_LENGTH: u32 = 5 << 18;
    const UNPLACED: usize = 300;

    fn samtools(args: &[&std::ffi::OsStr]) -> String {
        let output = std::process::Command::new("samtools")
            .args(args)
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        String::from_utf8(output.stdout).unwrap()
    }

    fn check_with_samtools(
        bam_path: &Path,
        spans: &[(String, i32, i64, i64)],
        regions: &[(i32, i64, i64)],
        expected: &[Vec<&str>],
    ) {
        let names = |regions: Vec<String>| -> Vec<String> {
            let mut args = vec!["view".as_ref(), bam_path.as_os_str()];
            args.extend(regions.iter().map(std::ffi::OsStr::new));
            samtools(&args)
                .lines()
                .map(|line| line.split('\t').next().unwrap().to_owned())
                .collect()
        };
        let regions = regions
            .iter()
            .map(|(contig, from, to)| format!("c{contig}:{from}-{to}"))
            .collect();
        assert_eq!(names(regions), expected.concat());
        assert_eq!(names(vec!["*".to_owned()]).len(), UNPLACED);

        let count = |contig: i32, kind: &str| {
            let of_kind = |s: &&(String, i32, i64, i64)| s.1 == contig && s.0.starts_with(kind);
            spans.iter().filter(of_kind).count()
        };
        let mut counts: String = (0..4)
            .map(|contig| {
                let (mapped, unmapped) = (count(contig, "read"), count(contig, "unmapped"));
                format!("c{contig}\t{FIXTURE_LENGTH}\t{mapped}\t{unmapped}\n")
            })
            .collect();
        counts += &format!("*\t0\t0\t{UNPLACED}\n");
        assert_eq!(
            samtools(&["idxstats".as_ref(), bam_path.as_os_str()]),
            counts
        );
    }

    #[test]
    fn indexed_queries_match_a_sequential_scan() {
        let tmp = tempfile::tempdir().unwrap();
        let mut text = "@HD\tVN:1.6\tSO:coordinate\n".to_owned();
        for contig in 0..4 {
            text += &format!("@SQ\tSN:c{contig}\tLN:{FIXTURE_LENGTH}\n");
        }
        let header: sam::Header = text.parse().unwrap();
        // Zero-based half-open spans, as the index has to see them.
        let spans: Vec<_> = indexed_fixture()
            .iter()
            .map(|r| {
                let name = String::from_utf8(r.record.qname.clone()).unwrap();
                let end = r.record.index_end().unwrap();
                (name, r.record.ref_id, i64::from(r.record.pos), end)
            })
            .collect();
        let mut regions = Vec::new();
        for contig in 0..4 {
            for shift in [CSI_MIN_SHIFT, 17, 20] {
                for boundary in (0..=FIXTURE_LENGTH >> shift).map(|i| i64::from(i << shift)) {
                    for (from, to) in [(-20, -1), (1, 1), (60, 90), (-200, 200)] {
                        let (from, to) = (boundary + from, boundary + to);
                        if from > 0 && to <= i64::from(FIXTURE_LENGTH) {
                            regions.push((contig, from, to));
                        }
                    }
                }
            }
        }
        regions.push((0, 1, i64::from(FIXTURE_LENGTH)));
        let expected: Vec<Vec<&str>> = regions
            .iter()
            .map(|&(contig, from, to)| {
                spans
                    .iter()
                    .filter(|(_, c, pos, end)| *c == contig && *pos < to && *end >= from)
                    .map(|(name, ..)| name.as_str())
                    .collect()
            })
            .collect();
        assert!(expected.iter().any(Vec::is_empty));

        for (kind, workers) in [
            (BamIndexKind::Bai, 0),
            (BamIndexKind::Bai, 3),
            (CSI, 0),
            (CSI, 3),
        ] {
            let bam_path = tmp
                .path()
                .join(format!("{}{workers}.bam", kind.extension()));
            let index_path = bam_path.with_added_extension(kind.extension());
            // Without compression the bins are too large to be merged into their parents.
            let mut writer =
                BamWriter::create_with_header(&bam_path, header.clone(), "rg1", 0, workers, kind)
                    .unwrap();
            for record in indexed_fixture() {
                writer
                    .write_record(record, DuplicateState::Singleton)
                    .unwrap();
            }
            writer.finish(&index_path).unwrap();
            assert!(std::fs::metadata(&bam_path).unwrap().len() > 1 << 20);

            let builder = bam::io::indexed_reader::Builder::default();
            let mut reader = match kind {
                BamIndexKind::Bai => builder.set_index(bai::fs::read(&index_path).unwrap()),
                BamIndexKind::Csi { .. } => builder.set_index(csi::fs::read(&index_path).unwrap()),
            }
            .build_from_path(&bam_path)
            .unwrap();
            let header = reader.read_header().unwrap();
            for (&(contig, from, to), expected) in regions.iter().zip(&expected) {
                let interval = position(from as usize)..=position(to as usize);
                let region = noodles_core::Region::new(format!("c{contig}"), interval);
                let names: Vec<_> = reader
                    .query(&header, &region)
                    .unwrap()
                    .records()
                    .map(|record| record.unwrap().name().unwrap().to_string())
                    .collect();
                assert_eq!(&names, expected, "{kind:?} {region}");
            }
            // This starts at the last window and also returns placed unmapped records.
            let unplaced = reader.query_unmapped().unwrap().filter(|record| {
                let name = record.as_ref().unwrap().name().unwrap();
                name.starts_with(b"unplaced")
            });
            assert_eq!(unplaced.count(), UNPLACED);

            if std::env::var_os("CITLALI_TEST_PICARD_JAR").is_some() {
                check_with_samtools(&bam_path, &spans, &regions, &expected);
            }
        }
    }
    #[test]
    fn multithreaded_csi_bam_matches_single_threaded_and_supports_region_queries() {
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
                .map(|i| {
                    let pos = high_pos + i * 10;
                    row(format!("read-{i:05}"), 0, pos, &[(CigarCode::M, 60)])
                })
                .collect()
        };

        let mut outputs = Vec::new();
        for workers in [0_usize, 4] {
            let bam_path = tmp.path().join(format!("w{workers}.bam"));
            let csi_path = tmp.path().join(format!("w{workers}.bam.csi"));
            let mut writer =
                BamWriter::create_with_header(&bam_path, header.clone(), "rg1", 6, workers, CSI)
                    .unwrap();
            for rec in make_records() {
                writer.write_record(rec, DuplicateState::Singleton).unwrap();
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
