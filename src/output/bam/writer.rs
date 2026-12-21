//! SAM projection encoding, BGZF BAM, and synchronized BAI/CSI output.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::BufWriter;
use std::path::{Path, PathBuf};

use noodles_bam::{self as bam, bai};
use noodles_bgzf as bgzf;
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

use crate::fragment_record::MappingState;
use crate::fragment_record::{ChemistryComparison, SourceCatalogEntry};
use crate::reference::CanonicalReference;
use crate::runtime::digest::{hex_lower, Sha256Writer};

use super::index::{CSI_DEPTH, CSI_MIN_SHIFT};
use super::sort_record::{BamProjectedRecord, CigarCode, CigarOp, ProjectedRecord};
use super::{io_error, BamIndexKind, BamOutputError, SamPlatform};

const EQUAL_BEST_TAG: Tag = Tag::new(b'Z', b'T');
const STATE_TAG: Tag = Tag::new(b'Z', b'C');
const CHEMISTRY_TAG: Tag = Tag::new(b'Z', b'Y');
const PROVENANCE_TAG: Tag = Tag::new(b'Z', b'P');
const DUPLICATE_STATE_TAG: Tag = Tag::new(b'Z', b'D');
const MOLECULAR_OBSERVATION_TAG: Tag = Tag::new(b'Z', b'M');
const MAPQ_STATE_TAG: Tag = Tag::new(b'Z', b'Q');
const COMPONENT_CONFIDENCE_TAG: Tag = Tag::new(b'Z', b'K');
const READ_GROUP_TAG: Tag = Tag::new(b'R', b'G');

const HTS_WRITE_BUFFER_BYTES: usize = 64 * 1024;
const HTS_CODEC_BUFFER_RESERVATION_BYTES: usize = 128 * 1024 + HTS_WRITE_BUFFER_BYTES;
const HTS_INDEX_ENTRY_RESERVATION_BYTES: usize = 256;
// An alignment in an ancestor bin may add its own chunk and split one leaf
// chunk. Include spare capacity and the copies noodles makes during optimization.
pub(super) const HTS_INDEX_CROSSING_RESERVATION_BYTES: usize = 128;

fn read_group_id(source: &SourceCatalogEntry) -> String {
    source
        .read_group
        .clone()
        .unwrap_or_else(|| format!("citlali-source-{}", source.source_id))
}

pub(super) fn hts_base_bytes(
    reference: &CanonicalReference,
    index_kind: BamIndexKind,
) -> Result<usize, BamOutputError> {
    let (min_shift, depth, has_linear_index) = match index_kind {
        BamIndexKind::Bai => (CSI_MIN_SHIFT, 5_u32, true),
        BamIndexKind::Csi { .. } => (CSI_MIN_SHIFT, CSI_DEPTH, false),
    };
    let mut index_entries = 0_u64;
    for contig in reference.contigs() {
        let length = contig.base_length.max(1);
        for level in 0..=depth {
            let span = 1_u64 << (min_shift + 3 * level);
            index_entries = index_entries
                .checked_add(length.div_ceil(span))
                .ok_or_else(|| {
                    BamOutputError::Configuration("HTS index reservation entry overflow".to_owned())
                })?;
        }
        if has_linear_index {
            let span = 1_u64 << min_shift;
            index_entries = index_entries
                .checked_add(length.div_ceil(span))
                .ok_or_else(|| {
                    BamOutputError::Configuration(
                        "HTS linear-index reservation overflow".to_owned(),
                    )
                })?;
        }
    }
    let index_bytes = usize::try_from(index_entries)
        .ok()
        .and_then(|entries| entries.checked_mul(HTS_INDEX_ENTRY_RESERVATION_BYTES))
        .ok_or_else(|| {
            BamOutputError::Configuration("HTS index memory reservation exceeds usize".to_owned())
        })?;
    index_bytes
        .checked_add(HTS_CODEC_BUFFER_RESERVATION_BYTES)
        .ok_or_else(|| BamOutputError::Configuration("HTS memory reservation overflow".to_owned()))
}

pub(super) struct BamWriter {
    path: PathBuf,
    writer: bam::io::Writer<bgzf::io::Writer<BufWriter<Sha256Writer<File>>>>,
    header: sam::Header,
    index: NoodlesIndexBuilder,
    reference_sequence_count: usize,
    records: u64,
    mapped_records: u64,
    read_groups: BTreeMap<u64, String>,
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
        sources: &[SourceCatalogEntry],
        compression_level: u32,
        index_kind: BamIndexKind,
        platform: Option<SamPlatform>,
    ) -> Result<Self, BamOutputError> {
        let header = build_sam_header(reference, sources, platform)?;
        let level = u8::try_from(compression_level)
            .ok()
            .and_then(bgzf::io::writer::CompressionLevel::new)
            .ok_or_else(|| {
                BamOutputError::Configuration("compression_level must be in 0..=9".to_owned())
            })?;
        let file = File::create(path).map_err(|source| io_error("create BAM", path, source))?;
        let bgzf = bgzf::io::writer::Builder::default()
            .set_compression_level(level)
            .build_from_writer(buffered_hts_file(file));
        let mut writer = bam::io::Writer::from(bgzf);
        writer
            .write_header(&header)
            .map_err(|source| io_error("write BAM header", path, source))?;
        Ok(Self {
            path: path.to_owned(),
            writer,
            header,
            index: NoodlesIndexBuilder::new(index_kind),
            reference_sequence_count: reference.contigs().len(),
            records: 0,
            mapped_records: 0,
            read_groups: sources
                .iter()
                .map(|source| (source.source_id, read_group_id(source)))
                .collect(),
        })
    }

    pub(super) fn write_record(
        &mut self,
        projected: BamProjectedRecord,
    ) -> Result<(), BamOutputError> {
        let start = self.writer.get_ref().virtual_position();
        let alignment_context = index_alignment_context(&projected.record)?;
        let read_group = &self.read_groups[&projected.source_id];
        let sam_record = projected_to_sam_record(projected, read_group)?;
        self.writer
            .write_alignment_record(&self.header, &sam_record)
            .map_err(|source| io_error("write BAM record", &self.path, source))?;
        let end = self.writer.get_ref().virtual_position();
        self.index
            .add_record(alignment_context, Chunk::new(start, end))?;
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

    pub(super) fn finish(self, index_path: &Path) -> Result<BamWriterStats, BamOutputError> {
        let output = self
            .writer
            .into_inner()
            .finish()
            .map_err(|source| io_error("finish BAM BGZF", &self.path, source))?;
        let bam_sha256 = finish_hts_file(output, "sync BAM", &self.path)?;
        let index_sha256 = self
            .index
            .write(index_path, self.reference_sequence_count)?;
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
    sources: &[SourceCatalogEntry],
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
    for source in sources {
        let read_group = read_group_id(source);
        let sample = source
            .sample_label
            .clone()
            .unwrap_or_else(|| format!("sample-{}", source.sample_id));
        let library = source
            .library_label
            .clone()
            .unwrap_or_else(|| format!("library-{}", source.library_id));
        for value in [&read_group, &sample, &library] {
            validate_header_field(value)?;
        }
        write!(&mut text, "@RG\tID:{read_group}\tSM:{sample}\tLB:{library}")
            .map_err(|_| BamOutputError::Projection("SAM header formatting failed".to_owned()))?;
        if let Some(platform) = platform {
            text.push_str("\tPL:");
            text.push_str(platform.0);
        }
        text.push('\n');
    }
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

fn validate_header_field(value: &str) -> Result<(), BamOutputError> {
    if value.is_empty()
        || value
            .as_bytes()
            .iter()
            .any(|byte| *byte == 0 || *byte == b'\t' || *byte == b'\n' || *byte == b'\r')
    {
        return Err(BamOutputError::Projection(format!(
            "SAM header field {value:?} is not representable"
        )));
    }
    Ok(())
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
    let mut fields = Vec::with_capacity(13);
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
    if record.component_primary {
        fields.push((Tag::new(b'Z', b'E'), SamValue::from("component")));
    }
    if let Some(chemistry) = projected.conversion {
        let ct = chemistry == ChemistryComparison::C2T;
        let reverse = record.flag & Flags::REVERSE_COMPLEMENTED.bits() != 0;
        fields.push((
            Tag::new(b'X', b'G'),
            SamValue::from(if ct { "CT" } else { "GA" }),
        ));
        fields.push((
            Tag::new(b'X', b'R'),
            SamValue::from(if ct != reverse { "CT" } else { "GA" }),
        ));
    }
    fields.push((READ_GROUP_TAG, SamValue::from(read_group)));
    let mapping_state = match record.state {
        MappingState::Mapped => "mapped",
        MappingState::Unmapped => "unmapped",
    };
    fields.push((STATE_TAG, SamValue::from(mapping_state)));
    fields.push((CHEMISTRY_TAG, SamValue::from(projected.chemistry.tag())));
    fields.push((
        PROVENANCE_TAG,
        SamValue::from(format!("source={}", projected.source_id)),
    ));
    fields.push((
        DUPLICATE_STATE_TAG,
        SamValue::from(projected.duplicate_state.tag()),
    ));
    let molecular_observation = projected
        .molecular_observation
        .as_ref()
        .map_or_else(|| "unavailable".to_owned(), |digest| hex_lower(digest));
    fields.push((
        MOLECULAR_OBSERVATION_TAG,
        SamValue::from(molecular_observation),
    ));
    fields.push((
        EQUAL_BEST_TAG,
        SamValue::from(i32::from(projected.equal_best)),
    ));
    fields.push((MAPQ_STATE_TAG, SamValue::from(projected.mapq_state.tag())));
    if let Some(component_confidence) = projected.component_confidence {
        fields.push((
            COMPONENT_CONFIDENCE_TAG,
            SamValue::from(format!(
                "component={};state={}",
                record.segment_rank,
                component_confidence.tag()
            )),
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
    if !record.mapped() {
        return Ok(None);
    }
    let reference_sequence_id = usize::try_from(record.ref_id).map_err(|_| {
        BamOutputError::Projection("mapped BAM record has negative reference id".to_owned())
    })?;
    let start = position_from_zero_based(record.pos, "POS")?;
    let end = usize::try_from(record.index_end()?)
        .ok()
        .and_then(|value| Position::try_from(value).ok())
        .ok_or_else(|| BamOutputError::Projection("invalid BAM alignment end".to_owned()))?;
    Ok(Some((reference_sequence_id, start, end, true)))
}

#[cfg(test)]
mod tests {
    use super::*;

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
}
