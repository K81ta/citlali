//! Open FASTQ streams and retain raw mate evidence at the parser boundary.
use super::{FastqInput, FragmentId, InputError, InputSource, ReadRole};
use crate::runtime::parser_io::{
    buffer_sequence, parser_unit_limit, BoundedBufRead, MAX_PARSER_UNIT_BYTES,
};
use std::fs::File;
use std::io::{self, BufRead, Read};
use std::path::{Path, PathBuf};

const FASTQ_IO_BUFFER_BYTES: usize = 64 * 1024;
const PARSER_SCRATCH_RELEASE_BYTES: usize = 1024 * 1024;

pub(super) struct SourceReader {
    source_id: u64,
    r1: FastqReader,
    r1_scratch: FastqScratch,
    // Paired input always has a second record buffer but only split files
    // need a second underlying reader.
    r2_reader: Option<FastqReader>,
    r2_scratch: Option<FastqScratch>,
    next_ordinal: u64,
    current_ordinal: u64,
}

impl SourceReader {
    pub(super) fn open(source: InputSource) -> Result<Self, InputError> {
        let InputSource { id, files } = source;
        let paired = files.is_paired();
        let (r1, r2) = match files {
            FastqInput::Single(path) | FastqInput::Interleaved(path) => (path, None),
            FastqInput::Paired { r1, r2 } => (r1, Some(r2)),
        };
        let same_file = || {
            InputError::Configuration(format!(
                "input source {id} uses the same FASTQ file for R1 and R2. Supply separate mate files."
            ))
        };
        if r2
            .as_ref()
            .is_some_and(|path| path.as_os_str() == r1.as_os_str())
        {
            return Err(if is_stdin(&r1) {
                InputError::Configuration(
                    "R1 and R2 cannot both read from standard input (-). Supply a separate input for one mate."
                        .to_owned(),
                )
            } else {
                same_file()
            });
        }

        // Open both handles before reading either compression signature. A FIFO
        // producer may open both outputs before it starts sending their data.
        let first = open_stream(id, ReadRole::R1, &r1)?;
        let second = r2
            .map(|path| open_stream(id, ReadRole::R2, &path).map(|stream| (path, stream)))
            .transpose()?;
        if let Some((_, stream)) = &second {
            if first.identity.is_some() && first.identity == stream.identity {
                return Err(same_file());
            }
        }
        let r1 = FastqReader::new(id, ReadRole::R1, r1, first.input)?;
        let r2_reader = second
            .map(|(path, stream)| FastqReader::new(id, ReadRole::R2, path, stream.input))
            .transpose()?;
        Ok(Self {
            source_id: id,
            r1,
            r1_scratch: FastqScratch::default(),
            r2_reader,
            r2_scratch: paired.then(FastqScratch::default),
            next_ordinal: 0,
            current_ordinal: 0,
        })
    }

    pub(super) fn read_next_fragment(
        &mut self,
        read_budget: Option<usize>,
    ) -> Result<bool, InputError> {
        crate::runtime::cancel::check().map_err(|_| InputError::Cancelled)?;
        let r1_bytes = self
            .r1
            .read_record(ReadRole::R1, &mut self.r1_scratch, read_budget)?;
        if let Some(r2_scratch) = &mut self.r2_scratch {
            let r2 = self.r2_reader.as_mut().unwrap_or(&mut self.r1);
            let r2_bytes = r2.read_record(
                ReadRole::R2,
                r2_scratch,
                read_budget.map(|limit| limit - r1_bytes),
            )?;
            match (r1_bytes != 0, r2_bytes != 0) {
                (false, false) => return Ok(false),
                (true, true) => check_paired_headers(
                    self.source_id,
                    self.next_ordinal + 1,
                    self.r1_scratch.record().header,
                    r2_scratch.record().header,
                )?,
                (true, false) => {
                    return Err(InputError::StreamLengthMismatch {
                        source_id: self.source_id,
                        early_eof: ReadRole::R2,
                    });
                }
                (false, true) => {
                    return Err(InputError::StreamLengthMismatch {
                        source_id: self.source_id,
                        early_eof: ReadRole::R1,
                    });
                }
            }
        } else if r1_bytes == 0 {
            return Ok(false);
        }

        self.current_ordinal = self.next_ordinal;
        self.next_ordinal += 1;
        Ok(true)
    }

    pub(super) fn current_id(&self) -> FragmentId {
        FragmentId {
            source_id: self.source_id,
            source_ordinal: self.current_ordinal,
        }
    }

    pub(super) fn current_records(&self) -> FragmentRecords<'_> {
        FragmentRecords {
            r1: self.r1_scratch.record(),
            r2: self.r2_scratch.as_ref().map(FastqScratch::record),
        }
    }

    pub(super) fn release_oversized_scratch(&mut self, raw_bytes: usize) {
        if raw_bytes >= PARSER_SCRATCH_RELEASE_BYTES {
            self.r1_scratch = FastqScratch::default();
            if let Some(scratch) = &mut self.r2_scratch {
                *scratch = FastqScratch::default();
            }
        }
    }
}

fn is_stdin(path: &Path) -> bool {
    path.as_os_str() == "-"
}

#[cfg(unix)]
type FileIdentity = (u64, u64);
#[cfg(not(unix))]
type FileIdentity = PathBuf;

struct OpenFastqStream {
    input: Box<dyn Read>,
    identity: Option<FileIdentity>,
}

fn open_stream(source_id: u64, role: ReadRole, path: &Path) -> Result<OpenFastqStream, InputError> {
    if is_stdin(path) {
        return Ok(OpenFastqStream {
            input: Box::new(io::stdin()),
            identity: None,
        });
    }
    let io_error = |source| InputError::Io {
        source_id,
        role,
        path: path.to_owned(),
        source,
    };
    let file = File::open(path).map_err(io_error)?;
    #[cfg(unix)]
    let identity = {
        use std::os::unix::fs::MetadataExt;
        let metadata = file.metadata().map_err(io_error)?;
        (metadata.dev(), metadata.ino())
    };
    #[cfg(not(unix))]
    let identity = path.canonicalize().map_err(io_error)?;
    Ok(OpenFastqStream {
        input: Box::new(file),
        identity: Some(identity),
    })
}

type MaintainedFastqReader = noodles_fastq::io::Reader<BoundedBufRead<Box<dyn BufRead>>>;

struct FastqReader {
    source_id: u64,
    path: PathBuf,
    reader: MaintainedFastqReader,
    record_number: u64,
}

impl FastqReader {
    fn new(
        source_id: u64,
        role: ReadRole,
        path: PathBuf,
        input: Box<dyn Read>,
    ) -> Result<Self, InputError> {
        let reader = buffer_sequence(input, Some(FASTQ_IO_BUFFER_BYTES)).map_err(|source| {
            InputError::Io {
                source_id,
                role,
                path: path.clone(),
                source,
            }
        })?;
        Ok(Self {
            source_id,
            path,
            reader: noodles_fastq::io::Reader::new(BoundedBufRead::new(reader)),
            record_number: 0,
        })
    }

    fn read_record(
        &mut self,
        role: ReadRole,
        scratch: &mut FastqScratch,
        read_budget: Option<usize>,
    ) -> Result<usize, InputError> {
        scratch.clear();
        let record_number = self.record_number + 1;
        self.reader.get_mut().begin_unit(
            true,
            read_budget.unwrap_or(usize::MAX).min(MAX_PARSER_UNIT_BYTES),
        );

        let bytes = match self.reader.read_record(&mut scratch.record) {
            Ok(bytes) => bytes,
            Err(source) => {
                self.reader.get_mut().finish_unit();
                return Err(self.parser_error(role, record_number, read_budget, source));
            }
        };

        if bytes == 0 {
            self.reader.get_mut().finish_unit();
            return Ok(0);
        }

        self.reader.get_mut().swap_first_line(&mut scratch.header);
        self.reader.get_mut().finish_unit();
        self.validate_record(role, scratch, record_number)?;
        self.record_number = record_number;
        Ok(bytes)
    }

    fn parser_error(
        &self,
        role: ReadRole,
        record_number: u64,
        read_budget: Option<usize>,
        source: io::Error,
    ) -> InputError {
        if let Some(limit) = parser_unit_limit(&source) {
            if read_budget == Some(limit) {
                return InputError::FastqReadBudget {
                    source_id: self.source_id,
                    role,
                    record: record_number,
                    remaining_bytes: limit,
                };
            }
            return self.invalid(
                role,
                record_number,
                format!("FASTQ parser workspace exceeds {limit} bytes"),
            );
        }

        match source.kind() {
            io::ErrorKind::InvalidData => {
                self.invalid(role, record_number, format!("FASTQ syntax error: {source}"))
            }
            io::ErrorKind::UnexpectedEof => {
                self.invalid(role, record_number, "truncated four-line FASTQ record")
            }
            _ => InputError::Io {
                source_id: self.source_id,
                role,
                path: self.path.clone(),
                source,
            },
        }
    }

    fn validate_record(
        &self,
        role: ReadRole,
        scratch: &FastqScratch,
        record_number: u64,
    ) -> Result<(), InputError> {
        if scratch.header.first() != Some(&b'@') || scratch.header.len() == 1 {
            return Err(self.invalid(
                role,
                record_number,
                "header must start with '@' and contain an id",
            ));
        }
        let (qname, _, _) = read_identity(&scratch.header);
        if qname.is_empty() || qname.len() > 254 || qname.contains(&0) {
            return Err(self.invalid(
                role,
                record_number,
                "read name must be 1..=254 bytes without NUL",
            ));
        }
        if scratch.record.sequence().is_empty() {
            return Err(self.invalid(role, record_number, "sequence is empty"));
        }
        if let Some((index, base)) = scratch
            .record
            .sequence()
            .iter()
            .copied()
            .enumerate()
            .find(|(_, base)| !is_iupac_dna(*base))
        {
            return Err(self.invalid(
                role,
                record_number,
                format!("invalid sequence byte 0x{base:02x} at offset {index}"),
            ));
        }
        if scratch.record.sequence().len() != scratch.record.quality_scores().len() {
            return Err(self.invalid(
                role,
                record_number,
                format!(
                    "sequence/quality length mismatch: {} vs {}",
                    scratch.record.sequence().len(),
                    scratch.record.quality_scores().len()
                ),
            ));
        }
        if let Some((index, quality)) = scratch
            .record
            .quality_scores()
            .iter()
            .copied()
            .enumerate()
            .find(|(_, quality)| !(33..=126).contains(quality))
        {
            return Err(self.invalid(
                role,
                record_number,
                format!("invalid Phred+33 quality byte 0x{quality:02x} at offset {index}"),
            ));
        }
        Ok(())
    }

    fn invalid(&self, role: ReadRole, record: u64, message: impl Into<String>) -> InputError {
        InputError::InvalidFastq {
            source_id: self.source_id,
            role,
            record,
            message: message.into(),
        }
    }
}

#[derive(Default)]
struct FastqScratch {
    header: Vec<u8>,
    record: noodles_fastq::Record,
}

impl FastqScratch {
    fn clear(&mut self) {
        self.header.clear();
    }

    fn record(&self) -> RawRecord<'_> {
        RawRecord {
            header: &self.header,
            sequence: self.record.sequence(),
            quality: self.record.quality_scores(),
        }
    }
}

#[derive(Clone, Copy)]
pub(super) struct RawRecord<'a> {
    pub(super) header: &'a [u8],
    pub(super) sequence: &'a [u8],
    pub(super) quality: &'a [u8],
}

pub(super) struct FragmentRecords<'a> {
    pub(super) r1: RawRecord<'a>,
    pub(super) r2: Option<RawRecord<'a>>,
}
impl<'a> FragmentRecords<'a> {
    pub(super) fn iter(&self) -> impl Iterator<Item = (ReadRole, RawRecord<'a>)> + '_ {
        [(ReadRole::R1, Some(self.r1)), (ReadRole::R2, self.r2)]
            .into_iter()
            .filter_map(|(role, record)| record.map(|record| (role, record)))
    }
}

fn check_paired_headers(
    source_id: u64,
    record: u64,
    left_header: &[u8],
    right_header: &[u8],
) -> Result<(), InputError> {
    let (left, left_suffix, left_comment) = read_identity(left_header);
    let (right, right_suffix, right_comment) = read_identity(right_header);
    if left != right {
        return Err(InputError::PairIdentityMismatch {
            source_id,
            record,
            left_role: ReadRole::R1,
            right_role: ReadRole::R2,
            left_header_bytes: left_header.len(),
            right_header_bytes: right_header.len(),
            left_preview: left.iter().copied().take(80).collect(),
            right_preview: right.iter().copied().take(80).collect(),
        });
    }
    for (role, suffix, comment) in [
        (ReadRole::R1, left_suffix, left_comment),
        (ReadRole::R2, right_suffix, right_comment),
    ] {
        if let Some(declared) = suffix
            .into_iter()
            .chain(illumina_comment_role(comment))
            .find(|&declared| declared != role)
        {
            return Err(InputError::InvalidFastq {
                source_id,
                role,
                record,
                message: format!(
                    "header declares {declared} but expected {role}. Check mate order."
                ),
            });
        }
    }
    Ok(())
}

pub(super) fn read_identity(header: &[u8]) -> (&[u8], Option<ReadRole>, &[u8]) {
    debug_assert!(header.starts_with(b"@"));
    let body = &header[1..];
    let token_end = body
        .iter()
        .position(|byte| byte.is_ascii_whitespace())
        .unwrap_or(body.len());
    let (name, comment) = body.split_at(token_end);
    if let Some(identity) = name.strip_suffix(b"/1") {
        (identity, Some(ReadRole::R1), comment)
    } else if let Some(identity) = name.strip_suffix(b"/2") {
        (identity, Some(ReadRole::R2), comment)
    } else {
        (name, None, comment)
    }
}

fn illumina_comment_role(comment: &[u8]) -> Option<ReadRole> {
    // The first Illumina comment token has read:filtered:control:index fields.
    let token = comment
        .split(|byte| byte.is_ascii_whitespace())
        .find(|part| !part.is_empty())?;
    let mut fields = token.split(|&byte| byte == b':');
    let role = match fields.next()? {
        b"1" => ReadRole::R1,
        b"2" => ReadRole::R2,
        _ => return None,
    };
    if !matches!(fields.next()?, b"Y" | b"N") {
        return None;
    }
    let control = fields.next()?;
    if control.is_empty() || !control.iter().all(u8::is_ascii_digit) {
        return None;
    }
    fields.next()?;
    fields.next().is_none().then_some(role)
}

pub(crate) fn is_iupac_dna(base: u8) -> bool {
    matches!(
        base.to_ascii_uppercase(),
        b'A' | b'C'
            | b'G'
            | b'T'
            | b'R'
            | b'Y'
            | b'S'
            | b'W'
            | b'K'
            | b'M'
            | b'B'
            | b'D'
            | b'H'
            | b'V'
            | b'N'
    )
}

/// Snapshot only the requested fragments, preserving the input layout for replays.
pub(crate) fn fastq_prefix(
    source: InputSource,
    scratch_dir: &Path,
    pairs: u64,
    record_budget: usize,
) -> Result<(InputSource, u64, [u8; 32]), String> {
    use sha2::{Digest, Sha256};
    use std::io::{BufWriter, Write};
    let mut identity = Sha256::new();
    identity.update(if source.has_r2() {
        b"citlali-paired-prefix\0".as_slice()
    } else {
        b"citlali-single-prefix\0"
    });
    let id = source.id;
    let r1_path = scratch_dir.join("prefix1.fq");
    let r2_path = source.has_r2().then(|| scratch_dir.join("prefix2.fq"));
    let mut reader = SourceReader::open(source).map_err(|e| e.to_string())?;
    let create = |p| {
        File::create(p)
            .map(BufWriter::new)
            .map_err(|e| e.to_string())
    };
    let mut r1 = create(&r1_path)?;
    let mut r2 = r2_path.as_ref().map(create).transpose()?;
    let mut actual = 0;
    while actual < pairs
        && reader
            .read_next_fragment(Some(record_budget))
            .map_err(|e| e.to_string())?
    {
        for (role, raw) in reader.current_records().iter() {
            identity.update([role.index() as u8]);
            for field in [raw.header, raw.sequence, raw.quality] {
                identity.update((field.len() as u64).to_le_bytes());
                identity.update(field);
            }
            let file = match role {
                ReadRole::R1 => &mut r1,
                ReadRole::R2 => r2.as_mut().expect("prefix layout matches input"),
            };
            for part in [
                raw.header,
                b"\n",
                raw.sequence,
                b"\n+\n",
                raw.quality,
                b"\n",
            ] {
                file.write_all(part).map_err(|e| e.to_string())?;
            }
        }
        actual += 1;
    }
    for w in std::iter::once(&mut r1).chain(r2.as_mut()) {
        w.flush().map_err(|e| e.to_string())?;
    }
    let prefix = match r2_path {
        Some(path) => InputSource::paired(id, r1_path, path),
        None => InputSource::single(id, r1_path),
    };
    Ok((prefix, actual, identity.finalize().into()))
}
