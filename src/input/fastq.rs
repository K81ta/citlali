//! Read complete FASTQ fragments, preserving headers and mate order.
use super::{FastqInput, InputError, ReadRole};
use crate::runtime::parser_io::buffer_sequence;
use std::fs::File;
use std::io::{self, BufRead, Read};
use std::ops::Range;
use std::path::{Path, PathBuf};

pub(super) struct SourceReader {
    first: FastqReader,
    second: Option<FastqReader>,
    paired: bool,
    pairs_read: u64,
    scratch: Vec<u8>,
    r1: RecordLines,
    r2: Option<RecordLines>,
    limit: usize,
}

impl SourceReader {
    pub(super) fn open(files: FastqInput, budget: usize) -> Result<Self, InputError> {
        let paired = files.is_paired();
        // One scratch allocation serves both mates. Preserve the former 64 MiB
        // allowance per read without letting a malformed fragment consume GiBs.
        let ceiling = (1 + usize::from(paired)) * 64 * 1024 * 1024;
        let (left, right) = match files {
            FastqInput::Single(path) | FastqInput::Interleaved(path) => (path, None),
            FastqInput::Paired { r1, r2 } => (r1, Some(r2)),
        };
        // A FIFO producer may open both outputs before writing either signature.
        let open = |p: &Path, role| -> Result<Box<dyn Read + Send>, InputError> {
            if p.as_os_str() == "-" {
                Ok(Box::new(io::stdin()))
            } else {
                File::open(p)
                    .map(|f| Box::new(f) as Box<dyn Read + Send>)
                    .map_err(|source| InputError::Io {
                        role,
                        path: p.to_owned(),
                        source,
                    })
            }
        };
        let first = open(&left, ReadRole::R1)?;
        let second = right
            .map(|p| open(&p, ReadRole::R2).map(|s| (p, s)))
            .transpose()?;
        Ok(Self {
            first: FastqReader::new(left, first, ReadRole::R1)?,
            second: second
                .map(|(p, s)| FastqReader::new(p, s, ReadRole::R2))
                .transpose()?,
            paired,
            limit: ceiling.min(budget),
            pairs_read: 0,
            scratch: Vec::new(),
            r1: RecordLines::default(),
            r2: None,
        })
    }

    pub(super) fn read_next_fragment(&mut self) -> Result<bool, InputError> {
        crate::runtime::cancel::check().map_err(|_| InputError::Cancelled)?;
        self.scratch.clear();
        let first = self.first.read_record(&mut self.scratch, self.limit)?;
        if self.paired {
            let second = self
                .second
                .as_mut()
                .unwrap_or(&mut self.first)
                .read_record(&mut self.scratch, self.limit)?;
            let left = &self.first.path;
            let right = self.second.as_ref().map_or(left, |r| &r.path);
            let pair = self.pairs_read + 1;
            match (first, second) {
                (Some(r1), Some(r2)) => {
                    check_paired_headers(pair, &self.scratch, (left, &r1), (right, &r2))?;
                    self.r1 = r1;
                    self.r2 = Some(r2);
                }
                (None, None) => return Ok(false),
                _ if self.second.is_none() => {
                    return Err(InputError::Message(format!(
                        "{}, pair {pair}: missing R2 in interleaved FASTQ",
                        left.display()
                    )))
                }
                (first, _) => {
                    let (short, long) = if first.is_none() {
                        (left, right)
                    } else {
                        (right, left)
                    };
                    return Err(InputError::Message(format!(
                        "{} ends before {}, after {} complete pair{}",
                        short.display(),
                        long.display(),
                        self.pairs_read,
                        if self.pairs_read == 1 { "" } else { "s" }
                    )));
                }
            }
        } else if let Some(r1) = first {
            self.r1 = r1;
        } else {
            return Ok(false);
        }
        self.pairs_read += 1;
        Ok(true)
    }

    pub(super) fn current_records(&self) -> FragmentRecords<'_> {
        FragmentRecords {
            r1: self.r1.record(&self.scratch),
            r2: self.r2.as_ref().map(|r| r.record(&self.scratch)),
        }
    }

    pub(super) fn release_oversized_scratch(&mut self) {
        if self.scratch.capacity() >= 1024 * 1024 {
            self.scratch = Vec::new();
        }
    }
}

// Both mates share one reusable byte buffer. Store line boundaries, not a
// normalized header or a second copy of the sequence.
#[derive(Default)]
struct RecordLines {
    header: Range<usize>,
    sequence: Range<usize>,
    quality: Range<usize>,
    name_end: usize,
    comment_start: usize,
    suffix: Option<ReadRole>,
}

impl RecordLines {
    fn identity<'a>(&self, bytes: &'a [u8]) -> (&'a [u8], Option<ReadRole>, &'a [u8]) {
        (
            &bytes[self.header.start + 1..self.name_end],
            self.suffix,
            &bytes[self.comment_start..self.header.end],
        )
    }

    fn record<'a>(&self, bytes: &'a [u8]) -> RawRecord<'a> {
        RawRecord {
            header: &bytes[self.header.clone()],
            sequence: &bytes[self.sequence.clone()],
            quality: &bytes[self.quality.clone()],
        }
    }
}

struct FastqReader {
    path: PathBuf,
    reader: Box<dyn BufRead + Send>,
    records_read: u64,
}

impl FastqReader {
    fn new(path: PathBuf, input: Box<dyn Read + Send>, role: ReadRole) -> Result<Self, InputError> {
        let reader = buffer_sequence(input, Some(64 * 1024)).map_err(|source| InputError::Io {
            role,
            path: path.clone(),
            source,
        })?;
        Ok(Self {
            path,
            reader,
            records_read: 0,
        })
    }

    fn read_record(
        &mut self,
        bytes: &mut Vec<u8>,
        limit: usize,
    ) -> Result<Option<RecordLines>, InputError> {
        let record = self.records_read + 1;
        let invalid = |message: String| InputError::InvalidFastq {
            path: self.path.clone(),
            record,
            message,
        };
        let mut lines = RecordLines::default();
        for i in 0..4 {
            // Grow within one physical fragment slot, including both mates.
            // At the boundary inspect the next buffer without consuming a byte.
            let start = bytes.len();
            loop {
                let buffer = match self.reader.fill_buf() {
                    Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                    other => other.map_err(|e| invalid(e.to_string()))?,
                };
                if buffer.is_empty() {
                    break;
                }
                let newline = buffer.iter().position(|&b| b == b'\n');
                let n = newline.map_or(buffer.len(), |pos| pos + 1);
                if n > limit - bytes.len() {
                    return Err(invalid(format!(
                        "fragment exceeds the {limit}-byte FASTQ limit; check for missing line breaks"
                    )));
                }
                if bytes.len() + n > bytes.capacity() {
                    let capacity = (bytes.len() + n)
                        .max(bytes.capacity().saturating_mul(2))
                        .min(limit);
                    bytes
                        .try_reserve_exact(capacity - bytes.len())
                        .map_err(|e| invalid(format!("cannot allocate FASTQ scratch: {e}")))?;
                }
                bytes.extend_from_slice(&buffer[..n]);
                self.reader.consume(n);
                if newline.is_some() {
                    break;
                }
            }
            if bytes.len() == start {
                return if i == 0 {
                    Ok(None)
                } else {
                    Err(invalid("truncated four-line FASTQ record".into()))
                };
            }
            // Keep physical bytes for the shared budget, but strip each line ending once.
            let line = &bytes[start..];
            let line = line
                .strip_suffix(b"\n")
                .map_or(line, |s| s.strip_suffix(b"\r").unwrap_or(s));
            let span = start..start + line.len();
            // Validate each structural line before waiting for more pipe data.
            if i == 0 {
                if !line.starts_with(b"@") {
                    return Err(invalid("header must start with '@'".into()));
                }
                let (name, suffix, comment) = read_identity(line);
                if name.is_empty() || name.len() > 254 || name.contains(&0) {
                    return Err(invalid(
                        "read name must be 1..=254 bytes without NUL".into(),
                    ));
                }
                lines.name_end = start + 1 + name.len();
                lines.comment_start = span.end - comment.len();
                lines.header = span;
                lines.suffix = suffix;
            } else if i == 1 {
                lines.sequence = span;
            } else if i == 2 {
                if !line.starts_with(b"+") {
                    return Err(invalid("third FASTQ line must start with '+'".into()));
                }
            } else {
                lines.quality = span;
            }
        }
        let raw = lines.record(bytes);
        if let Some((index, base)) = raw
            .sequence
            .iter()
            .enumerate()
            .find(|(_, b)| !is_iupac_dna(**b))
        {
            return Err(invalid(format!(
                "invalid sequence byte 0x{base:02x} at offset {index}"
            )));
        }
        if raw.sequence.len() != raw.quality.len() {
            return Err(invalid(format!(
                "the sequence has {} bases but the quality has {}",
                raw.sequence.len(),
                raw.quality.len()
            )));
        }
        if let Some((index, quality)) = raw
            .quality
            .iter()
            .copied()
            .enumerate()
            .find(|(_, q)| !(33..=126).contains(q))
        {
            return Err(invalid(format!(
                "invalid Phred+33 quality byte 0x{quality:02x} at offset {index}"
            )));
        }
        self.records_read += 1;
        Ok(Some(lines))
    }
}

#[derive(Clone, Copy)]
pub(crate) struct RawRecord<'a> {
    pub(crate) header: &'a [u8],
    pub(crate) sequence: &'a [u8],
    pub(crate) quality: &'a [u8],
}

pub(crate) struct FragmentRecords<'a> {
    pub(crate) r1: RawRecord<'a>,
    pub(crate) r2: Option<RawRecord<'a>>,
}
impl RawRecord<'_> {
    pub(super) fn write_fastq(self, file: &mut impl io::Write) -> io::Result<()> {
        for part in [
            self.header,
            b"\n",
            self.sequence,
            b"\n+\n",
            self.quality,
            b"\n",
        ] {
            file.write_all(part)?;
        }
        Ok(())
    }
}

impl<'a> FragmentRecords<'a> {
    pub(super) fn bases(&self) -> usize {
        self.r1.sequence.len() + self.r2.map_or(0, |r| r.sequence.len())
    }

    pub(crate) fn iter(&self) -> impl Iterator<Item = (ReadRole, RawRecord<'a>)> + '_ {
        std::iter::once((ReadRole::R1, self.r1)).chain(self.r2.map(|record| (ReadRole::R2, record)))
    }
}

fn check_paired_headers(
    pair: u64,
    bytes: &[u8],
    (left_path, r1): (&Path, &RecordLines),
    (right_path, r2): (&Path, &RecordLines),
) -> Result<(), InputError> {
    let (left, left_suffix, left_comment) = r1.identity(bytes);
    let (right, right_suffix, right_comment) = r2.identity(bytes);
    if left != right {
        return Err(InputError::Message(format!(
            "R1 and R2 read names differ at pair {pair}: {} ({}) and {} ({})",
            String::from_utf8_lossy(left),
            left_path.display(),
            String::from_utf8_lossy(right),
            right_path.display()
        )));
    }
    for (role, suffix, comment, path) in [
        (ReadRole::R1, left_suffix, left_comment, left_path),
        (ReadRole::R2, right_suffix, right_comment, right_path),
    ] {
        if let Some(declared) = suffix
            .into_iter()
            .chain(illumina_comment_role(comment))
            .find(|&declared| declared != role)
        {
            return Err(InputError::Message(format!(
                "{}, pair {pair}: header declares {declared} but expected {role}. Check mate order.", path.display())));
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
    inputs: Vec<FastqInput>,
    scratch_dir: &Path,
    pairs: u64,
    record_budget: usize,
    mut observe: impl FnMut(&FragmentRecords<'_>),
) -> Result<(FastqInput, u64, [u8; 32]), String> {
    use sha2::{Digest, Sha256};
    use std::io::{BufWriter, Write};
    let paired = inputs
        .first()
        .ok_or("at least one FASTQ is required")?
        .is_paired();
    let mut identity = Sha256::new();
    identity.update(if paired {
        b"citlali-paired-prefix\0".as_slice()
    } else {
        b"citlali-single-prefix\0"
    });
    let r1_path = scratch_dir.join("prefix1.fq");
    let r2_path = paired.then(|| scratch_dir.join("prefix2.fq"));
    let create = |p| {
        File::create(p)
            .map(BufWriter::new)
            .map_err(|e| e.to_string())
    };
    let mut r1 = create(&r1_path)?;
    let mut r2 = r2_path.as_ref().map(create).transpose()?;
    let mut actual = 0;
    for input in inputs {
        if actual == pairs {
            break;
        }
        let mut reader = SourceReader::open(input, record_budget).map_err(|e| e.to_string())?;
        while actual < pairs && reader.read_next_fragment().map_err(|e| e.to_string())? {
            let records = reader.current_records();
            observe(&records);
            for (role, raw) in records.iter() {
                identity.update([role.index() as u8]);
                for field in [raw.header, raw.sequence, raw.quality] {
                    identity.update((field.len() as u64).to_le_bytes());
                    identity.update(field);
                }
                let file = match role {
                    ReadRole::R1 => &mut r1,
                    ReadRole::R2 => r2.as_mut().expect("prefix layout matches input"),
                };
                raw.write_fastq(file).map_err(|e| e.to_string())?;
            }
            actual += 1;
        }
    }
    for w in std::iter::once(&mut r1).chain(r2.as_mut()) {
        w.flush().map_err(|e| e.to_string())?;
    }
    let prefix = match r2_path {
        Some(path) => FastqInput::paired(r1_path, path),
        None => FastqInput::single(r1_path),
    };
    Ok((prefix, actual, identity.finalize().into()))
}
