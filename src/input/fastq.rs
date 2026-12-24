//! Read complete FASTQ fragments, preserving headers and mate order.
use super::{FastqInput, InputError, ReadRole};
use crate::runtime::parser_io::buffer_sequence;
use std::fs::File;
use std::io::{self, BufRead, Read};
use std::path::{Path, PathBuf};

pub(super) struct SourceReader {
    first: FastqReader,
    second: Option<FastqReader>,
    paired: bool,
    pairs_read: u64,
    scratch: Vec<u8>,
    r1: RecordLines,
    r2: Option<RecordLines>,
    limit: FragmentLimit,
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
        if right
            .as_ref()
            .is_some_and(|r| r.as_os_str() == left.as_os_str())
        {
            let message = if left.as_os_str() == "-" {
                "R1 and R2 cannot both read from standard input (-).".to_owned()
            } else {
                format!("R1 and R2 use the same FASTQ file: {}", left.display())
            };
            return Err(InputError::Message(message));
        }

        // A FIFO producer may open both outputs before writing either signature.
        let open = |p: &Path, role| -> Result<Box<dyn Read>, InputError> {
            if p.as_os_str() == "-" {
                Ok(Box::new(io::stdin()))
            } else {
                File::open(p)
                    .map(|f| Box::new(f) as Box<dyn Read>)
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
            limit: FragmentLimit {
                bytes: ceiling.min(budget),
                memory_bound: budget < ceiling,
            },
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
                    check_paired_headers(
                        pair,
                        (left, r1.record(&self.scratch).header),
                        (right, r2.record(&self.scratch).header),
                    )?;
                    self.r2 = Some(r2);
                }
                (None, None) => return Ok(false),
                _ if self.second.is_none() => {
                    return Err(InputError::Message(format!(
                        "{}, pair {pair}: missing R2 in interleaved FASTQ",
                        left.display()
                    )))
                }
                _ => {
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
        }
        let Some(r1) = first else { return Ok(false) };
        self.r1 = r1;
        self.pairs_read += 1;
        Ok(true)
    }

    pub(super) fn current_records(&self) -> FragmentRecords<'_> {
        FragmentRecords {
            r1: self.r1.record(&self.scratch),
            r2: self.r2.map(|r| r.record(&self.scratch)),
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
#[derive(Clone, Copy, Default)]
struct RecordLines([usize; 5]);

impl RecordLines {
    fn line<'a>(&self, bytes: &'a [u8], i: usize) -> &'a [u8] {
        let s = &bytes[self.0[i]..self.0[i + 1]];
        s.strip_suffix(b"\r\n")
            .or_else(|| s.strip_suffix(b"\n"))
            .unwrap_or(s)
    }

    fn record<'a>(&self, bytes: &'a [u8]) -> RawRecord<'a> {
        RawRecord {
            header: self.line(bytes, 0),
            sequence: self.line(bytes, 1),
            quality: self.line(bytes, 3),
        }
    }
}

#[derive(Clone, Copy)]
struct FragmentLimit {
    bytes: usize,
    memory_bound: bool,
}

struct FastqReader {
    path: PathBuf,
    reader: Box<dyn BufRead>,
    records_read: u64,
}

impl FastqReader {
    fn new(path: PathBuf, input: Box<dyn Read>, role: ReadRole) -> Result<Self, InputError> {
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
        limit: FragmentLimit,
    ) -> Result<Option<RecordLines>, InputError> {
        let record = self.records_read + 1;
        let invalid = |message: String| InputError::InvalidFastq {
            path: self.path.clone(),
            record,
            message,
        };
        let mut lines = RecordLines::default();
        lines.0[0] = bytes.len();
        for i in 0..4 {
            let n = self
                .reader
                .by_ref()
                .take((limit.bytes - bytes.len()) as u64)
                .read_until(b'\n', bytes)
                .map_err(|e| invalid(e.to_string()))?;
            // At an exact boundary distinguish a complete line or EOF from a
            // line that continues. Do not grow the scratch just to read a sentinel.
            if bytes.len() == limit.bytes
                && (n == 0 || bytes.last() != Some(&b'\n'))
                && !self
                    .reader
                    .fill_buf()
                    .map_err(|e| invalid(e.to_string()))?
                    .is_empty()
            {
                let advice = if limit.memory_bound {
                    "increase --mem"
                } else {
                    "check for missing line breaks; --mem cannot raise this format-reader limit"
                };
                return Err(invalid(format!(
                    "fragment exceeds the {}-byte FASTQ limit; {advice}",
                    limit.bytes
                )));
            }
            if n == 0 {
                return if i == 0 {
                    Ok(None)
                } else {
                    Err(invalid("truncated four-line FASTQ record".into()))
                };
            }
            lines.0[i + 1] = bytes.len();
            // Validate each structural line before waiting for more pipe data.
            if i == 0 {
                let header = lines.line(bytes, i);
                if !header.starts_with(b"@") {
                    return Err(invalid("header must start with '@'".into()));
                }
                let (name, _, _) = read_identity(header);
                if name.is_empty() || name.len() > 254 || name.contains(&0) {
                    return Err(invalid(
                        "read name must be 1..=254 bytes without NUL".into(),
                    ));
                }
            } else if i == 2 && !lines.line(bytes, i).starts_with(b"+") {
                return Err(invalid("third FASTQ line must start with '+'".into()));
            }
        }
        let raw = lines.record(bytes);
        if raw.sequence.is_empty() {
            return Err(invalid("sequence is empty".into()));
        }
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
    pair: u64,
    (left_path, left_header): (&Path, &[u8]),
    (right_path, right_header): (&Path, &[u8]),
) -> Result<(), InputError> {
    let (left, left_suffix, left_comment) = read_identity(left_header);
    let (right, right_suffix, right_comment) = read_identity(right_header);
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
    source: FastqInput,
    scratch_dir: &Path,
    pairs: u64,
    record_budget: usize,
) -> Result<(FastqInput, u64, [u8; 32]), String> {
    use sha2::{Digest, Sha256};
    use std::io::{BufWriter, Write};
    let mut identity = Sha256::new();
    identity.update(if source.is_paired() {
        b"citlali-paired-prefix\0".as_slice()
    } else {
        b"citlali-single-prefix\0"
    });
    let r1_path = scratch_dir.join("prefix1.fq");
    let r2_path = source.is_paired().then(|| scratch_dir.join("prefix2.fq"));
    let mut reader = SourceReader::open(source, record_budget).map_err(|e| e.to_string())?;
    let create = |p| {
        File::create(p)
            .map(BufWriter::new)
            .map_err(|e| e.to_string())
    };
    let mut r1 = create(&r1_path)?;
    let mut r2 = r2_path.as_ref().map(create).transpose()?;
    let mut actual = 0;
    while actual < pairs && reader.read_next_fragment().map_err(|e| e.to_string())? {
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
        Some(path) => FastqInput::paired(r1_path, path),
        None => FastqInput::single(r1_path),
    };
    Ok((prefix, actual, identity.finalize().into()))
}
