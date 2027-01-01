//! The columns of a block. Each holds one kind of value for all of its records.
//!
//! No value depends on another record, so records can be appended to a block in
//! runs. The reader checks every length against what is left of its column, and
//! checks its private capacity before allocating.
use super::{ArtifactError, Result, MAX_BLOCK};
use crate::fragment_record::{
    AlignedInterval, AlignedOp, AlignedSource, BaseAcceptance, ChemistryComparison, FragmentRecord,
    GenomicOrientation, PhysicalFragmentFacts, PhysicalResolution, RawTemplateRead,
};
use crate::input::ReadRole;
use crate::runtime::memory::Capacity;

/// The order is that of the file.
#[derive(Clone, Copy)]
enum Column {
    /// Phred+33 bytes, R1 before R2.
    Quality,
    /// Four bases in each byte, the first in the low bits. Every read starts a byte.
    Sequence,
    /// Runs of bases other than ACGT, only of the reads that have some: their
    /// number, then the distance from the previous run, the length and the base.
    SequenceExceptions,
    Names,
    /// Of the name, and of each read twice its length plus whether it has
    /// exceptions, and its bases after the template. Then the number of
    /// sources if it does not fit in the flags.
    Lengths,
    RecordFlags,
    FragmentLengths,
    /// Of the fragment and of each source.
    Mapq,
    SourceFlags,
    Contigs,
    /// Only of sources that have some: their number, then for each the distance
    /// from the end of the previous one and the length.
    SharedRanges,
    IntervalShapes,
    IntervalLengths,
    /// The read offsets that do not continue the previous interval.
    ReadStarts,
    /// The first coordinate of each source, and the signed distance of each
    /// interval that does not continue the previous one.
    ReferenceStarts,
}

pub(super) fn valid_count(lengths: &super::ColumnLengths, count: u32) -> bool {
    lengths[Column::RecordFlags as usize][1] == count
}

pub(super) const COLUMNS: usize = Column::ReferenceStarts as usize + 1;

// Record flags. The lowest three bits hold the physical resolution, and the
// highest two the number of sources, up to `MANY_SOURCES`.
const HAS_FRAGMENT_LENGTH: u8 = 1 << 3;
const EQUAL_BEST: u8 = 1 << 4;
const SEARCH_LIMITED: u8 = 1 << 5;
const SOURCES_SHIFT: u32 = 6;
const MANY_SOURCES: usize = 3;

// Source flags. Bits 1 and 2 hold the chemistry, and the highest two the acceptance.
const REVERSE: u8 = 1;
const CHEMISTRY_SHIFT: u32 = 1;
const TIED: u8 = 1 << 3;
const STATE_DEPENDENT: u8 = 1 << 4;
const HAS_SHARED_COORDINATES: u8 = 1 << 5;
const ACCEPTANCE_SHIFT: u32 = 6;

// Interval shapes. The lowest two bits hold the operation.
const HAS_READ: [u8; 2] = [1 << 2, 1 << 3];
const READ_CONTINUES: [u8; 2] = [1 << 4, 1 << 5];
const REFERENCE_CONTINUES: u8 = 1 << 6;
const LAST_OF_SOURCE: u8 = 1 << 7;

const RESOLUTIONS: [PhysicalResolution; 5] = [
    PhysicalResolution::Unresolved,
    PhysicalResolution::SingleEnd,
    PhysicalResolution::DirectOverlap,
    PhysicalResolution::AdapterSupported,
    PhysicalResolution::ReferenceSupported,
];
const OPERATIONS: [AlignedOp; 4] = [
    AlignedOp::Match { certain: true },
    AlignedOp::Match { certain: false },
    AlignedOp::Insertion,
    AlignedOp::Deletion,
];

fn index_of<T: PartialEq>(values: &[T], value: &T) -> u8 {
    let index = values.iter().position(|v| v == value);
    index.expect("every value has a code") as u8
}

const BASES: [u8; 4] = *b"ACGT";
/// Not a two-bit code.
const EXCEPTION: u8 = 4;

const CODES: [u8; 256] = {
    let mut codes = [EXCEPTION; 256];
    let mut code = 0;
    while code < 4 {
        codes[BASES[code] as usize] = code as u8;
        code += 1;
    }
    codes
};

const UNPACKED: [[u8; 4]; 256] = {
    let mut table = [[0; 4]; 256];
    let mut byte = 0;
    while byte < 256 {
        let mut i = 0;
        while i < 4 {
            table[byte][i] = BASES[(byte >> (2 * i)) & 3];
            i += 1;
        }
        byte += 1;
    }
    table
};

const VARINT_BYTES: usize = 10;

fn push_varint(column: &mut Vec<u8>, mut value: u64) {
    while value >= 0x80 {
        column.push(value as u8 | 0x80);
        value >>= 7;
    }
    column.push(value as u8);
}

/// Where the read offsets of a source, and its reference coordinates, go on
/// after an interval.
struct Prediction {
    steps: [i64; 2],
    read: [i64; 2],
    reference: Option<u64>,
}

impl Prediction {
    /// A mate is expected to be aligned from the end that comes first on the reference.
    fn new(orientation: GenomicOrientation, template_ends: [u64; 2]) -> Self {
        let reverse = ReadRole::ALL.map(|role| orientation.reverses(role));
        Self {
            steps: reverse.map(|reverse| if reverse { -1 } else { 1 }),
            read: [0, 1].map(|mate| {
                if reverse[mate] {
                    template_ends[mate] as i64 - 1
                } else {
                    0
                }
            }),
            reference: None,
        }
    }

    fn advance(&mut self, interval: &AlignedInterval) {
        for (mate, start) in interval.read_start.iter().enumerate() {
            if let Some(start) = start {
                self.read[mate] = i64::from(*start) + self.steps[mate] * i64::from(interval.length);
            }
        }
        self.reference = Some(interval.reference_end());
    }
}

#[derive(Default)]
pub(super) struct Columns([Vec<u8>; COLUMNS]);

impl Columns {
    /// Each record contributes exactly one flag byte, bounded by MAX_BLOCK.
    pub(super) fn record_count(&self) -> u32 {
        self.0[Column::RecordFlags as usize].len() as u32
    }

    /// The encoded bytes of all columns.
    pub(super) fn len(&self) -> usize {
        self.0.iter().map(Vec::len).sum()
    }

    pub(super) fn capacity(&self) -> usize {
        self.0.iter().map(Vec::capacity).sum()
    }

    pub(super) fn clear(&mut self) {
        self.0.iter_mut().for_each(Vec::clear);
    }

    #[cfg(test)]
    pub(super) fn ends(&self) -> [u32; COLUMNS] {
        // `MAX_BLOCK` bounds the sum of all lengths.
        std::array::from_fn(|i| self.0[i].len() as u32)
    }

    pub(super) fn iter(&self) -> impl Iterator<Item = &[u8]> {
        self.0.iter().map(Vec::as_slice)
    }

    /// Check the largest simultaneous allocation, including the old vector
    /// during each growth. Choose spare capacity only from the unused space.
    fn reserve(&mut self, more: [usize; COLUMNS], memory: &Capacity, other: usize) -> Result<()> {
        let mut used = other + self.capacity();
        let mut minimum = used;
        let mut peak = used;
        for (column, n) in self.0.iter().zip(more) {
            let required = column.len() + n;
            if required > column.capacity() {
                peak = peak.max(minimum + required);
                minimum += required - column.capacity();
            }
        }
        memory.check(peak).map_err(ArtifactError::Resource)?;
        if peak == used {
            return Ok(());
        }
        let mut spare = memory.limit_bytes() - peak;
        for (column, n) in self.0.iter_mut().zip(more) {
            let required = column.len() + n;
            if required > column.capacity() {
                let extra = spare.min(required / 4);
                spare -= extra;
                used -= column.capacity();
                column.try_reserve_exact(n + extra).map_err(super::err)?;
                used += column.capacity();
            }
        }
        memory.check(used).map_err(ArtifactError::Resource)
    }

    /// Only the variable-size columns need staging. The name, raw qualities
    /// and packed sequence have exact sizes before encoding.
    pub(super) fn stage(
        &mut self,
        record: &FragmentRecord<impl std::ops::Deref<Target = [u8]>>,
        memory: &Capacity,
        other: usize,
    ) -> Result<[usize; COLUMNS]> {
        self.clear();
        let reads = [Some(&record.r1), record.r2.as_ref()].map(|read| read.map(ReadEncoding::new));
        let mut bounds = encoded_bounds(record, &reads);
        let bytes = (bounds.iter()).fold(0usize, |sum, &bytes| sum.saturating_add(bytes));
        if bytes > MAX_BLOCK {
            return Err("FragmentRecord exceeds block limit".into());
        }
        let direct = [Column::Quality, Column::Sequence, Column::Names];
        let sizes = direct.map(|column| std::mem::take(&mut bounds[column as usize]));
        self.reserve(bounds, memory, other)?;

        self.push_varint(Column::Lengths, record.qname.len() as u64);
        for read in reads.into_iter().flatten() {
            self.push_read_metadata(read);
        }
        let sources = record.sources.len();
        let physical = &record.physical;
        self.column(Column::RecordFlags).push(
            index_of(&RESOLUTIONS, &physical.resolution)
                | flag(physical.fragment_length.is_some(), HAS_FRAGMENT_LENGTH)
                | flag(record.equal_best_distinct_identity, EQUAL_BEST)
                | flag(record.search_limited, SEARCH_LIMITED)
                | (sources.min(MANY_SOURCES) as u8) << SOURCES_SHIFT,
        );
        if sources >= MANY_SOURCES {
            self.push_varint(Column::Lengths, sources as u64);
        }
        if let Some(length) = physical.fragment_length {
            self.push_varint(Column::FragmentLengths, length);
        }
        self.column(Column::Mapq).push(record.mapq);
        let template_ends = ReadRole::ALL.map(|role| record.raw_template_end(role));
        for source in &record.sources {
            self.push_source(source, template_ends);
        }
        let mut lengths = std::array::from_fn(|i| self.0[i].len());
        for (column, size) in direct.into_iter().zip(sizes) {
            lengths[column as usize] = size;
        }
        Ok(lengths)
    }

    pub(super) fn append(
        &mut self,
        record: &FragmentRecord<impl std::ops::Deref<Target = [u8]>>,
        staged: &Self,
        lengths: [usize; COLUMNS],
        memory: &Capacity,
        other: usize,
    ) -> Result<()> {
        self.reserve(lengths, memory, other)?;
        for (column, source) in self.0.iter_mut().zip(&staged.0) {
            column.extend_from_slice(source);
        }
        self.column(Column::Names).extend_from_slice(&record.qname);
        for read in std::iter::once(&record.r1).chain(&record.r2) {
            self.push_bases(read);
        }
        Ok(())
    }

    fn column(&mut self, column: Column) -> &mut Vec<u8> {
        &mut self.0[column as usize]
    }

    fn push_varint(&mut self, column: Column, value: u64) {
        push_varint(self.column(column), value);
    }

    fn push_bases(&mut self, read: &RawTemplateRead<impl std::ops::Deref<Target = [u8]>>) {
        self.column(Column::Quality)
            .extend_from_slice(&read.quality);
        let packed = read.sequence.chunks(4).map(|bases| {
            (bases.iter().rev()).fold(0, |byte, &base| byte << 2 | CODES[usize::from(base)] & 3)
        });
        self.column(Column::Sequence).extend(packed);
    }

    fn push_read_metadata(
        &mut self,
        encoding: ReadEncoding<'_, impl std::ops::Deref<Target = [u8]>>,
    ) {
        let read = encoding.read;
        let length = read.sequence.len() as u64;
        let exceptions = encoding.exception_runs != 0;
        self.push_varint(Column::Lengths, length << 1 | u64::from(exceptions));
        self.push_varint(Column::Lengths, length - read.template_end);
        if exceptions {
            let column = self.column(Column::SequenceExceptions);
            push_varint(column, encoding.exception_runs as u64);
            let mut gap = 0;
            for run in read.sequence.chunk_by(|a, b| a == b) {
                if CODES[usize::from(run[0])] == EXCEPTION {
                    push_varint(column, gap);
                    push_varint(column, run.len() as u64);
                    column.push(run[0]);
                    gap = 0;
                } else {
                    gap += run.len() as u64;
                }
            }
        }
    }

    fn push_source(&mut self, source: &AlignedSource, template_ends: [u64; 2]) {
        let acceptance = match source.acceptance {
            None => 0,
            Some(BaseAcceptance::Unrivaled) => 1,
            Some(BaseAcceptance::Shared(_)) => 2,
        };
        self.column(Column::SourceFlags).push(
            flag(source.orientation == GenomicOrientation::Reverse, REVERSE)
                | source.chemistry.code() << CHEMISTRY_SHIFT
                | flag(source.tied, TIED)
                | flag(source.state_dependent, STATE_DEPENDENT)
                | flag(source.has_shared_coordinates, HAS_SHARED_COORDINATES)
                | acceptance << ACCEPTANCE_SHIFT,
        );
        self.column(Column::Mapq).push(source.mapq);
        self.push_varint(Column::Contigs, source.contig_id);
        if let Some(BaseAcceptance::Shared(ranges)) = &source.acceptance {
            let column = self.column(Column::SharedRanges);
            push_varint(column, ranges.len() as u64);
            let mut previous = 0;
            for range in ranges {
                push_varint(column, zigzag(range.start.wrapping_sub(previous)));
                push_varint(column, range.end - range.start);
                previous = range.end;
            }
        }
        let mut expected = Prediction::new(source.orientation, template_ends);
        for (index, interval) in source.intervals.iter().enumerate() {
            let mut shape = index_of(&OPERATIONS, &interval.op)
                | flag(index + 1 == source.intervals.len(), LAST_OF_SOURCE);
            for (mate, start) in interval.read_start.iter().enumerate() {
                let Some(start) = *start else {
                    continue;
                };
                shape |= HAS_READ[mate];
                if i64::from(start) == expected.read[mate] {
                    shape |= READ_CONTINUES[mate];
                } else {
                    self.push_varint(Column::ReadStarts, start.into());
                }
            }
            match expected.reference {
                Some(expected) if expected == interval.reference_start => {
                    shape |= REFERENCE_CONTINUES;
                }
                Some(expected) => {
                    let distance = zigzag(interval.reference_start.wrapping_sub(expected));
                    self.push_varint(Column::ReferenceStarts, distance);
                }
                None => self.push_varint(Column::ReferenceStarts, interval.reference_start),
            }
            self.column(Column::IntervalShapes).push(shape);
            self.push_varint(Column::IntervalLengths, interval.length.into());
            expected.advance(interval);
        }
    }
}

fn flag(set: bool, bit: u8) -> u8 {
    if set {
        bit
    } else {
        0
    }
}

/// Small distances in both directions become small numbers.
fn zigzag(distance: u64) -> u64 {
    let distance = distance as i64;
    (distance << 1 ^ distance >> 63) as u64
}

fn unzigzag(value: u64) -> u64 {
    value >> 1 ^ (value & 1).wrapping_neg()
}

/// Count run starts once for both the reservation and the v9 run-count prefix.
/// Adjacent exceptional bases with different byte values start separate runs.
struct ReadEncoding<'a, B> {
    read: &'a RawTemplateRead<B>,
    exception_runs: usize,
}

impl<'a, B: std::ops::Deref<Target = [u8]>> ReadEncoding<'a, B> {
    fn new(read: &'a RawTemplateRead<B>) -> Self {
        let mut previous = b'A';
        let mut exception_runs = 0;
        for &base in read.sequence.iter() {
            exception_runs +=
                usize::from((base != previous) & (CODES[usize::from(base)] == EXCEPTION));
            previous = base;
        }
        Self {
            read,
            exception_runs,
        }
    }
}

/// How many bytes a record can add to each column at most.
fn encoded_bounds<B: std::ops::Deref<Target = [u8]>>(
    record: &FragmentRecord<B>,
    reads: &[Option<ReadEncoding<'_, B>>; 2],
) -> [usize; COLUMNS] {
    let reads = || reads.iter().flatten();
    let sources = record.sources.len();
    let intervals: usize = record.sources.iter().map(|s| s.intervals.len()).sum();
    let mut bounds = [0; COLUMNS];
    let mut set = |column: Column, bytes| bounds[column as usize] = bytes;
    set(
        Column::Quality,
        reads().map(|r| r.read.sequence.len()).sum(),
    );
    set(
        Column::Sequence,
        reads().map(|r| r.read.sequence.len().div_ceil(4)).sum(),
    );
    let exceptional = reads().filter(|r| r.exception_runs != 0);
    set(
        Column::SequenceExceptions,
        exceptional
            // Each run uses two varints and a base. Alternatively, charge
            // three bytes per base, including the gaps between runs.
            .map(|r| {
                VARINT_BYTES
                    + (3 * r.read.sequence.len()).min((2 * VARINT_BYTES + 1) * r.exception_runs)
            })
            .sum(),
    );
    set(Column::Names, record.qname.len());
    set(Column::Lengths, 6 * VARINT_BYTES);
    set(Column::RecordFlags, 1);
    set(Column::FragmentLengths, VARINT_BYTES);
    set(Column::Mapq, 1 + sources);
    set(Column::SourceFlags, sources);
    set(Column::Contigs, sources * VARINT_BYTES);
    let shared = (record.sources.iter()).map(|source| match &source.acceptance {
        Some(BaseAcceptance::Shared(ranges)) => (1 + 2 * ranges.len()) * VARINT_BYTES,
        _ => 0,
    });
    set(Column::SharedRanges, shared.sum());
    set(Column::IntervalShapes, intervals);
    set(Column::IntervalLengths, intervals * VARINT_BYTES);
    set(Column::ReadStarts, 2 * intervals * VARINT_BYTES);
    set(Column::ReferenceStarts, intervals * VARINT_BYTES);
    bounds
}

/// What is left of each column of a decoded block.
pub(super) struct ColumnReader {
    bytes: Vec<u8>,
    left: [std::ops::Range<usize>; COLUMNS],
}

impl ColumnReader {
    /// The columns follow each other in `bytes`, with these lengths.
    pub(super) fn new(bytes: Vec<u8>, lengths: [usize; COLUMNS]) -> Result<Self> {
        let mut start = 0;
        let left = lengths.map(|length| {
            let column = start..start + length;
            start = column.end;
            column
        });
        let columns = Self { bytes, left };
        let quality = columns.left[Column::Quality as usize].clone();
        if !crate::fragment_record::validate::quality_in_range(&columns.bytes[quality]) {
            return Err("QUAL byte outside Phred+33 range".into());
        }
        Ok(columns)
    }

    pub(super) fn is_empty(&self) -> bool {
        self.left.iter().all(std::ops::Range::is_empty)
    }

    fn remaining(&self, column: Column) -> usize {
        self.left[column as usize].len()
    }

    fn take(&mut self, column: Column, length: usize) -> Result<&[u8]> {
        let left = &mut self.left[column as usize];
        if length > left.len() {
            return Err("truncated artifact column".into());
        }
        let start = left.start;
        left.start += length;
        Ok(&self.bytes[start..start + length])
    }

    fn byte(&mut self, column: Column) -> Result<u8> {
        self.take(column, 1).map(|bytes| bytes[0])
    }

    fn varint(&mut self, column: Column) -> Result<u64> {
        let mut value = 0;
        for shift in (0..64).step_by(7) {
            let byte = self.byte(column)?;
            let bits = u64::from(byte & 0x7f);
            if bits << shift >> shift != bits {
                break;
            }
            value |= bits << shift;
            if byte < 0x80 {
                return Ok(value);
            }
        }
        Err("artifact number is too large".into())
    }

    /// A number of items that take at least `bytes` each in another column.
    fn count(&mut self, column: Column, items: Column, bytes: usize) -> Result<usize> {
        let count = self.varint(column)?;
        let limit = self.remaining(items) / bytes;
        (usize::try_from(count).ok())
            .filter(|&count| count <= limit)
            .ok_or_else(|| "artifact count exceeds its column".into())
    }

    /// Check the record alongside the decoded block before each allocation.
    pub(super) fn next(
        &mut self,
        ordinal: u64,
        paired: bool,
        memory: &Capacity,
        retained: usize,
    ) -> Result<FragmentRecord> {
        let name = self.count(Column::Lengths, Column::Names, 1)?;
        let mut reads = [ReadLengths::default(); 2];
        let mut unread = self.remaining(Column::Quality);
        for read in &mut reads[..1 + usize::from(paired)] {
            let length = self.varint(Column::Lengths)?;
            let suffix = self.varint(Column::Lengths)?;
            read.exceptions = length & 1 != 0;
            read.length = (usize::try_from(length >> 1).ok())
                .filter(|&length| length <= unread)
                .ok_or("artifact read exceeds its column")?;
            unread -= read.length;
            read.template_end = (read.length as u64)
                .checked_sub(suffix)
                .ok_or("template suffix exceeds the read")?;
        }
        let flags = self.byte(Column::RecordFlags)?;
        let resolution = *RESOLUTIONS
            .get(usize::from(flags & 7))
            .ok_or("unknown physical resolution")?;
        let sources = match usize::from(flags >> SOURCES_SHIFT) {
            MANY_SOURCES => self.count(Column::Lengths, Column::SourceFlags, 1)?,
            sources => sources,
        };
        // A variable source count is bounded by SourceFlags above. Before
        // allocating a large source vector, also require its interval ends.
        if sources >= MANY_SOURCES {
            let shapes = self.left[Column::IntervalShapes as usize].clone();
            if self.bytes[shapes]
                .iter()
                .filter(|&&shape| shape & LAST_OF_SOURCE != 0)
                .nth(sources - 1)
                .is_none()
            {
                return Err("truncated artifact intervals".into());
            }
        }
        let mut owned = retained
            .saturating_add(self.bytes.capacity())
            .saturating_add(name + 2 * (reads[0].length + reads[1].length))
            .saturating_add(sources.saturating_mul(size_of::<AlignedSource>()));
        memory.check(owned).map_err(ArtifactError::Resource)?;

        let qname = self.take(Column::Names, name)?.to_vec();
        let r1 = self.read(reads[0])?;
        let r2 = paired.then(|| self.read(reads[1])).transpose()?;
        let fragment_length = if flags & HAS_FRAGMENT_LENGTH != 0 {
            Some(self.varint(Column::FragmentLengths)?)
        } else {
            None
        };
        let mut record = FragmentRecord {
            ordinal,
            qname,
            r1,
            r2,
            physical: PhysicalFragmentFacts {
                resolution,
                fragment_length,
            },
            equal_best_distinct_identity: flags & EQUAL_BEST != 0,
            search_limited: flags & SEARCH_LIMITED != 0,
            mapq: self.byte(Column::Mapq)?,
            sources: Vec::with_capacity(sources),
        };
        let template_ends = reads.map(|read| read.template_end);
        for _ in 0..sources {
            let source = self.source(template_ends, memory, &mut owned)?;
            record.sources.push(source);
        }
        Ok(record)
    }

    fn read(&mut self, lengths: ReadLengths) -> Result<RawTemplateRead> {
        let quality = self.take(Column::Quality, lengths.length)?.to_vec();
        let packed = self.take(Column::Sequence, lengths.length.div_ceil(4))?;
        let mut sequence = Vec::with_capacity(lengths.length);
        let (whole, rest) = packed.split_at(lengths.length / 4);
        for &byte in whole {
            sequence.extend_from_slice(&UNPACKED[usize::from(byte)]);
        }
        if let [byte] = rest {
            sequence.extend(&UNPACKED[usize::from(*byte)][..lengths.length % 4]);
        }
        if lengths.exceptions {
            let mut unread = &mut sequence[..];
            for _ in 0..self.varint(Column::SequenceExceptions)? {
                let gap = self.varint(Column::SequenceExceptions)?;
                let run = self.varint(Column::SequenceExceptions)?;
                let base = self.byte(Column::SequenceExceptions)?;
                if !crate::input::is_iupac_dna(base) {
                    return Err("SEQ byte is not a valid IUPAC DNA base".into());
                }
                let length = unread.len() as u64;
                if run == 0 || gap > length || run > length - gap {
                    return Err("artifact base exceptions exceed the read".into());
                }
                let (run, rest) = unread[gap as usize..].split_at_mut(run as usize);
                run.fill(base);
                unread = rest;
            }
        }
        Ok(RawTemplateRead {
            sequence,
            quality,
            template_end: lengths.template_end,
        })
    }

    fn source(
        &mut self,
        template_ends: [u64; 2],
        memory: &Capacity,
        owned: &mut usize,
    ) -> Result<AlignedSource> {
        let flags = self.byte(Column::SourceFlags)?;
        let chemistry = [
            ChemistryComparison::Dna,
            ChemistryComparison::C2T,
            ChemistryComparison::G2A,
        ]
        .into_iter()
        .find(|value| value.code() == (flags >> CHEMISTRY_SHIFT & 3))
        .ok_or("unknown chemistry")?;
        let orientation = if flags & REVERSE != 0 {
            GenomicOrientation::Reverse
        } else {
            GenomicOrientation::Forward
        };
        let mapq = self.byte(Column::Mapq)?;
        let contig_id = self.varint(Column::Contigs)?;
        let acceptance = match flags >> ACCEPTANCE_SHIFT {
            0 => None,
            1 => Some(BaseAcceptance::Unrivaled),
            2 => {
                let count = self.count(Column::SharedRanges, Column::SharedRanges, 2)?;
                *owned =
                    owned.saturating_add(count.saturating_mul(size_of::<std::ops::Range<u64>>()));
                memory.check(*owned).map_err(ArtifactError::Resource)?;
                let mut ranges = Vec::with_capacity(count);
                let mut previous = 0_u64;
                for _ in 0..count {
                    let distance = unzigzag(self.varint(Column::SharedRanges)?);
                    let start = previous.wrapping_add(distance);
                    previous = start
                        .checked_add(self.varint(Column::SharedRanges)?)
                        .ok_or("shared reference range overflow")?;
                    ranges.push(start..previous);
                }
                Some(BaseAcceptance::Shared(ranges))
            }
            _ => return Err("unknown base acceptance".into()),
        };
        let left = self.left[Column::IntervalShapes as usize].clone();
        // Each shape also needs at least one byte for its length.
        let count = 1 + self.bytes[left]
            .iter()
            .take(self.remaining(Column::IntervalLengths))
            .position(|shape| shape & LAST_OF_SOURCE != 0)
            .ok_or("truncated artifact intervals")?;
        *owned = owned.saturating_add(count.saturating_mul(size_of::<AlignedInterval>()));
        memory.check(*owned).map_err(ArtifactError::Resource)?;
        let mut intervals = Vec::with_capacity(count);
        let mut expected = Prediction::new(orientation, template_ends);
        for _ in 0..count {
            let interval = self.interval(&expected)?;
            expected.advance(&interval);
            intervals.push(interval);
        }
        Ok(AlignedSource {
            contig_id,
            orientation,
            chemistry,
            mapq,
            tied: flags & TIED != 0,
            state_dependent: flags & STATE_DEPENDENT != 0,
            has_shared_coordinates: flags & HAS_SHARED_COORDINATES != 0,
            acceptance,
            intervals,
        })
    }

    fn interval(&mut self, expected: &Prediction) -> Result<AlignedInterval> {
        let shape = self.byte(Column::IntervalShapes)?;
        let length = u32::try_from(self.varint(Column::IntervalLengths)?);
        let mut read_start = [None; 2];
        for (mate, start) in read_start.iter_mut().enumerate() {
            if shape & HAS_READ[mate] == 0 {
                continue;
            }
            let offset = if shape & READ_CONTINUES[mate] != 0 {
                u32::try_from(expected.read[mate])
            } else {
                u32::try_from(self.varint(Column::ReadStarts)?)
            };
            *start = Some(offset.map_err(|_| "artifact read offset is too large")?);
        }
        let reference_start = match expected.reference {
            Some(expected) if shape & REFERENCE_CONTINUES != 0 => expected,
            Some(expected) => {
                expected.wrapping_add(unzigzag(self.varint(Column::ReferenceStarts)?))
            }
            None => self.varint(Column::ReferenceStarts)?,
        };
        let interval = AlignedInterval {
            op: OPERATIONS[usize::from(shape & 3)],
            length: length.map_err(|_| "artifact interval is too long")?,
            read_start,
            reference_start,
        };
        // The next interval starts from the end of this one.
        if reference_start
            .checked_add(u64::from(interval.length))
            .is_none()
        {
            return Err("artifact reference coordinate overflow".into());
        }
        Ok(interval)
    }
}

#[derive(Clone, Copy, Default)]
struct ReadLengths {
    length: usize,
    template_end: u64,
    exceptions: bool,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn missing_interval_ends_are_rejected_before_source_allocation() {
        let mut columns = Columns::default();
        // Empty read, then a variable count of 16,384 sources. The flags
        // alone fit the budget, the corresponding source vector does not.
        columns
            .column(Column::Lengths)
            .extend([1, 0, 0, 0x80, 0x80, 1]);
        columns.column(Column::Names).push(b'q');
        columns.column(Column::RecordFlags).push(0xc0);
        columns.column(Column::SourceFlags).resize(16_384, 0);
        columns.column(Column::IntervalShapes).resize(16_384, 0);
        columns.column(Column::IntervalLengths).resize(16_384, 1);
        let bytes = columns.iter().collect::<Vec<_>>().concat();
        let mut reader = ColumnReader::new(bytes, columns.ends().map(|n| n as usize)).unwrap();
        let memory = Capacity::new(64 << 10).unwrap();
        assert!(matches!(
            reader.next(0, false, &memory, 0),
            Err(ArtifactError::Invalid(message)) if message == "truncated artifact intervals"
        ));
    }

    #[test]
    fn exception_runs_preserve_the_v9_columns() {
        let mut columns = Columns::default();
        for sequence in [b"ACGT".as_slice(), b"NNACnnRGTN", b"NA"] {
            let read = RawTemplateRead {
                sequence: sequence.to_vec(),
                quality: vec![b'I'; sequence.len()],
                template_end: sequence.len() as u64,
            };
            columns.push_read_metadata(ReadEncoding::new(&read));
            columns.push_bases(&read);
        }
        assert_eq!(columns.column(Column::Lengths), &[8, 0, 21, 0, 5, 0]);
        assert_eq!(columns.column(Column::Sequence), &[0xe4, 0x40, 0x80, 3, 0]);
        assert_eq!(
            columns.column(Column::SequenceExceptions),
            &[4, 0, 2, b'N', 2, 2, b'n', 0, 1, b'R', 2, 1, b'N', 1, 0, 1, b'N']
        );
    }

    #[test]
    fn numbers_round_trip_and_reject_overflow() {
        for value in [
            0,
            1,
            127,
            128,
            300,
            u64::from(u32::MAX),
            u64::MAX - 1,
            u64::MAX,
        ] {
            let mut bytes = Vec::new();
            push_varint(&mut bytes, value);
            assert!(bytes.len() <= VARINT_BYTES);
            assert_eq!(unzigzag(zigzag(value)), value);
            let read = |bytes: &[u8]| {
                let mut lengths = [0; COLUMNS];
                lengths[Column::Lengths as usize] = bytes.len();
                let mut columns = ColumnReader::new(bytes.to_vec(), lengths).unwrap();
                let value = columns.varint(Column::Lengths);
                value.map(|value| (value, columns.is_empty()))
            };
            assert_eq!(read(&bytes).unwrap(), (value, true));
            assert!(read(&bytes[..bytes.len() - 1]).is_err());
        }
        let mut lengths = [0; COLUMNS];
        lengths[Column::Lengths as usize] = VARINT_BYTES;
        // One bit more than 64.
        let bytes = [[0xff; VARINT_BYTES - 1].as_slice(), &[2]].concat();
        let mut columns = ColumnReader::new(bytes, lengths).unwrap();
        assert!(columns.varint(Column::Lengths).is_err());
    }
}
