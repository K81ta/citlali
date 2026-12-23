//! Cytosine reports in the layout of Bismark's `coverage2cytosine`.

use std::path::Path;

use super::coverage::{io_error, TableStats, TableWriter};
use super::{MethylationSiteKey, SiteAggregationError};
use crate::methylation::CytosineContext;
use crate::reference::CanonicalReference;
use crate::runtime::memory::MemoryBudget;

const WINDOW: u64 = 1 << 16;
/// Bases needed on either side of a cytosine to read its trinucleotide.
const FLANK: u64 = 2;

/// Reference bases around a position that moves forward through each contig.
struct Trinucleotides<'a> {
    reference: &'a CanonicalReference,
    contig: Option<u64>,
    contig_length: u64,
    bases: Vec<u8>,
    start: u64,
}

impl<'a> Trinucleotides<'a> {
    fn new(reference: &'a CanonicalReference) -> Self {
        Self {
            reference,
            contig: None,
            contig_length: 0,
            bases: Vec::new(),
            start: 0,
        }
    }

    /// The strand and trinucleotide of the cytosine at `position`. Like
    /// Bismark, leave out a trinucleotide that crosses a contig end, and a
    /// reverse-strand cytosine at the last base of a contig.
    fn at(&mut self, contig: u64, position: u64) -> Result<Option<(char, [u8; 3])>, String> {
        let end = self.start + self.bases.len() as u64;
        if self.contig != Some(contig)
            || position < self.start + if self.start == 0 { 0 } else { FLANK }
            || (position + FLANK >= end && end < self.contig_length)
        {
            self.load(contig, position)?;
        }
        let i = (position - self.start) as usize;
        Ok(match self.bases[i] {
            b'C' => self
                .bases
                .get(i..i + 3)
                .map(|bases| ('+', [bases[0], bases[1], bases[2]])),
            b'G' if i >= 2 && i + 1 < self.bases.len() => Some((
                '-',
                [
                    b'C',
                    complement(self.bases[i - 1]),
                    complement(self.bases[i - 2]),
                ],
            )),
            _ => None,
        })
    }

    fn load(&mut self, contig: u64, position: u64) -> Result<(), String> {
        self.contig_length = self
            .reference
            .contig_by_internal_id(contig)
            .map_err(|error| error.to_string())?
            .base_length;
        self.start = position.saturating_sub(FLANK);
        let end = position.saturating_add(WINDOW).min(self.contig_length);
        self.bases = self
            .reference
            .sequence_by_internal_id(contig, self.start, end.saturating_sub(self.start))
            .map_err(|error| error.to_string())?;
        self.contig = Some(contig);
        Ok(())
    }
}

fn write_row(
    output: &mut TableWriter,
    contig: &str,
    position: u64,
    [methylated, unmethylated]: [u64; 2],
    context: &str,
    (strand, trinucleotide): (char, [u8; 3]),
) -> Result<(), String> {
    let trinucleotide = std::str::from_utf8(&trinucleotide).expect("ASCII bases");
    output.write_row(format_args!(
        "{contig}\t{}\t{strand}\t{methylated}\t{unmethylated}\t{context}\t{trinucleotide}",
        position + 1
    ))
}

/// Lists every covered cytosine in the CG, CHG and CHH contexts.
pub(super) struct CxReportWriter<'a> {
    output: TableWriter,
    bases: Trinucleotides<'a>,
}

impl<'a> CxReportWriter<'a> {
    pub(super) fn create(
        path: &Path,
        reference: &'a CanonicalReference,
        compression_level: u32,
        thread_budget: usize,
        memory: &MemoryBudget,
        headroom_bytes: usize,
    ) -> Result<Self, SiteAggregationError> {
        Ok(Self {
            output: TableWriter::create(
                path,
                compression_level,
                thread_budget,
                memory,
                headroom_bytes,
            )?,
            bases: Trinucleotides::new(reference),
        })
    }

    pub(super) fn write_site(
        &mut self,
        key: MethylationSiteKey,
        methylated: u64,
        unmethylated: u64,
    ) -> Result<(), String> {
        let context = match key.context {
            CytosineContext::Cg => "CG",
            CytosineContext::Chg => "CHG",
            CytosineContext::Chh => "CHH",
            CytosineContext::Unresolved => return Ok(()),
        };
        if methylated + unmethylated == 0 {
            return Ok(());
        }
        let Some(cytosine) = self.bases.at(key.contig_id, key.reference_coordinate)? else {
            return Ok(());
        };
        let contig = self
            .bases
            .reference
            .contig_by_internal_id(key.contig_id)
            .map_err(|error| error.to_string())?;
        write_row(
            &mut self.output,
            &contig.name,
            key.reference_coordinate,
            [methylated, unmethylated],
            context,
            cytosine,
        )
    }

    pub(super) fn finish(self) -> Result<TableStats, SiteAggregationError> {
        self.output.finish()
    }
}

/// Lists both cytosines of every reference CpG in genome order. Called sites
/// arrive in the same order, and the gaps between them get zero counts.
pub(super) struct CpgReportWriter<'a> {
    output: TableWriter,
    bases: Trinucleotides<'a>,
    contig: u64,
    position: u64,
}

impl<'a> CpgReportWriter<'a> {
    pub(super) fn create(
        path: &Path,
        reference: &'a CanonicalReference,
        compression_level: u32,
        thread_budget: usize,
        memory: &MemoryBudget,
        headroom_bytes: usize,
    ) -> Result<Self, SiteAggregationError> {
        Ok(Self {
            output: TableWriter::create(
                path,
                compression_level,
                thread_budget,
                memory,
                headroom_bytes,
            )?,
            bases: Trinucleotides::new(reference),
            contig: 0,
            position: 0,
        })
    }

    pub(super) fn write_site(
        &mut self,
        key: MethylationSiteKey,
        methylated: u64,
        unmethylated: u64,
    ) -> Result<(), String> {
        if (key.contig_id, key.reference_coordinate) < (self.contig, self.position) {
            return Err("CpG report sites are out of genome order".to_owned());
        }
        while self.contig < key.contig_id {
            self.finish_contig()?;
        }
        while self.position < key.reference_coordinate {
            self.write_position([0, 0])?;
        }
        self.write_position([methylated, unmethylated])
    }

    pub(super) fn finish(mut self) -> Result<TableStats, SiteAggregationError> {
        while self.contig < self.bases.reference.contigs().len() as u64 {
            self.finish_contig().map_err(|error| {
                io_error("write", self.output.path(), std::io::Error::other(error))
            })?;
        }
        self.output.finish()
    }

    fn finish_contig(&mut self) -> Result<(), String> {
        let length = self
            .bases
            .reference
            .contig_by_internal_id(self.contig)
            .map_err(|error| error.to_string())?
            .base_length;
        while self.position < length {
            self.write_position([0, 0])?;
        }
        self.contig += 1;
        self.position = 0;
        Ok(())
    }

    /// Write the current position if it is a CpG cytosine, then move past it.
    fn write_position(&mut self, counts: [u64; 2]) -> Result<(), String> {
        let position = self.position;
        if position.is_multiple_of(4096) {
            crate::runtime::cancel::check()?;
        }
        self.position += 1;
        let Some(cytosine) = self.bases.at(self.contig, position)? else {
            return Ok(());
        };
        if cytosine.1[1] != b'G' {
            return Ok(());
        }
        let contig = self
            .bases
            .reference
            .contig_by_internal_id(self.contig)
            .map_err(|error| error.to_string())?;
        write_row(
            &mut self.output,
            &contig.name,
            position,
            counts,
            "CG",
            cytosine,
        )
    }
}

fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        other => other,
    }
}
