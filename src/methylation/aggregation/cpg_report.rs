//! Genome-wide CpG report in Bismark's cytosine report layout.

use std::path::Path;

use flate2::Compression;

use super::coverage::{io_error, TableWriter};
use super::{MethylationSiteKey, SiteAggregationError};
use crate::reference::CanonicalReference;

const WINDOW: u64 = 1 << 16;
/// Bases needed on either side of a cytosine to read its trinucleotide.
const FLANK: u64 = 2;

/// Lists both cytosines of every reference CpG in genome order. Called sites
/// arrive in the same order, and the gaps between them get zero counts.
pub(super) struct CpgReportWriter<'a> {
    output: TableWriter,
    reference: &'a CanonicalReference,
    contig: u64,
    position: u64,
    bases: Vec<u8>,
    bases_start: u64,
}

impl<'a> CpgReportWriter<'a> {
    pub(super) fn create(
        path: &Path,
        reference: &'a CanonicalReference,
        compression: Compression,
    ) -> Result<Self, SiteAggregationError> {
        Ok(Self {
            output: TableWriter::create(path, compression)?,
            reference,
            contig: 0,
            position: 0,
            bases: Vec::new(),
            bases_start: 0,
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
            self.write_position(0, 0)?;
        }
        self.write_position(methylated, unmethylated)
    }

    pub(super) fn finish(mut self) -> Result<super::coverage::TableStats, SiteAggregationError> {
        while self.contig < self.reference.contigs().len() as u64 {
            self.finish_contig().map_err(|error| {
                io_error("write", self.output.path(), std::io::Error::other(error))
            })?;
        }
        self.output.finish()
    }

    fn finish_contig(&mut self) -> Result<(), String> {
        let length = self.contig_length()?;
        while self.position < length {
            self.write_position(0, 0)?;
        }
        self.contig += 1;
        self.position = 0;
        self.bases.clear();
        Ok(())
    }

    fn contig_length(&self) -> Result<u64, String> {
        self.reference
            .contig_by_internal_id(self.contig)
            .map(|contig| contig.base_length)
            .map_err(|error| error.to_string())
    }

    /// Write the current position if it is a CpG cytosine, then move past it.
    /// Like Bismark, omit one whose trinucleotide crosses a contig end, and
    /// both cytosines of a CpG that ends the contig.
    fn write_position(&mut self, methylated: u64, unmethylated: u64) -> Result<(), String> {
        let position = self.position;
        self.position += 1;
        if self.bases.is_empty() || position + FLANK >= self.bases_start + self.bases.len() as u64 {
            self.load(position)?;
        }
        let i = (position - self.bases_start) as usize;
        let (strand, trinucleotide) = match self.bases[i] {
            b'C' => match self.bases.get(i..i + 3) {
                Some(&[_, b'G', third]) => ('+', [b'C', b'G', third]),
                _ => return Ok(()),
            },
            b'G' if i >= 2 && self.bases[i - 1] == b'C' && i + 1 < self.bases.len() => {
                ('-', [b'C', b'G', complement(self.bases[i - 2])])
            }
            _ => return Ok(()),
        };
        let contig = self
            .reference
            .contig_by_internal_id(self.contig)
            .map_err(|error| error.to_string())?;
        let trinucleotide = std::str::from_utf8(&trinucleotide).expect("ASCII bases");
        self.output.write_row(format_args!(
            "{}\t{}\t{strand}\t{methylated}\t{unmethylated}\tCG\t{trinucleotide}",
            contig.name,
            position + 1
        ))
    }

    fn load(&mut self, position: u64) -> Result<(), String> {
        let length = self.contig_length()?;
        // The last window already reaches the contig end.
        if !self.bases.is_empty() && self.bases_start + self.bases.len() as u64 == length {
            return Ok(());
        }
        let start = position.saturating_sub(FLANK);
        let end = position.saturating_add(WINDOW).min(length);
        self.bases = self
            .reference
            .sequence_by_internal_id(self.contig, start, end.saturating_sub(start))
            .map_err(|error| error.to_string())?;
        self.bases_start = start;
        Ok(())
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
