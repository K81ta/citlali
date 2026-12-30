//! Cytosine reports in the layout of Bismark's `coverage2cytosine`.

use std::path::Path;

use super::coverage::{io_error, TableStats, TableWriter};
use super::cpg_counts::canonical_cpg;
use super::{ContigCursor, MethylationSiteKey, SiteAggregationError};
use crate::fragment_record::GenomicOrientation;
use crate::methylation::CytosineContext;
use crate::output::complement_base;
use crate::reference::{CanonicalReference, ContigRecord};
use crate::runtime::memory::MemoryBudget;

const WINDOW: u64 = 1 << 16;
/// Bases needed on either side of a cytosine to read its trinucleotide.
const FLANK: u64 = 2;

/// Reference bases around a position that moves forward through each contig.
struct Trinucleotides<'a> {
    reference: &'a CanonicalReference,
    contig: Option<&'a ContigRecord>,
    bases: Vec<u8>,
    start: u64,
}

impl<'a> Trinucleotides<'a> {
    fn new(reference: &'a CanonicalReference) -> Self {
        Self {
            reference,
            contig: None,
            bases: Vec::new(),
            start: 0,
        }
    }

    /// The strand and trinucleotide of the cytosine at `position`. Like
    /// Bismark, leave out a trinucleotide that crosses a contig end, and a
    /// reverse-strand cytosine at the last base of a contig.
    fn at(
        &mut self,
        contig: &'a ContigRecord,
        position: u64,
    ) -> Result<Option<(char, [u8; 3])>, String> {
        let end = self.start + self.bases.len() as u64;
        if self.contig.map(|contig| contig.internal_id) != Some(contig.internal_id)
            || position < self.start + if self.start == 0 { 0 } else { FLANK }
            || (position + FLANK >= end && end < contig.base_length)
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
                    complement_base(self.bases[i - 1]),
                    complement_base(self.bases[i - 2]),
                ],
            )),
            _ => None,
        })
    }

    fn load(&mut self, contig: &'a ContigRecord, position: u64) -> Result<(), String> {
        self.start = position.saturating_sub(FLANK);
        let end = position.saturating_add(WINDOW).min(contig.base_length);
        self.bases.clear();
        self.reference
            .append_sequence(
                contig.internal_id,
                self.start,
                end.saturating_sub(self.start),
                &mut self.bases,
                &crate::reference::BASE_PAIRS,
            )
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

/// Lists covered cytosines in the CG, CHG and CHH contexts.
pub(super) struct CxReportWriter<'a> {
    output: TableWriter,
    contigs: ContigCursor<'a>,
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
            contigs: ContigCursor::new(reference),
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
        let contig = self.contigs.get(key.contig_id)?;
        let Some(cytosine) = self.bases.at(contig, key.reference_coordinate)? else {
            return Ok(());
        };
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

/// Counts at the C and at the G of one CpG.
type CpgCounts = [[u64; 2]; 2];

/// Lists reference CpGs in genome order, subject to contig-end exclusions. Called sites
/// arrive in the same order, and the gaps between them get zero counts.
pub(super) struct CpgReportWriter<'a> {
    output: TableWriter,
    reference: &'a CanonicalReference,
    /// The contig that `position` is on, or the number of contigs at the end.
    contig: u64,
    /// CpGs that start before this position are written.
    position: u64,
    /// Contig, position of the C, and counts of the CpG being read.
    pending: Option<(u64, u64, CpgCounts)>,
    /// Bases of the current contig from `start` on.
    bases: Vec<u8>,
    start: u64,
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
            reference,
            contig: 0,
            position: 0,
            pending: None,
            bases: Vec::new(),
            start: 0,
        })
    }

    pub(super) fn write_site(
        &mut self,
        key: MethylationSiteKey,
        methylated: u64,
        unmethylated: u64,
    ) -> Result<(), String> {
        let start = canonical_cpg(key.reference_coordinate, key.genomic_orientation);
        if self
            .pending
            .is_none_or(|(contig, position, _)| (contig, position) != (key.contig_id, start))
        {
            self.flush()?;
            if (key.contig_id, start) < (self.contig, self.position) {
                return Err("CpG report sites are out of genome order".to_owned());
            }
            self.pending = Some((key.contig_id, start, Default::default()));
        }
        let (_, _, counts) = self.pending.as_mut().expect("just set");
        counts[key.genomic_orientation as usize] = [methylated, unmethylated];
        Ok(())
    }

    pub(super) fn finish(mut self) -> Result<TableStats, SiteAggregationError> {
        self.flush()
            .and_then(|()| self.finish_contigs(self.reference.contigs().len() as u64))
            .map_err(|error| io_error("write", self.output.path(), std::io::Error::other(error)))?;
        self.output.finish()
    }

    /// Writes the pending CpG after all the uncovered ones before it.
    fn flush(&mut self) -> Result<(), String> {
        let Some((contig, position, counts)) = self.pending.take() else {
            return Ok(());
        };
        self.finish_contigs(contig)?;
        self.write_before(position, Default::default())?;
        self.write_before(position + 1, counts)
    }

    /// Writes the rest of every contig before this one.
    fn finish_contigs(&mut self, contig: u64) -> Result<(), String> {
        while self.contig < contig {
            self.write_before(u64::MAX, Default::default())?;
            self.contig += 1;
            self.position = 0;
            self.bases.clear();
        }
        Ok(())
    }

    /// Writes the CpGs from the current position on that start before `end`.
    fn write_before(&mut self, end: u64, counts: CpgCounts) -> Result<(), String> {
        let contig = &self.reference.contigs()[self.contig as usize];
        let end = end.min(contig.base_length);
        while self.position < end {
            // Every C in the window has the bases next to its CpG in the buffer,
            // except at the ends of the contig.
            let window = self.position / WINDOW * WINDOW;
            if self.bases.is_empty() || self.start != window.saturating_sub(1) {
                crate::runtime::cancel::check()?;
                self.start = window.saturating_sub(1);
                let stop = (window + WINDOW + FLANK).min(contig.base_length);
                self.bases.clear();
                self.reference
                    .append_sequence(
                        contig.internal_id,
                        self.start,
                        stop - self.start,
                        &mut self.bases,
                        &crate::reference::BASE_PAIRS,
                    )
                    .map_err(|error| error.to_string())?;
            }
            let stop = end.min(window + WINDOW);
            let from = (self.position - self.start) as usize;
            // The G can be the first base after the window.
            let to = ((stop + 1 - self.start) as usize).min(self.bases.len());
            for (i, pair) in (from..).zip(self.bases[from..to].windows(2)) {
                if pair == b"CG" {
                    // Like Bismark, leave out a CpG whose trinucleotides would
                    // cross the end of the contig, or its start on one strand.
                    let Some(&after) = self.bases.get(i + 2) else {
                        continue;
                    };
                    let before = i.checked_sub(1).map(|i| self.bases[i]);
                    let position = self.start + i as u64;
                    let mut write = |strand: GenomicOrientation, sign, third| {
                        write_row(
                            &mut self.output,
                            &contig.name,
                            position + strand as u64,
                            counts[strand as usize],
                            "CG",
                            (sign, [b'C', b'G', third]),
                        )
                    };
                    write(GenomicOrientation::Forward, '+', after)?;
                    if let Some(before) = before {
                        write(GenomicOrientation::Reverse, '-', complement_base(before))?;
                    }
                }
            }
            self.position = stop;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use std::io::Read;

    use super::*;

    fn read_report(path: &Path) -> String {
        let mut text = String::new();
        flate2::read::MultiGzDecoder::new(std::fs::File::open(path).unwrap())
            .read_to_string(&mut text)
            .unwrap();
        text
    }

    #[test]
    fn cpg_and_cx_reports_use_strand_specific_iupac_trinucleotides() {
        let cases = [
            ("ACGT", "CGT"),
            ("CCGT", "CGG"),
            ("GCGT", "CGC"),
            ("TCGT", "CGA"),
            ("RCGT", "CGY"),
            ("YCGT", "CGR"),
            ("KCGT", "CGM"),
            ("MCGT", "CGK"),
            ("BCGT", "CGV"),
            ("VCGT", "CGB"),
            ("DCGT", "CGH"),
            ("HCGT", "CGD"),
            ("SCGT", "CGS"),
            ("WCGT", "CGW"),
            ("NCGT", "CGN"),
        ];
        let temp = tempfile::tempdir().unwrap();
        let fasta = temp.path().join("ref.fa");
        let text: String = cases
            .iter()
            .map(|(seq, _)| format!(">{seq}\n{seq}\n"))
            .collect();
        std::fs::write(&fasta, text).unwrap();
        let root = temp.path().join("ref");
        crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let memory = MemoryBudget::new(4 * 1024 * 1024).unwrap();
        let cpg_path = temp.path().join("cpg.gz");
        let cx_path = temp.path().join("cx.gz");
        let mut cpg = CpgReportWriter::create(&cpg_path, &reference, 1, 1, &memory, 0).unwrap();
        let mut cx = CxReportWriter::create(&cx_path, &reference, 1, 1, &memory, 0).unwrap();
        let mut expected = String::new();
        use GenomicOrientation::{Forward, Reverse};
        for (id, (seq, reverse)) in cases.into_iter().enumerate() {
            for (reference_coordinate, genomic_orientation, m, u) in
                [(1, Forward, 1, 2), (2, Reverse, 3, 4)]
            {
                let key = MethylationSiteKey {
                    contig_id: id as u64,
                    reference_coordinate,
                    genomic_orientation,
                    context: CytosineContext::Cg,
                };
                cpg.write_site(key, m, u).unwrap();
                cx.write_site(key, m, u).unwrap();
            }
            expected += &format!("{seq}\t2\t+\t1\t2\tCG\tCGT\n{seq}\t3\t-\t3\t4\tCG\t{reverse}\n");
        }
        cpg.finish().unwrap();
        cx.finish().unwrap();
        assert_eq!(read_report(&cpg_path), expected);
        assert_eq!(read_report(&cx_path), expected);
    }

    #[test]
    fn cpg_report_covers_window_boundaries_and_contig_ends() {
        let temp = tempfile::tempdir().unwrap();
        let fasta = temp.path().join("ref.fa");
        let window = WINDOW as usize;
        // The C is the last base of the first window and the G the first of the
        // next one. The second boundary has a G without a C, the third a whole CpG
        // after it. Soft-masked bases count like others.
        let mut long = vec![b'A'; 3 * window + 5];
        long[..2].copy_from_slice(b"cg");
        long[window - 2..window + 2].copy_from_slice(b"TCGN");
        long[2 * window - 1..2 * window + 1].copy_from_slice(b"TG");
        long[3 * window..3 * window + 3].copy_from_slice(b"CgC");
        // The last C of a contig does not pair with the G of the next one, and a
        // CpG that ends a contig is left out.
        let contigs: [&[u8]; 6] = [&long, b"AACGTC", b"GACG", b"T", b"CG", b"CGA"];
        let mut text = Vec::new();
        for (i, contig) in contigs.iter().enumerate() {
            text.extend(format!(">c{i}\n").bytes().chain(contig.iter().copied()));
            text.push(b'\n');
        }
        std::fs::write(&fasta, text).unwrap();
        let root = temp.path().join("ref");
        crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let memory = MemoryBudget::new(1024 * 1024).unwrap();

        let site = |contig_id, reference_coordinate, genomic_orientation| MethylationSiteKey {
            contig_id,
            reference_coordinate,
            genomic_orientation,
            context: CytosineContext::Cg,
        };
        use GenomicOrientation::{Forward, Reverse};
        let called = [
            (site(0, WINDOW - 1, Forward), [3, 1]),
            (site(0, WINDOW, Reverse), [0, 2]),
            (site(0, 3 * WINDOW + 1, Reverse), [5, 0]),
            (site(2, 2, Forward), [1, 1]),
            (site(5, 0, Forward), [0, 1]),
        ];
        let expected = format!(
            "c0\t1\t+\t0\t0\tCG\tCGA\n\
             c0\t{WINDOW}\t+\t3\t1\tCG\tCGN\n\
             c0\t{}\t-\t0\t2\tCG\tCGA\n\
             c0\t{}\t+\t0\t0\tCG\tCGC\n\
             c0\t{}\t-\t5\t0\tCG\tCGT\n\
             c1\t3\t+\t0\t0\tCG\tCGT\n\
             c1\t4\t-\t0\t0\tCG\tCGT\n\
             c5\t1\t+\t0\t1\tCG\tCGA\n",
            WINDOW + 1,
            3 * WINDOW + 1,
            3 * WINDOW + 2,
        );

        let path = temp.path().join("report.gz");
        let create = |path: &Path| CpgReportWriter::create(path, &reference, 1, 1, &memory, 0);
        let mut writer = create(&path).unwrap();
        for (key, [methylated, unmethylated]) in called {
            writer.write_site(key, methylated, unmethylated).unwrap();
        }
        let stats = writer.finish().unwrap();
        assert_eq!(read_report(&path), expected);
        assert_eq!(stats.rows, expected.lines().count() as u64);

        let mut writer = create(&temp.path().join("unordered.gz")).unwrap();
        writer.write_site(called[2].0, 1, 0).unwrap();
        let error = writer.write_site(called[0].0, 1, 0).unwrap_err();
        assert!(error.contains("genome order"), "{error}");
    }
}
