use std::fs::{File, OpenOptions};
use std::io::Write;
use std::num::NonZeroU64;
use std::path::{Path, PathBuf};

use flate2::write::GzEncoder;
use flate2::Compression;
use tempfile::NamedTempFile;

use super::cpg_report::CpgReportWriter;
use super::{BismarkCoverageConfig, CoverageTarget, MethylationSiteKey, SiteAggregationError};
use crate::fragment_record::{GenomicOrientation, RawObservationKey};
use crate::input::ReadRole;
use crate::methylation::CytosineContext;
use crate::reference::CanonicalReference;
use crate::runtime::digest::Sha256Writer;

#[derive(Clone, Debug)]
pub(crate) struct TableStats {
    pub(crate) path: PathBuf,
    pub(crate) sha256: [u8; 32],
    pub(crate) rows: u64,
}

/// A gzip table that appears under its final name only when complete.
pub(super) struct TableWriter {
    path: PathBuf,
    file: NamedTempFile,
    encoder: GzEncoder<Sha256Writer<File>>,
    rows: u64,
}

impl TableWriter {
    pub(super) fn create(
        path: &Path,
        compression: Compression,
    ) -> Result<Self, SiteAggregationError> {
        if path.exists() {
            return Err(SiteAggregationError::Configuration(format!(
                "cytosine output already exists: {}",
                path.display()
            )));
        }
        let parent = path
            .parent()
            .filter(|dir| !dir.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let file = NamedTempFile::new_in(parent)
            .map_err(|source| io_error("create temporary cytosine output", path, source))?;
        let output = file
            .reopen()
            .map_err(|source| io_error("open temporary cytosine output", path, source))?;
        let encoder = GzEncoder::new(Sha256Writer::new(output), compression);
        Ok(Self {
            path: path.to_owned(),
            file,
            encoder,
            rows: 0,
        })
    }

    fn write_header(&mut self, header: &str) -> Result<(), SiteAggregationError> {
        writeln!(self.encoder, "{header}")
            .map_err(|source| io_error("write cytosine header", &self.path, source))
    }

    pub(super) fn write_row(&mut self, row: std::fmt::Arguments<'_>) -> Result<(), String> {
        self.encoder
            .write_fmt(row)
            .and_then(|()| self.encoder.write_all(b"\n"))
            .map_err(|error| format!("write cytosine output {}: {error}", self.path.display()))?;
        self.rows += 1;
        Ok(())
    }

    pub(super) fn path(&self) -> &Path {
        &self.path
    }

    pub(super) fn finish(self) -> Result<TableStats, SiteAggregationError> {
        let writer = self
            .encoder
            .finish()
            .map_err(|source| io_error("finish cytosine output", &self.path, source))?;
        writer
            .get_ref()
            .sync_all()
            .map_err(|source| io_error("sync cytosine output", &self.path, source))?;
        let sha256 = writer.digest();
        drop(writer);
        self.file
            .persist_noclobber(&self.path)
            .map_err(|error| io_error("publish cytosine output", &self.path, error.error))?;
        Ok(TableStats {
            path: self.path,
            sha256,
            rows: self.rows,
        })
    }
}

/// CpG coverage summed over both strands, as in Bismark's merged CpG evidence.
struct MergedCoverageWriter<'a> {
    table: TableWriter,
    reference: &'a CanonicalReference,
    /// Contig, 0-based position of the C, and counts of the CpG being read.
    pending: Option<(u64, u64, [u64; 2])>,
}

impl MergedCoverageWriter<'_> {
    fn write_site(
        &mut self,
        key: MethylationSiteKey,
        methylated: u64,
        unmethylated: u64,
    ) -> Result<(), String> {
        let start = match key.genomic_orientation {
            GenomicOrientation::Forward => key.reference_coordinate,
            // The context check has established a C before this G.
            GenomicOrientation::Reverse => key.reference_coordinate - 1,
        };
        if let Some((contig, position, counts)) = &mut self.pending
            && (*contig, *position) == (key.contig_id, start)
        {
            counts[0] += methylated;
            counts[1] += unmethylated;
            return Ok(());
        }
        self.flush()?;
        self.pending = Some((key.contig_id, start, [methylated, unmethylated]));
        Ok(())
    }

    fn flush(&mut self) -> Result<(), String> {
        let Some((contig, start, [methylated, unmethylated])) = self.pending.take() else {
            return Ok(());
        };
        let Some(depth) = NonZeroU64::new(methylated + unmethylated) else {
            return Ok(());
        };
        let contig = self
            .reference
            .contig_by_internal_id(contig)
            .map_err(|error| error.to_string())?;
        self.table.write_row(format_args!(
            "{}\t{}\t{}\t{}\t{methylated}\t{unmethylated}",
            contig.name,
            start + 1,
            start + 2,
            percent_text(methylated, depth)
        ))
    }

    fn finish(mut self) -> Result<TableStats, SiteAggregationError> {
        self.flush()
            .map_err(|error| io_error("write", self.table.path(), std::io::Error::other(error)))?;
        self.table.finish()
    }
}

pub(super) struct CoverageStats {
    pub(super) records_written: u64,
    pub(super) digest: Option<[u8; 32]>,
    pub(super) cytosines: Option<TableStats>,
    pub(super) cpg_report: Option<TableStats>,
    pub(super) merged_coverage: Option<TableStats>,
}

pub(super) struct CoverageWriter<'a> {
    encoder: Option<GzEncoder<Sha256Writer<File>>>,
    trace: Option<(PathBuf, GzEncoder<NamedTempFile>)>,
    cytosines: Option<TableWriter>,
    cpg_report: Option<CpgReportWriter<'a>>,
    merged_coverage: Option<MergedCoverageWriter<'a>>,
    reference: &'a CanonicalReference,
    target: CoverageTarget,
    contexts: super::CoverageContextPolicy,
    path: PathBuf,
    records_written: u64,
}

impl<'a> CoverageWriter<'a> {
    pub(super) fn create(
        path: &Path,
        reference: &'a CanonicalReference,
        config: &BismarkCoverageConfig,
    ) -> Result<Self, SiteAggregationError> {
        let encoder = config
            .write_coverage
            .then(|| {
                let file = OpenOptions::new()
                    .create_new(true)
                    .write(true)
                    .open(path)
                    .map_err(|source| io_error("create partial coverage", path, source))?;
                Ok::<_, SiteAggregationError>(GzEncoder::new(
                    Sha256Writer::new(file),
                    Compression::new(config.compression_level.min(9)),
                ))
            })
            .transpose()?;
        let trace = config
            .trace_path
            .as_ref()
            .map(|path| {
                if path.exists() {
                    return Err(SiteAggregationError::Configuration(format!(
                        "contributor output already exists: {}",
                        path.display()
                    )));
                }
                let parent = path
                    .parent()
                    .filter(|dir| !dir.as_os_str().is_empty())
                    .unwrap_or(Path::new("."));
                let file = NamedTempFile::new_in(parent).map_err(|source| {
                    io_error("create temporary contributor output", path, source)
                })?;
                let mut encoder =
                    GzEncoder::new(file, Compression::new(config.compression_level.min(9)));
                writeln!(
                    encoder,
                    "qname\tmate\traw_offset\tcontig\tpos0\tstrand\tstate"
                )
                .map_err(|source| io_error("write contributor header", path, source))?;
                Ok((path.clone(), encoder))
            })
            .transpose()?;
        let cytosines = config
            .cytosine_path
            .as_deref()
            .map(|path| {
                let mut table =
                    TableWriter::create(path, Compression::new(config.compression_level.min(9)))?;
                table.write_header(
                    "contig\tposition\tstrand\tcontext\tmethylated\tunmethylated\tdepth\tpercent",
                )?;
                Ok::<_, SiteAggregationError>(table)
            })
            .transpose()?;
        let cpg_report = config
            .cpg_report_path
            .as_deref()
            .map(|path| {
                CpgReportWriter::create(
                    path,
                    reference,
                    Compression::new(config.compression_level.min(9)),
                )
            })
            .transpose()?;
        let merged_coverage = config
            .merged_coverage_path
            .as_deref()
            .map(|path| {
                Ok::<_, SiteAggregationError>(MergedCoverageWriter {
                    table: TableWriter::create(
                        path,
                        Compression::new(config.compression_level.min(9)),
                    )?,
                    reference,
                    pending: None,
                })
            })
            .transpose()?;
        Ok(Self {
            trace,
            cytosines,
            cpg_report,
            merged_coverage,
            encoder,
            reference,
            target: config.target,
            contexts: config.contexts,
            path: path.to_owned(),
            records_written: 0,
        })
    }

    pub(super) fn finish(self) -> Result<CoverageStats, SiteAggregationError> {
        let digest = self
            .encoder
            .map(|encoder| {
                let writer = encoder
                    .finish()
                    .map_err(|source| io_error("finish gzip stream", &self.path, source))?;
                writer
                    .get_ref()
                    .sync_all()
                    .map_err(|source| io_error("sync partial coverage", &self.path, source))?;
                Ok::<_, SiteAggregationError>(writer.digest())
            })
            .transpose()?;
        if let Some((path, trace)) = self.trace {
            let file = trace
                .finish()
                .map_err(|source| io_error("finish contributor output", &path, source))?;
            file.as_file()
                .sync_all()
                .map_err(|source| io_error("sync contributor output", &path, source))?;
            file.persist_noclobber(&path)
                .map_err(|error| io_error("publish contributor output", &path, error.error))?;
        }
        let cytosines = self.cytosines.map(TableWriter::finish).transpose()?;
        let cpg_report = self.cpg_report.map(CpgReportWriter::finish).transpose()?;
        let merged_coverage = self
            .merged_coverage
            .map(MergedCoverageWriter::finish)
            .transpose()?;
        Ok(CoverageStats {
            records_written: self.records_written,
            digest,
            cytosines,
            cpg_report,
            merged_coverage,
        })
    }

    pub(super) fn emit_contributor(
        &mut self,
        key: MethylationSiteKey,
        qname: &[u8],
        raw: RawObservationKey,
        state: char,
    ) -> Result<(), String> {
        if !self.matches_target(key) || !self.contexts.includes(key.context) {
            return Ok(());
        }
        let Some((_, writer)) = &mut self.trace else {
            return Ok(());
        };
        let contig = self
            .reference
            .contig_by_internal_id(key.contig_id)
            .map_err(|error| error.to_string())?;
        let mate = if raw.role == ReadRole::R1 { 1 } else { 2 };
        let strand = if key.genomic_orientation == GenomicOrientation::Forward {
            '+'
        } else {
            '-'
        };
        writer.write_all(qname).map_err(|error| error.to_string())?;
        writeln!(
            writer,
            "\t{mate}\t{}\t{}\t{}\t{strand}\t{state}",
            raw.raw_offset, contig.name, key.reference_coordinate
        )
        .map_err(|error| error.to_string())
    }

    fn matches_target(&self, key: MethylationSiteKey) -> bool {
        let CoverageTarget::Sample(sample_id) = self.target;
        key.sample_id == sample_id
    }

    pub(super) fn write_site(
        &mut self,
        key: MethylationSiteKey,
        methylated: u64,
        unmethylated: u64,
    ) -> Result<(), String> {
        if !self.matches_target(key) {
            return Ok(());
        }
        if key.context == CytosineContext::Cg {
            if let Some(report) = &mut self.cpg_report {
                report.write_site(key, methylated, unmethylated)?;
            }
            if let Some(merged) = &mut self.merged_coverage {
                merged.write_site(key, methylated, unmethylated)?;
            }
        }
        let coverage = self.contexts.includes(key.context);
        let cytosine_context = match key.context {
            CytosineContext::Cg => Some("CG"),
            CytosineContext::Chg => Some("CHG"),
            CytosineContext::Chh => Some("CHH"),
            CytosineContext::Unresolved => None,
        };
        let cytosine = self.cytosines.as_mut().zip(cytosine_context);
        if !coverage && cytosine.is_none() {
            return Ok(());
        }
        let denominator = methylated + unmethylated;
        let Some(denominator) = NonZeroU64::new(denominator) else {
            return Ok(());
        };
        if coverage {
            self.records_written += 1;
        }
        let encoder = self.encoder.as_mut().filter(|_| coverage);
        if encoder.is_none() && cytosine.is_none() {
            return Ok(());
        }
        let contig = self
            .reference
            .contig_by_internal_id(key.contig_id)
            .map_err(|error| error.to_string())?;
        // Evidence construction bounds the coordinate to this contig.
        let coordinate = key.reference_coordinate + 1;
        let percent = percent_text(methylated, denominator);
        if let Some(encoder) = encoder {
            writeln!(
                encoder,
                "{}\t{}\t{}\t{}\t{}\t{}",
                contig.name, coordinate, coordinate, percent, methylated, unmethylated
            )
            .map_err(|error| error.to_string())?;
        }
        if let Some((writer, context)) = cytosine {
            let strand = if key.genomic_orientation == GenomicOrientation::Forward {
                '+'
            } else {
                '-'
            };
            writer.write_row(format_args!(
                "{}\t{coordinate}\t{strand}\t{context}\t{methylated}\t{unmethylated}\t{}\t{percent}",
                contig.name,
                denominator.get()
            ))?;
        }
        Ok(())
    }
}

fn percent_text(methylated: u64, denominator: NonZeroU64) -> String {
    let denominator = u128::from(denominator.get());
    let scaled = (u128::from(methylated) * 100_000_000 + denominator / 2) / denominator;
    format!("{}.{:06}", scaled / 1_000_000, scaled % 1_000_000)
}

pub(super) fn io_error(
    operation: &'static str,
    path: &Path,
    source: std::io::Error,
) -> SiteAggregationError {
    SiteAggregationError::Io {
        operation,
        path: path.to_owned(),
        source,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cytosine_writer_does_not_overwrite_a_concurrently_created_file() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("cytosines.tsv.gz");
        let writer = TableWriter::create(&path, Compression::default()).unwrap();
        assert!(!path.exists());
        std::fs::write(&path, b"existing").unwrap();
        let error = writer.finish().unwrap_err();
        assert!(matches!(
            error,
            SiteAggregationError::Io {
                operation: "publish cytosine output",
                ..
            }
        ));
        assert_eq!(std::fs::read(&path).unwrap(), b"existing");
        assert_eq!(std::fs::read_dir(directory.path()).unwrap().count(), 1);
    }
}
