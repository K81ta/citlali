use std::fmt;
use std::fs::{self, File};
use std::io::{self, BufWriter, Seek, Write};
use std::num::NonZeroU64;
use std::path::{Path, PathBuf};

use super::cpg_counts::canonical_cpg;
use super::cytosine_report::{CpgReportWriter, CxReportWriter};
use super::{BismarkCoverageConfig, ContigCursor, MethylationSiteKey, SiteAggregationError};
use crate::methylation::CytosineContext;
use crate::output::bgzf::{
    partition_table_threads, workers_for_background_threads, workers_for_capacity, BgzfWriter,
    SERIAL_BGZF,
};
use crate::reference::CanonicalReference;
use crate::runtime::memory::Capacity;

const TABLE_IO_BUFFER_BYTES: usize = 8 * 1024;
const TABLE_STREAM_BYTES: usize = SERIAL_BGZF + TABLE_IO_BUFFER_BYTES;

#[derive(Clone, Debug)]
pub(crate) struct TableStats {
    pub(crate) path: PathBuf,
    pub(crate) rows: u64,
}

fn partial_path(path: &Path) -> PathBuf {
    let mut name = path.file_name().unwrap_or_default().to_os_string();
    name.push(".partial");
    path.with_file_name(name)
}

/// Removes an unpublished `.partial` file on drop.
struct PartialFileGuard(Option<PathBuf>);

impl PartialFileGuard {
    fn new(path: PathBuf) -> Self {
        Self(Some(path))
    }

    fn disarm(&mut self) {
        self.0 = None;
    }
}

impl Drop for PartialFileGuard {
    fn drop(&mut self) {
        if let Some(path) = self.0.take() {
            let _ = fs::remove_file(path);
        }
    }
}

// Track what reached the staging stream independently of its file length.
// A truncated file can still end at a perfectly valid row boundary.
struct StagedRows {
    file: BufWriter<File>,
    bytes: u64,
    crc: crc32fast::Hasher,
}
impl Write for StagedRows {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let n = self.file.write(buf)?;
        self.bytes += n as u64;
        self.crc.update(&buf[..n]);
        Ok(n)
    }
    fn flush(&mut self) -> io::Result<()> {
        self.file.flush()
    }
}

/// Overlapping tables either fit together, or all stage their rows and
/// compress sequentially once the site and depth sorts have closed.
enum TableSink {
    Direct(Box<BgzfWriter<BufWriter<File>>>),
    Deferred {
        rows: StagedRows,
        target: File,
        level: u32,
    },
}

impl TableSink {
    fn finish(self) -> io::Result<BufWriter<File>> {
        match self {
            Self::Direct(writer) => writer.finish(),
            Self::Deferred {
                rows,
                target,
                level,
            } => {
                let expected = (rows.bytes, rows.crc.finalize());
                let mut bytes = 0;
                let mut crc = crc32fast::Hasher::new();
                let mut rows = rows.file.into_inner().map_err(|e| e.into_error())?;
                rows.rewind()?;
                let mut writer = BgzfWriter::new(
                    BufWriter::with_capacity(TABLE_IO_BUFFER_BYTES, target),
                    level,
                    0,
                    false,
                )?;
                let mut buffer = [0; TABLE_IO_BUFFER_BYTES];
                loop {
                    crate::runtime::cancel::check().map_err(io::Error::other)?;
                    let n = io::Read::read(&mut rows, &mut buffer)?;
                    if n == 0 {
                        break;
                    }
                    bytes += n as u64;
                    crc.update(&buffer[..n]);
                    writer.write_all(&buffer[..n])?;
                }
                if (bytes, crc.finalize()) != expected {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "damaged staged cytosine table",
                    ));
                }
                writer.finish()
            }
        }
    }
}

/// A BGZF-compressed gzip table and the statistics of what it holds.
pub(super) struct TableWriter {
    path: PathBuf,
    partial_path: PathBuf,
    encoder: TableSink,
    rows: u64,
    // Declared last so `encoder` is dropped (joining background threads and
    // closing the file) before `partial_path` is removed on error.
    partial_guard: PartialFileGuard,
}

impl TableWriter {
    pub(super) fn create(
        path: &Path,
        compression_level: u32,
        background_threads: usize,
        memory: &Capacity,
    ) -> Result<Self, SiteAggregationError> {
        if path.exists() {
            return Err(io_error(
                "create cytosine output",
                path,
                std::io::Error::new(
                    std::io::ErrorKind::AlreadyExists,
                    "output file already exists",
                ),
            ));
        }
        let partial = partial_path(path);
        let file = File::create_new(&partial)
            .map_err(|source| io_error("create cytosine output", &partial, source))?;
        let partial_guard = PartialFileGuard::new(partial.clone());
        let level = compression_level.min(9);
        let encoder = if memory.limit_bytes() >= TABLE_STREAM_BYTES {
            let desired = workers_for_background_threads(background_threads);
            let workers =
                workers_for_capacity(memory.limit_bytes() - TABLE_IO_BUFFER_BYTES, desired, false);
            let writer = BgzfWriter::new(
                BufWriter::with_capacity(TABLE_IO_BUFFER_BYTES, file),
                level,
                workers,
                false,
            )
            .map_err(|source| io_error("create cytosine BGZF", &partial, source))?;
            TableSink::Direct(Box::new(writer))
        } else {
            let scratch = tempfile::tempfile_in(
                path.parent()
                    .filter(|p| !p.as_os_str().is_empty())
                    .unwrap_or(Path::new(".")),
            )
            .map_err(|e| io_error("stage cytosine rows", &partial, e))?;
            TableSink::Deferred {
                rows: StagedRows {
                    file: BufWriter::with_capacity(TABLE_IO_BUFFER_BYTES, scratch),
                    bytes: 0,
                    crc: crc32fast::Hasher::new(),
                },
                target: file,
                level,
            }
        };
        Ok(Self {
            path: path.to_owned(),
            partial_path: partial,
            encoder,
            rows: 0,
            partial_guard,
        })
    }

    pub(super) fn write_row(&mut self, row: std::fmt::Arguments<'_>) -> Result<(), String> {
        let output: &mut dyn Write = match &mut self.encoder {
            TableSink::Direct(writer) => writer.as_mut(),
            TableSink::Deferred { rows, .. } => rows,
        };
        writeln!(output, "{row}")
            .map_err(|error| format!("write cytosine output {}: {error}", self.path.display()))?;
        self.rows += 1;
        Ok(())
    }

    pub(super) fn path(&self) -> &Path {
        &self.path
    }

    pub(super) fn finish(mut self) -> Result<TableStats, SiteAggregationError> {
        let output = self
            .encoder
            .finish()
            .map_err(|source| io_error("finish cytosine output", &self.partial_path, source))?;
        let writer = output.into_inner().map_err(|error| {
            io_error(
                "flush cytosine output",
                &self.partial_path,
                error.into_error(),
            )
        })?;
        writer
            .sync_all()
            .map_err(|source| io_error("sync cytosine output", &self.partial_path, source))?;
        drop(writer);
        crate::runtime::publish::move_exclusive(&self.partial_path, &self.path)
            .map_err(|source| io_error("publish cytosine output", &self.path, source))?;
        self.partial_guard.disarm();
        Ok(TableStats {
            path: self.path,
            rows: self.rows,
        })
    }
}

/// CpG coverage summed over both strands, as in Bismark's merged CpG evidence.
struct MergedCoverageWriter<'a> {
    table: TableWriter,
    contigs: ContigCursor<'a>,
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
        let start = canonical_cpg(key.reference_coordinate, key.genomic_orientation);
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
        let Some(percent) = CoveragePercent::new(methylated, unmethylated) else {
            return Ok(());
        };
        let contig = self.contigs.get(contig)?;
        self.table.write_row(format_args!(
            "{}\t{}\t{}\t{percent}\t{methylated}\t{unmethylated}",
            contig.name,
            start + 1,
            start + 2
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
    pub(super) cx_report: Option<TableStats>,
    pub(super) cpg_report: Option<TableStats>,
    pub(super) merged_coverage: Option<TableStats>,
}

pub(super) struct CoverageWriter<'a> {
    coverage: Option<TableWriter>,
    cx_report: Option<CxReportWriter<'a>>,
    cpg_report: Option<CpgReportWriter<'a>>,
    merged_coverage: Option<MergedCoverageWriter<'a>>,
    contigs: ContigCursor<'a>,
}

impl<'a> CoverageWriter<'a> {
    pub(super) fn create(
        reference: &'a CanonicalReference,
        config: &BismarkCoverageConfig,
        output_threads: usize,
        memory: &Capacity,
        after_reduction: &Capacity,
    ) -> Result<Self, SiteAggregationError> {
        let [cx_threads, cpg_threads, cov_threads, merged_threads] = partition_table_threads(
            output_threads,
            [
                config.cx_report_path.is_some(),
                config.cpg_report_path.is_some(),
                config.coverage_path.is_some(),
                config.merged_coverage_path.is_some(),
            ],
        );
        let tables = [
            &config.coverage_path,
            &config.cx_report_path,
            &config.cpg_report_path,
            &config.merged_coverage_path,
        ]
        .into_iter()
        .flatten()
        .count();
        let memory = &memory
            .share(tables.max(1))
            .map_err(|e| io_error("plan table writers", Path::new("."), io::Error::other(e)))?;
        if tables > 0 && memory.limit_bytes() < TABLE_STREAM_BYTES {
            // The other temporary files keep one small buffer each. The
            // active writer also copies its input through a stack buffer.
            memory
                .check(TABLE_IO_BUFFER_BYTES)
                .and_then(|()| {
                    after_reduction.check(TABLE_STREAM_BYTES + tables * TABLE_IO_BUFFER_BYTES)
                })
                .map_err(|e| {
                    io_error(
                        "plan deferred table compression",
                        Path::new("."),
                        io::Error::other(e),
                    )
                })?;
        }
        let level = config.compression_level.min(9);
        let cx_report = config
            .cx_report_path
            .as_deref()
            .map(|report_path| {
                CxReportWriter::create(report_path, reference, level, cx_threads, memory)
            })
            .transpose()?;
        let cpg_report = config
            .cpg_report_path
            .as_deref()
            .map(|report_path| {
                CpgReportWriter::create(report_path, reference, level, cpg_threads, memory)
            })
            .transpose()?;
        let coverage = config
            .coverage_path
            .as_deref()
            .map(|path| TableWriter::create(path, level, cov_threads, memory))
            .transpose()?;
        let merged_coverage = config
            .merged_coverage_path
            .as_deref()
            .map(|report_path| {
                Ok::<_, SiteAggregationError>(MergedCoverageWriter {
                    table: TableWriter::create(report_path, level, merged_threads, memory)?,
                    contigs: ContigCursor::new(reference),
                    pending: None,
                })
            })
            .transpose()?;
        Ok(Self {
            coverage,
            cx_report,
            cpg_report,
            merged_coverage,
            contigs: ContigCursor::new(reference),
        })
    }

    pub(super) fn finish(self) -> Result<CoverageStats, SiteAggregationError> {
        let coverage = self.coverage.map(TableWriter::finish).transpose()?;
        let cx_report = self.cx_report.map(CxReportWriter::finish).transpose()?;
        let cpg_report = self.cpg_report.map(CpgReportWriter::finish).transpose()?;
        let merged_coverage = self
            .merged_coverage
            .map(MergedCoverageWriter::finish)
            .transpose()?;
        Ok(CoverageStats {
            records_written: coverage.map_or(0, |stats| stats.rows),
            cx_report,
            cpg_report,
            merged_coverage,
        })
    }

    pub(super) fn write_site(
        &mut self,
        key: MethylationSiteKey,
        methylated: u64,
        unmethylated: u64,
    ) -> Result<(), String> {
        if let Some(report) = &mut self.cx_report {
            report.write_site(key, methylated, unmethylated)?;
        }
        if key.context != CytosineContext::Cg {
            return Ok(());
        }
        if let Some(report) = &mut self.cpg_report {
            report.write_site(key, methylated, unmethylated)?;
        }
        if let Some(merged) = &mut self.merged_coverage {
            merged.write_site(key, methylated, unmethylated)?;
        }
        let Some(coverage) = &mut self.coverage else {
            return Ok(());
        };
        let Some(percent) = CoveragePercent::new(methylated, unmethylated) else {
            return Ok(());
        };
        let contig = self.contigs.get(key.contig_id)?;
        // Evidence construction bounds the coordinate to this contig.
        let coordinate = key.reference_coordinate + 1;
        coverage.write_row(format_args!(
            "{}\t{}\t{}\t{}\t{}\t{}",
            contig.name, coordinate, coordinate, percent, methylated, unmethylated
        ))
    }
}

struct CoveragePercent {
    methylated: u64,
    depth: NonZeroU64,
}

impl CoveragePercent {
    fn new(methylated: u64, unmethylated: u64) -> Option<Self> {
        Some(Self {
            methylated,
            depth: NonZeroU64::new(methylated + unmethylated)?,
        })
    }
}

impl fmt::Display for CoveragePercent {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let depth = u128::from(self.depth.get());
        let scaled = (u128::from(self.methylated) * 100_000_000 + depth / 2) / depth;
        write!(f, "{}.{:06}", scaled / 1_000_000, scaled % 1_000_000)
    }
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
    fn coverage_percentage_skips_empty_sites_and_rounds_half_up() {
        assert!(CoveragePercent::new(0, 0).is_none());
        for (methylated, unmethylated, expected) in [
            (0, 1, "0.000000"),
            (1, 0, "100.000000"),
            (2, 1, "66.666667"),
            (1, 200_000_000, "0.000000"),
            (1, 199_999_999, "0.000001"),
            (199_999_999, 1, "100.000000"),
            (u64::MAX / 2, u64::MAX / 2 + 1, "50.000000"),
        ] {
            let percent = CoveragePercent::new(methylated, unmethylated).unwrap();
            assert_eq!(percent.to_string(), expected);
        }
    }

    #[test]
    fn damaged_staged_rows_are_never_published() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("coverage.gz");
        for damage in 0..3 {
            let mut writer =
                TableWriter::create(&path, 6, 0, &Capacity::new(64 << 10).unwrap()).unwrap();
            writer.write_row(format_args!("abc")).unwrap();
            writer.write_row(format_args!("def")).unwrap();
            let TableSink::Deferred { rows, .. } = &mut writer.encoder else {
                panic!()
            };
            rows.flush().unwrap();
            let file = rows.file.get_mut();
            match damage {
                0 => file.set_len(4).unwrap(),
                1 => file.write_all(b"ghi\n").unwrap(),
                _ => {
                    file.rewind().unwrap();
                    file.write_all(b"x").unwrap();
                }
            }
            assert!(writer.finish().is_err());
            assert!(!path.exists());
            assert!(!partial_path(&path).exists());
        }
    }

    #[test]
    fn multithreaded_table_writer_drops_cleanly_and_removes_partial_file() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("methylation.CX_report.txt.gz");
        let partial = partial_path(&path);
        let memory = Capacity::new(32 * 1024 * 1024).unwrap();

        {
            let mut writer = TableWriter::create(&path, 6, 4, &memory).unwrap();
            assert!(partial.exists());
            for i in 0..5000_u64 {
                writer
                    .write_row(format_args!("chr1\t{}\t+\t1\t0\tCG\tCGA", i + 1))
                    .unwrap();
            }
            // Drop without calling finish() to simulate a mid-stream failure.
        }

        assert!(
            !partial.exists(),
            "partial file must be removed after writer drop"
        );
        assert!(!path.exists(), "final file must not exist on failure");
        assert!(!partial_path(&path).exists());
    }
}
