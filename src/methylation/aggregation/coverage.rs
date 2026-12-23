use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::num::NonZeroU64;
use std::path::{Path, PathBuf};

use super::cytosine_report::{CpgReportWriter, CxReportWriter};
use super::{BismarkCoverageConfig, CoverageTarget, MethylationSiteKey, SiteAggregationError};
use crate::fragment_record::GenomicOrientation;
use crate::methylation::CytosineContext;
use crate::output::bgzf::{
    acquire_worker_memory, partition_table_threads, workers_for_background_threads, BgzfWriter,
};
use crate::reference::CanonicalReference;
use crate::runtime::digest::Sha256Writer;
use crate::runtime::memory::{MemoryBudget, MemoryCredit};

const TABLE_ROW_BUFFER_BYTES: usize = 64 * 1024;
const TABLE_IO_BUFFER_BYTES: usize = 64 * 1024;

#[derive(Clone, Debug)]
pub(crate) struct TableStats {
    pub(crate) path: PathBuf,
    pub(crate) sha256: [u8; 32],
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

/// A BGZF-compressed gzip table and the statistics of what it holds.
pub(super) struct TableWriter {
    path: PathBuf,
    partial_path: PathBuf,
    encoder: BgzfWriter<BufWriter<Sha256Writer<File>>>,
    row_buf: Vec<u8>,
    rows: u64,
    _worker_credit: Option<MemoryCredit>,
    // Declared last so `encoder` is dropped (joining background threads and
    // closing the file) before `partial_path` is removed on error.
    partial_guard: PartialFileGuard,
}

impl TableWriter {
    pub(super) fn create(
        path: &Path,
        compression_level: u32,
        background_threads: usize,
        memory: &MemoryBudget,
        headroom_bytes: usize,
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
        let desired_workers = workers_for_background_threads(background_threads);
        let (worker_count, worker_credit) =
            acquire_worker_memory(memory, desired_workers, false, headroom_bytes);
        let encoder = BgzfWriter::new(
            BufWriter::with_capacity(TABLE_IO_BUFFER_BYTES, Sha256Writer::new(file)),
            compression_level.min(9),
            worker_count,
            false,
        )
        .map_err(|source| io_error("create cytosine BGZF", &partial, source))?;
        Ok(Self {
            path: path.to_owned(),
            partial_path: partial,
            encoder,
            row_buf: Vec::with_capacity(TABLE_ROW_BUFFER_BYTES + 256),
            rows: 0,
            _worker_credit: worker_credit,
            partial_guard,
        })
    }

    pub(super) fn write_row(&mut self, row: std::fmt::Arguments<'_>) -> Result<(), String> {
        self.row_buf
            .write_fmt(row)
            .map_err(|error| format!("format cytosine output {}: {error}", self.path.display()))?;
        self.row_buf.push(b'\n');
        self.rows += 1;
        if self.row_buf.len() >= TABLE_ROW_BUFFER_BYTES {
            self.flush_row_buf()?;
        }
        Ok(())
    }

    fn flush_row_buf(&mut self) -> Result<(), String> {
        if self.row_buf.is_empty() {
            return Ok(());
        }
        self.encoder
            .write_all(&self.row_buf)
            .map_err(|error| format!("write cytosine output {}: {error}", self.path.display()))?;
        self.row_buf.clear();
        Ok(())
    }

    pub(super) fn path(&self) -> &Path {
        &self.path
    }

    pub(super) fn finish(mut self) -> Result<TableStats, SiteAggregationError> {
        if !self.row_buf.is_empty() {
            self.encoder
                .write_all(&self.row_buf)
                .map_err(|source| io_error("write cytosine output", &self.partial_path, source))?;
            self.row_buf.clear();
        }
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
            .get_ref()
            .sync_all()
            .map_err(|source| io_error("sync cytosine output", &self.partial_path, source))?;
        let sha256 = writer.digest();
        drop(writer);
        fs::rename(&self.partial_path, &self.path)
            .map_err(|source| io_error("publish cytosine output", &self.path, source))?;
        self.partial_guard.disarm();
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
        write_coverage_row(
            &mut self.table,
            &contig.name,
            start + 1,
            start + 2,
            methylated,
            unmethylated,
            depth,
        )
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
    pub(super) cx_report: Option<TableStats>,
    pub(super) cpg_report: Option<TableStats>,
    pub(super) merged_coverage: Option<TableStats>,
}

pub(super) struct CoverageWriter<'a> {
    coverage: Option<TableWriter>,
    cx_report: Option<CxReportWriter<'a>>,
    cpg_report: Option<CpgReportWriter<'a>>,
    merged_coverage: Option<MergedCoverageWriter<'a>>,
    reference: &'a CanonicalReference,
    target: CoverageTarget,
    records_written: u64,
}

impl<'a> CoverageWriter<'a> {
    pub(super) fn create(
        reference: &'a CanonicalReference,
        config: &BismarkCoverageConfig,
        output_threads: usize,
        memory: &MemoryBudget,
        headroom_bytes: usize,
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
        let level = config.compression_level.min(9);
        let cx_report = config
            .cx_report_path
            .as_deref()
            .map(|report_path| {
                CxReportWriter::create(
                    report_path,
                    reference,
                    level,
                    cx_threads,
                    memory,
                    headroom_bytes,
                )
            })
            .transpose()?;
        let cpg_report = config
            .cpg_report_path
            .as_deref()
            .map(|report_path| {
                CpgReportWriter::create(
                    report_path,
                    reference,
                    level,
                    cpg_threads,
                    memory,
                    headroom_bytes,
                )
            })
            .transpose()?;
        let coverage = config
            .coverage_path
            .as_deref()
            .map(|path| TableWriter::create(path, level, cov_threads, memory, headroom_bytes))
            .transpose()?;
        let merged_coverage = config
            .merged_coverage_path
            .as_deref()
            .map(|report_path| {
                Ok::<_, SiteAggregationError>(MergedCoverageWriter {
                    table: TableWriter::create(
                        report_path,
                        level,
                        merged_threads,
                        memory,
                        headroom_bytes,
                    )?,
                    reference,
                    pending: None,
                })
            })
            .transpose()?;
        Ok(Self {
            coverage,
            cx_report,
            cpg_report,
            merged_coverage,
            reference,
            target: config.target,
            records_written: 0,
        })
    }

    pub(super) fn finish(self) -> Result<CoverageStats, SiteAggregationError> {
        let digest = self
            .coverage
            .map(|table| table.finish().map(|stats| stats.sha256))
            .transpose()?;
        let cx_report = self.cx_report.map(CxReportWriter::finish).transpose()?;
        let cpg_report = self.cpg_report.map(CpgReportWriter::finish).transpose()?;
        let merged_coverage = self
            .merged_coverage
            .map(MergedCoverageWriter::finish)
            .transpose()?;
        Ok(CoverageStats {
            records_written: self.records_written,
            digest,
            cx_report,
            cpg_report,
            merged_coverage,
        })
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
        let denominator = methylated + unmethylated;
        let Some(denominator) = NonZeroU64::new(denominator) else {
            return Ok(());
        };
        self.records_written += 1;
        let Some(coverage) = &mut self.coverage else {
            return Ok(());
        };
        let contig = self
            .reference
            .contig_by_internal_id(key.contig_id)
            .map_err(|error| error.to_string())?;
        // Evidence construction bounds the coordinate to this contig.
        let coordinate = key.reference_coordinate + 1;
        write_coverage_row(
            coverage,
            &contig.name,
            coordinate,
            coordinate,
            methylated,
            unmethylated,
            denominator,
        )
    }
}

fn write_coverage_row(
    table: &mut TableWriter,
    contig: &str,
    start: u64,
    end: u64,
    methylated: u64,
    unmethylated: u64,
    depth: NonZeroU64,
) -> Result<(), String> {
    let denominator = u128::from(depth.get());
    let scaled = (u128::from(methylated) * 100_000_000 + denominator / 2) / denominator;
    table.write_row(format_args!(
        "{contig}\t{start}\t{end}\t{}.{:06}\t{methylated}\t{unmethylated}",
        scaled / 1_000_000,
        scaled % 1_000_000
    ))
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
    fn coverage_rows_keep_six_decimal_places_and_round_half_up() {
        use std::io::Read;

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("coverage.gz");
        let memory = MemoryBudget::new(1024 * 1024).unwrap();
        let mut table = TableWriter::create(&path, 6, 0, &memory, 0).unwrap();
        for (methylated, depth) in [
            (0, 1),
            (1, 1),
            (2, 3),
            (1, 200_000_001),
            (1, 200_000_000),
            (199_999_999, 200_000_000),
            (u64::MAX / 2, u64::MAX),
        ] {
            write_coverage_row(
                &mut table,
                "chr1",
                1,
                2,
                methylated,
                depth - methylated,
                NonZeroU64::new(depth).unwrap(),
            )
            .unwrap();
        }
        table.finish().unwrap();
        let mut rows = String::new();
        flate2::read::MultiGzDecoder::new(File::open(path).unwrap())
            .read_to_string(&mut rows)
            .unwrap();
        assert_eq!(
            rows,
            concat!(
                "chr1\t1\t2\t0.000000\t0\t1\n",
                "chr1\t1\t2\t100.000000\t1\t0\n",
                "chr1\t1\t2\t66.666667\t2\t1\n",
                "chr1\t1\t2\t0.000000\t1\t200000000\n",
                "chr1\t1\t2\t0.000001\t1\t199999999\n",
                "chr1\t1\t2\t100.000000\t199999999\t1\n",
                "chr1\t1\t2\t50.000000\t9223372036854775807\t9223372036854775808\n",
            )
        );
    }

    #[test]
    fn multithreaded_table_writer_drops_cleanly_and_removes_partial_file() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("methylation.CX_report.txt.gz");
        let partial = partial_path(&path);
        let memory = MemoryBudget::new(32 * 1024 * 1024).unwrap();

        {
            let mut writer = TableWriter::create(&path, 6, 4, &memory, 0).unwrap();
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
        assert_eq!(memory.snapshot().current_bytes, 0);
        assert!(memory.snapshot().peak_bytes <= memory.limit_bytes());
    }
}
