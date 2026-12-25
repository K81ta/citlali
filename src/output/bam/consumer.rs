//! BAM consumer for owned FragmentRecord streams.
use std::fs;
use std::path::{Path, PathBuf};

use noodles_sam::alignment::record::Flags;

use crate::fragment_record::{AnalysisMode, FragmentRecord, LibraryMetadata, RunSemanticCatalog};
use crate::output::bgzf::{acquire_worker_memory, workers_for_background_threads};
use crate::reference::CanonicalReference;
use crate::runtime::external_sort::{ExternalSorter, SpillDiskTracker};
use crate::runtime::memory::MemoryBudget;

use super::index::CSI_MIN_SHIFT;
use super::projection::project_record_fragment;
use super::sort_record::{BamDuplicateState, BamProjectedRecord, BamProjectedRecordCodec};
use super::writer::{hts_base_bytes, BamWriter, HTS_INDEX_CROSSING_RESERVATION_BYTES};
use super::{choose_index_kind, io_error, BamIndexKind, BamOutputConfig, BamOutputError};
#[derive(Debug, Clone)]
pub struct BamOutputStats {
    pub records: u64,
    pub mapped_records: u64,
    pub path: PathBuf,
    pub index_path: PathBuf,
    pub bam_sha256: [u8; 32],
    pub index_sha256: [u8; 32],
}

#[derive(Clone, Copy)]
pub(crate) enum BamInput {
    Fastq,
    Archive,
}

#[derive(Clone, Copy)]
struct ValidationContext {
    input: BamInput,
    methylation: bool,
}

impl ValidationContext {
    fn advice(self, repair: &str) -> String {
        let status = match self.input {
            BamInput::Fastq => "The run stopped before publishing a fragment archive.",
            BamInput::Archive => "The saved fragment archive is unchanged.",
        };
        let coverage = if self.methylation {
            " To write coverage without BAM, use --emit coverage."
        } else {
            ""
        };
        format!("{status} {repair}{coverage}")
    }
}

/// Projects records without the state of the ordered consumer.
#[derive(Clone, Copy)]
pub(crate) struct BamProjector<'a> {
    reference: &'a CanonicalReference,
    projection: super::BamProjection,
    validation: ValidationContext,
}

impl BamProjector<'_> {
    pub(crate) fn project(
        &self,
        record: &FragmentRecord,
    ) -> Result<Vec<BamProjectedRecord>, BamOutputError> {
        let name = record.qname.as_slice();
        // SAM reserves '*' for an unavailable name, not a template identity.
        if !(1..=254).contains(&name.len())
            || name == b"*"
            || name.iter().any(|&b| !b.is_ascii_graphic() || b == b'@')
        {
            return Err(BamOutputError::Projection(format!(
                r#"invalid BAM read name "{}" at fragment {}: expected 1..=254 graphic ASCII bytes other than '@'; '*' is reserved. {}"#,
                name.escape_ascii(),
                record.ordinal.saturating_add(1),
                self.validation
                    .advice("Correct the FASTQ read names and map again to get BAM.")
            )));
        }
        project_record_fragment(record, self.reference, self.projection)
            .map_err(BamOutputError::Projection)
    }
}

pub struct BamConsumer<'a> {
    reference: &'a CanonicalReference,
    library: &'a LibraryMetadata,
    config: BamOutputConfig,
    coordinate_sorter: ExternalSorter<'a, BamProjectedRecord, BamProjectedRecordCodec>,
    memory: &'a MemoryBudget,
    index_kind: BamIndexKind,
    hts_bytes: usize,
    validation: ValidationContext,
}

impl<'a> BamConsumer<'a> {
    pub fn new(
        reference: &'a CanonicalReference,
        catalog: &'a RunSemanticCatalog,
        input: BamInput,
        config: BamOutputConfig,
        memory: &'a MemoryBudget,
        spill_tracker: &'a SpillDiskTracker,
    ) -> Result<Self, BamOutputError> {
        validate_config(&config)?;
        validate_reference_identity(catalog, reference)?;
        let validation = ValidationContext {
            input,
            methylation: catalog.analysis_mode() != AnalysisMode::Dna,
        };
        let library = catalog.library();
        for (tag, option, value) in [
            ("ID", "--rg", library.read_group.as_deref()),
            ("SM", "--sample", library.sample_label.as_deref()),
            ("LB", "--library", library.library_label.as_deref()),
        ] {
            if value.is_some_and(|s| s.is_empty() || !s.bytes().all(|b| (b' '..=b'~').contains(&b)))
            {
                let field = match input {
                    BamInput::Fastq => format!("{option} ({tag})"),
                    BamInput::Archive => format!("saved @RG {tag}"),
                };
                let advice = validation.advice(&format!(
                    "Map the FASTQs with a printable ASCII value for {option} to get BAM."
                ));
                return Err(BamOutputError::Configuration(format!(
                    "{field} must be nonempty printable ASCII for BAM output. {advice}"
                )));
            }
        }
        let index_kind = choose_index_kind(reference)
            .map_err(|error| BamOutputError::Configuration(error.to_string()))?;
        let coordinate_sorter = ExternalSorter::new(
            BamProjectedRecordCodec,
            &config.external_sort,
            memory,
            spill_tracker,
        )?;
        Ok(Self {
            reference,
            library,
            config,
            coordinate_sorter,
            memory,
            index_kind,
            hts_bytes: hts_base_bytes(reference, index_kind)?,
            validation,
        })
    }

    pub(crate) fn projector(&self) -> BamProjector<'a> {
        BamProjector {
            reference: self.reference,
            projection: self.config.options.projection,
            validation: self.validation,
        }
    }

    pub(crate) fn push_projected(
        &mut self,
        projected: Vec<BamProjectedRecord>,
        duplicate: bool,
        state: BamDuplicateState,
    ) -> Result<(), BamOutputError> {
        for mut projected in projected {
            if duplicate {
                projected.record.flag |= Flags::DUPLICATE.bits();
            }
            projected.duplicate_state = state;
            let record = &projected.record;
            if record.mapped() {
                let start = i64::from(record.pos);
                let end = record.index_end()?;
                if start >> CSI_MIN_SHIFT != (end - 1) >> CSI_MIN_SHIFT {
                    self.hts_bytes = self
                        .hts_bytes
                        .checked_add(HTS_INDEX_CROSSING_RESERVATION_BYTES)
                        .ok_or_else(|| {
                            BamOutputError::Configuration(
                                "HTS memory reservation overflow".to_owned(),
                            )
                        })?;
                }
            }
            self.coordinate_sorter.push(projected)?;
        }
        Ok(())
    }

    pub(crate) fn in_memory_finish_bytes(&self) -> Option<usize> {
        self.coordinate_sorter
            .is_in_memory()
            .then_some(self.hts_bytes)
    }

    pub(crate) fn finish_with_threads(
        mut self,
        output_threads: usize,
        staged: bool,
    ) -> Result<BamOutputStats, BamOutputError> {
        let output_threads = output_threads.min(self.config.output_threads.max(1)).max(1);
        let index_path = index_path_for(&self.config.bam_path, self.index_kind);
        let partials = (!staged).then(|| {
            (
                partial_path(&self.config.bam_path),
                partial_path(&index_path),
            )
        });
        let (bam_write, index_write) = partials.as_ref().map_or(
            (self.config.bam_path.as_path(), index_path.as_path()),
            |(bam, index)| (bam.as_path(), index.as_path()),
        );
        reject_existing_outputs(&[&self.config.bam_path, &index_path])?;
        if !staged {
            reject_existing_outputs(&[bam_write, index_write])?;
        }
        let _hts_credit = self.coordinate_sorter.reserve_for_sink(self.hts_bytes)?;
        let desired_workers = workers_for_background_threads(output_threads.saturating_sub(1));
        let sort_headroom = self.coordinate_sorter.spilled_finish_headroom_bytes();
        let (worker_count, _worker_credit) =
            acquire_worker_memory(self.memory, desired_workers, true, sort_headroom);
        let mut writer = match BamWriter::create(
            bam_write,
            self.reference,
            self.library,
            self.config.compression_level,
            worker_count,
            self.index_kind,
            self.config.options.platform,
        ) {
            Ok(writer) => writer,
            Err(error) => {
                cleanup_paths(&[bam_write]);
                return Err(error);
            }
        };
        if let Err(error) = self.coordinate_sorter.finish(|record| {
            writer
                .write_record(record)
                .map_err(|error| error.to_string())
        }) {
            drop(writer);
            cleanup_paths(&[bam_write, index_write]);
            return Err(error.into());
        }
        let written = match writer.finish(index_write) {
            Ok(value) => value,
            Err(error) => {
                cleanup_paths(&[bam_write, index_write]);
                return Err(error);
            }
        };
        if !staged {
            if let Err(source) = fs::rename(bam_write, &self.config.bam_path) {
                cleanup_paths(&[bam_write, index_write]);
                return Err(io_error("publish BAM", &self.config.bam_path, source));
            }
            if let Err(source) = fs::rename(index_write, &index_path) {
                cleanup_paths(&[index_write]);
                return Err(io_error("publish BAM index", &index_path, source));
            }
        }
        Ok(BamOutputStats {
            records: written.records,
            mapped_records: written.mapped_records,
            path: self.config.bam_path,
            index_path,
            bam_sha256: written.bam_sha256,
            index_sha256: written.index_sha256,
        })
    }
}

fn validate_reference_identity(
    catalog: &RunSemanticCatalog,
    reference: &CanonicalReference,
) -> Result<(), BamOutputError> {
    if catalog.reference_identity() != reference.reference_id() {
        return Err(BamOutputError::Configuration(format!(
            "source catalog reference {} differs from BAM reference {}",
            catalog.reference_identity(),
            reference.reference_id()
        )));
    }
    Ok(())
}

fn validate_config(config: &BamOutputConfig) -> Result<(), BamOutputError> {
    if config.bam_path.file_name().is_none() {
        return Err(BamOutputError::Configuration(
            "bam_path must name a file".to_owned(),
        ));
    }
    if config.compression_level > 9 {
        return Err(BamOutputError::Configuration(
            "compression_level must be in 0..=9".to_owned(),
        ));
    }
    Ok(())
}

fn reject_existing_outputs(paths: &[&Path]) -> Result<(), BamOutputError> {
    for path in paths {
        if path.exists() {
            return Err(BamOutputError::Configuration(format!(
                "refusing to replace existing output {}",
                path.display()
            )));
        }
    }
    Ok(())
}

fn cleanup_paths(paths: &[&Path]) {
    for path in paths {
        let _ = fs::remove_file(path);
    }
}

fn partial_path(path: &Path) -> PathBuf {
    let mut name = path.file_name().unwrap_or_default().to_os_string();
    name.push(".partial");
    path.with_file_name(name)
}

fn index_path_for(bam_path: &Path, kind: BamIndexKind) -> PathBuf {
    let mut name = bam_path.file_name().unwrap_or_default().to_os_string();
    name.push(".");
    name.push(kind.extension());
    bam_path.with_file_name(name)
}
