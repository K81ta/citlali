//! BAM consumer for owned FragmentRecord streams.
use std::fs;
use std::path::{Path, PathBuf};

use crate::fragment_record::{AnalysisMode, FragmentRecord, LibraryMetadata, RunSemanticCatalog};
use crate::output::bgzf::{acquire_worker_memory, workers_for_background_threads};
use crate::reference::CanonicalReference;
use crate::runtime::external_sort::{ExternalSorter, SpillDiskTracker};
use crate::runtime::memory::MemoryBudget;

use super::duplicate_states::DuplicateStates;
use super::projection::{project_and_encode_with_scratch, BamProjectionScratch};
use super::sort_record::{BamRecord, BamRecordCodec};
use super::writer::{hts_base_bytes, read_group_id, BamWriter};
use super::{choose_index_kind, BamIndexKind, BamOutputConfig, BamOutputError};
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

/// Projects and encodes records without the state of the ordered consumer.
#[derive(Clone, Copy)]
pub(crate) struct BamProjector<'a> {
    reference: &'a CanonicalReference,
    read_group: &'a str,
    validation: ValidationContext,
}

impl BamProjector<'_> {
    #[cfg(test)]
    pub(crate) fn project(
        &self,
        record: &FragmentRecord,
    ) -> Result<Vec<BamRecord>, BamOutputError> {
        self.project_with_scratch(record, &mut BamProjectionScratch::default())
    }

    pub(crate) fn project_with_scratch(
        &self,
        record: &FragmentRecord<impl std::ops::Deref<Target = [u8]>>,
        scratch: &mut BamProjectionScratch,
    ) -> Result<Vec<BamRecord>, BamOutputError> {
        let name: &[u8] = &record.qname;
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
        project_and_encode_with_scratch(record, self.reference, self.read_group, scratch)
    }
}

pub struct BamConsumer<'a> {
    reference: &'a CanonicalReference,
    library: &'a LibraryMetadata,
    config: BamOutputConfig,
    coordinate_sorter: ExternalSorter<'a, BamRecord, BamRecordCodec>,
    memory: &'a MemoryBudget,
    /// The number of fragments that have arrived.
    fragments: u64,
    index_kind: BamIndexKind,
    hts_bytes: usize,
    decode_bytes: usize,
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
        if let Some((tag, option)) = library.invalid_read_group_field() {
            let (field, repair) = match input {
                BamInput::Fastq => (
                    format!("{option} ({tag})"),
                    format!("Map the FASTQs with a printable ASCII value for {option} to get BAM."),
                ),
                BamInput::Archive => (
                    format!("saved @RG {tag}"),
                    format!("Give a printable ASCII value for {option} to get BAM."),
                ),
            };
            return Err(BamOutputError::Configuration(format!(
                "{field} must be nonempty printable ASCII for BAM output. {}",
                validation.advice(&repair)
            )));
        }
        let index_kind = choose_index_kind(reference)
            .map_err(|error| BamOutputError::Configuration(error.to_string()))?;
        let coordinate_sorter =
            ExternalSorter::new(BamRecordCodec, &config.external_sort, memory, spill_tracker)?;
        Ok(Self {
            reference,
            library,
            config,
            coordinate_sorter,
            memory,
            fragments: 0,
            index_kind,
            decode_bytes: 0,
            hts_bytes: hts_base_bytes(reference, index_kind)?,
            validation,
        })
    }

    pub(crate) fn projector(&self) -> BamProjector<'a> {
        BamProjector {
            reference: self.reference,
            read_group: read_group_id(self.library),
            validation: self.validation,
        }
    }

    /// Takes the records of each fragment, in the order of the input.
    pub(crate) fn push(&mut self, records: Vec<BamRecord>) -> Result<(), BamOutputError> {
        for record in records {
            self.decode_bytes = self.decode_bytes.max(record.decode_bytes());
            self.fragments = record.ordinal + 1;
            self.coordinate_sorter.push(record)?;
        }
        Ok(())
    }

    /// A table for the states of all fragments that have arrived.
    pub(crate) fn duplicate_states(&mut self) -> Result<DuplicateStates, BamOutputError> {
        let bytes = usize::try_from(DuplicateStates::bytes(self.fragments)).map_err(|_| {
            BamOutputError::Configuration("duplicate state table exceeds usize".to_owned())
        })?;
        let credit = self.coordinate_sorter.reserve_for_sink(bytes)?;
        Ok(DuplicateStates::new(bytes, credit))
    }

    pub(crate) fn in_memory_finish_bytes(&self) -> Option<usize> {
        self.coordinate_sorter
            .is_in_memory()
            .then_some(self.hts_bytes.saturating_add(self.decode_bytes))
    }

    pub(crate) fn finish_with_threads(
        mut self,
        output_threads: usize,
        states: DuplicateStates,
    ) -> Result<BamOutputStats, BamOutputError> {
        let output_threads = output_threads.min(self.config.output_threads.max(1)).max(1);
        let bam_path = &self.config.bam_path;
        let index_path = index_path_for(bam_path, self.index_kind);
        reject_existing_outputs(&[bam_path, &index_path])?;
        let _hts_credit = self.coordinate_sorter.reserve_for_sink(self.hts_bytes)?;
        // The borrowed sorter payload and the mutable row (including ZD)
        // coexist. Reserve the largest row before optional BGZF workers.
        let decode_credit = self.coordinate_sorter.reserve_for_sink(self.decode_bytes)?;
        let desired_workers = workers_for_background_threads(output_threads.saturating_sub(1));
        let sort_headroom = self.coordinate_sorter.spilled_finish_headroom_bytes();
        let (worker_count, _worker_credit) =
            acquire_worker_memory(self.memory, desired_workers, true, sort_headroom);
        let mut writer = match BamWriter::create(
            bam_path,
            self.reference,
            self.library,
            self.config.compression_level,
            worker_count,
            self.index_kind,
        ) {
            Ok(writer) => writer,
            Err(error) => {
                cleanup_paths(&[bam_path]);
                return Err(error);
            }
        };
        let mut record = BamRecord {
            bytes: Vec::with_capacity(decode_credit.bytes()),
            ..Default::default()
        };
        if let Err(error) = self.coordinate_sorter.finish_borrowed(|_, _, payload| {
            record.decode_into(payload)?;
            let state = states.get(record.ordinal);
            writer
                .write_record(&mut record, state)
                .map_err(|error| error.to_string())
        }) {
            drop(writer);
            cleanup_paths(&[bam_path, &index_path]);
            return Err(error.into());
        }
        let written = match writer.finish(&index_path) {
            Ok(value) => value,
            Err(error) => {
                cleanup_paths(&[bam_path, &index_path]);
                return Err(error);
            }
        };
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

fn index_path_for(bam_path: &Path, kind: BamIndexKind) -> PathBuf {
    let mut name = bam_path.file_name().unwrap_or_default().to_os_string();
    name.push(".");
    name.push(kind.extension());
    bam_path.with_file_name(name)
}
