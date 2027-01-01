//! BAM consumer for owned FragmentRecord streams.
use std::path::{Path, PathBuf};

use crate::fragment_record::{AnalysisMode, FragmentRecord, LibraryMetadata, RunSemanticCatalog};
use crate::output::bgzf::workers_for_background_threads;
use crate::reference::CanonicalReference;
use crate::runtime::external_sort::{ExternalSorter, SpillDiskTracker};
use crate::runtime::memory::Capacity;

use super::duplicate_states::DuplicateStates;
use super::projection::{project_and_encode_with_scratch, BamProjectionScratch};
use super::sort_record::{BamRecord, BamRecordCodec};
use super::writer::{read_group_id, BamWriter};
use super::{choose_index_kind, BamIndexKind, BamOutputConfig, BamOutputError};
#[derive(Debug, Clone)]
pub struct BamOutputStats {
    pub records: u64,
    pub mapped_records: u64,
    pub path: PathBuf,
    pub index_path: PathBuf,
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
        self.project_with_scratch(
            record,
            &mut BamProjectionScratch::default(),
            Capacity::new(64 << 20).unwrap(),
        )
    }

    pub(crate) fn project_with_scratch(
        &self,
        record: &FragmentRecord<impl std::ops::Deref<Target = [u8]>>,
        scratch: &mut BamProjectionScratch,
        capacity: Capacity,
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
        scratch.admit(record, self.reference, self.read_group, capacity)?;
        project_and_encode_with_scratch(record, self.reference, self.read_group, scratch)
    }
}

pub struct BamConsumer<'a> {
    reference: &'a CanonicalReference,
    library: &'a LibraryMetadata,
    config: BamOutputConfig,
    coordinate_sorter: ExternalSorter<'a, BamRecord, BamRecordCodec>,
    sort: Capacity,
    duplicates: Capacity,
    output: Capacity,
    tracker: &'a SpillDiskTracker,
    /// The number of fragments that have arrived.
    fragments: u64,
    index_kind: BamIndexKind,
    validation: ValidationContext,
}

impl<'a> BamConsumer<'a> {
    #[cfg(test)]
    pub fn new(
        reference: &'a CanonicalReference,
        catalog: &'a RunSemanticCatalog,
        input: BamInput,
        config: BamOutputConfig,
        memory: &Capacity,
        spill_tracker: &'a SpillDiskTracker,
    ) -> Result<Self, BamOutputError> {
        let part = Capacity::new(memory.limit_bytes() / 3)?;
        Self::new_with_capacity(
            reference,
            catalog,
            input,
            config,
            &part,
            part,
            part,
            spill_tracker,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub fn new_with_capacity(
        reference: &'a CanonicalReference,
        catalog: &'a RunSemanticCatalog,
        input: BamInput,
        config: BamOutputConfig,
        memory: &Capacity,
        duplicates: Capacity,
        output: Capacity,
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
            ExternalSorter::new(BamRecordCodec, &config.external_sort, memory, spill_tracker)?
                .in_background(config.output_threads > 1);
        Ok(Self {
            reference,
            library,
            config,
            coordinate_sorter,
            sort: *memory,
            duplicates,
            output,
            tracker: spill_tracker,
            fragments: 0,
            index_kind,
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
            self.fragments =
                self.fragments
                    .max(record.ordinal.checked_add(1).ok_or_else(|| {
                        BamOutputError::Projection("BAM fragment ordinal overflow".into())
                    })?);
            self.coordinate_sorter.push(record)?;
        }
        Ok(())
    }

    /// Wait for a sorted run that is still being written.
    pub(crate) fn collect_run(&mut self) -> Result<(), BamOutputError> {
        Ok(self.coordinate_sorter.collect_run()?)
    }

    /// A table for the states of all fragments that have arrived.
    pub(crate) fn duplicate_states(&mut self) -> Result<DuplicateStates<'a>, BamOutputError> {
        DuplicateStates::new(
            self.fragments,
            self.duplicates,
            &self.config.external_sort,
            self.tracker,
        )
    }

    pub(crate) fn finish_with_threads(
        self,
        output_threads: usize,
        mut states: DuplicateStates<'a>,
    ) -> Result<BamOutputStats, BamOutputError> {
        let output_threads = output_threads.min(self.config.output_threads.max(1)).max(1);
        let bam_path = &self.config.bam_path;
        let index_path = index_path_for(bam_path, self.index_kind);
        // The workflow owns the staging directory. Exclusive opens arbitrate
        // races and only its owner can discard an unpublished directory.
        for path in [bam_path, &index_path] {
            crate::runtime::publish::require_absent(path)
                .map_err(|e| super::io_error("check destination", path, e))?;
        }
        let desired_workers = workers_for_background_threads(output_threads.saturating_sub(1));
        let open = || {
            BamWriter::create(
                bam_path,
                self.reference,
                self.library,
                self.config.compression_level,
                desired_workers,
                self.output,
                self.index_kind,
            )
        };
        let writer = if let Some(ordinals) = states.join.take() {
            let replay = super::join::Replay::prepare(
                self.coordinate_sorter,
                *ordinals,
                &self.config.external_sort,
                self.tracker,
                self.sort,
                self.duplicates,
                self.output,
            )?;
            let mut writer = open()?;
            replay.write(|record, state| {
                writer
                    .write_record(record, state)
                    .map_err(|e| e.to_string())
            })?;
            writer
        } else {
            let mut writer = open()?;
            self.coordinate_sorter.finish_borrowed(|_, _, payload| {
                let record = BamRecord::decode(payload)?;
                writer
                    .write_record(&record, states.get(record.ordinal))
                    .map_err(|e| e.to_string())
            })?;
            writer
        };
        drop(states);
        let written = writer.finish(&index_path)?;
        Ok(BamOutputStats {
            records: written.records,
            mapped_records: written.mapped_records,
            path: self.config.bam_path,
            index_path,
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

fn index_path_for(bam_path: &Path, kind: BamIndexKind) -> PathBuf {
    let mut name = bam_path.file_name().unwrap_or_default().to_os_string();
    name.push(".");
    name.push(kind.extension());
    bam_path.with_file_name(name)
}
