use std::error::Error;
use std::fmt;
use std::io;
use std::path::{Path, PathBuf};

use crate::fragment::adapters::MateAdapter;
use crate::fragment::{AdapterCandidateSource, FragmentInterpreter};
use crate::fragment_record::AnalysisMode;
use crate::fragment_record::{
    AdapterCandidateSummary, EvidenceRole, FragmentEndIntervals, MoleculeGroupingPolicy,
    RunSemanticCatalog, SourceCatalogEntry,
};
use crate::input::{FastqInput, LibraryId, ReadRole, SampleId, SampleLibraryAssignment};
use crate::mapper::policy::ProductionMappingPolicy;
use crate::mapper::production::runtime_config;
use crate::mapper::runtime::{run_captured_records, MapperRunContext};
use crate::output::bam::BamOptions;
use crate::reference::CanonicalReference;
use crate::runtime::budget::{resolve_memory_budget, MemoryPlan};
use crate::runtime::external_sort::{ExternalSortConfig, SpillDiskTracker};
use crate::runtime::publish::StagedDir;
use crate::search::{SearchError, SearchIndex, SearchSpace};
const DEFAULT_COMPRESSION_LEVEL: u32 = 6;

#[derive(Debug, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub enum OutputKind {
    Bam,
    Coverage,
    Pat,
    MergedCoverage,
    CpgReport,
    CxReport,
    FragmentLengthMethylation,
}

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct Outputs(u8);

impl Outputs {
    pub fn insert(&mut self, kind: OutputKind) -> bool {
        let bit = 1 << (kind as u8);
        let inserted = self.0 & bit == 0;
        self.0 |= bit;
        inserted
    }

    pub fn contains(self, kind: OutputKind) -> bool {
        self.0 & (1 << (kind as u8)) != 0
    }

    pub(crate) fn has_methylation(self) -> bool {
        self.0 & !(1 << (OutputKind::Bam as u8)) != 0
    }
}

impl FromIterator<OutputKind> for Outputs {
    fn from_iter<T: IntoIterator<Item = OutputKind>>(iter: T) -> Self {
        let mut outputs = Self::default();
        for kind in iter {
            outputs.insert(kind);
        }
        outputs
    }
}

#[derive(Debug, Default, Clone, Copy)]
pub struct OutputRequest {
    pub emit: Option<Outputs>,
    pub ignore: Option<crate::fragment_record::EndLengthArg>,
    pub ignore_3p: Option<crate::fragment_record::EndLengthArg>,
    pub end_3p: Option<crate::fragment_record::End3p>,
    pub mbias_report: bool,
    pub grouping_override: Option<MoleculeGroupingPolicy>,
}

impl OutputRequest {
    pub(crate) fn grouping(self, original: MoleculeGroupingPolicy) -> MoleculeGroupingPolicy {
        self.grouping_override.unwrap_or(original)
    }

    pub(crate) fn wants_bam(self) -> bool {
        self.emit
            .is_none_or(|outputs| outputs.contains(OutputKind::Bam))
    }

    pub(super) fn resolve(self, mode: AnalysisMode) -> Result<Outputs, String> {
        let dna = mode == AnalysisMode::Dna;
        if dna && (self.ignore.is_some() || self.ignore_3p.is_some() || self.end_3p.is_some()) {
            return Err(
                "--ignore, --ignore-3p and --end-3p require a methylation fragment artifact"
                    .to_owned(),
            );
        }
        if let Some(outputs) = self.emit {
            if dna && outputs.has_methylation() {
                return Err("only bam can be written for a DNA library".to_owned());
            }
            return Ok(outputs);
        }
        let mut outputs = Outputs::default();
        outputs.insert(OutputKind::Bam);
        if !dna {
            outputs.insert(OutputKind::Coverage);
        }
        Ok(outputs)
    }
}

pub use crate::fragment_record::EndLengths;

pub struct AnalysisRunRequest {
    pub mode: AnalysisMode,
    pub reference: PathBuf,
    pub input: FastqInput,
    pub output: PathBuf,
    pub adapter_r1: Option<String>,
    pub adapter_r2: Option<String>,
    pub read_group: Option<String>,
    pub sample: Option<String>,
    pub library: Option<String>,
    pub threads: Option<usize>,
    pub memory_bytes: Option<u64>,
    pub temp_dir: Option<PathBuf>,
    pub end_intervals: FragmentEndIntervals,
    pub max_mate_gap: u64,
    pub outputs: OutputRequest,
    pub bam: BamOptions,
    pub save_fragments: bool,
}

#[derive(Debug)]
pub struct AnalysisRunError(String);

impl AnalysisRunError {
    fn new(message: impl Into<String>) -> Self {
        Self(message.into())
    }
}

impl fmt::Display for AnalysisRunError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl Error for AnalysisRunError {}

pub(super) fn external_sort_config(root: PathBuf) -> ExternalSortConfig {
    ExternalSortConfig {
        temp_root: root,
        // Molecules, BAM records and methylation rows can coexist. Leave
        // a fourth share for merge heads, record decoding and codecs.
        run_budget_divisor: 4,
        merge_fan_in: 8,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MethDirectionality {
    Directional,
    Pbat,
    NonDirectional,
}

pub(super) enum RequestedAdapter {
    Known,
    None,
    Sequence(Vec<u8>),
}

impl RequestedAdapter {
    pub(super) fn candidates(&self) -> MateAdapter<'_> {
        match self {
            Self::Known => MateAdapter::Known,
            Self::None => MateAdapter::None,
            Self::Sequence(value) => MateAdapter::Sequence(value),
        }
    }
}

pub(super) fn normalize_adapter(
    option: &str,
    value: Option<&str>,
) -> Result<RequestedAdapter, String> {
    let Some(value) = value else {
        return Ok(RequestedAdapter::Known);
    };
    if value.eq_ignore_ascii_case("none") {
        return Ok(RequestedAdapter::None);
    }
    if value.is_empty()
        || !value
            .bytes()
            .all(|b| crate::fragment::adapters::is_adapter_base(b.to_ascii_uppercase()))
    {
        return Err(format!(
            "{option}: expected a nonempty A/C/G/T sequence or none"
        ));
    }
    Ok(RequestedAdapter::Sequence(
        value.to_ascii_uppercase().into_bytes(),
    ))
}

pub(super) struct OpenedMapping {
    pub reference: CanonicalReference,
    pub indexes: Vec<SearchIndex>,
    pub runtime: crate::mapper::runtime::RuntimeConfig,
    pub threads: usize,
    pub streaming_bytes: usize,
    pub with_indexes: usize,
    pub without_indexes: usize,
}

pub(super) fn open_mapping(
    root: &Path,
    mode: AnalysisMode,
    threads: Option<usize>,
    budget: u64,
    max_mate_gap: u64,
) -> Result<OpenedMapping, String> {
    let available = std::thread::available_parallelism().map_or(1, usize::from);
    let threads = threads.unwrap_or(available).min(available);
    if threads == 0 {
        return Err("threads must be greater than zero".to_owned());
    }
    let selected: &[SearchSpace] = if mode == AnalysisMode::Dna {
        &[SearchSpace::Dna]
    } else {
        &[SearchSpace::C2t, SearchSpace::G2a]
    };
    let (reference, working) =
        CanonicalReference::open_budgeted(root, selected, budget).map_err(|e| e.to_string())?;
    let indexes = selected
        .iter()
        .map(|&space| SearchIndex::open(root, space, reference.reference_id()))
        .collect::<Result<Vec<_>, _>>()
        .map_err(|error| match error {
            SearchError::Invalid(reason) => format!(
                "{reason}. Run `citlali prepare` on the original FASTA in a new output directory."
            ),
            error => error.to_string(),
        })?;
    let production = ProductionMappingPolicy::for_reference(
        mode,
        reference.contigs().iter().map(|c| c.base_length).sum(),
    );
    let (runtime, streaming_bytes) =
        runtime_config(production, max_mate_gap, threads, working.with_indexes)?;
    Ok(OpenedMapping {
        reference,
        indexes,
        runtime,
        threads,
        streaming_bytes,
        with_indexes: working.with_indexes,
        without_indexes: working.without_indexes,
    })
}

pub(super) fn make_catalog(
    mode: AnalysisMode,
    reference: &CanonicalReference,
    source: &crate::input::IdentifiedInputSource,
    read_group: Option<String>,
    end_intervals: FragmentEndIntervals,
    molecule_grouping: MoleculeGroupingPolicy,
    adapters: AdapterCandidateSource<'_>,
) -> Result<RunSemanticCatalog, String> {
    let mut entry = SourceCatalogEntry::from_identified_source(source, end_intervals);
    entry.read_group = read_group;
    entry.molecule_grouping = molecule_grouping;
    for role in ReadRole::ALL {
        if role == ReadRole::R2 && !source.input_source().has_r2() {
            continue;
        }
        adapters.for_each_candidate(role, |name, sequence| {
            entry.adapter_candidates.push(AdapterCandidateSummary {
                role: EvidenceRole::from(role),
                name: name.to_owned(),
                sequence: String::from_utf8(sequence.to_vec()).expect("validated adapter sequence"),
            });
        });
    }
    RunSemanticCatalog::new(reference.reference_id(), mode, vec![entry]).map_err(|e| e.to_string())
}

pub(super) fn fragment_interpreter(
    adapters: AdapterCandidateSource<'_>,
    ends: FragmentEndIntervals,
) -> FragmentInterpreter<'_> {
    FragmentInterpreter::new_with_source(adapters)
        .with_primer_lengths(ends.trim.0)
        .with_trim_lengths_3p(ends.trim_3p.0, ends.end_3p)
}

pub fn execute_run(
    request: AnalysisRunRequest,
) -> Result<crate::workflow::WorkflowSummary, AnalysisRunError> {
    execute_run_inner(request).map_err(AnalysisRunError::new)
}

fn execute_run_inner(
    request: AnalysisRunRequest,
) -> Result<crate::workflow::WorkflowSummary, String> {
    let products = request.outputs.resolve(request.mode)?;
    if products.contains(OutputKind::FragmentLengthMethylation) {
        return Err("--emit fragment-length-methylation is only supported by export".to_owned());
    }
    let adapters_r1 = normalize_adapter("--adapter1", request.adapter_r1.as_deref())?;
    let adapters_r2 = normalize_adapter("--adapter2", request.adapter_r2.as_deref())?;
    let adapters =
        AdapterCandidateSource::PerMate([adapters_r1.candidates(), adapters_r2.candidates()]);
    let memory = resolve_memory_budget(request.memory_bytes)?;
    let OpenedMapping {
        reference,
        indexes,
        runtime,
        threads,
        streaming_bytes,
        without_indexes,
        ..
    } = open_mapping(
        &request.reference,
        request.mode,
        request.threads,
        memory.budget_bytes,
        request.max_mate_gap,
    )?;
    #[cfg(feature = "diagnostics")]
    crate::diagnostics::set_contigs(&reference);
    let end_intervals = request.end_intervals;
    let mut assignment = SampleLibraryAssignment::new(SampleId::new(1), LibraryId::new(1));
    if let Some(sample) = request.sample {
        assignment = assignment.with_sample_label(sample);
    }
    if let Some(library) = request.library {
        assignment = assignment.with_library_label(library);
    }
    let source = request.input.source(1).with_sample_library(assignment);
    let catalog = make_catalog(
        request.mode,
        &reference,
        &source,
        request.read_group,
        end_intervals,
        request.outputs.grouping(MoleculeGroupingPolicy::Coordinate),
        adapters,
    )?
    .with_max_mate_gap(request.max_mate_gap);
    let interpreter = fragment_interpreter(adapters, end_intervals);
    publish(
        &request.output,
        request.temp_dir.as_deref(),
        memory,
        without_indexes,
        threads,
        request.outputs,
        request.save_fragments,
        |config, spill_tracker, archive_complete| {
            let reference = &reference;
            super::run(
                reference,
                &catalog,
                config,
                (request.bam, products),
                spill_tracker,
                streaming_bytes,
                archive_complete,
                move |sink| {
                    let context = MapperRunContext {
                        scratch_dir: &config.temp_root,
                        interpreter,
                        mode: request.mode,
                        reference,
                        index: &indexes,
                    };
                    run_captured_records(vec![source], context, runtime, sink)
                        .map_err(|error| error.to_string())
                },
            )
        },
    )
}

// Both commands publish the same set of files together. A failed replay
// leaves neither a partial result nor a path that prevents retrying it.
#[allow(clippy::too_many_arguments)]
fn publish(
    output: &Path,
    temp_dir: Option<&Path>,
    memory: MemoryPlan,
    memory_bytes: usize,
    output_threads: usize,
    outputs: OutputRequest,
    save_fragments: bool,
    produce: impl FnOnce(
        &super::WorkflowOutputConfig,
        &SpillDiskTracker,
        &mut bool,
    ) -> Result<super::WorkflowSummary, String>,
) -> Result<super::WorkflowSummary, String> {
    let mut staged = StagedDir::create(output, ".citlali-run-").map_err(|e| {
        if e.kind() == io::ErrorKind::AlreadyExists {
            format!("output already exists: {}", output.display())
        } else {
            e.to_string()
        }
    })?;
    let scratch = tempfile::Builder::new()
        .prefix(".citlali-sort-")
        .tempdir_in(temp_dir.unwrap_or(staged.parent()))
        .map_err(|e| e.to_string())?;
    let temp_root = scratch.path().to_owned();
    let config = super::WorkflowOutputConfig {
        bam_sort: external_sort_config(temp_root.join("bam-sort")),
        meth_sort: external_sort_config(temp_root.join("meth-sort")),
        root: staged.path().to_owned(),
        temp_root,
        compression_level: DEFAULT_COMPRESSION_LEVEL,
        output_threads: output_threads.max(1),
        memory_bytes,
        outputs,
        save_fragments,
    };
    let mut archive_complete = false;
    let result = produce(&config, &SpillDiskTracker::new(), &mut archive_complete).and_then(
        |mut summary| {
            scratch.close().map_err(|e| e.to_string())?;
            summary.execution_summary.memory = Some(memory);
            set_published_paths(&mut summary.execution_summary, output, save_fragments);
            crate::report::write_reports(staged.path(), &summary)?;
            staged
                .try_publish()
                .map_err(|e| format!("publish output {}: {e}", output.display()))?;
            Ok(summary)
        },
    );
    result.map_err(|error| {
        if archive_complete {
            recover_completed_archive(
                error,
                &super::archive_path(staged.path()),
                output,
                staged.parent(),
            )
        } else {
            error
        }
    })
}

fn set_published_paths(
    execution: &mut super::ExecutionReport,
    output: &Path,
    save_fragments: bool,
) {
    let paths = [
        &mut execution.bam,
        &mut execution.bam_index,
        &mut execution.coverage,
    ];
    let saved_artifact = save_fragments.then_some(&mut execution.artifact);
    for path in paths.into_iter().chain(saved_artifact).flatten() {
        // These products are named files directly inside the stage. An export's
        // input artifact is not a product and retains its original path.
        *path = output.join(path.file_name().expect("staged output has a filename"));
    }
    if let Some(pat) = &mut execution.pat {
        pat.path = output.join(pat.path.file_name().expect("staged PAT filename"));
        pat.index_path = output.join(pat.index_path.file_name().expect("staged CSI filename"));
    }
    for table in [
        &mut execution.cx_report,
        &mut execution.cpg_report,
        &mut execution.merged_coverage,
    ]
    .into_iter()
    .flatten()
    {
        table.path = output.join(table.path.file_name().expect("staged cytosine filename"));
    }
}

fn recover_completed_archive(
    error: String,
    archive: &Path,
    output: &Path,
    parent: &Path,
) -> String {
    use crate::fragment_record::artifact::EXTENSION;

    // The stage is already a sibling of output. Never replace an earlier
    // recovery, even if another run claims the same name concurrently.
    for n in 0..=u32::MAX {
        if crate::runtime::cancel::check().is_err() {
            return error;
        }
        let suffix = if n == 0 {
            format!("recovered.{EXTENSION}")
        } else {
            format!("recovered-{n}.{EXTENSION}")
        };
        let destination = output.with_added_extension(suffix);
        // Linking the sealed file publishes it without a copy or a
        // check-then-rename race. Dropping the stage removes its old name.
        let recovered = match std::fs::hard_link(archive, &destination) {
            Ok(()) => destination,
            Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
            Err(link_error) => match recover_in_new_directory(archive, parent) {
                Ok(path) => path,
                Err(move_error) => return format!(
                    "{error}\nCould not recover the completed fragment archive: hard link: {link_error}; move to a new directory: {move_error}"
                ),
            },
        };
        let _ = crate::runtime::publish::sync_directory(parent);
        return format!(
            "{error}\nRecovered completed fragment archive: {}\nTo regenerate outputs, use its path as ARCHIVE: citlali export -r REFERENCE -o NEW_OUTPUT -- ARCHIVE\nTo match the original outputs, repeat any options supported by export, such as --emit, --no-mbias or --platform.",
            recovered.display()
        );
    }
    error
}

// Some filesystems can rename a file but cannot make a hard link (e.g. exFAT).
// Claim a private sibling directory atomically, then move the sealed file into
// the empty directory; an unrelated file is never replaced.
fn recover_in_new_directory(archive: &Path, parent: &Path) -> io::Result<PathBuf> {
    let recovery = tempfile::Builder::new()
        .prefix("citlali-recovered-")
        .tempdir_in(parent)?;
    let path = super::archive_path(recovery.path());
    std::fs::rename(archive, &path)?;
    let _ = crate::runtime::publish::sync_directory(recovery.path());
    let _ = recovery.keep();
    Ok(path)
}

#[allow(clippy::too_many_arguments)]
pub fn execute_export(
    reference_path: &Path,
    artifact: &Path,
    output: PathBuf,
    threads: Option<usize>,
    memory: Option<u64>,
    temp_dir: Option<&Path>,
    outputs: OutputRequest,
    options: BamOptions,
) -> Result<crate::workflow::WorkflowSummary, AnalysisRunError> {
    let available = std::thread::available_parallelism().map_or(1, usize::from);
    let output_threads = threads.unwrap_or(available).min(available);
    if output_threads == 0 {
        return Err(AnalysisRunError::new("threads must be greater than zero"));
    }
    let memory = resolve_memory_budget(memory).map_err(AnalysisRunError::new)?;
    let (reference, working) =
        CanonicalReference::open_budgeted(reference_path, &[], memory.budget_bytes)
            .map_err(|error| AnalysisRunError::new(error.to_string()))?;
    publish(
        &output,
        temp_dir,
        memory,
        working.without_indexes,
        output_threads,
        outputs,
        false,
        |config, spill_tracker, _| {
            super::export_inner(artifact, &reference, config, options, spill_tracker, true)
        },
    )
    .map_err(AnalysisRunError::new)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn recovery_directory_preserves_the_archive_without_a_hard_link() {
        let root = tempfile::tempdir().unwrap();
        let mut recovered = Vec::new();
        for payload in [b"first".as_slice(), b"second"] {
            let stage = tempfile::tempdir_in(root.path()).unwrap();
            let archive = super::super::archive_path(stage.path());
            std::fs::write(&archive, payload).unwrap();
            let path = recover_in_new_directory(&archive, root.path()).unwrap();
            assert!(!archive.exists());
            recovered.push(path);
        }
        assert_ne!(recovered[0], recovered[1]);
        assert_eq!(std::fs::read(&recovered[0]).unwrap(), b"first");
        assert_eq!(std::fs::read(&recovered[1]).unwrap(), b"second");
    }

    #[test]
    fn failed_recovery_preserves_the_original_error_without_an_export_hint() {
        let dir = tempfile::tempdir().unwrap();
        let error = recover_completed_archive(
            "original output error".into(),
            &dir.path().join("unavailable"),
            &dir.path().join("out"),
            dir.path(),
        );
        assert!(error.starts_with("original output error\nCould not recover"));
        assert!(!error.contains("citlali export"));
        assert_eq!(dir.path().read_dir().unwrap().count(), 0);
    }
}
