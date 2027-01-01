use std::error::Error;
use std::fmt;
use std::io;
use std::path::{Path, PathBuf};

use super::ResolvedProducts;
use crate::fragment::adapters::{
    AdapterKit, AdapterSelection, Detector, MateAdapter, SelectionMode, SelectionStatus,
    DETECT_MAX_FRAGMENTS,
};
use crate::fragment::{FragmentInterpreter, ADAPTER_MIN_ALIGNED_BASES};
use crate::fragment_record::AnalysisMode;
use crate::fragment_record::{
    AdapterCandidateSummary, EvidenceRole, FragmentEndIntervals, LibraryMetadata,
    MoleculeGroupingPolicy, ReadGroupOverrides, RunSemanticCatalog, SamPlatform,
};
use crate::input::{FastqInput, ReadRole};
use crate::mapper::production::runtime_config;
use crate::mapper::runtime::MapperRunContext;
use crate::reference::CanonicalReference;
use crate::runtime::budget::{resolve_memory_budget, MemoryPlan};
use crate::runtime::external_sort::{ExternalSortConfig, SpillDiskTracker};
use crate::runtime::publish::{move_exclusive, sync_directory, StagedDir};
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
    pub non_conversion_filter: Option<super::NonConversionFilter>,
    pub grouping_override: Option<MoleculeGroupingPolicy>,
}

impl OutputRequest {
    pub(crate) fn grouping(self, original: MoleculeGroupingPolicy) -> MoleculeGroupingPolicy {
        self.grouping_override.unwrap_or(original)
    }

    pub(super) fn resolve(self, mode: AnalysisMode) -> Result<Outputs, String> {
        let dna = mode == AnalysisMode::Dna;
        if dna && (self.ignore.is_some() || self.ignore_3p.is_some() || self.end_3p.is_some()) {
            return Err(
                "--ignore, --ignore-3p and --end-3p require a methylation fragment artifact"
                    .to_owned(),
            );
        }
        let outputs = self.emit.unwrap_or_else(|| {
            let mut outputs = Outputs::default();
            outputs.insert(OutputKind::Bam);
            if !dna {
                outputs.insert(OutputKind::Coverage);
            }
            outputs
        });
        if self.non_conversion_filter.is_some() && (dna || !outputs.has_methylation()) {
            return Err("--filter-non-conversion requires a methylation library and at least one methylation output".into());
        }
        if dna && outputs.has_methylation() {
            return Err("only bam can be written for a DNA library".to_owned());
        }
        Ok(outputs)
    }
}

pub use crate::fragment_record::EndLengths;

pub struct AnalysisRunRequest {
    pub mode: AnalysisMode,
    pub reference: PathBuf,
    pub input: FastqInput<Vec<PathBuf>>,
    pub output: PathBuf,
    pub adapter: AdapterPreset,
    pub adapter_r1: Option<String>,
    pub adapter_r2: Option<String>,
    pub read_group: Option<String>,
    pub sample: Option<String>,
    pub library: Option<String>,
    pub platform: Option<SamPlatform>,
    pub threads: Option<usize>,
    pub memory_bytes: Option<u64>,
    pub temp_dir: Option<PathBuf>,
    pub end_intervals: FragmentEndIntervals,
    pub max_mate_gap: u64,
    pub outputs: OutputRequest,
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
    ExternalSortConfig::dedicated(root)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MethDirectionality {
    Directional,
    Pbat,
    NonDirectional,
}

impl MethDirectionality {
    pub(crate) fn name(self) -> &'static str {
        match self {
            Self::Directional => "directional",
            Self::Pbat => "pbat",
            Self::NonDirectional => "non-directional",
        }
    }

    pub(crate) fn mode(self) -> AnalysisMode {
        match self {
            Self::Directional => AnalysisMode::MethDirectional,
            Self::NonDirectional => AnalysisMode::Meth,
            Self::Pbat => AnalysisMode::MethPbat,
        }
    }
}

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub enum AdapterPreset {
    #[default]
    Auto,
    None,
    Truseq,
    Nextera,
    Mgi,
    Elevate,
}

enum Override {
    Inherit,
    Disable,
    Sequence(Vec<u8>),
}

fn normalize_adapter(option: &str, value: Option<String>) -> Result<Override, String> {
    let Some(mut value) = value else {
        return Ok(Override::Inherit);
    };
    if value.eq_ignore_ascii_case("none") {
        return Ok(Override::Disable);
    }
    value.make_ascii_uppercase();
    if value.len() < ADAPTER_MIN_ALIGNED_BASES
        || !value
            .bytes()
            .all(crate::fragment::adapters::is_adapter_base)
    {
        return Err(format!(
            "{option}: expected an A/C/G/T sequence of at least {ADAPTER_MIN_ALIGNED_BASES} bases or none"
        ));
    }
    Ok(Override::Sequence(value.into_bytes()))
}

pub(super) struct AdapterPlan {
    overrides: [Override; 2],
    mode: SelectionMode,
    preset: Option<AdapterKit>,
    paired: bool,
}

impl AdapterPlan {
    pub(super) fn new(
        preset: AdapterPreset,
        paired: bool,
        [r1, r2]: [Option<String>; 2],
    ) -> Result<Self, String> {
        let overrides = [
            normalize_adapter("--adapter1", r1)?,
            if paired {
                normalize_adapter("--adapter2", r2)?
            } else {
                Override::Disable
            },
        ];
        let (mode, preset) = if overrides.iter().all(|v| !matches!(v, Override::Inherit)) {
            let custom = overrides.iter().any(|v| matches!(v, Override::Sequence(_)));
            (
                if custom {
                    SelectionMode::Custom
                } else {
                    SelectionMode::None
                },
                None,
            )
        } else {
            match preset {
                AdapterPreset::Auto => (SelectionMode::Auto, None),
                AdapterPreset::None => (SelectionMode::None, None),
                AdapterPreset::Truseq => (SelectionMode::Preset, Some(AdapterKit::Truseq)),
                AdapterPreset::Nextera => (SelectionMode::Preset, Some(AdapterKit::Nextera)),
                AdapterPreset::Mgi => (SelectionMode::Preset, Some(AdapterKit::Mgi)),
                AdapterPreset::Elevate => (SelectionMode::Preset, Some(AdapterKit::Elevate)),
            }
        };
        Ok(Self {
            overrides,
            mode,
            preset,
            paired,
        })
    }

    pub(super) fn inherits_kit(&self) -> bool {
        self.overrides
            .iter()
            .any(|v| matches!(v, Override::Inherit))
    }

    pub(super) fn detector(&self, mode: AnalysisMode) -> Option<Detector> {
        if self.mode != SelectionMode::Auto {
            return None;
        }
        let single = match self.overrides {
            [Override::Inherit, Override::Inherit] => None,
            [Override::Inherit, _] => Some(ReadRole::R1),
            _ => Some(ReadRole::R2),
        };
        Some(Detector::new(single, mode != AnalysisMode::Dna))
    }

    pub(super) fn resolve(
        &self,
        detector: Option<Detector>,
        end: crate::fragment::End3p,
    ) -> ([MateAdapter<'_>; 2], AdapterSelection) {
        let selection = detector.map(Detector::finish).unwrap_or(AdapterSelection {
            mode: self.mode,
            status: SelectionStatus::Bypassed,
            kit: self.preset,
            sampled_fragments: 0,
            votes: Default::default(),
        });
        let adapters = self.overrides.each_ref().map(|item| match item {
            Override::Inherit => selection.kit.map_or(MateAdapter::None, MateAdapter::Kit),
            Override::Disable => MateAdapter::None,
            Override::Sequence(seq) => MateAdapter::Sequence(seq),
        });
        if selection.status == SelectionStatus::Ambiguous {
            crate::runtime::status(format_args!("warning: ambiguous adapter evidence. Automatic adapter matching is disabled for this sample."));
        } else if !self.paired
            && end == crate::fragment::End3p::Fragment
            && adapters[0] == MateAdapter::None
        {
            crate::runtime::status(format_args!("warning: no adapter selected. Single-end reads with unknown fragment ends receive no --end-3p fragment cut."));
        }
        (adapters, selection)
    }
}

pub(super) struct OpenedMapping {
    pub reference: CanonicalReference,
    pub indexes: Vec<SearchIndex>,
    pub threads: usize,
    pub with_indexes: usize,
    pub without_indexes: usize,
}

fn resolve_threads(threads: Option<usize>) -> Result<usize, String> {
    let available = std::thread::available_parallelism().map_or(1, usize::from);
    let threads = threads.unwrap_or(available).min(available);
    if threads == 0 {
        return Err("threads must be greater than zero".to_owned());
    }
    Ok(threads)
}

pub(super) fn open_mapping(
    root: &Path,
    mode: AnalysisMode,
    threads: Option<usize>,
    budget: u64,
) -> Result<OpenedMapping, String> {
    let threads = resolve_threads(threads)?;
    let selected: &[SearchSpace] = if mode == AnalysisMode::Dna {
        &[SearchSpace::Dna]
    } else {
        &[SearchSpace::C2t, SearchSpace::G2a]
    };
    let (reference, working) =
        CanonicalReference::open_budgeted(root, selected, budget).map_err(|e| e.to_string())?;
    const INDEX_STACK_BYTES: usize = 512 * 1024;
    let open = |space| SearchIndex::open(root, space, &reference);
    let indexes = if threads > 1
        && working.with_indexes >= INDEX_STACK_BYTES
        && let &[first, second] = selected
    {
        // Both Format-5 directory scans are independent. Join before
        // propagating errors so C2T still has priority over G2A.
        std::thread::scope(|scope| {
            let other = std::thread::Builder::new()
                .name("citlali-index".into())
                .stack_size(INDEX_STACK_BYTES)
                .spawn_scoped(scope, || open(second))?;
            let left = open(first);
            let right = other
                .join()
                .unwrap_or_else(|panic| std::panic::resume_unwind(panic));
            Ok(vec![left?, right?])
        })
    } else {
        selected
            .iter()
            .copied()
            .map(open)
            .collect::<Result<Vec<_>, SearchError>>()
    }
    .map_err(|error| match error {
        SearchError::Invalid(reason) => format!(
            "{reason}. Run `citlali prepare` on the original FASTA in a new output directory."
        ),
        error => error.to_string(),
    })?;
    Ok(OpenedMapping {
        reference,
        indexes,
        threads,
        with_indexes: working.with_indexes,
        without_indexes: working.without_indexes,
    })
}

pub(super) fn make_catalog(
    mode: AnalysisMode,
    reference: &CanonicalReference,
    mut entry: LibraryMetadata,
    molecule_grouping: MoleculeGroupingPolicy,
    adapters: [MateAdapter<'_>; 2],
) -> Result<RunSemanticCatalog, String> {
    entry.molecule_grouping = molecule_grouping;
    for role in ReadRole::ALL {
        if role == ReadRole::R2 && !entry.paired {
            continue;
        }
        adapters[role.index()].for_each_candidate(role, |name, sequence| {
            entry.adapter_candidates.push(AdapterCandidateSummary {
                role: EvidenceRole::from(role),
                name: name.to_owned(),
                sequence: String::from_utf8(sequence.to_vec()).expect("validated adapter sequence"),
            });
        });
    }
    RunSemanticCatalog::new(reference.reference_id(), mode, entry).map_err(|e| e.to_string())
}

pub(super) fn fragment_interpreter(
    adapters: [MateAdapter<'_>; 2],
    ends: FragmentEndIntervals,
) -> FragmentInterpreter<'_> {
    FragmentInterpreter::new(adapters)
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
    let paired = request.input.is_paired();
    let inputs = request.input.into_lanes()?;
    let products = request.outputs.resolve(request.mode)?;
    if products.contains(OutputKind::FragmentLengthMethylation) {
        return Err("--emit fragment-length-methylation is only supported by export".to_owned());
    }
    let plan = AdapterPlan::new(
        request.adapter,
        paired,
        [request.adapter_r1, request.adapter_r2],
    )?;
    let memory = resolve_memory_budget(request.memory_bytes)?;
    let OpenedMapping {
        reference,
        indexes,
        threads,
        without_indexes,
        with_indexes,
    } = open_mapping(
        &request.reference,
        request.mode,
        request.threads,
        memory.budget_bytes,
    )?;
    let (runtime, streaming_bytes) = runtime_config(request.max_mate_gap, threads, with_indexes)?;
    #[cfg(feature = "diagnostics")]
    crate::diagnostics::set_contigs(&reference)?;
    let end_intervals = request.end_intervals;
    publish(
        &request.output,
        request.temp_dir.as_deref(),
        memory,
        without_indexes,
        threads,
        request.outputs,
        request.save_fragments,
        |config, input_root, spill_tracker, completed_archive| {
            let mut input = super::prepared_run::mapping_input(inputs, runtime)?;
            let mut detector = plan.detector(request.mode);
            if let Some(detector) = &mut detector {
                input
                    .reader
                    .sample_prefix(DETECT_MAX_FRAGMENTS, input_root, |records| {
                        detector.observe(records)
                    })?;
            }
            let (adapters, selection) = plan.resolve(detector, end_intervals.end_3p);
            let catalog = make_catalog(
                request.mode,
                &reference,
                LibraryMetadata {
                    adapter_selection: Some(selection),
                    read_group: request.read_group,
                    sample_label: request.sample,
                    library_label: request.library,
                    platform: request.platform,
                    ..LibraryMetadata::new(paired, end_intervals)
                },
                request.outputs.grouping(MoleculeGroupingPolicy::Coordinate),
                adapters,
            )?
            .with_max_mate_gap(request.max_mate_gap);
            let interpreter = fragment_interpreter(adapters, end_intervals);
            let reference = &reference;
            super::run(
                reference,
                &catalog,
                ResolvedProducts {
                    config,
                    kinds: products,
                },
                spill_tracker,
                streaming_bytes,
                completed_archive,
                move |sink| {
                    let context = MapperRunContext {
                        interpreter,
                        mode: request.mode,
                        reference,
                        index: &indexes,
                    };
                    sink.map(input, context).map_err(|error| error.to_string())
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
        &Path,
        &SpillDiskTracker,
        &mut Option<PathBuf>,
    ) -> Result<super::WorkflowSummary, String>,
) -> Result<super::WorkflowSummary, String> {
    let mut staged = stage_output(output)?;
    // Each sorter creates and removes its own unique directory. Reduced QC
    // files stay open in the returned summary, so their parent must outlive
    // the private input workspace (Windows deletes them on last close).
    let sort_root = temp_dir.unwrap_or(staged.parent());
    let scratch = tempfile::Builder::new()
        .prefix(".citlali-input-")
        .tempdir_in(sort_root)
        .map_err(|e| e.to_string())?;
    // A pre-existing empty output directory must stay empty for publication.
    let sort_root = if temp_dir.is_some()
        && output.is_dir()
        && sort_root.canonicalize().map_err(|e| e.to_string())?
            == output.canonicalize().map_err(|e| e.to_string())?
    {
        staged.parent()
    } else {
        sort_root
    };
    let config = super::WorkflowOutputConfig {
        bam_sort: external_sort_config(sort_root.to_owned()),
        meth_sort: external_sort_config(sort_root.to_owned()),
        root: staged.path().to_owned(),
        temp_root: sort_root.to_owned(),
        compression_level: DEFAULT_COMPRESSION_LEVEL,
        output_threads,
        memory_bytes,
        outputs,
        save_fragments,
    };
    let mut completed_archive = None;
    let result = produce(
        &config,
        scratch.path(),
        &SpillDiskTracker::new(),
        &mut completed_archive,
    )
    .and_then(|mut summary| {
        summary.runtime.memory = Some(memory);
        crate::report::write_reports(staged.path(), &summary).map_err(|error| error.to_string())?;
        scratch.close().map_err(|e| e.to_string())?;
        publish_stage(&mut staged, output)?;
        Ok(summary)
    });
    result.map_err(|error| {
        if let Some(archive) = completed_archive {
            let message = recover_completed_archive(error, &archive, output, staged.parent());
            if !matches!(archive.try_exists(), Ok(false)) {
                staged.preserve();
                format!(
                    "{message}\nCompleted fragment archive retained at {}",
                    archive.display()
                )
            } else {
                message
            }
        } else {
            error
        }
    })
}

pub(super) fn stage_output(output: &Path) -> Result<StagedDir, String> {
    StagedDir::create(output, ".citlali-run-").map_err(|e| {
        if e.kind() == io::ErrorKind::AlreadyExists {
            format!("output already exists: {}", output.display())
        } else {
            e.to_string()
        }
    })
}

pub(super) fn publish_stage(staged: &mut StagedDir, output: &Path) -> Result<(), String> {
    staged
        .try_publish()
        .map_err(|e| format!("publish output {}: {e}", output.display()))
}

fn recover_completed_archive(
    error: String,
    archive: &Path,
    output: &Path,
    parent: &Path,
) -> String {
    use crate::fragment_record::artifact::EXTENSION;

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
        match move_exclusive(archive, &destination) {
            Ok(()) => {}
            Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
            Err(e) => {
                return format!("{error}\nCould not recover the completed fragment archive: {e}")
            }
        }
        if let Err(e) = sync_directory(parent) {
            return format!("{error}\nRecovered completed fragment archive: {}\nParent directory sync failed: {e}", destination.display());
        }
        return format!(
            "{error}\nRecovered completed fragment archive: {}\nTo regenerate outputs, use its path as ARCHIVE: citlali export -r REFERENCE -o NEW_OUTPUT -- ARCHIVE\nTo match the original outputs, repeat any options supported by export, such as --emit or --no-mbias.",
            destination.display()
        );
    }
    error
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
    read_group: ReadGroupOverrides,
) -> Result<crate::workflow::WorkflowSummary, AnalysisRunError> {
    read_group.validate().map_err(AnalysisRunError::new)?;
    let output_threads = resolve_threads(threads).map_err(AnalysisRunError::new)?;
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
        |config, _, spill_tracker, _| {
            super::export_staged(artifact, &reference, config, read_group, spill_tracker)
        },
    )
    .map_err(AnalysisRunError::new)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn filtering_requires_a_methylation_product_even_for_empty_library_requests() {
        let outputs = OutputRequest {
            emit: Some(Outputs::default()),
            non_conversion_filter: Some(Default::default()),
            ..Default::default()
        };
        assert!(outputs.resolve(AnalysisMode::Meth).is_err());
    }

    #[test]
    fn concurrent_index_open_preserves_conversion_order_and_errors() {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("ref.fa");
        let root = dir.path().join("ref");
        std::fs::write(&fasta, ">chr1\nACGTTGCAACGTACGTTGCAACGT\n").unwrap();
        crate::reference::prepare_reference(&fasta, &root).unwrap();
        let open = |threads| open_mapping(&root, AnalysisMode::Meth, Some(threads), 256 << 20);
        for threads in [1, 2] {
            let mapping = open(threads).unwrap();
            assert_eq!(mapping.indexes[0].space(), SearchSpace::C2t);
            assert_eq!(mapping.indexes[1].space(), SearchSpace::G2a);
        }
        // A bad second directory must fail the whole open. When both are
        // corrupt the first error must still be reported deterministically.
        let g2a = crate::search::index_path(&root, SearchSpace::G2a);
        let mut bytes = std::fs::read(&g2a).unwrap();
        bytes[crate::search::meth::HEADER_BYTES] = 1;
        std::fs::write(g2a, bytes).unwrap();
        let check_error = |expected: &str| {
            let serial = open(1).err().unwrap();
            assert!(serial.contains(expected), "{serial}");
            assert_eq!(serial, open(2).err().unwrap());
        };
        check_error("directory endpoints");
        let c2t = crate::search::index_path(&root, SearchSpace::C2t);
        let mut bytes = std::fs::read(&c2t).unwrap();
        bytes[0] = 0;
        std::fs::write(c2t, bytes).unwrap();
        check_error("index magic");
    }

    #[test]
    fn worker_preparation_error_discards_the_staged_archive() {
        let dir = tempfile::tempdir().unwrap();
        let at = |name: &str| dir.path().join(name);
        std::fs::write(at("ref.fa"), ">chr1\nACGTTGCAACGTACGTTGCAACGT\n").unwrap();
        std::fs::write(at("input.fq"), "@single\nACGTTGCA\n+\nIIIIIIII\n").unwrap();
        crate::reference::prepare_reference(&at("ref.fa"), &at("ref")).unwrap();
        let budget = resolve_memory_budget(Some(256 << 20)).unwrap();
        let mode = AnalysisMode::Dna;
        let mapping = open_mapping(&at("ref"), mode, Some(2), budget.budget_bytes).unwrap();
        let (runtime, streaming_bytes) =
            runtime_config(1000, mapping.threads, mapping.with_indexes).unwrap();
        // Exercise the real preparation failure before any frame can be published.
        // A normal CLI request derives these two layouts from the same input.
        let catalog = RunSemanticCatalog::new(
            mapping.reference.reference_id(),
            mode,
            LibraryMetadata::new(true, Default::default()),
        )
        .unwrap();
        let error = publish(
            &at("out"),
            None,
            budget,
            mapping.without_indexes,
            mapping.threads,
            OutputRequest::default(),
            true,
            |config, _, tracker, complete| {
                crate::workflow::run(
                    &mapping.reference,
                    &catalog,
                    ResolvedProducts {
                        config,
                        kinds: Outputs::default(),
                    },
                    tracker,
                    streaming_bytes,
                    complete,
                    |sink| {
                        sink.map(
                            crate::workflow::prepared_run::mapping_input(
                                vec![FastqInput::single(at("input.fq"))],
                                runtime,
                            )?,
                            MapperRunContext {
                                interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
                                mode,
                                reference: &mapping.reference,
                                index: &mapping.indexes,
                            },
                        )
                        .map_err(|error| error.to_string())
                    },
                )
            },
        )
        .unwrap_err();
        assert!(
            error.contains("record layout differs from the library layout"),
            "{error}"
        );
        assert!(!at("out").exists());
        assert!(!at("out.recovered.citlali-fragments").exists());
        assert!(dir.path().read_dir().unwrap().all(|entry| {
            !entry
                .unwrap()
                .file_name()
                .to_string_lossy()
                .starts_with(".citlali-")
        }));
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
