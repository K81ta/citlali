//! One-pass FragmentRecord workflow shared by normal runs and artifact export.
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::thread;
use std::time::Instant;

use command::{OutputKind, OutputRequest, Outputs};
use contigs::ContigTally;

mod contigs;
mod fragment_qc;
mod parallel_export;
mod prepared_run;

use crate::fragment_record::artifact::{
    ArtifactMetadata, ArtifactReader, ArtifactWriter, EXTENSION, FORMAT_VERSION,
};
use crate::fragment_record::{
    AnalysisMode, FragmentRecord, MappingSummary, MoleculeGroupingPolicy, ReadGroupOverrides,
    RunSemanticCatalog,
};
use crate::mapper::runtime::RuntimeStats;
use crate::methylation::aggregation::{
    BismarkCoverageConfig, EvidenceBuilder, MolecularMethylationConsumer,
};
pub use crate::molecule::MoleculeSummary;
use crate::molecule::{Grouping, MoleculeConsumer, Prepared};
use crate::output::bam::BamInput;
use crate::output::{BamConsumer, BamOutputConfig, BamProjector, DuplicateStates};
use crate::reference::{CanonicalReference, ARTIFACT_FORMAT_VERSION};
pub use crate::runtime::budget::MemoryPlan;
use crate::runtime::digest::hex_lower;
use crate::runtime::external_sort::{ExternalSortConfig, SpillDiskTracker};
use crate::runtime::memory::MemoryBudget;

#[derive(Debug, Clone)]
pub struct WorkflowOutputConfig {
    pub root: PathBuf,
    pub temp_root: PathBuf,
    pub bam_sort: ExternalSortConfig,
    pub meth_sort: ExternalSortConfig,
    pub compression_level: u32,
    pub output_threads: usize,
    pub memory_bytes: usize,
    pub outputs: OutputRequest,
    pub save_fragments: bool,
}

pub use crate::report::{ExecutionReport, MappingReport, SampleLibraryReport, WorkflowSummary};

/// Both commands write under the stage, but all product reports name the
/// published files. An export's input archive never goes through this registry.
struct ResolvedProducts<'a> {
    config: &'a WorkflowOutputConfig,
    output: &'a Path,
    kinds: Outputs,
}

impl ResolvedProducts<'_> {
    fn archive(&self) -> Option<PathBuf> {
        self.config
            .save_fragments
            .then(|| self.config.root.join(format!("mapping.{EXTENSION}")))
    }

    /// PAT resolves its own data and index names under the supplied root.
    fn staged(&self, kind: OutputKind) -> Option<PathBuf> {
        if !self.kinds.contains(kind) {
            return None;
        }
        let root = &self.config.root;
        let name = match kind {
            OutputKind::Bam => "alignments.bam",
            OutputKind::Coverage => "methylation.cov.gz",
            OutputKind::Pat => return Some(root.clone()),
            OutputKind::CxReport => "methylation.CX_report.txt.gz",
            OutputKind::CpgReport => "methylation.CpG_report.txt.gz",
            OutputKind::MergedCoverage => "methylation.merged_CpG.cov.gz",
            OutputKind::FragmentLengthMethylation => "methylation.fragment-length.tsv",
        };
        Some(root.join(name))
    }

    fn published(&self, staged: &Path) -> PathBuf {
        self.output.join(
            staged
                .strip_prefix(&self.config.root)
                .expect("product is inside the stage"),
        )
    }

    fn bam_config(&self) -> Option<BamOutputConfig> {
        Some(BamOutputConfig {
            bam_path: self.staged(OutputKind::Bam)?,
            external_sort: self.config.bam_sort.clone(),
            compression_level: self.config.compression_level,
            output_threads: self.config.output_threads.max(1),
        })
    }

    fn coverage_config(&self) -> Option<BismarkCoverageConfig> {
        if !self.kinds.has_methylation() {
            return None;
        }
        let mut coverage = BismarkCoverageConfig::cpg(self.staged(OutputKind::Coverage));
        coverage.pat_root = self.staged(OutputKind::Pat);
        coverage.cx_report_path = self.staged(OutputKind::CxReport);
        coverage.cpg_report_path = self.staged(OutputKind::CpgReport);
        coverage.merged_coverage_path = self.staged(OutputKind::MergedCoverage);
        coverage.fragment_length_methylation_path =
            self.staged(OutputKind::FragmentLengthMethylation);
        coverage.mbias_report = self.config.outputs.mbias_report;
        coverage.compression_level = self.config.compression_level;
        coverage.output_threads = self.config.output_threads.max(1);
        Some(coverage)
    }
}

struct DownstreamConsumers<'a> {
    fragment_lengths: BTreeMap<u64, u64>,
    fragment_qc: fragment_qc::Counts,
    contigs: ContigTally<'a>,
    molecule: Option<MoleculeConsumer<'a>>,
    bam: Option<BamConsumer<'a>>,
    meth: Option<MolecularMethylationConsumer<'a>>,
    strands: Option<crate::report::BisulfiteStrandCounts>,
}

/// The parts of the consumers that prepare a record before its ordered push.
#[derive(Clone, Copy)]
struct Preparer<'a> {
    grouping: Grouping,
    bam: Option<BamProjector<'a>>,
    count_strands: bool,
}

struct PreparedRecord {
    /// Only of a mapped fragment.
    fragment_length: Option<u64>,
    fragment_qc: fragment_qc::Bins,
    contig: Option<Option<u64>>,
    strand: Option<strands::BisulfiteStrand>,
    rows: Prepared,
}

impl Preparer<'_> {
    fn prepare(
        &self,
        record: &FragmentRecord<impl std::ops::Deref<Target = [u8]>>,
        scratch: &mut crate::output::bam::BamProjectionScratch,
    ) -> Result<PreparedRecord, String> {
        let mut rows = Prepared::default();
        if let Some(bam) = self.bam {
            rows.bam = bam
                .project_with_scratch(record, scratch)
                .map_err(|error| error.to_string())?;
        }
        Ok(PreparedRecord {
            fragment_qc: fragment_qc::Bins::prepare(record)?,
            fragment_length: record
                .physical
                .fragment_length
                .filter(|_| record.state() == crate::fragment_record::MappingState::Mapped),
            contig: contigs::contig_of(record),
            strand: if self.count_strands {
                strands::BisulfiteStrand::vote(record)
            } else {
                None
            },
            rows,
        })
    }
}

impl PreparedRecord {
    fn with_grouping(mut self, mut rows: Prepared) -> Self {
        rows.bam = self.rows.bam;
        self.rows = rows;
        self
    }
}

impl<'a> DownstreamConsumers<'a> {
    fn preparer(&self) -> Preparer<'a> {
        Preparer {
            grouping: self
                .molecule
                .as_ref()
                .map(MoleculeConsumer::grouping)
                .unwrap_or_default(),
            bam: self.bam.as_ref().map(BamConsumer::projector),
            count_strands: self.strands.is_some(),
        }
    }

    fn push_batch(
        &mut self,
        records: Vec<PreparedRecord>,
        counts: Option<EvidenceBuilder<'a>>,
    ) -> Result<(), String> {
        if let (Some(meth), Some(counts)) = (&mut self.meth, counts) {
            meth.builder().join(counts)?;
        }
        records
            .into_iter()
            .try_for_each(|row| self.push_prepared(row))
    }

    fn push_prepared(&mut self, prepared: PreparedRecord) -> Result<(), String> {
        crate::runtime::cancel::check()?;
        if let Some(bp) = prepared.fragment_length {
            *self.fragment_lengths.entry(bp).or_default() += 1;
        }
        self.fragment_qc.add(prepared.fragment_qc);
        self.contigs.add(prepared.contig);
        if let (Some(strands), Some(vote)) = (&mut self.strands, prepared.strand) {
            strands.observe(vote);
        }
        let mut rows = prepared.rows;
        if let Some(bam) = &mut self.bam {
            bam.push(std::mem::take(&mut rows.bam))
                .map_err(|error| error.to_string())?;
        }
        match &mut self.molecule {
            Some(molecule) => molecule.push(rows, self.meth.as_mut()),
            None => Ok(()),
        }
    }
}

fn make_consumers<'a>(
    reference: &'a CanonicalReference,
    catalog: &'a RunSemanticCatalog,
    products: &ResolvedProducts<'_>,
    bam_input: BamInput,
    memory: &'a MemoryBudget,
    spill_tracker: &'a SpillDiskTracker,
) -> Result<DownstreamConsumers<'a>, String> {
    let config = products.config;
    let requested = &config.outputs;
    let source = catalog.library();
    let saved = source.end_intervals;
    let apply = |flag: &str, requested: Option<crate::fragment_record::EndLengthArg>, saved| {
        requested.map_or(Ok(saved), |v| {
            v.for_input(source.paired)
                .map_err(|e| format!("{flag}: {e}"))
        })
    };
    let applied = crate::fragment_record::FragmentEndIntervals {
        ignore: apply("--ignore", requested.ignore, saved.ignore)?,
        ignore_3p: apply("--ignore-3p", requested.ignore_3p, saved.ignore_3p)?,
        ..saved
    };
    let contigs = ContigTally::new(reference, memory)?;
    let bam = products
        .bam_config()
        .map(|bam| BamConsumer::new(reference, catalog, bam_input, bam, memory, spill_tracker))
        .transpose()
        .map_err(|error| error.to_string())?;
    let meth = if let Some(coverage) = products.coverage_config() {
        Some(MolecularMethylationConsumer::new(
            reference,
            coverage,
            applied,
            requested.end_3p.unwrap_or(saved.end_3p),
            &config.meth_sort,
            memory,
            spill_tracker,
        )?)
    } else {
        None
    };
    let policy = requested.grouping(source.molecule_grouping);
    let molecule = if meth.is_some() || policy == MoleculeGroupingPolicy::Coordinate {
        let mut grouping_sort = config.bam_sort.clone();
        grouping_sort.temp_root = config.temp_root.join("molecule-sort");
        Some(MoleculeConsumer::new(
            policy,
            grouping_sort,
            memory,
            spill_tracker,
        )?)
    } else {
        None
    };
    Ok(DownstreamConsumers {
        fragment_lengths: BTreeMap::new(),
        fragment_qc: fragment_qc::Counts::new(source.paired),
        contigs,
        molecule,
        bam,
        meth,
        strands: (catalog.analysis_mode() != AnalysisMode::Dna).then(Default::default),
    })
}

fn timed<T, E>(finish: impl FnOnce() -> Result<T, E>) -> Result<(T, u64), E> {
    let start = Instant::now();
    let stats = finish()?;
    Ok((
        stats,
        start.elapsed().as_millis().min(u128::from(u64::MAX)) as u64,
    ))
}

#[allow(clippy::too_many_arguments)]
fn finalize(
    run: Option<&RuntimeStats>,
    artifact: Option<PathBuf>,
    mut mapping_summary: MappingReport,
    consumers: DownstreamConsumers<'_>,
    memory: &MemoryBudget,
    spill_tracker: &SpillDiskTracker,
    products: &ResolvedProducts<'_>,
    started: Instant,
) -> Result<WorkflowSummary, String> {
    let elapsed_ms = || started.elapsed().as_millis().min(u128::from(u64::MAX)) as u64;
    let streaming_wall_time_ms = elapsed_ms();
    let DownstreamConsumers {
        fragment_lengths,
        fragment_qc,
        contigs,
        molecule,
        mut bam,
        mut meth,
        strands,
    } = consumers;
    mapping_summary.fragment_lengths = fragment_lengths.into();
    mapping_summary.fragment_mapq = fragment_qc.mapq;
    mapping_summary.outer_5p_spans = fragment_qc.spans;
    mapping_summary.bisulfite_strands = strands;
    let (molecule_summary, duplicates) = if let Some(molecule) = molecule {
        let (summary, duplicates) = molecule.finish(bam.as_mut(), meth.as_mut())?;
        (Some(summary), duplicates)
    } else {
        (None, DuplicateStates::default())
    };
    let grouped_ms = elapsed_ms();
    let methylation_settings = meth.as_ref().map(MolecularMethylationConsumer::settings);
    const OUTPUT_STACK_BYTES: usize = 1024 * 1024;
    // Mapping workers have joined; reuse the whole requested budget for output.
    let output_threads = products.config.output_threads.max(1);
    let parallel = output_threads > 1;
    // With both sorts in memory, only the BAM sink can still request
    // additional credit. Leave it room when admitting the extra stack.
    let bam_in_memory_bytes = bam.as_ref().and_then(BamConsumer::in_memory_finish_bytes);
    let stack = if parallel
        && meth
            .as_ref()
            .is_some_and(MolecularMethylationConsumer::finishes_in_memory)
        && let Some(bytes) = bam_in_memory_bytes
        && bytes.saturating_add(OUTPUT_STACK_BYTES) <= memory.limit_bytes()
    {
        memory
            .try_acquire_now(OUTPUT_STACK_BYTES, bytes)
            .map_err(|error| error.to_string())?
    } else {
        None
    };
    let (meth_threads, bam_threads, meth_headroom_bytes) = if stack.is_some() {
        // BAM and methylation finalize concurrently: split the thread budget so
        // combined active threads stay within `output_threads`.
        let bam_share = (output_threads / 2).max(1);
        let meth_share = (output_threads - bam_share).max(1);
        (meth_share, bam_share, bam_in_memory_bytes.unwrap_or(0))
    } else {
        // Sequential finalization: each stage gets the full thread budget.
        (output_threads, output_threads, 0)
    };
    let finish_meth = || {
        meth.map(|meth| timed(|| meth.finish_with_threads(meth_threads, meth_headroom_bytes)))
            .transpose()
    };
    let finish_bam = || {
        bam.map(|bam| timed(|| bam.finish_with_threads(bam_threads, duplicates)))
            .transpose()
            .map_err(|error| error.to_string())
    };
    let (meth, bam_stats) = if let Some(_stack) = stack {
        thread::scope(|scope| {
            let bam = thread::Builder::new()
                .name("citlali-bam".into())
                .stack_size(OUTPUT_STACK_BYTES)
                .spawn_scoped(scope, finish_bam)
                .map_err(|error| format!("start BAM output thread: {error}"))?;
            let meth = finish_meth();
            let bam = bam
                .join()
                .unwrap_or_else(|panic| std::panic::resume_unwind(panic));
            Ok::<_, String>((meth?, bam?))
        })?
    } else {
        // Release the methylation sort and merge memory before opening BAM.
        (finish_meth()?, finish_bam()?)
    };
    let (mut meth, methylation_finish_wall_time_ms) = meth.unzip();
    let mbias = meth.as_mut().and_then(|m| m.mbias.take());
    let (bam_stats, bam_finish_wall_time_ms) = bam_stats.unzip();
    let wall_time_ms = elapsed_ms();
    let [cx_report, cpg_report, merged_coverage] = meth
        .as_ref()
        .map(|m| {
            [&m.cx_report, &m.cpg_report, &m.merged_coverage].map(|table| {
                table.as_ref().map(|report| crate::report::CytosineReport {
                    path: products.published(&report.path),
                    sha256: hex_lower(&report.sha256),
                    sites: report.rows,
                })
            })
        })
        .unwrap_or_default();
    let execution_summary = ExecutionReport {
        invocation: if run.is_some() { "run" } else { "export" },
        citlali_version: crate::version(),
        reference_format_version: ARTIFACT_FORMAT_VERSION,
        fragment_format_version: artifact.as_ref().map(|_| FORMAT_VERSION),
        memory: None,
        mapping_workers: run.map(|stats| stats.active_worker_count),
        mapper_memory_budget_bytes: run.map(|stats| stats.memory.limit_bytes),
        mapper_memory_budget_high_water_bytes: run.map(|stats| stats.memory.peak_bytes),
        downstream_memory_budget_bytes: memory.limit_bytes(),
        streaming_wall_time_ms,
        molecule_finish_wall_time_ms: molecule_summary
            .as_ref()
            .map(|_| grouped_ms - streaming_wall_time_ms),
        methylation_finish_wall_time_ms,
        bam_finish_wall_time_ms,
        methylation_settings,
        bam_records: bam_stats.as_ref().map(|bam| bam.records),
        mapped_bam_records: bam_stats.as_ref().map(|bam| bam.mapped_records),
        methylation_sites: meth.as_ref().map(|m| m.sites),
        methylation_confidence_rejected_fragments: meth
            .as_ref()
            .map(|m| m.confidence_rejected_fragments),
        molecule_grouping: molecule_summary
            .as_ref()
            .map_or(MoleculeGroupingPolicy::None, |m| m.policy),
        molecule_summary,
        per_contig: contigs.finish(meth.as_ref().and_then(|m| m.contig_calls.as_ref())),
        artifact,
        bam: bam_stats.as_ref().map(|bam| products.published(&bam.path)),
        bam_index: bam_stats
            .as_ref()
            .map(|bam| products.published(&bam.index_path)),
        coverage: meth
            .as_ref()
            .and_then(|m| m.path.as_deref())
            .map(|path| products.published(path)),
        pat: meth
            .as_ref()
            .and_then(|m| m.pat.as_ref())
            .map(|pat| crate::report::PatReport {
                path: products.published(&pat.path),
                index_path: products.published(&pat.index_path),
                sha256: hex_lower(&pat.path_sha256),
                index_sha256: hex_lower(&pat.index_sha256),
                molecules: pat.molecules,
                patterns: pat.patterns,
                overlong: pat.skipped_long,
            }),
        cx_report,
        merged_coverage,
        cpg_report,
        fragment_length_methylation: meth
            .as_ref()
            .and_then(|m| m.fragment_length_methylation.as_ref())
            .map(|(path, digest)| crate::report::OutputFileReport {
                path: products.published(path),
                sha256: hex_lower(digest),
            }),
        bam_sha256: bam_stats.as_ref().map(|bam| hex_lower(&bam.bam_sha256)),
        bam_index_sha256: bam_stats.map(|bam| hex_lower(&bam.index_sha256)),
        coverage_sha256: meth
            .as_ref()
            .and_then(|m| m.coverage_sha256.as_ref().map(|digest| hex_lower(digest))),
        methylation_details: meth.map(|m| m.details),
        mbias,
        downstream_memory_budget_high_water_bytes: memory.snapshot().peak_bytes as u64,
        reported_sort_spill_high_water_bytes: Some(spill_tracker.high_water_bytes()),
        wall_time_ms,
    };
    Ok(WorkflowSummary {
        mode: if mapping_summary.methylation_directionality.is_some() {
            "meth"
        } else {
            "dna"
        },
        mapping_summary,
        execution_summary,
    })
}

impl MappingReport {
    fn new(catalog: &RunSemanticCatalog, summary: MappingSummary) -> Self {
        let source = catalog.library();
        let single_end = !source.paired;
        Self {
            single_end,
            citlali_version: catalog.producer_version().to_owned(),
            methylation_directionality: match catalog.analysis_mode() {
                AnalysisMode::Dna => None,
                AnalysisMode::Meth => Some("non-directional"),
                AnalysisMode::MethDirectional => Some("directional"),
                AnalysisMode::MethPbat => Some("pbat"),
            },
            reference_identity: catalog.reference_identity().to_owned(),
            fragments: summary.fragments,
            mapped: summary.states[0],
            unmapped: summary.states[1],
            counts: summary.counts,
            fragment_lengths: Default::default(),
            fragment_mapq: Vec::new(),
            outer_5p_spans: None,
            bisulfite_strands: None,
            end_intervals: source.end_intervals,
            molecule_grouping: source.molecule_grouping,
            max_mate_gap: (!single_end).then(|| catalog.max_mate_gap()),
            adapter_candidates: source.adapter_candidates.clone(),
            sample_library: SampleLibraryReport {
                sample_label: source.sample_label.clone(),
                library_label: source.library_label.clone(),
            },
        }
    }
}

fn run(
    reference: &CanonicalReference,
    catalog: &RunSemanticCatalog,
    products: ResolvedProducts<'_>,
    spill_tracker: &SpillDiskTracker,
    streaming_bytes: usize,
    completed_archive: &mut Option<PathBuf>,
    map: impl FnOnce(&mut prepared_run::RunOutput<'_>) -> Result<RuntimeStats, String>,
) -> Result<WorkflowSummary, String> {
    let started = Instant::now();
    let memory = MemoryBudget::with_sort_threads(streaming_bytes, products.config.output_threads)
        .map_err(|error| error.to_string())?;
    let path = products.archive();
    let downstream = make_consumers(
        reference,
        catalog,
        &products,
        BamInput::Fastq,
        &memory,
        spill_tracker,
    )?;
    let archive = path
        .as_ref()
        .map(|path| {
            let metadata = ArtifactMetadata::new(catalog, reference, &memory)?;
            ArtifactWriter::create(path, &metadata, 1024 * 1024, &memory)
        })
        .transpose()?;
    let mut run = prepared_run::RunOutput {
        downstream,
        archive,
        tally: MappingSummary::default(),
        catalog,
    };
    let stats = map(&mut run)?;
    let mapping = if let Some(writer) = run.archive {
        let summary = writer.complete()?;
        // The trailer and file sync succeeded; later failures may retain it.
        *completed_archive = path;
        MappingReport::new(catalog, summary)
    } else {
        MappingReport::new(catalog, run.tally)
    };
    // The mapping job owned the search indexes and joined its workers.
    memory.grow_to(products.config.memory_bytes);
    finalize(
        Some(&stats),
        completed_archive
            .as_deref()
            .map(|path| products.published(path)),
        mapping,
        run.downstream,
        &memory,
        spill_tracker,
        &products,
        started,
    )
}

/// Replay an archive into a new or empty output directory with caller-selected budgets.
/// Like the CLI, this refuses a non-empty directory or non-directory path and publishes all
/// completed files together. The summary is returned without writing reports.
pub fn export(
    artifact: &Path,
    reference: &CanonicalReference,
    config: &WorkflowOutputConfig,
    read_group: ReadGroupOverrides,
    spill_tracker: &SpillDiskTracker,
) -> Result<WorkflowSummary, String> {
    read_group.validate()?;
    let output = &config.root;
    let mut staged = command::stage_output(output)?;
    let mut config = config.clone();
    // A caller may put its scratch directories under the result directory.
    // Keep those paths inside the stage rather than creating the target early.
    for path in [
        &mut config.temp_root,
        &mut config.bam_sort.temp_root,
        &mut config.meth_sort.temp_root,
    ] {
        if let Ok(relative) = path.strip_prefix(output) {
            *path = staged.path().join(relative);
        }
    }
    config.root = staged.path().to_owned();
    let summary = export_staged(
        artifact,
        reference,
        &config,
        output,
        read_group,
        spill_tracker,
    )?;
    command::publish_stage(&mut staged, output)?;
    Ok(summary)
}

fn export_staged(
    artifact: &Path,
    reference: &CanonicalReference,
    config: &WorkflowOutputConfig,
    output: &Path,
    read_group: ReadGroupOverrides,
    spill_tracker: &SpillDiskTracker,
) -> Result<WorkflowSummary, String> {
    let started = Instant::now();
    let memory = MemoryBudget::with_sort_threads(config.memory_bytes, config.output_threads)
        .map_err(|error| error.to_string())?;
    let mut reader = ArtifactReader::open(artifact, reference, &memory)?;
    let catalog = reader
        .metadata()
        .catalog
        .clone()
        .with_read_group(read_group);
    let _catalog_credit = memory
        .reserve_now(catalog.owned_bytes())
        .map_err(|error| error.to_string())?;
    let products = ResolvedProducts {
        config,
        output,
        kinds: config.outputs.resolve(catalog.analysis_mode())?,
    };
    let mut downstream = make_consumers(
        reference,
        &catalog,
        &products,
        BamInput::Archive,
        &memory,
        spill_tracker,
    )?;
    parallel_export::blocks(&mut reader, &mut downstream, &memory, config.output_threads)?;
    let summary = reader.finish()?;
    finalize(
        None,
        Some(artifact.to_owned()),
        MappingReport::new(&catalog, summary),
        downstream,
        &memory,
        spill_tracker,
        &products,
        started,
    )
}

pub(crate) mod calibrate;
pub mod command;
mod strands;
