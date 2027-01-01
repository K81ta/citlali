//! One-pass FragmentRecord workflow shared by normal runs and artifact export.

use std::path::{Path, PathBuf};
use std::time::Instant;

use command::{OutputKind, OutputRequest, Outputs};
use contigs::ContigTally;

mod contigs;
mod fragment_qc;
mod prepared_run;
mod read_qc;
mod replay;

use crate::fragment_record::artifact::{
    ArtifactMetadata, ArtifactReader, ArtifactWriter, EXTENSION,
};
use crate::fragment_record::{
    AnalysisMode, FragmentRecord, MappingSummary, MoleculeGroupingPolicy, ReadGroupOverrides,
    RunSemanticCatalog,
};
use crate::mapper::runtime::{ProjectionScratch, RuntimeStats};
use crate::methylation::aggregation::{BismarkCoverageConfig, MolecularMethylationConsumer};
pub use crate::methylation::non_conversion::{
    NonConversionContext, NonConversionFilter, NonConversionRate,
};
use crate::molecule::MoleculeConsumer;
pub use crate::molecule::MoleculeSummary;
use crate::output::bam::BamInput;
use crate::output::{BamConsumer, BamOutputConfig, DuplicateStates};
use crate::reference::CanonicalReference;
pub use crate::runtime::budget::MemoryPlan;
use crate::runtime::external_sort::{ExternalSortConfig, SpillDiskTracker};
use crate::runtime::memory::Capacity;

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

pub use crate::report::{
    ExecutionReport, ExecutionTelemetry, MappingReport, SampleLibraryReport, WorkflowSummary,
};

/// Paths for the requested products inside the staging directory.
struct ResolvedProducts<'a> {
    config: &'a WorkflowOutputConfig,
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
        coverage.non_conversion_filter = self.config.outputs.non_conversion_filter;
        coverage.mbias_report = self.config.outputs.mbias_report;
        coverage.compression_level = self.config.compression_level;
        coverage.output_threads = self.config.output_threads.max(1);
        Some(coverage)
    }
}

struct DownstreamConsumers<'a> {
    read_qc: read_qc::Counts<'a>,
    fragment_qc: fragment_qc::Counts<'a>,
    projection: Capacity,
    fixed: usize,
    peak: usize,
    contigs: ContigTally<'a>,
    molecule: Option<MoleculeConsumer<'a>>,
    bam: Option<BamConsumer<'a>>,
    meth: Option<MolecularMethylationConsumer<'a>>,
    strands: Option<crate::report::BisulfiteStrandCounts>,
}

impl DownstreamConsumers<'_> {
    /// Run and export enter here exactly once per record, in ordinal order.
    fn consume(
        &mut self,
        record: &FragmentRecord,
        scratch: &mut ProjectionScratch,
    ) -> Result<(), String> {
        crate::runtime::cancel::check()?;
        self.read_qc.observe(record)?;
        self.fragment_qc.add(fragment_qc::Bins::prepare(record)?)?;
        self.contigs.add(contigs::contig_of(record));
        if let Some(strands) = &mut self.strands
            && let Some(vote) = strands::BisulfiteStrand::vote(record)
        {
            strands.observe(vote);
        }
        let projection_bytes = self
            .projection
            .limit_bytes()
            .saturating_sub(scratch.capacity());
        let mut rows = self
            .molecule
            .as_ref()
            .map(MoleculeConsumer::grouping)
            .unwrap_or_default()
            .prepare(
                record,
                self.meth
                    .as_mut()
                    .map(|m| || m.builder().prepare(record, projection_bytes)),
            )
            .map_err(String::from)?;
        if let Some(bam) = &self.bam {
            rows.bam = bam
                .projector()
                .project_with_scratch(
                    record,
                    scratch.bam(),
                    self.projection.after(rows.heap_bytes())?,
                )
                .map_err(|e| format!("project fragment {}: {e}", record.ordinal))?;
        }
        let live = rows.heap_bytes().saturating_add(scratch.capacity());
        self.projection
            .check(live)
            .map_err(|e| format!("project fragment {}: {e}", record.ordinal))?;
        let retained = self
            .meth
            .as_ref()
            .map_or(0, MolecularMethylationConsumer::retained_bytes);
        self.peak = self.peak.max(self.fixed + live + retained);
        if let Some(bam) = &mut self.bam {
            bam.push(std::mem::take(&mut rows.bam))
                .map_err(|e| e.to_string())?;
        }
        if let Some(molecule) = &mut self.molecule {
            molecule.push(rows, self.meth.as_mut())?;
        }
        Ok(())
    }
}

/// Independent workspaces for the lifetime of one ordered stream. Each
/// enabled sorter gets one share. QC, projections and the per-record
/// evidence workspace are live at the same time as those runs. At the end
/// of the stream the archive and mapper are gone. The duplicate table
/// persists across the sequential methylation and BAM writers.
struct OutputPlan {
    unit: Capacity,
    meth: Capacity,
    duplicates: Capacity,
    writers: Capacity,
    bam_writer: Capacity,
}

impl OutputPlan {
    fn new(
        stream: Capacity,
        reference: &CanonicalReference,
        final_bytes: usize,
        kinds: Outputs,
        grouping: bool,
        mbias: bool,
    ) -> Result<Self, String> {
        let bam = kinds.contains(OutputKind::Bam);
        let meth = kinds.has_methylation();
        let meth_parts = if meth {
            3 + usize::from(mbias) + usize::from(kinds.contains(OutputKind::Pat))
        } else {
            0
        };
        let parts = 3 + usize::from(bam) + usize::from(grouping) + meth_parts;
        let unit = stream.share(parts)?;
        let methylation =
            Capacity::new(unit.limit_bytes() * meth_parts.max(1)).map_err(|e| e.to_string())?;
        let after_input = Capacity::new(final_bytes)
            .map_err(|e| e.to_string())?
            .after(stream.limit_bytes().saturating_sub(unit.limit_bytes()))?;
        let duplicates = after_input.share(16)?;
        // Grouping and read QC have completed before table output. Their
        // retained prefixes occupy at most a quarter of each workspace.
        let retained_streams = unit.limit_bytes() * (1 + usize::from(bam) + meth_parts)
            + (1 + usize::from(grouping)) * (unit.limit_bytes() / 4);
        let states = if bam && grouping {
            duplicates.limit_bytes()
        } else {
            0
        };
        let writers = Capacity::new(final_bytes)
            .map_err(|e| e.to_string())?
            .after(retained_streams.saturating_add(states))?;
        // At BAM open, only the coordinate sort, states, contig tallies,
        // and the dense prefixes of completed QC columns can still be live.
        // Each prefix is at most a quarter of its column budget. Count
        // fragment QC in full to include its fixed MAPQ and span arrays.
        let dense = 1 + usize::from(grouping) + usize::from(meth) + usize::from(meth && mbias);
        let calls = if meth {
            reference
                .contigs()
                .len()
                .checked_mul(size_of::<crate::methylation::aggregation::ContextBreakdown>())
                .ok_or("contig call table size overflow")?
        } else {
            0
        };
        // After BAM only the QC summaries and the optional call table
        // coexist with the final report. The original tallies and catalog
        // have already been deducted from final_bytes.
        let summaries =
            (unit.limit_bytes() + dense * (unit.limit_bytes() / 4)).saturating_add(calls);
        Capacity::new(final_bytes)
            .map_err(|e| e.to_string())?
            .check(summaries.saturating_add(ContigTally::report_bytes(reference)?))
            .map_err(|e| format!("contig report: {e}"))?;
        let retained = summaries
            .saturating_add(unit.limit_bytes())
            .saturating_add(states);
        let bam_writer = if bam {
            Capacity::new(final_bytes)
                .map_err(|e| e.to_string())?
                .after(retained)?
        } else {
            writers
        };
        Ok(Self {
            unit,
            meth: methylation,
            duplicates,
            writers,
            bam_writer,
        })
    }
}

fn make_consumers<'a>(
    reference: &'a CanonicalReference,
    catalog: &'a RunSemanticCatalog,
    products: &ResolvedProducts<'_>,
    bam_input: BamInput,
    memory: &Capacity,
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
    let policy = requested.grouping(source.molecule_grouping);
    let fixed = reference
        .contigs()
        .len()
        .checked_mul(size_of::<u64>())
        .and_then(|bytes| bytes.checked_add(catalog.owned_bytes()))
        .ok_or("contig tally size overflow")?;
    let plan = OutputPlan::new(
        memory.after(fixed)?,
        reference,
        config
            .memory_bytes
            .checked_sub(fixed)
            .ok_or("no room for contig tally")?,
        products.kinds,
        policy == MoleculeGroupingPolicy::Coordinate,
        requested.mbias_report,
    )?;
    let contigs = ContigTally::new(reference);
    let bam = products
        .bam_config()
        .map(|bam| {
            BamConsumer::new_with_capacity(
                reference,
                catalog,
                bam_input,
                bam,
                &plan.unit,
                plan.duplicates,
                plan.bam_writer,
                spill_tracker,
            )
        })
        .transpose()
        .map_err(|error| error.to_string())?;
    let meth = if let Some(coverage) = products.coverage_config() {
        let mut meth = MolecularMethylationConsumer::new(
            reference,
            coverage,
            applied,
            requested.end_3p.unwrap_or(saved.end_3p),
            &config.meth_sort,
            &plan.meth,
            spill_tracker,
        )?;
        meth.output_capacity(plan.writers);
        Some(meth)
    } else {
        None
    };
    // Export has one caller, and its BAM writer may already use a second thread.
    let molecule = if meth.is_some() || policy == MoleculeGroupingPolicy::Coordinate {
        let mut grouping_sort = config.bam_sort.clone();
        grouping_sort.temp_root = config.temp_root.join("molecule-sort");
        Some(
            MoleculeConsumer::new(policy, grouping_sort, &plan.unit, spill_tracker)?
                .in_background(config.output_threads > 2),
        )
    } else {
        None
    };
    Ok(DownstreamConsumers {
        read_qc: read_qc::Counts::new(source.paired, &config.meth_sort, &plan.unit, spill_tracker)?,
        fragment_qc: fragment_qc::Counts::new(
            source.paired,
            &config.meth_sort,
            &plan.unit,
            spill_tracker,
        )?,
        projection: plan.unit,
        fixed,
        peak: fixed,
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

/// Output files are siblings of the reports. On export, only identify the input
/// archive by name, since it can live outside the output directory.
fn report_filename(path: &Path) -> String {
    path.file_name()
        .expect("a workflow file has a name")
        .to_string_lossy()
        .into_owned()
}

#[allow(clippy::too_many_arguments)]
fn finalize(
    run: Option<&RuntimeStats>,
    artifact: Option<&Path>,
    mut mapping_summary: MappingReport,
    consumers: DownstreamConsumers<'_>,
    memory: &Capacity,
    spill_tracker: &SpillDiskTracker,
    products: &ResolvedProducts<'_>,
    started: Instant,
) -> Result<WorkflowSummary, String> {
    let elapsed_ms = || started.elapsed().as_millis().min(u128::from(u64::MAX)) as u64;
    let streaming_wall_time_ms = elapsed_ms();
    let DownstreamConsumers {
        projection: _,
        fixed,
        mut peak,
        read_qc,
        fragment_qc,
        contigs,
        mut molecule,
        mut bam,
        mut meth,
        strands,
    } = consumers;
    // Join both writers before a merge counts open descriptors, even if
    // one of the writes failed.
    let bam_run = bam.as_mut().map(BamConsumer::collect_run).transpose();
    let molecule_run = molecule
        .as_mut()
        .map(MoleculeConsumer::collect_run)
        .transpose();
    bam_run.map_err(|error| error.to_string())?;
    molecule_run?;
    read_qc.finish(&mut mapping_summary)?;
    fragment_qc.finish(&mut mapping_summary)?;
    mapping_summary.bisulfite_strands = strands;
    let (molecule_summary, duplicates) = if let Some(molecule) = molecule {
        let (summary, duplicates) = molecule.finish(bam.as_mut(), meth.as_mut())?;
        (Some(summary), duplicates)
    } else {
        (None, DuplicateStates::default())
    };
    if let Some(meth) = &meth {
        peak = peak.max(fixed + meth.retained_bytes());
    }
    let grouped_ms = elapsed_ms();
    let methylation_settings = meth.as_ref().map(MolecularMethylationConsumer::settings);
    // Release methylation storage before opening BAM. Each stage can use the
    // entire thread budget for sorting and compression.
    let output_threads = products.config.output_threads.max(1);
    let meth = meth
        .map(|meth| timed(|| meth.finish_with_threads(output_threads)))
        .transpose()?;
    let bam_stats = bam
        .map(|bam| timed(|| bam.finish_with_threads(output_threads, duplicates)))
        .transpose()
        .map_err(|error| error.to_string())?;
    let (mut meth, methylation_finish_wall_time_ms) = meth.unzip();
    let mbias = meth.as_mut().and_then(|m| m.mbias.take());
    let (bam_stats, bam_finish_wall_time_ms) = bam_stats.unzip();
    let wall_time_ms = elapsed_ms();
    let [cx_report, cpg_report, merged_coverage] = meth
        .as_ref()
        .map(|m| {
            [&m.cx_report, &m.cpg_report, &m.merged_coverage].map(|table| {
                table.as_ref().map(|report| crate::report::CytosineReport {
                    path: report_filename(&report.path),
                    sites: report.rows,
                })
            })
        })
        .unwrap_or_default();
    let runtime = ExecutionTelemetry {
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
        observed_projection_and_counts_bytes: peak as u64,
        reported_sort_spill_high_water_bytes: Some(spill_tracker.high_water_bytes()),
        wall_time_ms,
    };
    let execution_summary = ExecutionReport {
        invocation: if run.is_some() { "run" } else { "export" },
        citlali_version: crate::version(),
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
        artifact: artifact.map(report_filename),
        bam: bam_stats.as_ref().map(|bam| report_filename(&bam.path)),
        bam_index: bam_stats
            .as_ref()
            .map(|bam| report_filename(&bam.index_path)),
        coverage: meth
            .as_ref()
            .and_then(|m| m.path.as_deref())
            .map(report_filename),
        pat: meth
            .as_ref()
            .and_then(|m| m.pat.as_ref())
            .map(|pat| crate::report::PatReport {
                path: report_filename(&pat.path),
                index_path: report_filename(&pat.index_path),
                molecules: pat.molecules,
                patterns: pat.patterns,
                overlong: pat.skipped_long,
            }),
        cx_report,
        merged_coverage,
        cpg_report,
        fragment_length_methylation: meth
            .as_ref()
            .and_then(|m| m.fragment_length_methylation.as_deref())
            .map(|path| crate::report::OutputFileReport {
                path: report_filename(path),
            }),
        methylation_details: meth.map(|m| m.details),
        mbias,
    };
    Ok(WorkflowSummary {
        mode: if mapping_summary.methylation_directionality.is_some() {
            "meth"
        } else {
            "dna"
        },
        mapping_summary,
        execution_summary,
        runtime,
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
            read_qc: Default::default(),
            insert_sizes: Default::default(),
            fragment_mapq: Vec::new(),
            outer_5p_spans: None,
            bisulfite_strands: None,
            end_intervals: source.end_intervals,
            molecule_grouping: source.molecule_grouping,
            max_mate_gap: (!single_end).then(|| catalog.max_mate_gap()),
            adapter_candidates: source.adapter_candidates.clone(),
            adapter_selection: source.adapter_selection,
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
    let memory = Capacity::new(products.config.memory_bytes).map_err(|e| e.to_string())?;
    let stream = Capacity::new(streaming_bytes).map_err(|e| e.to_string())?;
    let path = products.archive();
    // One 1 MiB block, a column under construction and its encoding,
    // plus the one-shot compressor, must fit even in the serial plan.
    let archive_capacity = stream.after(stream.limit_bytes() / 3)?;
    let consumers = if path.is_some() {
        stream.after(archive_capacity.limit_bytes())?
    } else {
        stream
    };
    let downstream = make_consumers(
        reference,
        catalog,
        &products,
        BamInput::Fastq,
        &consumers,
        spill_tracker,
    )?;
    let archive = path
        .as_ref()
        .map(|path| {
            let metadata = ArtifactMetadata::new(catalog, reference, &archive_capacity)?;
            ArtifactWriter::create(path, &metadata, 1024 * 1024, &archive_capacity)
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
    finalize(
        Some(&stats),
        completed_archive.as_deref(),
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
    let summary = export_staged(artifact, reference, &config, read_group, spill_tracker)?;
    command::publish_stage(&mut staged, output)?;
    Ok(summary)
}

fn export_staged(
    artifact: &Path,
    reference: &CanonicalReference,
    config: &WorkflowOutputConfig,
    read_group: ReadGroupOverrides,
    spill_tracker: &SpillDiskTracker,
) -> Result<WorkflowSummary, String> {
    let started = Instant::now();
    let memory = Capacity::new(config.memory_bytes).map_err(|e| e.to_string())?;
    let mut reader = ArtifactReader::open(artifact, reference, &memory)?;
    let catalog = reader
        .metadata()
        .catalog
        .clone()
        .with_read_group(read_group);
    let archive_bytes = reader.plan_blocks(catalog.owned_bytes())?;
    let consumers = memory.after(archive_bytes)?;
    let products = ResolvedProducts {
        config,
        kinds: config.outputs.resolve(catalog.analysis_mode())?,
    };
    let mut downstream = make_consumers(
        reference,
        &catalog,
        &products,
        BamInput::Archive,
        &consumers,
        spill_tracker,
    )?;
    replay::blocks(&mut reader, &mut downstream)?;
    let summary = reader.finish()?;
    finalize(
        None,
        Some(artifact),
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
