//! One-pass FragmentRecord workflow shared by normal runs and artifact export.
use std::fs;
use std::path::PathBuf;
use std::thread;
use std::time::Instant;

use command::OutputRequest;

use crate::fragment_record::artifact::{
    ArtifactMetadata, ArtifactReader, ArtifactSummary, ArtifactWriter, EXTENSION,
};
use crate::fragment_record::{
    AnalysisMode, CapturedFragmentRecord, FragmentEndIntervals, FragmentRecord, MappingSummary,
    MappingTally, MoleculeKeyDerivability, RunSemanticCatalog,
};
use crate::mapper::production::MAPQ_POLICY_NAME;
use crate::mapper::runtime::RuntimeStats;
use crate::methylation::aggregation::{BismarkCoverageConfig, MolecularMethylationConsumer};
use crate::molecule::MoleculeConsumer;
pub use crate::molecule::MoleculeSummary;
use crate::output::bam::BamOptions;
use crate::output::{BamConsumer, BamOutputConfig};
use crate::reference::CanonicalReference;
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
    pub memory_bytes: usize,
    pub outputs: OutputRequest,
    pub save_fragments: bool,
}

pub use crate::report::{
    ExecutionReport, MappingReport, SampleLibraryReport, WorkflowSummary, REPORT_FORMAT_VERSION,
};

fn bam_config(config: &WorkflowOutputConfig, options: BamOptions) -> BamOutputConfig {
    BamOutputConfig {
        options,
        bam_path: config.root.join(options.projection.filename()),
        external_sort: config.bam_sort.clone(),
        compression_level: config.compression_level,
    }
}
fn coverage_config(
    config: &WorkflowOutputConfig,
    catalog: &RunSemanticCatalog,
) -> BismarkCoverageConfig {
    let mut coverage = BismarkCoverageConfig::cpg(
        config.root.join("methylation.cov.gz"),
        crate::methylation::aggregation::CoverageTarget::Sample(crate::input::SampleId::new(
            catalog.sources()[0].sample_id,
        )),
    );
    coverage.write_coverage = config.outputs.emit.coverage();
    coverage.pat_root = config.outputs.pat.then(|| config.root.clone());
    coverage.cytosine_path = config
        .outputs
        .cytosine_report
        .then(|| config.root.join("methylation.cytosines.tsv.gz"));
    coverage.cpg_report_path = config
        .outputs
        .cpg_report
        .then(|| config.root.join("methylation.CpG_report.txt.gz"));
    coverage.merged_coverage_path = config
        .outputs
        .merged_coverage
        .then(|| config.root.join("methylation.merged_CpG.cov.gz"));
    coverage.trace_path = config
        .outputs
        .cpg_trace
        .then(|| config.root.join("methylation.contrib.tsv.gz"));
    coverage.mbias_report = config.outputs.mbias_report;
    coverage
}
struct DownstreamConsumers<'a> {
    molecule: Option<MoleculeConsumer<'a>>,
    bam: Option<BamConsumer<'a>>,
    meth: Option<MolecularMethylationConsumer<'a>>,
}

impl DownstreamConsumers<'_> {
    fn push(
        &mut self,
        record: &FragmentRecord,
        derivability: MoleculeKeyDerivability,
    ) -> Result<(), String> {
        match self.molecule.as_mut() {
            Some(molecule) => {
                molecule.push(record, derivability, self.bam.as_mut(), self.meth.as_mut())
            }
            None => self
                .bam
                .as_mut()
                .expect("ungrouped BAM output")
                .push_unresolved(record)
                .map_err(|error| error.to_string()),
        }
    }
}

fn make_consumers<'a>(
    reference: &'a CanonicalReference,
    catalog: &RunSemanticCatalog,
    config: &WorkflowOutputConfig,
    options: BamOptions,
    memory: &'a MemoryBudget,
    spill_tracker: &'a SpillDiskTracker,
    end_intervals: Option<FragmentEndIntervals>,
) -> Result<DownstreamConsumers<'a>, String> {
    if catalog.sources().len() != 1 {
        return Err("one run requires exactly one input source and library".to_owned());
    }
    let is_methylation = catalog.analysis_mode() != AnalysisMode::Dna;
    let requested = &config.outputs;
    requested.validate(catalog.analysis_mode())?;
    let meth = is_methylation
        && (requested.emit.coverage()
            || requested.pat
            || requested.cytosine_report
            || requested.cpg_report
            || requested.merged_coverage
            || requested.cpg_trace);
    let bam = if !requested.emit.bam() {
        None
    } else {
        Some(
            BamConsumer::new(
                reference,
                catalog,
                bam_config(config, options),
                memory,
                spill_tracker,
            )
            .map_err(|error| error.to_string())?,
        )
    };
    let meth = if meth {
        let coverage = coverage_config(config, catalog);
        let intervals = match end_intervals {
            Some(intervals) => intervals,
            None => {
                FragmentEndIntervals::from_annotation(&catalog.sources()[0].policies.annotation)?
            }
        };
        Some(MolecularMethylationConsumer::new(
            reference,
            coverage,
            intervals.methylation_exclusion(),
            intervals.methylation_exclusion_3p(),
            &config.meth_sort,
            memory,
            spill_tracker,
        )?)
    } else {
        None
    };
    let source = &catalog.sources()[0];
    let molecule = if meth.is_some()
        || source.molecule_grouping == crate::fragment_record::MoleculeGroupingPolicy::Coordinate
    {
        let mut grouping_sort = config.bam_sort.clone();
        grouping_sort.temp_root = config.temp_root.join("molecule-sort");
        Some(MoleculeConsumer::new(
            source,
            grouping_sort,
            memory,
            spill_tracker,
        )?)
    } else {
        None
    };
    Ok(DownstreamConsumers {
        molecule,
        bam,
        meth,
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

fn finalize(
    run: Option<&RuntimeStats>,
    artifact: Option<PathBuf>,
    mapping_summary: MappingReport,
    consumers: DownstreamConsumers<'_>,
    memory: &MemoryBudget,
    spill_tracker: &SpillDiskTracker,
    started: Instant,
) -> Result<WorkflowSummary, String> {
    let elapsed_ms = || started.elapsed().as_millis().min(u128::from(u64::MAX)) as u64;
    let streaming_wall_time_ms = elapsed_ms();
    let DownstreamConsumers {
        molecule,
        mut bam,
        mut meth,
    } = consumers;
    let molecule_summary = if let Some(molecule) = molecule {
        Some(molecule.finish(bam.as_mut(), meth.as_mut())?)
    } else {
        None
    };
    let grouped_ms = elapsed_ms();
    let methylation_settings = meth.as_ref().map(MolecularMethylationConsumer::settings);
    const OUTPUT_STACK_BYTES: usize = 1024 * 1024;
    let parallel = run.map_or_else(
        || thread::available_parallelism().is_ok_and(|cpus| cpus.get() > 1),
        |stats| stats.active_worker_count > 1,
    );
    // With both sorts in memory, only the BAM sink can still request
    // additional credit. Leave it room when admitting the extra stack.
    let stack = if parallel
        && meth
            .as_ref()
            .is_some_and(MolecularMethylationConsumer::finishes_in_memory)
        && let Some(bytes) = bam.as_ref().and_then(BamConsumer::in_memory_finish_bytes)
        && bytes.saturating_add(OUTPUT_STACK_BYTES) <= memory.limit_bytes()
    {
        memory
            .try_acquire_now(OUTPUT_STACK_BYTES, bytes)
            .map_err(|error| error.to_string())?
    } else {
        None
    };
    let finish_meth = || meth.map(|meth| timed(|| meth.finish())).transpose();
    let finish_bam = || {
        bam.map(|bam| timed(|| bam.finish()))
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
    let execution_summary = ExecutionReport {
        invocation: if run.is_some() { "run" } else { "export" },
        citlali_version: crate::version(),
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
        unavailable_molecule_keys: meth.as_ref().map(|m| m.unavailable_keys),
        methylation_confidence_rejected_fragments: meth
            .as_ref()
            .map(|m| m.confidence_rejected_fragments),
        methylation_evidence_rows: meth.as_ref().map(|m| m.evidence_rows),
        molecule_site_calls: meth.as_ref().map(|m| m.molecule_site_calls),
        methylation_no_calls: meth.as_ref().map(|m| m.no_calls),
        molecule_summary,
        artifact,
        bam: bam_stats.as_ref().map(|bam| bam.path.clone()),
        bam_index: bam_stats.as_ref().map(|bam| bam.index_path.clone()),
        coverage: meth.as_ref().and_then(|m| m.path.clone()),
        cpg_trace: meth.as_ref().and_then(|m| m.trace_path.clone()),
        pat: meth
            .as_ref()
            .and_then(|m| m.pat.as_ref())
            .map(|pat| crate::report::PatReport {
                path: pat.path.clone(),
                index_path: pat.index_path.clone(),
                sha256: hex_lower(&pat.path_sha256),
                index_sha256: hex_lower(&pat.index_sha256),
                molecules: pat.molecules,
                patterns: pat.patterns,
                overlong: pat.skipped_long,
            }),
        cytosines: meth
            .as_ref()
            .and_then(|m| m.cytosines.as_ref())
            .map(|report| crate::report::CytosineReport {
                path: report.path.clone(),
                sha256: hex_lower(&report.sha256),
                sites: report.rows,
            }),
        merged_coverage: meth
            .as_ref()
            .and_then(|m| m.merged_coverage.as_ref())
            .map(|report| crate::report::CytosineReport {
                path: report.path.clone(),
                sha256: hex_lower(&report.sha256),
                sites: report.rows,
            }),
        cpg_report: meth
            .as_ref()
            .and_then(|m| m.cpg_report.as_ref())
            .map(|report| crate::report::CytosineReport {
                path: report.path.clone(),
                sha256: hex_lower(&report.sha256),
                sites: report.rows,
            }),
        bam_sha256: bam_stats.as_ref().map(|bam| hex_lower(&bam.bam_sha256)),
        bam_index_sha256: bam_stats.map(|bam| hex_lower(&bam.index_sha256)),
        coverage_sha256: meth
            .as_ref()
            .and_then(|m| m.coverage_sha256.as_ref().map(|digest| hex_lower(digest))),
        methylation_details: meth.map(|m| m.details),
        mbias,
        downstream_memory_budget_high_water_bytes: memory.snapshot().peak_bytes as u64,
        temporary_disk_high_water_bytes: None,
        reported_sort_spill_high_water_bytes: Some(spill_tracker.high_water_bytes()),
        wall_time_ms,
        cpu_time_ms: None,
    };
    Ok(WorkflowSummary {
        format_version: REPORT_FORMAT_VERSION,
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
    fn from_artifact(catalog: &RunSemanticCatalog, summary: ArtifactSummary) -> Self {
        Self::new(
            catalog,
            summary.logical_input_identity,
            summary.mapping,
            Some(summary.artifact_integrity),
        )
    }

    fn new(
        catalog: &RunSemanticCatalog,
        logical_input_identity: [u8; 32],
        summary: MappingSummary,
        integrity: Option<[u8; 32]>,
    ) -> Self {
        let source = &catalog.sources()[0];
        Self {
            citlali_version: catalog.producer_version().to_owned(),
            methylation_directionality: match catalog.analysis_mode() {
                AnalysisMode::Dna => None,
                AnalysisMode::Meth => Some("non-directional"),
                AnalysisMode::MethDirectional => Some("directional"),
                AnalysisMode::MethPbat => Some("pbat"),
            },
            reference_identity: catalog.reference_identity().to_owned(),
            logical_input_identity: hex_lower(&logical_input_identity),
            artifact_integrity: integrity.map(|digest| hex_lower(&digest)),
            fragments: summary.fragments,
            mapped: summary.states[0],
            equal_best_distinct_identity: summary.counts.equal_best_distinct_identity,
            unmapped: summary.states[1],
            counts: summary.counts,
            measurements: summary.measurements,
            policies: summary.policies,
            adapter: summary.adapter,
            sample_library: SampleLibraryReport {
                sample_id: source.sample_id,
                sample_label: source.sample_label.clone(),
                library_id: source.library_id,
                library_label: source.library_label.clone(),
            },
        }
    }
}

struct RunSemantics<'a> {
    reference: &'a CanonicalReference,
    catalog: &'a RunSemanticCatalog,
    end_intervals: FragmentEndIntervals,
}

fn run(
    semantics: RunSemantics<'_>,
    config: &WorkflowOutputConfig,
    options: BamOptions,
    spill_tracker: &SpillDiskTracker,
    streaming_bytes: usize,
    map: impl FnOnce(
        &mut dyn FnMut(CapturedFragmentRecord) -> Result<(), String>,
    ) -> Result<RuntimeStats, String>,
) -> Result<WorkflowSummary, String> {
    let started = Instant::now();
    let RunSemantics {
        reference,
        catalog,
        end_intervals,
    } = semantics;
    let memory = MemoryBudget::new(streaming_bytes).map_err(|error| error.to_string())?;
    let path = config
        .save_fragments
        .then(|| config.root.join(format!("mapping.{EXTENSION}")));
    let mut downstream = make_consumers(
        reference,
        catalog,
        config,
        options,
        &memory,
        spill_tracker,
        Some(end_intervals),
    )?;
    // Both routes stream records directly to consumers. The archive, when
    // requested, accounts for the same input and mapping statistics itself.
    let (mapping, _summary_credit, stats) = if let Some(path) = &path {
        let metadata = ArtifactMetadata::new(catalog, reference, MAPQ_POLICY_NAME, &memory)?;
        let mut writer = ArtifactWriter::create(path, &metadata, 1024 * 1024, &memory)?;
        drop(metadata);
        let stats = map(&mut |record| {
            let derivability = writer.push_captured(&record)?;
            downstream.push(record.as_record(), derivability)
        })?;
        let (summary, credit) = writer.complete()?;
        (
            MappingReport::from_artifact(catalog, summary),
            credit,
            stats,
        )
    } else {
        let mut tally = MappingTally::new(&memory);
        let stats = map(&mut |record| {
            let record = record.as_record();
            let derivability = tally
                .push(record, catalog)
                .map_err(|error| error.to_string())?;
            downstream.push(record, derivability)
        })?;
        let (input, summary, credit) = tally.finish(catalog).map_err(|error| error.to_string())?;
        (
            MappingReport::new(catalog, input, summary, None),
            credit,
            stats,
        )
    };
    // The mapping job owned the search indexes and joined its workers.
    memory.grow_to(config.memory_bytes);
    finalize(
        Some(&stats),
        path,
        mapping,
        downstream,
        &memory,
        spill_tracker,
        started,
    )
}

pub fn export(
    artifact: &std::path::Path,
    reference: &CanonicalReference,
    config: &WorkflowOutputConfig,
    options: BamOptions,
    spill_tracker: &SpillDiskTracker,
) -> Result<WorkflowSummary, String> {
    let started = Instant::now();
    fs::create_dir_all(&config.root).map_err(|error| error.to_string())?;
    let memory = MemoryBudget::new(config.memory_bytes).map_err(|error| error.to_string())?;
    let mut reader = ArtifactReader::open(artifact, reference, &memory)?;
    let _catalog_credit = memory
        .reserve_now(reader.metadata().catalog.owned_bytes())
        .map_err(|error| error.to_string())?;
    let catalog = reader.metadata().catalog.clone();
    let mut downstream = make_consumers(
        reference,
        &catalog,
        config,
        options,
        &memory,
        spill_tracker,
        None,
    )?;
    while let Some((record, derivability)) = reader.next_record_with_molecule_key()? {
        downstream.push(&record, derivability)?;
    }
    let (summary, _summary_credit) = reader.into_summary().expect("verified end of artifact");
    finalize(
        None,
        Some(artifact.to_owned()),
        MappingReport::from_artifact(&catalog, summary),
        downstream,
        &memory,
        spill_tracker,
        started,
    )
}

pub(crate) mod calibrate;
pub mod command;
