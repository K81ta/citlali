//! Measure end settings on one input prefix, using the ordinary mapper and molecule reducer.
use self::{
    diagnostics::{InputCycles, PlacementDiagnostics, PlacementProfile},
    plan::{Condition, Plan},
    records::PlacementRecords,
    report::{Comparison, ConditionRow, PlacementRow, Report},
};
use super::command::{
    external_sort_config, fragment_interpreter, make_catalog, normalize_adapter, open_mapping,
};
use crate::fragment::AdapterCandidateSource;
use crate::fragment_record::{
    AnalysisMode, FragmentEndIntervals, MoleculeGroupingPolicy, SourceCatalogEntry,
};
use crate::input::{InputSource, LibraryId, SampleId, SampleLibraryAssignment};
use crate::mapper::runtime::{run_captured_records, MapperRunContext};
use crate::methylation::aggregation::{
    BismarkCoverageConfig, CoverageTarget, MolecularMethylationConsumer,
};
use crate::molecule::{replay::Replay, MoleculeConsumer};
use crate::reference::CanonicalReference;
use crate::runtime::{
    budget::resolve_memory_budget, external_sort::SpillDiskTracker, memory::MemoryBudget,
    publish::StagedDir,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::{Path, PathBuf},
    time::Instant,
};

pub(crate) mod calls;
mod diagnostics;
mod plan;
mod records;
mod report;
pub(crate) use plan::{Axis, SweepRange};

pub(crate) struct Request {
    pub reference: PathBuf,
    pub r1: PathBuf,
    pub r2: Option<PathBuf>,
    pub output: PathBuf,
    pub temp_dir: Option<PathBuf>,
    pub mode: AnalysisMode,
    pub max_mate_gap: u64,
    pub adapters: [Option<String>; 2],
    pub threads: Option<usize>,
    pub memory: Option<u64>,
    pub end_intervals: FragmentEndIntervals,
    pub pairs: u64,
    pub ends: Vec<Axis>,
    pub trim_range: SweepRange,
    pub ignore_range: SweepRange,
    pub cases: Option<PathBuf>,
    pub molecule_grouping: MoleculeGroupingPolicy,
}

#[derive(Clone, Copy, Debug, Default, serde::Serialize)]
pub(super) struct Counts {
    pub methylated: u64,
    pub unmethylated: u64,
    pub no_calls: u64,
    pub sites: u64,
}

fn native_args(request: &Request) -> Vec<String> {
    let direction = match request.mode {
        AnalysisMode::MethDirectional => "directional",
        AnalysisMode::MethPbat => "pbat",
        AnalysisMode::Meth => "non-directional",
        AnalysisMode::Dna => unreachable!(),
    };
    let mut argv: Vec<_> = ["citlali", "run", "meth", "-r", "REF", "-1", "R1"]
        .map(str::to_owned)
        .into();
    if request.r2.is_some() {
        argv.extend(["-2", "R2"].map(str::to_owned));
    }
    argv.extend(["-o", "OUT", "-d", direction].map(str::to_owned));
    for (flag, value) in ["--adapter1", "--adapter2"]
        .into_iter()
        .zip(&request.adapters)
    {
        if let Some(v) = value {
            argv.extend([flag.to_owned(), v.clone()]);
        }
    }
    if request.r2.is_some() {
        argv.extend([
            "--max-mate-gap".to_owned(),
            request.max_mate_gap.to_string(),
        ]);
    }
    if request.molecule_grouping == MoleculeGroupingPolicy::None {
        argv.push("--no-dedup".to_owned());
    }
    argv
}

struct Quantification<'a> {
    reference: &'a CanonicalReference,
    records: &'a PlacementRecords,
    scratch: &'a Path,
    memory: &'a MemoryBudget,
    spill: &'a SpillDiskTracker,
}

impl Quantification<'_> {
    fn plan(&self, source: &SourceCatalogEntry) -> Result<PathBuf, String> {
        let policy = source.molecule_grouping;
        let mut groups = MoleculeConsumer::new(
            source,
            policy,
            external_sort_config(self.scratch.join("molecule-sort")),
            self.memory,
            self.spill,
        )?;
        self.records
            .replay(self.reference, self.memory, |record, key| {
                groups.plan_record(record, key.unwrap_or_else(|| record.molecule_key(policy)))
            })?;
        let path = self.scratch.join("molecule-plan");
        groups.write_plan(&path)?;
        Ok(path)
    }

    fn counts(
        &self,
        source: &SourceCatalogEntry,
        masks: &[(FragmentEndIntervals, Option<PathBuf>)],
        plan: Option<&Path>,
    ) -> Result<Vec<Counts>, String> {
        let mut cfg = external_sort_config(self.scratch.join("molecule-sort"));
        let mut qcfg = external_sort_config(self.scratch.join("quant-sort"));
        // The shared budget is unchanged. Split each sorter's run target
        // between the masks whose native reducers coexist during this scan.
        cfg.run_budget_divisor *= masks.len();
        qcfg.run_budget_divisor *= masks.len();
        let mut consumers = masks
            .iter()
            .map(|(ends, file)| {
                let coverage = BismarkCoverageConfig::calibration(
                    CoverageTarget::Sample(SampleId::new(1)),
                    file.clone(),
                );
                MolecularMethylationConsumer::new(
                    self.reference,
                    coverage,
                    *ends,
                    &qcfg,
                    self.memory,
                    self.spill,
                )
            })
            .collect::<Result<Vec<_>, _>>()?;
        if let Some(plan) = plan {
            let mut replay = Replay::open(plan, &cfg, self.memory, self.spill, masks.len())?;
            self.records
                .replay(self.reference, self.memory, |record, _| {
                    replay.push(record, source, &mut consumers)
                })?;
            replay.finish(&mut consumers)?;
        } else {
            let [meth] = consumers.as_mut_slice() else {
                unreachable!()
            };
            let policy = source.molecule_grouping;
            let mut groups = MoleculeConsumer::new(source, policy, cfg, self.memory, self.spill)?;
            self.records
                .replay(self.reference, self.memory, |record, key| {
                    groups.push(
                        record,
                        key.unwrap_or_else(|| record.molecule_key(policy)),
                        None,
                        Some(meth),
                    )
                })?;
            groups.finish(None, Some(meth))?;
        }
        consumers
            .into_iter()
            .map(|m| {
                let cg = m.finish()?.details.context_calls.cg;
                Ok(Counts {
                    methylated: cg.methylated,
                    unmethylated: cg.unmethylated,
                    no_calls: cg.no_call,
                    sites: cg.callable_sites,
                })
            })
            .collect()
    }
}

pub(crate) fn execute(request: Request) -> Result<(), String> {
    let memory = resolve_memory_budget(request.memory)?;
    let paired = request.r2.is_some();
    let unit = if paired { "pairs" } else { "reads" };
    let plan = Plan::new(
        Condition::from(request.end_intervals),
        &request.ends,
        request.trim_range,
        request.ignore_range,
        request.cases.as_deref(),
        paired,
        memory.budget_bytes,
    )?;
    eprintln!(
        "citlali: {} distinct placements, {} distinct quantifications on the same first {} {unit}",
        plan.groups.len(),
        plan.conditions.len(),
        request.pairs
    );
    let r1 = normalize_adapter("--adapter1", request.adapters[0].as_deref())?;
    let r2 = normalize_adapter("--adapter2", request.adapters[1].as_deref())?;
    let adapters = AdapterCandidateSource::PerMate([r1.candidates(), r2.candidates()]);
    let common_args = native_args(&request);
    let opened = open_mapping(
        &request.reference,
        request.mode,
        request.threads,
        memory.budget_bytes,
        request.max_mate_gap,
    )?;
    let staged =
        StagedDir::create(&request.output, ".citlali-calibrate-").map_err(|e| e.to_string())?;
    let temp = tempfile::Builder::new()
        .prefix(".citlali-screen-")
        .tempdir_in(request.temp_dir.as_deref().unwrap_or(staged.parent()))
        .map_err(|e| e.to_string())?;
    let scratch = temp.path();
    let prefix = InputSource::from_paths(
        1,
        scratch.join("prefix1.fq"),
        paired.then(|| scratch.join("prefix2.fq")),
    );
    let (actual, prefix_id) = crate::input::fastq_prefix(
        InputSource::from_paths(1, request.r1, request.r2),
        &prefix,
        request.pairs,
        opened.with_indexes / 4,
    )?;
    let source = prefix.with_sample_library(SampleLibraryAssignment::new(
        SampleId::new(1),
        LibraryId::new(1),
    ));
    let n = plan.conditions.len();
    let mut at = vec![0; n];
    let mut profiles: Vec<PlacementProfile> = Vec::new();
    let mut input_cycles = InputCycles::default();
    let mut counts = vec![Counts::default(); n];
    let mut ready = vec![false; n];
    let mut compared = BTreeMap::new();
    let mut neighbors = vec![BTreeSet::new(); n];
    for edge in &plan.edges {
        neighbors[edge.from].insert((edge.from, edge.to));
        neighbors[edge.to].insert((edge.from, edge.to));
    }
    let call_file = |id| scratch.join(format!("calls-{id}"));
    let spill = SpillDiskTracker::new();
    let mut map_elapsed = std::time::Duration::ZERO;
    let mut quant_elapsed = std::time::Duration::ZERO;
    for (j, (trim, members)) in plan.groups.iter().enumerate() {
        // The adaptive record cache belongs solely to this placement. Release
        // it before advancing to another trim, including its spill artifact.
        let dir = tempfile::tempdir_in(scratch).map_err(|e| e.to_string())?;
        let setting = Condition {
            trim: *trim,
            ignore: [0; 4],
        }
        .intervals();
        let catalog = make_catalog(
            request.mode,
            &opened.reference,
            &source,
            None,
            setting,
            request.molecule_grouping,
            adapters,
        )?
        .with_max_mate_gap(request.max_mate_gap);
        let interpreter = fragment_interpreter(adapters, setting);
        let ctx = MapperRunContext {
            interpreter,
            mode: request.mode,
            reference: &opened.reference,
            index: &opened.indexes,
        };
        let capture_budget =
            MemoryBudget::new(opened.streaming_bytes).map_err(|e| e.to_string())?;
        let mut cache = PlacementRecords::new(dir.path());
        let mut diagnostics =
            PlacementDiagnostics::new(scratch, setting.trim.0, setting.trim_3p.0)?;
        let start = Instant::now();
        run_captured_records(vec![source.clone()], ctx, opened.runtime, |record| {
            // Mapping preserves the raw FASTQ bytes, including unmapped mates.
            if j == 0 {
                input_cycles.observe(record.as_record());
            }
            diagnostics.observe(record.as_record(), &opened.reference)?;
            cache.push(record, &opened.reference, &catalog, &capture_budget)
        })
        .map_err(|e| e.to_string())?;
        cache.finish()?;
        profiles.push(diagnostics.finish(&input_cycles)?);
        map_elapsed += start.elapsed();
        let start = Instant::now();
        let memory = MemoryBudget::new(opened.with_indexes - cache.retained_bytes())
            .map_err(|e| e.to_string())?;
        let quant = Quantification {
            reference: &opened.reference,
            records: &cache,
            scratch: dir.path(),
            memory: &memory,
            spill: &spill,
        };
        // Retained placements replay directly; writing and rescanning a plan
        // adds temporary I/O without a consistent small-screen benefit.
        let group_plan = (cache.spilled()
            && members.len() > 1
            && request.molecule_grouping == MoleculeGroupingPolicy::Coordinate)
            .then(|| quant.plan(&catalog.sources()[0]))
            .transpose()?;
        // Decode a disk-backed placement only once for each pair of masks.
        // Never scale simultaneous reducers, nor their working memory, with
        // the number of conditions. Retained placements need no decode.
        let width = if group_plan.is_some() { 2 } else { 1 };
        for chunk in members.chunks(width) {
            let masks = chunk
                .iter()
                .map(|&id| {
                    (
                        plan.conditions[id].intervals(),
                        (!neighbors[id].is_empty()).then(|| call_file(id)),
                    )
                })
                .collect::<Vec<_>>();
            let measured = quant.counts(&catalog.sources()[0], &masks, group_plan.as_deref())?;
            for (&id, result) in chunk.iter().zip(measured) {
                counts[id] = result;
                at[id] = j;
                ready[id] = true;
                for (from, to) in neighbors[id].clone() {
                    if ready[from] && ready[to] {
                        compared.insert(
                            (from, to),
                            calls::compare(&call_file(from), &call_file(to))?,
                        );
                        for endpoint in [from, to] {
                            neighbors[endpoint].remove(&(from, to));
                            if neighbors[endpoint].is_empty() {
                                fs::remove_file(call_file(endpoint)).map_err(|e| e.to_string())?;
                            }
                        }
                    }
                }
            }
        }
        quant_elapsed += start.elapsed();
    }
    let mut placement_deltas = BTreeMap::new();
    let mut comparisons = Vec::with_capacity(plan.edges.len());
    for e in plan.edges {
        let key = (at[e.from], at[e.to]);
        if key.0 != key.1 && !placement_deltas.contains_key(&key) {
            placement_deltas.insert(key, profiles[key.0].compare(&profiles[key.1])?);
        }
        comparisons.push(Comparison {
            from: e.from,
            to: e.to,
            axis: e.axis,
            along: e.along,
            kind: e.kind,
            placement: placement_deltas.get(&key).cloned(),
            molecular: compared[&(e.from, e.to)].clone(),
        });
    }
    let placements = plan
        .groups
        .into_iter()
        .zip(profiles)
        .map(|((trim, _), p)| PlacementRow {
            trim,
            diagnostics: p.counts,
        })
        .collect();
    let conditions = plan
        .conditions
        .into_iter()
        .zip(plan.names)
        .enumerate()
        .map(|(id, (setting, names))| ConditionRow {
            setting,
            placement: at[id],
            names,
            counts: counts[id],
        })
        .collect();
    let report = Report {
        paired,
        molecule_grouping: request.molecule_grouping,
        reference: opened.reference.reference_id().to_owned(),
        requested_pairs: request.pairs,
        actual_pairs: actual,
        prefix_id,
        argv: common_args,
        conditions,
        sweep: plan.sweep,
        placements,
        comparisons,
    };
    report::write(staged.path(), &report)?;
    eprintln!("citlali: {actual} {unit}; mapping/diagnostics {:.3}s; quantification/comparison {:.3}s; sort spill high-water {} bytes",map_elapsed.as_secs_f64(),quant_elapsed.as_secs_f64(),spill.high_water_bytes());
    temp.close().map_err(|e| e.to_string())?;
    staged.publish().map_err(|e| e.to_string())
}
