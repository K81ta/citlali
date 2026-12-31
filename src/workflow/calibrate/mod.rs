//! Measure end settings on one input prefix, using the ordinary mapper and molecule reducer.
use self::{
    diagnostics::{InputCycles, PlacementDiagnostics, PlacementProfile},
    plan::{Condition, Plan},
    report::{Comparison, ConditionRow, PlacementRow, Report},
};
use super::command::{
    external_sort_config, fragment_interpreter, make_catalog, open_mapping, AdapterPlan,
    AdapterPreset,
};
use crate::fragment_record::artifact::{ArtifactMetadata, ArtifactReader, ArtifactWriter};
use crate::fragment_record::{
    AnalysisMode, FragmentEndIntervals, LibraryMetadata, MoleculeGroupingPolicy,
};
use crate::input::FastqInput;
use crate::mapper::runtime::{run_captured_records, MapperRunContext};
use crate::methylation::aggregation::{BismarkCoverageConfig, MolecularMethylationConsumer};
use crate::molecule::MoleculeConsumer;
use crate::reference::CanonicalReference;
use crate::runtime::{
    budget::resolve_memory_budget, external_sort::SpillDiskTracker, memory::Capacity,
    publish::StagedDir, status,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::{Path, PathBuf},
    time::Instant,
};

mod calls;
mod diagnostics;
mod plan;
mod report;
pub(crate) use plan::{Axis, SweepRange};

pub(crate) struct Request {
    pub reference: PathBuf,
    pub input: FastqInput<Vec<PathBuf>>,
    pub output: PathBuf,
    pub temp_dir: Option<PathBuf>,
    pub mode: AnalysisMode,
    pub max_mate_gap: u64,
    pub adapter: AdapterPreset,
    pub adapters: [Option<String>; 2],
    pub threads: Option<usize>,
    pub memory: Option<u64>,
    pub end_intervals: FragmentEndIntervals,
    pub pairs: u64,
    pub ends: Vec<Axis>,
    pub trim_range: Option<SweepRange>,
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

fn directionality(mode: AnalysisMode) -> &'static str {
    match mode {
        AnalysisMode::MethDirectional => "directional",
        AnalysisMode::MethPbat => "pbat",
        AnalysisMode::Meth => "non-directional",
        AnalysisMode::Dna => unreachable!(),
    }
}

fn native_args(request: &Request) -> Vec<String> {
    let direction = directionality(request.mode);
    let mut argv: Vec<_> = ["citlali", "run", "meth", "-r", "REF"]
        .map(str::to_owned)
        .into();
    let mut files = |flag: &str, label: &str, count| {
        argv.push(flag.to_owned());
        if count == 1 {
            argv.push(label.to_owned());
        } else {
            argv.extend((1..=count).map(|lane| format!("{label}_L{lane}")));
        }
    };
    match &request.input {
        FastqInput::Single(paths) => files("-1", "R1", paths.len()),
        FastqInput::Paired { r1, r2 } => {
            files("-1", "R1", r1.len());
            files("-2", "R2", r2.len());
        }
        FastqInput::Interleaved(paths) => files("--interleaved", "READS", paths.len()),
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
    if request.input.is_paired() {
        argv.extend([
            "--max-mate-gap".to_owned(),
            request.max_mate_gap.to_string(),
        ]);
    }
    let end_3p = clap::ValueEnum::to_possible_value(&request.end_intervals.end_3p);
    let end_3p = end_3p.expect("listed value").get_name().to_owned();
    argv.extend(["--end-3p".to_owned(), end_3p]);
    if request.molecule_grouping == MoleculeGroupingPolicy::None {
        argv.push("--no-dedup".to_owned());
    }
    argv
}

fn quantify(
    reference: &CanonicalReference,
    source: &LibraryMetadata,
    records: &Path,
    scratch: &Path,
    memory: &Capacity,
    calls_path: Option<PathBuf>,
    spill: &SpillDiskTracker,
) -> Result<Counts, String> {
    let mut reader = ArtifactReader::open(records, reference, memory)?;
    let reader_bytes = reader.plan_blocks(0)?;
    let remaining = memory.after(reader_bytes)?;
    let grouping = remaining.share(3)?;
    let evidence = remaining.after(grouping.limit_bytes())?;
    let coverage = BismarkCoverageConfig::calibration(calls_path);
    let ends = source.end_intervals;
    let mut meth = MolecularMethylationConsumer::new(
        reference,
        coverage,
        ends,
        ends.end_3p,
        &external_sort_config(scratch.join("quant-sort")),
        &evidence,
        spill,
    )?;
    let mut groups = MoleculeConsumer::new(
        source.molecule_grouping,
        external_sort_config(scratch.join("molecule-sort")),
        &grouping,
        spill,
    )?;
    while let Some(record) = reader.next_record()? {
        crate::runtime::cancel::check()?;
        let prepared = groups.grouping().prepare(
            &record,
            Some(|| meth.builder().prepare(&record, evidence.limit_bytes())),
        )?;
        groups.push(prepared, Some(&mut meth))?;
    }
    reader.finish()?;
    groups.finish(None, Some(&mut meth))?;
    let metrics = meth.finish()?;
    let cg = metrics.details.context_calls.cg;
    Ok(Counts {
        methylated: cg.methylated,
        unmethylated: cg.unmethylated,
        no_calls: cg.no_call,
        sites: cg.callable_sites.expect("CpG sites are counted"),
    })
}

fn string_bytes(values: &Vec<String>) -> usize {
    crate::runtime::memory::vec_bytes(values) + values.iter().map(String::capacity).sum::<usize>()
}

/// The complete prefix is on disk, so the longest raw read of each
/// mate is known. Every trim retains at most four end profiles per mate.
/// One more set overlaps flattening, and the common raw profile has two.
fn profile_bytes(
    plan: &Plan,
    lengths: [usize; 2],
    reference: &CanonicalReference,
    command_bytes: usize,
) -> Result<usize, String> {
    let overflow = "calibration profile size overflow";
    let groups = plan.groups.len();
    let cycles = lengths[0]
        .checked_add(lengths[1])
        .and_then(|n| n.checked_mul(size_of::<diagnostics::DiagnosticCycle>()))
        .and_then(|n| n.checked_mul(groups.saturating_mul(4).saturating_add(6)))
        .ok_or(overflow)?;
    // The contig counters can only address dictionary names. Finished
    // length histograms keep the dense prefix and a handle to their tail.
    let dictionary = reference
        .contigs()
        .iter()
        .try_fold(0usize, |sum, c| {
            sum.checked_add(size_of::<(String, u64)>() + c.name.len())
        })
        .ok_or(overflow)?;
    let retained = dictionary
        .checked_add(
            size_of::<PlacementProfile>() + crate::report::qc::GroupSizes::MAX_PREFIX_BYTES,
        )
        .and_then(|n| n.checked_mul(groups))
        .and_then(|n| n.checked_add(reference.contigs().len() * size_of::<u64>()))
        .ok_or(overflow)?;
    let settings = plan
        .conditions
        .len()
        .saturating_mul(size_of::<ConditionRow>() + size_of::<Counts>())
        .saturating_add(plan.edges.len().saturating_mul(2 * size_of::<Comparison>()))
        .saturating_add(command_bytes)
        .saturating_add(plan.names.iter().map(string_bytes).sum::<usize>());
    cycles
        .checked_add(retained)
        .and_then(|n| n.checked_add(settings))
        .ok_or_else(|| overflow.into())
}

pub(crate) fn execute(request: Request) -> Result<(), String> {
    let memory = resolve_memory_budget(request.memory)?;
    let paired = request.input.is_paired();
    let mut common_args = native_args(&request);
    let unit = if paired { "pairs" } else { "reads" };
    let plan = Plan::new(
        Condition::from(request.end_intervals),
        &request.ends,
        request.trim_range,
        request.cases.as_deref(),
        paired,
        memory.budget_bytes,
    )?;
    let inputs = request.input.into_lanes()?;
    status(format_args!(
        "{} distinct placements, {} distinct quantifications on the same first {} {unit}",
        plan.groups.len(),
        plan.conditions.len(),
        request.pairs
    ));
    let adapter_plan = AdapterPlan::new(
        request.adapter,
        paired,
        request.adapters.each_ref().map(|v| v.as_deref()),
    )?;
    let mut detector = adapter_plan.detector(request.mode);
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
    let mut lengths = [0; 2];
    let (prefix, actual, prefix_id) = crate::input::fastq_prefix(
        inputs,
        scratch,
        request.pairs,
        opened.with_indexes / 4,
        |records| {
            for (role, raw) in records.iter() {
                lengths[role.index()] = lengths[role.index()].max(raw.sequence.len());
            }
            if let Some(detector) = &mut detector {
                detector.observe(records);
            }
        },
    )?;
    let (adapters, selection) = adapter_plan.resolve(detector, request.end_intervals.end_3p);
    let inherits_kit = request.adapters[0].is_none() || (paired && request.adapters[1].is_none());
    if inherits_kit
        && (request.adapter != AdapterPreset::Auto
            || request.pairs < crate::fragment::adapters::DETECT_MAX_FRAGMENTS)
    {
        let kit = selection
            .kit
            .and_then(|kit| clap::ValueEnum::to_possible_value(&kit));
        common_args.extend([
            "--adapter".to_owned(),
            kit.as_ref().map_or("none", |k| k.get_name()).to_owned(),
        ]);
    }
    let n = plan.conditions.len();
    let mut at = vec![0; n];
    let working = Capacity::new(opened.with_indexes)
        .map_err(|e| e.to_string())?
        .after(profile_bytes(
            &plan,
            lengths,
            &opened.reference,
            string_bytes(&common_args),
        )?)
        .map_err(|e| format!("calibration diagnostics: {e}"))?;
    let (runtime, stream) = crate::mapper::production::runtime_config(
        request.max_mate_gap,
        opened.threads,
        working.limit_bytes(),
    )?;
    let stream = Capacity::new(stream).map_err(|e| e.to_string())?;
    let length_capacity = stream.share(8)?;
    let capture_budget = stream.after(length_capacity.limit_bytes())?;
    let mut profiles: Vec<PlacementProfile> = Vec::with_capacity(plan.groups.len());
    let mut input_cycles = InputCycles::with_lengths(lengths);
    let mut counts = vec![Counts::default(); n];
    let mut ready = vec![false; n];
    let mut compared = BTreeMap::new();
    let mut neighbors = vec![BTreeSet::new(); n];
    let mut journal_trims = BTreeSet::new();
    for edge in &plan.edges {
        let from = plan.conditions[edge.from].trim;
        let to = plan.conditions[edge.to].trim;
        if from != to {
            journal_trims.extend([from, to]);
        }
        neighbors[edge.from].insert((edge.from, edge.to));
        neighbors[edge.to].insert((edge.from, edge.to));
    }
    let end_3p = request.end_intervals.end_3p;
    let call_file = |id| scratch.join(format!("calls-{id}"));
    let spill = SpillDiskTracker::new();
    let mut map_elapsed = std::time::Duration::ZERO;
    let mut quant_elapsed = std::time::Duration::ZERO;
    for (j, (trim, members)) in plan.groups.iter().enumerate() {
        // Only one trim is live. All ignore settings replay the same journal.
        let dir = tempfile::tempdir_in(scratch).map_err(|e| e.to_string())?;
        let setting = Condition {
            trim: *trim,
            ignore: [0; 4],
        }
        .intervals(end_3p);
        let catalog = make_catalog(
            request.mode,
            &opened.reference,
            LibraryMetadata {
                adapter_selection: Some(selection),
                ..LibraryMetadata::new(paired, setting)
            },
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
        let mut contig_counts = vec![0; opened.reference.contigs().len()];
        let mut length_qc = crate::report::qc::GroupSizes::new(
            &external_sort_config(dir.path().join("length-sort")),
            &length_capacity,
            &spill,
        )?;
        let path = dir.path().join("placement.citlali-fragments");
        let metadata = ArtifactMetadata::new(&catalog, &opened.reference, &capture_budget)?;
        let mut writer = ArtifactWriter::create(&path, &metadata, 1024 * 1024, &capture_budget)?;
        drop(metadata);
        let mut diagnostics =
            PlacementDiagnostics::new(scratch, setting, journal_trims.contains(trim), lengths)?;
        let start = Instant::now();
        run_captured_records(vec![prefix.clone()], ctx, runtime, |record| {
            // Mapping preserves the raw FASTQ bytes, including unmapped mates.
            if j == 0 {
                input_cycles.observe(record.as_record());
            }
            diagnostics.observe(
                record.as_record(),
                &opened.reference,
                &mut length_qc,
                &mut contig_counts,
            )?;
            writer.push_captured(&record).map_err(String::from)
        })
        .map_err(|e| e.to_string())?;
        writer.complete()?;
        let mut profile = diagnostics.finish(&input_cycles)?;
        profile.counts.lengths.known = length_qc.finish()?;
        profile.counts.set_contigs(&opened.reference, contig_counts);
        profiles.push(profile);
        map_elapsed += start.elapsed();
        let start = Instant::now();
        for &id in members {
            at[id] = j;
            let must_compare = !neighbors[id].is_empty();
            let source = LibraryMetadata {
                end_intervals: plan.conditions[id].intervals(end_3p),
                ..catalog.library().clone()
            };
            counts[id] = quantify(
                &opened.reference,
                &source,
                &path,
                dir.path(),
                &working,
                must_compare.then(|| call_file(id)),
                &spill,
            )?;
            ready[id] = true;
            for (from, to) in neighbors[id].clone() {
                if ready[from] && ready[to] {
                    compared.insert(
                        (from, to),
                        calls::compare(&call_file(from), &call_file(to), working)?,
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
            common: &common_args,
            paired,
            setting,
            placement: at[id],
            names,
            counts: counts[id],
        })
        .collect();
    let report = Report {
        directionality: directionality(request.mode),
        adapter_mode: selection.mode,
        adapter_kit: selection.kit,
        paired,
        end_3p,
        molecule_grouping: request.molecule_grouping,
        reference: opened.reference.reference_id().to_owned(),
        requested_pairs: request.pairs,
        actual_pairs: actual,
        prefix_id: crate::runtime::digest::hex_lower(&prefix_id),
        conditions,
        sweep: plan.sweep,
        placements,
        comparisons,
    };
    report::write(staged.path(), &report)?;
    status(format_args!(
        "{actual} {unit}; mapping/diagnostics {:.3}s; quantification/comparison {:.3}s",
        map_elapsed.as_secs_f64(),
        quant_elapsed.as_secs_f64()
    ));
    temp.close().map_err(|e| e.to_string())?;
    staged.publish().map_err(|e| e.to_string())
}
