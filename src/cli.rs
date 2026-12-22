mod calibrate;
use clap::builder::{PossibleValue, PossibleValuesParser, TypedValueParser};
use clap::{Args, CommandFactory, Parser, Subcommand, ValueEnum};
use std::io::{self, Write};
use std::path::PathBuf;
use std::process::ExitCode;

use crate::fragment_record::AnalysisMode;
use crate::output::bam::{BamOptions, BamProjection, SamPlatform};
use crate::reference::{
    prepare_reference_with_components, PrepareComponents, PrepareResourceRequest,
};
use crate::runtime::budget::parse_memory_size;
use crate::workflow::command::{
    execute_export, execute_run, AnalysisRunRequest, EndLengths, MethDirectionality, OutputRequest,
    OutputSet,
};
use crate::workflow::WorkflowSummary;

const EMIT_HELP: &str = "\
Outputs to write, comma-separated. A selection replaces the default,
which is bam,coverage for methylation and bam for DNA
bam              alignments
coverage         CpG counts, one row per strand
merged-coverage  CpG counts, both strands in one row
cpg-report       every CpG in the reference, Bismark layout
cx-report        covered CG, CHG and CHH cytosines, Bismark layout
pat              CpG patterns of single molecules, for wgbstools";
const PLATFORM_HELP: &str = "Sequencing platform for this BAM read group (SAM PL, e.g. ILLUMINA)";

#[derive(Debug, Parser)]
#[command(
    name = "citlali",
    version,
    about = env!("CARGO_PKG_DESCRIPTION"),
    disable_help_subcommand = true,
    propagate_version = true,
    color = clap::ColorChoice::Never,
    after_help = "Results go to --out; status/errors to stderr. Successful commands leave stdout empty."
)]
pub struct Cli {
    #[command(subcommand)]
    pub command: TopLevelCommand,
}

#[derive(Debug, Subcommand)]
pub enum TopLevelCommand {
    #[command(about = "Prepare a reference for DNA and methylation")]
    Prepare(PrepareArgs),
    #[command(about = "Paired-end mapping workflows", disable_help_subcommand = true)]
    Run {
        #[command(subcommand)]
        command: Box<RunCommand>,
    },
    #[command(
        about = "Screen end settings on an input prefix",
        disable_help_subcommand = true
    )]
    Calibrate {
        #[command(subcommand)]
        command: Box<calibrate::CalibrateCommand>,
    },
    #[command(about = "Regenerate outputs from a fragment artifact")]
    Export(ExportArgs),
}
#[derive(Debug, Args)]
#[command(next_display_order = 10)]
pub struct PrepareArgs {
    #[arg(
        display_order = 0,
        value_name = "FASTA",
        help = "Reference FASTA, plain or gzip-compressed"
    )]
    pub input: PathBuf,
    #[arg(
        display_order = 1,
        short = 'o',
        long = "out",
        value_name = "DIR",
        help = "New prepared-reference directory (must not already exist)"
    )]
    pub output: PathBuf,
    #[arg(
        short = 'i',
        long,
        value_delimiter = ',',
        value_name = "NAME",
        default_value = "dna,meth",
        help = "Indexes to build (comma-separated: dna,meth)"
    )]
    pub indexes: Vec<PrepareIndex>,
    #[arg(
        short = 't',
        long,
        value_name = "N",
        help = "CPU ceiling; memory may limit workers (default: available CPUs)"
    )]
    pub threads: Option<usize>,
    #[arg(
        short = 'm',
        long = "mem",
        value_name = "SIZE",
        value_parser = parse_memory_size,
        help = "Memory budget, e.g. 12GiB (default: detected memory with headroom)"
    )]
    pub memory: Option<u64>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum PrepareIndex {
    Dna,
    Meth,
}

#[derive(Debug, Subcommand)]
pub enum RunCommand {
    #[command(
        about = "Map paired-end DNA reads",
        mut_arg("emit", |arg| {
            arg.value_parser(PossibleValuesParser::new(["bam"]).map(|_| Emit::Bam))
                .help("Outputs to write. DNA libraries have only bam, the default")
        })
    )]
    Dna(RunArgs),
    #[command(about = "Map paired-end methylation reads and count CpG methylation")]
    Meth(MethRunArgs),
}

#[derive(Debug, Args)]
#[command(
    next_display_order = 10,
    after_help = "Default adapter candidates: known Illumina adapters. Fragment artifacts are saved unless --no-fragments is given."
)]
pub struct RunArgs {
    #[command(flatten)]
    pub input: MappingArgs,
    #[command(flatten)]
    pub emit: OutputSelection,
    #[arg(long, help = "Do not save the fragment artifact for later export")]
    pub no_fragments: bool,
    #[arg(
        long = "rg",
        value_name = "ID",
        help = "BAM read-group ID (default: citlali-source-1)"
    )]
    pub read_group: Option<String>,
    #[arg(long, value_name = "NAME", help = PLATFORM_HELP)]
    pub platform: Option<SamPlatform>,
    #[arg(
        long,
        value_name = "NAME",
        help = "Sample metadata label (default BAM label: sample-1)"
    )]
    pub sample: Option<String>,
    #[arg(
        long,
        value_name = "NAME",
        help = "Library metadata label (default BAM label: library-1)"
    )]
    pub library: Option<String>,
}

#[derive(Debug, Args)]
#[command(next_display_order = 10)]
pub struct MappingArgs {
    #[arg(
        display_order = 0,
        short = 'r',
        long = "ref",
        value_name = "DIR",
        help = "Prepared reference directory"
    )]
    pub reference: PathBuf,
    #[arg(
        display_order = 1,
        short = '1',
        long,
        value_name = "FASTQ",
        help = "R1 reads (plain or gzip FASTQ)"
    )]
    pub r1: PathBuf,
    #[arg(
        short = '2',
        long,
        value_name = "FASTQ",
        help = "R2 reads (plain or gzip FASTQ)"
    )]
    pub r2: PathBuf,
    #[arg(
        display_order = 2,
        short = 'o',
        long = "out",
        value_name = "DIR",
        help = "New directory for results and reports"
    )]
    pub output: PathBuf,
    #[arg(
        long = "adapter1",
        value_name = "SEQUENCE",
        help = "R1 adapter (A/C/G/T), or none to disable R1 adapter candidates"
    )]
    pub adapter_r1: Option<String>,
    #[arg(
        long = "adapter2",
        value_name = "SEQUENCE",
        help = "R2 adapter (A/C/G/T), or none to disable R2 adapter candidates"
    )]
    pub adapter_r2: Option<String>,
    #[arg(
        short = 't',
        long,
        value_name = "N",
        help = "CPU ceiling. Memory may limit workers (default: available CPUs)"
    )]
    pub threads: Option<usize>,
    #[arg(
        short = 'm',
        long = "mem",
        value_name = "SIZE",
        value_parser = parse_memory_size,
        help = "Memory budget in B/KiB/MiB/GiB/TiB (default: detected memory with headroom)"
    )]
    pub memory: Option<u64>,
    #[arg(
        short = 'T',
        long = "tmp",
        value_name = "DIR",
        help = "Existing scratch directory (default: beside output)"
    )]
    pub temp_dir: Option<PathBuf>,
    #[arg(
        long = "trim",
        value_name = "BP",
        default_value_t = EndLengths::default(),
        help = "Exclude fragment positions inward from 5′ ends from alignment and quantification (one value or R1,R2)"
    )]
    pub primer_length: EndLengths,
    #[arg(
        long = "trim-3p",
        value_name = "BP",
        default_value_t = EndLengths::default(),
        help = "Exclude fragment positions inward from template 3′ ends from alignment and quantification (one value or R1,R2)"
    )]
    pub primer_length_3p: EndLengths,
}

#[derive(Debug, Args)]
pub struct MethRunArgs {
    #[command(flatten)]
    pub common: RunArgs,
    #[command(flatten)]
    pub settings: MethSettings,
    #[arg(long, help = "Omit M-bias diagnosis from methylation reports")]
    pub no_mbias: bool,
}
#[derive(Debug, Args)]
pub struct MethSettings {
    #[arg(
        short = 'd',
        long = "direction",
        value_name = "MODE",
        display_order = 3,
        value_enum,
        help = "Methylation library direction"
    )]
    pub directionality: MethDirectionality,
    #[arg(
        long = "ignore",
        value_name = "BP",
        default_value_t = EndLengths::default(),
        help = "Additional fragment positions after 5′ trim excluded only from quantification (one value or R1,R2)"
    )]
    pub mbias_length: EndLengths,
    #[arg(
        long = "ignore-3p",
        value_name = "BP",
        default_value_t = EndLengths::default(),
        help = "Additional fragment positions after 3′ trim excluded only from quantification (one value or R1,R2)"
    )]
    pub mbias_length_3p: EndLengths,
}
#[derive(Debug, Args)]
#[command(next_display_order = 10)]
pub struct ExportArgs {
    #[command(flatten)]
    pub emit: OutputSelection,
    #[arg(long, help = "Omit M-bias diagnosis from methylation reports")]
    pub no_mbias: bool,
    #[arg(
        long = "projection",
        value_enum,
        help = "BAM projection for external tools (default raw)"
    )]
    pub bam_projection: Option<crate::output::bam::BamProjection>,
    #[arg(long, value_name = "NAME", help = PLATFORM_HELP)]
    pub platform: Option<SamPlatform>,
    #[arg(
        display_order = 0,
        short = 'r',
        long = "ref",
        value_name = "DIR",
        help = "Prepared reference matching the fragment artifact"
    )]
    pub reference: PathBuf,
    #[arg(
        display_order = 1,
        value_name = "FILE",
        help = "Completed mapping.citlali-fragments artifact (FASTQ is unnecessary)"
    )]
    pub artifact: PathBuf,
    #[arg(
        display_order = 2,
        short = 'o',
        long = "out",
        value_name = "DIR",
        help = "New directory for regenerated results and reports"
    )]
    pub output: PathBuf,
    #[arg(short = 'm', long = "mem", value_name = "SIZE", value_parser = parse_memory_size,
        help = "Memory budget in B/KiB/MiB/GiB/TiB (default: detected memory with headroom)")]
    pub memory: Option<u64>,
    #[arg(
        short = 'T',
        long = "tmp",
        value_name = "DIR",
        help = "Existing scratch directory (default: beside output)"
    )]
    pub temp_dir: Option<PathBuf>,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
enum Emit {
    Bam,
    Coverage,
    Pat,
    MergedCoverage,
    CpgReport,
    CxReport,
}

#[derive(Debug, Default, Args)]
pub struct OutputSelection {
    #[arg(
        short = 'e',
        long,
        value_enum,
        value_delimiter = ',',
        value_name = "NAME",
        hide_possible_values = true,
        help = EMIT_HELP
    )]
    emit: Vec<Emit>,
}

impl OutputSelection {
    fn request(&self, mbias_report: bool) -> Result<OutputRequest, String> {
        if self
            .emit
            .iter()
            .enumerate()
            .any(|(i, item)| self.emit[..i].contains(item))
        {
            return Err("--emit repeats an output".to_owned());
        }
        let has = |output| self.emit.contains(&output);
        let emit = match (self.emit.is_empty(), has(Emit::Bam), has(Emit::Coverage)) {
            (true, _, _) | (_, true, true) => OutputSet::All,
            (_, true, false) => OutputSet::Bam,
            (_, false, true) => OutputSet::Coverage,
            _ => OutputSet::None,
        };
        Ok(OutputRequest {
            emit,
            require_methylation: has(Emit::Coverage),
            pat: has(Emit::Pat),
            cx_report: has(Emit::CxReport),
            cpg_report: has(Emit::CpgReport),
            merged_coverage: has(Emit::MergedCoverage),
            mbias_report,
        })
    }
}

impl ValueEnum for MethDirectionality {
    fn value_variants<'a>() -> &'a [Self] {
        &[Self::Directional, Self::Pbat, Self::NonDirectional]
    }
    fn to_possible_value(&self) -> Option<PossibleValue> {
        Some(PossibleValue::new(match self {
            Self::Directional => "directional",
            Self::Pbat => "pbat",
            Self::NonDirectional => "non-directional",
        }))
    }
}

impl ValueEnum for BamProjection {
    fn value_variants<'a>() -> &'a [Self] {
        &[Self::Raw, Self::Quantification]
    }
    fn to_possible_value(&self) -> Option<PossibleValue> {
        Some(PossibleValue::new(match self {
            Self::Raw => "raw",
            Self::Quantification => "quantification",
        }))
    }
}

pub fn command() -> clap::Command {
    Cli::command()
}

pub fn run() -> ExitCode {
    let cli = Cli::parse();
    match dispatch(cli) {
        Ok(()) => ExitCode::SUCCESS,
        Err(message) => {
            let _ = writeln!(io::stderr().lock(), "citlali: error: {message}");
            ExitCode::FAILURE
        }
    }
}

fn dispatch(cli: Cli) -> Result<(), String> {
    match cli.command {
        TopLevelCommand::Calibrate { command } => calibrate::dispatch(*command),
        TopLevelCommand::Prepare(args) => run_prepare(args),
        TopLevelCommand::Export(args) => run_export(args),
        TopLevelCommand::Run { command } => dispatch_run(*command),
    }
}

fn dispatch_run(command: RunCommand) -> Result<(), String> {
    let request = match command {
        RunCommand::Dna(args) => {
            let outputs = args.emit.request(false)?;
            analysis_request(
                args,
                AnalysisMode::Dna,
                EndLengths::default(),
                EndLengths::default(),
                outputs,
            )?
        }
        RunCommand::Meth(args) => AnalysisRunRequest::try_from(args)?,
    };
    status(format_args!(
        "mapping paired reads into {}",
        request.output.display()
    ))?;
    let summary = execute_run(request).map_err(|error| error.to_string())?;
    workflow_status(&summary)
}

impl TryFrom<MethRunArgs> for AnalysisRunRequest {
    type Error = String;

    fn try_from(args: MethRunArgs) -> Result<Self, Self::Error> {
        let mode = args.settings.directionality.mode();
        let outputs = args.common.emit.request(!args.no_mbias)?;
        analysis_request(
            args.common,
            mode,
            args.settings.mbias_length,
            args.settings.mbias_length_3p,
            outputs,
        )
    }
}

impl MethDirectionality {
    fn mode(self) -> AnalysisMode {
        match self {
            MethDirectionality::Directional => AnalysisMode::MethDirectional,
            MethDirectionality::NonDirectional => AnalysisMode::Meth,
            MethDirectionality::Pbat => AnalysisMode::MethPbat,
        }
    }
}

fn bam_options(
    emit: OutputSet,
    platform: Option<SamPlatform>,
    projection: Option<BamProjection>,
) -> Result<BamOptions, String> {
    if !emit.bam() {
        if platform.is_some() {
            return Err("--platform requires BAM output".to_owned());
        }
        if projection.is_some() {
            return Err("--projection requires BAM output".to_owned());
        }
    }
    Ok(BamOptions {
        projection: projection.unwrap_or_default(),
        platform,
    })
}

fn analysis_request(
    args: RunArgs,
    mode: AnalysisMode,
    mbias_length: EndLengths,
    mbias_length_3p: EndLengths,
    outputs: OutputRequest,
) -> Result<AnalysisRunRequest, String> {
    let bam = bam_options(outputs.emit, args.platform, None)?;
    Ok(AnalysisRunRequest {
        mode,
        reference: args.input.reference,
        r1: args.input.r1,
        r2: args.input.r2,
        output: args.input.output,
        adapter_r1: args.input.adapter_r1,
        adapter_r2: args.input.adapter_r2,
        read_group: args.read_group,
        sample: args.sample,
        library: args.library,
        threads: args.input.threads,
        memory_bytes: args.input.memory,
        temp_dir: args.input.temp_dir,
        primer_length: args.input.primer_length,
        mbias_length,
        primer_length_3p: args.input.primer_length_3p,
        mbias_length_3p,
        save_fragments: !args.no_fragments,
        bam,
        outputs,
    })
}

fn run_export(args: ExportArgs) -> Result<(), String> {
    let outputs = args.emit.request(!args.no_mbias)?;
    let bam = bam_options(outputs.emit, args.platform, args.bam_projection)?;
    status("exporting outputs from the completed fragment artifact")?;
    let summary = execute_export(
        &args.reference,
        &args.artifact,
        args.output,
        args.memory,
        args.temp_dir.as_deref(),
        outputs,
        bam,
    )
    .map_err(|error| error.to_string())?;
    workflow_status(&summary)
}
fn run_prepare(args: PrepareArgs) -> Result<(), String> {
    status(format_args!(
        "preparing reference: {}",
        args.input.display()
    ))?;
    let selected = match (
        args.indexes.contains(&PrepareIndex::Dna),
        args.indexes.contains(&PrepareIndex::Meth),
    ) {
        (true, false) => PrepareComponents::Dna,
        (false, true) => PrepareComponents::Meth,
        _ => PrepareComponents::All,
    };
    let outcome = prepare_reference_with_components(
        &args.input,
        &args.output,
        &PrepareResourceRequest {
            memory_bytes: args.memory,
            threads: args.threads,
        },
        selected,
    )
    .map_err(|error| error.to_string())?;
    status(format_args!(
        "reference prepared: {} ({} contigs, {} bases; ID {})",
        outcome.output.display(),
        outcome.contig_count,
        outcome.base_count,
        outcome.reference_id
    ))?;
    let plan = &outcome.resource_plan;
    status(format_args!(
        "preparation workers: {}, memory budget: {} bytes",
        plan.worker_count, plan.memory_budget_bytes
    ))?;
    Ok(())
}

fn workflow_status(summary: &WorkflowSummary) -> Result<(), String> {
    let mapping = &summary.mapping_summary;
    let results = &summary.execution_summary;
    status(format_args!(
        "{} {} complete: {}/{} fragments mapped, workflow time: {:.2} s",
        summary.mode,
        results.invocation,
        mapping.mapped,
        mapping.fragments,
        results.wall_time_ms as f64 / 1000.0
    ))?;
    if let Some(workers) = results.mapping_workers {
        status(format_args!("mapping workers: {workers}"))?;
    }
    if let Some(memory) = results.memory {
        status(format_args!("memory budget: {} bytes", memory.budget_bytes))?;
    }
    if let Some(bam) = &results.bam {
        status(format_args!("BAM: {}", bam.display()))?;
    }
    if let Some(coverage) = &results.coverage {
        status(format_args!("CpG coverage: {}", coverage.display()))?;
    }
    if results.invocation == "run"
        && let Some(artifact) = &results.artifact
    {
        if let Ok(info) = std::fs::metadata(artifact) {
            status(format_args!(
                "fragment artifact: {} ({} bytes)",
                artifact.display(),
                info.len()
            ))?;
        } else {
            status(format_args!("fragment artifact: {}", artifact.display()))?;
        }
    }
    Ok(())
}

fn status(message: impl std::fmt::Display) -> Result<(), String> {
    writeln!(io::stderr().lock(), "citlali: {message}")
        .map_err(|error| format!("write status to stderr: {error}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn command_definition_is_consistent() {
        command().debug_assert();
    }
}
