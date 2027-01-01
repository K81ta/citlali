mod calibrate;
use crate::runtime::status;
use clap::builder::{PossibleValue, PossibleValuesParser, TypedValueParser};
use clap::{Args, CommandFactory, Parser, Subcommand, ValueEnum};
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::sync::LazyLock;

use crate::fragment_record::artifact::FORMAT_VERSION;
use crate::fragment_record::{
    AnalysisMode, End3p, EndLengthArg, FragmentEndIntervals, MoleculeGroupingPolicy,
    ReadGroupOverrides, SamPlatform,
};
use crate::input::FastqInput;
use crate::reference::{
    prepare_reference_with_components, PrepareComponents, PrepareResourceRequest,
    ARTIFACT_FORMAT_VERSION,
};
use crate::runtime::budget::parse_memory_size;
use crate::workflow::command::{
    execute_export, execute_run, AnalysisRunRequest, EndLengths, MethDirectionality, OutputKind,
    OutputRequest, Outputs,
};
use crate::workflow::{
    NonConversionContext, NonConversionFilter, NonConversionRate, WorkflowSummary,
};
use std::num::NonZeroU64;

const EMIT_HELP: &str = "\
Outputs to write, comma-separated. A selection replaces the default,
which is bam,coverage for methylation and bam for DNA
bam              alignments
coverage         CpG counts, one row per strand
merged-coverage  CpG counts, both strands in one row
cpg-report       reference CpGs including uncovered sites, Bismark layout
cx-report        covered CG, CHG and CHH cytosines, Bismark layout
                 Both reports omit some rows at contig ends.
pat              CpG patterns of single molecules, for wgbstools
fragment-length-methylation  molecular CpG counts by physical length (export only)";
const DIRECTION_HELP: &str = "\
Strands that R1 comes from
directional      original strands (OT/OB), the usual WGBS and EM-seq library
pbat             complementary strands (CTOT/CTOB)
non-directional  both";
const TRIM_HELP: &str = "\
Bases at the start (5′ end) of each read to leave out of alignment and
methylation counting: one value for both mates or R1,R2";
const TRIM_3P_HELP: &str = "\
The same at the end (3′ end) of each read. If the read runs into the adapter,
counted back from the last base before it";
const END_3P_HELP: &str = "\
Where 3′ lengths start: read cuts the end of every read; fragment cuts only
bases near a known end of the fragment";
const IGNORE_HELP: &str = "\
Further bases after --trim to leave out of methylation counting only:
one value or R1,R2. Alignment does not change";
const NO_MBIAS_HELP: &str = "Leave the M-bias profiles out of the reports";
pub(super) const NO_DEDUP_HELP: &str =
    "Keep fragments with matching endpoints separate; do not mark PCR duplicates";
const THREADS_HELP: &str =
    "Maximum CPU threads. Low memory can reduce the number used (default: available CPUs)";
const MAPPING_THREADS_HELP: &str =
    "Mapping threads (default: available CPUs). Low memory can reduce the mapper count. Multiple mappers use one extra thread to order output. Sorting can use up to one additional writer at -t 2 or two at -t 3 and above";
const MEMORY_HELP: &str = "Memory budget, e.g. 12GiB (default: most of the detected memory)";
const TEMP_HELP: &str = "Existing directory for temporary files (default: beside --out)";

fn long_version() -> &'static str {
    static VERSION: LazyLock<String> = LazyLock::new(|| {
        format!(
            "{}\nPrepared reference format: {ARTIFACT_FORMAT_VERSION}\nFragment artifact format: {FORMAT_VERSION}",
            crate::version()
        )
    });
    VERSION.as_str()
}

#[derive(Debug, Parser)]
#[command(
    name = "citlali",
    version,
    long_version = long_version(),
    about = env!("CARGO_PKG_DESCRIPTION"),
    disable_help_subcommand = true,
    propagate_version = true,
    after_help = "Results are written to --out. Status and errors go to stderr."
)]
pub struct Cli {
    #[command(subcommand)]
    pub command: TopLevelCommand,
}

#[derive(Debug, Subcommand)]
pub enum TopLevelCommand {
    #[command(about = "Prepare a reference FASTA for mapping")]
    Prepare(PrepareArgs),
    #[command(
        about = "Map single-end or paired-end reads and write the results",
        disable_help_subcommand = true
    )]
    Run {
        #[command(subcommand)]
        command: Box<RunCommand>,
    },
    #[command(
        about = "Compare trim and ignore lengths on the first input fragments",
        disable_help_subcommand = true
    )]
    Calibrate {
        #[command(subcommand)]
        command: Box<calibrate::CalibrateCommand>,
    },
    #[command(about = "Write outputs again from a saved run, without mapping")]
    Export(Box<ExportArgs>),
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
        help = "New or empty directory for the prepared reference"
    )]
    pub output: PathBuf,
    #[arg(
        short = 'i',
        long,
        value_delimiter = ',',
        value_name = "NAME",
        default_value = "dna,meth",
        hide_possible_values = true,
        help = "Indexes to build, comma-separated: dna for run dna, meth for run meth"
    )]
    pub indexes: Vec<PrepareIndex>,
    #[arg(
        short = 't',
        long,
        value_name = "N",
        help = THREADS_HELP
    )]
    pub threads: Option<usize>,
    #[arg(
        short = 'm',
        long = "mem",
        value_name = "SIZE",
        value_parser = parse_memory_size,
        help = MEMORY_HELP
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
        about = "Map DNA reads",
        mut_arg("emit", |arg| {
            arg.value_parser(PossibleValuesParser::new(["bam"]).map(|_| OutputKind::Bam))
                .help("Outputs to write. DNA libraries have only bam, the default")
        })
    )]
    Dna(RunArgs),
    #[command(about = "Map methylation reads and count CpG methylation")]
    Meth(MethRunArgs),
}

#[derive(Debug, Args)]
#[command(next_display_order = 10)]
pub struct RunArgs {
    #[command(flatten)]
    pub input: MappingArgs,
    #[command(flatten)]
    pub emit: OutputSelection,
    #[arg(
        long,
        help = "Do not save mapping.citlali-fragments, the file that export reads"
    )]
    pub no_fragments: bool,
    #[arg(
        long = "rg",
        value_name = "ID",
        help = "BAM read-group ID (default: citlali)"
    )]
    pub read_group: Option<String>,
    #[arg(
        long,
        value_name = "NAME",
        help = "Sequencing platform for the BAM read group (SAM PL), e.g. ILLUMINA"
    )]
    pub platform: Option<SamPlatform>,
    #[arg(
        long,
        value_name = "NAME",
        help = "Sample name for reports and the optional BAM SM field"
    )]
    pub sample: Option<String>,
    #[arg(
        long,
        value_name = "NAME",
        help = "Library name for reports and the optional BAM LB field"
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
        help = "Reference directory made by citlali prepare"
    )]
    pub reference: PathBuf,
    #[command(flatten)]
    fastq: FastqArgs,
    #[arg(
        display_order = 3,
        short = 'o',
        long = "out",
        value_name = "DIR",
        help = "New or empty directory for results and reports"
    )]
    pub output: PathBuf,
    #[arg(
        long,
        value_enum,
        default_value_t,
        help = "Identify one adapter kit per sample (TruSeq, Nextera/DNA Prep, MGI or Element Elevate), select a kit, or use none to disable matching"
    )]
    pub adapter: crate::workflow::command::AdapterPreset,
    #[arg(
        long = "adapter1",
        value_name = "SEQ|none",
        help = "Override the R1 adapter with at least 6 A/C/G/T bases or disable it with none"
    )]
    pub adapter_r1: Option<String>,
    #[arg(
        long = "adapter2",
        requires = "paired_input",
        value_name = "SEQ|none",
        help = "Override the R2 adapter with at least 6 A/C/G/T bases or disable it with none"
    )]
    pub adapter_r2: Option<String>,
    #[arg(
        short = 't',
        long,
        value_name = "N",
        help = MAPPING_THREADS_HELP
    )]
    pub threads: Option<usize>,
    #[arg(
        short = 'm',
        long = "mem",
        value_name = "SIZE",
        value_parser = parse_memory_size,
        help = MEMORY_HELP
    )]
    pub memory: Option<u64>,
    #[arg(
        short = 'T',
        long = "tmp",
        value_name = "DIR",
        help = TEMP_HELP
    )]
    pub temp_dir: Option<PathBuf>,
    #[arg(
        display_order = 5,
        long = "trim",
        value_name = "BP",
        default_value = "0",
        help = TRIM_HELP
    )]
    pub primer_length: EndLengthArg,
    #[arg(
        display_order = 6,
        long = "trim-3p",
        value_name = "BP",
        default_value = "0",
        help = TRIM_3P_HELP
    )]
    pub primer_length_3p: EndLengthArg,
    #[arg(
        display_order = 9,
        long = "end-3p",
        value_name = "END",
        value_enum,
        default_value_t,
        help = END_3P_HELP
    )]
    pub end_3p: End3p,
    #[arg(long, requires = "paired_input", value_name = "BP",
        value_parser = clap::value_parser!(u64).range(..=1 << 30),
        default_value_t = crate::mapper::policy::DEFAULT_MAX_MATE_GAP,
        help = "Maximum unsequenced reference gap between aligned mate inner ends, not total fragment length")]
    pub max_mate_gap: u64,
}

#[derive(Debug, Args)]
#[command(group(clap::ArgGroup::new("fastq_source").required(true).args(["r1", "interleaved"])))]
struct FastqArgs {
    #[arg(
        display_order = 1,
        short = '1',
        long,
        value_name = "FASTQ",
        num_args = 1..,
        action = clap::ArgAction::Set,
        help = "R1 FASTQs from one library, in lane order (plain or gzip; - for stdin)"
    )]
    r1: Vec<PathBuf>,
    #[arg(
        display_order = 2,
        short = '2',
        requires = "r1",
        group = "paired_input",
        long,
        value_name = "FASTQ",
        num_args = 1..,
        action = clap::ArgAction::Set,
        help = "R2 FASTQs in the same lane order as -1; omit for single-end input"
    )]
    r2: Vec<PathBuf>,
    #[arg(
        long,
        group = "paired_input",
        display_order = 2,
        value_name = "FASTQ",
        num_args = 1..,
        action = clap::ArgAction::Set,
        help = "FASTQs of alternating R1/R2 records from one library, in lane order (plain or gzip; - for stdin)"
    )]
    interleaved: Vec<PathBuf>,
}

impl FastqArgs {
    fn is_paired(&self) -> bool {
        !self.r2.is_empty() || !self.interleaved.is_empty()
    }

    fn into_input(self) -> FastqInput<Vec<PathBuf>> {
        if !self.interleaved.is_empty() {
            FastqInput::Interleaved(self.interleaved)
        } else if self.r2.is_empty() {
            FastqInput::Single(self.r1)
        } else {
            FastqInput::Paired {
                r1: self.r1,
                r2: self.r2,
            }
        }
    }
}

impl MappingArgs {
    fn end_intervals(
        &self,
        [ignore, ignore_3p]: [EndLengths; 2],
    ) -> Result<FragmentEndIntervals, String> {
        let paired = self.fastq.is_paired();
        Ok(FragmentEndIntervals {
            trim: self
                .primer_length
                .for_input(paired)
                .map_err(|e| format!("--trim: {e}"))?,
            trim_3p: self
                .primer_length_3p
                .for_input(paired)
                .map_err(|e| format!("--trim-3p: {e}"))?,
            ignore,
            ignore_3p,
            end_3p: self.end_3p,
        })
    }
}

#[derive(Debug, Args)]
pub struct MethRunArgs {
    #[command(flatten)]
    pub common: RunArgs,
    #[command(flatten)]
    pub settings: MethSettings,
    #[command(flatten)]
    pub non_conversion: NonConversionArgs,
    #[arg(long, help = NO_MBIAS_HELP)]
    pub no_mbias: bool,
}

#[derive(Debug, Default, Args)]
pub struct NonConversionArgs {
    /// Exclude molecules meeting both retention thresholds from methylation outputs. BAM and M-bias stay unchanged
    #[arg(long)]
    pub filter_non_conversion: bool,
    /// Sites for --filter-non-conversion. Use ch (default) or cpy for CC and CT only
    #[arg(
        long,
        value_enum,
        requires = "filter_non_conversion",
        value_name = "CONTEXT"
    )]
    pub non_conversion_context: Option<NonConversionContext>,
    /// Minimum retained fraction for --filter-non-conversion, e.g. 0.5 or 50% (default 50%)
    #[arg(long, requires = "filter_non_conversion", value_name = "RATE")]
    pub non_conversion_min_rate: Option<NonConversionRate>,
    /// Minimum retained cytosines for --filter-non-conversion (default 5)
    #[arg(long, requires = "filter_non_conversion", value_name = "COUNT", value_parser = retained_count)]
    pub non_conversion_min_retained: Option<NonZeroU64>,
}

fn retained_count(s: &str) -> Result<NonZeroU64, &'static str> {
    if s.bytes().all(|b| b.is_ascii_digit())
        && let Ok(value) = s.parse()
    {
        return Ok(value);
    }
    Err("expected a positive integer up to 18446744073709551615")
}

impl ValueEnum for NonConversionContext {
    fn value_variants<'a>() -> &'a [Self] {
        &[Self::Ch, Self::Cpy]
    }
    fn to_possible_value(&self) -> Option<PossibleValue> {
        Some(PossibleValue::new(match self {
            Self::Ch => "ch",
            Self::Cpy => "cpy",
        }))
    }
}

impl NonConversionArgs {
    fn resolve(self) -> Result<Option<NonConversionFilter>, String> {
        if !self.filter_non_conversion {
            if self.non_conversion_context.is_some()
                || self.non_conversion_min_rate.is_some()
                || self.non_conversion_min_retained.is_some()
            {
                return Err("non-conversion options require --filter-non-conversion".into());
            }
            return Ok(None);
        }
        let defaults = NonConversionFilter::default();
        Ok(Some(NonConversionFilter {
            context: self.non_conversion_context.unwrap_or(defaults.context),
            min_rate: self.non_conversion_min_rate.unwrap_or(defaults.min_rate),
            min_retained: self
                .non_conversion_min_retained
                .unwrap_or(defaults.min_retained),
        }))
    }
}

#[derive(Debug, Args)]
pub struct MethSettings {
    #[arg(
        short = 'd',
        long = "direction",
        value_name = "MODE",
        display_order = 4,
        value_enum,
        hide_possible_values = true,
        help = DIRECTION_HELP
    )]
    pub directionality: MethDirectionality,
    #[arg(
        display_order = 7,
        long = "ignore",
        value_name = "BP",
        default_value = "0",
        help = IGNORE_HELP
    )]
    pub mbias_length: EndLengthArg,
    #[arg(
        display_order = 8,
        long = "ignore-3p",
        value_name = "BP",
        default_value = "0",
        help = "The same at the end (3′ end) of each read, after --trim-3p"
    )]
    pub mbias_length_3p: EndLengthArg,
}
impl MethSettings {
    fn ignore_lengths(&self, paired: bool) -> Result<[EndLengths; 2], String> {
        Ok([
            self.mbias_length
                .for_input(paired)
                .map_err(|e| format!("--ignore: {e}"))?,
            self.mbias_length_3p
                .for_input(paired)
                .map_err(|e| format!("--ignore-3p: {e}"))?,
        ])
    }
}

/// Replacements for the saved read-group fields.
#[derive(Debug, Args)]
pub struct ReadGroupArgs {
    #[arg(
        long = "rg",
        value_name = "ID",
        help = "Override the saved BAM read-group ID"
    )]
    read_group: Option<String>,
    #[arg(
        long,
        value_name = "NAME",
        help = "Override the saved sequencing platform (SAM PL), e.g. ILLUMINA"
    )]
    platform: Option<SamPlatform>,
    #[arg(long, value_name = "NAME", help = "Override the saved sample name")]
    sample: Option<String>,
    #[arg(long, value_name = "NAME", help = "Override the saved library name")]
    library: Option<String>,
}

impl From<ReadGroupArgs> for ReadGroupOverrides {
    fn from(args: ReadGroupArgs) -> Self {
        Self {
            read_group: args.read_group,
            sample: args.sample,
            library: args.library,
            platform: args.platform,
        }
    }
}

#[derive(Debug, Args)]
#[command(next_display_order = 10)]
pub struct ExportArgs {
    #[arg(
        long,
        conflicts_with = "no_dedup",
        help = "Group fragments by coordinate even if the saved run used --no-dedup"
    )]
    pub dedup: bool,
    #[arg(
        long,
        value_name = "BP",
        help = "Override the saved 5′ methylation ignore length: one value or R1,R2"
    )]
    pub ignore: Option<EndLengthArg>,
    #[arg(
        long = "ignore-3p",
        value_name = "BP",
        help = "Override the saved 3′ methylation ignore length: one value or R1,R2"
    )]
    pub ignore_3p: Option<EndLengthArg>,
    #[arg(
        long = "end-3p",
        value_name = "END",
        value_enum,
        help = "Override where the 3′ methylation ignore length starts. The saved --trim-3p does not change"
    )]
    pub end_3p: Option<End3p>,
    #[command(flatten)]
    pub emit: OutputSelection,
    #[command(flatten)]
    pub non_conversion: NonConversionArgs,
    #[arg(long, help = NO_MBIAS_HELP)]
    pub no_mbias: bool,
    #[command(flatten)]
    pub read_group: ReadGroupArgs,
    #[arg(
        display_order = 0,
        short = 'r',
        long = "ref",
        value_name = "DIR",
        help = "Reference directory that the run used"
    )]
    pub reference: PathBuf,
    #[arg(
        display_order = 1,
        value_name = "FILE",
        help = "mapping.citlali-fragments file saved by the run"
    )]
    pub artifact: PathBuf,
    #[arg(
        display_order = 2,
        short = 'o',
        long = "out",
        value_name = "DIR",
        help = "New or empty directory for results and reports"
    )]
    pub output: PathBuf,
    #[arg(
        short = 't',
        long,
        value_name = "N",
        help = THREADS_HELP
    )]
    pub threads: Option<usize>,
    #[arg(short = 'm', long = "mem", value_name = "SIZE", value_parser = parse_memory_size,
        help = MEMORY_HELP)]
    pub memory: Option<u64>,
    #[arg(
        short = 'T',
        long = "tmp",
        value_name = "DIR",
        help = TEMP_HELP
    )]
    pub temp_dir: Option<PathBuf>,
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
    emit: Vec<OutputKind>,
    #[arg(long, help = NO_DEDUP_HELP)]
    no_dedup: bool,
}

impl OutputSelection {
    fn request(&self, mbias_report: bool) -> Result<OutputRequest, String> {
        let mut outputs = Outputs::default();
        for &kind in &self.emit {
            if !outputs.insert(kind) {
                return Err("--emit repeats an output".to_owned());
            }
        }
        Ok(OutputRequest {
            emit: (!self.emit.is_empty()).then_some(outputs),
            mbias_report,
            grouping_override: self.no_dedup.then_some(MoleculeGroupingPolicy::None),
            ..OutputRequest::default()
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

pub fn command() -> clap::Command {
    Cli::command()
}

// Without clap's color feature, errors echo terminal controls in invalid arguments.
// Keep ordinary text and whitespace, stripping escape sequences before printing.
fn plain_diagnostic(mut error: clap::Error) -> String {
    use clap::error::{ContextKind, ContextValue};

    // Limit unterminated escapes to the offending argument, so the rest of
    // the diagnostic (including the usage hint) is still printed.
    for kind in [
        ContextKind::InvalidArg,
        ContextKind::InvalidSubcommand,
        ContextKind::InvalidValue,
    ] {
        if let Some(ContextValue::String(value)) = error.get(kind) {
            error.insert(kind, ContextValue::String(strip_controls(value)));
        }
    }
    if let Some(ContextValue::StyledStrs(suggestions)) = error.get(ContextKind::Suggested) {
        let clean = suggestions
            .iter()
            .map(|suggestion| strip_controls(&suggestion.to_string()).into())
            .collect();
        error.insert(ContextKind::Suggested, ContextValue::StyledStrs(clean));
    }
    strip_controls(&error.to_string())
}

fn strip_controls(message: &str) -> String {
    let mut chars = message.chars().peekable();
    let mut plain = String::with_capacity(message.len());
    while let Some(c) = chars.next() {
        match c {
            '\x1b' => match chars.peek().copied() {
                Some('[') => {
                    chars.next();
                    while chars.next_if(|c| ('0'..='?').contains(c)).is_some() {}
                    while chars.next_if(|c| (' '..='/').contains(c)).is_some() {}
                    chars.next_if(|c| ('@'..='~').contains(c));
                }
                Some(']' | 'P' | 'X' | '^' | '_') => {
                    chars.next();
                    while let Some(c) = chars.next_if(|c| *c != '\n') {
                        if c == '\x07' || (c == '\x1b' && chars.next_if_eq(&'\\').is_some()) {
                            break;
                        }
                    }
                }
                _ => {
                    while chars.next_if(|c| (' '..='/').contains(c)).is_some() {}
                    chars.next_if(|c| ('0'..='~').contains(c));
                }
            },
            '\n' | '\t' => plain.push(c),
            _ if !c.is_control() => plain.push(c),
            _ => {}
        }
    }
    plain
}

pub fn run() -> ExitCode {
    let cli = match Cli::try_parse() {
        Ok(cli) => cli,
        Err(error) if error.use_stderr() => {
            let code = error.exit_code();
            let _ = write!(io::stderr().lock(), "{}", plain_diagnostic(error));
            return ExitCode::from(code as u8);
        }
        Err(help) => help.exit(),
    };
    match run_command(cli) {
        Ok(()) => ExitCode::SUCCESS,
        Err(message) => {
            let _ = writeln!(io::stderr().lock(), "citlali: error: {message}");
            #[cfg(unix)]
            crate::runtime::cancel::terminate_if_requested();
            ExitCode::FAILURE
        }
    }
}

#[cfg(feature = "diagnostics")]
pub(crate) fn run_arguments(arguments: &[String]) -> Result<(), String> {
    dispatch(Cli::try_parse_from(arguments).map_err(plain_diagnostic)?)
}

fn run_command(cli: Cli) -> Result<(), String> {
    #[cfg(unix)]
    crate::runtime::cancel::install().map_err(|e| format!("install signal handlers: {e}"))?;
    dispatch(cli)
}

fn dispatch(cli: Cli) -> Result<(), String> {
    match cli.command {
        TopLevelCommand::Calibrate { command } => calibrate::dispatch(*command),
        TopLevelCommand::Prepare(args) => run_prepare(args),
        TopLevelCommand::Export(args) => run_export(*args),
        TopLevelCommand::Run { command } => dispatch_run(*command),
    }
}

fn dispatch_run(command: RunCommand) -> Result<(), String> {
    let request = match command {
        RunCommand::Dna(args) => {
            let outputs = args.emit.request(false)?;
            analysis_request(args, AnalysisMode::Dna, [EndLengths::default(); 2], outputs)?
        }
        RunCommand::Meth(args) => AnalysisRunRequest::try_from(args)?,
    };
    status(format_args!(
        "mapping {} reads into {}",
        if request.input.is_paired() {
            "paired"
        } else {
            "single-end"
        },
        request.output.display()
    ));
    let output = request.output.clone();
    let summary = execute_run(request).map_err(|error| error.to_string())?;
    workflow_status(&summary, &output)
}

impl TryFrom<MethRunArgs> for AnalysisRunRequest {
    type Error = String;

    fn try_from(args: MethRunArgs) -> Result<Self, Self::Error> {
        let paired = args.common.input.fastq.is_paired();
        let mode = args.settings.directionality.mode();
        let mut outputs = args.common.emit.request(!args.no_mbias)?;
        outputs.non_conversion_filter = args.non_conversion.resolve()?;
        let ignore = args.settings.ignore_lengths(paired)?;
        analysis_request(args.common, mode, ignore, outputs)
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

fn analysis_request(
    args: RunArgs,
    mode: AnalysisMode,
    ignore: [EndLengths; 2],
    outputs: OutputRequest,
) -> Result<AnalysisRunRequest, String> {
    let end_intervals = args.input.end_intervals(ignore)?;
    Ok(AnalysisRunRequest {
        mode,
        reference: args.input.reference,
        input: args.input.fastq.into_input(),
        output: args.input.output,
        adapter: args.input.adapter,
        adapter_r1: args.input.adapter_r1,
        adapter_r2: args.input.adapter_r2,
        read_group: args.read_group,
        sample: args.sample,
        library: args.library,
        platform: args.platform,
        threads: args.input.threads,
        memory_bytes: args.input.memory,
        temp_dir: args.input.temp_dir,
        end_intervals,
        max_mate_gap: args.input.max_mate_gap,
        save_fragments: !args.no_fragments,
        outputs,
    })
}

fn run_export(args: ExportArgs) -> Result<(), String> {
    let mut outputs = OutputRequest {
        non_conversion_filter: args.non_conversion.resolve()?,
        ignore: args.ignore,
        ignore_3p: args.ignore_3p,
        end_3p: args.end_3p,
        ..args.emit.request(!args.no_mbias)?
    };
    if args.dedup {
        outputs.grouping_override = Some(MoleculeGroupingPolicy::Coordinate);
    }
    status(format_args!(
        "exporting {} into {}",
        args.artifact.display(),
        args.output.display()
    ));
    let summary = execute_export(
        &args.reference,
        &args.artifact,
        args.output.clone(),
        args.threads,
        args.memory,
        args.temp_dir.as_deref(),
        outputs,
        args.read_group.into(),
    )
    .map_err(|error| error.to_string())?;
    workflow_status(&summary, &args.output)
}
fn run_prepare(args: PrepareArgs) -> Result<(), String> {
    status(format_args!(
        "preparing reference: {}",
        args.input.display()
    ));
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
    ));
    status(format_args!(
        "built indexes: {}",
        match selected {
            PrepareComponents::All => "dna, meth",
            PrepareComponents::Dna => "dna",
            PrepareComponents::Meth => "meth",
        }
    ));
    Ok(())
}

fn workflow_status(summary: &WorkflowSummary, output: &Path) -> Result<(), String> {
    let mapping = &summary.mapping_summary;
    status(format_args!(
        "{} {} complete: {}/{} fragments mapped, workflow time: {:.2} s",
        summary.mode,
        summary.execution_summary.invocation,
        mapping.mapped,
        mapping.fragments,
        summary.runtime.wall_time_ms as f64 / 1000.0
    ));
    list_outputs(output)
}

/// The output directory was absent or empty, so it holds only what the command wrote.
fn list_outputs(output: &Path) -> Result<(), String> {
    let mut files = std::fs::read_dir(output)
        .and_then(|entries| {
            entries
                .map(|entry| Ok(entry?.path()))
                .collect::<io::Result<Vec<_>>>()
        })
        .map_err(|error| format!("list {}: {error}", output.display()))?;
    // The HTML report comes first: it is what a user opens next.
    files.sort_by_key(|path| (path.extension() != Some("html".as_ref()), path.clone()));
    for path in files {
        status(format_args!("wrote {}", path.display()));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn invalid_arguments_cannot_style_diagnostics() {
        let error = Cli::try_parse_from([
            "citlali",
            "export",
            "file",
            "--platform",
            "a\x1b[31mb\x1b[0m\x1b]0;title\x07c",
        ])
        .unwrap_err();
        let message = plain_diagnostic(error);
        assert!(message.starts_with("error: invalid value 'abc'"));
        assert!(!message.contains('\x1b'));
    }

    #[test]
    fn malformed_controls_preserve_text_and_usage() {
        for (input, expected) in [
            ("\x1b]title", ""),
            ("\x1b[31文", "文"),
            ("\x1b]title\x1b\x1b\\ok", "ok"),
            ("\x1b文字", "文字"),
            ("a\rb", "ab"),
        ] {
            assert_eq!(strip_controls(input), expected);
            let option = format!("--unknown{input}");
            let error = Cli::try_parse_from(["citlali", "export", "file", &option]).unwrap_err();
            let message = plain_diagnostic(error);
            assert!(!message.contains(['\x1b', '\r']));
            assert!(message.contains("Usage: citlali export"), "{message}");
            assert!(
                message.contains("For more information, try '--help'."),
                "{message}"
            );
        }
    }

    #[test]
    fn mate_gap_accepts_the_inclusive_limit() {
        let parse = |gap| {
            Cli::try_parse_from([
                "citlali",
                "run",
                "dna",
                "-r",
                "index",
                "--r1",
                "a",
                "--r2",
                "b",
                "-o",
                "out",
                "--max-mate-gap",
                gap,
            ])
        };
        parse("0").unwrap();
        parse("1073741824").unwrap();
        assert_eq!(
            parse("1073741825").unwrap_err().kind(),
            clap::error::ErrorKind::ValueValidation
        );
    }

    #[test]
    fn non_conversion_overrides_also_require_opt_in_outside_clap() {
        assert!(NonConversionArgs {
            non_conversion_context: Some(NonConversionContext::Ch),
            ..Default::default()
        }
        .resolve()
        .is_err());
    }

    #[test]
    fn command_definition_is_consistent() {
        command().debug_assert();
    }
}
