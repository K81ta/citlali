use std::{num::NonZeroU64, path::PathBuf};

use clap::{Args, Subcommand};

use super::{list_outputs, MappingArgs, MethSettings, NO_DEDUP_HELP};
use crate::fragment_record::MoleculeGroupingPolicy;
use crate::workflow::calibrate::{self, Axis, Request, SweepRange};

#[derive(Debug, Subcommand)]
pub enum CalibrateCommand {
    #[command(
        about = "Profile read ends and compare explicit settings on the first fragments of a methylation library"
    )]
    Meth(MethCalibration),
}

#[derive(Debug, Args)]
pub struct MethCalibration {
    #[command(flatten)]
    mapping: MappingArgs,
    #[command(flatten)]
    meth: MethSettings,
    #[arg(
        long,
        default_value = "40000",
        value_name = "N",
        help = "Number of fragments (pairs or single reads) from the start of the input"
    )]
    pairs: NonZeroU64,
    #[arg(
        long,
        value_enum,
        value_delimiter = ',',
        value_name = "END,...",
        help = "Read ends to vary with --trim-range (default: all ends present)"
    )]
    ends: Vec<Axis>,
    #[arg(
        long,
        value_name = "START:END:STEP",
        help = "Trim lengths to test at each end (keep --ignore and --ignore-3p fixed)"
    )]
    trim_range: Option<SweepRange>,
    #[arg(
        long,
        value_name = "TSV",
        help = "Table of further settings to test, with columns name, trim, ignore, trim-3p and ignore-3p"
    )]
    cases: Option<PathBuf>,
    #[arg(long, help = NO_DEDUP_HELP)]
    no_dedup: bool,
}

pub(super) fn dispatch(command: CalibrateCommand) -> Result<(), String> {
    let CalibrateCommand::Meth(args) = command;
    let m = args.mapping;
    let paired = m.fastq.is_paired();
    let ends: &[Axis] = match (args.trim_range, args.ends.as_slice()) {
        (None, []) => &[],
        (None, _) => return Err(
            "--ends requires --trim-range; the report shows profiles for all available read ends"
                .into(),
        ),
        (Some(_), []) if paired => &[Axis::R1Five, Axis::R2Five, Axis::R1Three, Axis::R2Three],
        (Some(_), []) => &[Axis::R1Five, Axis::R1Three],
        (_, ends)
            if !paired
                && ends
                    .iter()
                    .any(|e| matches!(e, Axis::R2Five | Axis::R2Three)) =>
        {
            return Err("--ends: R2 requires paired input (-2 or --interleaved)".into());
        }
        (_, ends) => ends,
    };
    let end_intervals = m.end_intervals(args.meth.ignore_lengths(paired)?)?;
    calibrate::execute(Request {
        reference: m.reference,
        input: m.fastq.into_input(),
        output: &m.output,
        temp_dir: m.temp_dir,
        directionality: args.meth.directionality,
        adapter: m.adapter,
        adapters: [m.adapter_r1, m.adapter_r2],
        max_mate_gap: m.max_mate_gap,
        threads: m.threads,
        memory: m.memory,
        end_intervals,
        pairs: args.pairs.get(),
        ends,
        trim_range: args.trim_range,
        cases: args.cases,
        molecule_grouping: if args.no_dedup {
            MoleculeGroupingPolicy::None
        } else {
            MoleculeGroupingPolicy::Coordinate
        },
    })?;
    list_outputs(&m.output)
}
