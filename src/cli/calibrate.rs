use std::{num::NonZeroU64, path::PathBuf};

use clap::{Args, Subcommand};

use super::{list_outputs, MappingArgs, MethSettings, NO_DEDUP_HELP};
use crate::fragment_record::MoleculeGroupingPolicy;
use crate::workflow::calibrate::{self, Axis, Request, SweepRange};

#[derive(Debug, Subcommand)]
pub enum CalibrateCommand {
    #[command(
        about = "Compare trim and ignore lengths on the first fragments of a methylation library"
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
        default_value = "1024",
        value_name = "N",
        help = "Number of fragments (pairs or single reads) from the start of the input"
    )]
    pairs: NonZeroU64,
    #[arg(
        long,
        value_enum,
        value_delimiter = ',',
        value_name = "END,...",
        help = "Read ends to test one at a time (default: all ends present)"
    )]
    ends: Vec<Axis>,
    #[arg(
        long,
        default_value = "0:15:1",
        value_name = "START:END:STEP",
        help = "--trim or --trim-3p lengths to test at each end, END included"
    )]
    trim_range: SweepRange,
    #[arg(
        long,
        default_value = "0:15:1",
        value_name = "START:END:STEP",
        help = "--ignore or --ignore-3p lengths to test with each trim length, END included"
    )]
    ignore_range: SweepRange,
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
    let output = m.output.clone();
    let paired = m.fastq.is_paired();
    let allowed = [Axis::R1Five, Axis::R2Five, Axis::R1Three, Axis::R2Three]
        .into_iter()
        .filter(|axis| paired || matches!(axis, Axis::R1Five | Axis::R1Three))
        .collect::<Vec<_>>();
    let ends = if args.ends.is_empty() {
        allowed
    } else if args.ends.iter().all(|e| allowed.contains(e)) {
        args.ends
    } else {
        return Err("--ends: R2 requires paired input (-2 or --interleaved)".into());
    };
    let mut end_intervals = m.end_intervals(Default::default())?;
    [end_intervals.ignore, end_intervals.ignore_3p] = args.meth.ignore_lengths(paired)?;
    end_intervals.ignore_3p_from = args.meth.ignore_3p_from;
    calibrate::execute(Request {
        reference: m.reference,
        input: m.fastq.into_input(),
        output: m.output,
        temp_dir: m.temp_dir,
        mode: args.meth.directionality.mode(),
        adapters: [m.adapter_r1, m.adapter_r2],
        max_mate_gap: m.max_mate_gap,
        threads: m.threads,
        memory: m.memory,
        end_intervals,
        pairs: args.pairs.get(),
        ends,
        trim_range: args.trim_range,
        ignore_range: args.ignore_range,
        cases: args.cases,
        molecule_grouping: if args.no_dedup {
            MoleculeGroupingPolicy::None
        } else {
            MoleculeGroupingPolicy::Coordinate
        },
    })?;
    list_outputs(&output)
}
