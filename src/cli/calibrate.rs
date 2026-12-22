use std::{num::NonZeroU64, path::PathBuf};

use clap::{Args, Subcommand};

use super::{list_outputs, MappingArgs, MethSettings};
use crate::workflow::calibrate::{self, Axis, Request, SweepRange};

#[derive(Debug, Subcommand)]
pub enum CalibrateCommand {
    #[command(
        about = "Compare trim and ignore lengths on the first pairs of a methylation library"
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
        help = "Number of read pairs to use, from the start of the FASTQs"
    )]
    pairs: NonZeroU64,
    #[arg(
        long,
        value_enum,
        value_delimiter = ',',
        default_value = "r1-5p,r2-5p,r1-3p,r2-3p",
        value_name = "END,...",
        help = "Read ends to test, one at a time"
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
}

pub(super) fn dispatch(command: CalibrateCommand) -> Result<(), String> {
    let CalibrateCommand::Meth(args) = command;
    let m = args.mapping;
    let output = m.output.clone();
    let [a, b] = m.primer_length.0;
    let [c, d] = m.primer_length_3p.0;
    let [e, f] = args.meth.mbias_length.0;
    let [g, h] = args.meth.mbias_length_3p.0;
    calibrate::execute(Request {
        reference: m.reference,
        r1: m.r1,
        r2: m.r2,
        output: m.output,
        temp_dir: m.temp_dir,
        mode: args.meth.directionality.mode(),
        adapters: [m.adapter_r1, m.adapter_r2],
        max_mate_gap: m.max_mate_gap,
        threads: m.threads,
        memory: m.memory,
        trim: [a, b, c, d],
        ignore: [e, f, g, h],
        pairs: args.pairs.get(),
        ends: args.ends,
        trim_range: args.trim_range,
        ignore_range: args.ignore_range,
        cases: args.cases,
    })?;
    list_outputs(&output)
}
