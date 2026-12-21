use std::{num::NonZeroU64, path::PathBuf};

use clap::{Args, Subcommand};

use super::{MappingArgs, MethSettings};
use crate::workflow::calibrate::{self, Axis, Request, SweepRange};

#[derive(Debug, Subcommand)]
pub enum CalibrateCommand {
    #[command(about = "Measure trim and ignore settings on the same paired-read prefix")]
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
        help = "Maximum number of pairs from the beginning of both FASTQs"
    )]
    pairs: NonZeroU64,
    #[arg(
        long,
        value_enum,
        value_delimiter = ',',
        default_value = "r1-5p,r2-5p,r1-3p,r2-3p",
        value_name = "END,...",
        help = "Ends to sweep independently"
    )]
    ends: Vec<Axis>,
    #[arg(
        long,
        default_value = "0:15:1",
        value_name = "START:END:STEP",
        help = "Trim lengths (bp; inclusive range)"
    )]
    trim_range: SweepRange,
    #[arg(
        long,
        default_value = "0:15:1",
        value_name = "START:END:STEP",
        help = "Additional ignore lengths for each placement (bp; inclusive range)"
    )]
    ignore_range: SweepRange,
    #[arg(
        long,
        value_name = "TSV",
        help = "Additional joint settings: name, trim, ignore, trim-3p, ignore-3p (tab-separated)"
    )]
    cases: Option<PathBuf>,
}

pub(super) fn dispatch(command: CalibrateCommand) -> Result<(), String> {
    let CalibrateCommand::Meth(args) = command;
    let m = args.mapping;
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
        threads: m.threads,
        memory: m.memory,
        trim: [a, b, c, d],
        ignore: [e, f, g, h],
        pairs: args.pairs.get(),
        ends: args.ends,
        trim_range: args.trim_range,
        ignore_range: args.ignore_range,
        cases: args.cases,
    })
}
