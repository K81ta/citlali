//! Run `citlali run` with the stage trace of `benchmarks/placement_bench`.
use std::path::PathBuf;
use std::process::ExitCode;

use clap::{Parser, ValueEnum};

#[derive(Clone, Copy, ValueEnum)]
enum Mode {
    Dna,
    Directional,
    Pbat,
    NonDirectional,
}

/// Runs the production pipeline and adds stage_trace.jsonl.gz,
/// molecule_cpg_calls.tsv.gz and summary.json to its output directory.
#[derive(Parser)]
#[command(name = "citlali-bench-diag")]
struct Arguments {
    #[arg(long, value_enum)]
    mode: Mode,
    #[arg(short = 'r', long = "ref")]
    reference: String,
    #[arg(short = '1', long)]
    r1: String,
    #[arg(short = '2', long)]
    r2: Option<String>,
    #[arg(short = 'o', long = "out")]
    output: PathBuf,
    #[arg(long)]
    trim: Option<String>,
    #[arg(long = "trim-3p")]
    trim_3p: Option<String>,
    #[arg(long)]
    ignore: Option<String>,
    #[arg(long = "ignore-3p")]
    ignore_3p: Option<String>,
    #[arg(long = "end-3p")]
    end_3p: Option<String>,
    #[arg(long)]
    max_mate_gap: Option<String>,
    #[arg(long)]
    no_dedup: bool,
    #[arg(short = 't', long)]
    threads: Option<String>,
    #[arg(short = 'm', long = "mem")]
    memory: Option<String>,
    /// Expand the budgets for index probes, projections and alignment. Diagnostic only.
    #[arg(long)]
    enlarge_budget: bool,
    /// Offer the true loci of this table as extra anchors. Diagnostic only.
    #[arg(long, value_name = "truth.tsv.gz")]
    inject_truth: Option<PathBuf>,
}

fn main() -> ExitCode {
    let a = Arguments::parse();
    let mut command = vec!["citlali".to_owned(), "run".to_owned()];
    match a.mode {
        Mode::Dna => command.push("dna".to_owned()),
        mode => {
            let value = mode.to_possible_value().expect("listed mode");
            command.extend(["meth", "--direction", value.get_name()].map(str::to_owned));
        }
    }
    let output = a.output.to_string_lossy().into_owned();
    for (flag, value) in [
        ("--ref", Some(a.reference)),
        ("--r1", Some(a.r1)),
        ("--r2", a.r2),
        ("--out", Some(output)),
        ("--trim", a.trim),
        ("--trim-3p", a.trim_3p),
        ("--ignore", a.ignore),
        ("--ignore-3p", a.ignore_3p),
        ("--end-3p", a.end_3p),
        ("--max-mate-gap", a.max_mate_gap),
        ("--threads", a.threads),
        ("--mem", a.memory),
    ] {
        if let Some(value) = value {
            command.extend([flag.to_owned(), value]);
        }
    }
    if a.no_dedup {
        command.push("--no-dedup".to_owned());
    }
    let options = citlali::diagnostics::Options {
        enlarge_budget: a.enlarge_budget,
        inject_truth: a.inject_truth,
    };
    match citlali::diagnostics::run(&command, &a.output, &options) {
        Ok(()) => ExitCode::SUCCESS,
        Err(message) => {
            eprintln!("citlali-bench-diag: error: {message}");
            ExitCode::FAILURE
        }
    }
}
