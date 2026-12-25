//! Process helpers shared by independent integration test targets.
#![allow(dead_code)]

use std::path::Path;
use std::process::{Command, Output};

pub fn command(args: &[&str]) -> Output {
    Command::new(binary()).args(args).output().unwrap()
}

pub fn assert_success(output: &Output) {
    assert_eq!(
        output.status.code(),
        Some(0),
        "stdout: {} stderr: {}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(
        output.stdout.is_empty(),
        "successful execution must leave stdout empty"
    );
    assert_plain(&output.stderr);
}

pub fn assert_plain(bytes: &[u8]) {
    assert!(
        bytes.iter().all(|&b| b >= 0x20 || b == b'\n' || b == b'\t'),
        "unexpected terminal control byte: {:?}",
        String::from_utf8_lossy(bytes)
    );
}

pub fn binary() -> &'static str {
    env!("CARGO_BIN_EXE_citlali")
}

pub fn prepare_command(fasta: &Path, out: &Path) -> Command {
    let mut command = Command::new(binary());
    command.arg("prepare").arg(fasta).arg("-o").arg(out);
    command
}

pub fn prepare_output(fasta: &Path, out: &Path, options: &[&str]) -> Output {
    prepare_command(fasta, out)
        .args(["-t", "1", "-m", "512MiB"])
        .args(options)
        .output()
        .unwrap()
}

pub fn prepare(fasta: &Path, out: &Path) {
    assert_success(&prepare_output(fasta, out, &[]));
}

pub fn failure(output: Output, code: i32, message: &str) {
    assert_eq!(
        output.status.code(),
        Some(code),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(output.stdout.is_empty());
    assert!(!output.stderr.is_empty());
    assert_plain(&output.stderr);
    assert!(String::from_utf8_lossy(&output.stderr).contains(message));
}
