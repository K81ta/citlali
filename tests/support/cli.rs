use std::process::{Command, Output};

pub fn command(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_citlali"))
        .args(args)
        .output()
        .unwrap()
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
