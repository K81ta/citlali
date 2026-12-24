//! Signal the actual CLI only after its workspace contains unfinished data.
#![cfg(target_os = "linux")]

use signal_hook::{
    consts::{SIGINT, SIGKILL, SIGTERM},
    low_level::signal_name,
};
use std::{
    fs,
    io::Write,
    os::unix::process::{CommandExt, ExitStatusExt},
    path::Path,
    process::{Child, Command, Stdio},
    thread,
    time::{Duration, Instant},
};

const CLI: &str = env!("CARGO_BIN_EXE_citlali");

fn has_spill(dir: &Path) -> bool {
    fs::read_dir(dir)
        .into_iter()
        .flatten()
        .flatten()
        .any(|entry| {
            let path = entry.path();
            if path.is_dir() {
                has_spill(&path)
            } else {
                path.extension().is_some_and(|s| s == "run")
                    && entry.metadata().is_ok_and(|m| m.len() > 0)
            }
        })
}

fn bash(script: &str) -> Command {
    let mut command = Command::new("bash");
    command
        .env_remove("BASH_ENV")
        .args(["--noprofile", "--norc", "-c", script, "bash"]);
    command
}

fn send_signal(child: &Child, group: bool, signal: i32) -> bool {
    let target = if group {
        format!("-{}", child.id())
    } else {
        child.id().to_string()
    };
    bash(r#"builtin kill -s "$1" -- "$2""#)
        .args([signal_name(signal).unwrap(), &target])
        .status()
        .is_ok_and(|status| status.success())
}

fn stop_test_process(child: &mut Child, group: bool) {
    if group {
        // An abort of the test must not leave the shell's foreground child
        // consuming the input pipe on its own.
        let _ = send_signal(child, true, SIGKILL);
    }
    let _ = child.kill();
    let _ = child.wait();
}

fn wait_until(child: &mut Child, group: bool, ready: impl Fn() -> bool) {
    let deadline = Instant::now() + Duration::from_secs(60);
    loop {
        if ready() {
            return;
        }
        if let Some(status) = child.try_wait().unwrap() {
            panic!("workflow exited before the expected workspace data appeared: {status}");
        }
        if Instant::now() >= deadline {
            stop_test_process(child, group);
            panic!("workspace data did not appear within the timeout");
        }
        thread::sleep(Duration::from_millis(5));
    }
}

fn wait_for_signal_exit(mut child: Child, group: bool) -> std::process::Output {
    let deadline = Instant::now() + Duration::from_secs(30);
    while child.try_wait().unwrap().is_none() {
        if Instant::now() >= deadline {
            stop_test_process(&mut child, group);
            panic!("failed to exit cooperatively");
        }
        thread::sleep(Duration::from_millis(5));
    }
    child.wait_with_output().unwrap()
}

#[test]
fn linux_interrupts_remove_only_the_invocations_workspace() {
    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path();
    let fasta = root.join("ref.fa");
    fs::write(&fasta, b">chr1\nACTGACTGACTGACTGACTGACTGACTGACTG\n").unwrap();
    let reference = root.join("ref");
    assert!(Command::new(CLI)
        .arg("prepare")
        .arg(fasta)
        .args(["-i", "dna", "-o"])
        .arg(&reference)
        .status()
        .unwrap()
        .success());

    let shared = root.join("shared");
    let outputs = root.join("outputs");
    fs::create_dir(&shared).unwrap();
    fs::create_dir_all(outputs.join("existing")).unwrap();
    fs::write(outputs.join("existing/keep"), b"completed output").unwrap();
    fs::create_dir(shared.join(".citlali-sort-sibling")).unwrap();
    fs::write(shared.join(".citlali-sort-sibling/keep"), b"another job").unwrap();

    for (signal, threads, shell) in [
        (SIGINT, "1", false),
        (SIGTERM, "3", false),
        (SIGINT, "2", true),
    ] {
        let mut command = if shell {
            let mut bash = bash(
                r#"set +em
out=$1; shift
for sample in first second; do
    printf '%s\n' "$sample"
    if [ "$sample" = second ]; then break; fi
    "$@" -o "$out/$sample"
done"#,
            );
            bash.process_group(0).arg(&outputs).arg(CLI);
            bash
        } else {
            Command::new(CLI)
        };
        // Feeding a flow of unmapped reads keeps the run alive until signalled,
        // regardless of CI speed. It exercises ordering and sorting without
        // spending test time on alignment.
        let memory = if threads == "1" { "12MiB" } else { "48MiB" };
        command
            .args(["run", "dna", "-1", "-", "-r"])
            .arg(&reference)
            .args(["-t", threads, "-m", memory, "--no-fragments", "--tmp"])
            .arg(&shared);
        if !shell {
            command.arg("-o").arg(outputs.join("first"));
        }
        let mut child = command
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        let mut input = child.stdin.take().unwrap();
        let feed = thread::spawn(move || {
            let block =
                b"@r\nNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n"
                    .repeat(256);
            while input.write_all(&block).is_ok() {}
        });
        wait_until(&mut child, shell, || has_spill(&shared));
        // Like Ctrl-C from a terminal, signal both the foreground command
        // and its shell, without touching the test runner's process group.
        if !send_signal(&child, shell, signal) {
            stop_test_process(&mut child, shell);
            panic!("could not deliver signal {signal} to test process");
        }
        let result = wait_for_signal_exit(child, shell);
        feed.join().unwrap();
        if shell {
            assert!(!result.status.success());
            // Returning a generic exit code made Bash continue to the next sample.
            assert_eq!(result.stdout, b"first\n");
        } else {
            assert_eq!(
                result.status.signal(),
                Some(signal),
                "{signal}: {:?}",
                result.status
            );
        }
        assert!(String::from_utf8_lossy(&result.stderr).contains("cancelled"));
        assert_eq!(
            fs::read(shared.join(".citlali-sort-sibling/keep")).unwrap(),
            b"another job"
        );
        assert_eq!(fs::read_dir(&shared).unwrap().count(), 1);
        assert_eq!(
            fs::read(outputs.join("existing/keep")).unwrap(),
            b"completed output"
        );
        assert_eq!(fs::read_dir(&outputs).unwrap().count(), 1);
    }
}

#[test]
fn interrupted_prepare_removes_its_stage_and_preserves_its_siblings() {
    use std::os::unix::fs::FileTypeExt;

    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path();
    let fasta = root.join("input.fa");
    assert!(Command::new("mkfifo")
        .arg(&fasta)
        .status()
        .unwrap()
        .success());
    let sibling = root.join(".citlali-ref-prepare-tmp-other");
    fs::create_dir(&sibling).unwrap();
    fs::write(sibling.join("keep"), b"another job").unwrap();
    let target = root.join("reference");
    for signal in [SIGINT, SIGTERM] {
        let mut child = Command::new(CLI)
            .arg("prepare")
            .arg(&fasta)
            .args(["-i", "dna", "-t", "1", "-o"])
            .arg(&target)
            .stdout(Stdio::null())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        let pipe = fasta.clone();
        let feed = thread::spawn(move || {
            let mut writer = fs::OpenOptions::new().write(true).open(pipe).unwrap();
            writer.write_all(b">contig\n").unwrap();
            let block = b"ACGT".repeat(4096);
            while writer.write_all(&block).is_ok() {}
        });
        wait_until(&mut child, false, || {
            root.read_dir().unwrap().flatten().any(|entry| {
                entry
                    .path()
                    .join("reference/bases.bin")
                    .metadata()
                    .is_ok_and(|m| m.len() > 0)
            })
        });
        if !send_signal(&child, false, signal) {
            stop_test_process(&mut child, false);
            panic!("could not deliver signal {signal}");
        }
        let result = wait_for_signal_exit(child, false);
        feed.join().unwrap();
        assert_eq!(result.status.signal(), Some(signal));
        assert!(String::from_utf8_lossy(&result.stderr).contains("cancelled"));
        assert!(!target.exists());
        assert!(fasta.metadata().unwrap().file_type().is_fifo());
        assert_eq!(fs::read(sibling.join("keep")).unwrap(), b"another job");
        assert_eq!(root.read_dir().unwrap().count(), 2);
    }
}
