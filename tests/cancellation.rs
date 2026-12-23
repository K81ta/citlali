//! Signal the actual CLI only after its external sorter has written data.
#![cfg(target_os = "linux")]

use std::{
    fs,
    io::Write,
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

fn wait_until(child: &mut Child, ready: impl Fn() -> bool) {
    let deadline = Instant::now() + Duration::from_secs(60);
    loop {
        if ready() {
            return;
        }
        if let Some(status) = child.try_wait().unwrap() {
            panic!("workflow exited before a spill was observed: {status}");
        }
        if Instant::now() >= deadline {
            let _ = child.kill();
            let _ = child.wait();
            panic!("workflow did not spill within the timeout");
        }
        thread::sleep(Duration::from_millis(5));
    }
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

    for (signal, threads) in [("INT", "1"), ("TERM", "3")] {
        // Feeding a flow of unmapped reads keeps the run alive until signalled,
        // regardless of CI speed. It exercises ordering and sorting without
        // spending test time on alignment.
        let mut child = Command::new(CLI)
            .args(["run", "dna", "-1", "-", "-r"])
            .arg(&reference)
            .args(["-t", threads, "-m", "12MiB", "--no-fragments", "--tmp"])
            .arg(&shared)
            .arg("-o")
            .arg(outputs.join("new"))
            .stdin(Stdio::piped())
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
        wait_until(&mut child, || has_spill(&shared));
        assert!(Command::new("kill")
            .args(["-s", signal, &child.id().to_string()])
            .status()
            .unwrap()
            .success());
        let deadline = Instant::now() + Duration::from_secs(30);
        while child.try_wait().unwrap().is_none() {
            if Instant::now() >= deadline {
                let _ = child.kill();
                let _ = child.wait();
                panic!("{signal}: failed to exit cooperatively");
            }
            thread::sleep(Duration::from_millis(5));
        }
        let result = child.wait_with_output().unwrap();
        feed.join().unwrap();
        assert_eq!(
            result.status.code(),
            Some(1),
            "{signal}: {:?}",
            result.status
        );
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
