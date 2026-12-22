//! Run the tutorial's commands on `example/` and check the numbers it states.
use serde_json::Value;
use std::fs;
use std::path::Path;
use std::process::Command;

#[test]
fn tutorial_commands_give_the_documented_numbers() {
    let repository = Path::new(env!("CARGO_MANIFEST_DIR"));
    let tutorial = fs::read_to_string(repository.join("docs/get-started.md")).unwrap();
    let readme = fs::read_to_string(repository.join("example/README.md")).unwrap();
    let root = tempfile::tempdir().unwrap();
    fs::create_dir(root.path().join("example")).unwrap();
    for name in ["genome.fa.gz", "sample_R1.fastq.gz", "sample_R2.fastq.gz"] {
        let file = Path::new("example").join(name);
        fs::copy(repository.join(&file), root.path().join(&file)).unwrap();
    }

    let commands: Vec<_> = tutorial
        .lines()
        .filter(|line| line.starts_with("citlali ") && line.contains(" example/"))
        .collect();
    assert_eq!(commands.len(), 2);
    for command in commands {
        assert!(readme.contains(command), "{command}");
        let output = Command::new(env!("CARGO_BIN_EXE_citlali"))
            .args(command.split(' ').skip(1))
            .current_dir(root.path())
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
    }

    let results = root.path().join("results/example");
    assert!(results.join("citlali.html").is_file());
    let report: Value =
        serde_json::from_slice(&fs::read(results.join("citlali.json")).unwrap()).unwrap();
    let mapping = &report["mapping_summary"];
    assert_eq!(mapping["fragments"], 5000);
    assert_eq!(mapping["mapped"], 5000);
    let summary = &report["execution_summary"];
    let duplicates = &summary["molecule_summary"]["duplicates"];
    let details = &summary["methylation_details"];
    let percent = |m: u64, u: u64| 100.0 * m as f64 / (m + u) as f64;
    let context = |name: &str| {
        let calls = &details["context_calls"][name];
        let count = |state: &str| calls[state].as_u64().unwrap();
        percent(count("methylated"), count("unmethylated"))
    };
    assert_eq!(format!("{:.1}", context("chg")), "0.5");
    assert_eq!(format!("{:.1}", context("chh")), "0.5");
    let first = &details["raw_cycle_evidence"]["1"]["r2"][0];
    let count = |state: &str| {
        ["c2t", "g2a"]
            .map(|kind| first[format!("{kind}_{state}")].as_u64().unwrap())
            .iter()
            .sum()
    };
    for row in [
        "| Mapped fragments | 5,000 of 5,000 |".to_owned(),
        format!("| PCR duplicates | {duplicates} |"),
        format!("| CpG methylation | {:.1}% |", context("cg")),
        "| CHG and CHH methylation | 0.5% each |".to_owned(),
        format!(
            "| CpG methylation at the first base of R2 | {:.0}% |",
            percent(count("m"), count("u"))
        ),
    ] {
        assert!(tutorial.contains(&row), "{row}");
    }
}
