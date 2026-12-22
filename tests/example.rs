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
    let html = fs::read_to_string(results.join("citlali.html")).unwrap();
    for name in ["Mapped", "Duplicates", "CpG methylation", "CHH methylation"] {
        let row = tutorial
            .lines()
            .find_map(|line| line.strip_prefix(&format!("| {name} | ")))
            .unwrap();
        let value = row.split(" |").next().unwrap();
        let shown = format!("<dt>{name}</dt><dd class=\"n\">{value}</dd>");
        assert!(html.contains(&shown), "{shown}");
    }

    let report: Value =
        serde_json::from_slice(&fs::read(results.join("citlali.json")).unwrap()).unwrap();
    let first = &report["execution_summary"]["mbias"]["pre_exclusion"]["1"]["r2"][0];
    let count = |state: &str| -> u64 {
        ["c2t", "g2a"]
            .map(|kind| first[format!("{kind}_{state}")].as_u64().unwrap())
            .iter()
            .sum()
    };
    let (methylated, unmethylated) = (count("m") as f64, count("u") as f64);
    let share = 100.0 * methylated / (methylated + unmethylated);
    assert!(tutorial.contains(&format!("| M-bias, CpG in R2 at cycle 1 | {share:.0}% |")));
}
