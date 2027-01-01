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
    let published =
        fs::read_to_string(repository.join("docs/assets/examples/directional-wgbs.html")).unwrap();
    assert!(
        html == published,
        "regenerate the example report with the tutorial commands"
    );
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
    let mapping = &report["mapping_summary"];
    assert_eq!(mapping["mapped"], 7_935);
    assert_eq!(mapping["unmapped"], 65);
    let molecules = &report["execution_summary"]["molecule_summary"];
    assert_eq!(molecules["eligible_fragments"], mapping["mapped"]);
    assert_eq!(molecules["duplicates"], 1_139);
    assert_eq!(molecules["groups"], 6_796);
    let cg = &report["execution_summary"]["per_contig"]["contigs"][0]["context_calls"]["cg"];
    assert_eq!(cg["methylated"], 5_808);
    assert_eq!(cg["unmethylated"], 2_745);
    assert_eq!(mapping["adapter_selection"]["kit"], "truseq");
    assert_eq!(mapping["adapter_selection"]["sampled_fragments"], 8_000);
    assert_eq!(mapping["adapter_candidates"].as_array().unwrap().len(), 2);
    // CpG methylation over the outermost bases of one read end.
    let share = |stage: &str, mate: &str, bases: u64| {
        let count = |state: &str| -> f64 {
            (1..=bases)
                .flat_map(|base| ["c2t", "g2a"].map(|kind| (base.to_string(), kind)))
                .map(|(base, kind)| {
                    let position = &report["execution_summary"]["mbias"][stage][base];
                    position[mate][0][format!("{kind}_{state}")]
                        .as_f64()
                        .unwrap()
                })
                .sum()
        };
        100.0 * count("m") / (count("m") + count("u"))
    };
    let first = share("pre_exclusion", "r2", 1);
    assert!(tutorial.contains(&format!(
        "| M-bias, CpG at the first base of R2 | {first:.0}% |"
    )));
    // The filled-in bases are at the end of R1, next to the adapter, and not at the end of R2.
    assert!(share("far_end", "r1", 4) < 25.0);
    assert!(share("far_end", "r2", 4) > 60.0);
}
