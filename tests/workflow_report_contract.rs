//! CLI export of archived placement confidence and reporting after replay.
#[path = "support/cli.rs"]
mod cli;
#[path = "support/fragment_record.rs"]
mod fragment_record;

use citlali::fragment_record::artifact::{ArtifactMetadata, ArtifactWriter};
use citlali::fragment_record::AnalysisMode;
use citlali::fragment_record::{
    ChemistryComparison, FragmentEndIntervals, LibraryMetadata, RunSemanticCatalog,
};
use citlali::reference::CanonicalReference;
use citlali::runtime::memory::MemoryBudget;
use sha2::{Digest, Sha256};
use std::fs;

#[test]
fn export_reports_recorded_confidence_and_rejects_a_truncated_artifact() {
    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("genome.fa");
    fs::write(&fasta, b">chr1\nCGCGCGCGCGCG\n").unwrap();
    let reference_path = dir.path().join("reference");
    citlali::reference::prepare_reference(&fasta, &reference_path).unwrap();
    let reference = CanonicalReference::open(&reference_path).unwrap();
    let artifact = dir.path().join("mapping.citlali-fragments");
    let mut entry = LibraryMetadata::new(false, FragmentEndIntervals::default());
    entry.sample_label = Some("<b>sample&</b>".to_owned());
    entry.library_label = Some("library<6>".to_owned());
    entry.read_group = Some("archive-read-group".to_owned());
    let catalog =
        RunSemanticCatalog::new(reference.reference_id(), AnalysisMode::Dna, entry).unwrap();
    let mut catalog_json: serde_json::Value =
        serde_json::from_slice(&catalog.encode_json().unwrap()).unwrap();
    catalog_json["producer_version"] = serde_json::json!("0.1.0-test-producer");
    let catalog =
        RunSemanticCatalog::decode_json(catalog_json.to_string().as_bytes(), 1 << 20).unwrap();
    let memory = MemoryBudget::new(16 << 20).unwrap();
    let metadata = ArtifactMetadata::new(&catalog, &reference, &memory).unwrap();
    let mut writer = ArtifactWriter::create(&artifact, &metadata, 32 << 10, &memory).unwrap();
    writer
        .push(&fragment_record::record(
            0,
            ChemistryComparison::Dna,
            b"TT",
            false,
        ))
        .unwrap();
    let stored = writer.complete().unwrap();

    let export_to = |output: &std::path::Path, emit| {
        cli::command(&[
            "export",
            "--emit",
            emit,
            "-r",
            reference_path.to_str().unwrap(),
            artifact.to_str().unwrap(),
            "-o",
            output.to_str().unwrap(),
            "--mem",
            "16MiB",
        ])
    };
    let output = dir.path().join("export");
    let incompatible = dir.path().join("coverage");
    let invalid = export_to(&incompatible, "coverage");
    assert!(!invalid.status.success());
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("DNA library"));
    assert!(!incompatible.exists());
    cli::assert_success(&export_to(&output, "bam"));
    let original = fs::read(output.join("citlali.json")).unwrap();
    assert!(!export_to(&output, "bam").status.success());
    assert_eq!(fs::read(output.join("citlali.json")).unwrap(), original);
    let report: serde_json::Value = serde_json::from_slice(&original).unwrap();
    assert_eq!(report["mode"], "dna");
    let mapping = &report["mapping_summary"];
    assert_eq!(mapping["citlali_version"], "0.1.0-test-producer");
    assert!(mapping["methylation_directionality"].is_null());
    assert_eq!(mapping["mapped"], 1);
    let mut mapq = vec![0; 61];
    mapq[60] = 1;
    assert_eq!(mapping["fragment_mapq"], serde_json::json!(mapq));
    assert_eq!(
        mapping["fragment_lengths"],
        serde_json::json!({
            "histogram": {}, "resolved": 0, "p25_bp": null, "median_bp": null, "p75_bp": null
        })
    );
    assert_eq!(
        mapping["sample_library"],
        serde_json::json!({
            "sample_label": "<b>sample&</b>",
            "library_label": "library<6>"
        })
    );
    assert_eq!(
        mapping["counts"],
        serde_json::to_value(&stored.counts).unwrap()
    );
    let execution = &report["execution_summary"];
    assert_eq!(execution["invocation"], "export");
    assert_eq!(execution["memory"]["budget_bytes"], 16 << 20);
    assert!(execution["mapping_workers"].is_null());
    assert!(execution["mapper_memory_budget_high_water_bytes"].is_null());
    assert!(execution["streaming_wall_time_ms"].is_u64());
    assert_eq!(execution["citlali_version"], citlali::version());
    assert_eq!(
        execution["reference_format_version"],
        citlali::reference::ARTIFACT_FORMAT_VERSION
    );
    assert_eq!(
        execution["fragment_format_version"],
        citlali::fragment_record::artifact::FORMAT_VERSION
    );
    for (name, field) in [
        ("alignments.bam", "bam_sha256"),
        ("alignments.bam.bai", "bam_index_sha256"),
    ] {
        let digest = Sha256::digest(fs::read(output.join(name)).unwrap());
        let expected: String = digest.iter().map(|byte| format!("{byte:02x}")).collect();
        assert_eq!(execution[field], expected);
    }
    let html = fs::read_to_string(output.join("citlali.html")).unwrap();
    assert!(html.contains("Mapped with</th><td>CITLALI 0.1.0-test-producer</td>"));
    assert!(html.contains("DNA library") && !html.contains("Methylation</h2>"));
    assert!(html.contains("<h1>&lt;b&gt;sample&amp;&lt;/b&gt;</h1>"));
    assert!(html.contains("DNA library · library&lt;6&gt;"));
    assert!(!html.contains("<b>sample&</b>"));
    let json = std::str::from_utf8(&original).unwrap();
    for unpublished in ["archive-read-group", "unavailable.fq"] {
        assert!(!json.contains(unpublished));
        assert!(!html.contains(unpublished));
    }

    let mut bytes = fs::read(&artifact).unwrap();
    bytes.truncate(bytes.len() - 8);
    fs::write(&artifact, bytes).unwrap();
    let damaged = dir.path().join("truncated-export");
    assert!(!export_to(&damaged, "all").status.success());
    assert!(!damaged.exists());
}
