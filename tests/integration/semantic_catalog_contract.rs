use citlali::fragment_record::AnalysisMode;
use citlali::fragment_record::{
    AdapterCandidateSummary, EvidenceRole, FragmentEndIntervals, LibraryMetadata,
    RunSemanticCatalog,
};

#[test]
fn durable_catalog_requires_canonical_adapter_sequences() {
    let mut source = LibraryMetadata::new(false, FragmentEndIntervals::default());
    source.adapter_candidates.push(AdapterCandidateSummary {
        role: EvidenceRole::R1,
        name: "user".into(),
        sequence: "ACGT".into(),
    });
    let catalog = RunSemanticCatalog::new("ref:test", AnalysisMode::Dna, source).unwrap();
    let encoded = catalog.encode_json().unwrap();
    let decoded = RunSemanticCatalog::decode_json(&encoded, 1 << 20).unwrap();
    assert_eq!(decoded, catalog);
    let mut data: serde_json::Value = serde_json::from_slice(&encoded).unwrap();
    for sequence in ["ACNGT", "ACRGT", "acgt", "AC+GT", ""] {
        data["library"]["adapter_candidates"][0]["sequence"] = sequence.into();
        let invalid = serde_json::to_vec(&data).unwrap();
        assert!(
            RunSemanticCatalog::decode_json(&invalid, 1 << 20).is_err(),
            "accepted noncanonical adapter {sequence:?}"
        );
    }
}

#[test]
fn only_paired_libraries_can_supply_a_second_mate_adapter() {
    for paired in [false, true] {
        let mut library = LibraryMetadata::new(paired, FragmentEndIntervals::default());
        library.adapter_candidates.push(AdapterCandidateSummary {
            role: EvidenceRole::R2,
            name: "reverse".into(),
            sequence: "ACGT".into(),
        });
        assert_eq!(
            RunSemanticCatalog::new("ref:test", AnalysisMode::Dna, library).is_ok(),
            paired
        );
    }
}

#[test]
fn the_catalog_stores_the_default_mate_gap_explicitly() {
    let library = LibraryMetadata::new(true, FragmentEndIntervals::default());
    let catalog = RunSemanticCatalog::new("ref:test", AnalysisMode::Dna, library).unwrap();
    let encoded = catalog.encode_json().unwrap();
    let mut data: serde_json::Value = serde_json::from_slice(&encoded).unwrap();
    assert_eq!(data["max_mate_gap"], 1_000);
    data.as_object_mut().unwrap().remove("max_mate_gap");
    let missing = serde_json::to_vec(&data).unwrap();
    assert!(RunSemanticCatalog::decode_json(&missing, 1 << 20).is_err());
}
