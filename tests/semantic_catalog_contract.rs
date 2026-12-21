use citlali::fragment_record::AnalysisMode;
use citlali::fragment_record::{
    AdapterCandidateSummary, EvidenceRole, MappingPolicyProvenance, PolicyIdentity,
    RunSemanticCatalog, SourceCatalogEntry,
};
use citlali::input::{InputSource, LibraryId, SampleId, SampleLibraryAssignment};

fn source_entry() -> SourceCatalogEntry {
    let source = InputSource::single(7, "unused.fq").with_sample_library(
        SampleLibraryAssignment::new(SampleId::new(1), LibraryId::new(2)),
    );
    SourceCatalogEntry::from_identified_source(&source, policies())
}

fn policy_identity(name: &str) -> PolicyIdentity {
    PolicyIdentity {
        name: name.to_owned(),
        parameters: [3; 32],
    }
}

fn policies() -> MappingPolicyProvenance {
    MappingPolicyProvenance {
        calibration: None,
        fragment_interpretation: policy_identity("physical"),
        annotation: policy_identity("annotation"),
        search: policy_identity("search"),
        alignment: policy_identity("alignment"),
        decision: policy_identity("decision"),
        validity_floor: policy_identity("validity-floor"),

        mapq_policy: policy_identity("mapq"),
        base_event_schema: policy_identity("base-events"),
    }
}

#[test]
fn source_catalog_roles_follow_r2_presence() {
    let assignment = SampleLibraryAssignment::new(SampleId::new(1), LibraryId::new(2));
    let se = InputSource::single(7, "r1.fq").with_sample_library(assignment.clone());
    let pe = InputSource::paired(8, "r1.fq", "r2.fq").with_sample_library(assignment);
    assert_eq!(
        SourceCatalogEntry::from_identified_source(&se, policies()).roles,
        vec![EvidenceRole::R1]
    );
    assert_eq!(
        SourceCatalogEntry::from_identified_source(&pe, policies()).roles,
        vec![EvidenceRole::R1, EvidenceRole::R2]
    );
}

#[test]
fn catalog_handles_multiple_libraries_and_multiple_sources_per_library() {
    let a = source_entry();
    let mut b = a.clone();
    b.source_id = 8;
    let mut c = a.clone();
    c.source_id = 9;
    c.library_id = 3;
    let forward = RunSemanticCatalog::new(
        "ref:test",
        AnalysisMode::Dna,
        vec![a.clone(), b.clone(), c.clone()],
    )
    .unwrap();
    let reverse =
        RunSemanticCatalog::new("ref:test", AnalysisMode::Dna, vec![c, b.clone(), a.clone()])
            .unwrap();
    assert_eq!(forward.digest(), reverse.digest());
    assert_eq!(
        forward.source(7).unwrap().library_id,
        forward.source(8).unwrap().library_id
    );
    assert_ne!(
        forward.source(7).unwrap().library_id,
        forward.source(9).unwrap().library_id
    );
    b.sample_id = 99;
    assert!(RunSemanticCatalog::new("ref:test", AnalysisMode::Dna, vec![a, b]).is_err());
}

#[test]
fn durable_catalog_requires_canonical_adapter_sequences() {
    let mut source = source_entry();
    source.adapter_candidates.push(AdapterCandidateSummary {
        role: EvidenceRole::R1,
        name: "user".into(),
        sequence: "ACGT".into(),
    });
    let catalog = RunSemanticCatalog::new("ref:test", AnalysisMode::Dna, vec![source]).unwrap();
    let encoded = catalog.encode_json().unwrap();
    let decoded = RunSemanticCatalog::decode_json(&encoded, 1 << 20).unwrap();
    assert_eq!(decoded, catalog);
    assert_eq!(
        decoded.source(7).unwrap().policies.mapq_policy,
        policy_identity("mapq")
    );
    let mut data: serde_json::Value = serde_json::from_slice(&encoded).unwrap();
    for sequence in ["ACNGT", "ACRGT", "acgt", "AC+GT", ""] {
        data["sources"][0]["adapter_candidates"][0]["sequence"] = sequence.into();
        let invalid = serde_json::to_vec(&data).unwrap();
        assert!(
            RunSemanticCatalog::decode_json(&invalid, 1 << 20).is_err(),
            "accepted noncanonical adapter {sequence:?}"
        );
    }
}
