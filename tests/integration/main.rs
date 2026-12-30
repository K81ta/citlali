#[path = "../support/mod.rs"]
mod support;

#[path = "../support/fragment_record.rs"]
mod fragment_record;
#[path = "../support/reference_artifact.rs"]
mod reference_artifact;

mod accuracy;
mod archive_recovery;
mod bisulfite_strand_report;
mod calibrate;
mod calibrate_profile;
mod cpg_counts;
mod methylation_state;
mod molecule_grouping_contract;
mod non_conversion;
mod output_compression;
mod parallel_export;
mod parallel_run;
mod per_contig_report;
mod reference_contract;
mod search_contract;
mod semantic_catalog_contract;
mod single_end;
mod three_prime;
mod workflow_report_contract;
