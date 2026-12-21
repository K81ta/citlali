//! Resource planning and policy identities for production mapping.

use sha2::{Digest, Sha256};

use crate::fragment::PrimerInterval;
use crate::fragment_record::{FragmentEndIntervals, MappingPolicyProvenance, PolicyIdentity};
use crate::input::ReadRole;

use super::model::AnalysisMode;
use super::policy::ProductionMappingPolicy;
use super::runtime::{RuntimeConfig, THREAD_STACK_BYTES};

pub(crate) const MAPQ_POLICY_NAME: &str = "score-margin-v1";

fn policy_identity(name: &str, update: impl FnOnce(&mut Sha256)) -> PolicyIdentity {
    let mut digest = Sha256::new();
    digest.update(b"citlali-production-policy\0");
    digest.update((name.len() as u64).to_le_bytes());
    digest.update(name.as_bytes());
    update(&mut digest);
    PolicyIdentity {
        name: name.to_owned(),
        parameters: digest.finalize().into(),
    }
}

pub(crate) fn runtime_config(
    policy: ProductionMappingPolicy,
    worker_count: usize,
    working_bytes: usize,
) -> Result<(RuntimeConfig, usize), String> {
    const MIB: usize = 1024 * 1024;
    const HEAP_PER_WORKER: usize = 6 * MIB;
    const ITEM_BYTES: usize = 2 * MIB;
    const MAX_ITEMS_PER_WORKER: usize = 12;
    // Once the scheduling window is full, more memory is useful for
    // sorting. Leave at least a quarter of working memory for output.
    let mapping_target = 64 * MIB + worker_count * 32 * MIB;
    let total_bytes = mapping_target.min(working_bytes - working_bytes / 4);
    // Reserve the producer's stack and use the remaining space to choose
    // how many workers can have stack and working storage simultaneously.
    let worker_count = worker_count.min(
        (total_bytes.saturating_sub(THREAD_STACK_BYTES) / (THREAD_STACK_BYTES + HEAP_PER_WORKER))
            .max(1),
    );
    let memory_budget_bytes = total_bytes
        .checked_sub((worker_count + 1) * THREAD_STACK_BYTES)
        .ok_or("memory budget cannot hold the mapping and producer thread stacks")?;
    // A slow placement can leave several finished work items waiting for
    // ordered delivery. Allow a wider scheduling window when there is space
    // for these records. Their actual allocations still charge the budget.
    let queue_items = (memory_budget_bytes / ITEM_BYTES)
        .clamp(2 * worker_count, MAX_ITEMS_PER_WORKER * worker_count);
    let runtime = RuntimeConfig {
        worker_count,
        input_batch_byte_target: (memory_budget_bytes / 32).clamp(64 * 1024, 8 * MIB),
        memory_budget_bytes,
        work_queue_item_limit: queue_items,
        work_queue_byte_limit: (memory_budget_bytes / 32).clamp(128 * 1024, 64 * MIB),
        result_queue_item_limit: queue_items,
        result_queue_byte_limit: (memory_budget_bytes / 16).clamp(256 * 1024, 128 * MIB),
        score_policy: policy.score,
        validity_floor_policy: policy.validity_floor,
    };
    Ok((runtime, working_bytes - total_bytes))
}

pub(crate) fn mapping_policies(
    mode: AnalysisMode,
    primer_intervals: &[PrimerInterval],
    policy: ProductionMappingPolicy,
    end_intervals: FragmentEndIntervals,
) -> MappingPolicyProvenance {
    MappingPolicyProvenance {
        calibration: None,
        fragment_interpretation: policy_identity("physical-pe-overlap", |digest| {
            let [r1, r2] = end_intervals.primer.0;
            if end_intervals.primer != Default::default()
                || end_intervals.primer_3p != Default::default()
            {
                digest.update(b"fragment-interval-union");
            }
            digest.update(r1.to_le_bytes());
            if r1 != r2 {
                digest.update(r2.to_le_bytes());
            }
            if end_intervals.primer_3p != Default::default() {
                digest.update(b"trim-3p");
                for length in end_intervals.primer_3p.0 {
                    digest.update(length.to_le_bytes());
                }
            }
        }),
        annotation: policy_identity(&end_intervals.annotation_name(), |digest| {
            if end_intervals != FragmentEndIntervals::default() {
                digest.update(b"fragment-interval-union");
            }
            for primer in primer_intervals {
                digest.update([u8::from(primer.role == ReadRole::R2)]);
                digest.update(primer.start.to_le_bytes());
                digest.update(primer.end.to_le_bytes());
            }
        }),
        search: policy_identity("physical-seed-pair-gap", |digest| {
            digest.update([mode as u8]);
            digest.update(crate::search::INDEX_SCHEMA_VERSION.to_le_bytes());
            use super::policy::SearchPolicy;
            for limit in [
                SearchPolicy::PRIMARY_ANCHORS,
                SearchPolicy::RESCUE_ANCHORS,
                SearchPolicy::WITNESSES,
                SearchPolicy::CORRIDOR_SLACK,
            ] {
                digest.update((limit as u64).to_le_bytes());
            }
            digest.update(SearchPolicy::MAX_UNSEQUENCED_REF_GAP.to_le_bytes());
        }),
        alignment: policy_identity("alignment/physical-base-v1", |digest| {
            digest.update(policy.score.substitution_cost.to_le_bytes());
            digest.update(policy.score.gap_open_cost.to_le_bytes());
            digest.update(policy.score.gap_extend_cost.to_le_bytes());
        }),
        decision: policy_identity("decision/physical-junction", |digest| {
            digest.update(policy.score.segment_open_cost.to_le_bytes())
        }),
        validity_floor: policy_identity("validity-floor", |digest| {
            digest.update(policy.validity_floor.score().to_le_bytes())
        }),
        mapq_policy: policy_identity(MAPQ_POLICY_NAME, |_| {}),
        base_event_schema: policy_identity("base-event-schema", |digest| {
            digest.update(b"citlali-base-events")
        }),
    }
}
