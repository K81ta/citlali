//! Resource planning for production mapping.

use super::policy::{scaled, ProductionMappingPolicy};
use super::runtime::{RunStages, RuntimeConfig, THREAD_STACK_BYTES};

pub(crate) fn runtime_config(
    policy: ProductionMappingPolicy,
    max_mate_gap: u64,
    threads: usize,
    working_bytes: usize,
) -> Result<(RuntimeConfig, usize), String> {
    const MIB: usize = 1024 * 1024;
    const HEAP_PER_WORKER: usize = 6 * MIB;
    const ITEM_BYTES: usize = 2 * MIB;
    const MAX_ITEMS_PER_WORKER: usize = 12;
    let stages = RunStages::for_threads(threads);
    let worker_count = threads.saturating_sub(1).max(1);
    // Once the scheduling window is full, more memory is useful for
    // sorting. Leave at least a quarter of working memory for output.
    let mapping_target = 64 * MIB + threads.max(1) * scaled(32, 24) * MIB;
    let total_bytes = mapping_target.min(working_bytes - working_bytes / 4);
    // The caller's stack already exists; account only for spawned stages.
    let producer_stack = usize::from(stages == RunStages::Pipelined) * THREAD_STACK_BYTES;
    // The input thread can also map already-admitted groups, so its scratch
    // counts alongside the caller and the dedicated mapping workers.
    let producer_heap = usize::from(stages == RunStages::Pipelined) * HEAP_PER_WORKER;
    let worker_stack = THREAD_STACK_BYTES;
    let worker_count = worker_count.min(
        1 + (total_bytes.saturating_sub(producer_stack + producer_heap + HEAP_PER_WORKER)
            / (worker_stack + HEAP_PER_WORKER)),
    );
    let memory_budget_bytes = total_bytes
        .checked_sub(producer_stack + (worker_count - 1) * worker_stack)
        .ok_or("memory budget cannot hold the mapping and producer thread stacks")?;
    // A slow placement can leave several finished work items waiting for
    // ordered delivery. Allow a wider scheduling window when there is space
    // for these records. Their actual allocations still charge the budget.
    let queue_items = (memory_budget_bytes / ITEM_BYTES)
        .clamp(2 * worker_count, MAX_ITEMS_PER_WORKER * worker_count);
    let runtime = RuntimeConfig {
        stages,
        worker_count,
        input_batch_byte_target: (memory_budget_bytes / 32).clamp(64 * 1024, 8 * MIB),
        memory_budget_bytes,
        work_queue_item_limit: queue_items,
        work_queue_byte_limit: (memory_budget_bytes / 32).clamp(128 * 1024, 64 * MIB),
        result_queue_item_limit: queue_items,
        result_queue_byte_limit: (memory_budget_bytes / 16).clamp(256 * 1024, 128 * MIB),
        score_policy: policy.score,
        search_policy: super::policy::SearchPolicy {
            validity_floor: policy.validity_floor,
            max_mate_gap,
        },
    };
    Ok((runtime, working_bytes - total_bytes))
}
