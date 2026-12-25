//! Resource planning for production mapping.

use super::policy::{scaled, ProductionMappingPolicy};
use super::runtime::{
    RuntimeConfig, CHUNKS_PER_WORKER, CHUNK_BYTES, PARALLEL_MEMORY_FLOOR, THREAD_STACK_BYTES,
};

pub(crate) fn runtime_config(
    policy: ProductionMappingPolicy,
    max_mate_gap: u64,
    threads: usize,
    working_bytes: usize,
) -> Result<(RuntimeConfig, usize), String> {
    const MIB: usize = 1024 * 1024;
    const HEAP_PER_WORKER: usize = 6 * MIB;
    // Plan room for the full window of regular chunks in addition to each worker's
    // active mapping storage. The FASTQ payload has a base and a quality byte, and
    // the prepared rows and the columns of the saved records coexist with it. The
    // allowance for each base also covers short reads, whose rows are mostly fixed
    // fields. This is headroom for selecting worker count, not an admission limit.
    const PREPARED_BYTES_PER_BASE: usize = 120;
    const RETAINED_CHUNK_BYTES: usize = CHUNK_BYTES + CHUNK_BYTES / 2 * PREPARED_BYTES_PER_BASE;
    // Once the scheduling window is full, more memory is useful for sorting.
    // Leave at least a quarter of working memory for output.
    let mapping_target = 64 * MIB + threads.max(1) * scaled(32, 24) * MIB;
    let total_bytes = mapping_target.min(working_bytes - working_bytes / 4);
    let possible = (total_bytes
        / (THREAD_STACK_BYTES + HEAP_PER_WORKER + CHUNKS_PER_WORKER * RETAINED_CHUNK_BYTES))
        .max(1);
    let mut worker_count = threads.min(possible);
    let mut stack_bytes = worker_count * THREAD_STACK_BYTES;
    if worker_count == 1 || total_bytes.saturating_sub(stack_bytes) < PARALLEL_MEMORY_FLOOR {
        // Inline mapping uses the existing caller stack, and delivers each
        // record before admitting the next one.
        worker_count = 1;
        stack_bytes = 0;
    }
    let memory_budget_bytes = total_bytes
        .checked_sub(stack_bytes)
        .ok_or("memory budget cannot hold the mapping worker stacks")?;
    let runtime = RuntimeConfig {
        worker_count,
        input_batch_byte_target: CHUNK_BYTES,
        memory_budget_bytes,
        score_policy: policy.score,
        search_policy: super::policy::SearchPolicy {
            validity_floor: policy.validity_floor,
            max_mate_gap,
        },
    };
    Ok((runtime, working_bytes - total_bytes))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mapper::model::AnalysisMode;
    use crate::mapper::policy::SearchPolicy;

    #[test]
    fn retained_chunk_headroom_only_limits_memory_bound_parallelism() {
        let plan = |mib: usize, threads: usize| {
            runtime_config(
                ProductionMappingPolicy::for_reference(AnalysisMode::Dna, 1_000_000),
                SearchPolicy::DEFAULT_MAX_MATE_GAP,
                threads,
                mib * (1024 * 1024),
            )
            .unwrap()
            .0
        };
        assert_eq!(plan(51, 8).worker_count, 3);
        assert_eq!(plan(128, 8).worker_count, 7);
        assert_eq!(plan(160, 8).worker_count, 8);
        assert_eq!(plan(512, 32).worker_count, 30);
        assert_eq!(plan(1024, 32).worker_count, 32);
    }
}
