use super::contigs::{ContigHeader, ContigRecord};
use super::error::{resource, Result};
use crate::runtime::budget::{resolve_memory_budget, MemoryBudgetSource};
use crate::search::{build_memory_bound, SearchSpace};
use serde::Serialize;

const KIB: u64 = 1024;
const MIB: u64 = 1024 * KIB;
const RUNTIME_HEADROOM_MIN_BYTES: u64 = 128 * MIB;
pub(super) const INDEX_WORKER_STACK_BYTES: usize = 2 * MIB as usize;

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct PrepareResourceRequest {
    pub memory_bytes: Option<u64>,
    pub threads: Option<usize>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct ResourcePlanSummary {
    pub memory_budget_bytes: u64,
    pub memory_source: MemoryBudgetSource,
    pub detected_ceiling_bytes: Option<u64>,
    pub thread_limit: usize,
    pub worker_count: usize,
    pub memory_floor_bytes: u64,
    pub estimated_peak_bytes: u64,
}

#[derive(Debug)]
pub(super) struct ReferenceBuildPlan<'a> {
    pub(super) summary: ResourcePlanSummary,
    pub(super) batches: Vec<&'a [SearchSpace]>,
}

pub(crate) fn validate_resource_request(request: &PrepareResourceRequest) -> Result<()> {
    if request.threads == Some(0) {
        return Err(resource("--threads must be greater than zero"));
    }
    if let Some(bytes) = request.memory_bytes {
        if bytes == 0 {
            return Err(resource("--memory must be greater than zero"));
        }
        if bytes <= RUNTIME_HEADROOM_MIN_BYTES {
            return Err(resource(format!(
                "memory budget {bytes} bytes must exceed the reference-build headroom of {RUNTIME_HEADROOM_MIN_BYTES} bytes"
            )));
        }
    }
    Ok(())
}

pub(super) fn canonical_memory_bytes(header: &ContigHeader) -> Result<u64> {
    // Each name is owned once. Include allocation overhead and parsing buffers.
    let per_contig = size_of::<ContigRecord>() + 32;
    checked_sum(
        &[
            header.total_base_count.div_ceil(2),
            checked_mul(
                header.contig_count,
                per_contig as u64,
                "contig metadata size",
            )?,
            header.string_pool_size,
            16 * KIB,
        ],
        "canonical reference memory estimate",
    )
}

pub(super) fn plan_reference_resources<'a>(
    header: &ContigHeader,
    selected: &'a [SearchSpace],
    request: &PrepareResourceRequest,
) -> Result<ReferenceBuildPlan<'a>> {
    let memory = resolve_memory_budget(request.memory_bytes).map_err(resource)?;
    let memory_budget_bytes = memory.budget_bytes;
    let available_threads = std::thread::available_parallelism().map_or(1, |value| value.get());
    let thread_limit = request
        .threads
        .unwrap_or(available_threads)
        .min(available_threads);
    let base_count = header.total_base_count;
    let bounds = selected
        .iter()
        .map(|&space| {
            build_memory_bound(space, base_count)
                .ok_or_else(|| resource("search index exceeds platform address space"))
        })
        .collect::<Result<Vec<_>>>()?;
    let index_bytes = bounds.iter().copied().max().unwrap();
    let canonical_bytes = canonical_memory_bytes(header)?;
    let fixed_bytes = checked_sum(
        &[canonical_bytes, index_bytes],
        "reference-build memory estimate",
    )?;
    let worker_stack = INDEX_WORKER_STACK_BYTES as u64;
    let memory_floor_bytes = with_build_headroom(fixed_bytes)
        .ok_or_else(|| resource("reference-build memory floor overflow"))?;
    let remaining = memory_budget_bytes.checked_sub(memory_floor_bytes).ok_or_else(|| {
        resource(format!(
            "memory budget {memory_budget_bytes} bytes is below the current reference-build floor of {memory_floor_bytes} bytes"
        ))
    })?;

    let worker_count = (thread_limit as u64)
        .min(index_bytes.div_ceil(worker_stack).max(1))
        .min((remaining / worker_stack).max(1)) as usize;
    let stack_bytes = if worker_count == 1 {
        0
    } else {
        worker_count as u64 * worker_stack
    };
    let batch_budget = memory_budget_bytes - stack_bytes;
    let mut batches = Vec::new();
    let mut start = 0;
    let mut working_bytes = canonical_bytes;
    let mut peak = memory_floor_bytes;
    for (index, bound) in bounds.into_iter().enumerate() {
        let fits = working_bytes
            .checked_add(bound)
            .and_then(with_build_headroom)
            .is_some_and(|required| required <= batch_budget);
        if index - start == worker_count || !fits {
            batches.push(&selected[start..index]);
            start = index;
            working_bytes = canonical_bytes;
        }
        // The floor reserves enough memory to build each component alone.
        working_bytes += bound;
        peak = peak.max(with_build_headroom(working_bytes).unwrap());
    }
    batches.push(&selected[start..]);
    Ok(ReferenceBuildPlan {
        batches,
        summary: ResourcePlanSummary {
            memory_budget_bytes,
            memory_source: memory.source,
            detected_ceiling_bytes: memory.detected_ceiling_bytes,
            thread_limit,
            worker_count,
            memory_floor_bytes,
            estimated_peak_bytes: peak + stack_bytes,
        },
    })
}

fn with_build_headroom(bytes: u64) -> Option<u64> {
    bytes.checked_add((bytes / 10).max(RUNTIME_HEADROOM_MIN_BYTES))
}

fn checked_mul(left: u64, right: u64, label: &str) -> Result<u64> {
    left.checked_mul(right)
        .ok_or_else(|| resource(format!("{label} overflow")))
}

fn checked_sum(values: &[u64], label: &str) -> Result<u64> {
    values.iter().try_fold(0_u64, |sum, &value| {
        sum.checked_add(value)
            .ok_or_else(|| resource(format!("{label} overflow")))
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn large_reference_build_fits_without_a_dense_sequence_copy() {
        let base_count = 3_000_000_000;
        let header = fixture_header(base_count);
        let plan = plan_reference_resources(
            &header,
            &SearchSpace::ALL,
            &PrepareResourceRequest {
                memory_bytes: Some(16_000_000_000),
                threads: Some(4),
            },
        )
        .unwrap();
        let largest_component = 80 + (4_u64.pow(12) + 1) * 4 + (base_count / 5) * 8;
        assert_eq!(
            build_memory_bound(SearchSpace::Dna, base_count).unwrap(),
            largest_component
        );
        assert!(plan.summary.memory_floor_bytes > largest_component + base_count.div_ceil(2));
        assert!(plan.summary.estimated_peak_bytes < plan.summary.memory_budget_bytes);
        assert_eq!(
            plan.batches.iter().map(|batch| batch.len()).max(),
            Some(plan.summary.worker_count.min(SearchSpace::ALL.len()))
        );
    }

    #[test]
    fn planner_reports_the_current_floor_before_building() {
        let header = fixture_header(10_000_000);
        let mut request = PrepareResourceRequest {
            memory_bytes: Some(4096 * MIB),
            threads: Some(4),
        };
        let plan = plan_reference_resources(&header, &SearchSpace::ALL, &request).unwrap();
        request.memory_bytes = Some(plan.summary.memory_floor_bytes);
        let limited = plan_reference_resources(&header, &SearchSpace::ALL, &request).unwrap();
        assert_eq!(limited.summary.worker_count, 1);
        assert!(limited.batches.iter().all(|batch| batch.len() == 1));
        assert_eq!(
            limited.summary.estimated_peak_bytes,
            plan.summary.memory_floor_bytes
        );
        request.memory_bytes = Some(plan.summary.memory_floor_bytes - 1);
        let error = plan_reference_resources(&header, &SearchSpace::ALL, &request).unwrap_err();
        assert!(error
            .to_string()
            .contains("below the current reference-build floor"));
    }

    fn fixture_header(base_count: u64) -> ContigHeader {
        ContigHeader {
            format_version: 1,
            header_size: 48,
            record_size: 48,
            contig_count: 10,
            total_base_count: base_count,
            string_pool_size: 50,
            reserved: 0,
        }
    }
}
