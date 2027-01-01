use super::contigs::{base_count, ContigRecord};
use super::error::{resource, Result};
use crate::runtime::budget::resolve_memory_budget;
use crate::search::meth::{build_memory_bound, sharded_memory_bound};
use crate::search::SearchSpace;

const KIB: u64 = 1024;
const MIB: u64 = 1024 * KIB;
pub(super) const MIN_RESERVE_BYTES: u64 = 128 * MIB;

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct PrepareResourceRequest {
    pub memory_bytes: Option<u64>,
    pub threads: Option<usize>,
}

#[derive(Debug)]
pub(super) struct ReferenceBuildPlan {
    pub(super) threads: usize,
    pub(super) sharded: bool,
}

pub(super) fn canonical_memory_bytes(contigs: &[ContigRecord]) -> Result<u64> {
    // The validated dictionary is compacted before it enters this stage.
    let per_contig = size_of::<ContigRecord>();
    checked_sum(
        &[
            base_count(contigs).div_ceil(2),
            checked_mul(
                contigs.len() as u64,
                per_contig as u64,
                "contig metadata size",
            )?,
            contigs.iter().map(|c| c.name.capacity() as u64).sum(),
            16 * KIB,
        ],
        "canonical reference memory estimate",
    )
}

pub(super) fn plan_reference_resources(
    contigs: &[ContigRecord],
    selected: &[SearchSpace],
    request: &PrepareResourceRequest,
) -> Result<ReferenceBuildPlan> {
    let budget = resolve_memory_budget(request.memory_bytes)
        .map_err(resource)?
        .budget_bytes;
    let available = std::thread::available_parallelism().map_or(1, usize::from);
    let threads = request.threads.unwrap_or(available).min(available);
    plan_with_limits(contigs, selected, budget, threads)
}

/// Components are built sequentially. Keep enough memory for the general
/// builder as well, in case a shard exceeds the per-worker output credit.
fn plan_with_limits(
    contigs: &[ContigRecord],
    selected: &[SearchSpace],
    budget: u64,
    threads: usize,
) -> Result<ReferenceBuildPlan> {
    let genome = canonical_memory_bytes(contigs)?;
    let bases = base_count(contigs);
    // All Format-5 components use the same geometry and are built sequentially.
    if let Some(&space) = selected.first() {
        let bytes = build_memory_bound(bases)
            .ok_or_else(|| resource("search index exceeds platform address space"))?;
        let needed = with_reserve(genome.saturating_add(bytes));
        if needed > budget {
            return Err(resource(format!(
                "the {} index needs {needed} bytes of memory, but the memory budget is {budget} bytes",
                space.directory_name()
            )));
        }
    }
    for workers in (1..=threads).rev() {
        if sharded_memory_bound(bases, workers)
            .is_some_and(|bytes| with_reserve(genome.saturating_add(bytes)) <= budget)
        {
            return Ok(ReferenceBuildPlan {
                threads: workers,
                sharded: true,
            });
        }
    }
    Ok(ReferenceBuildPlan {
        threads,
        sharded: false,
    })
}

fn with_reserve(bytes: u64) -> u64 {
    bytes.saturating_add((bytes / 10).max(MIN_RESERVE_BYTES))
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

    fn plan(base_length: u64, memory_bytes: u64, threads: usize) -> Result<ReferenceBuildPlan> {
        // Model the effective limits independently of the test host.
        plan_with_limits(
            &contigs(base_length),
            &SearchSpace::ALL,
            memory_bytes,
            threads,
        )
    }

    fn contigs(base_length: u64) -> Vec<ContigRecord> {
        vec![ContigRecord {
            internal_id: 0,
            name: "chr1".into(),
            base_offset: 0,
            base_length,
            m5: [0; 16],
        }]
    }

    fn smallest_budget(base_length: u64) -> u64 {
        let largest = build_memory_bound(base_length).unwrap();
        with_reserve(canonical_memory_bytes(&contigs(base_length)).unwrap() + largest)
    }

    #[test]
    fn sharding_accounts_for_pages_and_per_worker_scratch() {
        let bases = 3_000_000_000;
        assert!(plan(bases, 10_000_000_000, 16).unwrap().sharded);
        assert!(!plan(bases, smallest_budget(bases), 16).unwrap().sharded);
        assert!(!plan(100, 512 * MIB, 4).unwrap().sharded);
        let single = with_reserve(
            canonical_memory_bytes(&contigs(bases)).unwrap()
                + sharded_memory_bound(bases, 1).unwrap(),
        );
        let limited = plan(bases, single, 16).unwrap();
        assert!(limited.sharded);
        assert_eq!(limited.threads, 1);
    }

    #[test]
    fn wide_coordinates_require_the_general_builder_even_with_memory_to_spare() {
        let bases = (1_u64 << 32) + 1;
        assert!(!plan(bases, 32 * 1024 * MIB, 4).unwrap().sharded);
        assert!(plan(bases, smallest_budget(bases) - 1, 4).is_err());
    }

    #[test]
    fn a_budget_below_the_largest_index_is_rejected() {
        let bases = 3_000_000_000;
        let needed = smallest_budget(bases);
        plan(bases, needed, 4).unwrap();
        let error = plan(bases, needed - 1, 4).unwrap_err().to_string();
        assert!(error.contains(&format!("needs {needed} bytes")), "{error}");
        assert!(
            error.contains(&format!("budget is {} bytes", needed - 1)),
            "{error}"
        );
    }

    #[test]
    fn one_thread_builds_one_index_at_a_time() {
        let plan = plan(10_000_000, 64 * 1024 * MIB, 1).unwrap();
        assert_eq!(plan.threads, 1);
        assert!(plan.sharded);
    }
}
