use super::contigs::{base_count, ContigRecord};
use super::error::{resource, Result};
use crate::runtime::budget::resolve_memory_budget;
use crate::search::{build_memory_bound, SearchSpace};

const KIB: u64 = 1024;
const MIB: u64 = 1024 * KIB;
pub(super) const MIN_RESERVE_BYTES: u64 = 128 * MIB;

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct PrepareResourceRequest {
    pub memory_bytes: Option<u64>,
    pub threads: Option<usize>,
}

#[derive(Debug)]
pub(super) struct ReferenceBuildPlan<'a> {
    pub(super) threads: usize,
    /// Indexes that are built at the same time. The groups run one after another.
    pub(super) groups: Vec<&'a [SearchSpace]>,
}

pub(super) fn canonical_memory_bytes(contigs: &[ContigRecord]) -> Result<u64> {
    // Each name is owned once. Include allocation overhead and parsing buffers.
    let per_contig = size_of::<ContigRecord>() + 32;
    checked_sum(
        &[
            base_count(contigs).div_ceil(2),
            checked_mul(
                contigs.len() as u64,
                per_contig as u64,
                "contig metadata size",
            )?,
            contigs.iter().map(|c| c.name.len() as u64).sum(),
            16 * KIB,
        ],
        "canonical reference memory estimate",
    )
}

/// Groups the indexes so that the packed genome, the indexes of one group and
/// a reserve fit into the memory budget.
pub(super) fn plan_reference_resources<'a>(
    contigs: &[ContigRecord],
    selected: &'a [SearchSpace],
    request: &PrepareResourceRequest,
) -> Result<ReferenceBuildPlan<'a>> {
    let budget = resolve_memory_budget(request.memory_bytes)
        .map_err(resource)?
        .budget_bytes;
    let available = std::thread::available_parallelism().map_or(1, usize::from);
    let threads = request.threads.unwrap_or(available).min(available);
    let genome = canonical_memory_bytes(contigs)?;
    let mut groups = Vec::new();
    let mut start = 0;
    let mut used = genome;
    for (index, &space) in selected.iter().enumerate() {
        let bytes = build_memory_bound(space, base_count(contigs))
            .ok_or_else(|| resource("search index exceeds platform address space"))?;
        if index > start && (threads == 1 || with_reserve(used + bytes) > budget) {
            groups.push(&selected[start..index]);
            start = index;
            used = genome;
        }
        used += bytes;
        let needed = with_reserve(used);
        if needed > budget {
            return Err(resource(format!(
                "the {} index needs {needed} bytes of memory, but the memory budget is {budget} bytes",
                space.directory_name()
            )));
        }
    }
    groups.push(&selected[start..]);
    Ok(ReferenceBuildPlan { threads, groups })
}

fn with_reserve(bytes: u64) -> u64 {
    bytes + (bytes / 10).max(MIN_RESERVE_BYTES)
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
    use SearchSpace::{C2t, Dna, G2a};

    fn plan(
        base_length: u64,
        memory_bytes: u64,
        threads: usize,
    ) -> Result<ReferenceBuildPlan<'static>> {
        plan_reference_resources(
            &contigs(base_length),
            &SearchSpace::ALL,
            &PrepareResourceRequest {
                memory_bytes: Some(memory_bytes),
                threads: Some(threads),
            },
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
        let largest = SearchSpace::ALL
            .iter()
            .map(|&space| build_memory_bound(space, base_length).unwrap())
            .max()
            .unwrap();
        with_reserve(canonical_memory_bytes(&contigs(base_length)).unwrap() + largest)
    }

    #[test]
    fn converted_index_budget_includes_both_directories_and_all_sampled_coordinates() {
        let bases = 3_100_000_000;
        let directory = (3_u64.pow(16) + 1) * 4;
        let postings = (bases / 5) * 7;
        for space in [C2t, G2a] {
            assert_eq!(build_memory_bound(space, bases), Some(directory + postings));
        }
        let memory = 16_000_000_000;
        let genome = canonical_memory_bytes(&contigs(bases)).unwrap();
        assert!(with_reserve(genome + 2 * (directory + postings)) < memory);
        plan(bases, memory, 4).unwrap();
    }

    #[test]
    fn indexes_share_a_group_while_the_budget_holds_them() {
        if std::thread::available_parallelism().map_or(1, usize::from) == 1 {
            return;
        }
        let bases = 3_000_000_000;
        let groups = |memory| plan(bases, memory, 4).unwrap().groups;
        assert_eq!(groups(64 * 1024 * MIB), [&[Dna, C2t, G2a][..]]);
        assert_eq!(groups(12 * 1024 * MIB), [&[Dna, C2t][..], &[G2a]]);
        assert_eq!(groups(smallest_budget(bases)), [&[Dna][..], &[C2t], &[G2a]]);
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
        assert_eq!(plan.groups, [&[Dna][..], &[C2t], &[G2a]]);
    }
}
