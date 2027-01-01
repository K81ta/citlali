//! Molecule counts of every reference CpG in one fixed array.
use std::rc::Rc;

use super::molecule::MolecularState;
use super::MethylationSiteKey;
use crate::fragment_record::GenomicOrientation;
use crate::methylation::CytosineContext;
use crate::reference::{CanonicalReference, ContigRecord, RANK_BLOCK};
use crate::runtime::memory::Capacity;

/// Numbers the CpGs of the reference in contig and forward coordinate order,
/// from zero, with the count before each block of bases.
/// Never counts a C and G on opposite sides of a contig boundary.
pub(super) struct CpgRank<'a> {
    pub(super) reference: &'a CanonicalReference,
    /// The first block of each contig.
    offsets: Vec<usize>,
    pub(super) prefixes: Vec<u64>,
    pub(super) total: u64,
}

impl<'a> CpgRank<'a> {
    pub(super) fn bytes(reference: &CanonicalReference) -> usize {
        reference.cpg_rank_blocks() * size_of::<u64>()
            + reference.contigs().len() * size_of::<usize>()
    }

    /// `memory` holds `bytes`.
    pub(super) fn build(
        reference: &'a CanonicalReference,
        memory: &Capacity,
    ) -> Result<Self, String> {
        memory
            .check(Self::bytes(reference))
            .map_err(|e| e.to_string())?;
        let mut prefixes = Vec::new();
        prefixes
            .try_reserve_exact(reference.cpg_rank_blocks())
            .map_err(|e| e.to_string())?;
        let mut offsets = Vec::new();
        offsets
            .try_reserve_exact(reference.contigs().len())
            .map_err(|e| e.to_string())?;
        let mut offset = 0;
        for contig in reference.contigs() {
            offsets.push(offset);
            offset += contig.base_length.div_ceil(RANK_BLOCK) as usize;
        }
        let total = reference
            .load_cpg_rank(&mut prefixes)
            .map_err(|e| e.to_string())?;
        Ok(Self {
            reference,
            offsets,
            prefixes,
            total,
        })
    }

    /// The ordinals of the CpGs whose C lies in a block.
    fn block(&self, block: usize) -> std::ops::Range<u64> {
        let end = self.prefixes.get(block + 1).copied();
        self.prefixes[block]..end.unwrap_or(self.total)
    }

    /// The ordinal of the CpG with its C at `position`.
    pub(super) fn ordinal(&self, contig_id: u64, position: u64) -> Result<u64, String> {
        let contig = self
            .reference
            .contig_by_internal_id(contig_id)
            .map_err(|e| e.to_string())?;
        if self.reference.count_cpgs(contig, position..position + 1) != 1 {
            return Err(format!("{}:{position} is not a forward CpG", contig.name));
        }
        let block = position / RANK_BLOCK;
        let ordinals = self.block(self.offsets[contig_id as usize] + block as usize);
        let before = self
            .reference
            .count_cpgs(contig, block * RANK_BLOCK..position);
        let ordinal = ordinals.start + before;
        if !ordinals.contains(&ordinal) {
            return Err(inconsistent(contig, position));
        }
        Ok(ordinal)
    }
}

fn inconsistent(contig: &ContigRecord, position: u64) -> String {
    format!(
        "inconsistent CpG rank for {}:{position}; rebuild the reference with `citlali prepare`",
        contig.name
    )
}

/// Set in the methylated count of a cytosine with a NoCall, which tells a
/// cytosine without any other call from one that no molecule reached.
// Ungrouped streams have no advance count. Use the same width as
// the external reducer, reserving the high bit for the missing-call flag.
const NO_CALL: u64 = 1 << 63;

/// Methylated and unmethylated molecules at the C and at the G of one CpG.
type CpgCount = [[u64; 2]; 2];

pub(super) struct CpgCounts<'a> {
    rank: Rc<CpgRank<'a>>,
    counts: Vec<CpgCount>,
}

impl<'a> CpgCounts<'a> {
    pub(super) fn prefer_sorter(
        reference: &CanonicalReference,
        eligible_fragments: u64,
    ) -> Result<bool, String> {
        Ok(eligible_fragments >= NO_CALL
            || eligible_fragments.saturating_mul(10)
                < reference.cpg_count().map_err(|e| e.to_string())?)
    }

    /// `None` if the array would take too much of the memory that the sorts need.
    pub(super) fn new(
        reference: &'a CanonicalReference,
        shared_rank: Option<&Rc<CpgRank<'a>>>,
        memory: &Capacity,
    ) -> Result<Option<Self>, String> {
        let limit = memory.limit_bytes();
        let cpgs = reference.cpg_count().map_err(|e| e.to_string())?;
        let counts_bytes = usize::try_from(cpgs)
            .ok()
            .and_then(|n| n.checked_mul(size_of::<CpgCount>()));
        let rank_bytes = shared_rank.map_or_else(|| CpgRank::bytes(reference), |_| 0);
        let Some(bytes) = counts_bytes.and_then(|n| n.checked_add(rank_bytes)) else {
            return Ok(None);
        };
        if bytes > limit {
            return Ok(None);
        }
        let rank = match shared_rank {
            Some(rank) => rank.clone(),
            None => Rc::new(CpgRank::build(reference, memory)?),
        };
        if rank.total != cpgs {
            return Err("the CpG rank file changed while it was read".to_owned());
        }
        Ok(Some(Self {
            rank,
            counts: vec![CpgCount::default(); cpgs as usize],
        }))
    }

    pub(super) fn retained_bytes(&self) -> usize {
        self.counts.capacity() * size_of::<CpgCount>() + CpgRank::bytes(self.rank.reference)
    }

    /// Adds the call of one molecule at one cytosine of a CpG.
    pub(super) fn add(
        &mut self,
        contig: u64,
        canonical: u64,
        orientation: GenomicOrientation,
        call: MolecularState,
    ) -> Result<u64, String> {
        let ordinal = self.rank.ordinal(contig, canonical)?;
        let [methylated, unmethylated] = &mut self.counts[ordinal as usize][orientation as usize];
        let count = match call {
            MolecularState::Methylated => methylated,
            MolecularState::Unmethylated => unmethylated,
            MolecularState::NoCall => {
                *methylated |= NO_CALL;
                return Ok(ordinal);
            }
        };
        if *count & !NO_CALL == !NO_CALL {
            return Err("too many molecules at one CpG".to_owned());
        }
        *count += 1;
        Ok(ordinal)
    }

    /// Passes on every cytosine with a call or a NoCall, in reference order.
    pub(super) fn finish(
        self,
        mut publish: impl FnMut(MethylationSiteKey, [u64; 2]) -> Result<(), String>,
    ) -> Result<(), String> {
        let reference = self.rank.reference;
        for (contig, &first) in reference.contigs().iter().zip(&self.rank.offsets) {
            let starts = (0..contig.base_length).step_by(RANK_BLOCK as usize);
            for (block, start) in (first..).zip(starts) {
                if block.is_multiple_of(1024) {
                    crate::runtime::cancel::check()?;
                }
                let ordinals = self.rank.block(block);
                let counts = &self.counts[ordinals.start as usize..ordinals.end as usize];
                if counts.iter().all(|count| *count == CpgCount::default()) {
                    continue;
                }
                let positions = start..(start + RANK_BLOCK).min(contig.base_length);
                // Check both ends of the rank interval as we enumerate it.
                // A plain zip would silently discard a missing or extra CpG.
                let mut positions = reference.cpg_positions(contig, positions);
                for strands in counts {
                    let position = positions
                        .next()
                        .ok_or_else(|| inconsistent(contig, start))?;
                    for (orientation, &[methylated, unmethylated]) in
                        [GenomicOrientation::Forward, GenomicOrientation::Reverse]
                            .into_iter()
                            .zip(strands)
                    {
                        if [methylated, unmethylated] == [0; 2] {
                            continue;
                        }
                        let key = MethylationSiteKey {
                            contig_id: contig.internal_id,
                            reference_coordinate: position + orientation as u64,
                            genomic_orientation: orientation,
                            context: CytosineContext::Cg,
                        };
                        publish(key, [methylated & !NO_CALL, unmethylated])?;
                    }
                }
                if positions.next().is_some() {
                    return Err(inconsistent(contig, start));
                }
            }
        }
        Ok(())
    }
}

/// The position of the C on the forward strand.
pub(super) fn canonical_cpg(position: u64, orientation: GenomicOrientation) -> u64 {
    position - u64::from(orientation == GenomicOrientation::Reverse)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn occupied_block_requires_exactly_the_reference_cpgs() {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("reference.fa");
        let root = dir.path().join("reference");
        let first = format!("CGCG{}", "A".repeat(RANK_BLOCK as usize - 4));
        std::fs::write(&fasta, format!(">chr\n{first}CGCG\n")).unwrap();
        crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let memory = Capacity::new(4096).unwrap();
        // The stale checkpoints are monotone and preserve the total.
        // An ordinary zip would hide either mismatch in the first block.
        for checkpoint in [1, 2, 3] {
            let mut counts = CpgCounts::new(&reference, None, &memory).unwrap().unwrap();
            Rc::get_mut(&mut counts.rank).unwrap().prefixes[1] = checkpoint;
            counts
                .add(
                    0,
                    0,
                    GenomicOrientation::Forward,
                    MolecularState::Methylated,
                )
                .unwrap();
            let result = counts.finish(|_, _| Ok(()));
            assert_eq!(result.is_ok(), checkpoint == 2);
        }
    }
}
