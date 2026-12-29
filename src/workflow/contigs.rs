use crate::fragment_record::FragmentRecord;
use crate::methylation::aggregation::ContigCalls;
use crate::reference::CanonicalReference;
use crate::report::{ContigReport, PerContigReport};
use crate::runtime::memory::{MemoryBudget, MemoryCredit};

/// Counts input fragments independently of BAM projection and molecule grouping.
pub(super) struct ContigTally<'a> {
    reference: &'a CanonicalReference,
    fragments: Vec<u64>,
    multi_contig_fragments: u64,
    _credit: MemoryCredit,
}

impl<'a> ContigTally<'a> {
    pub(super) fn new(
        reference: &'a CanonicalReference,
        memory: &MemoryBudget,
    ) -> Result<Self, String> {
        let len = reference.contigs().len();
        let credit = memory
            .reserve_now(len.saturating_mul(size_of::<u64>()))
            .map_err(|error| error.to_string())?;
        Ok(Self {
            reference,
            fragments: vec![0; len],
            multi_contig_fragments: 0,
            _credit: credit,
        })
    }

    /// Takes the result of `contig_of`.
    pub(super) fn add(&mut self, contig: Option<Option<u64>>) {
        match contig {
            Some(Some(contig)) => self.fragments[contig as usize] += 1,
            Some(None) => self.multi_contig_fragments += 1,
            None => {}
        }
    }

    /// Takes the calls if methylation was quantified.
    pub(super) fn finish(self, calls: Option<&ContigCalls>) -> PerContigReport {
        let contigs = self
            .reference
            .contigs()
            .iter()
            .enumerate()
            .map(|(id, contig)| ContigReport {
                name: contig.name.clone(),
                mapped_fragments: self.fragments[id],
                context_calls: calls.map(|contigs| contigs.calls[id]),
            })
            .collect();
        PerContigReport {
            contigs,
            multi_contig_fragments: self.multi_contig_fragments,
        }
    }
}

/// `None` without a placement, `Some(None)` with sources on several contigs.
pub(super) fn contig_of(
    record: &FragmentRecord<impl std::ops::Deref<Target = [u8]>>,
) -> Option<Option<u64>> {
    let mut contigs = record.sources.iter().map(|source| source.contig_id);
    let first = contigs.next()?;
    Some(contigs.all(|contig| contig == first).then_some(first))
}
