use crate::fragment_record::FragmentRecord;
use crate::methylation::aggregation::ContextBreakdown;
use crate::reference::CanonicalReference;
use crate::report::{ContigReport, PerContigReport};
use crate::runtime::memory::{MemoryBudget, MemoryCredit};

/// Counts input fragments independently of BAM projection and molecule grouping.
pub(super) struct ContigTally<'a> {
    reference: &'a CanonicalReference,
    fragments: Vec<u64>,
    multi_contig_fragments: u64,
    pub(super) context_calls: Option<Vec<ContextBreakdown>>,
    _credit: MemoryCredit,
}

impl<'a> ContigTally<'a> {
    pub(super) fn new(
        reference: &'a CanonicalReference,
        quantify: bool,
        memory: &MemoryBudget,
    ) -> Result<Self, String> {
        let len = reference.contigs().len();
        let bytes_per_contig =
            size_of::<u64>() + usize::from(quantify) * size_of::<ContextBreakdown>();
        let credit = memory
            .reserve_now(len.saturating_mul(bytes_per_contig))
            .map_err(|error| error.to_string())?;
        Ok(Self {
            reference,
            fragments: vec![0; len],
            multi_contig_fragments: 0,
            context_calls: quantify.then(|| vec![ContextBreakdown::default(); len]),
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

    pub(super) fn finish(self) -> PerContigReport {
        let contigs = self
            .reference
            .contigs()
            .iter()
            .enumerate()
            .map(|(id, contig)| ContigReport {
                name: contig.name.clone(),
                mapped_fragments: self.fragments[id],
                context_calls: self.context_calls.as_ref().map(|calls| calls[id]),
            })
            .collect();
        PerContigReport {
            contigs,
            multi_contig_fragments: self.multi_contig_fragments,
        }
    }
}

/// `None` without a placement, `Some(None)` with segments on several contigs.
pub(super) fn contig_of(record: &FragmentRecord) -> Option<Option<u64>> {
    let segments = &record.representative.as_ref()?.segments;
    Some(single_contig(
        segments.iter().map(|segment| segment.contig_id),
    ))
}

/// A validated representative has at least one segment.
fn single_contig(mut contigs: impl Iterator<Item = u64>) -> Option<u64> {
    let first = contigs.next().expect("mapped fragment has a segment");
    contigs.all(|contig| contig == first).then_some(first)
}

#[cfg(test)]
mod tests {
    use super::single_contig;

    #[test]
    fn assign_fragments_only_when_all_segments_are_on_one_contig() {
        assert_eq!(single_contig([3].into_iter()), Some(3));
        assert_eq!(single_contig([3, 3].into_iter()), Some(3));
        assert_eq!(single_contig([3, 4, 3].into_iter()), None);
    }
}
