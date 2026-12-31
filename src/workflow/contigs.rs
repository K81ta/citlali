use crate::fragment_record::FragmentRecord;
use crate::methylation::aggregation::ContigCalls;
use crate::reference::CanonicalReference;
use crate::report::{ContigReport, PerContigReport};

/// Counts input fragments independently of BAM projection and molecule grouping.
pub(super) struct ContigTally<'a> {
    reference: &'a CanonicalReference,
    fragments: Vec<u64>,
    multi_contig_fragments: u64,
}

impl<'a> ContigTally<'a> {
    /// Report rows coexist with both the input tallies and the optional
    /// call table. Even a DNA row stores the inline Option discriminant
    /// and space for the entire context breakdown.
    pub(super) fn report_bytes(reference: &CanonicalReference) -> Result<usize, String> {
        reference.contigs().iter().try_fold(0usize, |sum, contig| {
            sum.checked_add(size_of::<ContigReport>())
                .and_then(|bytes| bytes.checked_add(contig.name.len()))
                .ok_or_else(|| "contig report size overflow".into())
        })
    }

    pub(super) fn new(reference: &'a CanonicalReference) -> Self {
        let len = reference.contigs().len();
        Self {
            reference,
            fragments: vec![0; len],
            multi_contig_fragments: 0,
        }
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::methylation::aggregation::ContextBreakdown;
    use crate::runtime::memory::Capacity;
    use crate::workflow::{OutputKind, OutputPlan, Outputs};

    #[test]
    fn final_report_holds_names_and_inline_rows_even_without_calls() {
        let tmp = tempfile::tempdir().unwrap();
        let fasta = tmp.path().join("ref.fa");
        let root = tmp.path().join("ref");
        std::fs::write(&fasta, ">alpha\nACGT\n>beta\nACGT\n").unwrap();
        crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let report = ContigTally::new(&reference).finish(None);
        let rows = report.contigs.capacity() * size_of::<ContigReport>()
            + report
                .contigs
                .iter()
                .map(|c| c.name.capacity())
                .sum::<usize>();
        assert_eq!(ContigTally::report_bytes(&reference).unwrap(), rows);
        let unit = 64;
        for (kinds, parts, extra) in [
            (Outputs::default(), 3, 0),
            (
                [OutputKind::Coverage].into_iter().collect(),
                6,
                2 * size_of::<ContextBreakdown>() + unit / 4,
            ),
        ] {
            let required = rows + unit + unit / 4 + extra;
            let plan = |limit| {
                OutputPlan::new(
                    Capacity::new(parts * unit).unwrap(),
                    &reference,
                    limit,
                    kinds,
                    false,
                    false,
                )
            };
            assert!(plan(required).is_ok());
            assert!(plan(required - 1).err().unwrap().contains("contig report"));
        }
    }
}
