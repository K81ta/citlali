use crate::reference::{CanonicalReference, ContigRecord};

/// Resolve reference coordinates, starting from the contig found last.
pub(crate) struct ContigCursor<'a> {
    contigs: &'a [ContigRecord],
    last: &'a ContigRecord,
}

impl<'a> ContigCursor<'a> {
    pub(crate) fn new(reference: &'a CanonicalReference) -> Self {
        Self {
            contigs: reference.contigs(),
            last: &reference.contigs()[0],
        }
    }

    /// The contig of a word of `k` bases and its position there.
    pub(crate) fn locate(&mut self, global: u64, k: u64) -> Option<(u64, u64)> {
        let mut contig = self.last;
        if !(contig.base_offset..contig.base_offset + contig.base_length).contains(&global) {
            // Both FASTA and manifest loading assign IDs in order, starting
            // with a nonempty contig at offset zero.
            let next = self.contigs.partition_point(|c| c.base_offset <= global);
            contig = &self.contigs[next - 1];
            self.last = contig;
        }
        let position = global - contig.base_offset;
        position
            .checked_add(k)
            .filter(|&end| end <= contig.base_length)?;
        Some((contig.internal_id, position))
    }
}
