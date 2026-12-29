use crate::reference::{CanonicalReference, ContigRecord};

/// Resolve reference coordinates, starting from the contig found last.
pub(crate) struct ContigCursor<'a> {
    contigs: &'a [ContigRecord],
    last: usize,
}

impl<'a> ContigCursor<'a> {
    pub(crate) fn new(reference: &'a CanonicalReference) -> Self {
        Self {
            contigs: reference.contigs(),
            last: 0,
        }
    }

    /// The contig of a word of `k` bases and its position there.
    pub(crate) fn locate(&mut self, global: u64, k: u64) -> Option<(u64, u64)> {
        let previous = &self.contigs[self.last];
        if !(previous.base_offset..previous.base_offset + previous.base_length).contains(&global) {
            self.last = self.contigs.partition_point(|c| c.base_offset <= global) - 1;
        }
        let contig = &self.contigs[self.last];
        let position = global - contig.base_offset;
        position
            .checked_add(k)
            .filter(|&end| end <= contig.base_length)?;
        Some((self.last as u64, position))
    }
}
