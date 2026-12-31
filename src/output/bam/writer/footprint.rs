//! Track noodles-csi 0.65 growth without mirroring its per-bin maps.
//! With nondecreasing starts, a bin at a given level can never be revisited
//! after the next bin at that level. Gaps at other levels do not reset it.
use super::{
    AlignmentContext, BamIndexKind, BamOutputError, BinnedIndex, Chunk, LinearIndex,
    ReferenceSequence, VirtualPosition,
};

#[derive(Default, Debug, PartialEq, Eq)]
pub(super) struct Footprint {
    last: [Option<(usize, VirtualPosition)>; 7],
    contig: Option<usize>,
    windows: usize,
    linear_slots: usize,
    bins: usize,
    chunks: usize,
    rows: u64,
}

impl Footprint {
    pub(super) fn observe(
        &mut self,
        kind: BamIndexKind,
        (id, start, end, _): AlignmentContext,
        chunk: Chunk,
    ) -> Result<(), BamOutputError> {
        if start > end || self.contig.is_some_and(|prev| id < prev) {
            return Err(BamOutputError::Projection(
                "invalid BAM index order or interval".into(),
            ));
        }
        if self.contig != Some(id) {
            self.last.fill(None);
            self.windows = 0;
            self.contig = Some(id);
        }
        self.rows += 1;
        let (shift, depth) = kind.geometry();
        let first = usize::from(start) - 1;
        let last = usize::from(end) - 1;
        let windows = 1 + (last >> shift);
        if windows > self.windows {
            let slots = |n: usize| if n == 0 { 0 } else { (3 * n).max(4) };
            self.linear_slots = self
                .linear_slots
                .saturating_add(slots(windows) - slots(self.windows));
            self.windows = windows;
        }
        for level in 0..=depth {
            let bits = shift + 3 * level;
            let bin = first >> bits;
            if bin != last >> bits {
                continue;
            }
            let entry = &mut self.last[level as usize];
            if entry.is_none_or(|(prev, _)| prev != bin) {
                self.bins = self.bins.saturating_add(1);
            }
            if entry.is_none_or(|(prev, end)| prev != bin || chunk.start() > end) {
                self.chunks = self.chunks.saturating_add(1);
            }
            *entry = Some((bin, chunk.end()));
            return Ok(());
        }
        Err(BamOutputError::Projection(
            "BAM interval exceeds index geometry".into(),
        ))
    }

    #[cfg(test)]
    pub(super) fn chunks(&self) -> usize {
        self.chunks
    }

    /// Linear Vec growth includes old and new storage. Allow four slots per
    /// reference even for tiny outer Vecs, plus the CSI destination. For
    /// indexmap 2.14 on 64-bit targets a bin bucket occupies 40 bytes, an
    /// offset bucket 24, and a hash slot 8 plus control bytes. Allow four
    /// buckets per key in each of two bin maps and one offset map, hash
    /// arrays, the old table during growth and the optimize ID array.
    pub(super) fn bytes(&self, kind: BamIndexKind, contigs: usize, finalize: bool) -> usize {
        let csi = finalize && matches!(kind, BamIndexKind::Csi { .. });
        let outer = 4 * size_of::<ReferenceSequence<LinearIndex>>()
            + if csi {
                size_of::<ReferenceSequence<BinnedIndex>>()
            } else {
                0
            };
        let tables = contigs
            .saturating_mul(outer)
            .saturating_add(
                self.linear_slots
                    .saturating_mul(size_of::<VirtualPosition>()),
            )
            .saturating_add(self.bins.saturating_mul(if csi { 768 } else { 640 }));
        // Each nonempty Vec has at most max(4,2k) slots. On growth an
        // additional old allocation holds <= k. During optimize the parent
        // extension or the working bin's copy and merge target add <= 2K.
        // The completed linear and CSI clone each hold at most K slots.
        let slots = self.chunks.saturating_mul(if finalize { 6 } else { 5 });
        tables.saturating_add(slots.saturating_mul(size_of::<Chunk>()))
    }

    pub(super) fn check(
        &self,
        kind: BamIndexKind,
        contigs: usize,
        longest: u64,
        available: usize,
        read_bytes: usize,
    ) -> Result<(), BamOutputError> {
        let required = self
            .bytes(kind, contigs, true)
            .max(self.bytes(kind, contigs, false).saturating_add(read_bytes));
        if required > available {
            let low = self.chunks;
            let high = if matches!(kind, BamIndexKind::Csi { .. }) {
                low.saturating_mul(2)
            } else {
                low
            };
            return Err(BamOutputError::Configuration(format!(
                "BAM index for longest contig {longest} bases, {} positioned rows, final chunk capacity {low}..={high} slots needs {required} bytes, {} additional bytes required",self.rows,required-available
            )));
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::output::bam::index::{CSI_DEPTH, CSI_MIN_SHIFT};
    use noodles_core::Position;
    #[test]
    fn growth_and_finalization_are_checked_at_the_boundary() {
        for kind in [
            BamIndexKind::Bai,
            BamIndexKind::Csi {
                min_shift: CSI_MIN_SHIFT,
                depth: CSI_DEPTH,
            },
        ] {
            let mut live = Footprint::default();
            for contig in 0..2 {
                for w in 0..(1 << 15) {
                    let p = Position::new(1 + (w << 14)).unwrap();
                    live.observe(
                        kind,
                        (contig, p, p, true),
                        Chunk::new(1u64.into(), 2u64.into()),
                    )
                    .unwrap();
                    assert_eq!(
                        live.linear_slots,
                        contig * 3 * (1 << 15) + (3 * (w + 1)).max(4)
                    );
                }
            }
            assert_eq!((live.bins, live.chunks), (65536, 65536));
            let required = live.bytes(kind, 2, true);
            live.check(kind, 2, 1 << 29, required, 0).unwrap();
            assert!(live.check(kind, 2, 1 << 29, required - 1, 0).is_err());
            assert!(live.check(kind, usize::MAX, 1, required, 0).is_err());
        }
    }
}
