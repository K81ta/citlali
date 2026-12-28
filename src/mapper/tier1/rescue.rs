//! Verify saved windows only after ungapped search fails. A split segment
//! can fit a contig even when its projected full arm would cross a boundary.
use super::*;
use crate::reference::packed_base_at;
use std::ops::Range;

type Route<'a> = (GenomicOrientation, ComparisonPolicy, &'a SearchIndex);

pub(super) fn ends(
    evidence: FragmentEvidenceView<'_, '_>,
    query: &Query,
    reference: &CanonicalReference,
    routes: &[Option<Route<'_>>],
    streams: &[Stream],
    mut limited: bool,
) -> Result<Probe, MapperError> {
    let n = if query.union.is_some() { 1 } else { 2 };
    let length: usize = ReadRole::ALL
        .iter()
        .map(|&r| evidence.template_offsets(r).len())
        .sum();
    let mut best: [Option<SeedAnchor>; 4] = std::array::from_fn(|_| None);
    let mut primary = [false; 4];
    let mut cursor = ContigCursor::new(reference);
    for (&(orientation, comparison, index), group) in
        routes.iter().flatten().zip(streams.chunks_exact(n))
    {
        let reverse = orientation == GenomicOrientation::Reverse;
        for (i, stream) in group.iter().enumerate() {
            let arm = if reverse { n - 1 - i } else { i };
            let block = query.blocks[arm];
            let (role, offset) = match &query.union {
                Some(span) => (None, span.start),
                None => (
                    Some(block.role),
                    if arm == 0 {
                        block.start
                    } else {
                        length - block.end
                    },
                ),
            };
            limited |= stream.limited;
            for &(global, start, j) in stream
                .ends
                .iter()
                .zip(stream.end_count)
                .flat_map(|(ends, n)| &ends[..n])
            {
                let start = usize::from(start);
                let j = usize::from(j);
                let k = index.key_len();
                let word = start + j;
                let side = usize::from((2 * start + CORE > stream.len) ^ reverse);
                let side = 2 * arm + side;
                let (contig, local) = cursor.locate(global, k).map_err(MapperError::Search)?;
                let Some(local) = local.checked_sub(j as u64) else {
                    continue;
                };
                let end = reference.contigs()[contig as usize].base_length;
                let Some(span) = stream.support(
                    reference.packed_bases(),
                    start,
                    global - j as u64,
                    local,
                    end,
                    word..word + k,
                ) else {
                    continue;
                };
                let physical = if reverse {
                    offset + stream.len - span.end..offset + stream.len - span.start
                } else {
                    offset + span.start..offset + span.end
                };
                let support_reference_start = local - (start - span.start) as u64;
                let candidate = SeedAnchor {
                    physical,
                    raw_role: role,
                    mate: arm as u8,
                    orientation,
                    comparison,
                    contig_id: contig,
                    support_reference_start,
                    support_reference_end: support_reference_start + span.len() as u64,
                    sampling: Sampling::NONE,
                };
                if let Some(old) = best
                    .iter_mut()
                    .flatten()
                    .find(|a| a.diagonal() == candidate.diagonal())
                {
                    if old.physical.len() < candidate.physical.len() {
                        *old = candidate;
                    }
                    continue;
                }
                // Reserve each end's own slot for its strongest support.
                // Other copies compete for spare slots, including both
                // unused slots when the query is a merged overlap.
                let other = if !primary[side]
                    || best[side]
                        .as_ref()
                        .is_none_or(|a| a.physical.len() < candidate.physical.len())
                {
                    primary[side] = true;
                    let Some(old) = best[side].replace(candidate) else {
                        continue;
                    };
                    old
                } else {
                    candidate
                };
                if let Some(free) = best.iter_mut().rev().find(|a| a.is_none()) {
                    *free = Some(other);
                } else {
                    limited = true;
                }
            }
        }
    }
    let anchors = Verified(best.map(|a| a.map(|a| (a, ClipShifts::default()))));
    Ok(if limited {
        Probe::Limited(anchors)
    } else if anchors.len() == 0 {
        Probe::Fallback
    } else {
        Probe::Refine(anchors)
    })
}

impl Stream {
    // Check the original chemistry, since the three-letter lookup also
    // collapses substitutions forbidden in the reverse conversion direction.
    pub(super) fn support(
        &self,
        reference: &[u8],
        start: usize,
        global: u64,
        local: u64,
        end: u64,
        word: Range<usize>,
    ) -> Option<Range<usize>> {
        if end - local < CORE as u64 {
            return None;
        }
        let base = |q: usize| {
            let r = packed_base_at(reference, global + q as u64 - start as u64);
            let mask = (self.accepted[q / 16] >> (60 - 4 * (q % 16))) as u8;
            r.is_power_of_two().then_some(mask & r != 0)
        };
        let mut mismatch = false;
        for q in start..start + CORE {
            if !base(q)? {
                if mismatch || word.contains(&q) {
                    return None;
                }
                mismatch = true;
            }
        }
        let mut span = start..start + CORE;
        while span.start > 0
            && ((start - span.start) as u64) < local
            && base(span.start - 1) == Some(true)
        {
            span.start -= 1;
        }
        while span.end < self.len
            && ((span.end - start) as u64) < end - local
            && base(span.end) == Some(true)
        {
            span.end += 1;
        }
        // A single substitution outside the indexed word requires both
        // flanks. An exact core never depends on any additional bases.
        (!mismatch || (start - span.start >= 3 && span.end - start >= CORE + 3)).then_some(span)
    }
}
