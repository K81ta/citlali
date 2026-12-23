//! Words from disjoint windows of a query, each with all of its occurrences.
//! A window holds one word for every sampling offset, so a locus without an
//! error in a window is found there.
use super::{CandidateWindow, CanonicalReference, MapperError, SearchIndex, SearchRoute};
use crate::mapper::emission_table_v1::EMISSION_SCORE_TABLE;
use crate::search::batch::ContigCursor;

/// Bases after a word that have to match as well.
const FLANK: usize = 6;
/// Words with more occurrences tell little about the origin.
pub(super) const MAX_OCCURRENCES: usize = 64;

/// A window of this many bases holds one extended word per sampling offset.
pub(super) fn width(k: usize, stride: usize) -> usize {
    k + FLANK + stride - 1
}

/// Score that an error at a base of this quality costs, at most that of a
/// substitution.
fn error_cost(quality: u8) -> i64 {
    let [matching, other, ..] = EMISSION_SCORE_TABLE[usize::from(quality.clamp(2, 60))][1];
    (matching - other).clamp(0, 5 << 32)
}

/// First bases of disjoint windows, the last one first. An error in each of
/// them costs as much as possible.
pub(super) fn place(quality: &[u8], width: usize) -> Vec<usize> {
    let costs: Vec<_> = quality.iter().map(|&q| error_cost(q)).collect();
    let mut best = vec![0_i64; quality.len() + 1];
    for end in 1..=quality.len() {
        best[end] = best[end - 1];
        if let Some(first) = end.checked_sub(width) {
            let least = costs[first..end].iter().min().expect("a wide window");
            // A window in which an error costs nothing still finds loci.
            best[end] = best[end].max(best[first] + least + (1 << 32) / 100);
        }
    }
    let mut starts = Vec::with_capacity(quality.len() / width);
    let mut end = quality.len();
    while end >= width {
        if best[end] == best[end - 1] {
            end -= 1;
        } else {
            end -= width;
            starts.push(end);
        }
    }
    starts
}

pub(super) fn collect(
    reference: &CanonicalReference,
    index: &SearchIndex,
    id: usize,
    query: &SearchRoute,
    seeds: &mut Vec<CandidateWindow>,
) -> Result<(), MapperError> {
    let (k, stride) = (index.key_len(), index.stride());
    let starts: Vec<_> = place(&query.quality, width(k, stride))
        .into_iter()
        .flat_map(|first| first..first + stride)
        .collect();
    let mut cursor = ContigCursor::new(reference);
    index
        .rare_words(
            reference,
            &query.bases,
            &starts,
            FLANK,
            MAX_OCCURRENCES,
            |start, hit| {
                let (contig_id, position) = cursor.locate(hit.global, k)?;
                seeds.push(CandidateWindow {
                    query: id,
                    contig_id,
                    query_start: start - usize::from(hit.left),
                    query_end: start + k + usize::from(hit.right),
                    support_reference_start: position - u64::from(hit.left),
                    support_reference_end: position + k as u64 + u64::from(hit.right),
                    subsampled: false,
                    max_word_conflicts: 0,
                });
                Ok(())
            },
        )
        .map_err(MapperError::Search)
}
