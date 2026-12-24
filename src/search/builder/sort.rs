use super::{check_cancelled, number, Geometry, Result, BATCH};
use crate::search::format::posting;

pub(super) fn buckets(
    directory: &[u8],
    postings: &mut [u8],
    geometry: Geometry,
    groups: usize,
) -> Result<()> {
    check_cancelled()?;
    if postings.is_empty() {
        return Ok(());
    }
    let width = geometry.offset_width;
    let posting_width = geometry.posting_width();
    let first = geometry.offset(directory, 0);
    let keys = directory.len() / width - 1;
    if groups > 1 && keys > 1 {
        let middle = keys / 2;
        let split = geometry.offset(directory, middle) - first;
        let (left, right) = postings.split_at_mut(split * posting_width);
        let pivot = middle * width;
        let half = groups / 2;
        let (left, right) = rayon::join(
            || buckets(&directory[..pivot + width], left, geometry, half),
            || buckets(&directory[pivot..], right, geometry, groups - half),
        );
        left?;
        return right;
    }

    let mut start = 0;
    let mut next_check = 0;
    for block in directory[width..].chunks(BATCH * width) {
        check_cancelled()?;
        for offset in block.chunks_exact(width) {
            let end = (number(offset, width) as usize - first) * posting_width;
            if end >= next_check {
                check_cancelled()?;
                next_check = end.saturating_add(BATCH * posting_width);
            }
            if end - start > posting_width {
                let bucket = &mut postings[start..end];
                if posting_width == 8 {
                    sort_records(bucket.as_chunks_mut::<8>().0, 7, |record| {
                        u64::from_le_bytes(*record)
                    })?;
                } else {
                    sort_records(bucket.as_chunks_mut::<12>().0, 11, |record| {
                        posting(record, 8)
                    })?;
                }
            }
            start = end;
        }
    }
    Ok(())
}

// Positions and contexts are little-endian, with the context last. The most
// significant byte of this representation is therefore the primary sort digit.
// Subdivide unusually large buckets in place so even a single repetitive key
// can be interrupted. Ordinary buckets keep the standard comparison sort.
fn sort_records<const N: usize, K: Ord>(
    records: &mut [[u8; N]],
    digit: usize,
    key: impl Fn(&[u8; N]) -> K + Copy,
) -> Result<()> {
    if records.len() <= BATCH {
        records.sort_unstable_by_key(key);
        return Ok(());
    }
    let mut counts = [0; 256];
    for block in records.chunks(BATCH) {
        check_cancelled()?;
        for record in block {
            counts[usize::from(record[digit])] += 1;
        }
    }
    if !counts.contains(&records.len()) {
        let mut next = [0; 256];
        let mut end = 0;
        let mut moved = 0usize;
        for (start, count) in next.iter_mut().zip(counts) {
            *start = end;
            end += count;
        }
        let mut end = 0;
        for (bin, count) in counts.into_iter().enumerate() {
            end += count;
            while next[bin] < end {
                if moved.is_multiple_of(BATCH) {
                    check_cancelled()?;
                }
                let dest = usize::from(records[next[bin]][digit]);
                if dest != bin {
                    records.swap(next[bin], next[dest]);
                }
                next[dest] += 1;
                moved += 1;
            }
        }
    }

    if digit > 0 {
        let mut rest = records;
        for count in counts {
            let (group, tail) = rest.split_at_mut(count);
            if count > 1 {
                check_cancelled()?;
                sort_records(group, digit - 1, key)?;
            }
            rest = tail;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn large_posting_buckets_match_the_original_sort_order() {
        // Multiple digits are identical across the whole bucket, and the
        // two most frequent context groups themselves exceed the sort batch.
        let mut state = 1_u64;
        let mut compact = Vec::new();
        let mut wide = Vec::new();
        for i in 0..(3 * BATCH + 1) {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            let context = 0x1122_3300 | ((i % 2) as u64);
            compact.push(((context << 32) | (state >> 32)).to_le_bytes());
            let mut record = [0; 12];
            record[..8].copy_from_slice(&state.to_le_bytes());
            record[8..].copy_from_slice(&(context as u32).to_le_bytes());
            wide.push(record);
        }
        let mut expected = compact.clone();
        expected.sort_unstable_by_key(|r| u64::from_le_bytes(*r));
        sort_records(&mut compact, 7, |r| u64::from_le_bytes(*r)).unwrap();
        assert_eq!(compact, expected);

        let mut expected = wide.clone();
        expected.sort_unstable_by_key(|r| posting(r, 8));
        sort_records(&mut wide, 11, |r| posting(r, 8)).unwrap();
        assert_eq!(wide, expected);
    }
}
