use super::format::{index_path, number, posting, put, Geometry, Header, PackedDigits, AMBIGUOUS};
use super::{BuiltSearchComponent, Result, SearchError, SearchSpace};
use crate::reference::{sha256_label, CanonicalReference};
use sha2::{Digest, Sha256};
use std::fs::{self, OpenOptions};
use std::io::{self, Write};
use std::path::Path;

const IO_CHUNK: usize = 1024 * 1024;
const BATCH: usize = 64 * 1024;

fn check_cancelled() -> Result<()> {
    crate::runtime::cancel::check().map_err(|e| io::Error::other(e).into())
}

pub(crate) fn build_component(
    root: &Path,
    reference: &CanonicalReference,
    reference_digest: [u8; 32],
    space: SearchSpace,
    base_count: u64,
    workers: usize,
) -> Result<BuiltSearchComponent> {
    let geometry = Geometry::new(space, base_count);
    let digits = PackedDigits::new(reference.packed_bases(), space);
    let mut directory = zeroed(geometry.directory_bytes())?;
    let width = geometry.offset_width;
    scan(reference, space, geometry, &digits, |key, _, _, _| {
        let cell = &mut directory[(key as usize + 1) * width..];
        let count = number(cell, width);
        put(cell, width, count + 1);
    })?;
    let mut posting_count = 0;
    for block in directory.chunks_mut(BATCH * width) {
        check_cancelled()?;
        for cell in block.chunks_exact_mut(width) {
            posting_count += number(cell, width);
            put(cell, width, posting_count);
        }
    }
    let size = geometry.file_size(posting_count).ok_or_else(|| {
        SearchError::Resource("search index exceeds platform address space".into())
    })?;
    let header = Header::encode(space, reference_digest, base_count, posting_count, geometry);
    let mut postings = zeroed(size - geometry.directory_end())?;
    let coordinate_width = geometry.coordinate_width;
    let posting_width = geometry.posting_width();
    scan(
        reference,
        space,
        geometry,
        &digits,
        |key, position, begin, end| {
            let cell = &mut directory[(key as usize + 1) * width..];
            let offset = number(cell, width) - 1;
            put(cell, width, offset);
            let record = &mut postings[offset as usize * posting_width..];
            put(record, coordinate_width, position);
            let context = digits.context(position, position + geometry.key_len as u64, begin, end);
            put(&mut record[coordinate_width..], 4, u64::from(context));
        },
    )?;

    // Decrementing each bucket end turns it into that bucket's start.
    directory.copy_within(width.., 0);
    let last = directory.len() - width;
    put(&mut directory[last..], width, posting_count);
    sort_buckets(&directory, &mut postings, geometry, workers)?;
    let path = index_path(root, space);
    fs::create_dir_all(path.parent().unwrap())?;
    let mut file = OpenOptions::new().write(true).create_new(true).open(path)?;
    let mut digest = Sha256::new();
    for part in [header.as_slice(), &directory, &postings] {
        for bytes in part.chunks(IO_CHUNK) {
            check_cancelled()?;
            file.write_all(bytes)?;
            digest.update(bytes);
        }
    }
    check_cancelled()?;
    file.sync_all()?;
    Ok(BuiltSearchComponent {
        bytes: size as u64,
        sha256: sha256_label(&digest.finalize().into()),
    })
}

fn zeroed(size: usize) -> Result<Vec<u8>> {
    let mut bytes = Vec::new();
    bytes.try_reserve_exact(size).map_err(|error| {
        SearchError::Resource(format!(
            "could not allocate {size} bytes for the search index: {error}"
        ))
    })?;
    while bytes.len() < size {
        check_cancelled()?;
        bytes.resize(size.min(bytes.len().saturating_add(IO_CHUNK)), 0);
    }
    Ok(bytes)
}

fn scan(
    reference: &CanonicalReference,
    space: SearchSpace,
    geometry: Geometry,
    digits: &PackedDigits<'_>,
    mut visit: impl FnMut(u32, u64, u64, u64),
) -> Result<()> {
    let radix = space.radix();
    let high_power = geometry.key_count / radix;
    let high_shift = 2 * (geometry.key_len - 1);
    let digit_mask = (1 << (2 * geometry.key_len)) - 1;
    let key_len = geometry.key_len as u64;
    let stride = geometry.stride as u64;
    for contig in reference.contigs() {
        check_cancelled()?;
        if contig.base_length < key_len {
            continue;
        }
        let begin = contig.base_offset;
        let end = begin + contig.base_length;
        let mut key = 0;
        let mut window = 0_u32;
        let mut run = 0;
        let mut next_sample_end = begin + key_len - 1;
        // Keep the rolling window and sampling phase across block boundaries.
        for block in (begin..end).step_by(BATCH) {
            check_cancelled()?;
            for position in block..end.min(block.saturating_add(BATCH as u64)) {
                let sample = position == next_sample_end;
                if sample {
                    next_sample_end += stride;
                }
                let digit = digits.at(position);
                if digit == AMBIGUOUS {
                    key = 0;
                    run = 0;
                    window = 0;
                    continue;
                }
                if run == key_len {
                    let oldest = window >> high_shift;
                    key -= oldest * high_power;
                } else {
                    run += 1;
                }
                key = key * radix + u32::from(digit);
                window = ((window << 2) | u32::from(digit)) & digit_mask;
                if sample && run == key_len {
                    visit(key, position + 1 - key_len, begin, end);
                }
            }
        }
    }
    Ok(())
}

fn sort_buckets(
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
            || sort_buckets(&directory[..pivot + width], left, geometry, half),
            || sort_buckets(&directory[pivot..], right, geometry, groups - half),
        );
        left?;
        return right;
    }

    let mut start = 0;
    let mut checked_at = 0;
    for block in directory[width..].chunks(BATCH * width) {
        check_cancelled()?;
        for offset in block.chunks_exact(width) {
            let end = (number(offset, width) as usize - first) * posting_width;
            if end - checked_at >= BATCH * posting_width {
                check_cancelled()?;
                // If this bucket is large, poll again as soon as its sort returns.
                checked_at = start;
            }
            if end - start > posting_width {
                let bucket = &mut postings[start..end];
                if posting_width == 8 {
                    // The compact little-endian integer orders by context, then position.
                    bucket
                        .as_chunks_mut::<8>()
                        .0
                        .sort_unstable_by_key(|r| u64::from_le_bytes(*r));
                } else {
                    bucket
                        .as_chunks_mut::<12>()
                        .0
                        .sort_unstable_by_key(|r| posting(r, 8));
                }
            }
            start = end;
        }
    }
    check_cancelled()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sort_preserves_key_buckets_and_orders_by_context_then_coordinate() {
        for base_count in [1_000, u64::from(u32::MAX) + 2] {
            let geometry = Geometry::new(SearchSpace::Dna, base_count);
            let width = geometry.offset_width;
            let coordinate_width = geometry.coordinate_width;
            let record_width = geometry.posting_width();
            let mut directory = vec![0; 4 * width];
            let mut bytes = Vec::new();
            let mut expected = Vec::new();
            for (bin, count) in [71, 0, 59].into_iter().enumerate() {
                let mut bucket = Vec::new();
                for i in (0..count).rev() {
                    let coordinate = if coordinate_width == 8 && i % 3 == 0 {
                        u64::from(u32::MAX) + 1
                    } else {
                        i as u64
                    };
                    let context = ((i + bin) % 4) as u32;
                    let mut record = [0; 12];
                    put(&mut record, coordinate_width, coordinate);
                    put(&mut record[coordinate_width..], 4, u64::from(context));
                    bytes.extend_from_slice(&record[..record_width]);
                    bucket.push((context, coordinate));
                }
                bucket.sort_unstable();
                expected.extend(bucket);
                put(
                    &mut directory[(bin + 1) * width..],
                    width,
                    expected.len() as u64,
                );
            }
            sort_buckets(&directory, &mut bytes, geometry, 2).unwrap();
            let actual: Vec<_> = bytes
                .chunks_exact(record_width)
                .map(|record| posting(record, coordinate_width))
                .collect();
            assert_eq!(actual, expected);
        }
    }
}
