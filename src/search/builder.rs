use super::format::{index_path, number, posting, put, Geometry, PackedDigits, AMBIGUOUS};
use super::{Result, SearchError, SearchSpace};
use crate::reference::CanonicalReference;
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
    space: SearchSpace,
    workers: usize,
) -> Result<()> {
    let geometry = Geometry::new(space, reference.base_count());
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
    let size = geometry.payload_size(posting_count).ok_or_else(|| {
        SearchError::Resource("search index exceeds platform address space".into())
    })?;
    let mut postings = zeroed(size - geometry.directory_bytes())?;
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
            let after = position + geometry.key_len as u64;
            let context = if space == SearchSpace::Dna {
                digits.context(position, after, begin, end)
            } else {
                digits.methylation_context(position, after, begin, end)
            };
            put(
                &mut record[coordinate_width..],
                geometry.context_width,
                u64::from(context),
            );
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
    for part in [&directory[..], &postings] {
        for bytes in part.chunks(IO_CHUNK) {
            check_cancelled()?;
            file.write_all(bytes)?;
        }
    }
    check_cancelled()?;
    file.sync_all()?;
    Ok(())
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
    let digit_mask = u32::MAX >> (32 - 2 * geometry.key_len);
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

#[cfg(test)]
pub(super) fn converted_records(
    reference: &CanonicalReference,
    space: SearchSpace,
    geometry: Geometry,
) -> std::collections::BTreeMap<u32, Vec<[u8; 7]>> {
    let digits = PackedDigits::new(reference.packed_bases(), space);
    let mut buckets = std::collections::BTreeMap::<_, Vec<_>>::new();
    scan(
        reference,
        space,
        geometry,
        &digits,
        |key, pos, begin, end| {
            let context =
                digits.methylation_context(pos, pos + geometry.key_len as u64, begin, end);
            let mut record = [0; 7];
            put(&mut record, 4, pos);
            put(&mut record[4..], 3, u64::from(context));
            buckets.entry(key).or_default().push(record);
        },
    )
    .unwrap();
    for bucket in buckets.values_mut() {
        bucket.sort_unstable_by_key(|r| posting(r, 4));
    }
    buckets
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
                match posting_width {
                    7 => bucket
                        .as_chunks_mut::<7>()
                        .0
                        .sort_unstable_by_key(|r| posting(r, 4)),
                    // The compact DNA integer orders by context, then position.
                    8 => bucket
                        .as_chunks_mut::<8>()
                        .0
                        .sort_unstable_by_key(|r| u64::from_le_bytes(*r)),
                    11 => bucket
                        .as_chunks_mut::<11>()
                        .0
                        .sort_unstable_by_key(|r| posting(r, 8)),
                    12 => bucket
                        .as_chunks_mut::<12>()
                        .0
                        .sort_unstable_by_key(|r| posting(r, 8)),
                    _ => unreachable!(),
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
    fn full_width_rolling_window_retains_sample_phase() {
        let temp = tempfile::tempdir().unwrap();
        let path = temp.path().join("r.fa");
        let artifact = temp.path().join("ref");
        let sequence = "GGTCTATGCCCTTATGCATGCTACCGTTACC";
        fs::write(&path, format!(">r\n{sequence}\n")).unwrap();
        crate::reference::prepare_reference(&path, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        for space in [SearchSpace::C2t, SearchSpace::G2a] {
            let digits = PackedDigits::new(reference.packed_bases(), space);
            let geometry = Geometry::new(space, 3_u64.pow(17));
            let mut actual = Vec::new();
            scan(&reference, space, geometry, &digits, |key, pos, _, _| {
                actual.push((key, pos))
            })
            .unwrap();
            let expected: Vec<_> = sequence
                .as_bytes()
                .windows(16)
                .enumerate()
                .step_by(5)
                .map(|(pos, word)| {
                    (
                        word.iter().fold(0, |key, &base| {
                            key * 3 + u32::from(space.digit(base).unwrap())
                        }),
                        pos as u64,
                    )
                })
                .collect();
            assert_eq!(actual, expected);
        }
    }

    #[test]
    fn sort_preserves_key_buckets_and_orders_by_context_then_coordinate() {
        for space in SearchSpace::ALL {
            for base_count in [1_000, u64::from(u32::MAX) + 2] {
                let geometry = Geometry::new(space, base_count);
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
                        let context = if space == SearchSpace::Dna {
                            ((i + bin) % 4) as u32
                        } else {
                            // Empty and short prefixes sort after their extensions.
                            ((((i + bin) % 9) << 12) | (i % 3)) as u32
                        };
                        let mut record = [0; 12];
                        put(&mut record, coordinate_width, coordinate);
                        put(
                            &mut record[coordinate_width..],
                            geometry.context_width,
                            u64::from(context),
                        );
                        let context = super::super::format::decode_context(
                            &record[coordinate_width..record_width],
                        );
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
}
