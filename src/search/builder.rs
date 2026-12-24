use super::format::{index_path, number, put, Geometry, Header, PackedDigits, AMBIGUOUS};
use super::{BuiltSearchComponent, Result, SearchError, SearchSpace};
use crate::reference::{sha256_label, CanonicalReference};
use sha2::{Digest, Sha256};
use std::fs::{self, OpenOptions};
use std::io::{self, Write};
use std::path::Path;

mod sort;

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
    sort::buckets(&directory, &mut postings, geometry, workers)?;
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
