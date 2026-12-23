use super::format::{directory, index_path, invalid, number, posting, Header};
use super::{Result, SearchSpace};
use crate::reference::parse_sha256_label;
use crate::runtime::prefetch::prefetch;
use memmap2::{Mmap, MmapOptions};
use std::fs::File;
use std::path::Path;

pub struct SearchIndex {
    mapped: Mmap,
    space: SearchSpace,
    header: Header,
}

impl SearchIndex {
    pub fn open(root: &Path, space: SearchSpace, expected_reference_id: &str) -> Result<Self> {
        let expected_digest = parse_sha256_label(expected_reference_id)
            .map_err(|error| invalid(error.to_string()))?;
        let file = File::open(index_path(root, space))?;
        // Completed reference artifacts are immutable for the lifetime of the mapping.
        let mapped = unsafe { MmapOptions::new().map(&file)? };
        let header = Header::read(&mapped, space, expected_digest)?;
        validate_directory(directory(&mapped, header.geometry), &header)?;
        Ok(Self {
            mapped,
            space,
            header,
        })
    }

    pub(crate) fn reference_digest(&self) -> &[u8] {
        &self.mapped[24..56]
    }

    pub(crate) fn space(&self) -> SearchSpace {
        self.space
    }

    pub(crate) fn key_len(&self) -> usize {
        self.header.geometry.key_len
    }

    pub(crate) fn stride(&self) -> usize {
        self.header.geometry.stride
    }

    /// Announce a later `bucket` call with this key.
    #[inline]
    pub(crate) fn prefetch(&self, key: u32) {
        let geometry = self.header.geometry;
        prefetch(
            directory(&self.mapped, geometry),
            key as usize * geometry.offset_width,
        );
    }

    #[inline]
    pub(crate) fn bucket(&self, key: u32) -> PostingList<'_> {
        let geometry = self.header.geometry;
        let directory = directory(&self.mapped, geometry);
        let key = key as usize;
        let (start, end) = if geometry.offset_width == 4 {
            let offsets = number(&directory[key * 4..], 8);
            (offsets as u32 as usize, (offsets >> 32) as usize)
        } else {
            (
                geometry.offset(directory, key),
                geometry.offset(directory, key + 1),
            )
        };
        let width = geometry.posting_width();
        let postings = &self.mapped[geometry.directory_end()..];
        PostingList {
            bytes: &postings[start * width..end * width],
            coordinate_width: geometry.coordinate_width,
            len: end - start,
        }
    }
}

#[derive(Clone, Copy)]
pub(crate) struct PostingList<'a> {
    bytes: &'a [u8],
    coordinate_width: usize,
    len: usize,
}

impl PostingList<'_> {
    pub(crate) fn len(self) -> usize {
        self.len
    }

    /// Announce a later scan, or a search if there are more than `limit`.
    #[inline]
    pub(crate) fn prefetch(self, limit: usize) {
        if self.len > limit {
            for probe in 1..8 {
                self.prefetch_at(self.len / 8 * probe);
            }
        } else {
            // The processor recognizes the rest of a longer scan by itself.
            for line in 0..4 {
                prefetch(self.bytes, line * 64);
            }
        }
    }

    #[inline]
    pub(crate) fn prefetch_at(self, index: usize) {
        prefetch(self.bytes, index * (self.coordinate_width + 4));
    }

    pub(crate) fn context(self, index: usize) -> u32 {
        let offset = index * (self.coordinate_width + 4) + self.coordinate_width;
        number(&self.bytes[offset..], 4) as u32
    }

    /// Visit consecutive postings.
    #[inline]
    pub(crate) fn scan(self, range: std::ops::Range<usize>, mut visit: impl FnMut(u32, u64)) {
        if self.coordinate_width == 4 {
            for record in &self.bytes.as_chunks::<8>().0[range] {
                let (context, position) = posting(record, 4);
                visit(context, position);
            }
        } else {
            for index in range {
                let (context, position) = self.get(index);
                visit(context, position);
            }
        }
    }

    #[inline]
    pub(crate) fn get(self, index: usize) -> (u32, u64) {
        posting(
            &self.bytes[index * (self.coordinate_width + 4)..],
            self.coordinate_width,
        )
    }
}

fn validate_directory(directory: &[u8], header: &Header) -> Result<()> {
    let width = header.geometry.offset_width;
    let mut previous = 0;
    for cell in directory.chunks_exact(width) {
        let offset = number(cell, width);
        if offset < previous || offset > header.posting_count as u64 {
            return Err(invalid(
                "search index bucket offsets are out of order or range",
            ));
        }
        previous = offset;
    }
    if number(directory, width) != 0 || previous != header.posting_count as u64 {
        return Err(invalid(
            "search index directory endpoints do not delimit postings",
        ));
    }
    Ok(())
}
