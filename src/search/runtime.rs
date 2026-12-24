use super::format::{index_path, invalid, number, posting, Geometry};
use super::{Result, SearchSpace};
use crate::reference::{component_id, CanonicalReference, ComponentRole};
use crate::runtime::prefetch::prefetch;
use memmap2::{Mmap, MmapOptions};
use std::fs::File;
use std::path::Path;

pub struct SearchIndex {
    mapped: Mmap,
    space: SearchSpace,
    geometry: Geometry,
    reference_digest: [u8; 32],
}

impl SearchIndex {
    pub fn open(root: &Path, space: SearchSpace, reference: &CanonicalReference) -> Result<Self> {
        let path = index_path(root, space);
        let file_error = |e| super::index_file_error(space, &path, e);
        let file = File::open(&path).map_err(file_error)?;
        let geometry = Geometry::new(space, reference.base_count());
        // Completed reference artifacts are immutable for the lifetime of the mapping.
        let mapped = unsafe { MmapOptions::new().map(&file) }.map_err(file_error)?;
        if mapped.len() < geometry.directory_bytes() + 32 {
            return Err(invalid("truncated search index"));
        }
        let (payload, footer) = mapped.split_at(mapped.len() - 32);
        let reference_digest = reference.reference_digest();
        if footer != component_id(reference_digest, ComponentRole::Search(space)) {
            return Err(invalid(
                "search index reference identity or search space mismatch",
            ));
        }
        let (directory, postings) = payload.split_at(geometry.directory_bytes());
        let width = geometry.posting_width();
        let count = (postings.len() / width) as u64;
        if !postings.len().is_multiple_of(width) || count > geometry.posting_bound {
            return Err(invalid("search index posting size mismatch"));
        }
        validate_directory(directory, geometry.offset_width, count)?;
        Ok(Self {
            mapped,
            space,
            geometry,
            reference_digest,
        })
    }

    pub(crate) fn reference_digest(&self) -> &[u8] {
        &self.reference_digest
    }

    pub(crate) fn space(&self) -> SearchSpace {
        self.space
    }

    pub(crate) fn key_len(&self) -> usize {
        self.geometry.key_len
    }

    pub(crate) fn stride(&self) -> usize {
        self.geometry.stride
    }

    /// Announce a later `bucket` call with this key.
    #[inline]
    pub(crate) fn prefetch(&self, key: u32) {
        let geometry = self.geometry;
        prefetch(
            &self.mapped[..geometry.directory_bytes()],
            key as usize * geometry.offset_width,
        );
    }

    #[inline]
    pub(crate) fn bucket(&self, key: u32) -> PostingList<'_> {
        let geometry = self.geometry;
        let directory = &self.mapped[..geometry.directory_bytes()];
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
        let postings = &self.mapped[geometry.directory_bytes()..];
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

fn validate_directory(directory: &[u8], width: usize, count: u64) -> Result<()> {
    let mut previous = 0;
    for cell in directory.chunks_exact(width) {
        let offset = number(cell, width);
        if offset < previous || offset > count {
            return Err(invalid(
                "search index bucket offsets are out of order or range",
            ));
        }
        previous = offset;
    }
    if number(directory, width) != 0 || previous != count {
        return Err(invalid(
            "search index directory endpoints do not delimit postings",
        ));
    }
    Ok(())
}
