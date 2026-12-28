use super::format::{index_path, invalid, number, posting, Geometry};
use super::meth::{MethIndex, MethScratch, MethWordMatches};
use super::{Result, SearchSpace};
use crate::reference::CanonicalReference;
use crate::runtime::prefetch::prefetch;
use memmap2::{Mmap, MmapOptions};
use std::fs::File;
use std::path::Path;

pub struct SearchIndex {
    inner: IndexKind,
}

enum IndexKind {
    Dna(DnaIndex),
    Meth(MethIndex),
}

struct DnaIndex {
    mapped: Mmap,
    space: SearchSpace,
    geometry: Geometry,
}

impl SearchIndex {
    pub fn open(root: &Path, space: SearchSpace, reference: &CanonicalReference) -> Result<Self> {
        let inner = if matches!(space, SearchSpace::C2t | SearchSpace::G2a) {
            IndexKind::Meth(MethIndex::open(root, space, reference)?)
        } else {
            let path = index_path(root, space);
            let file_error = |e| super::index_file_error(space, &path, e);
            let file = File::open(&path).map_err(file_error)?;
            let geometry = Geometry::new(space, reference.base_count());
            // Completed reference artifacts are immutable for the lifetime of the mapping.
            let mapped = unsafe { MmapOptions::new().map(&file) }.map_err(file_error)?;
            if mapped.len() < geometry.directory_bytes() {
                return Err(invalid("truncated search index"));
            }
            let (directory, postings) = mapped.split_at(geometry.directory_bytes());
            let width = geometry.posting_width();
            let count = (postings.len() / width) as u64;
            if !postings.len().is_multiple_of(width) || count > geometry.posting_bound {
                return Err(invalid("search index posting size mismatch"));
            }
            validate_directory(directory, geometry.offset_width, count)?;
            IndexKind::Dna(DnaIndex {
                mapped,
                space,
                geometry,
            })
        };
        Ok(Self { inner })
    }

    pub(crate) fn space(&self) -> SearchSpace {
        match &self.inner {
            IndexKind::Dna(index) => index.space,
            IndexKind::Meth(index) => index.space(),
        }
    }

    pub(crate) fn key_len(&self) -> usize {
        match &self.inner {
            IndexKind::Dna(index) => index.geometry.key_len,
            IndexKind::Meth(_) => panic!("key_len called on WGBS syncmer index"),
        }
    }

    pub(crate) fn stride(&self) -> usize {
        match &self.inner {
            IndexKind::Dna(index) => index.geometry.stride,
            IndexKind::Meth(_) => panic!("stride called on WGBS syncmer index"),
        }
    }

    #[cfg(test)]
    pub(crate) fn into_memory_meth(mut self) -> Self {
        let IndexKind::Meth(index) = &mut self.inner else {
            panic!("expected Format-5 index")
        };
        index.copy_to_memory();
        self
    }

    /// Borrow the read-only Format-5 query interface, if present.
    pub(crate) fn meth(&self) -> Option<&MethIndex> {
        match &self.inner {
            IndexKind::Meth(index) => Some(index),
            IndexKind::Dna(_) => None,
        }
    }

    pub(crate) fn matching_meth_seeds(
        &self,
        query: &[u8],
        limit: usize,
        sample: usize,
        scratch: &mut MethScratch,
        consume: impl FnMut(MethWordMatches<'_>) -> Result<()>,
    ) -> Result<()> {
        match &self.inner {
            IndexKind::Meth(index) => index.matching_seeds(query, limit, sample, scratch, consume),
            IndexKind::Dna(_) => panic!("matching_meth_seeds called on DNA index"),
        }
    }

    /// Announce a later `bucket` call with this key.
    #[inline]
    pub(crate) fn prefetch(&self, key: u32) {
        let IndexKind::Dna(index) = &self.inner else {
            panic!("prefetch called on WGBS syncmer index");
        };
        let geometry = index.geometry;
        prefetch(
            &index.mapped[..geometry.directory_bytes()],
            key as usize * geometry.offset_width,
        );
    }

    #[inline]
    pub(crate) fn bucket(&self, key: u32) -> PostingList<'_> {
        let IndexKind::Dna(index) = &self.inner else {
            panic!("bucket called on WGBS syncmer index");
        };
        let geometry = index.geometry;
        let directory = &index.mapped[..geometry.directory_bytes()];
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
        let postings = &index.mapped[geometry.directory_bytes()..];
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

impl<'a> PostingList<'a> {
    pub(super) fn compact(self) -> Option<&'a [[u8; 8]]> {
        (self.coordinate_width == 4).then_some(self.bytes.as_chunks::<8>().0)
    }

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
        if let Some(records) = self.compact() {
            for record in &records[range] {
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
