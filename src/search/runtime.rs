use super::meth::{MethIndex, MethScratch, MethWordMatches};
use super::{Result, SearchSpace};
use crate::reference::CanonicalReference;
use std::path::Path;

pub struct SearchIndex {
    inner: MethIndex,
    #[cfg(test)]
    old_words: Option<OldWords>,
}

impl SearchIndex {
    pub fn open(root: &Path, space: SearchSpace, reference: &CanonicalReference) -> Result<Self> {
        let inner = MethIndex::open(root, space, reference)?;
        Ok(Self {
            inner,
            #[cfg(test)]
            old_words: if space == SearchSpace::Dna {
                let (geometry, directory, postings) = super::builder::fixture(reference)?;
                Some(OldWords {
                    geometry,
                    directory,
                    postings,
                })
            } else {
                None
            },
        })
    }

    pub(crate) fn space(&self) -> SearchSpace {
        self.inner.space()
    }

    #[cfg(test)]
    pub(crate) fn into_memory_meth(mut self) -> Self {
        self.inner.copy_to_memory();
        self
    }

    /// Borrow the common Format-5 query interface for DNA or either conversion.
    pub(crate) fn meth(&self) -> Option<&MethIndex> {
        Some(&self.inner)
    }

    pub(crate) fn matching_meth_seeds(
        &self,
        query: &[u8],
        limit: usize,
        sample: usize,
        scratch: &mut MethScratch,
        consume: impl FnMut(MethWordMatches<'_>) -> Result<()>,
    ) -> Result<()> {
        self.inner
            .matching_seeds(query, limit, sample, scratch, consume)
    }
}

#[cfg(test)]
use super::format::{number, posting, Geometry};
#[cfg(test)]
use crate::runtime::prefetch::prefetch;

#[cfg(test)]
struct OldWords {
    geometry: Geometry,
    directory: Vec<u8>,
    postings: Vec<u8>,
}

#[cfg(test)]
impl SearchIndex {
    pub(crate) fn key_len(&self) -> usize {
        self.old_words.as_ref().unwrap().geometry.key_len
    }

    pub(crate) fn stride(&self) -> usize {
        self.old_words.as_ref().unwrap().geometry.stride
    }

    /// Announce a later `bucket` call with this key.
    #[inline]
    pub(crate) fn prefetch(&self, key: u32) {
        let index = self.old_words.as_ref().unwrap();
        let geometry = index.geometry;
        prefetch(&index.directory, key as usize * geometry.offset_width);
    }

    #[inline]
    pub(crate) fn bucket(&self, key: u32) -> PostingList<'_> {
        let index = self.old_words.as_ref().unwrap();
        let geometry = index.geometry;
        let directory = &index.directory;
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
        let postings = &index.postings;
        PostingList {
            bytes: &postings[start * width..end * width],
            coordinate_width: geometry.coordinate_width,
            len: end - start,
        }
    }
}

#[cfg(test)]
#[derive(Clone, Copy)]
pub(crate) struct PostingList<'a> {
    bytes: &'a [u8],
    coordinate_width: usize,
    len: usize,
}

#[cfg(test)]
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
