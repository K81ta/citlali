use super::format::{decode_context, index_path, invalid, number, posting, Geometry};
use super::{Result, SearchSpace};
use crate::reference::CanonicalReference;
use crate::runtime::prefetch::prefetch;
use memmap2::{Mmap, MmapOptions};
use std::fs::File;
use std::path::Path;

pub struct SearchIndex {
    mapped: Mmap,
    space: SearchSpace,
    geometry: Geometry,
    #[cfg(test)]
    sparse_keys: Option<Vec<u32>>,
}

impl SearchIndex {
    pub fn open(root: &Path, space: SearchSpace, reference: &CanonicalReference) -> Result<Self> {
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
        Ok(Self {
            mapped,
            space,
            geometry,
            #[cfg(test)]
            sparse_keys: None,
        })
    }

    #[cfg(test)]
    pub(crate) fn converted_for_test(reference: &CanonicalReference, space: SearchSpace) -> Self {
        assert_ne!(space, SearchSpace::Dna);
        let mut geometry = Geometry::new(space, 3_u64.pow(17));
        let buckets = super::builder::converted_records(reference, space, geometry);
        // Keep the normal directory and posting layout, with bucket zero for absent keys.
        let keys: Vec<_> = buckets.keys().copied().collect();
        geometry.key_count = keys.len() as u32 + 1;
        let count = buckets.values().map(Vec::len).sum::<usize>();
        let mut mapped =
            memmap2::MmapMut::map_anon(geometry.payload_size(count as u64).unwrap()).unwrap();
        let (directory, postings) = mapped.split_at_mut(geometry.directory_bytes());
        let mut offset = 0;
        for (i, records) in buckets.values().enumerate() {
            let bytes = records.as_flattened();
            postings[offset..offset + bytes.len()].copy_from_slice(bytes);
            offset += bytes.len();
            super::format::put(&mut directory[(i + 2) * 4..], 4, (offset / 7) as u64);
        }
        Self {
            mapped: mapped.make_read_only().unwrap(),
            space,
            geometry,
            sparse_keys: Some(keys),
        }
    }

    pub(crate) fn space(&self) -> SearchSpace {
        self.space
    }

    pub(crate) fn key_len(&self) -> usize {
        self.geometry.key_len
    }

    pub(crate) fn flank_len(&self) -> usize {
        if self.space == SearchSpace::Dna {
            8
        } else {
            7
        }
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
        #[cfg(test)]
        let key = match &self.sparse_keys {
            Some(keys) => keys.binary_search(&key).map_or(0, |i| i as u32 + 1),
            None => key,
        };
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
            width,
            len: end - start,
        }
    }
}

#[derive(Clone, Copy)]
pub(crate) struct PostingList<'a> {
    bytes: &'a [u8],
    width: usize,
    len: usize,
}

impl<'a> PostingList<'a> {
    #[inline]
    fn coordinate_width(self) -> usize {
        match self.width {
            7 | 8 => 4,
            11 | 12 => 8,
            _ => unreachable!(),
        }
    }

    pub(super) fn compact(self) -> Option<&'a [[u8; 8]]> {
        (self.width == 8).then_some(self.bytes.as_chunks::<8>().0)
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
        prefetch(self.bytes, index * self.width);
    }

    // Prefix searches compare only the high half. Keep the left-flank
    // table lookup out of this path.
    #[inline]
    pub(super) fn right_context(self, index: usize) -> u32 {
        decode_context(&self.record(index)[self.coordinate_width()..]) & 0xffff_0000
    }

    /// Visit consecutive postings.
    #[inline]
    pub(crate) fn scan(self, range: std::ops::Range<usize>, mut visit: impl FnMut(u32, u64)) {
        if self.width == 7 {
            for record in &self.bytes.as_chunks::<7>().0[range] {
                let (context, position) = posting(record, 4);
                visit(context, position);
            }
        } else if let Some(records) = self.compact() {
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
        posting(self.record(index), self.coordinate_width())
    }

    #[inline]
    fn record(self, index: usize) -> &'a [u8] {
        let start = index * self.width;
        &self.bytes[start..start + self.width]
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::search::format::put;

    #[test]
    fn methylation_records_decode_through_all_access_paths() {
        for coordinate_width in [4, 8] {
            let width = coordinate_width + 3;
            let mut bytes = vec![0; width * 2];
            let position = if coordinate_width == 4 { 42 } else { 1 << 40 };
            for (i, record) in bytes.chunks_exact_mut(width).enumerate() {
                put(record, coordinate_width, position + i as u64);
                // First record is empty. Second has left G and right A.
                put(&mut record[coordinate_width..], 3, i as u64 * 0x1003);
            }
            let list = PostingList {
                bytes: &bytes,
                width,
                len: 2,
            };
            assert!(list.compact().is_none());
            assert_eq!(list.get(0), (u32::MAX, position));
            assert_eq!(list.right_context(1), 0x3fff_0000);
            let mut visited = Vec::new();
            list.scan(1..2, |context, pos| visited.push((context, pos)));
            assert_eq!(visited, [(0x3fff_fffe, position + 1)]);
        }
    }
}
