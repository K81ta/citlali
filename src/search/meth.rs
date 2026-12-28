//! Centered Open Syncmer + 34-bit Huffman + sorted compact radix index for WGBS.
//!
//! Used exclusively for `SearchSpace::C2t` and `SearchSpace::G2a`.
//! `SearchSpace::Dna` stays on the existing q-gram layout unchanged.

use super::format::{index_path, invalid, number, put, AMBIGUOUS};
use super::{Result, SearchError, SearchSpace};
use crate::reference::CanonicalReference;
use crate::runtime::prefetch::prefetch;
use memmap2::{Mmap, MmapOptions};
use std::fs::{self, File, OpenOptions};
use std::io::{self, Write};
use std::path::Path;

pub(crate) const HEADER_BYTES: usize = 32;
pub(crate) const MAGIC: &[u8; 8] = b"CTLMETH2";

pub(crate) const SYNCMER_K: usize = 13;
pub(crate) const SYNCMER_S: usize = 7;
pub(crate) const SYNCMER_M: usize = SYNCMER_K - SYNCMER_S + 1; // 7
pub(crate) const SYNCMER_OFFSET: usize = 3; // 0-based center of 7 internal 7-mers

const MIN_DIR_BITS: u8 = 8;
const MAX_DIR_BITS: u8 = 26;
const LINEAR_BUCKET_LIMIT: usize = 32;
const DISJOINT_ANCHOR_GAP: usize = 20;
const COMPLETE_ANCHORS: usize = 2;
const DIRECTORY_LEAD: usize = 16;
const POSTINGS_LEAD: usize = 6;

const IO_CHUNK: usize = 1024 * 1024;
const BATCH: usize = 64 * 1024;
const KEY_LOOKAHEAD: usize = 34;

/// Huffman codes for canonical symbol 0 (50% merged: Y in C2T, R in G2A),
/// symbol 1 (~25%: A in C2T, C in G2A), and symbol 2 (~25%: G in C2T, T in G2A).
const HUFF_CODE: [u64; 3] = [0b0, 0b10, 0b11];
const HUFF_LEN: [u32; 3] = [1, 2, 2];

/// 4-symbol L1-resident Huffman lookup table indexed by 4 packed 2-bit symbols (0..=2).
/// Value is `(bits_msb_aligned_low, bit_len)`.
const HUFF4_LUT: [(u8, u8); 256] = {
    let mut table = [(0u8, 0u8); 256];
    let mut idx = 0;
    while idx < 256 {
        let mut bits = 0u8;
        let mut len = 0u8;
        let mut shift = 6;
        loop {
            let sym = (idx >> shift) & 3;
            if sym < 3 {
                let code = HUFF_CODE[sym] as u8;
                let clen = HUFF_LEN[sym] as u8;
                bits = (bits << clen) | code;
                len += clen;
            }
            if shift == 0 {
                break;
            }
            shift -= 2;
        }
        table[idx] = (bits, len);
        idx += 1;
    }
    table
};

/// Map a canonical converted digit from `SearchSpace::digit` onto the Huffman
/// alphabet where symbol `0` is always the merged 50% base (`Y` in C2T, `R` in G2A).
#[inline]
pub(crate) const fn huff_sym_from_digit(space: SearchSpace, digit: u8) -> u8 {
    match space {
        SearchSpace::C2t => match digit {
            1 => 0, // Y (C|T) -> 0 (1 bit)
            0 => 1, // A       -> 10 (2 bits)
            2 => 2, // G       -> 11 (2 bits)
            _ => AMBIGUOUS,
        },
        SearchSpace::G2a => match digit {
            0 => 0, // R (A|G) -> 0 (1 bit)
            1 => 1, // C       -> 10 (2 bits)
            2 => 2, // T       -> 11 (2 bits)
            _ => AMBIGUOUS,
        },
        SearchSpace::Dna => AMBIGUOUS,
    }
}

#[inline]
pub(crate) fn huff_sym_from_ascii(space: SearchSpace, raw: u8) -> u8 {
    match space.digit(raw) {
        Some(digit) => huff_sym_from_digit(space, digit),
        None => AMBIGUOUS,
    }
}

#[inline]
fn hash_smer(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

const KEY34_MASK: u64 = (1u64 << 34) - 1;
const PERMUTE34_C1: u64 = 0x1_1ce4_e5b9;
const PERMUTE34_C2: u64 = 0x3_1331_11eb;
#[cfg(test)]
const PERMUTE34_C1_INV: u64 = 0x3_3f11_9089;
#[cfg(test)]
const PERMUTE34_C2_INV: u64 = 0x2_d24d_8ec3;

/// Mix all 34 Huffman bits bijectively before splitting the bucket and tag.
#[inline]
pub(crate) fn permute34(mut x: u64) -> u64 {
    x &= KEY34_MASK;
    x ^= x >> 17;
    x = x.wrapping_mul(PERMUTE34_C1) & KEY34_MASK;
    x ^= x >> 15;
    x = x.wrapping_mul(PERMUTE34_C2) & KEY34_MASK;
    x ^= x >> 17;
    x
}

#[cfg(test)]
pub(crate) fn unpermute34(mut x: u64) -> u64 {
    x &= KEY34_MASK;
    x ^= x >> 17;
    x = x.wrapping_mul(PERMUTE34_C2_INV) & KEY34_MASK;
    x ^= x >> 15;
    x ^= x >> 30;
    x = x.wrapping_mul(PERMUTE34_C1_INV) & KEY34_MASK;
    x ^= x >> 17;
    x
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct MethGeometry {
    pub(crate) dir_bits: u8,
    pub(crate) tag_width: u8,
    pub(crate) offset_width: u8,
    pub(crate) coord_width: u8,
    pub(crate) posting_bound: u64,
}

impl MethGeometry {
    pub(crate) fn new(base_count: u64) -> Self {
        // Hard minimum gap between centered Open Syncmers is 4 bp.
        let posting_bound = base_count / 4;
        let expected = (base_count / 7).max(1);
        let coord_width = if base_count.saturating_sub(1) <= u64::from(u32::MAX) {
            4
        } else {
            8
        };
        let offset_width = if posting_bound <= u64::from(u32::MAX) {
            4
        } else {
            8
        };
        let mut dir_bits = (expected / 6)
            .max(1)
            .ilog2()
            .clamp(u32::from(MIN_DIR_BITS), u32::from(MAX_DIR_BITS))
            as u8;
        let tag_width_for = |d: u8| -> u8 {
            match 34 - d {
                0..=8 => 1,
                9..=16 => 2,
                _ => 4,
            }
        };
        let est_bytes = |d: u8| -> u128 {
            ((1u128 << d) + 1) * u128::from(offset_width)
                + u128::from(expected) * u128::from(tag_width_for(d) + coord_width)
        };
        // Expand the directory if narrower tags cover the extra bytes.
        for cand in [18u8, 26u8] {
            if cand > dir_bits && est_bytes(cand) <= est_bytes(dir_bits) {
                dir_bits = cand;
            }
        }
        let tag_width = tag_width_for(dir_bits);
        Self {
            dir_bits,
            tag_width,
            offset_width,
            coord_width,
            posting_bound,
        }
    }

    #[inline]
    pub(crate) fn bucket_count(self) -> usize {
        1usize << self.dir_bits
    }

    #[inline]
    pub(crate) fn directory_bytes(self) -> usize {
        (self.bucket_count() + 1) * usize::from(self.offset_width)
    }

    #[inline]
    pub(crate) fn posting_width(self) -> usize {
        usize::from(self.tag_width) + usize::from(self.coord_width)
    }

    pub(crate) fn payload_size(self, posting_count: u64) -> Option<usize> {
        posting_count
            .checked_mul(self.posting_width() as u64)
            .and_then(|size| size.checked_add(self.directory_bytes() as u64))
            .and_then(|size| size.checked_add(HEADER_BYTES as u64))
            .filter(|&size| size <= isize::MAX as u64)
            .map(|size| size as usize)
    }

    #[inline]
    pub(crate) fn split_key(self, permuted34: u64) -> (usize, u32) {
        let tag_bits = 34 - self.dir_bits;
        let bucket = (permuted34 >> tag_bits) as usize;
        let tag = (permuted34 & ((1u64 << tag_bits) - 1)) as u32;
        (bucket, tag)
    }

    #[inline]
    fn offset(self, directory: &[u8], index: usize) -> usize {
        number(
            &directory[index * usize::from(self.offset_width)..],
            usize::from(self.offset_width),
        ) as usize
    }
}

pub(super) fn build_memory_bound(base_count: u64) -> Option<u64> {
    let geometry = MethGeometry::new(base_count);
    Some(geometry.payload_size(geometry.posting_bound)? as u64)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct SyncmerKey {
    pub(crate) start: usize,
    pub(crate) permuted: u64,
    pub(crate) matched_bp: u8,
}

#[inline]
fn extract_huffman_key(symbols: &[u8]) -> Option<(u64, u8)> {
    let mut acc = 0u64;
    let mut nbits = 0u32;
    let mut consumed = 0usize;

    // Four symbols add at most eight bits, so all four fit in the key.
    while nbits <= 26 && consumed + 4 <= symbols.len() {
        let s0 = symbols[consumed];
        let s1 = symbols[consumed + 1];
        let s2 = symbols[consumed + 2];
        let s3 = symbols[consumed + 3];
        if s0.max(s1).max(s2).max(s3) >= 3 {
            break;
        }
        let packed = (usize::from(s0) << 6)
            | (usize::from(s1) << 4)
            | (usize::from(s2) << 2)
            | usize::from(s3);
        let (bits, len) = HUFF4_LUT[packed];
        acc = (acc << len) | u64::from(bits);
        nbits += u32::from(len);
        consumed += 4;
    }

    let mut matched_bp = consumed as u8;
    while nbits < 34 && consumed < symbols.len() {
        let sym = symbols[consumed];
        if sym >= 3 {
            break;
        }
        let clen = HUFF_LEN[usize::from(sym)];
        let next = nbits + clen;
        acc = (acc << clen) | HUFF_CODE[usize::from(sym)];
        consumed += 1;
        if next <= 34 {
            matched_bp += 1;
        }
        nbits = next;
    }

    if nbits < 34 {
        return None;
    }
    let key34 = (acc >> (nbits - 34)) & KEY34_MASK;
    Some((permute34(key34), matched_bp))
}

/// Shared anchor selection and 34-bit Huffman key extraction used identically
/// by both reference index construction and read discovery.
///
/// `symbols` must contain Huffman symbols `0, 1, 2` or `AMBIGUOUS`.
/// Only syncmer starts strictly less than `emit_end` are emitted.
pub(crate) fn for_each_syncmer_key(
    symbols: &[u8],
    emit_end: usize,
    mut visit: impl FnMut(SyncmerKey),
) {
    if symbols.len() < SYNCMER_K || emit_end == 0 {
        return;
    }
    let mut s_win = 0u32;
    let mut run = 0usize;
    let mut hashes = [0u64; SYNCMER_M];
    let s_mask = (1u32 << (2 * SYNCMER_S)) - 1;

    for (pos, &sym) in symbols.iter().enumerate() {
        if sym >= 3 {
            s_win = 0;
            run = 0;
            continue;
        }
        s_win = ((s_win << 2) | u32::from(sym)) & s_mask;
        run += 1;
        if run >= SYNCMER_S {
            hashes[pos % SYNCMER_M] = hash_smer(u64::from(s_win));
        }
        if run < SYNCMER_K {
            continue;
        }
        let start = pos + 1 - SYNCMER_K;
        if start >= emit_end {
            break;
        }
        let base = pos + 1 - SYNCMER_M;
        let center = hashes[(base + SYNCMER_OFFSET) % SYNCMER_M];
        // Strict leftmost tie-breaking: left neighbors must be strictly greater,
        // right neighbors greater or equal. Homopolymers never select center.
        if hashes[base % SYNCMER_M] > center
            && hashes[(base + 1) % SYNCMER_M] > center
            && hashes[(base + 2) % SYNCMER_M] > center
            && hashes[(base + 4) % SYNCMER_M] >= center
            && hashes[(base + 5) % SYNCMER_M] >= center
            && hashes[(base + 6) % SYNCMER_M] >= center
        {
            if let Some((permuted, matched_bp)) = extract_huffman_key(&symbols[start..]) {
                visit(SyncmerKey {
                    start,
                    permuted,
                    matched_bp,
                });
            }
        }
    }
}

struct PackedHuffDigits<'a> {
    packed: &'a [u8],
    digits: [u8; 16],
}

impl<'a> PackedHuffDigits<'a> {
    fn new(packed: &'a [u8], space: SearchSpace) -> Self {
        let mut digits = [AMBIGUOUS; 16];
        for (code, base) in [(1, b'A'), (2, b'C'), (4, b'G'), (8, b'T')] {
            digits[code] = huff_sym_from_ascii(space, base);
        }
        Self { packed, digits }
    }

    #[inline]
    fn fill(&self, start: u64, end: u64, out: &mut Vec<u8>) {
        out.clear();
        let len = (end - start) as usize;
        out.reserve(len);
        let mut pos = start;
        if pos < end && !pos.is_multiple_of(2) {
            let byte = self.packed[(pos / 2) as usize];
            out.push(self.digits[usize::from(byte & 15)]);
            pos += 1;
        }
        let pairs = (end - pos) / 2;
        let byte_start = (pos / 2) as usize;
        for &byte in &self.packed[byte_start..byte_start + pairs as usize] {
            out.push(self.digits[usize::from(byte >> 4)]);
            out.push(self.digits[usize::from(byte & 15)]);
        }
        pos += pairs * 2;
        if pos < end {
            let byte = self.packed[(pos / 2) as usize];
            out.push(self.digits[usize::from(byte >> 4)]);
        }
    }
}

fn check_cancelled() -> Result<()> {
    crate::runtime::cancel::check().map_err(|e| io::Error::other(e).into())
}

fn zeroed(size: usize) -> Result<Vec<u8>> {
    let mut bytes = Vec::new();
    bytes.try_reserve_exact(size).map_err(|error| {
        SearchError::Resource(format!(
            "could not allocate {size} bytes for the WGBS search index: {error}"
        ))
    })?;
    while bytes.len() < size {
        check_cancelled()?;
        bytes.resize(size.min(bytes.len().saturating_add(IO_CHUNK)), 0);
    }
    Ok(bytes)
}

fn space_code(space: SearchSpace) -> u8 {
    match space {
        SearchSpace::C2t => 1,
        SearchSpace::G2a => 2,
        SearchSpace::Dna => 0,
    }
}

fn encode_header(
    space: SearchSpace,
    geometry: MethGeometry,
    base_count: u64,
    posting_count: u64,
) -> [u8; HEADER_BYTES] {
    let mut header = [0u8; HEADER_BYTES];
    header[..8].copy_from_slice(MAGIC);
    header[8] = space_code(space);
    header[9] = geometry.dir_bits;
    header[10] = geometry.tag_width;
    header[11] = geometry.offset_width;
    header[12] = geometry.coord_width;
    header[16..24].copy_from_slice(&base_count.to_le_bytes());
    header[24..32].copy_from_slice(&posting_count.to_le_bytes());
    header
}

fn scan_reference(
    reference: &CanonicalReference,
    digits: &PackedHuffDigits<'_>,
    buf: &mut Vec<u8>,
    mut visit: impl FnMut(SyncmerKey, u64),
) -> Result<()> {
    for contig in reference.contigs() {
        check_cancelled()?;
        if contig.base_length < 17 {
            continue;
        }
        let begin = contig.base_offset;
        let end = begin + contig.base_length;
        let mut local_start = 0u64;
        while local_start < contig.base_length {
            check_cancelled()?;
            let emit_len = (BATCH as u64).min(contig.base_length - local_start);
            let fill_end = (begin + local_start + emit_len + KEY_LOOKAHEAD as u64).min(end);
            digits.fill(begin + local_start, fill_end, buf);
            for_each_syncmer_key(buf, emit_len as usize, |key| {
                visit(key, begin + local_start + key.start as u64);
            });
            local_start += emit_len;
        }
    }
    Ok(())
}

#[inline]
fn read_uint(bytes: &[u8], width: usize) -> u64 {
    match width {
        1 => u64::from(bytes[0]),
        2 => u64::from(u16::from_le_bytes([bytes[0], bytes[1]])),
        4 => u64::from(u32::from_le_bytes([bytes[0], bytes[1], bytes[2], bytes[3]])),
        8 => u64::from_le_bytes(bytes[..8].try_into().unwrap()),
        _ => unreachable!(),
    }
}

#[inline]
fn write_uint(bytes: &mut [u8], width: usize, value: u64) {
    bytes[..width].copy_from_slice(&value.to_le_bytes()[..width]);
}

#[inline]
fn read_tag(record: &[u8], tag_width: usize) -> u32 {
    read_uint(record, tag_width) as u32
}

#[inline]
fn read_coord(record: &[u8], tag_width: usize, coord_width: usize) -> u64 {
    read_uint(&record[tag_width..], coord_width)
}

pub(super) fn build_component(
    root: &Path,
    reference: &CanonicalReference,
    space: SearchSpace,
    workers: usize,
) -> Result<()> {
    debug_assert!(matches!(space, SearchSpace::C2t | SearchSpace::G2a));
    let base_count = reference.base_count();
    let geometry = MethGeometry::new(base_count);
    let digits = PackedHuffDigits::new(reference.packed_bases(), space);
    let mut directory = zeroed(geometry.directory_bytes())?;
    let offset_width = usize::from(geometry.offset_width);
    let tag_width = usize::from(geometry.tag_width);
    let coord_width = usize::from(geometry.coord_width);
    let posting_width = geometry.posting_width();
    let mut buf = Vec::with_capacity(BATCH + KEY_LOOKAHEAD);

    // Pass 1: count anchors per radix bucket.
    scan_reference(reference, &digits, &mut buf, |key, _| {
        let (bucket, _) = geometry.split_key(key.permuted);
        let cell = &mut directory[(bucket + 1) * offset_width..];
        let count = number(cell, offset_width);
        put(cell, offset_width, count + 1);
    })?;

    // Prefix sum to cumulative exclusive end offsets.
    let mut posting_count = 0u64;
    for block in directory.chunks_mut(BATCH * offset_width) {
        check_cancelled()?;
        for cell in block.chunks_exact_mut(offset_width) {
            posting_count += number(cell, offset_width);
            put(cell, offset_width, posting_count);
        }
    }
    if posting_count > geometry.posting_bound {
        return Err(invalid("WGBS syncmer posting count exceeds hard bound"));
    }

    let payload = geometry.payload_size(posting_count).ok_or_else(|| {
        SearchError::Resource("WGBS search index exceeds platform address space".into())
    })?;
    let postings_bytes = payload - HEADER_BYTES - geometry.directory_bytes();
    let mut postings = zeroed(postings_bytes)?;

    // Pass 2: scatter into final posting ranges using directory ends as cursors.
    scan_reference(reference, &digits, &mut buf, |key, global_pos| {
        let (bucket, tag) = geometry.split_key(key.permuted);
        let cell = &mut directory[(bucket + 1) * offset_width..];
        let offset = number(cell, offset_width) - 1;
        put(cell, offset_width, offset);
        let record = &mut postings[offset as usize * posting_width..];
        write_uint(record, tag_width, u64::from(tag));
        write_uint(&mut record[tag_width..], coord_width, global_pos);
    })?;

    // Shifting completed end cursors restores bucket start offsets.
    directory.copy_within(offset_width.., 0);
    let last = directory.len() - offset_width;
    put(&mut directory[last..], offset_width, posting_count);

    sort_buckets(&directory, &mut postings, geometry, workers)?;

    let header = encode_header(space, geometry, base_count, posting_count);
    let path = index_path(root, space);
    fs::create_dir_all(path.parent().unwrap())?;
    let mut file = OpenOptions::new().write(true).create_new(true).open(path)?;
    file.write_all(&header)?;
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

fn sort_buckets(
    directory: &[u8],
    postings: &mut [u8],
    geometry: MethGeometry,
    groups: usize,
) -> Result<()> {
    check_cancelled()?;
    if postings.is_empty() {
        return Ok(());
    }
    let offset_width = usize::from(geometry.offset_width);
    let posting_width = geometry.posting_width();
    let tag_width = usize::from(geometry.tag_width);
    let coord_width = usize::from(geometry.coord_width);
    let first = geometry.offset(directory, 0);
    let keys = directory.len() / offset_width - 1;
    if groups > 1 && keys > 1 {
        let middle = keys / 2;
        let split = geometry.offset(directory, middle) - first;
        let (left, right) = postings.split_at_mut(split * posting_width);
        let pivot = middle * offset_width;
        let half = groups / 2;
        let (left, right) = rayon::join(
            || sort_buckets(&directory[..pivot + offset_width], left, geometry, half),
            || sort_buckets(&directory[pivot..], right, geometry, groups - half),
        );
        left?;
        return right;
    }

    let mut start = 0usize;
    let mut checked_at = 0usize;
    for block in directory[offset_width..].chunks(BATCH * offset_width) {
        check_cancelled()?;
        for offset in block.chunks_exact(offset_width) {
            let end = (number(offset, offset_width) as usize - first) * posting_width;
            if end - checked_at >= BATCH * posting_width {
                check_cancelled()?;
                checked_at = start;
            }
            let len_bytes = end - start;
            if len_bytes > posting_width {
                let bucket = &mut postings[start..end];
                let count = len_bytes / posting_width;
                if posting_width == 5 {
                    let records = bucket.as_chunks_mut::<5>().0;
                    let key_of = |r: &[u8; 5]| (r[0], u32::from_le_bytes([r[1], r[2], r[3], r[4]]));
                    if count <= LINEAR_BUCKET_LIMIT {
                        insertion_sort(records, key_of);
                    } else {
                        records.sort_unstable_by_key(key_of);
                    }
                } else if posting_width == 8 {
                    let records = bucket.as_chunks_mut::<8>().0;
                    let key_of = |r: &[u8; 8]| {
                        (
                            read_tag(r, tag_width),
                            read_coord(r, tag_width, coord_width),
                        )
                    };
                    if count <= LINEAR_BUCKET_LIMIT {
                        insertion_sort(records, key_of);
                    } else {
                        records.sort_unstable_by_key(key_of);
                    }
                } else {
                    // General fallback for (tag_width, coord_width) = (2, 4), (1, 8), (2, 8), (4, 8).
                    match posting_width {
                        6 => {
                            let records = bucket.as_chunks_mut::<6>().0;
                            let key_of = |r: &[u8; 6]| {
                                (
                                    read_tag(r, tag_width),
                                    read_coord(r, tag_width, coord_width),
                                )
                            };
                            if count <= LINEAR_BUCKET_LIMIT {
                                insertion_sort(records, key_of);
                            } else {
                                records.sort_unstable_by_key(key_of);
                            }
                        }
                        9 => {
                            let records = bucket.as_chunks_mut::<9>().0;
                            let key_of = |r: &[u8; 9]| {
                                (
                                    read_tag(r, tag_width),
                                    read_coord(r, tag_width, coord_width),
                                )
                            };
                            records.sort_unstable_by_key(key_of);
                        }
                        10 => {
                            let records = bucket.as_chunks_mut::<10>().0;
                            let key_of = |r: &[u8; 10]| {
                                (
                                    read_tag(r, tag_width),
                                    read_coord(r, tag_width, coord_width),
                                )
                            };
                            records.sort_unstable_by_key(key_of);
                        }
                        12 => {
                            let records = bucket.as_chunks_mut::<12>().0;
                            let key_of = |r: &[u8; 12]| {
                                (
                                    read_tag(r, tag_width),
                                    read_coord(r, tag_width, coord_width),
                                )
                            };
                            records.sort_unstable_by_key(key_of);
                        }
                        _ => unreachable!("unsupported WGBS posting width {posting_width}"),
                    }
                }
            }
            start = end;
        }
    }
    check_cancelled()
}

#[inline]
fn insertion_sort<T: Copy, K: Ord>(slice: &mut [T], key: impl Fn(&T) -> K) {
    for i in 1..slice.len() {
        let item = slice[i];
        let k = key(&item);
        let mut j = i;
        while j > 0 && key(&slice[j - 1]) > k {
            slice[j] = slice[j - 1];
            j -= 1;
        }
        slice[j] = item;
    }
}

pub(super) struct MethIndex {
    mapped: Mmap,
    space: SearchSpace,
    geometry: MethGeometry,
    posting_count: u64,
}

#[derive(Clone, Copy)]
struct QueryKey {
    start: usize,
    bucket: usize,
    tag: u32,
    matched_bp: u8,
}

#[derive(Clone, Copy)]
struct BucketRange {
    start: usize,
    end: usize,
}

#[derive(Clone, Copy)]
struct MatchRange {
    lo: usize,
    hi: usize,
}

#[derive(Default)]
pub(crate) struct MethScratch {
    covered: Vec<bool>,
    symbols: Vec<u8>,
    keys: Vec<QueryKey>,
    buckets: Vec<BucketRange>,
    matches: Vec<MatchRange>,
    globals: Vec<u64>,
}

pub(crate) struct MethWordMatches<'a> {
    pub(crate) start: usize,
    pub(crate) matched_bp: u8,
    pub(crate) available: usize,
    pub(crate) examined: usize,
    pub(crate) globals: &'a [u64],
}

impl MethWordMatches<'_> {
    pub(crate) fn unexamined(&self) -> usize {
        self.available - self.examined
    }
}

impl MethIndex {
    pub(super) fn open(
        root: &Path,
        space: SearchSpace,
        reference: &CanonicalReference,
    ) -> Result<Self> {
        let path = index_path(root, space);
        let file_error = |e| super::index_file_error(space, &path, e);
        let file = File::open(&path).map_err(file_error)?;
        let mapped = unsafe { MmapOptions::new().map(&file) }.map_err(file_error)?;
        if mapped.len() < HEADER_BYTES {
            return Err(invalid("truncated WGBS search index header"));
        }
        let header = &mapped[..HEADER_BYTES];
        if &header[..8] != MAGIC {
            return Err(invalid("unsupported or corrupt WGBS search index magic"));
        }
        if header[8] != space_code(space) {
            return Err(invalid("WGBS search index space mismatch"));
        }
        if header[13..16] != [0, 0, 0] {
            return Err(invalid("invalid WGBS search index header padding"));
        }
        let base_count = u64::from_le_bytes(header[16..24].try_into().unwrap());
        let posting_count = u64::from_le_bytes(header[24..32].try_into().unwrap());
        if base_count != reference.base_count() {
            return Err(invalid("WGBS search index reference length mismatch"));
        }
        let geometry = MethGeometry::new(base_count);
        if header[9] != geometry.dir_bits
            || header[10] != geometry.tag_width
            || header[11] != geometry.offset_width
            || header[12] != geometry.coord_width
        {
            return Err(invalid("WGBS search index geometry mismatch"));
        }
        if posting_count > geometry.posting_bound {
            return Err(invalid("WGBS search index posting count out of bounds"));
        }
        let expected_len = geometry
            .payload_size(posting_count)
            .ok_or_else(|| invalid("WGBS search index size overflow"))?;
        if mapped.len() != expected_len {
            return Err(invalid("WGBS search index file length mismatch"));
        }
        let dir_end = HEADER_BYTES + geometry.directory_bytes();
        validate_directory(
            &mapped[HEADER_BYTES..dir_end],
            usize::from(geometry.offset_width),
            posting_count,
        )?;
        Ok(Self {
            mapped,
            space,
            geometry,
            posting_count,
        })
    }

    #[inline]
    pub(super) fn space(&self) -> SearchSpace {
        self.space
    }

    #[cfg(test)]
    pub(super) fn geometry(&self) -> MethGeometry {
        self.geometry
    }

    #[cfg(test)]
    pub(super) fn posting_count(&self) -> u64 {
        self.posting_count
    }

    #[inline]
    fn directory(&self) -> &[u8] {
        &self.mapped[HEADER_BYTES..HEADER_BYTES + self.geometry.directory_bytes()]
    }

    #[inline]
    fn postings(&self) -> &[u8] {
        &self.mapped[HEADER_BYTES + self.geometry.directory_bytes()..]
    }

    #[inline]
    fn prefetch_dir(&self, bucket: usize) {
        let dir = self.directory();
        prefetch(dir, bucket * usize::from(self.geometry.offset_width));
    }

    #[inline]
    fn bucket_range(&self, bucket: usize) -> BucketRange {
        let dir = self.directory();
        let ow = usize::from(self.geometry.offset_width);
        let (start, end) = if ow == 4 {
            let pair = number(&dir[bucket * 4..], 8);
            (pair as u32 as usize, (pair >> 32) as usize)
        } else {
            (
                self.geometry.offset(dir, bucket),
                self.geometry.offset(dir, bucket + 1),
            )
        };
        BucketRange { start, end }
    }

    #[inline]
    fn prefetch_bucket(&self, range: BucketRange) {
        let len = range.end - range.start;
        if len == 0 {
            return;
        }
        let pw = self.geometry.posting_width();
        let postings = self.postings();
        let base = range.start * pw;
        if len <= LINEAR_BUCKET_LIMIT {
            prefetch(postings, base);
            if len * pw > 64 {
                prefetch(postings, base + 64);
            }
        } else {
            for probe in [1, 2, 3, 4, 5, 6, 7] {
                prefetch(postings, base + (len * probe / 8) * pw);
            }
        }
    }

    #[inline]
    fn tag_at(&self, index: usize) -> u32 {
        let pw = self.geometry.posting_width();
        let tw = usize::from(self.geometry.tag_width);
        let base = index * pw;
        read_tag(&self.postings()[base..base + tw], tw)
    }

    #[inline]
    fn coord_at(&self, index: usize) -> u64 {
        let pw = self.geometry.posting_width();
        let tw = usize::from(self.geometry.tag_width);
        let cw = usize::from(self.geometry.coord_width);
        let base = index * pw;
        read_coord(&self.postings()[base..base + pw], tw, cw)
    }

    fn isolate(&self, key: QueryKey, range: BucketRange) -> MatchRange {
        let len = range.end - range.start;
        if len == 0 {
            return MatchRange { lo: 0, hi: 0 };
        }
        if len <= LINEAR_BUCKET_LIMIT {
            let mut matches = MatchRange { lo: 0, hi: 0 };
            for idx in range.start..range.end {
                let tag = self.tag_at(idx);
                if tag > key.tag {
                    break;
                }
                if tag == key.tag {
                    if matches.hi == 0 {
                        matches.lo = idx;
                    }
                    matches.hi = idx + 1;
                }
            }
            matches
        } else {
            // Binary search directly on the sorted tag column in the bucket.
            let lower_bound = |lo: usize, hi: usize, target: u32| -> usize {
                let (mut a, mut b) = (lo, hi);
                while a < b {
                    let mid = a + (b - a) / 2;
                    if self.tag_at(mid) < target {
                        a = mid + 1;
                    } else {
                        b = mid;
                    }
                }
                a
            };
            let lo = lower_bound(range.start, range.end, key.tag);
            let hi = lower_bound(lo, range.end, key.tag + 1);
            if lo < hi {
                MatchRange { lo, hi }
            } else {
                MatchRange { lo: 0, hi: 0 }
            }
        }
    }

    /// Look up all centered Open Syncmer 34-bit Huffman keys in `query`.
    /// Uses two-stage batched prefetching and exact tag isolation within sorted buckets.
    pub(crate) fn matching_seeds(
        &self,
        query: &[u8],
        limit: usize,
        sample: usize,
        scratch: &mut MethScratch,
        mut consume: impl FnMut(MethWordMatches<'_>) -> Result<()>,
    ) -> Result<()> {
        scratch.symbols.clear();
        scratch
            .symbols
            .extend(query.iter().map(|&b| huff_sym_from_ascii(self.space, b)));
        scratch.keys.clear();
        let geometry = self.geometry;
        let keys = &mut scratch.keys;
        for_each_syncmer_key(&scratch.symbols, scratch.symbols.len(), |k| {
            let (bucket, tag) = geometry.split_key(k.permuted);
            keys.push(QueryKey {
                start: k.start,
                bucket,
                tag,
                matched_bp: k.matched_bp,
            });
        });
        if scratch.keys.is_empty() {
            return Ok(());
        }

        // Stage 1: prefetch and resolve directory bucket ranges.
        scratch.buckets.clear();
        scratch.buckets.reserve(scratch.keys.len());
        for key in scratch.keys.iter().take(DIRECTORY_LEAD) {
            self.prefetch_dir(key.bucket);
        }
        for (i, key) in scratch.keys.iter().enumerate() {
            if let Some(later) = scratch.keys.get(i + DIRECTORY_LEAD) {
                self.prefetch_dir(later.bucket);
            }
            scratch.buckets.push(self.bucket_range(key.bucket));
        }

        // Stage 2: prefetch postings and isolate exact 34-bit tag ranges.
        scratch.matches.clear();
        scratch.matches.reserve(scratch.keys.len());
        for &bucket in scratch.buckets.iter().take(POSTINGS_LEAD) {
            self.prefetch_bucket(bucket);
        }
        for (i, (&key, &bucket)) in scratch.keys.iter().zip(&scratch.buckets).enumerate() {
            if let Some(&later) = scratch.buckets.get(i + POSTINGS_LEAD) {
                self.prefetch_bucket(later);
            }
            scratch.matches.push(self.isolate(key, bucket));
        }

        let has_over_cap = scratch.matches.iter().any(|m| m.hi - m.lo > limit);
        let skip_common = if has_over_cap {
            scratch.covered.clear();
            scratch.covered.resize(query.len(), false);
            // Mark every fully examined span, even after finding enough anchors.
            let mut disjoint_under_cap = 0usize;
            let mut next_free = 0usize;
            for (&key, &m) in scratch.keys.iter().zip(&scratch.matches) {
                let available = m.hi - m.lo;
                if available > 0 && available <= limit {
                    let end = (key.start + usize::from(key.matched_bp)).min(query.len());
                    scratch.covered[key.start..end].fill(true);
                    if key.start >= next_free {
                        disjoint_under_cap += 1;
                        // Reserve a base for a possibly split terminal symbol.
                        next_free =
                            key.start + (usize::from(key.matched_bp) + 1).max(DISJOINT_ANCHOR_GAP);
                    }
                }
            }
            disjoint_under_cap >= COMPLETE_ANCHORS
        } else {
            false
        };

        let globals = &mut scratch.globals;
        let max_buf = limit.max(sample);
        globals.clear();
        if globals.capacity() < max_buf {
            globals.reserve(max_buf);
        }
        for (&key, &m) in scratch.keys.iter().zip(&scratch.matches) {
            let available = m.hi - m.lo;
            if available == 0 {
                continue;
            }
            if available > limit {
                let end = (key.start + usize::from(key.matched_bp)).min(query.len());
                let uncovered = scratch.covered[key.start..end]
                    .iter()
                    .filter(|&&c| !c)
                    .count();
                if skip_common && uncovered < 8 {
                    #[cfg(feature = "diagnostics")]
                    crate::diagnostics::WordTally::default().finish(available, available, 0);
                    consume(MethWordMatches {
                        start: key.start,
                        matched_bp: key.matched_bp,
                        available,
                        examined: 0,
                        globals: &[],
                    })?;
                    continue;
                }
                let examined = sample.min(available);
                #[cfg(feature = "diagnostics")]
                crate::diagnostics::WordTally::default().finish(available, available, examined);
                globals.clear();
                for j in 0..examined {
                    let offset = if examined > 1 {
                        j * (available - 1) / (examined - 1)
                    } else {
                        0
                    };
                    globals.push(self.coord_at(m.lo + offset));
                }
                consume(MethWordMatches {
                    start: key.start,
                    matched_bp: key.matched_bp,
                    available,
                    examined,
                    globals,
                })?;
            } else {
                #[cfg(feature = "diagnostics")]
                crate::diagnostics::WordTally::default().finish(available, available, available);
                globals.clear();
                for idx in m.lo..m.hi {
                    globals.push(self.coord_at(idx));
                }
                consume(MethWordMatches {
                    start: key.start,
                    matched_bp: key.matched_bp,
                    available,
                    examined: available,
                    globals,
                })?;
            }
        }
        let _ = self.posting_count;
        Ok(())
    }
}

fn validate_directory(directory: &[u8], width: usize, count: u64) -> Result<()> {
    let mut previous = 0;
    for cell in directory.chunks_exact(width) {
        let offset = number(cell, width);
        if offset < previous || offset > count {
            return Err(invalid(
                "WGBS search index bucket offsets are out of order or range",
            ));
        }
        previous = offset;
    }
    if number(directory, width) != 0 || previous != count {
        return Err(invalid(
            "WGBS search index directory endpoints do not delimit postings",
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn c2t_index(sequence: &str) -> MethIndex {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("input.fa");
        let root = dir.path().join("ref");
        fs::write(&fasta, format!(">chr1\n{sequence}\n")).unwrap();
        crate::reference::prepare_reference(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        MethIndex::open(&root, SearchSpace::C2t, &reference).unwrap()
    }

    #[test]
    fn a_repeat_in_the_same_large_bucket_does_not_cap_a_unique_key() {
        // Distinct keys with the same high byte after permute34.
        let repeats = "GAGGAGGGGGGAAGAGAN".repeat(40);
        let unique = "GAGGAGGGGGGAAGAGG";
        let index = c2t_index(&format!("{repeats}{unique}"));
        assert_eq!(index.geometry().dir_bits, 8);
        assert_eq!(index.posting_count(), 41);
        let range = index.bucket_range(64);
        assert_eq!(range.end - range.start, 41);
        let mut hits = Vec::new();
        index
            .matching_seeds(
                unique.as_bytes(),
                1,
                0,
                &mut MethScratch::default(),
                |word| {
                    assert_eq!((word.available, word.unexamined()), (1, 0));
                    hits.extend_from_slice(word.globals);
                    Ok(())
                },
            )
            .unwrap();
        assert_eq!(hits, [repeats.len() as u64]);
    }

    const UNIQUE: &str = "GTAGTTCACTAGCGGATCCTGTCGCAGTACGTTGCTACGATGCCATCAGATTAGCGAGCTGATTCAAGGTTGTACATCGAGGACATCGGATGATTACGATAGTCTAGC";

    #[test]
    fn skipped_common_keys_report_all_occurrences_as_unexamined() {
        let index = c2t_index(&format!("{UNIQUE}N{}", &UNIQUE[40..65]));
        let mut skipped = 0;
        index
            .matching_seeds(
                UNIQUE.as_bytes(),
                1,
                1,
                &mut MethScratch::default(),
                |word| {
                    if word.examined == 0 {
                        assert_eq!(word.available, 2);
                        assert_eq!(word.unexamined(), word.available);
                        assert!(word.globals.is_empty());
                        skipped += 1;
                    }
                    Ok(())
                },
            )
            .unwrap();
        assert!(skipped > 0);
    }

    #[test]
    fn uncovered_repeat_arm_is_sampled_despite_disjoint_unique_anchors() {
        let repeat = "GAGGAGGGGGGAAGAGG";
        let query = format!("{UNIQUE}N{repeat}");
        let index = c2t_index(&format!("{query}N{repeat}"));
        let mut next_free = 0;
        let mut anchors = 0;
        let mut sampled = false;
        index
            .matching_seeds(
                query.as_bytes(),
                1,
                1,
                &mut MethScratch::default(),
                |word| {
                    if word.start > UNIQUE.len() {
                        assert_eq!(
                            (word.available, word.examined, word.globals.len()),
                            (2, 1, 1)
                        );
                        sampled = true;
                    } else if word.available == 1 && word.start >= next_free {
                        anchors += 1;
                        next_free = word.start
                            + (usize::from(word.matched_bp) + 1).max(DISJOINT_ANCHOR_GAP);
                    }
                    Ok(())
                },
            )
            .unwrap();
        assert!(anchors >= COMPLETE_ANCHORS && sampled);
    }

    #[test]
    fn only_complete_exact_34_bit_keys_match() {
        // Sixteen A/G bases encode exactly 32 bits. A and G add 10 and 11.
        let core = "GGAAAGAGGAGAAGGA";
        let index = c2t_index(&format!("{core}AN{core}G"));
        for (suffix, expected) in [
            ("A", &[0_u64][..]),
            ("G", &[18][..]),
            ("TT", &[][..]),
            ("T", &[][..]),
            ("", &[][..]),
        ] {
            let mut hits = Vec::new();
            index
                .matching_seeds(
                    format!("{core}{suffix}").as_bytes(),
                    2,
                    0,
                    &mut MethScratch::default(),
                    |word| {
                        assert_eq!((word.start, word.matched_bp), (0, 17));
                        assert_eq!(word.available, expected.len());
                        hits.extend_from_slice(word.globals);
                        Ok(())
                    },
                )
                .unwrap();
            assert_eq!(hits, expected, "suffix {suffix}");
        }
    }

    #[test]
    fn permute34_is_bijective_and_invertible() {
        let mut state = 0x1234_5678_9abc_def0_u64;
        let corners = [0, 1, KEY34_MASK, KEY34_MASK - 1, 1 << 33, (1 << 33) - 1];
        for sample in corners.into_iter().chain((0..50_000).map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            state >> 30
        })) {
            let permuted = permute34(sample);
            assert!(permuted <= KEY34_MASK);
            assert_eq!(unpermute34(permuted), sample);
        }
    }

    #[test]
    fn homopolymers_never_produce_centered_open_syncmers() {
        for sym in 0..3u8 {
            let seq = vec![sym; 200];
            let mut count = 0usize;
            for_each_syncmer_key(&seq, seq.len(), |_| count += 1);
            assert_eq!(count, 0, "sym={sym}");
        }
    }

    #[test]
    fn huffman_codes_assign_one_bit_to_merged_symbol() {
        // C2T: C and T merge to symbol 0 (1 bit); A=1 (10), G=2 (11).
        assert_eq!(huff_sym_from_ascii(SearchSpace::C2t, b'C'), 0);
        assert_eq!(huff_sym_from_ascii(SearchSpace::C2t, b'T'), 0);
        assert_eq!(huff_sym_from_ascii(SearchSpace::C2t, b'A'), 1);
        assert_eq!(huff_sym_from_ascii(SearchSpace::C2t, b'G'), 2);
        // G2A: A and G merge to symbol 0 (1 bit); C=1 (10), T=2 (11).
        assert_eq!(huff_sym_from_ascii(SearchSpace::G2a, b'A'), 0);
        assert_eq!(huff_sym_from_ascii(SearchSpace::G2a, b'G'), 0);
        assert_eq!(huff_sym_from_ascii(SearchSpace::G2a, b'C'), 1);
        assert_eq!(huff_sym_from_ascii(SearchSpace::G2a, b'T'), 2);
    }

    #[test]
    fn human_scale_geometry_matches_compact_radix26_layout() {
        let g = MethGeometry::new(3_100_000_000);
        assert_eq!(g.dir_bits, 26);
        assert_eq!(g.tag_width, 1);
        assert_eq!(g.coord_width, 4);
        assert_eq!(g.offset_width, 4);
        assert_eq!(g.posting_width(), 5);
        assert_eq!(g.posting_bound, 3_100_000_000 / 4);
        assert_eq!(g.directory_bytes(), ((1 << 26) + 1) * 4);
    }

    #[test]
    fn mouse_scale_geometry_uses_one_byte_tags() {
        let g = MethGeometry::new(2_730_871_774);
        assert_eq!((g.dir_bits, g.tag_width, g.posting_width()), (26, 1, 5));
    }

    #[test]
    fn ten_megabase_geometry_uses_two_byte_tags() {
        let g = MethGeometry::new(10_000_000);
        assert_eq!((g.dir_bits, g.tag_width, g.posting_width()), (18, 2, 6));
    }

    #[test]
    fn small_fixtures_keep_the_minimum_directory() {
        for bases in [0, 1, 10_000] {
            let g = MethGeometry::new(bases);
            assert_eq!((g.dir_bits, g.tag_width, g.posting_width()), (8, 4, 8));
        }
    }

    #[test]
    fn split_terminal_huffman_symbol_is_excluded_from_matched_bp() {
        let mut seq = vec![0u8; 31];
        seq.extend([1, 0]); // 31 Y followed by A (10) and Y (0).
        assert_eq!(extract_huffman_key(&seq), Some((permute34(0b100), 33)));
        assert_eq!(extract_huffman_key(&seq[..32]), None);

        let mut split = vec![0u8; 33];
        split.push(1); // Only the leading bit of A fits.
        assert_eq!(extract_huffman_key(&split), Some((permute34(1), 33)));
    }
}
