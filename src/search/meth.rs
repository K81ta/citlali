//! Format-5 centered Open Syncmers with a shared compact 34-bit radix index.
//! DNA encodes 17 bases exactly. Converted spaces encode a Huffman prefix.

use super::format::{index_path, invalid, number, put, AMBIGUOUS};
use super::{Result, SearchError, SearchSpace};
use crate::reference::CanonicalReference;
use crate::runtime::prefetch::prefetch;
use memmap2::{Mmap, MmapOptions};
use std::fs::{self, File, OpenOptions};
use std::io::{self, Write};
use std::ops::Range;
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::LazyLock;

pub(crate) const HEADER_BYTES: usize = 32;
pub(crate) const MAGIC: &[u8; 8] = b"CTLMETH1";
const DNA_MAGIC: &[u8; 8] = b"CTLDNA01";
const DNA_KEY_LEN: usize = 17;

fn magic(space: SearchSpace) -> &'static [u8; 8] {
    match space {
        SearchSpace::Dna => DNA_MAGIC,
        SearchSpace::C2t | SearchSpace::G2a => MAGIC,
    }
}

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

// Precompute the order of all packed 7-mers once. The hash is a permutation,
// so a 16-bit rank preserves every comparison, including leftmost ties.
// Both alphabets share this 32 KiB table.
const SMER_COUNT: usize = 1 << (2 * SYNCMER_S);
static SMER_RANKS: LazyLock<[u16; SMER_COUNT]> = LazyLock::new(|| {
    let mut words: Vec<_> = (0..SMER_COUNT).map(|i| (hash_smer(i as u64), i)).collect();
    words.sort_unstable();
    let mut ranks = [0; SMER_COUNT];
    for (rank, (_, word)) in words.into_iter().enumerate() {
        ranks[word] = rank as u16;
    }
    ranks
});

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
    pub(crate) split_terminal: bool,
}

impl SyncmerKey {
    /// Includes the partially encoded last symbol, unlike the matched span.
    pub(crate) fn dependency_end(self) -> usize {
        self.start + usize::from(self.matched_bp) + usize::from(self.split_terminal)
    }
}

#[inline]
fn extract_huffman_key(symbols: &[u8]) -> Option<(u64, u8, bool)> {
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
    Some((permute34(key34), matched_bp, nbits > 34))
}

/// Shared anchor selection and 34-bit Huffman key extraction used identically
/// by both reference index construction and read discovery.
///
/// `symbols` must contain Huffman symbols `0, 1, 2` or `AMBIGUOUS`.
/// Only syncmer starts strictly less than `emit_end` are emitted.
pub(crate) fn for_each_syncmer_key(symbols: &[u8], emit_end: usize, visit: impl FnMut(SyncmerKey)) {
    selected::<false>(symbols, emit_end, visit);
}

/// DNA symbols are two-bit digits in A, C, G, T order. Every selected
/// 13-mer needs four further definite bases for its exact 34-bit key.
pub(crate) fn for_each_dna_syncmer_key(
    symbols: &[u8],
    emit_end: usize,
    visit: impl FnMut(SyncmerKey),
) {
    selected::<true>(symbols, emit_end, visit);
}

fn selected<const DNA: bool>(symbols: &[u8], emit_end: usize, mut visit: impl FnMut(SyncmerKey)) {
    if symbols.len() < SYNCMER_K || emit_end == 0 {
        return;
    }
    let radix = if DNA { 4 } else { 3 };
    let mut s_win = 0u32;
    let mut run = 0usize;
    let table = &*SMER_RANKS;
    let mut ranks = [0u16; SYNCMER_M];
    let s_mask = (1u32 << (2 * SYNCMER_S)) - 1;

    for (pos, &sym) in symbols.iter().enumerate() {
        if sym >= radix {
            s_win = 0;
            run = 0;
            continue;
        }
        s_win = ((s_win << 2) | u32::from(sym)) & s_mask;
        run += 1;
        if run >= SYNCMER_S {
            ranks[pos % SYNCMER_M] = table[s_win as usize];
        }
        if run < SYNCMER_K {
            continue;
        }
        let start = pos + 1 - SYNCMER_K;
        if start >= emit_end {
            break;
        }
        let base = pos + 1 - SYNCMER_M;
        let center = ranks[(base + SYNCMER_OFFSET) % SYNCMER_M];
        // Strict leftmost tie-breaking: left neighbors must be strictly greater,
        // right neighbors greater or equal. Homopolymers never select center.
        if ranks[base % SYNCMER_M] > center
            && ranks[(base + 1) % SYNCMER_M] > center
            && ranks[(base + 2) % SYNCMER_M] > center
            && ranks[(base + 4) % SYNCMER_M] >= center
            && ranks[(base + 5) % SYNCMER_M] >= center
            && ranks[(base + 6) % SYNCMER_M] >= center
        {
            if DNA {
                let Some(word) = symbols.get(start..start + DNA_KEY_LEN) else {
                    break;
                };
                // The first k symbols have already passed the run check.
                if word[SYNCMER_K..].iter().any(|&b| b >= 4) {
                    continue;
                }
                let key = word.iter().fold(0u64, |x, &b| (x << 2) | u64::from(b));
                visit(SyncmerKey {
                    start,
                    permuted: permute34(key),
                    matched_bp: DNA_KEY_LEN as u8,
                    split_terminal: false,
                });
            } else if let Some((permuted, matched_bp, split_terminal)) =
                extract_huffman_key(&symbols[start..])
            {
                visit(SyncmerKey {
                    start,
                    permuted,
                    matched_bp,
                    split_terminal,
                });
            }
        }
    }
}

#[inline]
pub(crate) fn symbol(space: SearchSpace, raw: u8) -> u8 {
    match space {
        SearchSpace::Dna => space.digit(raw).unwrap_or(AMBIGUOUS),
        _ => huff_sym_from_ascii(space, raw),
    }
}

pub(crate) fn for_each_key(
    space: SearchSpace,
    symbols: &[u8],
    emit_end: usize,
    visit: impl FnMut(SyncmerKey),
) {
    match space {
        SearchSpace::Dna => for_each_dna_syncmer_key(symbols, emit_end, visit),
        _ => for_each_syncmer_key(symbols, emit_end, visit),
    }
}

struct PackedSymbols<'a> {
    space: SearchSpace,
    packed: &'a [u8],
    digits: [u8; 16],
}

impl<'a> PackedSymbols<'a> {
    fn new(packed: &'a [u8], space: SearchSpace) -> Self {
        let mut digits = [AMBIGUOUS; 16];
        for (code, base) in [(1, b'A'), (2, b'C'), (4, b'G'), (8, b'T')] {
            digits[code] = symbol(space, base);
        }
        Self {
            space,
            packed,
            digits,
        }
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
            "could not allocate {size} bytes for the Format-5 search index: {error}"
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
    header[..8].copy_from_slice(magic(space));
    header[8] = space_code(space);
    header[9] = geometry.dir_bits;
    header[10] = geometry.tag_width;
    header[11] = geometry.offset_width;
    header[12] = geometry.coord_width;
    header[16..24].copy_from_slice(&base_count.to_le_bytes());
    header[24..32].copy_from_slice(&posting_count.to_le_bytes());
    header
}

/// Only starts in `owned` are emitted. A key may read past the batch and
/// segment boundaries, but never past the end of its contig.
fn scan_reference(
    reference: &CanonicalReference,
    digits: &PackedSymbols<'_>,
    buf: &mut Vec<u8>,
    owned: Range<u64>,
    mut visit: impl FnMut(SyncmerKey, u64) -> Result<()>,
) -> Result<()> {
    let contigs = reference.contigs();
    let first = contigs.partition_point(|c| c.base_offset + c.base_length <= owned.start);
    for contig in &contigs[first..] {
        if contig.base_offset >= owned.end {
            break;
        }
        check_cancelled()?;
        if contig.base_length < DNA_KEY_LEN as u64 {
            continue;
        }
        let contig_end = contig.base_offset + contig.base_length;
        let stop = owned.end.min(contig_end);
        let mut pos = owned.start.max(contig.base_offset);
        while pos < stop {
            check_cancelled()?;
            let emit_end = (pos + BATCH as u64).min(stop);
            digits.fill(pos, (emit_end + KEY_LOOKAHEAD as u64).min(contig_end), buf);
            let mut result = Ok(());
            for_each_key(digits.space, buf, (emit_end - pos) as usize, |key| {
                if result.is_ok() {
                    result = visit(key, pos + key.start as u64);
                }
            });
            result?;
            pos = emit_end;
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

const SEGMENT: u64 = 1 << 20;
const SHARD_BITS: u8 = 10;
const SHARDS: usize = 1 << SHARD_BITS;
const LOCAL_BITS: u8 = 34 - SHARD_BITS;
const PAGE_BYTES: usize = 4096;
const PAGE_WORDS: usize = PAGE_BYTES / size_of::<u64>();
const SHARD_CREDIT: usize = 8 << 20;

pub(crate) fn sharded_memory_bound(bases: u64, workers: usize) -> Option<u64> {
    let geometry = MethGeometry::new(bases);
    if geometry.coord_width != 4 || geometry.dir_bits < SHARD_BITS {
        return None;
    }
    // Each worker has at most one partial page per shard. Allow two page
    // descriptors per page (Vec growth), allocator metadata, the shard table,
    // decode buffer, worker stack and both forms of the local directory.
    let pages = geometry
        .posting_bound
        .div_ceil(PAGE_WORDS as u64)
        .checked_add((workers as u64).checked_mul(SHARDS as u64)?)?;
    let page_bytes = pages.checked_mul((PAGE_BYTES + 128) as u64)?;
    let per_worker = SHARD_CREDIT
        + 2 * (1 << 20)
        + BATCH
        + KEY_LOOKAHEAD
        + SHARDS * 128
        + (geometry.bucket_count() / SHARDS + 1) * 8;
    let bytes = page_bytes.checked_add((workers as u64).checked_mul(per_worker as u64)?)?;
    (bytes <= isize::MAX as u64).then_some(bytes)
}

#[derive(Default)]
struct PageChain {
    pages: Vec<Vec<u64>>,
    len: usize,
}

impl PageChain {
    #[inline]
    fn push(&mut self, word: u64) -> Result<()> {
        if self.len.is_multiple_of(PAGE_WORDS) {
            self.add_page()?;
        }
        self.pages.last_mut().unwrap().push(word);
        self.len += 1;
        Ok(())
    }

    #[inline(never)]
    fn add_page(&mut self) -> Result<()> {
        let mut page = Vec::new();
        let oom = |e| SearchError::Resource(format!("allocating Format-5 shard page: {e}"));
        page.try_reserve_exact(PAGE_WORDS).map_err(oom)?;
        self.pages.try_reserve(1).map_err(oom)?;
        self.pages.push(page);
        Ok(())
    }
}

fn extract_shards(
    reference: &CanonicalReference,
    digits: &PackedSymbols<'_>,
    next: &AtomicUsize,
) -> Result<Vec<PageChain>> {
    let mut shards: Vec<_> = (0..SHARDS).map(|_| PageChain::default()).collect();
    let mut buf = Vec::with_capacity(BATCH + KEY_LOOKAHEAD);
    loop {
        // One ticket per segment. Every posting goes to a worker-private page.
        let begin = next.fetch_add(1, Ordering::Relaxed) as u64 * SEGMENT;
        if begin >= reference.base_count() {
            break;
        }
        scan_reference(
            reference,
            digits,
            &mut buf,
            begin..begin + SEGMENT,
            |key, position| {
                let shard = (key.permuted >> LOCAL_BITS) as usize;
                let local = key.permuted & ((1 << LOCAL_BITS) - 1);
                shards[shard].push((local << 32) | position)
            },
        )?;
    }
    Ok(shards)
}

/// Count, prefix, then scatter using ends as descending cursors. The resulting
/// starts and sentinel can be passed straight to the common bucket sorter.
fn assemble_shard(
    chains: &[Vec<PageChain>],
    shard: usize,
    geometry: MethGeometry,
    first: u32,
    end: u32,
    write_at: &impl Fn(&[u8], u64) -> io::Result<()>,
) -> Result<()> {
    check_cancelled()?;
    let buckets = geometry.bucket_count() / SHARDS;
    let shift = 34 - geometry.dir_bits;
    let width = geometry.posting_width();
    let words = || {
        chains
            .iter()
            .flat_map(|worker| worker[shard].pages.iter().flatten().copied())
    };
    let mut offsets = vec![0u32; buckets + 1];
    for word in words() {
        offsets[(word >> (32 + shift)) as usize] += 1;
    }
    let mut running = 0;
    for offset in &mut offsets {
        running += *offset;
        *offset = running;
    }
    debug_assert_eq!(running, end - first);
    let mut postings = zeroed(running as usize * width)?;
    let mask = (1 << shift) - 1;
    for word in words() {
        let key = (word >> 32) as u32;
        let cursor = &mut offsets[(key >> shift) as usize];
        *cursor -= 1;
        let record = &mut postings[*cursor as usize * width..][..width];
        let tag = key & mask;
        if width == 5 {
            record[0] = tag as u8;
            record[1..5].copy_from_slice(&(word as u32).to_le_bytes());
        } else {
            record[..width - 4].copy_from_slice(&tag.to_le_bytes()[..width - 4]);
            record[width - 4..].copy_from_slice(&(word as u32).to_le_bytes());
        }
    }
    let mut directory = zeroed(4 * (buckets + 1))?;
    for (cell, offset) in directory.as_chunks_mut::<4>().0.iter_mut().zip(offsets) {
        cell.copy_from_slice(&(first + offset).to_le_bytes());
    }
    sort_buckets(&directory, &mut postings, geometry, 1)?;
    write_at(
        &directory[..buckets * 4],
        (HEADER_BYTES + shard * buckets * 4) as u64,
    )?;
    write_at(
        &postings,
        (HEADER_BYTES + geometry.directory_bytes()) as u64 + u64::from(first) * width as u64,
    )?;
    Ok(())
}

fn shard_prefix(chains: &[Vec<PageChain>], geometry: MethGeometry) -> Option<[u32; SHARDS + 1]> {
    let mut prefix = [0u32; SHARDS + 1];
    for shard in 0..SHARDS {
        let count: usize = chains.iter().map(|worker| worker[shard].len).sum();
        if count > SHARD_CREDIT / geometry.posting_width() {
            return None;
        }
        prefix[shard + 1] = prefix[shard] + count as u32;
    }
    Some(prefix)
}

fn build_sharded(
    root: &Path,
    reference: &CanonicalReference,
    digits: &PackedSymbols<'_>,
    geometry: MethGeometry,
    workers: usize,
) -> Result<bool> {
    use rayon::prelude::*;
    let next = AtomicUsize::new(0);
    let chains = (0..workers)
        .into_par_iter()
        .map(|_| extract_shards(reference, digits, &next))
        .collect::<Result<Vec<_>>>()?;
    let Some(prefix) = shard_prefix(&chains, geometry) else {
        // Release every page before reverting to the general builder. No file
        // exists yet, and no shard can take another worker's scratch credit.
        return Ok(false);
    };
    let count = u64::from(prefix[SHARDS]);
    if count > geometry.posting_bound {
        return Err(invalid("syncmer posting count exceeds hard bound"));
    }
    let size = geometry.payload_size(count).ok_or_else(|| {
        SearchError::Resource("Format-5 search index exceeds platform address space".into())
    })?;
    let path = index_path(root, digits.space);
    fs::create_dir_all(path.parent().unwrap())?;
    let mut file = OpenOptions::new().write(true).create_new(true).open(path)?;
    file.set_len(size as u64)?;
    file.write_all(&encode_header(
        digits.space,
        geometry,
        reference.base_count(),
        count,
    ))?;
    #[cfg(unix)]
    let write_at = |bytes: &[u8], offset: u64| {
        use std::os::unix::fs::FileExt;
        file.write_all_at(bytes, offset)
    };
    #[cfg(not(unix))]
    let write_at = {
        use std::io::{Seek, SeekFrom};
        let writer = std::sync::Mutex::new(&file);
        move |bytes: &[u8], offset: u64| {
            let mut guard = writer.lock().unwrap();
            guard.seek(SeekFrom::Start(offset))?;
            guard.write_all(bytes)
        }
    };
    write_at(
        &prefix[SHARDS].to_le_bytes(),
        (HEADER_BYTES + geometry.directory_bytes() - 4) as u64,
    )?;
    (0..SHARDS).into_par_iter().try_for_each(|shard| {
        assemble_shard(
            &chains,
            shard,
            geometry,
            prefix[shard],
            prefix[shard + 1],
            &write_at,
        )
    })?;
    check_cancelled()?;
    file.sync_all()?;
    Ok(true)
}

pub(crate) fn build_component(
    root: &Path,
    reference: &CanonicalReference,
    space: SearchSpace,
    workers: usize,
    sharded: bool,
) -> Result<()> {
    let base_count = reference.base_count();
    let geometry = MethGeometry::new(base_count);
    let digits = PackedSymbols::new(reference.packed_bases(), space);
    if sharded && build_sharded(root, reference, &digits, geometry, workers)? {
        return Ok(());
    }
    let mut directory = zeroed(geometry.directory_bytes())?;
    let offset_width = usize::from(geometry.offset_width);
    let tag_width = usize::from(geometry.tag_width);
    let coord_width = usize::from(geometry.coord_width);
    let posting_width = geometry.posting_width();
    let mut buf = Vec::with_capacity(BATCH + KEY_LOOKAHEAD);

    // Pass 1: count anchors per radix bucket.
    scan_reference(reference, &digits, &mut buf, 0..base_count, |key, _| {
        let (bucket, _) = geometry.split_key(key.permuted);
        let cell = &mut directory[(bucket + 1) * offset_width..];
        let count = number(cell, offset_width);
        put(cell, offset_width, count + 1);
        Ok(())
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
        return Err(invalid("syncmer posting count exceeds hard bound"));
    }

    let payload = geometry.payload_size(posting_count).ok_or_else(|| {
        SearchError::Resource("Format-5 search index exceeds platform address space".into())
    })?;
    let postings_bytes = payload - HEADER_BYTES - geometry.directory_bytes();
    let mut postings = zeroed(postings_bytes)?;

    // Pass 2: scatter into final posting ranges using directory ends as cursors.
    scan_reference(
        reference,
        &digits,
        &mut buf,
        0..base_count,
        |key, global_pos| {
            let (bucket, tag) = geometry.split_key(key.permuted);
            let cell = &mut directory[(bucket + 1) * offset_width..];
            let offset = number(cell, offset_width) - 1;
            put(cell, offset_width, offset);
            let record = &mut postings[offset as usize * posting_width..];
            write_uint(record, tag_width, u64::from(tag));
            write_uint(&mut record[tag_width..], coord_width, global_pos);
            Ok(())
        },
    )?;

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

#[inline]
fn prefetch_ends(bytes: &[u8], first: usize, last: usize) {
    let base = bytes.as_ptr() as usize;
    prefetch(bytes, first);
    if (base + first) >> 6 != (base + last) >> 6 {
        prefetch(bytes, last);
    }
}

/// The first element is known to be below target. Find the lower bound
/// without inspecting the intervening long prefix of a repetitive run.
fn gallop(
    range: &Range<usize>,
    target: i64,
    mut probe: impl FnMut(usize) -> Option<i64>,
) -> Option<usize> {
    let mut lo = range.start + 1;
    let mut hi = range.end;
    let mut step = 1;
    while step < range.len() {
        let i = range.start + step;
        if probe(i)? >= target {
            hi = i;
            break;
        }
        lo = i + 1;
        step *= 2;
    }
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if probe(mid)? < target {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    Some(lo)
}

/// Search four sorted compact postings per load. Preserve the scalar
/// insertion point even when there is no matching tag.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "sse2")]
fn compact_run_sse2(rows: &[[u8; 5]], tag: u8) -> Range<usize> {
    use std::arch::x86_64::*;

    let needle = _mm_set1_epi8(tag as i8);
    let mut lo = 0;
    while let Some(block) = rows[lo..].first_chunk::<4>() {
        if block[3][0] < tag {
            lo += 4;
            continue;
        }
        // SAFETY: four complete records contain 20 bytes. The unaligned
        // load touches only the first 16, including tags at 0, 5, 10, 15.
        let bytes = unsafe { _mm_loadu_si128(block.as_ptr().cast()) };
        let equal = _mm_movemask_epi8(_mm_cmpeq_epi8(bytes, needle)) & 0x8421;
        if equal == 0 {
            let ge = _mm_cmpeq_epi8(_mm_min_epu8(bytes, needle), needle);
            let at = lo + (_mm_movemask_epi8(ge) & 0x8421).trailing_zeros() as usize / 5;
            return at..at;
        }
        lo += equal.trailing_zeros() as usize / 5;
        break;
    }
    while lo < rows.len() && rows[lo][0] < tag {
        lo += 1;
    }
    let mut hi = lo;
    while hi < rows.len() && rows[hi][0] == tag {
        hi += 1;
    }
    lo..hi
}

pub(crate) struct MethIndex {
    mapped: Mmap,
    space: SearchSpace,
    geometry: MethGeometry,
    posting_count: u64,
}

#[derive(Clone, Debug)]
pub(crate) struct TagRun {
    pub(crate) range: Range<usize>,
    pub(crate) read_offset: usize,
}

#[derive(Default)]
pub(crate) struct MethScratch {
    covered: Vec<bool>,
    symbols: Vec<u8>,
    keys: Vec<SyncmerKey>,
    buckets: Vec<Range<usize>>,
    matches: Vec<Range<usize>>,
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
            return Err(invalid("truncated Format-5 search index header"));
        }
        let header = &mapped[..HEADER_BYTES];
        if &header[..8] != magic(space) {
            return Err(invalid(
                "unsupported or corrupt Format-5 search index magic",
            ));
        }
        if header[8] != space_code(space) {
            return Err(invalid("Format-5 search index space mismatch"));
        }
        if header[13..16] != [0, 0, 0] {
            return Err(invalid("invalid Format-5 search index header padding"));
        }
        let base_count = u64::from_le_bytes(header[16..24].try_into().unwrap());
        let posting_count = u64::from_le_bytes(header[24..32].try_into().unwrap());
        if base_count != reference.base_count() {
            return Err(invalid("Format-5 search index reference length mismatch"));
        }
        let geometry = MethGeometry::new(base_count);
        if header[9] != geometry.dir_bits
            || header[10] != geometry.tag_width
            || header[11] != geometry.offset_width
            || header[12] != geometry.coord_width
        {
            return Err(invalid("Format-5 search index geometry mismatch"));
        }
        if posting_count > geometry.posting_bound {
            return Err(invalid("Format-5 search index posting count out of bounds"));
        }
        let expected_len = geometry
            .payload_size(posting_count)
            .ok_or_else(|| invalid("Format-5 search index size overflow"))?;
        if mapped.len() != expected_len {
            return Err(invalid("Format-5 search index file length mismatch"));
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
    pub(super) fn copy_to_memory(&mut self) {
        let mut bytes = MmapOptions::new()
            .len(self.mapped.len())
            .map_anon()
            .unwrap();
        bytes.copy_from_slice(&self.mapped);
        self.mapped = bytes.make_read_only().unwrap();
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
    pub(crate) fn prefetch_dir(&self, permuted: u64) {
        let (bucket, _) = self.geometry.split_key(permuted);
        let width = usize::from(self.geometry.offset_width);
        let first = bucket * width;
        prefetch_ends(self.directory(), first, first + 2 * width - 1);
    }

    #[inline]
    pub(crate) fn bucket_range(&self, permuted: u64) -> Range<usize> {
        let (bucket, _) = self.geometry.split_key(permuted);
        let dir = self.directory();
        if self.geometry.offset_width == 4 {
            // An unaligned LE load of two consecutive offsets, including the sentinel.
            let pair = number(&dir[bucket * 4..], 8);
            pair as u32 as usize..(pair >> 32) as usize
        } else {
            self.geometry.offset(dir, bucket)..self.geometry.offset(dir, bucket + 1)
        }
    }

    #[inline]
    pub(crate) fn prefetch_bucket(&self, range: &Range<usize>) {
        if range.is_empty() {
            return;
        }
        let width = self.geometry.posting_width();
        let postings = self.postings();
        let first = range.start * width;
        let last = range.end * width - 1;
        prefetch_ends(postings, first, last);
        if range.len() > LINEAR_BUCKET_LIMIT {
            for fraction in [2, 1, 3] {
                prefetch(postings, first + (range.len() * fraction / 4) * width);
            }
        } else {
            // Also cover interior lines of a short linear scan.
            let base = postings.as_ptr() as usize;
            for line in ((base + first) / 64 + 1)..((base + last) / 64) {
                prefetch(postings, line * 64 - base);
            }
        }
    }

    #[inline]
    fn compact(&self) -> bool {
        matches!(
            self.geometry,
            MethGeometry {
                dir_bits: 26,
                tag_width: 1,
                offset_width: 4,
                coord_width: 4,
                ..
            }
        )
    }

    #[inline]
    fn tag_at(&self, index: usize) -> u32 {
        let bytes = self.postings();
        if self.compact() {
            return u32::from(bytes[index * 5]);
        }
        read_tag(
            &bytes[index * self.geometry.posting_width()..],
            usize::from(self.geometry.tag_width),
        )
    }

    #[inline]
    pub(crate) fn coord_at(&self, index: usize) -> u64 {
        let bytes = self.postings();
        if self.compact() {
            return number(&bytes[index * 5 + 1..], 4);
        }
        read_coord(
            &bytes[index * self.geometry.posting_width()..],
            usize::from(self.geometry.tag_width),
            usize::from(self.geometry.coord_width),
        )
    }

    pub(crate) fn iter_coords(&self, range: Range<usize>) -> impl Iterator<Item = u64> + '_ {
        range.map(|i| self.coord_at(i))
    }

    pub(crate) fn tag(&self, permuted: u64) -> u32 {
        self.geometry.split_key(permuted).1
    }

    /// Only the exact range length counts copies. An empty run means a
    /// missing/broken key and must never win a rare-key ranking.
    pub(crate) fn isolate_tag_range(&self, range: Range<usize>, tag: u32) -> Range<usize> {
        let mut lo = range.start;
        if range.len() <= LINEAR_BUCKET_LIMIT {
            #[cfg(target_arch = "x86_64")]
            if self.compact() && tag <= 255 && is_x86_feature_detected!("sse2") {
                let rows = &self.postings().as_chunks::<5>().0[range];
                // SAFETY: SSE2 support was checked above.
                let run = unsafe { compact_run_sse2(rows, tag as u8) };
                return lo + run.start..lo + run.end;
            }
            while lo < range.end && self.tag_at(lo) < tag {
                lo += 1;
            }
            let mut hi = lo;
            while hi < range.end && self.tag_at(hi) == tag {
                hi += 1;
            }
            return lo..hi;
        }
        let partition = |mut left: usize, upper: bool| {
            let mut right = range.end;
            while left < right {
                let mid = left + (right - left) / 2;
                let value = self.tag_at(mid);
                if value < tag || (upper && value == tag) {
                    left = mid + 1;
                } else {
                    right = mid;
                }
            }
            left
        };
        lo = partition(lo, false);
        lo..partition(lo, true)
    }

    /// Emit distinct projected starts. Every coordinate load (including
    /// gallop and refinement probes) is charged. True means incomplete.
    pub(crate) fn intersect_tag_runs(
        &self,
        mut a: TagRun,
        mut b: TagRun,
        mut probe_budget: usize,
        candidate_cap: usize,
        mut emit: impl FnMut(i64),
    ) -> (usize, bool) {
        if a.range.len() > b.range.len() {
            std::mem::swap(&mut a, &mut b);
        }
        let skewed = b.range.len() / 8 >= a.range.len();
        let mut probe = |i: usize, offset: usize| {
            probe_budget = probe_budget.checked_sub(1)?;
            i64::try_from(self.coord_at(i))
                .ok()?
                .checked_sub(i64::try_from(offset).ok()?)
        };
        let mut written = 0;
        let mut previous = None;
        while !a.range.is_empty() && !b.range.is_empty() {
            if written == candidate_cap {
                return (written, true);
            }
            let Some(x) = probe(a.range.start, a.read_offset) else {
                return (written, true);
            };
            let Some(y) = probe(b.range.start, b.read_offset) else {
                return (written, true);
            };
            if x == y {
                if previous != Some(x) {
                    emit(x);
                    written += 1;
                    previous = Some(x);
                }
                a.range.start += 1;
                b.range.start += 1;
            } else if x < y {
                a.range.start += 1;
            } else if skewed {
                let Some(next) = gallop(&b.range, x, |i| probe(i, b.read_offset)) else {
                    return (written, true);
                };
                b.range.start = next;
            } else {
                b.range.start += 1;
            }
        }
        (written, false)
    }

    /// Look up all centered Open Syncmer 34-bit keys in `query`.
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
            .extend(query.iter().map(|&b| symbol(self.space, b)));
        scratch.keys.clear();
        for_each_key(self.space, &scratch.symbols, scratch.symbols.len(), |k| {
            scratch.keys.push(k)
        });
        if scratch.keys.is_empty() {
            return Ok(());
        }

        // Stage 1: prefetch and resolve directory bucket ranges.
        scratch.buckets.clear();
        scratch.buckets.reserve(scratch.keys.len());
        for key in scratch.keys.iter().take(DIRECTORY_LEAD) {
            self.prefetch_dir(key.permuted);
        }
        for (i, key) in scratch.keys.iter().enumerate() {
            if let Some(later) = scratch.keys.get(i + DIRECTORY_LEAD) {
                self.prefetch_dir(later.permuted);
            }
            scratch.buckets.push(self.bucket_range(key.permuted));
        }

        // Stage 2: prefetch postings and isolate exact 34-bit tag ranges.
        scratch.matches.clear();
        scratch.matches.reserve(scratch.keys.len());
        for bucket in scratch.buckets.iter().take(POSTINGS_LEAD) {
            self.prefetch_bucket(bucket);
        }
        for (i, (&key, bucket)) in scratch.keys.iter().zip(&scratch.buckets).enumerate() {
            if let Some(later) = scratch.buckets.get(i + POSTINGS_LEAD) {
                self.prefetch_bucket(later);
            }
            scratch
                .matches
                .push(self.isolate_tag_range(bucket.clone(), self.tag(key.permuted)));
        }

        let has_over_cap = scratch.matches.iter().any(|m| m.len() > limit);
        let skip_common = if has_over_cap {
            scratch.covered.clear();
            scratch.covered.resize(query.len(), false);
            // Mark every fully examined span, even after finding enough anchors.
            let mut disjoint_under_cap = 0usize;
            let mut next_free = 0usize;
            for (&key, m) in scratch.keys.iter().zip(&scratch.matches) {
                let available = m.len();
                if available > 0 && available <= limit {
                    let end = (key.start + usize::from(key.matched_bp)).min(query.len());
                    scratch.covered[key.start..end].fill(true);
                    if key.start >= next_free {
                        disjoint_under_cap += 1;
                        next_free = match self.space {
                            SearchSpace::Dna => key.dependency_end(),
                            // Keep the converted search's existing spacing policy.
                            _ => {
                                key.start
                                    + (usize::from(key.matched_bp) + 1).max(DISJOINT_ANCHOR_GAP)
                            }
                        };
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
        for (&key, m) in scratch.keys.iter().zip(&scratch.matches) {
            let available = m.len();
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
                    globals.push(self.coord_at(m.start + offset));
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
                globals.extend(self.iter_coords(m.clone()));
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
    // The caller has already checked the geometry and exact file length.
    // With both endpoints fixed, monotonicity also proves every offset is in range.
    if number(directory, width) != 0
        || number(&directory[directory.len() - width..], width) != count
    {
        return Err(invalid(
            "Format-5 search index directory endpoints do not delimit postings",
        ));
    }
    let ordered = if width == 4 {
        let cells = directory.as_chunks::<4>().0;
        // Include the comparison across each block boundary. A bitwise reduction
        // lets LLVM compare multiple adjacent pairs per vector without branches.
        cells[1..].chunks(256).enumerate().all(|(i, right)| {
            let left = &cells[i * 256..i * 256 + right.len()];
            left.iter().zip(right).fold(true, |ok, (&a, &b)| {
                ok & (u32::from_le_bytes(a) <= u32::from_le_bytes(b))
            })
        })
    } else {
        directory
            .chunks_exact(width)
            .map(|cell| number(cell, width))
            .is_sorted()
    };
    if !ordered {
        return Err(invalid(
            "Format-5 search index bucket offsets are out of order or range",
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sharded_segments_match_general_builder_with_odd_contigs_and_ambiguities() {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("input.fa");
        let root = dir.path().join("canonical");
        let motif = "GTCTTAAGTGACGTAGCCAAGTAACGTGAGACCGGTCACGT";
        let sequence = format!(
            ">first\nacgTN\n>second\n{}{}N{}N\n>third\n{}N",
            "N".repeat(SEGMENT as usize - 8192),
            motif.repeat(500),
            "GAGGAGGGGGGAAGAGAN".repeat(2000),
            motif.repeat(40)
        );
        fs::write(&fasta, sequence).unwrap();
        crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let general = dir.path().join("general");
        for space in SearchSpace::ALL {
            build_component(&general, &reference, space, 1, false).unwrap();
        }
        for workers in [1, 4, 16] {
            let out = dir.path().join(workers.to_string());
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .build()
                .unwrap();
            for space in SearchSpace::ALL {
                pool.install(|| build_component(&out, &reference, space, workers, true))
                    .unwrap();
                assert!(
                    fs::read(index_path(&general, space)).unwrap()
                        == fs::read(index_path(&out, space)).unwrap(),
                    "{space:?}, {workers} workers"
                );
            }
        }
    }

    #[test]
    fn skew_checks_the_combined_shard_against_one_workers_credit() {
        let geometry = MethGeometry::new(3_000_000_000);
        let mut workers: Vec<Vec<PageChain>> = (0..2)
            .map(|_| (0..SHARDS).map(|_| PageChain::default()).collect())
            .collect();
        let max = SHARD_CREDIT / geometry.posting_width();
        workers[0][23].len = max - 1;
        workers[1][23].len = 1;
        workers[1][24].len = 42;
        let prefix = shard_prefix(&workers, geometry).unwrap();
        assert_eq!(prefix[23], 0);
        assert_eq!(prefix[24], max as u32);
        assert_eq!(prefix[SHARDS], max as u32 + 42);
        workers[1][23].len += 1;
        assert!(shard_prefix(&workers, geometry).is_none());
    }

    #[test]
    fn directory_rejects_inversions_across_blocks_and_in_the_tail() {
        for width in [4, 8] {
            let mut bytes = vec![0; 520 * width];
            for (i, cell) in bytes.chunks_exact_mut(width).enumerate() {
                put(cell, width, i as u64);
            }
            validate_directory(&bytes, width, 519).unwrap();
            for i in 0..520 {
                put(&mut bytes[i * width..], width, i as u64 + 2);
                assert!(validate_directory(&bytes, width, 519).is_err(), "{i}");
                put(&mut bytes[i * width..], width, i as u64);
            }
            bytes.fill(0);
            validate_directory(&bytes, width, 0).unwrap();
        }
    }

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
        let range = index.bucket_range(64 << 26);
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
    fn dna_keys_end_on_the_seventeenth_base_and_distinguish_every_terminal_digit() {
        let symbols: Vec<_> = UNIQUE
            .bytes()
            .map(|b| symbol(SearchSpace::Dna, b))
            .collect();
        let mut keys = Vec::new();
        for_each_dna_syncmer_key(&symbols, symbols.len(), |k| keys.push(k));
        assert!(keys.len() > 2);
        assert!(keys
            .windows(2)
            .all(|pair| pair[0].start + 4 <= pair[1].start));
        let first = keys[0].start;
        let core = &UNIQUE[first..first + 16];
        let mut sequence = String::new();
        for terminal in ['A', 'C', 'G', 'T', 'N'] {
            sequence.push_str(core);
            sequence.push(terminal);
            sequence.push('N');
        }
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("input.fa");
        let root = dir.path().join("ref");
        fs::write(&fasta, format!(">chr1\n{sequence}\n")).unwrap();
        crate::reference::prepare_reference(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let index = MethIndex::open(&root, SearchSpace::Dna, &reference).unwrap();
        assert_eq!(index.posting_count(), 4);
        for (digit, suffix) in ["A", "C", "G", "T", "N", ""].into_iter().enumerate() {
            let query = format!("{core}{suffix}");
            let digits: Vec<_> = query.bytes().map(|b| symbol(SearchSpace::Dna, b)).collect();
            let mut exact = Vec::new();
            for_each_dna_syncmer_key(&digits, digits.len(), |k| {
                assert_eq!(
                    (k.start, k.dependency_end(), k.split_terminal),
                    (0, 17, false)
                );
                let encoding = digits.iter().fold(0u64, |n, &b| 4 * n + u64::from(b));
                assert_eq!(unpermute34(k.permuted), encoding);
                exact.push(k);
            });
            assert_eq!(exact.len(), usize::from(digit < 4));
            let mut hits = Vec::new();
            index
                .matching_seeds(
                    query.as_bytes(),
                    5,
                    0,
                    &mut MethScratch::default(),
                    |word| {
                        assert_eq!((word.start, word.matched_bp), (0, 17));
                        hits.extend_from_slice(word.globals);
                        Ok(())
                    },
                )
                .unwrap();
            let expected: Vec<_> = (digit < 4)
                .then_some((digit * 18) as u64)
                .into_iter()
                .collect();
            assert_eq!(hits, expected);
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
    fn every_smer_rank_preserves_the_full_hash_order() {
        assert_eq!(std::mem::size_of_val(&*SMER_RANKS), 32 * 1024);
        let mut ordered: Vec<_> = (0..SMER_COUNT).collect();
        ordered.sort_unstable_by_key(|&word| SMER_RANKS[word]);
        assert!(ordered
            .windows(2)
            .all(|w| hash_smer(w[0] as u64) < hash_smer(w[1] as u64)));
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
        assert_eq!(
            extract_huffman_key(&seq),
            Some((permute34(0b100), 33, false))
        );
        assert_eq!(extract_huffman_key(&seq[..32]), None);

        let mut split = vec![0u8; 33];
        split.push(1); // Only the leading bit of A fits.
        assert_eq!(extract_huffman_key(&split), Some((permute34(1), 33, true)));
    }
    #[test]
    fn split_terminal_dependency_changes_lookup_beyond_the_matched_span() {
        let first = |raw: &[u8]| {
            let symbols: Vec<_> = raw
                .iter()
                .map(|&b| huff_sym_from_ascii(SearchSpace::C2t, b))
                .collect();
            let mut keys = Vec::new();
            for_each_syncmer_key(&symbols, symbols.len(), |k| keys.push(k));
            keys[0]
        };
        // Sixteen A/G symbols, then T: 33 bits. Only the first bit of A fits.
        let mut raw = *b"GGAAAGAGGAGAAGGATA";
        let key = first(&raw);
        assert_eq!(
            (key.start, key.matched_bp, key.dependency_end()),
            (0, 17, 18)
        );
        raw[key.start + usize::from(key.matched_bp)] = b'T';
        let changed = first(&raw);
        assert_ne!(key.permuted, changed.permuted);
        assert_eq!((changed.matched_bp, changed.dependency_end()), (18, 18));
    }

    // Only the pages for the tested directory pair and postings are touched.
    fn synthetic(g: MethGeometry, rows: &[(u32, u64)]) -> MethIndex {
        let mut bytes = MmapOptions::new()
            .len(g.payload_size(rows.len() as u64).unwrap())
            .map_anon()
            .unwrap();
        let ow = usize::from(g.offset_width);
        let tw = usize::from(g.tag_width);
        let cw = usize::from(g.coord_width);
        // Bucket 1 starts at an unaligned directory pair for 32-bit offsets.
        put(&mut bytes[HEADER_BYTES + 2 * ow..], ow, rows.len() as u64);
        let postings = &mut bytes[HEADER_BYTES + g.directory_bytes()..];
        for (&(tag, coord), record) in rows.iter().zip(postings.chunks_exact_mut(tw + cw)) {
            write_uint(record, tw, tag.into());
            write_uint(&mut record[tw..], cw, coord);
        }
        MethIndex {
            mapped: bytes.make_read_only().unwrap(),
            space: SearchSpace::C2t,
            geometry: g,
            posting_count: rows.len() as u64,
        }
    }

    #[test]
    #[cfg(target_arch = "x86_64")]
    fn compact_simd_matches_scalar_at_unaligned_bucket_edges() {
        if !is_x86_feature_detected!("sse2") {
            return;
        }
        // Deliberately put matching bytes in coordinates, and repeat tags
        // across both SIMD groups and cache lines. No padding at the end.
        for offset in [0, 1, 7, 15] {
            for count in 0..=64 {
                let mut storage = vec![0u8; offset + count * 5];
                let rows = storage[offset..].as_chunks_mut::<5>().0;
                for (i, row) in rows.iter_mut().enumerate() {
                    let tag = match i {
                        0 => 0,
                        1..=2 => 17,
                        3..=16 => 128,
                        17..=52 => 129 + (i - 17) as u8 * 3,
                        _ => 255,
                    };
                    *row = [tag, 0, 128, 255, i as u8];
                }
                for target in 0..=u8::MAX {
                    let lo = rows.partition_point(|r| r[0] < target);
                    let hi = rows.partition_point(|r| r[0] <= target);
                    // SAFETY: SSE2 support was checked above.
                    let run = unsafe { compact_run_sse2(rows, target) };
                    assert_eq!(run, lo..hi, "offset={offset} count={count} target={target}");
                }
            }
        }
    }

    #[test]
    fn compact_and_generic_tag_runs_equal_a_brute_force_scan() {
        for size in [0, 1, 2, 12, 32, 33, 257] {
            let rows: Vec<_> = (0..size)
                .map(|i| {
                    let tag = if i == size - 1 {
                        255
                    } else if i == 0 {
                        1
                    } else {
                        73
                    };
                    (tag, 0x8123_0000 + i as u64)
                })
                .collect();
            for bases in [10_000, 10_000_000, 3_100_000_000, 20_000_000_000] {
                let g = MethGeometry::new(bases);
                let index = synthetic(g, &rows);
                let key = 1 << (34 - g.dir_bits);
                index.prefetch_dir(key);
                let bucket = index.bucket_range(key);
                assert_eq!(bucket, 0..rows.len());
                index.prefetch_bucket(&bucket);
                for tag in 0..=255 {
                    let expected: Vec<_> =
                        rows.iter().filter(|r| r.0 == tag).map(|r| r.1).collect();
                    let exact = index.isolate_tag_range(bucket.clone(), tag);
                    assert_eq!(exact.len(), expected.len());
                    assert_eq!(index.iter_coords(exact).collect::<Vec<_>>(), expected);
                }
            }
        }
        let wide = synthetic(MethGeometry::new(20_000_000_000), &[(42, 1 << 33)]);
        assert_eq!(wide.coord_at(0), 1 << 33);
    }

    #[test]
    fn bounded_intersections_match_cartesian_pairs_and_signal_truncation() {
        let cases = [
            (vec![1, 1, 3, 8, 12, 40], vec![0, 0, 2, 4, 7, 11, 39]),
            (vec![5, 111, 300, 4001, 6000], (0..5000).collect()),
            ((0..5000).collect(), vec![0, 220, 4998]),
            (vec![3, 5, 7], vec![1, 3, 5]),
            (vec![], vec![3]),
        ];
        for (a, b) in cases {
            let rows: Vec<_> = a
                .iter()
                .map(|&x| (1, x))
                .chain(b.iter().map(|&x| (2, x)))
                .collect();
            let index = synthetic(MethGeometry::new(100_000), &rows);
            let left = TagRun {
                range: 0..a.len(),
                read_offset: 8,
            };
            let right = TagRun {
                range: a.len()..rows.len(),
                read_offset: 7,
            };
            let mut oracle = Vec::new();
            for &x in &a {
                for &y in &b {
                    if x as i64 - 8 == y as i64 - 7 {
                        oracle.push(x as i64 - 8);
                    }
                }
            }
            oracle.dedup();
            let run = |budget, cap| {
                let mut hits = vec![];
                let (n, exhausted) =
                    index.intersect_tag_runs(left.clone(), right.clone(), budget, cap, |x| {
                        hits.push(x)
                    });
                assert_eq!(n, hits.len());
                assert!(oracle.starts_with(&hits));
                if !exhausted {
                    assert_eq!(hits, oracle);
                }
                exhausted
            };
            assert!(!run(256, usize::MAX)); // A linear scan cannot reach the late skewed hits.
            if !a.is_empty() && !b.is_empty() {
                assert!(run(1, usize::MAX));
                assert!(run(256, 0));
            }
            if oracle.len() > 1 {
                assert!(run(256, 1));
            }
            for budget in 0..80 {
                run(budget, 2);
            }
        }
    }
}
