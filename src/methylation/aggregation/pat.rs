//! Optional wgbstools PAT: global CpG ranks on the forward reference, one
//! pattern per confirmed molecule, sorted and counted before BGZF publication.

use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use noodles_core::Position;
use noodles_csi::{
    self as csi,
    binning_index::{
        index::{
            header::{Builder, ReferenceSequenceNames},
            reference_sequence::index::BinnedIndex,
        },
        Indexer,
    },
};

use crate::output::bgzf::{
    acquire_worker_memory, workers_for_background_threads, BgzfWriter, PendingIndexQueue,
};
use crate::reference::{CanonicalReference, ContigRecord, CpgScan, RANK_BLOCK};
use crate::runtime::digest::Sha256Writer;
use crate::runtime::external_sort::{
    ExternalSortConfig, ExternalSorter, SortEncoder, SortRecordCodec, SpillDiskTracker,
};
use crate::runtime::memory::{MemoryBudget, MemoryCredit};

pub(super) const MAX_PATTERN_CPGS: usize = 4096;
const INDEX_MIN_SHIFT: u8 = 12;
// A depth of ten consumes 30 bits of path in CSI's 32-bit bin IDs.
const INDEX_MAX_DEPTH: u8 = 10;
const PAT_IO_BUFFER_BYTES: usize = 64 * 1024;

type PatSorter<'a> = ExternalSorter<'a, PatternRow, PatternCodec>;

pub(super) struct PatOutput<'a> {
    rank: CpgRank<'a>,
    sorter: PatSorter<'a>,
    memory: &'a MemoryBudget,
    path: PathBuf,
    compression_level: u32,
    molecules: u64,
    skipped_long: u64,
}

#[derive(Debug, Clone)]
pub(crate) struct PatStats {
    pub(crate) path: PathBuf,
    pub(crate) index_path: PathBuf,
    pub(crate) path_sha256: [u8; 32],
    pub(crate) index_sha256: [u8; 32],
    pub(crate) molecules: u64,
    pub(crate) patterns: u64,
    pub(crate) skipped_long: u64,
}

impl<'a> PatOutput<'a> {
    pub(super) fn new(
        reference: &'a CanonicalReference,
        path: PathBuf,
        compression_level: u32,
        config: &ExternalSortConfig,
        memory: &'a MemoryBudget,
        spill: &'a SpillDiskTracker,
    ) -> Result<Self, String> {
        Ok(Self {
            rank: CpgRank::build(reference, memory)?,
            sorter: ExternalSorter::new(PatternCodec, config, memory, spill)
                .map_err(|e| e.to_string())?,
            memory,
            path,
            compression_level,
            molecules: 0,
            skipped_long: 0,
        })
    }

    /// Coordinates are canonical forward C positions, sorted and deduplicated
    /// on this contig by the caller. The assigned span controls the length
    /// limit. Only dots between called CpGs go into the output pattern.
    pub(super) fn push_molecule(&mut self, contig: u64, calls: &[(u64, u8)]) -> Result<(), String> {
        if !calls.iter().any(|&(_, base)| base != b'.') {
            return Ok(());
        }
        let (&(first, base), remaining) = calls.split_first().expect("informative call exists");
        let (contig_record, prefixes) = self.rank.contig(contig)?;
        let start = self.rank.position(contig_record, prefixes, first, None)?;
        let mut pattern = vec![base];
        let mut previous = (first, start);
        for &(coordinate, base) in remaining {
            if coordinate <= previous.0 {
                return Err("PAT calls are not strictly coordinate-sorted".into());
            }
            let site = self
                .rank
                .position(contig_record, prefixes, coordinate, Some(previous))?;
            let offset = site - start;
            if offset >= MAX_PATTERN_CPGS as u64 {
                self.skipped_long += 1;
                return Ok(());
            }
            pattern.resize(offset as usize, b'.');
            pattern.push(base);
            previous = (coordinate, site);
        }
        let first_called = pattern
            .iter()
            .position(|&base| base != b'.')
            .expect("informative call exists");
        let last_called = pattern
            .iter()
            .rposition(|&base| base != b'.')
            .expect("informative call exists");
        pattern.truncate(last_called + 1);
        if first_called > 0 {
            drop(pattern.drain(..first_called));
        }
        self.sorter
            .push(PatternRow {
                contig,
                start: start + first_called as u64,
                pattern,
            })
            .map_err(|e| e.to_string())?;
        self.molecules += 1;
        Ok(())
    }

    pub(super) fn finish(self, output_threads: usize) -> Result<PatStats, String> {
        let Self {
            rank,
            mut sorter,
            memory,
            path,
            compression_level,
            molecules,
            skipped_long,
        } = self;
        let reference = rank.reference;
        let depth = (0..=INDEX_MAX_DEPTH)
            .find(|depth| rank.total <= (1_u64 << (INDEX_MIN_SHIFT + 3 * depth)))
            .ok_or("PAT CpG ranks exceed the representable CSI range")?;
        let sink_bytes = pat_sink_bytes(reference, rank.total, depth, molecules)?;
        drop(rank);
        let _sink_credit = sorter
            .reserve_for_sink(sink_bytes)
            .map_err(|e| e.to_string())?;

        let index_path = path.with_extension("gz.csi");
        let pat_partial = partial_path(&path);
        let csi_partial = partial_path(&index_path);
        for existing in [&path, &index_path, &pat_partial, &csi_partial] {
            if existing.exists() {
                return Err(format!(
                    "refusing to replace existing PAT output {}",
                    existing.display()
                ));
            }
        }

        let desired_workers = workers_for_background_threads(output_threads.saturating_sub(1));
        let sort_headroom = sorter.spilled_finish_headroom_bytes();
        let (worker_count, _worker_credit) =
            acquire_worker_memory(memory, desired_workers, true, sort_headroom);

        let write_result = (|| -> Result<([u8; 32], [u8; 32], u64), String> {
            let pat_file =
                File::create_new(&pat_partial).map_err(|e| format!("create PAT: {e}"))?;
            let mut pat = BgzfWriter::new(
                BufWriter::with_capacity(PAT_IO_BUFFER_BYTES, Sha256Writer::new(pat_file)),
                compression_level,
                worker_count,
                true,
            )
            .map_err(|e| format!("create PAT BGZF: {e}"))?;
            let mut index = Indexer::<BinnedIndex>::new(INDEX_MIN_SHIFT, depth)
                .ok_or("invalid PAT CSI geometry")?;
            let mut pending_index = PendingIndexQueue::<(usize, Position)>::new();
            let mut names = ReferenceSequenceNames::new();
            let mut current_contig = None;
            let mut pending: Option<(PatternRow, u64)> = None;
            let mut row_buf = Vec::with_capacity(256);
            let mut patterns = 0;
            {
                let mut emit = |row: PatternRow, count: u64| -> Result<(), String> {
                    let (reference_sequence_id, name) = match current_contig {
                        Some((contig, id, name)) if contig == row.contig => (id, name),
                        _ => {
                            let name = reference
                                .contig_by_internal_id(row.contig)
                                .map_err(|e| e.to_string())?
                                .name
                                .as_str();
                            if name.starts_with('#') || name.contains(['\t', '\n', '\r', '\0']) {
                                return Err(format!(
                                    "reference contig name is not PAT-compatible: {name:?}"
                                ));
                            }
                            let id = names.len();
                            names.insert(name.into());
                            current_contig = Some((row.contig, id, name));
                            (id, name)
                        }
                    };
                    let pattern = std::str::from_utf8(&row.pattern).map_err(|e| e.to_string())?;
                    row_buf.clear();
                    writeln!(&mut row_buf, "{name}\t{}\t{pattern}\t{count}", row.start)
                        .map_err(|e| format!("format PAT: {e}"))?;
                    let start = pat.position();
                    pat.write_all(&row_buf)
                        .map_err(|e| format!("write PAT: {e}"))?;
                    let end = pat.position();
                    let site = usize::try_from(row.start)
                        .ok()
                        .and_then(Position::new)
                        .ok_or("PAT CpG rank exceeds platform position range")?;
                    pending_index.push(
                        &mut pat,
                        (reference_sequence_id, site),
                        start,
                        end,
                        |(ref_id, pos), chunk| {
                            index
                                .add_record(Some((ref_id, pos, pos, true)), chunk)
                                .map_err(|e| format!("update PAT CSI: {e}"))
                        },
                    )?;
                    patterns += 1;
                    Ok(())
                };
                sorter
                    .finish(|row| {
                        if let Some((previous, count)) = &mut pending {
                            if *previous == row {
                                *count = count.checked_add(1).ok_or("PAT count overflow")?;
                                return Ok(());
                            }
                        }
                        if let Some((previous, count)) = pending.replace((row, 1)) {
                            emit(previous, count)?;
                        }
                        Ok(())
                    })
                    .map_err(|e| e.to_string())?;
                if let Some((row, count)) = pending {
                    emit(row, count)?;
                }
            }
            pat.try_finish()
                .map_err(|e| format!("finish PAT BGZF: {e}"))?;
            pending_index.drain_all(
                &mut pat,
                |(ref_id, pos), chunk| {
                    index
                        .add_record(Some((ref_id, pos, pos, true)), chunk)
                        .map_err(|e| format!("update PAT CSI: {e}"))
                },
                || "failed to resolve final PAT CSI positions".to_owned(),
            )?;
            let path_sha256 = finish_file(pat.into_inner())?;
            let name_count = names.len();
            let header = Builder::gff()
                .set_start_position_index(1)
                .set_end_position_index(Some(1))
                .set_reference_sequence_names(names)
                .build();
            let index = index.set_header(header).build(name_count);
            let csi_file =
                File::create_new(&csi_partial).map_err(|e| format!("create PAT CSI: {e}"))?;
            let mut writer = csi::io::Writer::new(BufWriter::with_capacity(
                PAT_IO_BUFFER_BYTES,
                Sha256Writer::new(csi_file),
            ));
            writer
                .write_index(&index)
                .map_err(|e| format!("write PAT CSI: {e}"))?;
            let index_sha256 = finish_file(
                writer
                    .into_inner()
                    .finish()
                    .map_err(|e| format!("finish PAT CSI BGZF: {e}"))?,
            )?;
            Ok((path_sha256, index_sha256, patterns))
        })();

        let (path_sha256, index_sha256, patterns) = match write_result {
            Ok(result) => result,
            Err(error) => {
                // `pat` has been dropped above, joining any background threads before cleanup.
                let _ = fs::remove_file(&pat_partial);
                let _ = fs::remove_file(&csi_partial);
                return Err(error);
            }
        };

        if let Err(e) = fs::rename(&pat_partial, &path) {
            let _ = fs::remove_file(&pat_partial);
            let _ = fs::remove_file(&csi_partial);
            return Err(format!("publish PAT: {e}"));
        }
        if let Err(e) = fs::rename(&csi_partial, &index_path) {
            let _ = fs::remove_file(&csi_partial);
            return Err(format!("publish PAT CSI: {e}"));
        }

        Ok(PatStats {
            path,
            index_path,
            path_sha256,
            index_sha256,
            molecules,
            patterns,
            skipped_long,
        })
    }
}

fn pat_sink_bytes(
    reference: &CanonicalReference,
    cpg_count: u64,
    depth: u8,
    molecule_count: u64,
) -> Result<usize, String> {
    // PAT and CSI BGZF writers run sequentially. Include the compression
    // workspace, buffered I/O, pending pattern payloads and CSI metadata.
    const CODEC_BYTES: usize = 256 * 1024;
    const INDEX_ENTRY_BYTES: usize = 256;
    let contigs = reference.contigs();
    let contig_count = contigs.len() as u64;
    let mut entries = 0_u64;
    for level in 0..=depth {
        let span = 1_u64 << (INDEX_MIN_SHIFT + 3 * level);
        // Rank blocks are global, but each contig has its own bin namespace.
        // Every contig boundary can cause at most one extra entry per level.
        // Each emitted row can touch at most one point-index bin per level;
        // adjacent rows in a leaf bin merge into a single contiguous chunk.
        let bound = cpg_count
            .div_ceil(span)
            .saturating_add(contig_count)
            .min(molecule_count);
        entries = entries
            .checked_add(bound)
            .ok_or("PAT index entry reservation overflow")?;
    }
    let index_bytes = usize::try_from(entries)
        .ok()
        .and_then(|n| n.checked_mul(INDEX_ENTRY_BYTES))
        .ok_or("PAT index reservation exceeds the platform size")?;
    let header_bytes = if molecule_count == 0 {
        0
    } else {
        contigs.iter().try_fold(0_usize, |sum, contig| {
            sum.checked_add(INDEX_ENTRY_BYTES)
                .and_then(|n| n.checked_add(contig.name.len().saturating_mul(2)))
                .ok_or("PAT index header reservation overflow")
        })?
    };
    CODEC_BYTES
        .checked_add(index_bytes)
        .and_then(|n| n.checked_add(header_bytes))
        .ok_or_else(|| "PAT output memory reservation overflow".to_owned())
}

fn partial_path(path: &Path) -> PathBuf {
    let mut name = path.file_name().unwrap_or_default().to_os_string();
    name.push(".partial");
    path.with_file_name(name)
}

fn finish_file(output: BufWriter<Sha256Writer<File>>) -> Result<[u8; 32], String> {
    let output = output
        .into_inner()
        .map_err(|e| format!("flush PAT output: {e}"))?;
    output
        .get_ref()
        .sync_all()
        .map_err(|e| format!("sync PAT output: {e}"))?;
    Ok(output.digest())
}

/// A single rank checkpoint per block, indexed by small contig descriptors.
/// Never counts a C and G on opposite sides of a contig boundary.
struct CpgRank<'a> {
    reference: &'a CanonicalReference,
    // Offsets include a sentinel for the final contig.
    offsets: Vec<usize>,
    prefixes: Vec<u64>,
    total: u64,
    _memory: MemoryCredit,
}

impl<'a> CpgRank<'a> {
    fn build(reference: &'a CanonicalReference, budget: &MemoryBudget) -> Result<Self, String> {
        let count = reference
            .contigs()
            .iter()
            .try_fold(0_usize, |sum, contig| {
                usize::try_from(contig.base_length.div_ceil(RANK_BLOCK))
                    .ok()
                    .and_then(|n| sum.checked_add(n))
                    .ok_or("PAT rank checkpoint count overflow")
            })?;
        let offsets_len = reference
            .contigs()
            .len()
            .checked_add(1)
            .ok_or("PAT contig count overflow")?;
        let bytes = count
            .checked_mul(size_of::<u64>())
            .and_then(|n| {
                offsets_len
                    .checked_mul(size_of::<usize>())
                    .and_then(|m| n.checked_add(m))
            })
            .ok_or("PAT rank memory size overflow")?;
        let memory = budget
            .reserve_now(bytes)
            .map_err(|e| format!("PAT rank checkpoints: {e}"))?;
        let mut prefixes = Vec::new();
        prefixes
            .try_reserve_exact(count)
            .map_err(|e| e.to_string())?;
        let mut offsets = Vec::new();
        offsets
            .try_reserve_exact(offsets_len)
            .map_err(|e| e.to_string())?;
        let mut offset = 0;
        for contig in reference.contigs() {
            offsets.push(offset);
            offset += contig.base_length.div_ceil(RANK_BLOCK) as usize;
        }
        offsets.push(offset);
        let total = match reference
            .load_cpg_rank(count, &mut prefixes)
            .map_err(|e| e.to_string())?
        {
            Some(total) => total,
            None => {
                let mut scan = CpgScan::default();
                for contig in reference.contigs() {
                    scan.start_contig();
                    for pos in 0..contig.base_length {
                        let base = reference
                            .base_at(contig.base_offset + pos)
                            .map_err(|e| e.to_string())?;
                        if let Some(rank) = scan.push(base) {
                            prefixes.push(rank);
                        }
                    }
                }
                scan.total()
            }
        };
        Ok(Self {
            reference,
            offsets,
            prefixes,
            total,
            _memory: memory,
        })
    }

    fn contig(&self, id: u64) -> Result<(&ContigRecord, &[u64]), String> {
        let contig = self
            .reference
            .contig_by_internal_id(id)
            .map_err(|e| e.to_string())?;
        let id = id as usize;
        Ok((
            contig,
            &self.prefixes[self.offsets[id]..self.offsets[id + 1]],
        ))
    }

    fn position(
        &self,
        contig: &ContigRecord,
        prefixes: &[u64],
        position: u64,
        previous: Option<(u64, u64)>,
    ) -> Result<u64, String> {
        if position >= contig.base_length.saturating_sub(1) {
            return Err(format!(
                "PAT CpG is outside reference contig {}",
                contig.name
            ));
        }
        let base = |p| {
            self.reference
                .base_at(contig.base_offset + p)
                .map_err(|e| e.to_string())
        };
        let (mut p, mut rank) = previous
            .filter(|&(p, _)| p / RANK_BLOCK == position / RANK_BLOCK)
            .map_or_else(
                || {
                    (
                        position / RANK_BLOCK * RANK_BLOCK,
                        prefixes[(position / RANK_BLOCK) as usize],
                    )
                },
                |(p, rank)| (p + 1, rank),
            );
        let mut current = base(p)?;
        while p < position {
            let next = base(p + 1)?;
            rank += u64::from(current == b'C' && next == b'G');
            p += 1;
            current = next;
        }
        if current != b'C' || base(position + 1)? != b'G' {
            return Err(format!(
                "PAT coordinate {}:{position} is not a forward CpG",
                contig.name
            ));
        }
        let ordinal = rank + 1;
        if ordinal > self.total || previous.is_some_and(|(_, prior)| ordinal <= prior) {
            return Err(format!(
                "inconsistent PAT CpG rank for {}:{position}; rebuild the reference with `citlali prepare`",
                contig.name
            ));
        }
        Ok(ordinal)
    }
}

#[derive(PartialEq, Eq)]
struct PatternRow {
    contig: u64,
    start: u64,
    pattern: Vec<u8>,
}
struct PatternCodec;

impl SortRecordCodec<PatternRow> for PatternCodec {
    fn encode_sort_key(
        &self,
        row: &PatternRow,
        out: &mut SortEncoder<'_>,
    ) -> Result<(), postcard::Error> {
        out.extend(&row.contig.to_be_bytes())?;
        out.extend(&row.start.to_be_bytes())?;
        out.extend(&row.pattern)
    }

    fn encode_record(
        &self,
        _row: &PatternRow,
        _out: &mut SortEncoder<'_>,
    ) -> Result<(), postcard::Error> {
        Ok(())
    }

    fn record_is_sort_key(&self) -> bool {
        true
    }

    fn decode_record(&self, bytes: &[u8]) -> Result<PatternRow, String> {
        if bytes.len() <= 16 || bytes.len() > 16 + MAX_PATTERN_CPGS {
            return Err("invalid PAT spill row length".into());
        }
        let pattern = &bytes[16..];
        if !matches!(pattern.first(), Some(b'C' | b'T'))
            || !matches!(pattern.last(), Some(b'C' | b'T'))
            || !pattern.iter().all(|b| matches!(b, b'C' | b'T' | b'.'))
        {
            return Err("invalid PAT spill pattern".into());
        }
        Ok(PatternRow {
            contig: u64::from_be_bytes(bytes[..8].try_into().unwrap()),
            start: u64::from_be_bytes(bytes[8..16].try_into().unwrap()),
            pattern: pattern.to_vec(),
        })
    }
}

#[cfg(test)]
mod tests {
    use noodles_bgzf as bgzf;
    use noodles_csi::BinningIndex as _;
    use std::io::{BufRead, Read};

    use super::*;

    #[test]
    fn ranks_patterns_and_index_are_stable_across_spill() {
        let temp = tempfile::tempdir().unwrap();
        let dir = temp.path();
        let fasta = dir.join("test.fa");
        let artifact = dir.join("ref");
        // The first CpG crosses a rank-block boundary, the last C does not
        // pair with the first G of the next contig, and ambiguous bases do
        // not create extra ranks.
        let first = format!("{}CGNCGCGC", "A".repeat(RANK_BLOCK as usize - 1));
        std::fs::write(&fasta, format!(">chrZ\n{first}\n>chrA\nGCGncg\n")).unwrap();
        crate::reference::test_support::prepare_reference_base(&fasta, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let prepared = dir.join("meth_ref");
        crate::reference::prepare_reference_with_components(
            &fasta,
            &prepared,
            &crate::reference::PrepareResourceRequest::default(),
            crate::reference::PrepareComponents::Meth,
        )
        .unwrap();
        let cached = CanonicalReference::open(&prepared).unwrap();
        assert_eq!(reference.reference_id(), cached.reference_id());
        assert_eq!(reference.contigs()[0].name, "chrZ");
        let memory = MemoryBudget::new(1024 * 1024).unwrap();
        let mut digests = Vec::new();

        for (name, divisor, reference) in [
            ("ram", 2, &reference),
            ("spill", 1024 * 1024, &reference),
            ("cached", 2, &cached),
        ] {
            let spill = SpillDiskTracker::new();
            let config = ExternalSortConfig {
                temp_root: dir.to_owned(),
                run_budget_divisor: divisor,
                merge_fan_in: 2,
            };
            let path = dir.join(format!("{name}.pat.gz"));
            let mut output = PatOutput::new(reference, path, 6, &config, &memory, &spill).unwrap();
            output.push_molecule(1, &[(1, b'T'), (4, b'C')]).unwrap();
            for _ in 0..2 {
                output
                    .push_molecule(0, &[(511, b'C'), (514, b'.'), (516, b'T')])
                    .unwrap();
            }
            output
                .push_molecule(0, &[(511, b'.'), (514, b'C'), (516, b'.')])
                .unwrap();
            output.push_molecule(0, &[(514, b'C')]).unwrap();
            output.push_molecule(0, &[(514, b'.')]).unwrap();
            let stats = output.finish(1).unwrap();
            assert_eq!(
                (stats.molecules, stats.patterns, stats.skipped_long),
                (5, 3, 0)
            );
            let mut pat = String::new();
            bgzf::io::Reader::new(File::open(&stats.path).unwrap())
                .read_to_string(&mut pat)
                .unwrap();
            assert_eq!(pat, "chrZ\t1\tC.T\t2\nchrZ\t2\tC\t2\nchrA\t4\tTC\t1\n");
            let index = csi::io::Reader::new(File::open(stats.index_path).unwrap())
                .read_index()
                .unwrap();
            let header = index.header().unwrap();
            assert_eq!(header.start_position_index(), 1);
            // Noodles normalizes an explicit end column equal to start to None.
            assert_eq!(header.end_position_index(), None);
            assert_eq!(index.min_shift(), INDEX_MIN_SHIFT);
            assert_eq!(header.reference_sequence_names().len(), 2);

            let mut indexed = csi::io::IndexedReader::new(File::open(&stats.path).unwrap(), index);
            let region = "chrZ:1-1".parse().unwrap();
            let rows: Vec<_> = indexed
                .query(&region)
                .unwrap()
                .map(|row| row.unwrap().as_ref().to_owned())
                .collect();
            assert_eq!(rows, ["chrZ\t1\tC.T\t2"]);
            let region = "chrZ:2-2".parse().unwrap();
            let rows: Vec<_> = indexed
                .query(&region)
                .unwrap()
                .map(|row| row.unwrap().as_ref().to_owned())
                .collect();
            assert_eq!(rows, ["chrZ\t2\tC\t2"]);
            assert_eq!(spill.high_water_bytes() > 0, name == "spill");
            digests.push((stats.path_sha256, stats.index_sha256));
        }
        assert_eq!(digests[0], digests[1]);
        assert_eq!(digests[0], digests[2]);

        let rank = prepared.join("reference/cpg-rank.bin");
        let original = std::fs::read(&rank).unwrap();
        // Each LE u64 is a checkpoint except the last, which is the total.
        let words = original.as_chunks::<8>();
        assert!(words.1.is_empty());
        assert_eq!(
            words
                .0
                .iter()
                .copied()
                .map(u64::from_le_bytes)
                .collect::<Vec<_>>(),
            [0, 1, 3, 5]
        );
        let mut unordered = original.clone();
        unordered[8..16].copy_from_slice(&4_u64.to_le_bytes());
        std::fs::write(&rank, unordered).unwrap();
        assert!(
            matches!(CpgRank::build(&cached, &memory), Err(e) if e.contains("checkpoints or total"))
        );
        // A stale cache can pass the structural checks but still assign
        // the same ordinal to two different CpGs across a block boundary.
        let mut stale = original.clone();
        stale[8..16].copy_from_slice(&0_u64.to_le_bytes());
        std::fs::write(&rank, &stale).unwrap();
        let checked = CpgRank::build(&cached, &memory).unwrap();
        let (ctg, prefixes) = checked.contig(0).unwrap();
        let first = checked.position(ctg, prefixes, 511, None).unwrap();
        assert!(
            matches!(checked.position(ctg, prefixes, 514, Some((511, first))), Err(e) if e.contains("citlali prepare"))
        );
        drop(checked);

        // A plausible but too-small total is likewise detected at use.
        let mut low_total = original.clone();
        let total_offset = low_total.len() - 8;
        low_total[total_offset..].copy_from_slice(&3_u64.to_le_bytes());
        std::fs::write(&rank, low_total).unwrap();
        let checked = CpgRank::build(&cached, &memory).unwrap();
        let (ctg, prefixes) = checked.contig(1).unwrap();
        assert!(
            matches!(checked.position(ctg, prefixes, 1, None), Err(e) if e.contains("citlali prepare"))
        );
        drop(checked);

        for n in [original.len() - 1, original.len() - 8] {
            std::fs::write(&rank, &original[..n]).unwrap();
            assert!(
                matches!(CpgRank::build(&cached, &memory), Err(e) if e.contains("byte count mismatch"))
            );
        }
        std::fs::remove_file(&rank).unwrap();
        assert!(CpgRank::build(&cached, &memory).is_ok());
    }

    #[test]
    fn trimming_moves_the_pat_start_to_the_next_csi_bin() {
        let temp = tempfile::tempdir().unwrap();
        let dir = temp.path();
        let fasta = dir.join("test.fa");
        let artifact = dir.join("ref");
        let old_start = 1_usize << INDEX_MIN_SHIFT;
        fs::write(&fasta, format!(">chr1\n{}\n", "CG".repeat(old_start + 3))).unwrap();
        crate::reference::test_support::prepare_reference_base(&fasta, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let memory = MemoryBudget::new(1024 * 1024).unwrap();
        let spill = SpillDiskTracker::new();
        let config = ExternalSortConfig {
            temp_root: dir.to_owned(),
            run_budget_divisor: 2,
            merge_fan_in: 2,
        };
        let path = dir.join("test.pat.gz");
        let mut output = PatOutput::new(&reference, path, 6, &config, &memory, &spill).unwrap();
        let coordinate = 2 * old_start as u64;
        output
            .push_molecule(
                0,
                &[
                    (coordinate - 2, b'.'),
                    (coordinate, b'C'),
                    (coordinate + 2, b'.'),
                ],
            )
            .unwrap();
        let stats = output.finish(1).unwrap();
        let index = csi::fs::read(&stats.index_path).unwrap();
        let mut indexed = csi::io::IndexedReader::new(File::open(&stats.path).unwrap(), index);
        let region = format!("chr1:{old_start}-{old_start}").parse().unwrap();
        assert!(indexed.query(&region).unwrap().next().is_none());
        let start = old_start + 1;
        let region = format!("chr1:{start}-{start}").parse().unwrap();
        let rows: Vec<_> = indexed
            .query(&region)
            .unwrap()
            .map(|row| row.unwrap().as_ref().to_owned())
            .collect();
        assert_eq!(rows, [format!("chr1\t{start}\tC\t1")]);
    }

    #[test]
    fn overlong_patterns_are_omitted_not_split() {
        let temp = tempfile::tempdir().unwrap();
        let dir = temp.path();
        let fasta = dir.join("test.fa");
        let artifact = dir.join("ref");
        std::fs::write(
            &fasta,
            format!(">chr1\n{}\n", "CG".repeat(MAX_PATTERN_CPGS + 1)),
        )
        .unwrap();
        crate::reference::test_support::prepare_reference_base(&fasta, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let memory = MemoryBudget::new(1024 * 1024).unwrap();
        let spill = SpillDiskTracker::new();
        let config = ExternalSortConfig {
            temp_root: dir.to_owned(),
            run_budget_divisor: 2,
            merge_fan_in: 2,
        };
        let mut output = PatOutput::new(
            &reference,
            dir.join("test.pat.gz"),
            6,
            &config,
            &memory,
            &spill,
        )
        .unwrap();
        let last = 2 * MAX_PATTERN_CPGS as u64;
        output.push_molecule(0, &[(0, b'C'), (last, b'T')]).unwrap();
        // Removing edge dots does not admit an overlong assigned span.
        output.push_molecule(0, &[(0, b'.'), (last, b'T')]).unwrap();
        output.push_molecule(0, &[(0, b'C'), (last, b'.')]).unwrap();
        let stats = output.finish(1).unwrap();
        assert_eq!(
            (stats.molecules, stats.patterns, stats.skipped_long),
            (0, 0, 3)
        );
        let mut pat = String::new();
        bgzf::io::Reader::new(File::open(stats.path).unwrap())
            .read_to_string(&mut pat)
            .unwrap();
        assert!(pat.is_empty());
        let index = csi::io::Reader::new(File::open(stats.index_path).unwrap())
            .read_index()
            .unwrap();
        assert!(index
            .header()
            .unwrap()
            .reference_sequence_names()
            .is_empty());
    }

    #[test]
    fn multithreaded_pat_matches_single_threaded_and_cleans_up_on_error() {
        let temp = tempfile::tempdir().unwrap();
        let dir = temp.path();
        let fasta = dir.join("test.fa");
        let artifact = dir.join("ref");
        // Create 4,000 CpGs so PAT spans multiple BGZF blocks when written with patterns.
        std::fs::write(&fasta, format!(">chr1\n{}\n", "CG".repeat(4000))).unwrap();
        crate::reference::test_support::prepare_reference_base(&fasta, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let memory = MemoryBudget::new(64 * 1024 * 1024).unwrap();
        let spill = SpillDiskTracker::new();
        let config = ExternalSortConfig {
            temp_root: dir.to_owned(),
            run_budget_divisor: 2,
            merge_fan_in: 2,
        };

        let mut results = Vec::new();
        for threads in [1_usize, 4] {
            let path = dir.join(format!("t{threads}.pat.gz"));
            let mut output = PatOutput::new(&reference, path, 6, &config, &memory, &spill).unwrap();
            for i in 0..3800_u64 {
                let c0 = i * 2;
                let c1 = (i + 1) * 2;
                let c2 = (i + 10) * 2;
                output
                    .push_molecule(
                        0,
                        &[
                            (c0, if i % 2 == 0 { b'C' } else { b'T' }),
                            (c1, b'C'),
                            (c2, b'T'),
                        ],
                    )
                    .unwrap();
            }
            let stats = output.finish(threads).unwrap();
            assert_eq!(stats.patterns, 3800);
            results.push((
                std::fs::read(&stats.path).unwrap(),
                std::fs::read(&stats.index_path).unwrap(),
                stats,
            ));
        }

        assert_eq!(results[0].0, results[1].0);
        assert_eq!(results[0].1, results[1].1);
        assert_eq!(results[0].2.path_sha256, results[1].2.path_sha256);
        assert_eq!(results[0].2.index_sha256, results[1].2.index_sha256);
        assert_eq!(memory.snapshot().current_bytes, 0);

        // Locate a physical BGZF boundary, then compare a query spanning it and
        // a query with no starts to the actual rows from a sequential scan.
        let stats = &results[1].2;
        let mut scan = bgzf::io::Reader::new(File::open(&stats.path).unwrap());
        let mut rows = Vec::new();
        let mut boundary = None;
        let mut line = String::new();
        while scan.read_line(&mut line).unwrap() != 0 {
            rows.push(line.trim_end().to_owned());
            if scan.virtual_position().compressed() != 0 {
                boundary.get_or_insert(rows.len());
            }
            line.clear();
        }
        let boundary = boundary.expect("fixture must cross a BGZF block boundary");
        assert!(boundary > 1 && boundary < rows.len());
        let mut indexed = csi::io::IndexedReader::new(
            File::open(&stats.path).unwrap(),
            csi::fs::read(&stats.index_path).unwrap(),
        );
        // The fixture emits exactly one row at each 1-based start from 1 to 3800.
        for (first, last) in [(boundary - 1, boundary + 1), (3900, 3910)] {
            let region = format!("chr1:{first}-{last}").parse().unwrap();
            let actual: Vec<_> = indexed
                .query(&region)
                .unwrap()
                .map(|row| row.unwrap().as_ref().to_owned())
                .collect();
            assert_eq!(actual, rows.get(first - 1..last).unwrap_or_default());
        }

        // Verify failure cleanup: refusing existing output leaves no .partial files.
        let existing_path = results[1].2.path.clone();
        let output = PatOutput::new(
            &reference,
            existing_path.clone(),
            6,
            &config,
            &memory,
            &spill,
        )
        .unwrap();
        assert!(output.finish(4).is_err());
        assert!(!partial_path(&existing_path).exists());
        assert!(!partial_path(&existing_path.with_extension("gz.csi")).exists());
    }
}
