//! Optional wgbstools PAT: global CpG ranks on the forward reference, one
//! pattern per confirmed molecule, sorted and counted before BGZF publication.

use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::rc::Rc;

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

use super::cpg_counts::CpgRank;
use crate::output::bgzf::{
    workers_for_background_threads, workers_for_capacity, BgzfWriter, PendingIndexQueue,
};
use crate::reference::CanonicalReference;
use crate::runtime::external_sort::{
    ExternalSortConfig, ExternalSorter, SortEncoder, SortRecordCodec, SpillDiskTracker,
};
use crate::runtime::memory::Capacity;

pub(super) const MAX_PATTERN_CPGS: usize = 4096;
const INDEX_MIN_SHIFT: u8 = 12;
// A depth of ten consumes 30 bits of path in CSI's 32-bit bin IDs.
const INDEX_MAX_DEPTH: u8 = 10;
const PAT_IO_BUFFER_BYTES: usize = 8 * 1024;

type PatSorter<'a> = ExternalSorter<'a, PatternRow, PatternCodec>;

pub(super) struct PatOutput<'a> {
    /// Shared with the CpG counts.
    pub(super) rank: Rc<CpgRank<'a>>,
    sorter: PatSorter<'a>,
    output: Capacity,
    path: PathBuf,
    compression_level: u32,
    molecules: u64,
    skipped_long: u64,
}

#[derive(Debug, Clone)]
pub(crate) struct PatStats {
    pub(crate) path: PathBuf,
    pub(crate) index_path: PathBuf,
    pub(crate) molecules: u64,
    pub(crate) patterns: u64,
    pub(crate) skipped_long: u64,
}

/// Build one pattern as calls arrive in canonical forward order. The
/// array reducer already has the global ordinal of every CpG it counts.
#[derive(Default)]
pub(super) struct Pattern {
    start: u64,
    previous: u64,
    bases: Vec<u8>,
    skipped: bool,
}

impl Pattern {
    pub(super) fn add(&mut self, coordinate: u64, ordinal: u64, base: u8) -> Result<(), String> {
        if self.skipped {
            return Ok(());
        }
        if self.bases.is_empty() {
            self.start = ordinal;
        } else if coordinate <= self.previous {
            return Err("PAT calls are not strictly coordinate-sorted".into());
        }
        // CpgRank checks that each ordinal lies in its own block's
        // range. Those ranges are ordered, as are positions within a block.
        let offset = ordinal - self.start;
        if offset >= MAX_PATTERN_CPGS as u64 {
            self.skipped = true;
            return Ok(());
        }
        self.bases.resize(offset as usize, b'.');
        self.bases.push(base);
        self.previous = coordinate;
        Ok(())
    }
}

impl<'a> PatOutput<'a> {
    pub(super) fn new(
        reference: &'a CanonicalReference,
        path: PathBuf,
        compression_level: u32,
        config: &ExternalSortConfig,
        memory: &Capacity,
        spill: &'a SpillDiskTracker,
    ) -> Result<Self, String> {
        let rank = Rc::new(CpgRank::build(reference, memory)?);
        let sorting = memory.after(CpgRank::bytes(reference))?;
        Ok(Self {
            rank,
            sorter: ExternalSorter::new(PatternCodec, config, &sorting, spill)
                .map_err(|e| e.to_string())?,
            output: *memory,
            path,
            compression_level,
            molecules: 0,
            skipped_long: 0,
        })
    }

    pub(super) fn set_output_capacity(&mut self, output: Capacity) {
        self.output = output;
    }

    /// Called CpGs in canonical forward coordinates, sorted and deduplicated
    /// on this contig by the caller. Only gaps between calls become dots.
    pub(super) fn push_molecule(
        &mut self,
        contig: u64,
        calls: impl IntoIterator<Item = (u64, u8)>,
    ) -> Result<(), String> {
        let mut pattern = Pattern::default();
        for (coordinate, base) in calls {
            pattern.add(coordinate, self.rank.ordinal(contig, coordinate)?, base)?;
            if pattern.skipped {
                break;
            }
        }
        self.push_pattern(contig, pattern)
    }

    pub(super) fn push_pattern(&mut self, contig: u64, pattern: Pattern) -> Result<(), String> {
        if pattern.skipped {
            self.skipped_long += 1;
            return Ok(());
        }
        if pattern.bases.is_empty() {
            return Ok(());
        }
        self.sorter
            .push(PatternRow {
                contig,
                // PAT counts CpGs from one.
                start: pattern.start + 1,
                pattern: pattern.bases,
            })
            .map_err(|e| e.to_string())?;
        self.molecules += 1;
        Ok(())
    }

    pub(super) fn finish(self, output_threads: usize) -> Result<PatStats, String> {
        let Self {
            rank,
            sorter,
            output,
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
        // The CpG counts were dropped before, so this releases the checkpoints.
        drop(rank);
        output
            .check(sink_bytes)
            .map_err(|e| format!("PAT index: {e}"))?;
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
        let worker_count =
            workers_for_capacity(output.limit_bytes() - sink_bytes, desired_workers, true);
        let mut created = [false; 2];
        let write_result = (|| -> Result<u64, String> {
            let pat_file =
                File::create_new(&pat_partial).map_err(|e| format!("create PAT: {e}"))?;
            created[0] = true;
            let mut pat = BgzfWriter::new(
                BufWriter::with_capacity(PAT_IO_BUFFER_BYTES, pat_file),
                compression_level,
                worker_count,
                true,
            )
            .map_err(|e| format!("create PAT BGZF: {e}"))?;
            let mut index = Indexer::<BinnedIndex>::new(INDEX_MIN_SHIFT, depth)
                .ok_or("invalid PAT CSI geometry")?;
            let mut pending_index = PendingIndexQueue::<(usize, Position)>::new(worker_count)
                .map_err(|e| format!("reserve PAT index queue: {e}"))?;
            let mut names = ReferenceSequenceNames::new();
            let mut current_contig = None;
            // The full sort key identifies one PAT row. Only a distinct
            // pattern needs to survive the merge callback.
            let mut pending = Vec::new();
            pending
                .try_reserve_exact(16 + MAX_PATTERN_CPGS)
                .map_err(|e| e.to_string())?;
            let mut count = 0_u64;
            let mut patterns = 0;
            {
                let mut emit = |key: &[u8], count: u64| -> Result<(), String> {
                    let (contig_id, rank, pattern) = decode_pattern(key)?;
                    let (reference_sequence_id, name) = match current_contig {
                        Some((contig, id, name)) if contig == contig_id => (id, name),
                        _ => {
                            let name = reference
                                .contig_by_internal_id(contig_id)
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
                            current_contig = Some((contig_id, id, name));
                            (id, name)
                        }
                    };
                    let start = pat.position();
                    write!(pat, "{name}\t{rank}\t")
                        .and_then(|()| pat.write_all(pattern))
                        .and_then(|()| writeln!(pat, "\t{count}"))
                        .map_err(|e| format!("write PAT: {e}"))?;
                    let end = pat.position();
                    let site = usize::try_from(rank)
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
                        || "PAT index queue full".to_owned(),
                    )?;
                    patterns += 1;
                    Ok(())
                };
                sorter
                    .finish_borrowed(|key, _, _| {
                        if key.len() > 16 + MAX_PATTERN_CPGS {
                            return Err("invalid PAT spill row length".into());
                        }
                        if count != 0 && pending == key {
                            count = count.checked_add(1).ok_or("PAT count overflow")?;
                            return Ok(());
                        }
                        if count != 0 {
                            emit(&pending, count)?;
                        }
                        pending.clear();
                        pending.extend_from_slice(key);
                        count = 1;
                        Ok(())
                    })
                    .map_err(|e| e.to_string())?;
                if count != 0 {
                    emit(&pending, count)?;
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
            finish_file(pat.into_inner())?;
            let name_count = names.len();
            let header = Builder::gff()
                .set_start_position_index(1)
                .set_end_position_index(Some(1))
                .set_reference_sequence_names(names)
                .build();
            let index = index.set_header(header).build(name_count);
            let csi_file =
                File::create_new(&csi_partial).map_err(|e| format!("create PAT CSI: {e}"))?;
            created[1] = true;
            let mut writer =
                csi::io::Writer::new(BufWriter::with_capacity(PAT_IO_BUFFER_BYTES, csi_file));
            writer
                .write_index(&index)
                .map_err(|e| format!("write PAT CSI: {e}"))?;
            finish_file(
                writer
                    .into_inner()
                    .finish()
                    .map_err(|e| format!("finish PAT CSI BGZF: {e}"))?,
            )?;
            Ok(patterns)
        })();

        let patterns = match write_result {
            Ok(result) => result,
            Err(error) => {
                // `pat` has been dropped above, joining any background threads before cleanup.
                for (owned, file) in created.into_iter().zip([&pat_partial, &csi_partial]) {
                    if owned {
                        let _ = fs::remove_file(file);
                    }
                }
                return Err(error);
            }
        };

        if let Err(e) = crate::runtime::publish::move_exclusive(&pat_partial, &path) {
            let _ = fs::remove_file(&pat_partial);
            let _ = fs::remove_file(&csi_partial);
            return Err(format!("publish PAT: {e}"));
        }
        if let Err(e) = crate::runtime::publish::move_exclusive(&csi_partial, &index_path) {
            let _ = fs::remove_file(&csi_partial);
            return Err(format!("publish PAT CSI: {e}"));
        }

        Ok(PatStats {
            path,
            index_path,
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
    const CODEC_BYTES: usize =
        crate::output::bgzf::SERIAL_BGZF + PAT_IO_BUFFER_BYTES + 4 * MAX_PATTERN_CPGS;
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

fn finish_file(output: BufWriter<File>) -> Result<(), String> {
    let output = output
        .into_inner()
        .map_err(|e| format!("flush PAT output: {e}"))?;
    output
        .sync_all()
        .map_err(|e| format!("sync PAT output: {e}"))
}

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
}

/// Decode each distinct key once, borrowing the pattern until it is written.
fn decode_pattern(bytes: &[u8]) -> Result<(u64, u64, &[u8]), String> {
    let Some((contig, rest)) = bytes.split_first_chunk::<8>() else {
        return Err("invalid PAT spill row length".into());
    };
    let Some((start, pattern)) = rest.split_first_chunk::<8>() else {
        return Err("invalid PAT spill row length".into());
    };
    if !matches!(pattern.first(), Some(b'C' | b'T'))
        || !matches!(pattern.last(), Some(b'C' | b'T'))
        || !pattern.iter().all(|b| matches!(b, b'C' | b'T' | b'.'))
    {
        return Err("invalid PAT spill pattern".into());
    }
    Ok((
        u64::from_be_bytes(*contig),
        u64::from_be_bytes(*start),
        pattern,
    ))
}

#[cfg(test)]
mod tests {
    use noodles_bgzf as bgzf;
    use noodles_csi::BinningIndex as _;
    use std::io::{BufRead, Read};

    use super::*;
    use crate::reference::RANK_BLOCK;

    #[test]
    fn invalid_patterns_are_rejected_before_writing() {
        for pattern in [&b""[..], b".C", b"T.", b"CNT", b"C\xffT"] {
            let mut key = vec![0; 16];
            key.extend_from_slice(pattern);
            assert!(decode_pattern(&key).is_err());
        }
        let mut pattern = Pattern::default();
        pattern.add(50, 3, b'C').unwrap();
        assert!(pattern.add(50, 3, b'T').is_err());
    }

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
        let memory = Capacity::new(1024 * 1024).unwrap();
        let mut files = Vec::new();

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
            output.push_molecule(1, [(1, b'T'), (4, b'C')]).unwrap();
            for _ in 0..2 {
                output.push_molecule(0, [(511, b'C'), (516, b'T')]).unwrap();
            }
            for _ in 0..2 {
                output.push_molecule(0, [(514, b'C')]).unwrap();
            }
            output.push_molecule(0, []).unwrap();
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
            let index = csi::io::Reader::new(File::open(&stats.index_path).unwrap())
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
            files.push((
                fs::read(stats.path).unwrap(),
                fs::read(stats.index_path).unwrap(),
            ));
        }
        assert_eq!(files[0], files[1]);
        assert_eq!(files[0], files[2]);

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
        let build = || CpgRank::build(&cached, &memory);
        assert!(matches!(build(), Err(e) if e.contains("checkpoints or total")));
        // A stale cache can pass the structural checks but still assign
        // the same ordinal to two different CpGs across a block boundary.
        // The bounds of the blocks expose it.
        let mut stale = original.clone();
        stale[8..16].copy_from_slice(&0_u64.to_le_bytes());
        std::fs::write(&rank, &stale).unwrap();
        assert!(
            matches!(build().unwrap().ordinal(0, 511), Err(e) if e.contains("citlali prepare"))
        );

        // A plausible but too-small total is likewise detected at use.
        let mut low_total = original.clone();
        let total_offset = low_total.len() - 8;
        low_total[total_offset..].copy_from_slice(&3_u64.to_le_bytes());
        std::fs::write(&rank, low_total).unwrap();
        assert!(matches!(build().unwrap().ordinal(1, 1), Err(e) if e.contains("citlali prepare")));

        for n in [original.len() - 1, original.len() - 8] {
            std::fs::write(&rank, &original[..n]).unwrap();
            assert!(matches!(build(), Err(e) if e.contains("byte count mismatch")));
        }
        std::fs::remove_file(&rank).unwrap();
        let rebuilt = build().unwrap();
        assert_eq!((&rebuilt.prefixes[..], rebuilt.total), (&[0, 1, 3][..], 5));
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
        let memory = Capacity::new(1024 * 1024).unwrap();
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
        output.push_molecule(0, [(0, b'C'), (last, b'T')]).unwrap();
        let stats = output.finish(1).unwrap();
        assert_eq!(
            (stats.molecules, stats.patterns, stats.skipped_long),
            (0, 0, 1)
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
        let memory = Capacity::new(64 * 1024 * 1024).unwrap();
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
                        [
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
        assert_eq!(spill.live_bytes(), 0);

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
