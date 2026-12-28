//! Optional reference-side CpG ordinal checkpoints, shared by all PAT runs.
use super::contract::CPG_RANK_PATH;
use super::error::{invalid, ReferenceError, Result};
use super::packing::{base_code, occupied, packed_word};
use std::fs::File;
use std::io::{BufWriter, Read, Seek, SeekFrom, Write};
use std::ops::Range;
use std::path::Path;

pub(crate) const RANK_BLOCK: u64 = 512;

/// One bit for each of the sixteen bases from `position` on that starts a CG.
/// The last base looks at the one after it.
fn cg_lanes(bases: &[u8], position: u64) -> u64 {
    const LANES: u64 = 0x1111_1111_1111_1111;
    let equals = |position, base| {
        let code = u64::from(base_code(base).expect("a base has a code"));
        !occupied(packed_word(bases, position) ^ (code * LANES)) & LANES
    };
    equals(position, b'C') & equals(position + 1, b'G')
}

/// The words that cover `range`: a position, and the lanes of the CGs that start
/// from it on and within the range. The G may lie just past the range.
fn cg_words(bases: &[u8], range: Range<u64>) -> impl Iterator<Item = (u64, u64)> + '_ {
    range.clone().step_by(16).map(move |position| {
        // The first base is in the highest nibble.
        let unused = 4 * (16 - (range.end - position).min(16));
        (position, cg_lanes(bases, position) >> unused << unused)
    })
}

pub(super) fn count_cpgs(bases: &[u8], range: Range<u64>) -> u64 {
    cg_words(bases, range)
        .map(|(_, lanes)| u64::from(lanes.count_ones()))
        .sum()
}

pub(super) fn cpg_positions(bases: &[u8], range: Range<u64>) -> impl Iterator<Item = u64> + '_ {
    cg_words(bases, range).flat_map(|(position, mut lanes)| {
        std::iter::from_fn(move || {
            let lane = lanes.checked_ilog2()?;
            lanes ^= 1 << lane;
            Some(position + u64::from(15 - lane / 4))
        })
    })
}

pub(super) struct RankWriter {
    out: BufWriter<File>,
    dictionary: BufWriter<File>,
    previous_total: u64,
    total: u64,
    previous_c: bool,
}

impl RankWriter {
    pub(super) fn create(root: &Path) -> Result<Self> {
        let out = BufWriter::new(File::create_new(root.join(CPG_RANK_PATH))?);
        let mut dictionary =
            BufWriter::new(File::create_new(root.join("reference/cpg-dictionary.tsv"))?);
        writeln!(dictionary, "contig\tcpg_count\tfirst_cpg")?;
        Ok(Self {
            out,
            dictionary,
            previous_total: 0,
            total: 0,
            previous_c: false,
        })
    }

    /// Input starts on a checkpoint boundary. The last block of a contig
    /// may be short. Count a CG spanning a boundary before writing that rank.
    pub(super) fn push_codes(&mut self, codes: &[u8]) -> Result<()> {
        const C: u8 = base_code(b'C').unwrap();
        const G: u8 = base_code(b'G').unwrap();
        for block in codes.chunks(RANK_BLOCK as usize) {
            self.total += u64::from(self.previous_c && block[0] == G);
            self.out.write_all(&self.total.to_le_bytes())?;
            self.total += block
                .iter()
                .zip(&block[1..])
                .map(|(&a, &b)| u64::from((a == C) & (b == G)))
                .sum::<u64>();
            self.previous_c = block.last() == Some(&C);
        }
        Ok(())
    }

    pub(super) fn finish_contig(&mut self, name: &str) -> Result<()> {
        self.previous_c = false;
        let total = self.total;
        let count = total - self.previous_total;
        if count == 0 {
            writeln!(self.dictionary, "{name}\t0\t.")?;
        } else {
            writeln!(
                self.dictionary,
                "{name}\t{count}\t{}",
                self.previous_total + 1
            )?;
        }
        self.previous_total = total;
        Ok(())
    }

    pub(super) fn finish(mut self) -> Result<()> {
        self.dictionary.flush()?;
        self.dictionary.get_ref().sync_all()?;
        self.out.write_all(&self.total.to_le_bytes())?;
        self.out.flush()?;
        self.out.get_ref().sync_all()?;
        Ok(())
    }
}

fn file_error(path: &Path, error: std::io::Error) -> ReferenceError {
    crate::runtime::input_file_error("CpG rank file", path, error).into()
}

/// Opens a file of `count` checkpoints and the total. Only an absent cache can be
/// reconstructed. A present, inconsistent cache is an error.
fn open_rank(path: &Path, count: usize) -> Result<Option<File>> {
    let input = match File::open(path) {
        Ok(f) => f,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(file_error(path, e)),
    };
    let expected = (count as u64)
        .checked_add(1)
        .and_then(|n| n.checked_mul(8))
        .ok_or_else(|| invalid("CpG rank byte count overflow"))?;
    if input.metadata().map_err(|e| file_error(path, e))?.len() != expected {
        return Err(invalid("CpG rank byte count mismatch"));
    }
    Ok(Some(input))
}

fn read_total(path: &Path, input: &mut File, base_count: u64) -> Result<u64> {
    let mut total = [0; 8];
    input
        .read_exact(&mut total)
        .map_err(|e| file_error(path, e))?;
    let total = u64::from_le_bytes(total);
    if total > base_count / 2 {
        return Err(out_of_range());
    }
    Ok(total)
}

fn out_of_range() -> ReferenceError {
    invalid("CpG rank checkpoints or total are out of range")
}

/// The number of CpGs, without the checkpoints.
pub(super) fn read_cpg_count(path: &Path, base_count: u64, count: usize) -> Result<Option<u64>> {
    let Some(mut input) = open_rank(path, count)? else {
        return Ok(None);
    };
    input
        .seek(SeekFrom::End(-8))
        .map_err(|e| file_error(path, e))?;
    read_total(path, &mut input, base_count).map(Some)
}

pub(super) fn read_rank(
    path: &Path,
    base_count: u64,
    count: usize,
    prefixes: &mut Vec<u64>,
) -> Result<Option<u64>> {
    let Some(mut input) = open_rank(path, count)? else {
        return Ok(None);
    };
    let mut block = [0; 4096];
    let mut remaining = count;
    while remaining != 0 {
        let take = remaining.min(block.len() / 8);
        let bytes = &mut block[..take * 8];
        input.read_exact(bytes).map_err(|e| file_error(path, e))?;
        prefixes.extend(
            bytes
                .as_chunks::<8>()
                .0
                .iter()
                .copied()
                .map(u64::from_le_bytes),
        );
        remaining -= take;
    }
    let total = read_total(path, &mut input, base_count)?;
    if prefixes.first() != Some(&0) || !prefixes.is_sorted() || prefixes.last() > Some(&total) {
        return Err(out_of_range());
    }
    Ok(Some(total))
}
