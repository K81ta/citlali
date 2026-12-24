//! Optional reference-side CpG ordinal checkpoints, shared by all PAT runs.
use super::contract::CPG_RANK_PATH;
use super::error::{invalid, Result};
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::path::Path;

pub(crate) const RANK_BLOCK: u64 = 512;

#[derive(Default)]
pub(crate) struct CpgScan {
    offset: u64,
    previous_c: bool,
    total: u64,
}

impl CpgScan {
    pub(crate) fn start_contig(&mut self) {
        self.offset = 0;
        self.previous_c = false;
    }

    pub(crate) fn push(&mut self, base: u8) -> Option<u64> {
        self.total += u64::from(self.previous_c && base == b'G');
        self.previous_c = base == b'C';
        // A CG straddling a block boundary belongs to the preceding block.
        let checkpoint = self.offset.is_multiple_of(RANK_BLOCK).then_some(self.total);
        self.offset += 1;
        checkpoint
    }

    pub(crate) fn total(&self) -> u64 {
        self.total
    }
}

pub(super) struct RankWriter {
    out: BufWriter<File>,
    dictionary: BufWriter<File>,
    previous_total: u64,
    scan: CpgScan,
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
            scan: CpgScan::default(),
        })
    }

    pub(super) fn start_contig(&mut self) {
        self.scan.start_contig();
    }

    pub(super) fn push_sequence(&mut self, seq: &[u8]) -> Result<()> {
        for &base in seq {
            if let Some(rank) = self.scan.push(base.to_ascii_uppercase()) {
                self.out.write_all(&rank.to_le_bytes())?;
            }
        }
        Ok(())
    }

    pub(super) fn finish_contig(&mut self, name: &str) -> Result<()> {
        let total = self.scan.total();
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
        self.out.write_all(&self.scan.total().to_le_bytes())?;
        self.out.flush()?;
        self.out.get_ref().sync_all()?;
        Ok(())
    }
}

/// Only an absent cache can be reconstructed. A present, inconsistent cache is an error.
pub(super) fn read_rank(
    path: &Path,
    base_count: u64,
    count: usize,
    prefixes: &mut Vec<u64>,
) -> Result<Option<u64>> {
    let file_error = |e| crate::runtime::input_file_error("CpG rank file", path, e);
    let mut input = match File::open(path) {
        Ok(f) => f,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(file_error(e).into()),
    };
    let expected = (count as u64)
        .checked_add(1)
        .and_then(|n| n.checked_mul(8))
        .ok_or_else(|| invalid("CpG rank byte count overflow"))?;
    if input.metadata().map_err(file_error)?.len() != expected {
        return Err(invalid("CpG rank byte count mismatch"));
    }
    let mut block = [0; 4096];
    let mut remaining = count;
    while remaining != 0 {
        let take = remaining.min(block.len() / 8);
        let bytes = &mut block[..take * 8];
        input.read_exact(bytes).map_err(file_error)?;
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
    let mut total = [0; 8];
    input.read_exact(&mut total).map_err(file_error)?;
    let total = u64::from_le_bytes(total);
    if prefixes.first() != Some(&0)
        || !prefixes.is_sorted()
        || prefixes.last() > Some(&total)
        || total > base_count / 2
    {
        return Err(invalid("CpG rank checkpoints or total are out of range"));
    }
    Ok(Some(total))
}
