//! Optional reference-side CpG ordinal checkpoints, shared by all PAT runs.
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::path::{Path, PathBuf};

use sha2::{Digest, Sha256};

use super::contigs::{parse_sha256_label, sha256_label};
use super::contract::{FileComponent, CPG_RANK_PATH};
use super::error::{invalid, Result};
use super::packing::DigestFile;

pub(crate) const RANK_BLOCK: u64 = 512;
const MAGIC: &[u8; 8] = b"CITLCPG1";
const FOOTER_SIZE: usize = 40;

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
    out: DigestFile,
    dictionary: BufWriter<File>,
    previous_total: u64,
    scan: CpgScan,
}

impl RankWriter {
    pub(super) fn create(root: &Path) -> Result<Self> {
        let mut out = DigestFile::create(&root.join(CPG_RANK_PATH))?;
        out.write_all(MAGIC)?;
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

    pub(super) fn finish(mut self, reference_digest: &[u8; 32]) -> Result<FileComponent> {
        self.dictionary.flush()?;
        self.dictionary.get_ref().sync_all()?;
        self.out.write_all(&self.scan.total().to_le_bytes())?;
        self.out.write_all(reference_digest)?;
        let (bytes, digest) = self.out.finish()?;
        Ok(FileComponent {
            path: CPG_RANK_PATH.to_owned(),
            bytes,
            sha256: sha256_label(&digest),
        })
    }
}

pub(super) struct RankFile {
    path: PathBuf,
    bytes: u64,
    sha256: String,
}

impl RankFile {
    pub(super) fn new(root: &Path, part: &FileComponent) -> Self {
        Self {
            path: root.join(CPG_RANK_PATH),
            bytes: part.bytes,
            sha256: part.sha256.clone(),
        }
    }

    /// The caller has already reserved the exact checkpoint count.
    pub(super) fn read(
        &self,
        reference_digest: &[u8; 32],
        count: usize,
        prefixes: &mut Vec<u64>,
    ) -> Result<u64> {
        let mut input = File::open(&self.path)?;
        let expected = (count as u64)
            .checked_mul(8)
            .and_then(|size| size.checked_add((MAGIC.len() + FOOTER_SIZE) as u64))
            .ok_or_else(|| invalid("CpG rank byte count overflow"))?;
        if self.bytes != expected || input.metadata()?.len() != expected {
            return Err(invalid("CpG rank byte count mismatch"));
        }
        let mut magic = [0; MAGIC.len()];
        input.read_exact(&mut magic)?;
        if &magic != MAGIC {
            return Err(invalid("invalid CpG rank magic"));
        }
        let mut hasher = Sha256::new();
        hasher.update(magic);
        let mut block = [0; 4096];
        let mut remaining = count;
        while remaining != 0 {
            let take = remaining.min(block.len() / 8);
            let bytes = &mut block[..take * 8];
            input.read_exact(bytes)?;
            hasher.update(&*bytes);
            let (checkpoints, _) = bytes.as_chunks::<8>();
            prefixes.extend(checkpoints.iter().copied().map(u64::from_le_bytes));
            remaining -= take;
        }
        let mut footer = [0; FOOTER_SIZE];
        input.read_exact(&mut footer)?;
        if &footer[8..] != reference_digest {
            return Err(invalid("CpG rank reference identity mismatch"));
        }
        hasher.update(footer);
        if <[u8; 32]>::from(hasher.finalize()) != parse_sha256_label(&self.sha256)? {
            return Err(invalid("CpG rank checksum mismatch"));
        }
        Ok(u64::from_le_bytes(
            footer[..8].try_into().expect("eight-byte total"),
        ))
    }
}
