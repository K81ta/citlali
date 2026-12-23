use super::contigs::{parse_sha256_label, read_contigs, ContigHeader, ContigRecord};
use super::contract::{Manifest, ReferenceSummary, BASES_PATH, CONTIGS_PATH, MASK_PATH};
use super::cpg_rank::RankFile;
use super::error::{invalid, resource, Result};
use super::metadata::load_artifact_metadata;
use super::packing::{
    decode_base, map_file, packed_base_at, validate_base_padding, validate_mask_padding,
    IrregularBlocks,
};
use crate::runtime::prefetch::prefetch;
use crate::search::SearchSpace;
use memmap2::Mmap;
use std::ops::Range;
use std::path::Path;
use std::sync::OnceLock;

pub struct CanonicalReference {
    reference_id: String,
    reference_digest: [u8; 32],
    contigs: Vec<ContigRecord>,
    bases: Mmap,
    cpg_rank: Option<RankFile>,
    irregular: OnceLock<IrregularBlocks>,
}

pub(crate) struct WorkingMemory {
    pub(crate) with_indexes: usize,
    pub(crate) without_indexes: usize,
}

impl CanonicalReference {
    pub fn open(root: &Path) -> Result<Self> {
        let (manifest, header) = load_artifact_metadata(root)?;
        Self::from_manifest(root, &manifest, &header)
    }

    /// Budget the resident components before allocating the contig dictionary.
    /// Export only opens the canonical reference.
    pub(crate) fn open_budgeted(
        root: &Path,
        spaces: &[SearchSpace],
        budget_bytes: u64,
    ) -> Result<(Self, WorkingMemory)> {
        let (manifest, header) = load_artifact_metadata(root)?;
        let components = &manifest.components;
        let mut canonical = super::resource::canonical_memory_bytes(&header)?;
        if spaces.contains(&SearchSpace::Dna) {
            // The first DNA search marks the irregular blocks, which stay resident
            // after the search indexes are dropped.
            canonical = canonical
                .checked_add(IrregularBlocks::bytes(header.total_base_count))
                .ok_or_else(|| resource("prepared reference size overflows"))?;
        }
        let mut bytes = canonical;
        for &space in spaces {
            let search = match space {
                SearchSpace::Dna => &components.dna,
                SearchSpace::C2t => &components.c2t,
                SearchSpace::G2a => &components.g2a,
            };
            let component = search.complete().ok_or_else(|| {
                invalid(format!(
                    "prepared reference lacks the {} search component",
                    space.directory_name()
                ))
            })?;
            bytes = bytes
                .checked_add(component.bytes)
                .ok_or_else(|| resource("prepared reference size overflows"))?;
        }
        let with_indexes = budget_bytes.checked_sub(bytes).ok_or_else(|| {
            resource(format!("memory budget of {budget_bytes} bytes cannot hold the {bytes}-byte reference and selected search components"))
        })?;
        let without_indexes = usize::try_from(budget_bytes - canonical)
            .map_err(|_| resource("working memory exceeds the address space"))?;
        let working = WorkingMemory {
            with_indexes: with_indexes as usize,
            without_indexes,
        };
        Ok((Self::from_manifest(root, &manifest, &header)?, working))
    }

    fn from_manifest(root: &Path, manifest: &Manifest, header: &ContigHeader) -> Result<Self> {
        let mut reference = Self::from_generated(root, &manifest.reference, header)?;
        reference.cpg_rank = manifest
            .components
            .cpg_rank
            .as_ref()
            .map(|part| RankFile::new(root, part));
        Ok(reference)
    }

    pub(crate) fn load_cpg_rank(
        &self,
        count: usize,
        prefixes: &mut Vec<u64>,
    ) -> Result<Option<u64>> {
        self.cpg_rank
            .as_ref()
            .map(|file| file.read(&self.reference_digest, count, prefixes))
            .transpose()
    }

    pub(super) fn from_generated(
        root: &Path,
        reference: &ReferenceSummary,
        header: &ContigHeader,
    ) -> Result<Self> {
        let reference_digest = parse_sha256_label(&reference.id)?;
        let contigs = read_contigs(&root.join(CONTIGS_PATH), header)?;
        let bases = map_file(&root.join(BASES_PATH))?;
        validate_base_padding(header.total_base_count, &bases)?;
        validate_mask_padding(header.total_base_count, &root.join(MASK_PATH))?;
        Ok(Self {
            reference_id: reference.id.clone(),
            reference_digest,
            contigs,
            bases,
            cpg_rank: None,
            irregular: OnceLock::new(),
        })
    }

    pub fn reference_id(&self) -> &str {
        &self.reference_id
    }

    pub(crate) const fn reference_digest(&self) -> [u8; 32] {
        self.reference_digest
    }

    pub fn contigs(&self) -> &[ContigRecord] {
        &self.contigs
    }

    pub(crate) fn packed_bases(&self) -> &[u8] {
        &self.bases
    }

    /// Whether a short window may cross a contig boundary or hold a base other
    /// than A, C, G and T. Only the DNA search asks, so the first question
    /// scans the reference. The scan reads what the search reads anyway.
    #[inline]
    pub(crate) fn may_be_irregular(&self, window: Range<u64>) -> bool {
        self.irregular
            .get_or_init(|| {
                let ends = self.contigs.iter().map(|c| c.base_offset + c.base_length);
                let count = ends.clone().next_back().unwrap_or(0);
                IrregularBlocks::new(&self.bases, count, std::iter::once(0).chain(ends))
            })
            .touch(window)
    }

    /// Announce a later read of the packed bases from a position on.
    #[inline]
    pub(crate) fn prefetch(&self, position: u64) {
        prefetch(&self.bases, (position / 2) as usize);
    }

    pub fn contig_by_internal_id(&self, internal_id: u64) -> Result<&ContigRecord> {
        let index = usize::try_from(internal_id)
            .map_err(|_| invalid(format!("internal contig ID is too large: {internal_id}")))?;
        let record = self
            .contigs
            .get(index)
            .ok_or_else(|| invalid(format!("unknown internal contig ID: {internal_id}")))?;
        Ok(record)
    }

    pub fn sequence_by_internal_id(
        &self,
        internal_id: u64,
        start: u64,
        length: u64,
    ) -> Result<Vec<u8>> {
        let mut output = Vec::new();
        self.append_sequence(internal_id, start, length, &mut output, |base| base)?;
        Ok(output)
    }

    pub(crate) fn base_by_internal_id(&self, internal_id: u64, coordinate: u64) -> Result<u8> {
        let record = self.contig_by_internal_id(internal_id)?;
        if coordinate >= record.base_length {
            return Err(invalid(format!(
                "requested base crosses contig {}",
                record.name
            )));
        }
        self.base_at(record.base_offset + coordinate)
    }

    #[inline]
    pub(crate) fn base_at(&self, position: u64) -> Result<u8> {
        decode_base(packed_base_at(&self.bases, position))
    }

    /// Append a contig interval to the caller's buffer, projecting each decoded IUPAC base.
    pub(crate) fn append_sequence(
        &self,
        internal_id: u64,
        start: u64,
        length: u64,
        output: &mut Vec<u8>,
        project: impl Fn(u8) -> u8,
    ) -> Result<()> {
        let record = self.contig_by_internal_id(internal_id)?;
        let end = start
            .checked_add(length)
            .ok_or_else(|| invalid("requested sequence range overflow"))?;
        if end > record.base_length {
            return Err(invalid(format!(
                "requested sequence range crosses contig {}",
                record.name
            )));
        }
        let capacity =
            usize::try_from(length).map_err(|_| invalid("requested sequence is too large"))?;
        output.reserve_exact(capacity);
        let mut position = record.base_offset + start;
        let end = record.base_offset + end;
        if position % 2 == 1 && position < end {
            output.push(project(self.base_at(position)?));
            position += 1;
        }
        let pairs = &self.bases[(position / 2) as usize..(end / 2).max(position / 2) as usize];
        for &pair in pairs {
            output.extend([
                project(decode_base(pair >> 4)?),
                project(decode_base(pair & 0x0f)?),
            ]);
        }
        if position < end && end % 2 == 1 {
            output.push(project(self.base_at(end - 1)?));
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_dna_searches_pay_for_the_irregular_blocks() {
        let directory = tempfile::tempdir().unwrap();
        let (fasta, artifact) = (directory.path().join("r.fa"), directory.path().join("ref"));
        // More than one word of marks.
        let bases = b"ACGTTGCATC".repeat(2000);
        std::fs::write(&fasta, [b">r\n", bases.as_slice(), b"\n"].concat()).unwrap();
        crate::reference::prepare_reference(&fasta, &artifact).unwrap();
        let (manifest, header) = load_artifact_metadata(&artifact).unwrap();
        let canonical = super::super::resource::canonical_memory_bytes(&header).unwrap();
        let size = |space| {
            let components = &manifest.components;
            match space {
                SearchSpace::Dna => &components.dna,
                SearchSpace::C2t => &components.c2t,
                SearchSpace::G2a => &components.g2a,
            }
            .complete()
            .unwrap()
            .bytes
        };
        let budget = 1 << 30;
        let open = |spaces: &[SearchSpace], budget| {
            CanonicalReference::open_budgeted(&artifact, spaces, budget)
        };
        let marks = IrregularBlocks::bytes(bases.len() as u64);
        assert_eq!(marks, 16);
        for (spaces, extra) in [
            (&[SearchSpace::Dna][..], marks),
            (&[SearchSpace::C2t], 0),
            (&[SearchSpace::G2a], 0),
            (&[SearchSpace::C2t, SearchSpace::G2a], 0),
            (&[], 0),
        ] {
            let fixed = canonical + spaces.iter().map(|&s| size(s)).sum::<u64>() + extra;
            let (_, working) = open(spaces, budget).unwrap();
            assert_eq!(working.with_indexes as u64, budget - fixed);
            assert_eq!(working.without_indexes as u64, budget - canonical - extra);
            assert!(open(spaces, fixed).is_ok());
            assert!(open(spaces, fixed - 1).is_err());
        }
    }

    #[test]
    fn sequences_match_single_bases_at_every_offset() {
        let directory = tempfile::tempdir().unwrap();
        let (fasta, artifact) = (directory.path().join("r.fa"), directory.path().join("ref"));
        // Contigs of odd length start at both nibbles.
        let contigs: [&[u8]; 3] = [b"ACMGRSVTWYHKDBN", b"TTGACNACG", b"GATTACAGATTACA"];
        let text: String = contigs
            .iter()
            .enumerate()
            .map(|(i, c)| format!(">c{i}\n{}\n", std::str::from_utf8(c).unwrap()))
            .collect();
        std::fs::write(&fasta, text).unwrap();
        crate::reference::prepare_reference(&fasta, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        for (id, bases) in contigs.iter().enumerate() {
            let id = id as u64;
            for start in 0..=bases.len() {
                for end in start..=bases.len() {
                    let found =
                        reference.sequence_by_internal_id(id, start as u64, (end - start) as u64);
                    assert_eq!(found.unwrap(), bases[start..end]);
                    let mut projected = vec![b'!'];
                    reference
                        .append_sequence(
                            id,
                            start as u64,
                            (end - start) as u64,
                            &mut projected,
                            |b| b.to_ascii_lowercase(),
                        )
                        .unwrap();
                    assert_eq!(projected[0], b'!');
                    assert_eq!(projected[1..], bases[start..end].to_ascii_lowercase());
                }
                let beyond = (bases.len() - start + 1) as u64;
                assert!(reference
                    .sequence_by_internal_id(id, start as u64, beyond)
                    .is_err());
            }
        }
    }
}
