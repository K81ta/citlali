use super::contigs::{parse_sha256_label, read_contigs, ContigHeader, ContigRecord};
use super::contract::{Manifest, ReferenceSummary, BASES_PATH, CONTIGS_PATH, MASK_PATH};
use super::cpg_rank::RankFile;
use super::error::{invalid, resource, Result};
use super::metadata::load_artifact_metadata;
use super::packing::{
    decode_base, map_file, packed_base_at, validate_base_padding, validate_mask_padding,
};
use crate::search::SearchSpace;
use memmap2::Mmap;
use std::path::Path;

pub struct CanonicalReference {
    reference_id: String,
    reference_digest: [u8; 32],
    contigs: Vec<ContigRecord>,
    bases: Mmap,
    cpg_rank: Option<RankFile>,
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
        let canonical = super::resource::canonical_memory_bytes(&header)?;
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
        let record = self.contig_by_internal_id(internal_id)?;
        self.sequence_from_record(record, start, length)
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

    fn sequence_from_record(
        &self,
        record: &ContigRecord,
        start: u64,
        length: u64,
    ) -> Result<Vec<u8>> {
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
        let mut output = Vec::with_capacity(capacity);
        for local in start..end {
            let global = record.base_offset + local;
            output.push(decode_base(packed_base_at(&self.bases, global))?);
        }
        Ok(output)
    }
}
