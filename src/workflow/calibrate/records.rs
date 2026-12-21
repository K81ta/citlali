//! Retain one exact mapping at a time. On memory pressure use the existing
//! FragmentRecord codec rather than inventing a second scratch format.
use crate::fragment_record::{
    artifact::{ArtifactMetadata, ArtifactReader, ArtifactWriter},
    CapturedFragmentRecord, FragmentRecord, MoleculeGroupingPolicy, MoleculeKeyDerivability,
    RunSemanticCatalog,
};
use crate::mapper::production::MAPQ_POLICY_NAME;
use crate::reference::CanonicalReference;
use crate::runtime::memory::MemoryBudget;
use std::path::{Path, PathBuf};

pub(super) struct PlacementRecords {
    records: Vec<CapturedFragmentRecord>,
    bytes: usize,
    path: PathBuf,
    writing: Option<ArtifactWriter>,
    spilled: bool,
}
impl PlacementRecords {
    pub fn new(scratch: &Path) -> Self {
        Self {
            records: Vec::new(),
            bytes: 0,
            path: scratch.join("placement.citlali-fragments"),
            writing: None,
            spilled: false,
        }
    }
    pub fn push(
        &mut self,
        record: CapturedFragmentRecord,
        reference: &CanonicalReference,
        catalog: &RunSemanticCatalog,
        memory: &MemoryBudget,
    ) -> Result<(), String> {
        if self.writing.is_none() {
            let required = record
                .as_record()
                .owned_heap_bytes()
                .saturating_add(2 * size_of::<CapturedFragmentRecord>());
            // Leave working space for the writer when the next record spills.
            if self.bytes.saturating_add(required) <= memory.limit_bytes() / 2 {
                self.bytes += required;
                self.records.push(record);
                return Ok(());
            }
            let meta = ArtifactMetadata::new(catalog, reference, MAPQ_POLICY_NAME, memory)
                .map_err(|e| e.to_string())?;
            let mut out = ArtifactWriter::create(&self.path, &meta, 1024 * 1024, memory)
                .map_err(|e| e.to_string())?;
            for old in std::mem::take(&mut self.records) {
                out.push_captured(&old).map_err(|e| e.to_string())?;
            }
            self.bytes = 0;
            self.writing = Some(out);
            self.spilled = true;
        }
        self.writing
            .as_mut()
            .unwrap()
            .push_captured(&record)
            .map(drop)
            .map_err(|e| e.to_string())
    }
    pub fn finish(&mut self) -> Result<(), String> {
        if let Some(out) = self.writing.take() {
            out.complete().map_err(|e| e.to_string())?;
        }
        Ok(())
    }
    pub fn retained_bytes(&self) -> usize {
        self.bytes
    }
    pub fn replay(
        &self,
        reference: &CanonicalReference,
        memory: &MemoryBudget,
        mut use_record: impl FnMut(&FragmentRecord, MoleculeKeyDerivability) -> Result<(), String>,
    ) -> Result<(), String> {
        if self.spilled {
            let mut r =
                ArtifactReader::open(&self.path, reference, memory).map_err(|e| e.to_string())?;
            while let Some((record, key)) = r
                .next_record_with_molecule_key()
                .map_err(|e| e.to_string())?
            {
                use_record(&record, key)?;
            }
        } else {
            for captured in &self.records {
                let record = captured.as_record();
                use_record(
                    record,
                    record.molecule_key(MoleculeGroupingPolicy::Coordinate),
                )?;
            }
        }
        Ok(())
    }
}
