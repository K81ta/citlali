use super::contigs::{valid_sam_reference_name, ContigRecord};
use super::error::{invalid, Result};
use crate::search::SearchSpace;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::collections::HashSet;
use std::fs::{File, OpenOptions};
use std::io::{BufReader, BufWriter, Seek, Write};
use std::path::Path;

pub const ARTIFACT_FORMAT_VERSION: u32 = 3;
pub(super) const BASES_PATH: &str = "reference/bases.bin";
pub(super) const CPG_RANK_PATH: &str = "reference/cpg-rank.bin";

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Manifest {
    pub format: u32,
    pub contigs: Vec<ContigRecord>,
}

pub(crate) enum ComponentRole {
    Search(SearchSpace),
    CpgRank,
}

pub(crate) fn component_id(reference: [u8; 32], role: ComponentRole) -> [u8; 32] {
    let label = match role {
        ComponentRole::Search(space) => space.directory_name(),
        ComponentRole::CpgRank => "cpg-rank",
    };
    Sha256::new()
        .chain_update(b"CITLALI-REFERENCE-COMPONENT\0")
        .chain_update(reference)
        .chain_update(label.as_bytes())
        .finalize()
        .into()
}

pub(super) fn write_manifest(root: &Path, manifest: &Manifest) -> Result<()> {
    let path = root.join("manifest.json");
    let file = OpenOptions::new().create_new(true).write(true).open(path)?;
    let mut writer = BufWriter::new(file);
    serde_json::to_writer_pretty(&mut writer, manifest)?;
    writer.write_all(b"\n")?;
    writer.flush()?;
    writer.get_ref().sync_all()?;
    Ok(())
}

pub fn load_manifest(root: &Path) -> Result<Manifest> {
    let path = root.join("manifest.json");
    let file = File::open(&path)
        .map_err(|e| crate::runtime::input_file_error("prepared reference", &path, e))?;
    read_manifest(file).map_err(|e| invalid(format!("{}: {e}", path.display())))
}

fn read_manifest(file: File) -> Result<Manifest> {
    // Interpret the version before trying to decode its contig schema, even
    // when a manifest from another format lists its keys in a different order.
    #[derive(Deserialize)]
    struct Version {
        #[serde(default)]
        format: serde_json::Value,
    }
    let mut input = BufReader::new(file);
    let version: Version = serde_json::from_reader(&mut input)?;
    if version.format.as_u64() != Some(u64::from(ARTIFACT_FORMAT_VERSION)) {
        return Err(invalid("unsupported prepared reference format. Run `citlali prepare` on the original FASTA in a new output directory."));
    }
    input.rewind()?;
    let mut manifest: Manifest = serde_json::from_reader(input)?;
    if manifest.contigs.is_empty() {
        return Err(invalid("reference manifest contains no contigs"));
    }
    let mut seen = HashSet::new();
    let mut offset = 0_u64;
    for (id, c) in manifest.contigs.iter_mut().enumerate() {
        if !valid_sam_reference_name(c.name.as_bytes()) || !seen.insert(&c.name) {
            return Err(invalid(format!(
                "invalid or duplicate reference contig name: {}",
                c.name
            )));
        }
        if c.base_length == 0 {
            return Err(invalid("reference contig has zero length"));
        }
        c.internal_id = id as u64;
        c.base_offset = offset;
        offset = offset
            .checked_add(c.base_length)
            .ok_or_else(|| invalid("reference length overflow"))?;
    }
    Ok(manifest)
}
