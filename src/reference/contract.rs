use super::error::{invalid, Result};
use serde::{Deserialize, Serialize};
use std::fs::{File, OpenOptions};
use std::io::{BufReader, BufWriter, Seek, Write};
use std::path::Path;

pub const ARTIFACT_TYPE: &str = "reference";
pub const ARTIFACT_FORMAT_VERSION: u32 = 2;
pub(super) const CONTIGS_PATH: &str = "reference/contigs.bin";
pub(super) const BASES_PATH: &str = "reference/bases.bin";
pub(super) const CPG_RANK_PATH: &str = "reference/cpg-rank.bin";

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ArtifactFormat {
    #[serde(rename = "type")]
    pub kind: String,
    pub version: u32,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ReferenceSummary {
    pub id: String,
    pub contig_count: u64,
    pub base_count: u64,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FileComponent {
    pub path: String,
    pub bytes: u64,
    pub sha256: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CompleteSearchComponent {
    pub bytes: u64,
    pub sha256: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(
    tag = "state",
    content = "identity",
    rename_all = "snake_case",
    deny_unknown_fields
)]
pub enum SearchComponent {
    Absent,
    Complete(CompleteSearchComponent),
}

impl SearchComponent {
    pub const fn absent() -> Self {
        Self::Absent
    }

    pub fn complete(&self) -> Option<&CompleteSearchComponent> {
        match self {
            Self::Absent => None,
            Self::Complete(component) => Some(component),
        }
    }

    pub fn is_complete(&self) -> bool {
        matches!(self, Self::Complete(_))
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Components {
    pub contigs: FileComponent,
    pub bases: FileComponent,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cpg_rank: Option<FileComponent>,
    pub dna: SearchComponent,
    pub c2t: SearchComponent,
    pub g2a: SearchComponent,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Producer {
    pub name: String,
    pub version: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Manifest {
    pub format: ArtifactFormat,
    pub reference: ReferenceSummary,
    pub components: Components,
    pub producer: Producer,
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
    #[derive(Deserialize)]
    struct Header {
        format: Version,
    }
    #[derive(Deserialize)]
    struct Version {
        version: u32,
    }

    let mut reader = BufReader::new(File::open(root.join("manifest.json"))?);
    let header: Header = serde_json::from_reader(&mut reader)?;
    if header.format.version != ARTIFACT_FORMAT_VERSION {
        return Err(invalid(format!(
            "prepared reference {} has an unsupported format. Run `citlali prepare` on the original FASTA in a new output directory.",
            root.display()
        )));
    }
    reader.rewind()?;
    let manifest: Manifest = serde_json::from_reader(reader)?;
    validate_manifest_contract(&manifest)?;
    Ok(manifest)
}

pub(super) fn validate_manifest_contract(manifest: &Manifest) -> Result<()> {
    if manifest.format.kind != ARTIFACT_TYPE {
        return Err(invalid(format!(
            "unsupported artifact format {} version {}",
            manifest.format.kind, manifest.format.version
        )));
    }
    validate_sha256_label(&manifest.reference.id, "reference identity")?;
    if manifest.components.contigs.path != CONTIGS_PATH
        || manifest.components.bases.path != BASES_PATH
    {
        return Err(invalid(
            "manifest canonical component path does not match reference artifact contract",
        ));
    }
    for (name, component) in [
        ("contigs", &manifest.components.contigs),
        ("bases", &manifest.components.bases),
    ] {
        validate_sha256_label(&component.sha256, &format!("{name} component checksum"))?;
    }
    for (name, component) in [
        ("dna", &manifest.components.dna),
        ("c2t", &manifest.components.c2t),
        ("g2a", &manifest.components.g2a),
    ] {
        if let Some(component) = component.complete() {
            validate_sha256_label(&component.sha256, &format!("{name} search checksum"))?;
        }
    }
    if let Some(rank) = &manifest.components.cpg_rank {
        if rank.path != CPG_RANK_PATH {
            return Err(invalid(
                "manifest CpG rank path does not match reference artifact contract",
            ));
        }
        validate_sha256_label(&rank.sha256, "CpG rank checksum")?;
    }
    if manifest.producer.name != "citlali" || manifest.producer.version.is_empty() {
        return Err(invalid("invalid producer metadata"));
    }
    Ok(())
}

fn validate_sha256_label(value: &str, context: &str) -> Result<()> {
    let Some(hex) = value.strip_prefix("sha256:") else {
        return Err(invalid(format!("{context} must use sha256:<hex> form")));
    };
    if hex.len() != 64
        || !hex
            .bytes()
            .all(|byte| matches!(byte, b'0'..=b'9' | b'a'..=b'f'))
    {
        return Err(invalid(format!(
            "{context} is not lowercase SHA-256 hexadecimal"
        )));
    }
    Ok(())
}
