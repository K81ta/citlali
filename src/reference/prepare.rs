use super::contigs::{
    reference_digest, sha256_label, valid_sam_reference_name, write_contigs, ContigAccumulator,
    ContigBuildRecord, ContigHeader,
};
use super::contract::{
    write_manifest, ArtifactFormat, Components, FileComponent, Manifest, Producer,
    ReferenceSummary, SearchComponent, ARTIFACT_FORMAT_VERSION, ARTIFACT_TYPE, BASES_PATH,
    CONTIGS_PATH, MASK_PATH,
};
use super::cpg_rank::RankWriter;
use super::error::{invalid, Result};
use super::packing::{base_code, GlobalBaseWriter, GlobalMaskWriter};
use super::resource::{validate_resource_request, PrepareResourceRequest, ResourcePlanSummary};
use crate::runtime::parser_io::buffer_sequence;
use crate::runtime::publish::StagedDir;
use noodles_fasta as fasta;
use std::collections::HashSet;
use std::fs::{self, File};
use std::io::{self, BufRead, Read};
use std::path::{Path, PathBuf};

#[derive(Debug, Clone)]
pub struct PrepareOutcome {
    pub output: PathBuf,
    pub reference_id: String,
    pub contig_count: u64,
    pub base_count: u64,
    pub resource_plan: ResourcePlanSummary,
}

const PREPARE_TEMP_PREFIX: &str = ".citlali-ref-prepare-tmp-";

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum PrepareComponents {
    #[default]
    All,
    Dna,
    Meth,
}

impl PrepareComponents {
    pub(crate) const fn search_spaces(self) -> &'static [crate::search::SearchSpace] {
        use crate::search::SearchSpace;
        match self {
            Self::All => &SearchSpace::ALL,
            Self::Dna => &[SearchSpace::Dna],
            Self::Meth => &[SearchSpace::C2t, SearchSpace::G2a],
        }
    }
}

pub fn prepare_reference(input: &Path, output: &Path) -> Result<PrepareOutcome> {
    prepare_reference_with_resources(input, output, &PrepareResourceRequest::default())
}

pub fn prepare_reference_with_resources(
    input: &Path,
    output: &Path,
    resources: &PrepareResourceRequest,
) -> Result<PrepareOutcome> {
    prepare_reference_with_components(input, output, resources, PrepareComponents::All)
}

pub fn prepare_reference_with_components(
    input: &Path,
    output: &Path,
    resources: &PrepareResourceRequest,
    components: PrepareComponents,
) -> Result<PrepareOutcome> {
    validate_resource_request(resources)?;
    if output.as_os_str().is_empty() {
        return Err(invalid(
            "reference artifact target must end in a directory name",
        ));
    }
    let workspace = StagedDir::create(output, PREPARE_TEMP_PREFIX)?;
    let (mut manifest, header, reference_digest) = write_canonical_artifact(
        input,
        workspace.path(),
        components != PrepareComponents::Dna,
    )?;
    let resource_plan = crate::reference::build::build_with_resources(
        workspace.path(),
        resources,
        &mut manifest,
        &header,
        reference_digest,
        components.search_spaces(),
    )?;
    write_manifest(workspace.path(), &manifest)?;
    #[cfg(unix)]
    sync_artifact_directories(workspace.path())?;

    let reference = manifest.reference.clone();
    workspace.publish()?;
    Ok(PrepareOutcome {
        output: output.to_path_buf(),
        reference_id: reference.id,
        contig_count: reference.contig_count,
        base_count: reference.base_count,
        resource_plan,
    })
}

fn write_canonical_artifact(
    input: &Path,
    root: &Path,
    include_cpg_rank: bool,
) -> Result<(Manifest, ContigHeader, [u8; 32])> {
    let reference_dir = root.join("reference");
    let search_dir = root.join("search");
    fs::create_dir(&reference_dir)?;
    fs::create_dir(&search_dir)?;

    let mut bases = GlobalBaseWriter::new(&reference_dir.join("bases.bin"))?;
    let mut mask = GlobalMaskWriter::new(&reference_dir.join("mask.bin"))?;
    let mut rank = include_cpg_rank
        .then(|| RankWriter::create(root))
        .transpose()?;
    let contigs = parse_fasta_streaming(input, &mut bases, &mut mask, rank.as_mut())?;
    let (bases_bytes, bases_sha) = bases.finish()?;
    let (mask_bytes, mask_sha) = mask.finish()?;
    let total_base_count = match contigs.last() {
        Some(record) => record.base_offset + record.base_length,
        None => 0,
    };
    let reference_digest = reference_digest(&contigs);
    let reference_id = sha256_label(&reference_digest);
    let cpg_rank = rank
        .map(|writer| writer.finish(&reference_digest))
        .transpose()?;
    let (contigs_bytes, contigs_sha, header) = write_contigs(
        &reference_dir.join("contigs.bin"),
        &contigs,
        total_base_count,
    )?;

    let manifest = Manifest {
        format: ArtifactFormat {
            kind: ARTIFACT_TYPE.to_owned(),
            version: ARTIFACT_FORMAT_VERSION,
        },
        reference: ReferenceSummary {
            id: reference_id,
            contig_count: contigs.len() as u64,
            base_count: total_base_count,
        },
        components: Components {
            contigs: FileComponent {
                path: CONTIGS_PATH.to_owned(),
                bytes: contigs_bytes,
                sha256: sha256_label(&contigs_sha),
            },
            bases: FileComponent {
                path: BASES_PATH.to_owned(),
                bytes: bases_bytes,
                sha256: sha256_label(&bases_sha),
            },
            mask: FileComponent {
                path: MASK_PATH.to_owned(),
                bytes: mask_bytes,
                sha256: sha256_label(&mask_sha),
            },
            cpg_rank,
            dna: SearchComponent::absent(),
            c2t: SearchComponent::absent(),
            g2a: SearchComponent::absent(),
        },
        producer: Producer {
            name: "citlali".to_owned(),
            version: crate::version().to_owned(),
        },
    };

    Ok((manifest, header, reference_digest))
}

#[cfg(unix)]
fn sync_artifact_directories(root: &Path) -> Result<()> {
    use crate::runtime::publish::sync_directory;

    sync_directory(&root.join("reference"))?;
    for space in crate::search::SearchSpace::ALL {
        let component = root.join("search").join(space.directory_name());
        if component.is_dir() {
            sync_directory(&component)?;
        }
    }
    sync_directory(&root.join("search"))?;
    sync_directory(root)?;
    Ok(())
}

fn parse_fasta_streaming(
    input: &Path,
    bases: &mut GlobalBaseWriter,
    mask: &mut GlobalMaskWriter,
    mut rank: Option<&mut RankWriter>,
) -> Result<Vec<ContigBuildRecord>> {
    let source = open_fasta(input)?;
    let bounded = crate::runtime::parser_io::BoundedBufRead::new(source);
    let mut reader = fasta::io::Reader::new(bounded);
    let mut definition = fasta::record::Definition::default();
    let mut seen = HashSet::new();
    let mut contigs = Vec::new();
    let mut total_base_count = 0_u64;
    let mut until_check = 0;

    loop {
        reader
            .get_mut()
            .begin_unit(false, crate::runtime::parser_io::MAX_PARSER_UNIT_BYTES);
        let definition_bytes = match reader.read_definition(&mut definition) {
            Ok(bytes) => bytes,
            Err(error) => {
                reader.get_mut().finish_unit();
                if let Some(limit) = crate::runtime::parser_io::parser_unit_limit(&error) {
                    return Err(invalid(format!(
                        "FASTA definition exceeds parser workspace limit of {limit} bytes"
                    )));
                }
                if error.kind() == std::io::ErrorKind::InvalidData {
                    return Err(invalid(format!("invalid FASTA definition: {error}")));
                }
                return Err(error.into());
            }
        };
        reader.get_mut().finish_unit();

        if definition_bytes == 0 {
            break;
        }

        let name = validate_contig_name(definition.name().as_ref())?;
        if !seen.insert(name.clone()) {
            return Err(invalid(format!("duplicate contig ID: {name}")));
        }

        let mut contig = ContigAccumulator::new(name, total_base_count);
        if let Some(writer) = rank.as_mut() {
            writer.start_contig();
        }
        {
            let mut sequence_reader = reader.sequence_reader();
            loop {
                let chunk = sequence_reader.fill_buf()?;
                if chunk.is_empty() {
                    break;
                }
                let chunk_len = chunk.len();
                // Count decoded bytes too: highly compressed FASTA can yield
                // many sequence buffers between reads of the compressed file.
                if chunk_len >= until_check {
                    crate::runtime::cancel::check().map_err(invalid)?;
                    until_check = 64 * 1024;
                }
                until_check = until_check.saturating_sub(chunk_len);
                for &base in chunk {
                    let uppercase = base.to_ascii_uppercase();
                    let code = base_code(uppercase)
                        .ok_or_else(|| invalid(format!("invalid FASTA base byte: 0x{base:02x}")))?;
                    let masked = base.is_ascii_lowercase();
                    bases.push(code)?;
                    mask.push(masked)?;
                    contig.push(uppercase, code, masked);
                    total_base_count += 1;
                }
                if let Some(writer) = rank.as_mut() {
                    writer.push_sequence(chunk)?;
                }
                sequence_reader.consume(chunk_len);
            }
        }
        let record = contig.finish()?;
        if let Some(writer) = rank.as_mut() {
            writer.finish_contig(&record.name)?;
        }
        contigs.push(record);
    }

    if contigs.is_empty() {
        return Err(invalid("FASTA contains no contig header"));
    }

    Ok(contigs)
}

fn open_fasta(path: &Path) -> Result<Box<dyn BufRead>> {
    // Poll on actual reads, not on each base or line. This covers headers
    // and blank lines consumed inside the parser as well as sequence data.
    struct Input(File);

    impl Read for Input {
        fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
            crate::runtime::cancel::check().map_err(io::Error::other)?;
            let result = self.0.read(output);
            // A stopped FIFO producer may wake an interrupted read with EOF.
            crate::runtime::cancel::check().map_err(io::Error::other)?;
            result
        }
    }

    Ok(buffer_sequence(Input(File::open(path)?), None)?)
}

fn validate_contig_name(name: &[u8]) -> Result<String> {
    if name.is_empty() {
        return Err(invalid("FASTA header is missing a contig ID"));
    }
    if !valid_sam_reference_name(name) {
        return Err(invalid("FASTA contig ID is not a valid SAM reference name"));
    }
    Ok(std::str::from_utf8(name)
        .expect("validated SAM reference names are ASCII")
        .to_owned())
}

#[cfg(test)]
pub(crate) mod test_support {
    use super::*;

    pub(crate) fn prepare_reference_base(input: &Path, output: &Path) -> Result<()> {
        let parent = output
            .parent()
            .filter(|path| !path.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."));
        fs::create_dir_all(parent)?;
        fs::create_dir(output)?;
        let (manifest, _, _) = write_canonical_artifact(input, output, false)?;
        write_manifest(output, &manifest)?;
        #[cfg(unix)]
        sync_artifact_directories(output)?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sam_reference_name_contract() {
        assert!(valid_sam_reference_name(b"chr1"));
        assert!(valid_sam_reference_name(b"HLA-A*01:01"));
        assert!(!valid_sam_reference_name(b"*chr1"));
        assert!(!valid_sam_reference_name(b"=chr1"));
        assert!(!valid_sam_reference_name(b"chr 1"));
        assert!(!valid_sam_reference_name(b"chr[1]"));
    }
}

#[cfg(test)]
mod lifecycle_tests;
