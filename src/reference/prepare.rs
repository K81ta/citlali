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
use std::ffi::{OsStr, OsString};
use std::fs::{self, File, OpenOptions, TryLockError};
use std::io::{self, BufRead};
use std::path::{Path, PathBuf};

#[derive(Debug, Clone)]
pub struct PrepareOutcome {
    pub output: PathBuf,
    pub reference_id: String,
    pub contig_count: u64,
    pub base_count: u64,
    pub resource_plan: ResourcePlanSummary,
}

const PREPARE_LOCK_PREFIX: &str = ".citlali-ref-prepare-";
const PREPARE_LOCK_SUFFIX: &str = ".lock";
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

struct PrepareTargetLock {
    target: PathBuf,
    parent: PathBuf,
    lock: File,
}

impl PrepareTargetLock {
    fn acquire(requested_target: &Path) -> Result<Self> {
        let parent = requested_target
            .parent()
            .filter(|path| !path.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."));
        fs::create_dir_all(parent)?;
        let parent = parent.canonicalize()?;
        let file_name = requested_target
            .file_name()
            .ok_or_else(|| invalid("reference artifact target must end in a directory name"))?;
        let target = parent.join(file_name);
        let lock_path = prepare_lock_path(&parent, file_name);
        let lock = open_prepare_lock(&lock_path)?;
        let owner = match lock.try_lock() {
            Ok(()) => Self {
                target,
                parent,
                lock,
            },
            Err(TryLockError::WouldBlock) => {
                return Err(invalid(format!(
                    "reference preparation is already running for target: {}",
                    requested_target.display()
                )))
            }
            Err(TryLockError::Error(error)) => return Err(error.into()),
        };
        ensure_target_absent(&owner.target)?;
        ensure_atomic_publish_supported(&owner.parent)?;
        Ok(owner)
    }
}

impl Drop for PrepareTargetLock {
    fn drop(&mut self) {
        let _ = self.lock.unlock();
    }
}

struct PrepareWorkspace {
    requested_output: PathBuf,
    staged: StagedDir,
    _lock: PrepareTargetLock,
}

impl PrepareWorkspace {
    fn create(requested_output: PathBuf) -> Result<Self> {
        let lock = PrepareTargetLock::acquire(&requested_output)?;
        let staged = StagedDir::in_parent(
            lock.target.clone(),
            lock.parent.clone(),
            PREPARE_TEMP_PREFIX,
        )?;
        Ok(Self {
            requested_output,
            staged,
            _lock: lock,
        })
    }

    fn root(&self) -> &Path {
        self.staged.path()
    }

    fn publish(self) -> Result<PathBuf> {
        match self.staged.publish() {
            Ok(()) => {}
            Err(error) if error.kind() == io::ErrorKind::AlreadyExists => {
                return Err(invalid(format!(
                    "reference artifact target already exists: {}",
                    self.requested_output.display()
                )))
            }
            Err(error) => return Err(error.into()),
        }
        Ok(self.requested_output)
    }
}

fn prepare_lock_path(parent: &Path, file_name: &OsStr) -> PathBuf {
    let mut name = OsString::from(PREPARE_LOCK_PREFIX);
    name.push(file_name);
    name.push(PREPARE_LOCK_SUFFIX);
    parent.join(name)
}

fn open_prepare_lock(path: &Path) -> Result<File> {
    let create = OpenOptions::new()
        .create_new(true)
        .read(true)
        .write(true)
        .open(path);
    let file = match create {
        Ok(file) => file,
        Err(error) if error.kind() == io::ErrorKind::AlreadyExists => {
            let metadata = fs::symlink_metadata(path)?;
            if metadata.file_type().is_symlink() || !metadata.is_file() {
                return Err(invalid(format!(
                    "reference preparation lock path is not a regular file: {}",
                    path.display()
                )));
            }
            OpenOptions::new().read(true).write(true).open(path)?
        }
        Err(error) => return Err(error.into()),
    };

    let opened = file.metadata()?;
    let current = fs::symlink_metadata(path)?;
    if !opened.is_file() || current.file_type().is_symlink() || !current.is_file() {
        return Err(invalid(format!(
            "reference preparation lock path is not a regular file: {}",
            path.display()
        )));
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if opened.dev() != current.dev() || opened.ino() != current.ino() {
            return Err(invalid(format!(
                "reference preparation lock path changed while opening: {}",
                path.display()
            )));
        }
    }
    Ok(file)
}

fn ensure_atomic_publish_supported(parent: &Path) -> Result<()> {
    // Probe the actual output filesystem. Capability tables can lag filesystem
    // implementations; this uses the same operation as final publication.
    let source = tempfile::Builder::new()
        .prefix(".citlali-ref-publish-probe-src-")
        .tempdir_in(parent)?;
    let destination_holder = tempfile::Builder::new()
        .prefix(".citlali-ref-publish-probe-dst-")
        .tempdir_in(parent)?;
    let destination = destination_holder.path().to_path_buf();
    destination_holder.close()?;

    match renamore::rename_exclusive(source.path(), &destination) {
        Ok(()) => {
            fs::remove_dir(&destination)?;
            Ok(())
        }
        // A concurrent creator winning this random destination still proves that
        // the exclusive operation refused replacement atomically.
        Err(error) if error.kind() == io::ErrorKind::AlreadyExists => Ok(()),
        Err(error) if error.kind() == io::ErrorKind::Unsupported => Err(io::Error::new(
            io::ErrorKind::Unsupported,
            format!(
                "atomic no-replace publication is unsupported for output parent {}: {error}",
                parent.display()
            ),
        )
        .into()),
        Err(error) => Err(error.into()),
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
    let workspace = PrepareWorkspace::create(output.to_path_buf())?;
    let (mut manifest, header, reference_digest) = write_canonical_artifact(
        input,
        workspace.root(),
        components != PrepareComponents::Dna,
    )?;
    let resource_plan = crate::reference::build::build_with_resources(
        workspace.root(),
        resources,
        &mut manifest,
        &header,
        reference_digest,
        components.search_spaces(),
    )?;
    write_manifest(workspace.root(), &manifest)?;
    #[cfg(unix)]
    sync_artifact_directories(workspace.root())?;

    let reference = manifest.reference.clone();
    let output = workspace.publish()?;
    Ok(PrepareOutcome {
        output,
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

fn ensure_target_absent(target: &Path) -> Result<()> {
    match fs::symlink_metadata(target) {
        Ok(_) => Err(invalid(format!(
            "reference artifact target already exists: {}",
            target.display()
        ))),
        Err(error) if error.kind() == io::ErrorKind::NotFound => Ok(()),
        Err(error) => Err(error.into()),
    }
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
    Ok(buffer_sequence(File::open(path)?, None)?)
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
        ensure_target_absent(output)?;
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
    fn target_lock_is_retained_and_reacquired_after_release() {
        let temp = tempfile::tempdir().unwrap();
        let target = temp.path().join("reference");
        let lock_path = prepare_lock_path(temp.path(), target.file_name().unwrap());
        let owner = PrepareTargetLock::acquire(&target).unwrap();
        let retained = owner.lock.try_clone().unwrap();
        assert!(lock_path.is_file());
        assert!(PrepareTargetLock::acquire(&target).is_err());
        drop(owner);
        let next = PrepareTargetLock::acquire(&target).unwrap();
        drop(next);
        assert!(lock_path.is_file());
        drop(retained);
    }

    #[test]
    fn different_targets_can_hold_prepare_locks_together() {
        let temp = tempfile::tempdir().unwrap();
        let first = PrepareTargetLock::acquire(&temp.path().join("first")).unwrap();
        let second = PrepareTargetLock::acquire(&temp.path().join("second")).unwrap();
        drop(second);
        drop(first);
    }

    #[cfg(unix)]
    #[test]
    fn target_lock_rejects_symlink_and_non_regular_paths() {
        use std::os::unix::fs::symlink;

        let temp = tempfile::tempdir().unwrap();
        let parent = temp.path().canonicalize().unwrap();
        let target = parent.join("reference");
        let lock_path = prepare_lock_path(&parent, target.file_name().unwrap());
        let other = parent.join("other");
        fs::write(&other, b"not a lock").unwrap();
        symlink(&other, &lock_path).unwrap();
        assert!(PrepareTargetLock::acquire(&target).is_err());
        fs::remove_file(&lock_path).unwrap();
        fs::create_dir(&lock_path).unwrap();
        assert!(PrepareTargetLock::acquire(&target).is_err());
    }

    #[test]
    fn atomic_publish_probe_uses_and_cleans_output_filesystem() {
        let temp = tempfile::tempdir().unwrap();
        match ensure_atomic_publish_supported(temp.path()) {
            Ok(()) => assert_eq!(fs::read_dir(temp.path()).unwrap().count(), 0),
            Err(crate::reference::ReferenceError::Io(error))
                if error.kind() == io::ErrorKind::Unsupported => {}
            Err(error) => panic!("unexpected publication probe error: {error}"),
        }
    }

    #[test]
    fn exclusive_publish_preserves_existing_target() {
        let temp = tempfile::tempdir().unwrap();
        match ensure_atomic_publish_supported(temp.path()) {
            Ok(()) => {}
            Err(crate::reference::ReferenceError::Io(error))
                if error.kind() == io::ErrorKind::Unsupported =>
            {
                return;
            }
            Err(error) => panic!("unexpected publication probe error: {error}"),
        }
        let source = temp.path().join("source");
        let target = temp.path().join("target");
        fs::create_dir(&source).unwrap();
        fs::write(source.join("new"), b"new").unwrap();
        fs::create_dir(&target).unwrap();
        fs::write(target.join("existing"), b"existing").unwrap();

        let error = renamore::rename_exclusive(&source, &target).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::AlreadyExists);
        assert_eq!(fs::read(target.join("existing")).unwrap(), b"existing");
        assert!(source.join("new").is_file());
    }

    #[test]
    fn publish_refuses_target_created_after_workspace_start() {
        let temp = tempfile::tempdir().unwrap();
        let target = temp.path().join("reference");
        let workspace = match PrepareWorkspace::create(target.clone()) {
            Ok(workspace) => workspace,
            Err(crate::reference::ReferenceError::Io(error))
                if error.kind() == io::ErrorKind::Unsupported =>
            {
                return;
            }
            Err(error) => panic!("unexpected workspace creation error: {error}"),
        };
        fs::write(workspace.root().join("completed"), b"new").unwrap();

        fs::create_dir(&target).unwrap();
        fs::write(target.join("sentinel"), b"existing").unwrap();

        let error = workspace.publish().unwrap_err();
        assert!(error.to_string().contains("already exists"));
        assert_eq!(fs::read(target.join("sentinel")).unwrap(), b"existing");
        assert!(!target.join("completed").exists());
    }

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
