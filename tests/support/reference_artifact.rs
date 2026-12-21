use citlali::reference::{load_manifest, CanonicalReference, ReferenceSummary};
use citlali::search::{SearchIndex, SearchSpace, INDEX_FILE_NAME};
use sha2::{Digest, Sha256};
use std::fs;
use std::io;
use std::path::Path;

pub fn check_artifact(
    root: &Path,
) -> Result<(ReferenceSummary, [bool; 3]), Box<dyn std::error::Error>> {
    let manifest = load_manifest(root)?;
    let reference = CanonicalReference::open(root)?;
    for component in [
        &manifest.components.contigs,
        &manifest.components.bases,
        &manifest.components.mask,
    ] {
        check_component(
            &root.join(&component.path),
            component.bytes,
            &component.sha256,
        )?;
    }
    let mut present = [false; 3];
    for (slot, (space, component)) in present.iter_mut().zip([
        (SearchSpace::Dna, &manifest.components.dna),
        (SearchSpace::C2t, &manifest.components.c2t),
        (SearchSpace::G2a, &manifest.components.g2a),
    ]) {
        if let Some(component) = component.complete() {
            let path = root
                .join("search")
                .join(space.directory_name())
                .join(INDEX_FILE_NAME);
            check_component(&path, component.bytes, &component.sha256)?;
            SearchIndex::open(root, space, reference.reference_id())?;
            *slot = true;
        }
    }
    Ok((manifest.reference, present))
}

fn check_component(path: &Path, bytes: u64, sha256: &str) -> io::Result<()> {
    let payload = fs::read(path)?;
    use std::fmt::Write as _;
    let digest = Sha256::digest(&payload);
    let mut label = String::from("sha256:");
    for byte in digest {
        write!(&mut label, "{byte:02x}").unwrap();
    }
    if payload.len() as u64 != bytes || label != sha256 {
        return Err(io::Error::other(format!(
            "component bytes or checksum differ: {}",
            path.display()
        )));
    }
    Ok(())
}
