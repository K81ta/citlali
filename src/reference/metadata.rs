use super::contigs::{read_contig_header, validate_header, ContigHeader};
use super::contract::{load_manifest, Manifest};
use super::error::{invalid, Result};
use std::fs;
use std::path::Path;

pub(super) fn load_artifact_metadata(root: &Path) -> Result<(Manifest, ContigHeader)> {
    let manifest = load_manifest(root)?;
    let header = read_contig_header(&root.join(&manifest.components.contigs.path))?;
    validate_header(&header)?;
    if header.contig_count != manifest.reference.contig_count
        || header.total_base_count != manifest.reference.base_count
    {
        return Err(invalid(
            "contig header does not match manifest reference summary",
        ));
    }
    validate_component_sizes(root, &manifest, &header)?;
    Ok((manifest, header))
}

fn validate_component_sizes(root: &Path, manifest: &Manifest, header: &ContigHeader) -> Result<()> {
    let expected_contigs = 48_u64
        .checked_add(
            header
                .contig_count
                .checked_mul(48)
                .ok_or_else(|| invalid("contigs.bin expected size overflow"))?,
        )
        .and_then(|value| value.checked_add(header.string_pool_size))
        .ok_or_else(|| invalid("contigs.bin expected size overflow"))?;
    let expected_bases = header
        .total_base_count
        .checked_add(1)
        .ok_or_else(|| invalid("bases.bin expected size overflow"))?
        / 2;
    let expected_mask = header
        .total_base_count
        .checked_add(7)
        .ok_or_else(|| invalid("mask.bin expected size overflow"))?
        / 8;
    for (name, component, expected_size) in [
        (
            "contigs.bin",
            &manifest.components.contigs,
            expected_contigs,
        ),
        ("bases.bin", &manifest.components.bases, expected_bases),
        ("mask.bin", &manifest.components.mask, expected_mask),
    ] {
        let actual = fs::metadata(root.join(&component.path))?.len();
        if actual != expected_size {
            return Err(invalid(format!(
                "{name} size mismatch: expected {expected_size}, found {actual}"
            )));
        }
        if component.bytes != actual {
            return Err(invalid(format!(
                "manifest size mismatch for {name}: expected {}, found {actual}",
                component.bytes
            )));
        }
    }
    Ok(())
}
