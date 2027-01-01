//! BAM index selection for FragmentRecord output.

use super::BamOutputError;

use crate::reference::CanonicalReference;

pub(super) const CSI_MIN_SHIFT: u32 = 14;
const BAI_MAX_COORDINATE: u64 = 1_u64 << 29;
pub(super) const CSI_DEPTH: u32 = 6;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BamIndexKind {
    Bai,
    Csi { min_shift: u32, depth: u32 },
}

impl BamIndexKind {
    /// The width of the smallest bins, as a power of two, and the number of levels above them.
    pub(super) const fn geometry(self) -> (u32, u32) {
        match self {
            Self::Bai => (CSI_MIN_SHIFT, 5),
            Self::Csi { min_shift, depth } => (min_shift, depth),
        }
    }

    pub fn extension(self) -> &'static str {
        match self {
            Self::Bai => "bai",
            Self::Csi { .. } => "csi",
        }
    }
}

pub fn choose_index_kind(reference: &CanonicalReference) -> Result<BamIndexKind, BamOutputError> {
    if reference.contigs().len() > i32::MAX as usize {
        return Err(BamOutputError::Configuration(
            "too many reference sequences for BAM".into(),
        ));
    }
    choose_index_kind_for_lengths(
        reference
            .contigs()
            .iter()
            .map(|contig| (contig.name.as_str(), contig.base_length)),
    )
}

fn choose_index_kind_for_lengths<'a>(
    contigs: impl IntoIterator<Item = (&'a str, u64)>,
) -> Result<BamIndexKind, BamOutputError> {
    let mut max_length = 0_u64;
    for (name, base_length) in contigs {
        i32::try_from(base_length).map_err(|_| {
            BamOutputError::Configuration(format!(
                "BAM reference projection failed: contig {name} length {base_length} exceeds BAM signed 32-bit reference length"
            ))
        })?;
        max_length = max_length.max(base_length);
    }
    if max_length <= BAI_MAX_COORDINATE {
        return Ok(BamIndexKind::Bai);
    }
    // BAM reference lengths are positive i32 values. Depth 5 covers 2^29
    // bases; the next CSI depth covers 2^32 and suffices for every longer contig.
    Ok(BamIndexKind::Csi {
        min_shift: CSI_MIN_SHIFT,
        depth: CSI_DEPTH,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn csi_starts_beyond_bai_coordinate_limit() {
        assert!(matches!(
            choose_index_kind_for_lengths([("chr", i32::MAX as u64 + 1)]),
            Err(BamOutputError::Configuration(_))
        ));
        assert_eq!(
            choose_index_kind_for_lengths([("chr", BAI_MAX_COORDINATE)]).unwrap(),
            BamIndexKind::Bai,
        );
        assert_eq!(
            choose_index_kind_for_lengths([("chr-long", BAI_MAX_COORDINATE + 1)]).unwrap(),
            BamIndexKind::Csi {
                min_shift: 14,
                depth: 6
            }
        );
    }
}
