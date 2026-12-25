//! Canonical cytosine context for direct FragmentRecord evidence.

use super::CytosineContext;
use crate::reference::{CanonicalReference, ContigRecord, ReferenceError};

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Conversion {
    C2T,
    G2A,
}

impl Conversion {
    pub(crate) fn bases(self) -> (u8, u8) {
        match self {
            Self::C2T => (b'C', b'T'),
            Self::G2A => (b'G', b'A'),
        }
    }
}

/// Express a canonical raw observation on the reference strand used for chemistry.
pub(crate) fn reference_strand_base(
    raw: &crate::fragment_record::RawObservation,
    orientation: crate::fragment_record::GenomicOrientation,
) -> Option<u8> {
    let mut base = raw.base.to_ascii_uppercase();
    if raw.complement_to_fragment {
        base = complement_base(base)?;
    }
    if orientation == crate::fragment_record::GenomicOrientation::Reverse {
        base = complement_base(base)?;
    }
    Some(base)
}

/// Return the context of a cytosine on the chemistry's canonical strand,
/// or no site when the observation does not refer to a cytosine.
pub(crate) fn reference_context(
    reference: &CanonicalReference,
    contig: &ContigRecord,
    coordinate: u64,
    chemistry: Conversion,
) -> Result<Option<CytosineContext>, ReferenceError> {
    if coordinate >= contig.base_length {
        return Err(ReferenceError::Invalid(format!(
            "requested base crosses contig {}",
            contig.name,
        )));
    }
    let decode = |position| reference.base_at(contig.base_offset + position);
    let canonical = decode(coordinate)?;
    if canonical.to_ascii_uppercase() != chemistry.bases().0 {
        return Ok(None);
    }
    let length = match chemistry {
        Conversion::C2T => (contig.base_length - coordinate).min(3),
        Conversion::G2A => coordinate.min(2) + 1,
    };
    let mut oriented = [b'C', 0, 0];
    for (offset, slot) in (1..length).zip(&mut oriented[1..]) {
        *slot = match chemistry {
            Conversion::C2T => decode(coordinate + offset)?,
            // Keep unknown flanks for the classifier: CG needs only the next base.
            Conversion::G2A => complement_base(decode(coordinate - offset)?).unwrap_or(b'N'),
        };
    }
    Ok(Some(classify_oriented_context(
        &oriented[..length as usize],
    )))
}

fn classify_oriented_context(oriented: &[u8]) -> CytosineContext {
    if oriented.len() < 2 {
        return CytosineContext::Unresolved;
    }
    let second = oriented[1].to_ascii_uppercase();
    if second == b'G' {
        return CytosineContext::Cg;
    }
    if !is_h(second) || oriented.len() < 3 {
        return CytosineContext::Unresolved;
    }
    let third = oriented[2].to_ascii_uppercase();
    if third == b'G' {
        CytosineContext::Chg
    } else if is_h(third) {
        CytosineContext::Chh
    } else {
        CytosineContext::Unresolved
    }
}

pub(super) fn complement_base(base: u8) -> Option<u8> {
    match base.to_ascii_uppercase() {
        b'A' => Some(b'T'),
        b'C' => Some(b'G'),
        b'G' => Some(b'C'),
        b'T' | b'U' => Some(b'A'),
        _ => None,
    }
}

const fn is_h(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'T')
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn canonical_context_covers_both_conversion_directions() {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("reference.fa");
        let artifact = dir.path().join("reference.ref");
        std::fs::write(&fasta, b">chr1\nCGCAGCTGC\n>chr2\nGNCGN\n").unwrap();
        crate::reference::prepare_reference(&fasta, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let contig = reference.contig_by_internal_id(0).unwrap();
        assert_eq!(
            reference_context(&reference, contig, 0, Conversion::C2T).unwrap(),
            Some(CytosineContext::Cg)
        );
        assert_eq!(
            reference_context(&reference, contig, 2, Conversion::C2T).unwrap(),
            Some(CytosineContext::Chg)
        );
        assert_eq!(
            reference_context(&reference, contig, 4, Conversion::G2A).unwrap(),
            Some(CytosineContext::Chg)
        );
        assert_eq!(
            reference_context(&reference, contig, 7, Conversion::C2T).unwrap(),
            None
        );
        // Do not read across contig boundaries even if the next base is G.
        assert_eq!(
            reference_context(&reference, contig, 8, Conversion::C2T).unwrap(),
            Some(CytosineContext::Unresolved)
        );
        assert!(reference_context(&reference, contig, 9, Conversion::C2T).is_err());
        let next = reference.contig_by_internal_id(1).unwrap();
        assert_eq!(
            reference_context(&reference, next, 0, Conversion::G2A).unwrap(),
            Some(CytosineContext::Unresolved)
        );
        for (coordinate, chemistry) in [(2, Conversion::C2T), (3, Conversion::G2A)] {
            assert_eq!(
                reference_context(&reference, next, coordinate, chemistry).unwrap(),
                Some(CytosineContext::Cg)
            );
        }
    }

    #[test]
    fn context_requires_only_the_bases_needed_for_its_class() {
        use CytosineContext::{Cg, Chg, Chh, Unresolved};
        let cases = [
            ("CG", "CG", Cg),
            ("C", "G", Unresolved),
            ("CNG", "CNG", Unresolved),
            ("CAN", "NTG", Unresolved),
            ("CAG", "CTG", Chg),
            ("CAA", "TTG", Chh),
        ];
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("reference.fa");
        let artifact = dir.path().join("reference.ref");
        let mut sequences = String::new();
        for (i, (forward, reverse, _)) in cases.into_iter().enumerate() {
            sequences.push_str(&format!(">forward{i}\n{forward}\n>reverse{i}\n{reverse}\n"));
        }
        std::fs::write(&fasta, sequences).unwrap();
        crate::reference::prepare_reference(&fasta, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        for (i, (_, reverse, expected)) in cases.into_iter().enumerate() {
            let forward_contig = reference.contig_by_internal_id(2 * i as u64).unwrap();
            let reverse_contig = reference.contig_by_internal_id(2 * i as u64 + 1).unwrap();
            assert_eq!(
                reference_context(&reference, forward_contig, 0, Conversion::C2T).unwrap(),
                Some(expected)
            );
            assert_eq!(
                reference_context(
                    &reference,
                    reverse_contig,
                    reverse.len() as u64 - 1,
                    Conversion::G2A,
                )
                .unwrap(),
                Some(expected)
            );
        }
    }
}
