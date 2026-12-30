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
#[inline]
pub(crate) fn reference_context(
    reference: &CanonicalReference,
    contig: &ContigRecord,
    coordinate: u64,
    chemistry: Conversion,
) -> Result<Option<CytosineContext>, ReferenceError> {
    Ok(classified_context(reference, contig, coordinate, chemistry)?.map(|site| site.context))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct ClassifiedContext {
    pub context: CytosineContext,
    pub is_cpy: bool,
}

impl ClassifiedContext {
    fn new(context: CytosineContext, second_is_y: bool) -> Self {
        let is_cpy = matches!(context, CytosineContext::Chg | CytosineContext::Chh) && second_is_y;
        Self { context, is_cpy }
    }
}

#[inline]
pub(crate) fn classified_context(
    reference: &CanonicalReference,
    contig: &ContigRecord,
    coordinate: u64,
    chemistry: Conversion,
) -> Result<Option<ClassifiedContext>, ReferenceError> {
    if coordinate >= contig.base_length {
        return Err(ReferenceError::Invalid(format!(
            "requested base crosses contig {}",
            contig.name,
        )));
    }
    // An interior triplet fits in two adjacent bytes in either phase.
    // Adjacent coordinates share the packed flanks without decoding them
    // to ASCII or complementing a second time on the reverse strand.
    let start = match chemistry {
        Conversion::C2T if contig.base_length - coordinate >= 3 => coordinate,
        Conversion::G2A if coordinate >= 2 => coordinate - 2,
        _ => return context_at_edge(reference, contig, coordinate, chemistry),
    };
    let global = contig.base_offset + start;
    let at = (global / 2) as usize;
    let pair = u16::from_be_bytes(reference.packed_bases()[at..at + 2].try_into().unwrap());
    let triplet = pair >> (4 * (1 - (global & 1)));
    let a = (triplet >> 8) & 15;
    let b = (triplet >> 4) & 15;
    let c = triplet & 15;
    let (canonical, target, third, g) = match chemistry {
        Conversion::C2T => (a, 2, c, 4),
        Conversion::G2A => (c, 4, a, 2),
    };
    if canonical != 0 && canonical != target {
        return Ok(None);
    }
    if canonical == 0 || b == 0 || third == 0 {
        // Preserve the first invalid-code error in strand order.
        return context_at_edge(reference, contig, coordinate, chemistry);
    }
    let context = if b == g {
        CytosineContext::Cg
    } else if !b.is_power_of_two() || !third.is_power_of_two() {
        CytosineContext::Unresolved
    } else if third == g {
        CytosineContext::Chg
    } else {
        CytosineContext::Chh
    };
    let second_is_y = match chemistry {
        Conversion::C2T => matches!(b, 2 | 8),
        Conversion::G2A => matches!(b, 4 | 1),
    };
    Ok(Some(ClassifiedContext::new(context, second_is_y)))
}

fn context_at_edge(
    reference: &CanonicalReference,
    contig: &ContigRecord,
    coordinate: u64,
    chemistry: Conversion,
) -> Result<Option<ClassifiedContext>, ReferenceError> {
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
    Ok(Some(ClassifiedContext::new(
        classify_oriented_context(&oriented[..length as usize]),
        matches!(oriented[1], b'C' | b'T'),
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
    fn packed_context_matches_decoding_for_every_iupac_triplet() {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("test.fa");
        let root = dir.path().join("ref");
        let mut sequence = b">triplets\n".to_vec();
        let alphabet = b"ACMGRSVTWYHKDBN";
        for &a in alphabet {
            for &b in alphabet {
                for &c in alphabet {
                    sequence.extend_from_slice(&[a, b, c, a, b, c]);
                }
            }
        }
        std::fs::write(&fasta, sequence).unwrap();
        crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let contig = &reference.contigs()[0];
        for i in 0..contig.base_length {
            for chem in [Conversion::C2T, Conversion::G2A] {
                assert_eq!(
                    classified_context(&reference, contig, i, chem).unwrap(),
                    context_at_edge(&reference, contig, i, chem).unwrap()
                );
            }
        }
    }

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
            ("CCG", "CGG", Chg),
            ("CTG", "CAG", Chg),
            ("CCA", "TGG", Chh),
            ("CTA", "TAG", Chh),
            ("CTN", "NAG", Unresolved),
            ("CCN", "NGG", Unresolved),
            ("CYA", "TRG", Unresolved),
            ("CT", "AG", Unresolved),
            ("CC", "GG", Unresolved),
            ("CGN", "NCG", Cg),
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
        for (i, (forward, reverse, context)) in cases.into_iter().enumerate() {
            let expected = ClassifiedContext {
                context,
                is_cpy: matches!(forward, "CCA" | "CTA" | "CCG" | "CTG"),
            };
            let forward_contig = reference.contig_by_internal_id(2 * i as u64).unwrap();
            let reverse_contig = reference.contig_by_internal_id(2 * i as u64 + 1).unwrap();
            assert_eq!(
                classified_context(&reference, forward_contig, 0, Conversion::C2T).unwrap(),
                Some(expected)
            );
            assert_eq!(
                classified_context(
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
