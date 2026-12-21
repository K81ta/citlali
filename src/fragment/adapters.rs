//! 3' read-through adapter candidates used by production runs.

#[cfg(test)]
use super::AdapterProfile;
use crate::input::ReadRole;

pub(crate) const fn is_adapter_base(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T')
}

#[derive(Debug, Clone, Copy)]
struct KnownAdapter {
    id: &'static str,
    sequence: &'static [u8],
}

/// Illumina adapter trimming sequences, grouped by the read in which they occur.
///
/// Sources:
/// https://support-docs.illumina.com/SHARE/AdapterSequences/Content/SingleIndexes.htm
/// https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-DNAMethyl.htm
/// https://support-docs.illumina.com/SHARE/AdapterSequences/Content/Nextera_Illumina-Sequences.htm
const R1_KNOWN: &[KnownAdapter] = &[
    KnownAdapter {
        id: "truseq-r1",
        sequence: b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",
    },
    KnownAdapter {
        id: "truseq-dna-methylation-r1",
        sequence: b"AGATCGGAAGAGCACACGTCTGAAC",
    },
    KnownAdapter {
        id: "illumina-prep-nextera",
        sequence: b"CTGTCTCTTATACACATCT",
    },
    KnownAdapter {
        id: "dna-pcr-free-prep-secondary",
        sequence: b"ATGTGTATAAGAGACA",
    },
];

const R2_KNOWN: &[KnownAdapter] = &[
    KnownAdapter {
        id: "truseq-r2",
        sequence: b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
    },
    KnownAdapter {
        id: "truseq-dna-methylation-r2",
        sequence: b"AGATCGGAAGAGCGTCGTGTAGGGA",
    },
    KnownAdapter {
        id: "illumina-prep-nextera",
        sequence: b"CTGTCTCTTATACACATCT",
    },
    KnownAdapter {
        id: "dna-pcr-free-prep-secondary",
        sequence: b"ATGTGTATAAGAGACA",
    },
];

/// Candidate selection for one read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MateAdapter<'a> {
    Known,
    None,
    Sequence(&'a [u8]),
}

/// Adapter detection policy for the read pair.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AdapterCandidateSource<'a> {
    #[cfg(test)]
    Explicit(AdapterProfile<'a>),
    #[cfg(test)]
    KnownIllumina,
    PerMate([MateAdapter<'a>; 2]),
}

impl<'a> AdapterCandidateSource<'a> {
    /// Visits the exact candidates used by matching and artifact provenance.
    pub fn for_each_candidate(self, role: ReadRole, mut visit: impl FnMut(&str, &[u8])) {
        let source = match self {
            #[cfg(test)]
            Self::Explicit(profile) => match role {
                ReadRole::R1 => profile.r1,
                ReadRole::R2 => profile.r2,
            }
            .map_or(MateAdapter::None, MateAdapter::Sequence),
            #[cfg(test)]
            Self::KnownIllumina => MateAdapter::Known,
            Self::PerMate(sources) => sources[role.index()],
        };
        match source {
            MateAdapter::None => {}
            MateAdapter::Sequence(sequence) => visit("user", sequence),
            MateAdapter::Known => {
                let candidates = match role {
                    ReadRole::R1 => R1_KNOWN,
                    ReadRole::R2 => R2_KNOWN,
                };
                for candidate in candidates {
                    visit(candidate.id, candidate.sequence);
                }
            }
        }
    }
}
