//! Standard-format output for owned FragmentRecord streams.

pub mod bam;
pub(crate) mod bgzf;
pub(crate) use bam::{BamConsumer, BamOutputConfig};
pub(crate) use bam::{BamProjector, BamRecord, DuplicateState, DuplicateStates};

/// Case-preserving IUPAC complement, or zero for an invalid byte.
pub(crate) fn complement_base(base: u8) -> u8 {
    let lower = base.is_ascii_lowercase();
    let upper = match base.to_ascii_uppercase() {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' | b'U' => b'A',
        b'R' => b'Y',
        b'Y' => b'R',
        b'S' => b'S',
        b'W' => b'W',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'D' => b'H',
        b'H' => b'D',
        b'V' => b'B',
        b'N' => b'N',
        _ => return 0,
    };
    if lower {
        upper.to_ascii_lowercase()
    } else {
        upper
    }
}
