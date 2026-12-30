//! Standard-format output for owned FragmentRecord streams.

pub mod bam;
pub(crate) mod bgzf;
pub(crate) use bam::{BamConsumer, BamOutputConfig};
pub(crate) use bam::{BamProjector, BamRecord, DuplicateState, DuplicateStates};

/// Case-preserving IUPAC complement, or zero for an invalid byte.
#[inline]
pub(crate) fn complement_base(base: u8) -> u8 {
    const COMPLEMENT: [u8; 256] = {
        let mut table = [0; 256];
        let pairs = b"ATCGRYSWKMBDHVNU";
        let mut i = 0;
        while i < pairs.len() {
            let a = pairs[i];
            let b = b"TAGCYRSWMKVHDBNA"[i];
            table[a as usize] = b;
            table[a.to_ascii_lowercase() as usize] = b.to_ascii_lowercase();
            i += 1;
        }
        table
    };
    COMPLEMENT[usize::from(base)]
}
