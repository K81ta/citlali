//! Screen an affine alignment by following all diagonals in its band.
//! Each bit represents one possible shift. An interval that exhausts all
//! shifts costs a substitution, a gap or a clipped end. A new interval may
//! start on any diagonal, so the screen can underestimate the true loss.
use super::*;

// Pack 64 reference bases at a time, with room for every shift and for
// either nibble of the first byte. Advance by a whole number of bytes.
const GROUP: usize = 64 - 2 * banded_sw::W - 2;
// A clip reaching the first or last interior base loses at least four
// matches, worth eight points, even without a clip-opening penalty.
const EDGE: usize = 3;

pub(super) struct Blocks<'a> {
    read: &'a Prepared,
    mode: AnalysisMode,
    codes: [u8; MAX_BASES],
}

impl<'a> Blocks<'a> {
    pub(super) fn new(query: &'a Prepared, mode: AnalysisMode) -> Self {
        let bases = query.bases();
        let mut result = Self {
            read: query,
            mode,
            codes: [0; MAX_BASES],
        };
        for (dest, &base) in result.codes.iter_mut().zip(bases) {
            *dest = match base {
                b'A' => 1,
                b'C' => 2,
                b'G' => 3,
                b'T' => 4,
                _ => 0,
            };
        }
        result
    }

    #[inline]
    pub(super) fn loss(&self, reference: &CanonicalReference, start: i64, target: i32) -> i32 {
        let Ok(first) = usize::try_from(start + EDGE as i64 - banded_sw::W as i64) else {
            return 0;
        };
        let n = self.read.bases().len();
        if n < 2 * EDGE + 4 {
            return 0;
        }
        let groups = (n - 2 * EDGE).div_ceil(GROUP);
        let bytes = (groups - 1) * (GROUP / 2) + 32;
        let Some(window) = reference.packed_bases().get(first / 2..first / 2 + bytes) else {
            return 0;
        };
        #[cfg(target_arch = "x86_64")]
        if std::is_x86_feature_detected!("bmi2") {
            // SAFETY: runtime feature detection above.
            return unsafe { self.fast(window, first % 2, target) };
        }
        self.scan(window, first % 2, target, portable)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "bmi2")]
    unsafe fn fast(&self, bytes: &[u8], phase: usize, target: i32) -> i32 {
        self.scan(bytes, phase, target, |word| {
            std::arch::x86_64::_pext_u64(word | (word >> 2), 0x1111_1111_1111_1111)
        })
    }

    #[inline(always)]
    fn scan(&self, bytes: &[u8], phase: usize, target: i32, pack: impl Fn(u64) -> u64) -> i32 {
        // Adjacent intervals can share an insertion. Two inserted
        // bases cost 6 + 4*2, so charge at most seven per interval.
        // Every further interval consumes at least four more bases.
        let mut loss = 0;
        let mut cost = 7;
        let mut remaining = 0;
        let all = u64::MAX << (63 - 2 * banded_sw::W);
        let both = matches!(self.mode, AnalysisMode::Meth | AnalysisMode::Dna);
        let first = if both || self.read.arm.chemistry == ChemistryComparison::C2T {
            all
        } else {
            0
        };
        let second = if both || self.read.arm.chemistry == ChemistryComparison::G2A {
            all
        } else {
            0
        };
        let mut matches = first;
        let mut opposite = second;
        let end = self.read.bases().len() - EDGE;
        for (i, chunk) in self.codes[EDGE..end].chunks(GROUP).enumerate() {
            let words = bytes[i * (GROUP / 2)..].first_chunk::<32>().unwrap();
            let mut purines = 0;
            let mut weak = 0;
            for &bytes in words.as_chunks::<8>().0 {
                let w = u64::from_be_bytes(bytes);
                if !CanonicalReference::definite(w) {
                    return loss;
                }
                purines = (purines << 16) | pack(w);
                weak = (weak << 16)
                    | pack((w & 0x1111_1111_1111_1111) | ((w >> 3) & 0x1111_1111_1111_1111));
            }
            let g = purines & !weak;
            let c = !purines & !weak;
            // A/T can also match G/C at CpG. Give the benefit of
            // unknown context to the first and last packed positions.
            let options = [
                u64::MAX,
                purines & (weak | (c >> 1) | (1 << 63)),
                !purines,
                g,
                !purines,
            ];
            let other = [
                u64::MAX,
                purines,
                c,
                purines,
                !purines & (weak | (g << 1) | 1),
            ];
            for (k, &b) in chunk.iter().enumerate() {
                let code = usize::from(b);
                matches &= options[code] << (k + phase);
                opposite &= other[code] << (k + phase);
                cost = cost.min(self.read.penalties()[EDGE + i * GROUP + k]);
                remaining += 1;
                if matches | opposite == 0 && remaining >= 4 {
                    loss += i32::from(cost);
                    remaining = 0;
                    cost = 7;
                    matches = first;
                    opposite = second;
                }
            }
            if loss >= target {
                break;
            }
        }
        loss
    }
}

fn portable(word: u64) -> u64 {
    let bits = (word | (word >> 2)) & 0x1111_1111_1111_1111;
    let bits = (bits | bits >> 3) & 0x0303_0303_0303_0303;
    let bits = (bits | bits >> 6) & 0x000f_000f_000f_000f;
    let bits = (bits | bits >> 12) & 0x0000_00ff_0000_00ff;
    (bits | bits >> 24) & 0xffff
}

#[cfg(test)]
mod tests {
    use super::super::tests::TEMPLATE;
    use super::*;
    use crate::reference::packed_base_at;

    fn read(bases: &[u8], q: &[u8]) -> Prepared {
        Prepared::new(
            Arm {
                orientation: GenomicOrientation::Forward,
                chemistry: ChemistryComparison::C2T,
            },
            bases,
            q,
            &COSTS,
        )
    }

    // Minimize loss over every start, end and edit path in the band.
    // This independent scalar recurrence charges no clip opening and
    // needs neither a retained seed nor a match on the central diagonal.
    fn oracle(
        query: &Prepared,
        reference: &CanonicalReference,
        start: u64,
        chem: ChemistryComparison,
    ) -> i32 {
        const N: usize = 2 * banded_sw::W + 1;
        let mut h = [0; N + 1];
        let mut ins = [i32::MAX / 2; N + 1];
        let n = query.bases().len();
        let mut best = 2 * n as i32;
        for (i, &base) in query.bases().iter().enumerate() {
            let mut del = i32::MAX / 2;
            let mut left = i32::MAX / 2;
            h[N] = i32::MAX / 2;
            for d in 0..N {
                let x = start + (i + d) as u64 - banded_sw::W as u64;
                let symbol = packed_base_at(reference.packed_bases(), x);
                let matches = super::super::super::verify::accepted(base, chem) & symbol != 0
                    || residual::neutral_base(chem, base, x, reference);
                let penalty = if matches {
                    0
                } else {
                    i32::from(query.penalties()[i])
                };
                del = (left + 8).min(del + 2);
                ins[d] = (h[d + 1] + 10).min(ins[d + 1] + 4);
                left = (h[d].min(2 * i as i32) + penalty).min(ins[d]).min(del);
                h[d] = left;
                best = best.min(left + 2 * (n - i - 1) as i32);
            }
        }
        best
    }

    #[test]
    fn partial_groups_bound_the_best_alignment_on_both_packing_phases() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("idx");
        let fasta = dir.path().join("ref.fa");
        let genome = TEMPLATE.repeat(4);
        std::fs::write(&fasta, [b">ref\n", &genome[..], b"\n"].concat()).unwrap();
        crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let mut bases = genome[32..32 + MAX_BASES].to_vec();
        for pair in bases.chunks_mut(13) {
            pair[0] = crate::output::complement_base(pair[0]);
        }
        for n in [9, 10, 35, 36, 37, 65, 66, 67, 100, 125, 150, MAX_BASES] {
            let query = read(&bases[..n], &vec![40; n]);
            let blocks = Blocks::new(&query, AnalysisMode::MethDirectional);
            for start in [32, 33] {
                let exact = oracle(&query, &reference, start, ChemistryComparison::C2T);
                let loss = blocks.loss(&reference, start as i64, i32::MAX);
                assert!(loss <= exact, "length {n}, start {start}, {loss} > {exact}");
            }
        }
    }

    #[test]
    fn all_binary_reference_cores_and_every_affine_path_bound_both_alphabets() {
        let mut genome = Vec::new();
        for bits in 0..256 {
            let mut window = TEMPLATE.to_vec();
            for j in 0..8 {
                window[48 + j] = if bits & (1 << j) == 0 { b'A' } else { b'C' };
            }
            genome.extend(window);
        }
        genome.extend_from_slice(TEMPLATE);
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("ref.fa");
        let root = dir.path().join("ref");
        std::fs::write(&fasta, [b">toy\n".as_slice(), &genome].concat()).unwrap();
        crate::reference::prepare_reference(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let mut quality = [40; 90];
        quality[28] = 10;
        let shifted = read(&TEMPLATE[24..114], &quality);
        let deleted = read(
            &[&TEMPLATE[24..49], &TEMPLATE[50..80], &TEMPLATE[81..116]].concat(),
            &quality,
        );
        let unrelated = read(&[b'A'; 90], &quality);
        let mut force = false;
        for query in [&shifted, &deleted, &unrelated] {
            let blocks = Blocks::new(query, AnalysisMode::Meth);
            for bits in 0..256 {
                let start = (bits * TEMPLATE.len() + 17 + bits % 16) as u64;
                let exact = [ChemistryComparison::C2T, ChemistryComparison::G2A]
                    .map(|chem| oracle(query, &reference, start, chem))
                    .into_iter()
                    .min()
                    .unwrap();
                let loss = blocks.loss(&reference, start as i64, i32::MAX);
                assert!(loss <= exact, "{bits} {loss} > {exact}");
                let x = start as usize + EDGE - banded_sw::W;
                assert_eq!(
                    loss,
                    blocks.scan(
                        &reference.packed_bases()[x / 2..],
                        x % 2,
                        i32::MAX,
                        portable
                    )
                );
                force |= loss > 2 * banded_sw::GAP_OPEN;
            }
        }
        assert!(force);
        // An intact shifted copy and two one-base deletions are both
        // inside the band, despite not following the nominated start.
        let x = 256 * TEMPLATE.len() as u64 + 24;
        let clean = read(&TEMPLATE[70..140], &[40; 70]);
        assert_eq!(
            Blocks::new(&clean, AnalysisMode::Meth).loss(&reference, 63, 18),
            0
        );
        assert_eq!(
            oracle(&deleted, &reference, x, ChemistryComparison::C2T),
            16
        );
        assert!(
            Blocks::new(&deleted, AnalysisMode::Meth).loss(&reference, x as i64, i32::MAX) <= 16
        );
    }
}
