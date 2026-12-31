//! Exclude distant affine competitors without assuming they retain a seed.
//! Both conversions, including opposite CpG refunds, preserve purine class.
//! A block absent from every diagonal in the band must pay for a mismatch,
//! a gap inside the block, or a clipped end. Allow a different shift and
//! chemistry for every block. Even contig-crossing matches are harmless.
use super::*;

const STRIDE: usize = 10;
const GROUP: usize = 3 * STRIDE;
const WIDTH: usize = 9;
// An end clip intersecting k blocks loses at least 4k rewards
// of two points each, even without charging an opening.
const EDGE: usize = 3;
const _: () = assert!(GROUP + 2 * banded_sw::W < 64);

#[derive(Clone, Copy, Default)]
struct Block {
    pyrimidines: [u64; WIDTH],
    cost: i32,
}

pub(super) struct Blocks<'a> {
    read: &'a Prepared,
    codes: [u8; MAX_BASES],
    groups: [[Block; 3]; MAX_BASES.div_ceil(GROUP)],
    len: usize,
}

impl<'a> Blocks<'a> {
    pub(super) fn new(query: &'a Prepared) -> Self {
        let bases = query.bases();
        let mut result = Self {
            read: query,
            codes: [0; MAX_BASES],
            groups: [[Block::default(); 3]; MAX_BASES.div_ceil(GROUP)],
            len: 0,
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
        for (i, block) in result.groups.iter_mut().flatten().enumerate() {
            let start = EDGE + i * STRIDE;
            let end = start + WIDTH;
            if end + EDGE > bases.len() {
                break;
            }
            block.cost = banded_sw::GAP_OPEN;
            for (j, &b) in bases[start..end].iter().enumerate() {
                block.pyrimidines[j] = match b {
                    b'A' | b'G' => 0,
                    b'C' | b'T' => u64::MAX,
                    _ => {
                        block.cost = 0;
                        break;
                    }
                };
                block.cost = block.cost.min(i32::from(query.penalties()[start + j]));
            }
            result.len = i / 3 + 1;
        }
        result
    }

    #[inline]
    pub(super) fn loss(&self, reference: &CanonicalReference, start: i64, target: i32) -> i32 {
        let Ok(first) = usize::try_from(start + EDGE as i64 - banded_sw::W as i64) else {
            return 0;
        };
        let bytes = reference.packed_bases();
        let Some(window) = bytes.get(first / 2..first / 2 + self.len * (GROUP / 2) + 17) else {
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
        let mut loss = 0;
        for (i, group) in self.groups[..self.len].iter().enumerate() {
            let words = bytes[i * (GROUP / 2)..].first_chunk::<32>().unwrap();
            let mut purines = 0;
            for &bytes in words.as_chunks::<8>().0 {
                let word = u64::from_be_bytes(bytes);
                if !CanonicalReference::definite(word) {
                    return loss;
                }
                purines = (purines << 16) | pack(word);
            }
            for (k, b) in group.iter().enumerate() {
                let bits = purines << (phase + k * STRIDE);
                let mut matches = u64::MAX << (63 - 2 * banded_sw::W);
                for (j, &mask) in b.pyrimidines.iter().enumerate() {
                    matches &= (bits << j) ^ mask;
                }
                // One deleted run can break only one block. An inserted
                // run spanning k >= 2 blocks consumes at least 2k-1 bases
                // (one spacer between blocks), costing 6+4(2k-1) >= 8k.
                if matches == 0 {
                    loss += b.cost;
                }
            }
            if loss >= target {
                return loss;
            }
        }
        if self.len > 0 {
            loss = loss.max(self.greedy(bytes, phase, target, pack));
        }
        loss
    }

    // When fixed blocks are inconclusive, keep a bit per possible
    // diagonal for each alphabet. Reset both sets as soon as no single
    // diagonal can span the current interval. Adjacent intervals each
    // charge at most seven: an insertion crossing their boundary costs
    // >= 6 + 4*2. Each additional interval consumes >= four more bases.
    #[inline(always)]
    fn greedy(&self, bytes: &[u8], phase: usize, target: i32, pack: impl Fn(u64) -> u64) -> i32 {
        let mut loss = 0;
        let mut cost = 7;
        let mut remaining = 0;
        let all = u64::MAX << (63 - 2 * banded_sw::W);
        let mut matches = all;
        let mut opposite = all;
        let bases = self.read.bases();
        let end = (bases.len() - EDGE).min(EDGE + self.len * GROUP);
        for (i, chunk) in self.codes[EDGE..end].chunks(GROUP).enumerate() {
            let words = bytes[i * (GROUP / 2)..].first_chunk::<32>().unwrap();
            let mut purines = 0;
            let mut weak = 0;
            for &bytes in words.as_chunks::<8>().0 {
                let w = u64::from_be_bytes(bytes);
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
                0,
                0,
                0,
            ];
            let other = [
                u64::MAX,
                purines,
                c,
                purines,
                !purines & (weak | (g << 1) | 1),
                0,
                0,
                0,
            ];
            for (k, &b) in chunk.iter().enumerate() {
                let code = usize::from(b & 7);
                matches &= options[code] << (k + phase);
                opposite &= other[code] << (k + phase);
                cost = cost.min(self.read.penalties()[EDGE + i * GROUP + k]);
                remaining += 1;
                if matches | opposite == 0 && remaining >= 4 {
                    loss += i32::from(cost);
                    remaining = 0;
                    cost = 7;
                    matches = all;
                    opposite = all;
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
            let blocks = Blocks::new(query);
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
        assert_eq!(Blocks::new(&clean).loss(&reference, 63, 18), 0);
        assert_eq!(
            oracle(&deleted, &reference, x, ChemistryComparison::C2T),
            16
        );
        assert!(Blocks::new(&deleted).loss(&reference, x as i64, i32::MAX) <= 16);
    }
}
