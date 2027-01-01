//! Reference-free physical geometry; coordinates precede provenance masking.

use super::{definite_base, FragmentExtent, MateAdapter, ADAPTER_MIN_ALIGNED_BASES};
use crate::input::{FragmentView, ReadRole};

// Ungapped raw evidence requires informative pairs and a decisive competing-offset margin.
pub(crate) const MIN_OVERLAP_BASES: usize = 12;
const MIN_OVERLAP_PHRED: u8 = 10;
const MIN_OVERLAP_SCORE: i64 = 120;
const MIN_OVERLAP_MARGIN: i64 = 60;
const MATCH_SCORE: i64 = 12;
const LANES: usize = 32;
const PAD: usize = LANES - 1;

/// Reused by one worker. A single allocation holds both oriented sequences,
/// their Phreds (zero marks invalid columns), and one mismatch bit per lane.
#[derive(Default)]
pub struct OverlapScratch {
    bytes: Vec<u8>,
}

impl OverlapScratch {
    pub fn capacity_bytes(&self) -> usize {
        self.bytes.capacity()
    }

    pub(super) fn required_bytes(a: usize, b: usize) -> usize {
        a.saturating_add(b)
            .saturating_add(2 * PAD)
            .saturating_mul(2)
            .saturating_add(a.min(b).div_ceil(LANES) * 4)
    }

    fn prepare(
        &mut self,
        sequences: [&[u8]; 2],
        qualities: [&[u8]; 2],
    ) -> ([Profile<'_>; 2], &mut [[u8; 4]]) {
        let [a, b] = sequences.map(<[u8]>::len);
        let needed = Self::required_bytes(a, b);
        if needed > self.capacity_bytes() {
            self.bytes.reserve_exact(needed - self.bytes.len());
        }
        if needed > self.bytes.len() {
            self.bytes.resize(needed, 0);
        }
        let (left, rest) = self.bytes[..needed].split_at_mut(2 * (a + PAD));
        let (right, masks) = rest.split_at_mut(2 * (b + PAD));
        let reads = [
            Profile::new::<false>(left, sequences[0], qualities[0]),
            Profile::new::<true>(right, sequences[1], qualities[1]),
        ];
        (reads, masks.as_chunks_mut::<4>().0)
    }
}

#[derive(Clone, Copy)]
struct Profile<'a> {
    bases: &'a [u8],
    phred: &'a [u8],
    #[cfg(target_arch = "x86_64")]
    high: bool,
}

impl<'a> Profile<'a> {
    fn new<const REVERSE: bool>(bytes: &'a mut [u8], sequence: &[u8], quality: &[u8]) -> Self {
        let n = sequence.len();
        let (bases, phred) = bytes.split_at_mut(n + PAD);
        debug_assert_eq!(n, quality.len());
        #[cfg(target_arch = "x86_64")]
        let mut high = true;
        for (i, (&raw, &q)) in sequence.iter().zip(quality).enumerate() {
            let j = if REVERSE { n - 1 - i } else { i };
            let base = definite_base(raw);
            // FASTQ ingestion has validated Phred+33 for both mates.
            let q = q - b'!';
            phred[j] = if q >= MIN_OVERLAP_PHRED && base.is_some() {
                q
            } else {
                0
            };
            #[cfg(target_arch = "x86_64")]
            {
                high &= phred[j] >= 30;
            }
            bases[j] = if REVERSE { base.map(complement) } else { base }.unwrap_or(0);
        }
        Self {
            bases,
            phred,
            #[cfg(target_arch = "x86_64")]
            high,
        }
    }

    fn len(self) -> usize {
        self.bases.len() - PAD
    }
}

#[derive(Default, Clone, Copy, Debug, PartialEq, Eq)]
struct OverlapComparison {
    informative: usize,
    score: i64,
}

fn window([left, right]: [Profile<'_>; 2], length: usize) -> (usize, usize, usize) {
    let i = length.saturating_sub(right.len());
    let j = right.len().saturating_sub(length);
    (i, j, length.min(left.len()).saturating_sub(i))
}

fn column_score<const METH: bool>(a: u8, b: u8, phred: u8) -> i64 {
    if a == b {
        MATCH_SCORE
    } else if METH
        && matches!(
            (a, b),
            (b'C', b'T') | (b'T', b'C') | (b'G', b'A') | (b'A', b'G')
        )
    {
        MATCH_SCORE / 2
    } else {
        8 - i64::from(phred) * 2
    }
}

fn scalar<const METH: bool>(
    reads: [Profile<'_>; 2],
    length: usize,
    competitive_floor: i64,
) -> OverlapComparison {
    let (i, j, n) = window(reads, length);
    let [left, right] = reads;
    let mut result = OverlapComparison::default();
    for k in 0..n {
        let phred = left.phred[i + k].min(right.phred[j + k]);
        if phred != 0 {
            result.informative += 1;
            result.score += column_score::<METH>(left.bases[i + k], right.bases[j + k], phred);
        }
        if result.score + ((n - k - 1) as i64) * MATCH_SCORE < competitive_floor {
            break;
        }
    }
    result
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn avx2<const METH: bool, const HIGH: bool>(
    reads: [Profile<'_>; 2],
    masks: &mut [[u8; 4]],
    length: usize,
    floor: i64,
) -> OverlapComparison {
    use std::arch::x86_64::*;
    let (i, j, n) = window(reads, length);
    let [left, right] = reads;
    let mut informative = n;
    let mut score = n as i64 * MATCH_SCORE;
    let mut min_loss = 0;
    let masks = &mut masks[..n.div_ceil(LANES)];
    for (block, mask) in masks.iter_mut().enumerate() {
        let k = block * LANES;
        // Only the low n-k lanes contribute. Padding permits a full, checked
        // load even at the last base and is never interpreted as evidence.
        let active = u32::MAX >> LANES.saturating_sub(n - k);
        let load = |bytes: &[u8], start: usize| {
            let chunk = bytes[start..].first_chunk::<LANES>().unwrap();
            // SAFETY: chunk is exactly 32 initialized bytes. No alignment required.
            unsafe { _mm256_loadu_si256(chunk.as_ptr().cast()) }
        };
        let a = load(left.bases, i + k);
        let b = load(right.bases, j + k);
        let mut different = active & !(_mm256_movemask_epi8(_mm256_cmpeq_epi8(a, b)) as u32);
        let mut low = 0;
        if !HIGH {
            let q = _mm256_min_epu8(load(left.phred, i + k), load(right.phred, j + k));
            let invalid =
                active & _mm256_movemask_epi8(_mm256_cmpeq_epi8(q, _mm256_setzero_si256())) as u32;
            let missing = invalid.count_ones();
            informative -= missing as usize;
            score -= MATCH_SCORE * i64::from(missing);
            different &= !invalid;
            low = _mm256_movemask_epi8(_mm256_cmpgt_epi8(_mm256_set1_epi8(30), q)) as u32;
        }
        if METH {
            // On definite ASCII bases these two XORs uniquely identify the
            // unordered conversion pairs, each worth half a match.
            let delta = _mm256_xor_si256(a, b);
            let transitions = _mm256_or_si256(
                _mm256_cmpeq_epi8(delta, _mm256_set1_epi8((b'C' ^ b'T') as i8)),
                _mm256_cmpeq_epi8(delta, _mm256_set1_epi8((b'G' ^ b'A') as i8)),
            );
            let converted = different & _mm256_movemask_epi8(transitions) as u32;
            score -= (MATCH_SCORE / 2) * i64::from(converted.count_ones());
            different &= !converted;
        }
        // Relative to a match, a mismatch loses 4 + 2Q. Assume Q30
        // (64 points) or Q10 (24 points) until exact scoring is necessary.
        min_loss +=
            64 * i64::from(different.count_ones()) - 40 * i64::from((different & low).count_ones());
        if score - min_loss < floor || informative < MIN_OVERLAP_BASES {
            return OverlapComparison::default();
        }
        *mask = different.to_ne_bytes();
    }
    for (block, &mask) in masks.iter().enumerate() {
        let mut bits = u32::from_ne_bytes(mask);
        while bits != 0 {
            let k = block * LANES + bits.trailing_zeros() as usize;
            score -= 4 + 2 * i64::from(left.phred[i + k].min(right.phred[j + k]));
            bits &= bits - 1;
        }
    }
    OverlapComparison { informative, score }
}

type Winner = Option<(usize, OverlapComparison)>;

#[inline(always)]
fn select(
    reads: [Profile<'_>; 2],
    mut compare: impl FnMut(usize, i64) -> OverlapComparison,
) -> Winner {
    let [a, b] = reads.map(Profile::len);
    let mut best = None::<(usize, OverlapComparison)>;
    let mut runner_score = i64::MIN;
    for length in MIN_OVERLAP_BASES..=a + b - MIN_OVERLAP_BASES {
        // Even an offset too weak to win can prevent a decisive margin.
        let winning_floor = best.map_or(MIN_OVERLAP_SCORE, |(_, best)| {
            best.score.max(MIN_OVERLAP_SCORE)
        });
        let threshold = winning_floor - MIN_OVERLAP_MARGIN + 1;
        let comparison = compare(length, threshold);
        if comparison.informative < MIN_OVERLAP_BASES || comparison.score < threshold {
            continue;
        }
        if best.is_none_or(|(_, prior)| comparison.score > prior.score) {
            if let Some((_, prior)) = best {
                runner_score = runner_score.max(prior.score);
            }
            best = Some((length, comparison));
        } else {
            runner_score = runner_score.max(comparison.score);
        }
    }
    best.filter(|(_, best)| {
        best.score >= MIN_OVERLAP_SCORE && runner_score <= best.score - MIN_OVERLAP_MARGIN
    })
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn select_avx2<const METH: bool, const HIGH: bool>(
    reads: [Profile<'_>; 2],
    masks: &mut [[u8; 4]],
) -> Winner {
    select(reads, |length, floor| {
        avx2::<METH, HIGH>(reads, masks, length, floor)
    })
}

fn winner<const METH: bool, const SIMD: bool>(
    reads: [Profile<'_>; 2],
    _masks: &mut [[u8; 4]],
) -> Winner {
    #[cfg(target_arch = "x86_64")]
    if SIMD && is_x86_feature_detected!("avx2") {
        // SAFETY: dispatch once per pair, after checking CPU support.
        return unsafe {
            if reads[0].high && reads[1].high {
                select_avx2::<METH, true>(reads, _masks)
            } else {
                select_avx2::<METH, false>(reads, _masks)
            }
        };
    }
    select(reads, |length, floor| scalar::<METH>(reads, length, floor))
}

const fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => unreachable!(),
    }
}

/// A single proposed boundary needs no padded profiles or mismatch masks.
/// Compare only cycles observed on both mates, in sequencing coordinates.
pub(super) fn overlap_score<const METH: bool>(
    [a, b]: [&[u8]; 2],
    [qa, qb]: [&[u8]; 2],
    length: usize,
) -> i64 {
    let mut score = 0;
    for i in length.saturating_sub(b.len())..length.min(a.len()) {
        let j = length - 1 - i;
        let phred = qa[i].min(qb[j]) - b'!';
        if phred >= MIN_OVERLAP_PHRED
            && let (Some(x), Some(y)) = (definite_base(a[i]), definite_base(b[j]))
        {
            score += column_score::<METH>(x, complement(y), phred);
        }
    }
    score
}

pub(super) fn infer<const METH: bool>(
    fragment: FragmentView<'_>,
    adapters: [MateAdapter<'_>; 2],
    scratch: &mut OverlapScratch,
) -> (FragmentExtent, Option<usize>) {
    let r1 = fragment.r1();
    let Some(r2) = fragment.read(ReadRole::R2) else {
        return (
            adapters[0]
                .first_match(r1.sequence(), ReadRole::R1)
                .map_or(FragmentExtent::Open, FragmentExtent::Adapter),
            None,
        );
    };
    infer_pair::<METH, true>(
        [r1.sequence(), r2.sequence()],
        [r1.quality(), r2.quality()],
        adapters,
        scratch,
    )
}

fn infer_pair<const METH: bool, const SIMD: bool>(
    sequences: [&[u8]; 2],
    qualities: [&[u8]; 2],
    adapters: [MateAdapter<'_>; 2],
    scratch: &mut OverlapScratch,
) -> (FragmentExtent, Option<usize>) {
    if sequences.iter().any(|read| read.len() < MIN_OVERLAP_BASES) {
        return adapter_extent::<METH>(sequences, qualities, adapters);
    }
    let (reads, masks) = scratch.prepare(sequences, qualities);
    if let Some((length, best)) = winner::<METH, SIMD>(reads, masks) {
        let supported = ReadRole::ALL
            .into_iter()
            .any(|role| adapters[role.index()].matches_at(sequences[role.index()], role, length));
        return if supported {
            (FragmentExtent::Adapter(length), None)
        } else if reads[0].len().max(reads[1].len()).saturating_sub(length)
            < ADAPTER_MIN_ALIGNED_BASES
            && best.informative as i64 * MATCH_SCORE - best.score >= MIN_OVERLAP_SCORE
        {
            // select() has already checked the absolute score and offset
            // margin. Leave the geometry open until reference verification:
            // a long overlap can lose many points to low-quality cycles.
            let provisional = !METH && best.informative >= 40 && {
                let (i, j, n) = window(reads, length);
                (0..n)
                    .filter(|&k| {
                        reads[0].phred[i + k].min(reads[1].phred[j + k]) >= 20
                            && reads[0].bases[i + k] != reads[1].bases[j + k]
                    })
                    .nth(1)
                    .is_none()
            };
            (FragmentExtent::Open, provisional.then_some(length))
        } else {
            (FragmentExtent::Direct(length), None)
        };
    }

    adapter_extent::<METH>(sequences, qualities, adapters)
}

fn adapter_extent<const METH: bool>(
    sequences: [&[u8]; 2],
    qualities: [&[u8]; 2],
    adapters: [MateAdapter<'_>; 2],
) -> (FragmentExtent, Option<usize>) {
    let ends =
        ReadRole::ALL.map(|role| adapters[role.index()].first_match(sequences[role.index()], role));
    let length = match ends {
        [None, None] => return (FragmentExtent::Open, None),
        [Some(first), Some(second)] if first != second => return (FragmentExtent::Open, None),
        // A wholly adapter mate has no template bases, but its partner can still map.
        [Some(0), None] => return (FragmentExtent::AdapterOnly(ReadRole::R1), None),
        [None, Some(0)] => return (FragmentExtent::AdapterOnly(ReadRole::R2), None),
        [Some(length), _] | [None, Some(length)] => length,
    };
    // A lone adapter-like suffix needs positive paired support before it
    // can lock the length. Agreeing tails can resolve a neutral score.
    let score = overlap_score::<METH>(sequences, qualities, length);
    if score < 0 || (score == 0 && ends.contains(&None)) {
        return (FragmentExtent::Open, None);
    }
    (FragmentExtent::Adapter(length), None)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment::{adapters::AdapterKit, FragmentEvidenceView, FragmentInterpreter};
    use crate::input::{FastqInput, InputBatch, InputReader};
    use std::fs;

    const TEMPLATE: &[u8] = b"GTAGTTCACTAGCGGATCCTGTCGCAGTACGTTGCTACGATGCCATCA";

    fn reverse_complement(sequence: &[u8]) -> Vec<u8> {
        sequence
            .iter()
            .rev()
            .map(|&base| complement(base))
            .collect()
    }

    fn input(r1: &[u8], r2: &[u8], quality: u8) -> InputBatch {
        input_qualities(r1, r2, &[vec![quality; r1.len()], vec![quality; r2.len()]])
    }

    fn input_qualities(r1: &[u8], r2: &[u8], qualities: &[Vec<u8>; 2]) -> InputBatch {
        let dir = tempfile::tempdir().unwrap();
        let paths = [dir.path().join("r1.fq"), dir.path().join("r2.fq")];
        for (index, sequence) in [r1, r2].into_iter().enumerate() {
            let mut fastq = format!("@fragment/{}\n", index + 1).into_bytes();
            fastq.extend_from_slice(sequence);
            fastq.extend_from_slice(b"\n+\n");
            fastq.extend_from_slice(&qualities[index]);
            fastq.push(b'\n');
            fs::write(&paths[index], fastq).unwrap();
        }
        let source = FastqInput::paired(&paths[0], &paths[1]);
        InputReader::new(vec![source], 65536)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap()
    }

    #[test]
    fn high_loss_dna_hints_require_long_support_and_at_most_one_q20_disagreement() {
        for (n, qualities, expected) in [
            (39, [18, 18, 18], None),
            (40, [18, 18, 18], Some(40)), // exactly 120 lost points
            (40, [20, 18, 18], Some(40)),
            (40, [20, 20, 18], None),
        ] {
            let first = &TEMPLATE[..n];
            let mut second = reverse_complement(first);
            let mut q = vec![b'I'; n];
            for (i, phred) in [4, 12, 27].into_iter().zip(qualities) {
                second[i] = complement(second[i]);
                q[i] = b'!' + phred;
            }
            let batch = input_qualities(first, &second, &[vec![b'I'; n], q]);
            let raw = batch.fragment(0).unwrap();
            let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
            let mut dna = interpreter.interpret(raw);
            assert_eq!(dna.extent, FragmentExtent::Open);
            assert_eq!(dna.take_provisional_dna(), expected);
            assert_eq!(dna.take_provisional_dna(), None);
            let mut meth = interpreter.interpret_meth(raw);
            assert_eq!(meth.extent, FragmentExtent::Open);
            assert_eq!(meth.take_provisional_dna(), None);
        }
    }

    #[test]
    fn overlap_projects_the_raw_template_even_with_long_unknown_tails() {
        let mut short_first = TEMPLATE[..16].to_vec();
        short_first.extend_from_slice(b"CCAAGGTT");
        let mut short_second = reverse_complement(&TEMPLATE[..16]);
        short_second.extend_from_slice(b"GGCCTTAA");
        for (first, second, length, r2_start) in [
            (TEMPLATE.to_vec(), reverse_complement(TEMPLATE), 48, 0),
            (
                TEMPLATE[..32].to_vec(),
                reverse_complement(&TEMPLATE[16..]),
                48,
                16,
            ),
            (short_first, short_second, 16, 0),
        ] {
            let batch = input(&first, &second, b'I');
            let raw = batch.fragment(0).unwrap();
            let interpretation = FragmentInterpreter::new([MateAdapter::None; 2]).interpret(raw);
            let evidence = FragmentEvidenceView::new(raw, &interpretation);
            assert_eq!(evidence.physical_overlap(), Some(length));
            assert_eq!(evidence.physical_observations().count(), length);
            let (_, left, right) = evidence.physical_observations().nth(r2_start).unwrap();
            assert_eq!(left, Some(r2_start));
            assert_eq!(right, Some(length - 1 - r2_start));
            assert_eq!(raw.r1().sequence(), first);
            assert_eq!(raw.read(ReadRole::R2).unwrap().sequence(), second);
            if length == 16 {
                assert_eq!(evidence.terminal_start(ReadRole::R1), Some(16));
                assert_eq!(evidence.terminal_start(ReadRole::R2), Some(16));
                assert_eq!(evidence.template_offsets(ReadRole::R1).len(), 16);
                assert_eq!(evidence.template_offsets(ReadRole::R2).len(), 16);
            }
        }
    }

    #[test]
    fn classify_only_the_chosen_boundary_as_adapter_supported() {
        let adapter = b"AGATCGGAAGAGCACA";
        let second = reverse_complement(&TEMPLATE[..32]);
        let source = MateAdapter::Sequence(adapter);
        for (tail1, tail2, expected) in [
            (
                adapter.as_slice(),
                adapter.as_slice(),
                FragmentExtent::Adapter(32),
            ),
            (
                adapter.as_slice(),
                b"TTTTCCCC".as_slice(),
                FragmentExtent::Adapter(32),
            ),
            (
                b"TTTTCCCC".as_slice(),
                adapter.as_slice(),
                FragmentExtent::Adapter(32),
            ),
            (
                b"CCAGATCGGAAGAGCACA".as_slice(),
                b"TTTTCCCC".as_slice(),
                FragmentExtent::Direct(32),
            ),
            (&adapter[..5], &adapter[..5], FragmentExtent::Direct(32)),
        ] {
            let batch = input(
                &[&TEMPLATE[..32], tail1].concat(),
                &[second.as_slice(), tail2].concat(),
                b'I',
            );
            let interpretation =
                FragmentInterpreter::new([source; 2]).interpret(batch.fragment(0).unwrap());
            assert_eq!(interpretation.extent, expected);
        }
    }

    #[test]
    fn discordant_overlap_needs_a_testable_tail_before_fixing_the_length() {
        let mut first = TEMPLATE.to_vec();
        for at in [2, 22] {
            first[at] = complement(first[at]);
        }
        let second = reverse_complement(TEMPLATE);
        let n = TEMPLATE.len();
        let adapter = b"AGATCGGA";
        for (phred, left, right, expected) in [
            // Two Q27 disagreements lose 116 points against perfect matches;
            // two Q28 disagreements lose 120, the threshold for leaving it open.
            (27, &b""[..], &b""[..], FragmentExtent::Direct(n)),
            (28, b"", b"", FragmentExtent::Open),
            (28, b"AAAAA", b"CCCCC", FragmentExtent::Open),
            // Either mate's six-base tail can be an unknown adapter.
            (28, b"AAAAAA", b"", FragmentExtent::Direct(n)),
            (28, b"", b"CCCCCC", FragmentExtent::Direct(n)),
            (28, &adapter[..6], b"", FragmentExtent::Adapter(n)),
        ] {
            let batch = input(
                &[first.as_slice(), left].concat(),
                &[second.as_slice(), right].concat(),
                b'!' + phred,
            );
            for trim in [[0, 0], [22, 22]] {
                let interpretation = FragmentInterpreter::new([MateAdapter::Sequence(adapter); 2])
                    .with_primer_lengths(trim)
                    .interpret(batch.fragment(0).unwrap());
                assert_eq!(interpretation.extent, expected);
            }
        }
    }

    #[test]
    fn five_prime_trim_excludes_only_bases_of_its_own_read() {
        let batch = input(TEMPLATE, &reverse_complement(TEMPLATE), b'I');
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
            .with_primer_lengths([9, 16])
            .interpret(raw);
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        assert_eq!(evidence.physical_overlap(), Some(48));
        for (role, cycle, excluded) in [
            (ReadRole::R1, 8, true),
            (ReadRole::R1, 9, false),
            (ReadRole::R1, 31, false),
            (ReadRole::R1, 47, false),
            (ReadRole::R2, 15, true),
            (ReadRole::R2, 16, false),
            (ReadRole::R2, 38, false),
            (ReadRole::R2, 47, false),
        ] {
            assert_eq!(evidence.mapping_eligible(role, cycle), !excluded);
        }
    }

    #[test]
    fn adapter_ends_disambiguate_a_periodic_readthrough() {
        let mut first = b"ATTTC".repeat(12);
        first.extend_from_slice(b"AT");
        let mut second = reverse_complement(&first);
        first.extend_from_slice(b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCAAAAAA");
        second.extend_from_slice(b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAAAAA");
        let batch = input(&first, &second, b'I');
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([MateAdapter::Kit(AdapterKit::Truseq); 2])
            .with_primer_lengths([6; 2])
            .interpret(raw);
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        assert_eq!(evidence.physical_overlap(), Some(62));
        assert_eq!(evidence.terminal_start(ReadRole::R1), Some(62));
        assert_eq!(evidence.terminal_start(ReadRole::R2), Some(62));
    }

    #[test]
    fn repeat_no_overlap_low_quality_and_visible_indel_do_not_fix_geometry() {
        let mut indel = TEMPLATE.to_vec();
        indel.insert(24, b'A');
        for (first, second, quality) in [
            (vec![b'A'; 32], vec![b'T'; 32], b'I'),
            // At Q20, length 13 scores 112 and length 14 scores 144.
            // The runner is below 120 but still within the 60-point margin.
            (b"CAAAAAAAAAAAA".to_vec(), vec![b'T'; 13], b'5'),
            (
                TEMPLATE[..16].to_vec(),
                reverse_complement(&TEMPLATE[32..]),
                b'I',
            ),
            (TEMPLATE.to_vec(), reverse_complement(TEMPLATE), b'!'),
            (indel, reverse_complement(TEMPLATE), b'I'),
        ] {
            let batch = input(&first, &second, quality);
            let raw = batch.fragment(0).unwrap();
            let interpretation = FragmentInterpreter::new([MateAdapter::None; 2]).interpret(raw);
            let evidence = FragmentEvidenceView::new(raw, &interpretation);
            assert_eq!(evidence.physical_overlap(), None);
            assert_eq!(evidence.terminal_start(ReadRole::R1), None);
            assert_eq!(evidence.terminal_start(ReadRole::R2), None);
        }

        // The true repeated raw relation has more quality-supported evidence.
        let repeat = b"AACGTCAGTGCAAACGTCAGTGCA";
        let mut qualities = [vec![b'I'; repeat.len()], vec![b'I'; repeat.len()]];
        qualities[0][10] = b'+';
        let batch = input_qualities(repeat, &reverse_complement(repeat), &qualities);
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([MateAdapter::None; 2]).interpret(raw);
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        assert_eq!(evidence.physical_overlap(), Some(24));
    }

    #[test]
    fn takes_the_first_adapter_when_a_later_short_match_also_fits() {
        let adapter = b"AGATCGGAAGAGCACA";
        let tail = [adapter.as_slice(), b"NNNN", &adapter[..6]].concat();
        let first = [&TEMPLATE[..8], &tail].concat();
        let second = [reverse_complement(&TEMPLATE[..8]).as_slice(), &tail].concat();
        let source = MateAdapter::Sequence(adapter);
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("r1.fq");
        fs::write(
            &path,
            format!(
                "@r\n{}\n+\n{}\n",
                std::str::from_utf8(&first).unwrap(),
                "I".repeat(first.len())
            ),
        )
        .unwrap();
        let single = InputReader::new(vec![FastqInput::single(path)], 65536)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = single.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([source, MateAdapter::None]).interpret(raw);
        assert_eq!(interpretation.extent, FragmentExtent::Adapter(8));

        let paired = input(&first, &second, b'I');
        let raw = paired.fragment(0).unwrap();
        for adapters in [[source; 2], [source, MateAdapter::None]] {
            let interpretation = FragmentInterpreter::new(adapters).interpret(raw);
            assert_eq!(interpretation.extent, FragmentExtent::Adapter(8));
        }
    }

    #[test]
    fn unilateral_adapter_requires_positive_paired_evidence() {
        let plain = [b'A'; 150];
        let mut tail = plain;
        tail[142..].copy_from_slice(b"ATGTGTAT");
        let interpreter = FragmentInterpreter::new([MateAdapter::Kit(AdapterKit::Nextera); 2]);
        for (r1, r2, quality, expected) in [
            (
                plain.as_slice(),
                tail.as_slice(),
                b'!',
                FragmentExtent::Open,
            ),
            (&tail, &plain, b'!', FragmentExtent::Open),
            (&tail, &tail, b'!', FragmentExtent::Adapter(142)),
            // At Q10 one match and one mismatch cancel out.
            (b"AA", b"TAATGTGTAT", b'+', FragmentExtent::Open),
            (b"AA", b"TTATGTGTAT", b'+', FragmentExtent::Adapter(2)),
        ] {
            let batch = input(r1, r2, quality);
            let raw = batch.fragment(0).unwrap();
            assert_eq!(interpreter.interpret(raw).extent, expected);
            assert_eq!(interpreter.interpret_meth(raw).extent, expected);
        }
    }

    #[test]
    fn mates_must_agree_at_the_first_adapter_boundary() {
        let adapter = b"AGATCGGAAGAGCACA";
        let source = MateAdapter::Sequence(adapter);
        let first = [&TEMPLATE[..8], adapter.as_slice()].concat();
        let second = reverse_complement(&TEMPLATE[..8]);
        let offset_mate = [second.as_slice(), b"N", adapter.as_slice()].concat();
        let mut disagreeing_mate = second;
        for base in &mut disagreeing_mate[..2] {
            *base = complement(*base);
        }
        disagreeing_mate.extend_from_slice(adapter);
        for second in [offset_mate, disagreeing_mate] {
            // At Phred 26 two differences outweigh six matches (72 - 88).
            let paired = input(&first, &second, b';');
            let raw = paired.fragment(0).unwrap();
            let interpretation = FragmentInterpreter::new([source; 2]).interpret(raw);
            assert_eq!(interpretation.extent, FragmentExtent::Open);
        }
    }

    #[test]
    fn short_inserts_require_the_correct_mate_adapters() {
        for (kit, r1, r2) in [
            (
                AdapterKit::Truseq,
                "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",
                "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
            ),
            (
                AdapterKit::Mgi,
                "AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA",
                "AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG",
            ),
            (
                AdapterKit::Elevate,
                "ATGTCGGAAGGTGTGCAGGCTACCGCTTGTCAACT",
                "ATGTCGGAAGGTGTCTGGTGAGCCAATCCAGCACG",
            ),
            (
                AdapterKit::Nextera,
                "CTGTCTCTTATACACATCT",
                "CTGTCTCTTATACACATCT",
            ),
        ] {
            for (a, b, swapped) in [(r1, r2, false), (r2, r1, true)] {
                let first = [&TEMPLATE[..8], a.as_bytes()].concat();
                let second = [reverse_complement(&TEMPLATE[..8]).as_slice(), b.as_bytes()].concat();
                let batch = input(&first, &second, b'I');
                let raw = batch.fragment(0).unwrap();
                let interpreter = FragmentInterpreter::new([MateAdapter::Kit(kit); 2]);
                let expected = if swapped && kit != AdapterKit::Nextera {
                    FragmentExtent::Open
                } else {
                    FragmentExtent::Adapter(8)
                };
                assert_eq!(interpreter.interpret(raw).extent, expected, "{kit:?}");
                assert_eq!(interpreter.interpret_meth(raw).extent, expected, "{kit:?}");
            }
        }
    }

    #[test]
    fn independent_adapter_end_resolves_a_very_short_insert() {
        let adapter = b"AGATCGGA";
        let mut first = TEMPLATE[..8].to_vec();
        first.extend_from_slice(adapter);
        let mut second = reverse_complement(&TEMPLATE[..8]);
        second.extend_from_slice(adapter);
        let batch = input(&first, &second, b'I');
        let raw = batch.fragment(0).unwrap();
        let interpreter = FragmentInterpreter::new([
            MateAdapter::Sequence(adapter),
            MateAdapter::Sequence(adapter),
        ]);
        let interpretation = interpreter.interpret(raw);
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        assert_eq!(evidence.physical_overlap(), Some(8));
        assert_eq!(evidence.terminal_start(ReadRole::R1), Some(8));
        assert_eq!(evidence.terminal_start(ReadRole::R2), Some(8));

        let qualities = [
            [vec![b'+'; 8], vec![b'I'; adapter.len()]].concat(),
            [vec![b'+'; 8], vec![b'I'; adapter.len()]].concat(),
        ];
        let batch = input_qualities(&first, &second, &qualities);
        let raw = batch.fragment(0).unwrap();
        let interpretation = interpreter.interpret(raw);
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        assert_eq!(evidence.physical_overlap(), Some(8));
    }

    #[test]
    fn three_prime_trim_uses_the_adapter_boundary_of_its_own_read() {
        let adapter = b"AGATCGGA";
        let first = [&TEMPLATE[..8], adapter].concat();
        let mate = reverse_complement(&TEMPLATE[..8]);
        let second = [mate.as_slice(), adapter].concat();
        let batch = input(&first, &second, b'I');
        let raw = batch.fragment(0).unwrap();
        let interpreter = FragmentInterpreter::new([
            MateAdapter::Sequence(adapter),
            MateAdapter::Sequence(adapter),
        ])
        .with_primer_lengths([0, 1])
        .with_trim_lengths_3p([3, 0], crate::fragment::End3p::Read);
        let interpretation = interpreter.interpret(raw);
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        assert_eq!(evidence.extent(), FragmentExtent::Adapter(8));
        assert_eq!(evidence.physical_overlap(), Some(8));
        assert_eq!(evidence.template_offsets(ReadRole::R1), 0..8);
        assert!(evidence.mapping_eligible(ReadRole::R1, 4));
        assert!(!evidence.mapping_eligible(ReadRole::R1, 5));
        // R2 observes the same positions and has its own settings.
        assert!(!evidence.mapping_eligible(ReadRole::R2, 0));
        for offset in 1..8 {
            assert!(evidence.mapping_eligible(ReadRole::R2, offset));
        }
    }

    #[test]
    fn fragment_end_trim_needs_evidence_of_the_end() {
        use crate::fragment::End3p::{Fragment, Read};
        let adapter = b"AGATCGGA";
        let read_through = [&TEMPLATE[..20], adapter].concat();
        // A single read shows the fragment end only through its adapter.
        for (sequence, end, kept) in [
            (&read_through[..], Fragment, 17),
            (&read_through[..], Read, 17),
            (&TEMPLATE[..20], Fragment, 20),
            (&TEMPLATE[..20], Read, 17),
        ] {
            let dir = tempfile::tempdir().unwrap();
            let path = dir.path().join("r1.fq");
            let bases = std::str::from_utf8(sequence).unwrap();
            fs::write(
                &path,
                format!("@r\n{bases}\n+\n{}\n", "I".repeat(bases.len())),
            )
            .unwrap();
            let batch = InputReader::new(vec![FastqInput::single(&path)], 65536)
                .unwrap()
                .next_batch()
                .unwrap()
                .unwrap();
            let raw = batch.fragment(0).unwrap();
            let interpretation =
                FragmentInterpreter::new([MateAdapter::Sequence(adapter), MateAdapter::None])
                    .with_trim_lengths_3p([3, 0], end)
                    .interpret(raw);
            let evidence = FragmentEvidenceView::new(raw, &interpretation);
            let block = evidence.mapping_mask().range(ReadRole::R1);
            assert_eq!(block, 0..kept as u64, "{end:?}");
            assert!(evidence.mapping_eligible(ReadRole::R1, kept - 1));
            assert!(!evidence.mapping_eligible(ReadRole::R1, kept));
        }

        // R1 stops 2 bases before the end that R2 shows.
        let batch = input(&TEMPLATE[..46], &reverse_complement(TEMPLATE), b'I');
        let raw = batch.fragment(0).unwrap();
        for (end, kept) in [(Fragment, [43, 43]), (Read, [41, 43])] {
            let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
                .with_trim_lengths_3p([5; 2], end)
                .interpret(raw);
            let evidence = FragmentEvidenceView::new(raw, &interpretation);
            assert_eq!(evidence.physical_overlap(), Some(48));
            for role in ReadRole::ALL {
                let kept = kept[role.index()];
                assert!(evidence.mapping_eligible(role, kept - 1));
                assert!(!evidence.mapping_eligible(role, kept));
            }
        }
    }

    #[cfg(target_arch = "x86_64")]
    fn check_score<const METH: bool>(
        reads: [Profile<'_>; 2],
        masks: &mut [[u8; 4]],
        length: usize,
    ) {
        if !is_x86_feature_detected!("avx2") {
            return;
        }
        let expected = scalar::<METH>(reads, length, i64::MIN);
        if expected.informative >= MIN_OVERLAP_BASES {
            // SAFETY: AVX2 was checked above. Disable the score cut-off so
            // even losing offsets must reproduce the exact Phred penalties.
            let actual = unsafe {
                if reads[0].high && reads[1].high {
                    avx2::<METH, true>(reads, masks, length, i64::MIN)
                } else {
                    avx2::<METH, false>(reads, masks, length, i64::MIN)
                }
            };
            assert_eq!(actual, expected);
        }
    }

    #[test]
    fn randomized_overlap_matches_scalar_geometry() {
        let mut state = 717_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 32) as usize
        };
        let mut scratch = OverlapScratch::default();
        let mut oracle = OverlapScratch::default();
        for case in 0..50_000 {
            let limit = [16, 35, 65, 100, 175, 320][next() % 6];
            let [a, b] = [next() % limit, next() % limit];
            let length = next() % (a + b + 1);
            let high = next() % 2 == 0;
            let repeat = next() % 7 == 0;
            let mut seq =
                [a, b].map(|n| (0..n).map(|_| b"ACGTacgt"[next() % 8]).collect::<Vec<_>>());
            if repeat {
                let period = 1 + next() % 7;
                for i in period..a {
                    seq[0][i] = seq[0][i % period];
                }
            }
            if next() % 4 != 0 {
                for i in length.saturating_sub(b)..length.min(a) {
                    let base = complement(seq[0][i].to_ascii_uppercase());
                    seq[1][length - 1 - i] = match next() % 20 {
                        0 => b"ACGT"[next() % 4],
                        1 => match base {
                            b'C' => b'T',
                            b'T' => b'C',
                            b'G' => b'A',
                            _ => b'G',
                        },
                        _ => base,
                    };
                }
            }
            let custom = b"ATGTGTATAAGAGACA";
            let adapters = [a, b].map(|_| match next() % 3 {
                0 => MateAdapter::None,
                1 => MateAdapter::Kit(AdapterKit::Truseq),
                _ => MateAdapter::Sequence(custom),
            });
            for read in &mut seq {
                if length < read.len() && next() % 3 == 0 {
                    let n = (read.len() - length).min(custom.len());
                    read[length..length + n].copy_from_slice(&custom[..n]);
                }
                if !high {
                    for base in read {
                        if next() % 17 == 0 {
                            *base = b"NRYSwkmBDHVn"[next() % 12];
                        }
                    }
                }
            }
            let quality = [a, b].map(|n| {
                (0..n)
                    .map(|_| b'!' + if high { 30 + next() % 12 } else { next() % 42 } as u8)
                    .collect::<Vec<_>>()
            });
            let s = seq.each_ref().map(Vec::as_slice);
            let q = quality.each_ref().map(Vec::as_slice);
            let (reads, masks) = scratch.prepare(s, q);
            assert_eq!(
                overlap_score::<false>(s, q, length),
                scalar::<false>(reads, length, i64::MIN).score
            );
            assert_eq!(
                overlap_score::<true>(s, q, length),
                scalar::<true>(reads, length, i64::MIN).score
            );
            #[cfg(not(target_arch = "x86_64"))]
            let _ = masks;
            #[cfg(target_arch = "x86_64")]
            {
                check_score::<false>(reads, masks, length);
                check_score::<true>(reads, masks, length);
            }
            let (actual, expected) = if next() % 2 == 0 {
                (
                    infer_pair::<true, true>(s, q, adapters, &mut scratch),
                    infer_pair::<true, false>(s, q, adapters, &mut oracle),
                )
            } else {
                (
                    infer_pair::<false, true>(s, q, adapters, &mut scratch),
                    infer_pair::<false, false>(s, q, adapters, &mut oracle),
                )
            };
            assert_eq!(actual, expected, "case {case}, lengths {a}/{b}, F={length}");
        }
    }

    #[test]
    fn scratch_capacity_is_bounded_by_the_largest_pair() {
        let mut scratch = OverlapScratch::default();
        let mut bound = 0;
        for (a, b) in [(150, 150), (32, 31), (350, 12), (9, 315), (0, 0)] {
            bound = bound.max(OverlapScratch::required_bytes(a, b));
            scratch.prepare(
                [&vec![b'A'; a], &vec![b'T'; b]],
                [&vec![b'I'; a], &vec![b'I'; b]],
            );
            assert_eq!(scratch.capacity_bytes(), bound);
        }
    }

    #[test]
    fn pe150_quality_errors_ambiguous_and_short_overlap_keep_raw_physical_length() {
        let mut seed = 0x004c_6974_6c61_6c69u64;
        let template: Vec<_> = (0..350)
            .map(|_| {
                seed = seed
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(seed >> 62) as usize]
            })
            .collect();
        for length in [150usize, 180, 200, 250] {
            for variation in 0..3 {
                let mut first = template[..150].to_vec();
                let second = reverse_complement(&template[length - 150..length]);
                let mut qualities = [vec![b'I'; 150], vec![b'I'; 150]];
                let offset = length - 150 + 10;
                if variation == 1 {
                    first[offset] = if first[offset] == b'A' { b'C' } else { b'A' };
                    qualities[0][offset] = b'+';
                } else if variation == 2 {
                    first[offset] = b'N';
                }
                let batch = input_qualities(&first, &second, &qualities);
                let raw = batch.fragment(0).unwrap();
                let interpretation =
                    FragmentInterpreter::new([MateAdapter::None; 2]).interpret(raw);
                let evidence = FragmentEvidenceView::new(raw, &interpretation);
                assert_eq!(
                    evidence.physical_overlap(),
                    Some(length),
                    "length={length} variation={variation}"
                );
                assert_eq!(evidence.physical_observations().count(), length);
                assert_eq!(raw.r1().sequence(), first);
                assert_eq!(raw.read(ReadRole::R2).unwrap().sequence(), second);
            }
        }
        for length in [295usize, 300, 350] {
            let first = &template[..150];
            let second = reverse_complement(&template[length - 150..length]);
            let batch = input(first, &second, b'I');
            let raw = batch.fragment(0).unwrap();
            let interpretation = FragmentInterpreter::new([MateAdapter::None; 2]).interpret(raw);
            let evidence = FragmentEvidenceView::new(raw, &interpretation);
            assert_eq!(evidence.physical_overlap(), None, "length={length}");
        }
    }

    #[test]
    fn adapter_sequence_at_the_template_start_does_not_hide_the_overlap() {
        let adapter = b"AGATCGGAAGAGCACA";
        let first = [reverse_complement(adapter), TEMPLATE[..32].to_vec()].concat();
        let second = reverse_complement(&first);
        let batch = input(&first, &second, b'I');
        let raw = batch.fragment(0).unwrap();
        let interpretation =
            FragmentInterpreter::new([MateAdapter::None, MateAdapter::Sequence(adapter)])
                .interpret(raw);
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        assert_eq!(evidence.physical_overlap(), Some(48));
        assert_eq!(evidence.terminal_start(ReadRole::R2), None);
        assert_eq!(raw.r1().sequence(), first);
        assert_eq!(raw.read(ReadRole::R2).unwrap().sequence(), second);

        for (first, second, end1, end2, extent) in [
            (
                adapter.as_slice(),
                adapter.as_slice(),
                Some(0),
                Some(0),
                FragmentExtent::Adapter(0),
            ),
            (
                adapter.as_slice(),
                TEMPLATE,
                Some(0),
                None,
                FragmentExtent::AdapterOnly(ReadRole::R1),
            ),
            (
                TEMPLATE,
                adapter.as_slice(),
                None,
                Some(0),
                FragmentExtent::AdapterOnly(ReadRole::R2),
            ),
        ] {
            let batch = input(first, second, b'I');
            let raw = batch.fragment(0).unwrap();
            let interpretation =
                FragmentInterpreter::new([MateAdapter::Sequence(adapter); 2]).interpret(raw);
            let evidence = FragmentEvidenceView::new(raw, &interpretation);
            assert_eq!(evidence.extent(), extent);
            assert_eq!(evidence.terminal_start(ReadRole::R1), end1);
            assert_eq!(evidence.terminal_start(ReadRole::R2), end2);
            for (role, expected) in [
                (ReadRole::R1, end1.unwrap_or(first.len())),
                (ReadRole::R2, end2.unwrap_or(second.len())),
            ] {
                assert_eq!(evidence.template_offsets(role), 0..expected);
                assert_eq!(evidence.mapping_mask().range(role), 0..expected as u64);
            }
        }
    }
}
