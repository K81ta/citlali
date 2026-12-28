//! Reference-free physical geometry; coordinates precede provenance masking.

use super::{definite_base, FragmentExtent, MateAdapter, ADAPTER_MIN_ALIGNED_BASES};
use crate::input::{FragmentView, ReadRole, ReadView};

// Ungapped raw evidence requires informative pairs and a decisive competing-offset margin.
pub(crate) const MIN_OVERLAP_BASES: usize = 12;
const MIN_OVERLAP_PHRED: u8 = 10;
const MIN_OVERLAP_SCORE: i64 = 120;
const MIN_OVERLAP_MARGIN: i64 = 60;
const MATCH_SCORE: i64 = 12;

struct MateEvidence<'a> {
    read: ReadView<'a>,
    length: usize,
    role: ReadRole,
}

impl<'a> MateEvidence<'a> {
    fn new(read: ReadView<'a>, role: ReadRole) -> Self {
        Self {
            read,
            length: read.sequence().len(),
            role,
        }
    }

    fn overlap_bases(&self) -> Vec<OverlapBase> {
        self.read
            .sequence()
            .iter()
            .zip(self.read.quality())
            .map(|(&base, &quality)| {
                let phred = quality.saturating_sub(b'!');
                if phred >= MIN_OVERLAP_PHRED {
                    if let Some(base) = definite_base(base) {
                        let base = match self.role {
                            ReadRole::R1 => base,
                            ReadRole::R2 => complement(base),
                        };
                        return OverlapBase { base, phred };
                    }
                }
                OverlapBase { base: 0, phred: 0 }
            })
            .collect()
    }
}

pub(super) struct OverlapBase {
    base: u8,
    phred: u8,
}

#[derive(Default, Clone, Copy)]
struct OverlapComparison {
    informative: usize,
    score: i64,
}

/// A DNA mismatch at Q25 or better loses at least 54 points against a
/// perfect overlap. Count such differences in up to 64 aligned columns
/// with three bit planes. Even awarding full credit to all other columns,
/// including ambiguous and uninspected bases, no discarded length can win.
/// If any winner is possible, run the ordinary comparison on *all* offsets
/// so even a runner below the winning threshold can prevent a merge.
fn dna_overlap_possible(reads: [&[OverlapBase]; 2]) -> bool {
    const QUALITY: u8 = 25;
    const LOSS: i64 = MATCH_SCORE + 2 * QUALITY as i64 - 8;
    const WORDS: usize = 4;
    let [left, right] = reads;
    if left.len().min(right.len()) < MIN_OVERLAP_BASES {
        return false;
    }
    if left.len().max(right.len()) > WORDS * 64 {
        return true;
    }
    let mut packed = [[[0u64; 3]; WORDS + 1]; 2];
    for (mate, bases) in reads.iter().enumerate() {
        for (i, b) in bases.iter().enumerate() {
            let pos = if mate == 0 { i } else { bases.len() - 1 - i };
            let word = &mut packed[mate][pos / 64];
            let shift = pos % 64;
            // Bits one and two of canonical ASCII distinguish all four bases.
            word[0] |= u64::from((b.base >> 1) & 1) << shift;
            word[1] |= u64::from((b.base >> 2) & 1) << shift;
            word[2] |= u64::from(b.phred >= QUALITY) << shift;
        }
    }
    let last = left.len() + right.len() - MIN_OVERLAP_BASES;
    for length in MIN_OVERLAP_BASES..=last {
        let start = length.saturating_sub(right.len());
        let overlap = length.min(left.len()) - start;
        // One mate always begins at its first bit in this orientation.
        let moving = usize::from(length < right.len());
        let fixed = packed[1 - moving][0];
        let offset = length.abs_diff(right.len());
        let i = offset / 64;
        let window = |p: usize| {
            let a = packed[moving][i][p];
            let b = packed[moving][i + 1][p];
            ((u128::from(b) << 64 | u128::from(a)) >> (offset % 64)) as u64
        };
        let different = (fixed[0] ^ window(0)) | (fixed[1] ^ window(1));
        let mask = u64::MAX >> 64usize.saturating_sub(overlap);
        let errors = (mask & different & fixed[2] & window(2)).count_ones();
        if overlap as i64 * MATCH_SCORE - i64::from(errors) * LOSS >= MIN_OVERLAP_SCORE {
            return true;
        }
    }
    false
}

fn compare<const METH: bool>(
    reads: [&[OverlapBase]; 2],
    length: usize,
    competitive_floor: i64,
) -> OverlapComparison {
    let start = length.saturating_sub(reads[1].len());
    let end = length.min(reads[0].len());
    let mut result = OverlapComparison::default();
    if start >= end {
        return result;
    }
    let opposed = reads[1][length - end..length - start].iter().rev();
    let mut remaining = (end - start) as i64 * MATCH_SCORE;
    for (left, right) in reads[0][start..end].iter().zip(opposed) {
        let phred = left.phred.min(right.phred);
        if phred != 0 {
            result.informative += 1;
            if left.base == right.base {
                result.score += MATCH_SCORE;
            } else if METH
                && matches!(
                    (left.base, right.base),
                    (b'C', b'T') | (b'T', b'C') | (b'G', b'A') | (b'A', b'G')
                )
            {
                result.score += MATCH_SCORE / 2;
            } else {
                // Integer approximation to the paired-error evidence
                // ratio: low-Q disagreement costs less than high-Q.
                result.score -= i64::from(phred) * 2 - 8;
            }
        }
        // Even an all-matching suffix cannot revive this offset.
        remaining -= MATCH_SCORE;
        if result.score + remaining < competitive_floor {
            break;
        }
    }
    result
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

pub(super) fn infer(fragment: FragmentView<'_>, adapters: [MateAdapter<'_>; 2]) -> FragmentExtent {
    infer_for::<false>(fragment, adapters)
}

pub(super) fn infer_meth(
    fragment: FragmentView<'_>,
    adapters: [MateAdapter<'_>; 2],
) -> FragmentExtent {
    infer_for::<true>(fragment, adapters)
}

fn infer_for<const METH: bool>(
    fragment: FragmentView<'_>,
    adapters: [MateAdapter<'_>; 2],
) -> FragmentExtent {
    let r1 = MateEvidence::new(fragment.r1(), ReadRole::R1);
    let Some(read) = fragment.read(ReadRole::R2) else {
        return adapters[0]
            .first_match(r1.read.sequence(), ReadRole::R1)
            .map_or(FragmentExtent::Open, FragmentExtent::Adapter);
    };
    let r2 = MateEvidence::new(read, ReadRole::R2);
    let first_bases = r1.overlap_bases();
    let second_bases = r2.overlap_bases();
    let reads = [first_bases.as_slice(), second_bases.as_slice()];
    let mut best = None::<(usize, OverlapComparison)>;
    let mut runner_score = i64::MIN;
    let longest = if METH || dna_overlap_possible(reads) {
        (r1.length + r2.length).saturating_sub(MIN_OVERLAP_BASES)
    } else {
        0
    };
    for length in MIN_OVERLAP_BASES..=longest {
        // Even an offset too weak to win can prevent a decisive margin.
        // Retain every possible runner until this cannot happen.
        let winning_floor = best.map_or(MIN_OVERLAP_SCORE, |(_, best)| {
            best.score.max(MIN_OVERLAP_SCORE)
        });
        let threshold = winning_floor - MIN_OVERLAP_MARGIN + 1;
        let comparison = compare::<METH>(reads, length, threshold);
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
    if let Some((length, best)) = best.filter(|(_, best)| {
        best.score >= MIN_OVERLAP_SCORE && runner_score <= best.score - MIN_OVERLAP_MARGIN
    }) {
        let supported = [&r1, &r2].into_iter().any(|mate| {
            adapters[mate.role.index()].matches_at(mate.read.sequence(), mate.role, length)
        });
        return if supported {
            FragmentExtent::Adapter(length)
        } else if r1.length.max(r2.length).saturating_sub(length) < ADAPTER_MIN_ALIGNED_BASES
            && best.informative as i64 * MATCH_SCORE - best.score >= MIN_OVERLAP_SCORE
        {
            // Neither mate has a testable tail to trim. Resolve a discordant
            // overlap during the joint reference search instead.
            FragmentExtent::Open
        } else {
            FragmentExtent::Direct(length)
        };
    }

    let ends = [
        adapters[0].first_match(r1.read.sequence(), ReadRole::R1),
        adapters[1].first_match(r2.read.sequence(), ReadRole::R2),
    ];
    let length = match ends {
        [None, None] => return FragmentExtent::Open,
        [Some(first), Some(second)] if first != second => return FragmentExtent::Open,
        // A wholly adapter mate has no template bases, but its partner can still map.
        [Some(0), None] => return FragmentExtent::AdapterOnly(ReadRole::R1),
        [None, Some(0)] => return FragmentExtent::AdapterOnly(ReadRole::R2),
        [Some(length), _] | [None, Some(length)] => length,
    };
    if compare::<METH>(reads, length, i64::MIN).score < 0 {
        return FragmentExtent::Open;
    }
    FragmentExtent::Adapter(length)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment::{FragmentEvidenceView, FragmentInterpreter};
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
        let interpretation = FragmentInterpreter::new([MateAdapter::Known; 2])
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
            let block = evidence.mapping_blocks(ReadRole::R1).next().unwrap();
            assert_eq!((block.start, block.end), (0, kept), "{end:?}");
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

    #[test]
    fn dna_overlap_precheck_preserves_every_possible_winner() {
        let mut state = 717_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 32) as usize
        };
        let mut rejected = 0;
        for i in 0..500 {
            let (a, b) = (12 + next() % 240, 12 + next() % 240);
            let mut bases = |n| {
                (0..n)
                    .map(|_| OverlapBase {
                        base: b"ACGT"[next() % 4],
                        phred: if i % 3 == 0 {
                            [0, 10, 24, 25, 40][next() % 5]
                        } else {
                            40
                        },
                    })
                    .collect::<Vec<_>>()
            };
            let left = bases(a);
            let mut right = bases(b);
            if i % 2 == 0 {
                let len = 12 + next() % (a + b - 23);
                for j in len.saturating_sub(b)..len.min(a) {
                    right[len - j - 1].base = left[j].base;
                }
            }
            let reads = [&left[..], &right[..]];
            if !dna_overlap_possible(reads) {
                rejected += 1;
                for len in 12..=a + b - 12 {
                    let comparison = compare::<false>(reads, len, i64::MIN);
                    assert!(
                        comparison.informative < MIN_OVERLAP_BASES
                            || comparison.score < MIN_OVERLAP_SCORE
                    );
                }
            }
        }
        assert!(rejected > 100);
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
        }
    }
}
