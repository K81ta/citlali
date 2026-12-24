//! Reference-free physical geometry; coordinates precede provenance masking.

use super::{definite_base, FragmentExtent, MateAdapter, ADAPTER_MIN_ALIGNED_BASES};
use crate::input::{FragmentView, ReadRole, ReadView};
use std::ops::Range;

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

fn compare(
    reads: [&[OverlapBase]; 2],
    length: usize,
    competitive_floor: i64,
    primer_lengths: [usize; 2],
) -> OverlapComparison {
    let start = length.saturating_sub(reads[1].len()).max(primer_lengths[0]);
    let end = length.saturating_sub(primer_lengths[1]).min(reads[0].len());
    compare_range(reads, length, competitive_floor, start..end)
}

fn compare_range(
    reads: [&[OverlapBase]; 2],
    length: usize,
    competitive_floor: i64,
    range: Range<usize>,
) -> OverlapComparison {
    let mut result = OverlapComparison::default();
    if range.is_empty() {
        return result;
    }
    let Range { start, end } = range;
    let opposed = reads[1][length - end..length - start].iter().rev();
    let mut remaining = (end - start) as i64 * MATCH_SCORE;
    for (left, right) in reads[0][start..end].iter().zip(opposed) {
        let phred = left.phred.min(right.phred);
        if phred != 0 {
            result.informative += 1;
            if left.base == right.base {
                result.score += MATCH_SCORE;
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

pub(super) fn infer(
    fragment: FragmentView<'_>,
    adapters: [MateAdapter<'_>; 2],
    primer_lengths: [usize; 2],
) -> (FragmentExtent, bool) {
    let r1 = MateEvidence::new(fragment.r1(), ReadRole::R1);
    let Some(read) = fragment.read(ReadRole::R2) else {
        let extent = adapters[0]
            .first_match(r1.read.sequence(), ReadRole::R1)
            .map_or(FragmentExtent::OPEN, FragmentExtent::Adapter);
        return (extent, false);
    };
    let r2 = MateEvidence::new(read, ReadRole::R2);
    let first_bases = r1.overlap_bases();
    let second_bases = r2.overlap_bases();
    let reads = [first_bases.as_slice(), second_bases.as_slice()];
    let mut best = None::<(usize, i64, OverlapComparison)>;
    let mut runner_score = i64::MIN;
    let shortest = primer_lengths[0]
        .saturating_add(primer_lengths[1])
        .saturating_add(MIN_OVERLAP_BASES);
    let longest = (r1.length + r2.length).saturating_sub(MIN_OVERLAP_BASES);
    for length in shortest..=longest {
        // Even an offset too weak to win can prevent a decisive margin.
        // Retain every possible runner until this cannot happen.
        let winning_floor = best.map_or(MIN_OVERLAP_SCORE, |(_, score, _)| {
            score.max(MIN_OVERLAP_SCORE)
        });
        let threshold = winning_floor - MIN_OVERLAP_MARGIN + 1;
        let full_start = length.saturating_sub(r2.length);
        let full_end = length.min(r1.length);
        let ends = [
            full_start..full_end.min(primer_lengths[0]),
            full_start.max(length - primer_lengths[1])..full_end,
        ];
        let bonus_bound =
            ends.iter().map(ExactSizeIterator::len).sum::<usize>() as i64 * MATCH_SCORE;
        let comparison = compare(reads, length, threshold - bonus_bound, primer_lengths);
        if comparison.informative < MIN_OVERLAP_BASES || comparison.score + bonus_bound < threshold
        {
            continue;
        }
        // A whole primer block can support physical geometry when the other
        // mate copied it. A discrepant block can instead be uninformative.
        let bonus = ends
            .into_iter()
            .filter(|range| !range.is_empty())
            .map(|range| compare_range(reads, length, i64::MIN, range).score.max(0))
            .sum::<i64>();
        let score = comparison.score + bonus;
        if score < threshold {
            continue;
        }
        if best.is_none_or(|(_, prior, _)| score > prior) {
            if let Some((_, prior, _)) = best {
                runner_score = runner_score.max(prior);
            }
            best = Some((length, score, comparison));
        } else {
            runner_score = runner_score.max(score);
        }
    }
    let direct_length = best.and_then(|(length, score, internal)| {
        // Homologous sequences at opposite ends can dominate every other
        // offset. Do not discard testable tails or ignore enough contrary
        // evidence to cancel a minimum-score overlap. Let adapters or the
        // joint reference search resolve those lengths.
        let discordance = internal.informative as i64 * MATCH_SCORE - internal.score;
        let tail = r1.length.max(r2.length).saturating_sub(length);
        (internal.score >= MIN_OVERLAP_SCORE
            && discordance < MIN_OVERLAP_SCORE
            && tail < ADAPTER_MIN_ALIGNED_BASES
            && (runner_score == i64::MIN || score - runner_score >= MIN_OVERLAP_MARGIN))
            .then_some(length)
    });
    if let Some(length) = direct_length {
        return (FragmentExtent::Direct(length), false);
    }

    let ends = [
        adapters[0].first_match(r1.read.sequence(), ReadRole::R1),
        adapters[1].first_match(r2.read.sequence(), ReadRole::R2),
    ];
    let length = match ends {
        [None, None] => return (FragmentExtent::OPEN, false),
        [Some(first), Some(second)] if first != second => return (FragmentExtent::OPEN, true),
        [Some(length), _] | [None, Some(length)] => length,
    };
    if compare(reads, length, i64::MIN, primer_lengths).score < 0 {
        return (FragmentExtent::OPEN, true);
    }
    // A mate consisting entirely of adapter cannot clip its partner.
    if length == 0 {
        return (FragmentExtent::Open { mate_ends: ends }, false);
    }
    (FragmentExtent::Adapter(length), false)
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
    fn only_short_untestable_tails_are_clipped_from_raw_overlap_alone() {
        let mut short_first = TEMPLATE[..16].to_vec();
        short_first.extend_from_slice(b"CCAAGGTT");
        let mut short_second = reverse_complement(&TEMPLATE[..16]);
        short_second.extend_from_slice(b"GGCCTTAA");
        let unconfirmed = input(&short_first, &short_second, b'I');
        let raw = unconfirmed.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
            .interpret(raw)
            .unwrap();
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        assert_eq!(evidence.physical_overlap(), None);
        assert_eq!(
            evidence.template_observation_count(),
            short_first.len() + short_second.len()
        );

        short_first.truncate(20);
        short_second.truncate(20);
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
            let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
                .interpret(raw)
                .unwrap();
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
    fn configured_terminal_primer_mismatches_do_not_hide_direct_overlap() {
        let mut first = TEMPLATE.to_vec();
        let mut second = reverse_complement(TEMPLATE);
        for read in [&mut first, &mut second] {
            for base in &mut read[..6] {
                *base = complement(*base);
            }
        }
        let batch = input(&first, &second, b'I');
        let raw = batch.fragment(0).unwrap();
        let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
        assert!(interpreter
            .interpret(raw)
            .unwrap()
            .extent
            .length()
            .is_none());
        let interpretation = interpreter
            .with_primer_lengths([6; 2])
            .interpret(raw)
            .unwrap();
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        assert_eq!(evidence.physical_overlap(), Some(48));
        assert!(evidence.primer_position(ReadRole::R1, 5));
        assert!(!evidence.primer_position(ReadRole::R1, 6));
        assert!(evidence.primer_position(ReadRole::R2, 5));
        assert!(!evidence.primer_position(ReadRole::R2, 42));
        assert_eq!(raw.r1().sequence(), first);
        assert_eq!(raw.read(ReadRole::R2).unwrap().sequence(), second);
    }

    #[test]
    fn five_prime_trim_excludes_only_bases_of_its_own_read() {
        let batch = input(TEMPLATE, &reverse_complement(TEMPLATE), b'I');
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
            .with_primer_lengths([9, 16])
            .interpret(raw)
            .unwrap();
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
            assert_eq!(evidence.primer_position(role, cycle), excluded);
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
            .interpret(raw)
            .unwrap();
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
            let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
                .interpret(raw)
                .unwrap();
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
        let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
            .interpret(raw)
            .unwrap();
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
        let interpretation = FragmentInterpreter::new([source, MateAdapter::None])
            .interpret(raw)
            .unwrap();
        assert_eq!(interpretation.extent, FragmentExtent::Adapter(8));

        let paired = input(&first, &second, b'I');
        let raw = paired.fragment(0).unwrap();
        for adapters in [[source; 2], [source, MateAdapter::None]] {
            let interpretation = FragmentInterpreter::new(adapters).interpret(raw).unwrap();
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
            let interpretation = FragmentInterpreter::new([source; 2])
                .interpret(raw)
                .unwrap();
            assert_eq!(interpretation.extent, FragmentExtent::OPEN);
            assert!(interpretation.overlap_adapter_conflict);
        }
    }

    #[test]
    fn independent_adapter_end_resolves_very_short_insert_and_conflicts_stay_unresolved() {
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
        let interpretation = interpreter.interpret(raw).unwrap();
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
        let interpretation = interpreter.interpret(raw).unwrap();
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        assert_eq!(evidence.physical_overlap(), Some(8));

        // The overlap and adapter disagree about four intervening bases.
        // Neither length can be assumed before reference search.
        let mut first = TEMPLATE[..16].to_vec();
        first.extend_from_slice(b"CCAA");
        first.extend_from_slice(adapter);
        let batch = input(&first, &reverse_complement(&TEMPLATE[..16]), b'I');
        let raw = batch.fragment(0).unwrap();
        let interpretation = interpreter.interpret(raw).unwrap();
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        assert_eq!(evidence.physical_overlap(), None);
        assert_eq!(evidence.terminal_start(ReadRole::R1), None);
        assert!(evidence.overlap_adapter_conflict());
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
        let interpretation = interpreter.interpret(raw).unwrap();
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
        assert!(!evidence.primer_position(ReadRole::R1, 7));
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
                    .interpret(raw)
                    .unwrap();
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
                .interpret(raw)
                .unwrap();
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
                let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
                    .interpret(raw)
                    .unwrap();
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
            let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
                .interpret(raw)
                .unwrap();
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
                .interpret(raw)
                .unwrap();
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        assert_eq!(evidence.physical_overlap(), Some(48));
        assert_eq!(evidence.terminal_start(ReadRole::R2), None);
        assert_eq!(raw.r1().sequence(), first);
        assert_eq!(raw.read(ReadRole::R2).unwrap().sequence(), second);

        let batch = input(adapter, adapter, b'I');
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([
            MateAdapter::Sequence(adapter),
            MateAdapter::Sequence(adapter),
        ])
        .interpret(raw)
        .unwrap();
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        assert_eq!(evidence.physical_overlap(), None);
        assert_eq!(evidence.terminal_start(ReadRole::R1), Some(0));
        assert_eq!(evidence.template_observation_count(), 0);
    }
}
