#!/usr/bin/env python3
"""Origin proxy from hairpin bisulfite reads: single-end, one converted strand only.

A hairpin joins the two strands of a fragment, so R1 and R2 read the same bases from the same end: R1 with C>T
and R2 with G>A conversion. Together they give the unconverted sequence. `reconstruct` writes that sequence and
the matching converted R1. A DNA aligner places the first, the tested mapper the second, and `score` compares them.
"""

import argparse
import gzip
import json
import sys
from collections import Counter, defaultdict

from evaluate import (alignment_class, alignments, fastq, primary_alignments, ratio, read_length,
                      template_positions)

# GEO GSM1173118 extract_protocol: P-CGCCGGCGGCAAG/iBiodT/GAAGCCGCCGGCGT. The first A is the dA tail of the insert.
HAIRPIN = 'CGCCGGCGGCAAGTGAAGCCGCCGGCGT'
R1_LINKER = 'A' + HAIRPIN
R2_LINKER = HAIRPIN.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
RECOVER = {'CC': 'C', 'TC': 'C', 'GG': 'G', 'GA': 'G', 'AA': 'A', 'TT': 'T'}


def linker_start(read, linker, converted, min_overlap=5):
    """Where the linker begins, or the read length. `converted` maps a linker base to its converted form."""
    for start in range(len(read) - min_overlap + 1):
        observed = read[start:start + len(linker)]
        allowed = len(observed) // 10
        for base, expected in zip(observed, linker):
            if base != expected and base != converted.get(expected):
                allowed -= 1
                if allowed < 0:
                    break
        else:
            return start
    return len(read)


def unconverted_non_cpg(pairs, sequence):
    """Protected cytosines outside CpG on each strand."""
    top = sum(pair == 'CC' and sequence[i + 1:i + 2] not in ('G', 'N', '') for i, pair in enumerate(pairs))
    bottom = sum(pair == 'GG' and i > 0 and sequence[i - 1] not in 'CN' for i, pair in enumerate(pairs))
    return max(top, bottom)


def reconstruct(r1, r2, min_length=40, min_identity=0.9, max_non_cpg=3):
    """(status, sequence). The strands are compared without gaps, so a pair with an indel is discarded."""
    length = min(linker_start(r1, R1_LINKER, {'C': 'T'}), linker_start(r2, R2_LINKER, {'G': 'A'}))
    if length < min_length:
        return 'short', ''
    pairs = [a + b for a, b in zip(r1[:length], r2)]
    sequence = ''.join(RECOVER.get(pair, 'N') for pair in pairs)
    if length - sequence.count('N') < min_identity * length:
        return 'discordant', sequence
    if unconverted_non_cpg(pairs, sequence) > max_non_cpg:
        return 'unconverted', sequence
    return 'recovered', sequence


def reconstruct_files(r1, r2, recovered, converted, **limits):
    counts = Counter()
    with gzip.open(recovered, 'wt') as sequence_out, gzip.open(converted, 'wt') as converted_out:
        for (name, bases1, quality1), (name2, bases2, quality2) in zip(fastq(r1), fastq(r2), strict=True):
            if name != name2:
                raise ValueError(f'mates out of order: {name} and {name2}')
            status, sequence = reconstruct(bases1, bases2, **limits)
            counts[status] += 1
            if status == 'recovered':
                n = len(sequence)
                print(f'@{name}\n{sequence}\n+\n{"".join(map(min, quality1[:n], quality2))}', file=sequence_out)
                print(f'@{name}\n{bases1[:n]}\n+\n{quality1[:n]}', file=converted_out)
    return dict(counts)


OUTCOMES = ('complete_correct', 'partial_correct', 'any_wrong', 'unplaced')
BASES = ('correct_bases', 'wrong_bases', 'unplaced_bases', 'placed_bases_outside_expected')


def compare_bases(expected, records):
    """Count the bases of one read against its expected places, over all of its records.

    Each offset counts once. It is correct only if every record that aligns it gives the expected contig, strand and
    position. If overlapping records disagree, at least one is wrong, so the offset is wrong whatever their order.
    """
    placed = {}
    for record in records:
        for offset, place in template_positions(record).items():
            placed[offset] = placed.get(offset, True) and expected.get(offset) == place
    inside = [placed[offset] for offset in expected if offset in placed]
    correct = sum(inside)
    return dict(zip(BASES, (correct, len(inside) - correct, len(expected) - len(inside), len(placed) - len(inside))))


def read_outcome(bases):
    if bases['wrong_bases']:
        return 'any_wrong'
    if not bases['correct_bases']:
        return 'unplaced'
    return 'partial_correct' if bases['unplaced_bases'] else 'complete_correct'


def score_summary(reads):
    """Read outcomes, which are exclusive, and base totals."""
    outcomes, bases = Counter(map(read_outcome, reads)), Counter()
    for read in reads:
        bases.update(read)
    placed = len(reads) - outcomes['unplaced']
    return {
        'reads': len(reads),
        **{name: outcomes[name] for name in OUTCOMES},
        'wrong_fraction_of_placed': ratio(outcomes['any_wrong'], placed),
        **{name: bases[name] for name in BASES},
        'wrong_base_fraction_of_placed': ratio(bases['wrong_bases'], bases['wrong_bases'] + bases['correct_bases']),
    }


def score(recovered_sam, converted_sam, min_truth_mapq=30, min_mapq=20):
    """Placement of converted R1 where the two-strand sequence has one full-length, high-MAPQ place.

    The denominator is every aligned base of that place, so clipped and unplaced bases stay visible. The selected
    reads are easier than the library, and their error rate is not a library-wide error rate.
    """
    truth, recovered = {}, 0
    for record in primary_alignments(recovered_sam):
        recovered += 1
        if alignment_class(record) == 'full_length' and record.mapq >= min_truth_mapq:
            truth[record.name] = record
    primaries, supplementaries = {}, defaultdict(list)
    for record in alignments(converted_sam):
        if record.name not in truth:
            continue
        if record.flag & 0x800:
            supplementaries[record.name].append(record)
        elif record.name in primaries:
            raise ValueError(f'{record.name}: more than one primary record; the proxy takes single-end R1 only')
        else:
            primaries[record.name] = record
    everything, confident, by_alignment = [], [], defaultdict(list)
    for name, origin in truth.items():
        primary, extra = primaries.get(name), supplementaries.get(name, [])
        mapped = primary is not None and not primary.flag & 4
        if extra and not mapped:
            raise ValueError(f'{name}: supplementary record without a mapped primary')
        records = [primary, *extra] if mapped else []
        if any(read_length(record) != read_length(origin) for record in records):
            raise ValueError(f'{name}: the two alignments describe different read lengths')
        bases = compare_bases(template_positions(origin), records)
        everything.append(bases)
        if mapped:
            by_alignment[alignment_class(primary, extra)].append(bases)
            if admitted := [record for record in records if record.mapq >= min_mapq]:
                confident.append(compare_bases(template_positions(origin), admitted))
    return {
        'scope': 'single-end, single-strand origin proxy; do not pool with PE or PBAT',
        'proxy_selection_rule': f'BWA-MEM2 places the two-strand sequence full-length with MAPQ >= {min_truth_mapq}. '
                                'This is an origin proxy, not independent ground truth.',
        'recovered_reads': recovered,
        'proxy_selected_reads': len(truth),
        'absent_from_converted_sam': len(truth) - len(primaries),
        **{key: value for key, value in score_summary(everything).items() if key != 'reads'},
        'confident': {'rule': f'records with MAPQ >= {min_mapq}, of the reads with at least one',
                      **score_summary(confident)},
        'by_alignment': {name: score_summary(by_alignment[name]) for name in ('full_length', 'soft_clipped', 'split')},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest='command', required=True)
    rebuild = commands.add_parser('reconstruct')
    for name in ('r1', 'r2', 'recovered', 'converted'):
        rebuild.add_argument(name)
    rebuild.add_argument('--min-length', type=int, default=40)
    rebuild.add_argument('--min-identity', type=float, default=0.9)
    rebuild.add_argument('--max-non-cpg', type=int, default=3)
    compare = commands.add_parser('score')
    compare.add_argument('recovered_sam')
    compare.add_argument('converted_sam')
    compare.add_argument('--min-truth-mapq', type=int, default=30)
    compare.add_argument('--min-mapq', type=int, default=20)
    args = parser.parse_args()
    if args.command == 'reconstruct':
        result = reconstruct_files(args.r1, args.r2, args.recovered, args.converted, min_length=args.min_length,
                                   min_identity=args.min_identity, max_non_cpg=args.max_non_cpg)
    else:
        result = score(args.recovered_sam, args.converted_sam, args.min_truth_mapq, args.min_mapq)
    json.dump(result, sys.stdout, indent=2)
    print()


if __name__ == '__main__':
    main()
