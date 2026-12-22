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
from collections import Counter

from evaluate import alignment_class, fastq, primary_alignments, ratio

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


def template_positions(record):
    """{offset from the 5' end of the read: (contig, reverse, reference position)}"""
    length = sum(n for n, op in record.cigar if op in 'MIS=XH')
    reverse = bool(record.flag & 16)
    query, reference, places = 0, record.position, {}
    for n, op in record.cigar:
        if op in 'M=X':
            for i in range(n):
                offset = query + i
                places[length - 1 - offset if reverse else offset] = record.contig, reverse, reference + i
        query += n if op in 'MIS=XH' else 0
        reference += n if op in 'MDN=X' else 0
    return places


def score(recovered_sam, converted_sam, min_truth_mapq=30, min_mapq=20):
    """Placement of converted R1 where the two-strand sequence has one full-length, high-MAPQ place.

    The unambiguous subset is easier than the library. Its error rate is not a library-wide error rate.
    """
    truth, counts = {}, Counter()
    for record in primary_alignments(recovered_sam):
        counts['recovered_reads'] += 1
        if alignment_class(record) == 'full_length' and record.mapq >= min_truth_mapq:
            truth[record.name] = record
    seen = set()
    for record in primary_alignments(converted_sam):
        if record.name not in truth:
            continue
        if record.name in seen:
            raise ValueError(f'{record.name}: more than one primary record; the proxy takes single-end R1 only')
        seen.add(record.name)
        if record.flag & 4:
            continue
        expected, observed = template_positions(truth[record.name]), template_positions(record)
        agree = sum(expected.get(offset) == place for offset, place in observed.items())
        outcome = 'correct' if agree * 2 > len(observed) else 'wrong'
        counts[outcome] += 1
        counts[outcome, record.mapq >= min_mapq and record.tags.get('ZT') != '1'] += 1
        counts[outcome, alignment_class(record)] += 1
    placed = counts['correct'] + counts['wrong']
    confident = counts['correct', True] + counts['wrong', True]
    return {
        'scope': 'single-end, single-strand origin proxy; do not pool with PE or PBAT',
        'recovered_reads': counts['recovered_reads'],
        'unambiguous_reads': len(truth),
        'unplaced': len(truth) - placed,
        'correct': counts['correct'],
        'wrong': counts['wrong'],
        'wrong_fraction_of_placed': ratio(counts['wrong'], placed),
        'confident': {'min_mapq': min_mapq, 'correct': counts['correct', True], 'wrong': counts['wrong', True],
                      'wrong_fraction': ratio(counts['wrong', True], confident)},
        'by_alignment': {name: {o: counts[o, name] for o in ('correct', 'wrong')}
                         for name in ('full_length', 'soft_clipped', 'split')},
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
