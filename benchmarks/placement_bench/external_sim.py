#!/usr/bin/env python3
"""Placement panels from independent read simulators, in the format of generate.py.

  external_sim.py FASTA OUT --simulator sherman|art|mason [--mode MODE] [--pairs N]

Runs the simulator, then writes `R1.fastq.gz`, `R2.fastq.gz` and `truth.tsv.gz` for score.py,
and `external_sim.json` with the commands and counts. The simulator's own files stay in
OUT/raw: their read names hold the true positions, so never map those.

Tools come from PATH (`pixi run` in benchmarks/). Sherman has no conda package: give its script
with --sherman. The truth follows these conventions.

- Positions. The SAM files of ART and Mason2, and the read names and truth set of Sherman, count
  from 1. truth.tsv.gz counts from 0, with half-open intervals.
- Strands. All three make inward-facing pairs. A segment holds the strand of R1. The original
  top strand converts C to T (C2T) and the bottom strand G to A (G2A), as seen on the forward
  reference: OT is R1 +/C2T, OB -/G2A, CTOT -/C2T and CTOB +/G2A.
- Sherman names give neither the strand nor the swap of mates in a non-directional library.
  Both follow from the reads. Its truth set lists conversions along the original strand, without
  read names, so it is divided among the reads in order. Sherman converts each mate on its own,
  so mates must not overlap: together they would not be one molecule.
- CIGAR. Indels are sequencing errors, not variants: the truth is the path of the reads. Mismatches
  are errors too, so aligned bases are always `=`. ART's own = and X are checked on the reference.
  Mason2 realigns its SAM to the unconverted reference: an indel error at a read end becomes
  mismatches, and conversions can move an indel. The path in the read name, which must explain
  the read, replaces the SAM path where that one needs more edits.
- CpG states are what the converted molecule shows before sequencing errors, as in generate.py:
  M is an unconverted cytosine. Sherman's truth set and Mason2's SAMPLE_SEQUENCE hold them.

A pair is left out, and counted, when one path cannot describe both mates (an indel error where
they overlap), when it touches a reference N, or when its bases fit two strands.
"""

import argparse
import hashlib
import json
import os
import random
import re
import subprocess
from collections import Counter, namedtuple
from itertools import groupby
from pathlib import Path

from common import TRUTH_COLUMNS, Fasta, expand, parse_segments, revcomp, write_gzip
from oracle import ROUTES, compatible, mismatches

MODES = {'sherman': ('directional', 'non-directional'), 'art': ('dna',),
         'mason': ('directional', 'non-directional', 'dna')}
PROTOCOLS = {(False, 'C2T'): 'OT', (True, 'G2A'): 'OB', (True, 'C2T'): 'CTOT', (False, 'G2A'): 'CTOB',
             (False, 'DNA'): 'DNA', (True, 'DNA'): 'DNA'}
UNMETHYLATED = 0.5, 99.5  # percent of CpH that stays C, and that is converted

# `columns`: the reference position of each read base in forward orientation, None if inserted.
Mate = namedtuple('Mate', 'columns bases quality')
# `reverse` is the strand of R1. `converted` holds positions of converted cytosines, None for DNA.
Pair = namedtuple('Pair', 'contig reverse chemistry mates converted')
AMBIGUOUS = 'ambiguous_strand'


def read_plain_fastq(path):
    """(header without @, bases, quality) of an uncompressed FASTQ."""
    with open(path) as lines:
        for header in lines:
            bases = next(lines).rstrip('\n')
            next(lines)
            yield header[1:].rstrip('\n'), bases, next(lines).rstrip('\n')


def read_pairs(first, second):
    return zip(read_plain_fastq(first), read_plain_fastq(second), strict=True)


# ---- SAM: ART and Mason2 ------------------------------------------------------------------


def sam_columns(position, cigar):
    """Reference position of each read base, from a 1-based SAM position."""
    if re.sub(r'\d+[=XMID]', '', cigar):
        raise ValueError(f'unsupported CIGAR {cigar}')
    columns, at = [], position - 1
    for length, op in re.findall(r'(\d+)([=XMID])', cigar):
        length = int(length)
        columns += [None] * length if op == 'I' else [] if op == 'D' else range(at, at + length)
        at += 0 if op == 'I' else length
    return columns


def read_sam(path, fasta):
    """{(name, mate): (contig, reverse, Mate)}. The bases are as sequenced."""
    records = {}
    with open(path) as lines:
        for line in lines:
            if line.startswith('@'):
                continue
            name, flag, contig, position, _, cigar, _, _, _, bases, quality = line.rstrip('\n').split('\t')[:11]
            flag, position = int(flag), int(position)
            if flag & 4:
                raise ValueError(f'{name}: the simulator gave no position')
            columns, query = sam_columns(position, cigar), 0
            for length, op in re.findall(r'(\d+)([=XMID])', cigar):
                if op in '=X':
                    start = columns[query]
                    same = [a == b for a, b in zip(bases[query:query + int(length)],
                                                   fasta.fetch(contig, start, start + int(length)), strict=True)]
                    if not all(s == (op == '=') for s in same):
                        raise ValueError(f'{name}: {cigar} at {contig}:{position} contradicts the reference')
                query += int(length) if op != 'D' else 0
            if len(columns) != len(bases):
                raise ValueError(f'{name}: {cigar} does not fit {len(bases)} bases')
            reverse = bool(flag & 16)
            mate = Mate(columns, revcomp(bases) if reverse else bases, quality[::-1] if reverse else quality)
            records[name, 2 if flag & 128 else 1] = contig, reverse, mate
    return records


def sam_pairs(sam, first, second, fasta):
    """(contig, R1 strand, mates, FASTQ headers) in the order of the FASTQ files."""
    records = read_sam(sam, fasta)
    for reads in read_pairs(first, second):
        found = []
        for number, (header, bases, quality) in enumerate(reads, 1):
            record = records.pop((re.sub(r'/[12]$', '', header.split()[0]), number))
            if (record[2].bases, record[2].quality) != (bases, quality):
                raise ValueError(f'{header.split()[0]}: SAM and FASTQ differ')
            found.append(record)
        (contig, reverse, one), (other, opposite, two) = found
        if contig != other or reverse == opposite:
            raise ValueError(f'{reads[0][0].split()[0]}: the mates do not face each other')
        yield contig, reverse, (one, two), [header for header, _, _ in reads]
    if records:
        raise ValueError(f'{len(records)} SAM records without a read')


def parse_art(sam, first, second, fasta):
    for contig, reverse, mates, _ in sam_pairs(sam, first, second, fasta):
        yield Pair(contig, reverse, 'DNA', mates, None)


def edits(columns, bases, contig, chemistry, fasta):
    """Edits of one path of a read in forward orientation, given the conversion."""
    placed = [p for p in columns if p is not None]
    start, end = placed[0], placed[-1] + 1
    reference = fasta.fetch(contig, start, end)
    return (len(columns) - len(placed) + end - start - len(placed)
            + sum(p is not None and not compatible(b, reference[p - start], chemistry)
                  for p, b in zip(columns, bases, strict=True)))


def parse_mason(sam, first, second, fasta, mode):
    """Needs --embed-read-info: SAMPLE_SEQUENCE is the converted template before sequencing errors."""
    for contig, reverse, mates, headers in sam_pairs(sam, first, second, fasta):
        name, templates, simulated = headers[0].split()[0], [], []
        for header, opposite in zip(headers, (reverse, not reverse)):
            info = dict(item.split('=', 1) for item in header.split()[1:])
            if info['STRAND'] != 'FR'[opposite]:
                raise ValueError(f'{name}: SAM and read name differ in strand')
            template, start = info['SAMPLE_SEQUENCE'], int(info['BEGIN_POS'])
            templates.append((start, revcomp(template) if opposite else template))
            ops = re.findall(r'\d+[MXID]', info['CIGAR'])
            errors = sum(int(op[:-1]) for op in ops if op[-1] != 'M')
            simulated.append((sam_columns(start + 1, ''.join(ops[::-1] if opposite else ops)), errors))
        references = [fasta.fetch(contig, start, start + len(t)) for start, t in templates]
        fits = [chemistry for strand, chemistry in ROUTES[mode] if strand == reverse
                and not any(mismatches(t, r, chemistry) for (_, t), r in zip(templates, references))]
        if not fits:
            raise ValueError(f'{name}: the template contradicts the reference')
        if len(fits) > 1:
            yield AMBIGUOUS
            continue
        [chemistry] = fits
        chosen = []
        for mate, opposite, (columns, errors) in zip(mates, (reverse, not reverse), simulated):
            bases = revcomp(mate.bases) if opposite else mate.bases
            cost = edits(columns, bases, contig, chemistry, fasta)
            if cost > errors:
                raise ValueError(f'{name}: the read name lists {errors} errors, but its path needs {cost}')
            realigned = edits(mate.columns, bases, contig, chemistry, fasta) <= cost
            chosen.append(mate if realigned else mate._replace(columns=columns))
        converted = None if chemistry == 'DNA' else {
            start + i for (start, t), r in zip(templates, references) for i in range(len(t)) if t[i] != r[i]}
        yield Pair(contig, reverse, chemistry, tuple(chosen), converted)


# ---- Sherman --------------------------------------------------------------------------------


def read_changes(path):
    """(contig, 0-based position) of every line of positional_changes.txt."""
    with open(path) as lines:
        return [(contig, int(position) - 1) for contig, position, *_ in (li.split() for li in lines)]


def locate(first, second, contig, start, end, mode, fasta):
    """The strands that explain both reads best, as (reverse, chemistry)."""
    costs = {}
    for reverse, chemistry in ROUTES[mode]:
        left, right = (second, revcomp(first)) if reverse else (first, revcomp(second))
        costs[reverse, chemistry] = (mismatches(left, fasta.fetch(contig, start, start + len(left)), chemistry)
                                     + mismatches(right, fasta.fetch(contig, end - len(right), end), chemistry))
    return [strand for strand, cost in costs.items() if cost == min(costs.values())]


def owned(pair, changes, at):
    """End of the longest run of changes from `at` that one fragment can have made.

    They follow the original strand. Sherman also converts, and lists, one base past the 3' end
    of each mate, which it then cuts off.
    """
    step = 1 if pair.chemistry == 'C2T' else -1
    positions = {p + d for m in pair.mates for p in m.columns for d in (0, step)}
    last = None
    while at < len(changes):
        contig, position = changes[at]
        if contig != pair.contig or position not in positions or last is not None and (position - last) * step <= 0:
            break
        last = position
        at += 1
    return at


def disagreements(pair, changes, fasta):
    """Cytosines whose state in the reads is not the one in the truth set."""
    changed, count = {p for _, p in changes}, 0
    original, shown = ('C', 'T') if pair.chemistry == 'C2T' else ('G', 'A')
    for reverse, mate in zip((pair.reverse, not pair.reverse), pair.mates):
        bases = revcomp(mate.bases) if reverse else mate.bases
        reference = fasta.fetch(pair.contig, mate.columns[0], mate.columns[-1] + 1)
        count += sum((b == shown) != (p in changed)
                     for p, b, r in zip(mate.columns, bases, reference, strict=True) if r == original)
    return count


def parse_sherman(first, second, truth_set, fasta, mode):
    pairs, unclear = [], set()
    for (header, one, quality1), (other, two, quality2) in read_pairs(first, second):
        name = re.fullmatch(r'(\d+_(.+):(\d+)-(\d+))(?:_R1|/1)', header)
        if not name or re.sub(r'(_R|/)2$', '', other) != name[1]:
            raise ValueError(f'not a pair of Sherman: {header}, {other}')
        contig, start, end = name[2], int(name[3]) - 1, int(name[4])
        # Sherman reads one base more than it reports, so windows must be apart by one.
        if end - start <= len(one) + len(two):
            raise ValueError(f'{header}: Sherman converts overlapping mates independently')
        strands = locate(one, two, contig, start, end, mode, fasta)
        reverse, chemistry = strands[0]
        if len(strands) > 1:
            unclear.add(len(pairs))
        left, right = (two, one) if reverse else (one, two)
        left, right = range(start, start + len(left)), range(end - len(right), end)
        columns = (right, left) if reverse else (left, right)
        pairs.append(Pair(contig, reverse, chemistry, (Mate(list(columns[0]), one, quality1),
                                                       Mate(list(columns[1]), two, quality2)), None))
    changes, at = read_changes(truth_set), 0
    for i, pair in enumerate(pairs):
        end = owned(pair, changes, at)
        if i + 1 < len(pairs):
            # The next fragment may continue the run. The reads tell where it starts.
            following = pairs[i + 1]
            starts = [k for k in range(end, at - 1, -1) if k == end or owned(following, changes, k) > k]
            if len(starts) > 1:
                end = min(starts, key=lambda k: (
                    disagreements(pair, changes[at:k], fasta)
                    + disagreements(following, changes[k:owned(following, changes, k)], fasta)))
        converted = {position for _, position in changes[at:end]}
        at = end
        yield AMBIGUOUS if i in unclear else pair._replace(converted=converted)
    if at != len(changes):
        raise ValueError(f'line {at + 1} of the truth set fits no read')


# ---- Truth --------------------------------------------------------------------------------------


def join_mates(left, right):
    """Columns of the fragment, or None if one path cannot describe both mates."""
    start, end = (next(p for p in columns if p is not None) for columns in (right, left[::-1]))
    end += 1
    if start >= end:
        joined = [*left, *range(end, start), *right]
    elif left[-1] is None:
        return None
    else:
        last = max((i for i, p in enumerate(right) if p is not None and p < end))
        joined = [*left, *right[last + 1:]]
    return joined if joined[-len(right):] == right else None


def column_cigar(columns):
    """(start, end, CIGAR) of columns, with one = run between indels."""
    placed = [p for p in columns if p is not None]
    ops, previous = [], placed[0] - 1
    for position in columns:
        if position is None:
            ops.append('I')
            continue
        ops += ['D'] * (position - previous - 1) + ['=']
        previous = position
    return placed[0], placed[-1] + 1, ''.join(f'{len(list(run))}{op}' for op, run in groupby(ops))


def cpg_states(pair, fasta):
    """State of every reference CpG cytosine of the converted strand that a read covers."""
    if pair.converted is None:
        return
    offset, strand = (0, '+') if pair.chemistry == 'C2T' else (-1, '-')
    for p in sorted({p for mate in pair.mates for p in mate.columns if p is not None}):
        if p + offset >= 0 and fasta.fetch(pair.contig, p + offset, p + offset + 2) == 'CG':
            yield f'{pair.contig}:{p}:{strand}:{"U" if p in pair.converted else "M"}'


def truth_row(pair, name, simulator, mode, fasta):
    """The row of truth.tsv.gz as a dictionary, or the reason to leave the pair out."""
    left, right = (m.columns for m in (reversed(pair.mates) if pair.reverse else pair.mates))
    columns = join_mates(left, right)
    if columns is None:
        return 'mates_disagree'
    start, end, cigar = column_cigar(columns)
    if set(fasta.fetch(pair.contig, start, end)) - set('ACGT'):
        return 'ambiguous_reference'
    segments = f'{pair.contig}:{start}-{end}:{"-" if pair.reverse else "+"}:{pair.chemistry}:{cigar}'
    # The scorer must recover the position that the simulator gave to every base.
    places = expand(parse_segments(segments)[0].blocks)
    for mate, reverse in zip(pair.mates, (pair.reverse, not pair.reverse)):
        for offset, position in enumerate(reversed(mate.columns) if reverse else mate.columns):
            at = places.get(offset if mate is pair.mates[0] else len(columns) - 1 - offset)
            if at != (None if position is None else (pair.contig, position)):
                raise RuntimeError(f'{name}: {segments} moves a base')
    return dict.fromkeys(TRUTH_COLUMNS, '.') | {
        'read_name': name, 'original_molecule_id': name, 'panel': f'external_{simulator}', 'mode': mode,
        'strand_protocol': PROTOCOLS[pair.reverse, pair.chemistry], 'primer_trim': 0,
        'true_fragment_len': len(columns), 'segments': segments,
        'cpg_truth': ','.join(cpg_states(pair, fasta)) or '.', 'control_tag': simulator}


def write_panel(pairs, count, simulator, mode, fasta, out, seed=1):
    """Write `count` random pairs under neutral names in random order. Returns the counts.

    ART and Mason2 go through the genome in order, so an unshuffled index would tell the contig.
    """
    kept, left_out = [], Counter()
    for pair in pairs:
        row = pair if isinstance(pair, str) else truth_row(pair, '', simulator, mode, fasta)
        if isinstance(row, str):
            left_out[row] += 1
        else:
            kept.append((pair, row))
    if len(kept) < count:
        raise ValueError(f'{simulator} gave {len(kept)} usable pairs of {count}; left out: {dict(left_out)}')
    fastqs, truth = ([], []), ['\t'.join(TRUTH_COLUMNS) + '\n']
    for i, (pair, row) in enumerate(random.Random(seed).sample(kept, count)):
        name = f'ext_{i}'
        row |= {'read_name': name, 'original_molecule_id': name}
        for fastq, mate in zip(fastqs, pair.mates):
            fastq.append(f'@{name}\n{mate.bases}\n+\n{mate.quality}\n')
        truth.append('\t'.join(str(row[c]) for c in TRUTH_COLUMNS) + '\n')
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    for number, fastq in enumerate(fastqs, 1):
        write_gzip(out / f'R{number}.fastq.gz', ''.join(fastq))
    write_gzip(out / 'truth.tsv.gz', ''.join(truth))
    return {'simulated': len(kept) + left_out.total(), 'written': count, 'left_out': dict(left_out)}


# ---- Running the simulators --------------------------------------------------------------------


def simulate(args, fasta, raw):
    """Run one simulator in `raw`. Returns (pairs, commands)."""
    raw.mkdir(parents=True)
    # A folder of its own: Sherman reads every .fa in it, and Mason2 writes an index beside the file.
    genome = raw / 'genome' / 'genome.fa'
    genome.parent.mkdir()
    genome.symlink_to(args.fasta.resolve())
    commands, environment = [], os.environ | {'PERL_RAND_SEED': str(args.seed)}

    def run(*command):
        commands.append([str(c) for c in command])
        with open(raw / 'log.txt', 'a') as log:
            print('$', *command, file=log, flush=True)
            if subprocess.run(commands[-1], stdout=log, stderr=log, env=environment).returncode:
                raise SystemExit(f'{command[0]} failed, see {log.name}')

    length, mean, spread = args.read_length, args.fragment_mean, args.fragment_sd
    # Spare pairs replace those that are left out.
    count = args.pairs + args.pairs // 10 + 50
    first, second, sam = raw / 'reads1.fq', raw / 'reads2.fq', raw / 'reads.sam'
    if args.simulator == 'sherman':
        # Sherman draws I to X - 1 and makes the fragment one base shorter.
        low, high = max(2 * length + 1, mean - 2 * spread), mean + 2 * spread
        if high < low:
            raise SystemExit(f'Sherman needs fragments over {2 * length} bases: raise --fragment-mean')
        # Older versions of Perl ignore PERL_RAND_SEED, the only way to seed Sherman.
        run('perl', '-e', 'use 5.038')
        run('perl', args.sherman.resolve(), '-l', length, '-n', count, '-pe', '-I', low + 1, '-X', high + 2,
            '-CG', 100 - args.methylated, '-CH', UNMETHYLATED[1], '-e', args.error_rate, '--truth_set',
            '--genome_folder', genome.parent.resolve(), '--output_dir', raw.resolve(),
            *(['--non_directional'] if args.mode == 'non-directional' else []))
        return parse_sherman(raw / 'simulated_1.fastq', raw / 'simulated_2.fastq', raw / 'positional_changes.txt',
                             fasta, args.mode), commands
    if args.simulator == 'art':
        rates = [] if args.indel_rate is None else [
            v for option in ('-ir', '-ir2', '-dr', '-dr2') for v in (option, args.indel_rate)]
        run('art_illumina', '-ss', args.art_system, '-sam', '-na', '-p', '-l', length, '-m', mean, '-s', spread,
            '-f', f'{2 * length * count / sum(fasta.contigs.values()):.8f}', '-rs', args.seed, *rates,
            '-i', genome, '-o', raw / 'reads')
        return parse_art(sam, first, second, fasta), commands
    options = [] if args.indel_rate is None else ['--illumina-prob-insert', args.indel_rate,
                                                 '--illumina-prob-deletion', args.indel_rate]
    if args.mode != 'dna':
        level = UNMETHYLATED[0] / 100
        run('mason_methylation', '--version-check', 0, '--seed', args.seed, '-i', genome, '-o', raw / 'levels.fa',
            '--meth-cg-mu', args.methylated / 100, '--meth-chg-mu', level, '--meth-chg-sigma', level / 10,
            '--meth-chh-mu', level, '--meth-chh-sigma', level / 10)
        options += ['--meth-fasta-in', raw / 'levels.fa', '--enable-bs-seq', '--bs-seq-conversion-rate', 1,
                    '--bs-seq-protocol', 'directional' if args.mode == 'directional' else 'undirectional']
    run('mason_simulator', '--version-check', 0, '--seed', args.seed, '--meth-seed', args.seed, '--num-threads', 1,
        '-ir', genome, '-n', count, '-o', first, '-or', second, '-oa', sam, '--embed-read-info',
        '--illumina-read-length', length, '--fragment-mean-size', mean, '--fragment-size-std-dev', spread, *options)
    return parse_mason(sam, first, second, fasta, args.mode), commands


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('fasta', type=Path, help='uncompressed reference')
    parser.add_argument('out', type=Path, help='output directory, new')
    parser.add_argument('--simulator', choices=MODES, required=True)
    parser.add_argument('--mode', choices=('dna', 'directional', 'non-directional'),
                        help='default: dna for art, else directional')
    parser.add_argument('--pairs', type=int, default=2000)
    parser.add_argument('--seed', type=int, default=1)
    parser.add_argument('--read-length', type=int, default=100)
    parser.add_argument('--fragment-mean', type=int, default=250)
    parser.add_argument('--fragment-sd', type=int, default=50,
                        help='Sherman draws evenly within two of these, above twice the read length')
    parser.add_argument('--methylated', type=float, default=70, help='percent of CpGs (Sherman, Mason2)')
    parser.add_argument('--error-rate', type=float, default=0.5, help='percent of bases (Sherman)')
    parser.add_argument('--indel-rate', type=float, help='insertions, and deletions, per base (ART, Mason2)')
    parser.add_argument('--art-system', default='HSXt', help='quality profile of ART, HiSeqX by default')
    parser.add_argument('--sherman', type=Path, help='the Sherman script')
    args = parser.parse_args()
    args.mode = args.mode or MODES[args.simulator][0]
    if args.mode not in MODES[args.simulator]:
        parser.error(f'{args.simulator} has no {args.mode} mode')
    if args.simulator == 'sherman' and not args.sherman:
        parser.error('--simulator sherman needs --sherman')
    fasta = Fasta(args.fasta)
    args.out.mkdir(parents=True)
    pairs, commands = simulate(args, fasta, args.out / 'raw')
    report = {'simulator': args.simulator, 'mode': args.mode, 'seed': args.seed, 'commands': commands}
    if args.sherman:
        report['sherman_sha256'] = hashlib.sha256(args.sherman.read_bytes()).hexdigest()
    report |= write_panel(pairs, args.pairs, args.simulator, args.mode, fasta, args.out, args.seed)
    (args.out / 'external_sim.json').write_text(json.dumps(report, indent=1) + '\n')
    print(json.dumps({k: report[k] for k in ('simulator', 'mode', 'simulated', 'written', 'left_out')}))


if __name__ == '__main__':
    main()
