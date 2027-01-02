#!/usr/bin/env python3
"""Simulate bisulfite reads whose origin and CpG states are known.

Writes R1.fastq.gz, R2.fastq.gz and truth.tsv.gz. Only the Python standard
library is needed, and the same arguments always give the same files.

`--single` omits R2, its truth and simulated PCR copies.
`--example` writes the reads shipped in example/ instead.

The opt-in pbat-readthrough-n6 and pbat-readthrough-n9 conditions add random
primers before copying the opposite strand. Each read starts with its own
primer and can reach part or all of its mate's copied primer, then adapter.
For these conditions, genomic intervals exclude both synthetic primers and
the first genomic base of either read is at offset clip.

Truth columns:
  name      read name
  original  name of the original molecule (differs from `name` for a PCR copy)
  clip      primer bases at the 5' end of each read
  segments  genomic intervals in R1 order, contig:start-end:strand (0-based, half-open)
  cpgs      CpG cytosines a read covers, contig:position:state (0-based, M or U)
"""

import argparse
import gzip
import random
import re
from itertools import pairwise
from pathlib import Path

READ_LENGTH = 100
ADAPTERS = ('AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC', 'AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT')
METHYLATED_CPG = 0.7
UNCONVERTED = 0.005
PRIMER_MISMATCH = 0.2
QUALITIES = ((37, 0.90), (25, 0.08), (11, 0.02))

# direction, segment lengths, primer bases, fraction of PCR copies
CONDITIONS = {
    'wgbs': ('directional', [(150, 400)], 0, 0.1),
    'short': ('directional', [(30, 90)], 0, 0.0),
    'pbat': ('pbat', [(110, 300)], 6, 0.0),
    'chimera': ('pbat', [(55, 150), (55, 150)], 6, 0.0),
    'wgbs-mixed': ('non-directional', [(150, 400)], 0, 0.1),
    'pbat-mixed': ('non-directional', [(110, 300)], 6, 0.0),
    'rrbs': ('directional', [(40, 220)], 0, 0.0),
}
# Keep these separate so both this script and compare.py retain their defaults.
# Vary the end from a long adapter tail to a partially sequenced copied primer.
READ_THROUGH = {
    f'pbat-readthrough-n{n}': ('pbat', [(35, READ_LENGTH - n - 1)], n, 0.15)
    for n in (6, 9)
}

# The library shipped in example/. Its fragment ends are also filled in.
EXAMPLE = ('directional', [(50, 200)], 0, 0.15)
EXAMPLE_PAIRS = 8000

COMPLEMENT = str.maketrans('ACGTN', 'TGCAN')


def revcomp(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def open_text(path):
    return gzip.open(path, 'rt') if str(path).endswith('.gz') else open(path)


def load_fasta(path):
    contigs, name = {}, None
    with open_text(path) as lines:
        for line in lines:
            if line.startswith('>'):
                name = line[1:].split()[0]
                contigs[name] = []
            else:
                contigs[name].append(line.strip().upper())
    return {name: ''.join(parts) for name, parts in contigs.items()}


def sample_segment(rng, genome, contigs, weights, length):
    while True:
        contig = rng.choices(contigs, weights)[0]
        start = rng.randrange(1, len(genome[contig]) - length - 1)
        if set(genome[contig][start - 1:start + length + 1]) <= set('ACGT'):
            return contig, start, start + length, rng.choice('+-')


def mspi_fragments(genome, minimum, maximum):
    """Size-select complete C|CGG digests with two bases of 3' fill-in."""
    for contig, seq in genome.items():
        cuts = (match.start() + 1 for match in re.finditer('CCGG', seq))
        for start, cut in pairwise(cuts):
            end = cut + 2
            if minimum <= end - start <= maximum and not re.search('[^ACGT]', seq[start:end]):
                yield contig, start, end


def convert(rng, genome, segments):
    """Return the converted strand, with the CpG state at each of its bases."""
    bases, states = [], []
    for contig, start, end, strand in segments:
        # One extra base gives the context of the last cytosine.
        if strand == '+':
            sequence = genome[contig][start:end + 1]
        else:
            sequence = revcomp(genome[contig][start - 1:end])
        for i in range(end - start):
            base, state = sequence[i], None
            if base == 'C':
                cpg = sequence[i + 1] == 'G'
                methylated = cpg and rng.random() < METHYLATED_CPG
                kept = methylated or rng.random() < UNCONVERTED
                base = 'C' if kept else 'T'
                if cpg:
                    position = start + i if strand == '+' else end - 1 - i
                    state = (contig, position, 'M' if kept else 'U')
            bases.append(base)
            states.append(state)
    return ''.join(bases), states


def fill_in(rng, converted, states):
    """Make up to 12 bases at the 3' end unmethylated, as end repair does."""
    start = len(converted) - min(rng.randint(0, 12), rng.randint(0, 12))
    states = states[:start] + [state and (*state[:2], 'U') for state in states[start:]]
    return converted[:start] + converted[start:].replace('C', 'T'), states


def substitute(rng, base):
    return rng.choice('ACGT'.replace(base, ''))


def add_primer(rng, template, length):
    primer = (substitute(rng, base) if rng.random() < PRIMER_MISMATCH else base for base in template[:length])
    return ''.join(primer) + template[length:]


def sequence_read(rng, template, adapter):
    bases = (template + adapter + 'A' * READ_LENGTH)[:READ_LENGTH]
    scores, weights = zip(*QUALITIES)
    qualities = rng.choices(scores, weights, k=READ_LENGTH)
    bases = ''.join(substitute(rng, b) if rng.random() < 10 ** (-q / 10) else b for b, q in zip(bases, qualities))
    return bases, ''.join(chr(q + 33) for q in qualities)


def simulate(genome, condition, pairs, seed, single=False):
    copied = condition in READ_THROUGH
    if copied:
        direction, lengths, clip, copies = READ_THROUGH[condition]
    else:
        direction, lengths, clip, copies = EXAMPLE if condition == 'example' else CONDITIONS[condition]
    rng = random.Random(f'{condition}:{seed}')
    contigs = [name for name in genome if len(genome[name]) > 1000]
    weights = [len(genome[name]) for name in contigs]
    if condition == 'rrbs':
        fragments = list(mspi_fragments(genome, *lengths[0]))
        if not fragments:
            raise ValueError('No size-selected MspI fragments in the reference')
    if direction == 'non-directional':
        orientations = [i % 2 == 1 for i in range(pairs)]
        rng.shuffle(orientations)
    previous = {}
    for number in range(pairs):
        name = f'{condition}_{number}'
        pbat = orientations[number] if direction == 'non-directional' else direction == 'pbat'
        if not single and pbat in previous and rng.random() < copies:
            original, templates, segments, cpgs = previous[pbat]
        else:
            if condition == 'rrbs':
                segments = [(*rng.choice(fragments), rng.choice('+-'))]
            else:
                segments = [sample_segment(rng, genome, contigs, weights, rng.randint(*size)) for size in lengths]
            converted, states = convert(rng, genome, segments)
            if condition == 'example':
                converted, states = fill_in(rng, converted, states)
            if condition == 'rrbs':
                # In either orientation the synthesized CG converts to TG.
                converted = converted[:-2] + 'TG'
                states[-2:] = [None, None]
            size = len(converted)
            # Every genomic base fits between the synthetic primers and is
            # sequenced by both mates in the copied-primer panel.
            if single and not copied:
                visible = (states[::-1] if pbat else states)[clip:READ_LENGTH]
            else:
                visible = states if copied else [
                    state for i, state in enumerate(states)
                    if clip <= i < READ_LENGTH or size - READ_LENGTH <= i < size - clip
                ]
            cpgs = [state for state in visible if state]
            templates = [converted, revcomp(converted)]
            if pbat:
                templates.reverse()
                segments = [(c, s, e, '-' if strand == '+' else '+') for c, s, e, strand in reversed(segments)]
            if copied:
                p1, p2 = (''.join(rng.choices('ACGT', k=clip)) for _ in range(2))
                molecule = p1 + templates[0] + revcomp(p2)
                templates = [molecule, revcomp(molecule)]
            else:
                templates = [add_primer(rng, template, clip) for template in templates]
            original = name
            previous[pbat] = original, templates, segments, cpgs
        if single:
            templates = templates[:1]
        reads = [sequence_read(rng, template, adapter) for template, adapter in zip(templates, ADAPTERS)]
        row = (name, original, str(clip),
               ','.join(f'{c}:{s}-{e}:{strand}' for c, s, e, strand in segments),
               ','.join(f'{c}:{p}:{state}' for c, p, state in cpgs) or '.')
        yield name, reads, row


def write_gzip(path, text):
    path.write_bytes(gzip.compress(text.encode(), 9, mtime=0))


def write_panel(genome, condition, pairs, seed, out, prefix='', single=False):
    out.mkdir(parents=True, exist_ok=True)
    fastqs = [[] for _ in range(1 if single else 2)]
    truth = ['name\toriginal\tclip\tsegments\tcpgs\n']
    for name, reads, row in simulate(genome, condition, pairs, seed, single):
        for fastq, (bases, qualities) in zip(fastqs, reads):
            fastq.append(f'@{name}\n{bases}\n+\n{qualities}\n')
        truth.append('\t'.join(row) + '\n')
    for mate, fastq in enumerate(fastqs, 1):
        write_gzip(out / f'{prefix}R{mate}.fastq.gz', ''.join(fastq))
    if condition != 'example':
        write_gzip(out / 'truth.tsv.gz', ''.join(truth))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('reference', type=Path, help='FASTA, plain or gzip')
    parser.add_argument('out', type=Path, help='output directory; one subdirectory per condition')
    parser.add_argument('--example', action='store_true', help='write the reads of example/ straight into `out`')
    parser.add_argument('--conditions', nargs='+', choices=[*CONDITIONS, *READ_THROUGH],
                        default=['wgbs', 'short', 'pbat', 'chimera'])
    parser.add_argument('--single', action='store_true', help='sequence only R1')
    parser.add_argument('--pairs', type=int, default=10000)
    parser.add_argument('--seed', type=int, default=1)
    args = parser.parse_args()
    genome = load_fasta(args.reference)
    if args.example:
        write_panel(genome, 'example', EXAMPLE_PAIRS, 1, args.out, 'sample_')
    else:
        for condition in args.conditions:
            write_panel(genome, condition, args.pairs, args.seed, args.out / condition, single=args.single)
