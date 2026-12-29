#!/usr/bin/env python3
"""Generate placement panels with an external truth table.

Independent of benchmarks/simulate.py: donor variants, conversion, PCR, primers, adapters
and errors are modelled here from the molecule up. The files depend only on the reference
and on (split, panel, seed, pairs, adapter).

The `dev` and `eval` splits use disjoint contigs (odd and even autosomes, or the contigs
named after the split in the small reference) and different error, variant and length
regimes. Develop on `dev`. Keep `eval` for a final comparison.

  generate.py --make-small-ref DIR          write small.fa and small.regions.json
  generate.py --mine-regions FASTA OUT      find paralogs and repeats of a real genome
  generate.py FASTA REGIONS OUT --panels wgbs_pe100 --split dev --pairs 2000
"""

import argparse
import json
import random
import re
from collections import defaultdict
from pathlib import Path

from common import TRUTH_COLUMNS, Fasta, parse_segments, revcomp, write_gzip
from oracle import equivalent_shifts

DEFAULT_ADAPTER = 'truseq'
ADAPTERS = {
    'truseq': ('AGATCGGAAGAGCACACGTCTGAACTCCAGTCA', 'AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT'),
    'nextera': ('CTGTCTCTTATACACATCTCCGAGCCCACGAGAC', 'CTGTCTCTTATACACATCTGACGCTGCCGACGA'),
    'mgi': ('AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA', 'AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG'),
    'elevate': ('ATGTCGGAAGGTGTGCAGGCTACCGCTTGTCAACT', 'ATGTCGGAAGGTGTCTGGTGAGCCAATCCAGCACG'),
}

# quality: first cycle, loss at the last cycle, exponent of the decay, spread
REGIMES = {
    'dev': {
        'quality': (37, 12, 2.5, 3), 'snp': 0.0015, 'indel': 0.0002, 'pcr': 0.12, 'insert': (220, 60),
        'trim': 9, 'methylated': 0.7, 'indel_skew': 2.0, 'junction': (0, 8), 'cluster': (3, 5),
    },
    'eval': {
        'quality': (35, 18, 1.8, 4), 'snp': 0.003, 'indel': 0.0005, 'pcr': 0.15, 'insert': (330, 90),
        'trim': 6, 'methylated': 0.55, 'indel_skew': 1.0, 'junction': (0, 14), 'cluster': (4, 7),
    },
}
UNCONVERTED = 0.005
PRIMER_MISMATCH = 0.2

# mode, read length, paired
PANELS = {
    'wgbs_pe100': ('directional', 100, True),
    'wgbs_pe150': ('directional', 150, True),
    'short_readthrough': ('directional', 100, True),
    'paralog_mu': ('directional', 100, True),
    'indels_and_splits': ('directional', 100, True),
    'false_controls': ('directional', 100, True),
    'false_overlap_short': ('dna', 100, True),
    'pbat': ('pbat', 100, True),
    'non_directional': ('non-directional', 100, True),
    'single_end': ('directional', 100, False),
    'dna': ('dna', 100, True),
}

# This control needs an eligible direct repeat, which some mined references lack.
DEFAULT_PANELS = [panel for panel in PANELS if panel != 'false_overlap_short']


def substitute(rng, base):
    return rng.choice('ACGT'.replace(base, ''))


def random_bases(rng, length):
    return ''.join(rng.choices('ACGT', k=length))


# ---- References -----------------------------------------------------------------


def split_contigs(names, split):
    named = [n for n in names if n.startswith(f'{split}_')]
    if named:
        return named
    parity = 1 if split == 'dev' else 0
    autosomes = [(int(m[1]), n) for n in names if (m := re.fullmatch(r'(?:chr)?(\d+)', n))]
    return [n for number, n in sorted(autosomes) if number % 2 == parity]


def genomic(rng, length):
    """Random sequence with 42% GC, depleted CpGs, CpG islands and microsatellites."""
    bases = rng.choices('ACGT', (29, 21, 21, 29), k=length)
    for start in range(2000, length - 1000, 10000):
        bases[start:start + 600] = rng.choices('ACGT', (18, 32, 32, 18), k=600)
        unit = random_bases(rng, rng.randint(1, 6))
        bases[start + 5000:start + 5060] = (unit * 60)[:60]
    for i in range(length - 1):
        if bases[i] == 'C' and bases[i + 1] == 'G' and (i % 10000 < 2000 or i % 10000 > 2600) and rng.random() < 0.7:
            if rng.random() < 0.5:
                bases[i] = 'T'
            else:
                bases[i + 1] = 'A'
    return ''.join(bases)


def make_small_reference(out, seed=1):
    out.mkdir(parents=True, exist_ok=True)
    contigs, regions = {}, {}
    for split in REGIMES:
        rng = random.Random(f'small:{split}:{seed}')
        contigs[f'{split}_unique'] = genomic(rng, 150_000)
        found = regions[split] = {'paralogs': [], 'exact': [], 'direct': []}

        def place(name, copies):
            """Join copies with unique sequence into a contig, and return their starts."""
            parts, starts = [], []
            for copy in copies:
                parts.append(genomic(rng, rng.randint(150, 400)))
                starts.append(sum(map(len, parts)))
                parts.append(copy)
            contigs[name] = ''.join(parts) + genomic(rng, 300)
            return starts

        def place_pairs(name, pairs, others=()):
            # All first copies precede all second ones. Neighbouring copies would also
            # admit pairs with one mate in each, within the allowed mate distance.
            starts = place(name, [*(a for a, _ in pairs), *others, *(b for _, b in pairs)])
            return list(zip(starts, starts[len(pairs) + len(others):]))

        # Exact copies, and families whose members differ by about 1%.
        name, units = f'{split}_repeat', [genomic(rng, 800) for _ in range(30)]
        families = [genomic(rng, 500) for _ in range(8)]
        families = [''.join(substitute(rng, b) if rng.random() < 0.01 else b for b in unit)
                    for _ in range(10) for unit in families]
        for a, b in place_pairs(name, [(unit, unit) for unit in units], families):
            found['exact'].append([name, a, name, b, 800])

        # One CpG of the first copy is TpG (or CpA) in the second.
        name, pairs, changes = f'{split}_paralog', [], []
        for i in range(60):
            unit, strand = genomic(rng, 600), '+-'[i % 2]
            at = rng.randint(280, 320)
            unit = unit[:at] + 'CG' + unit[at + 2:]
            focus = at if strand == '+' else at + 1
            copy = unit[:focus] + ('T' if strand == '+' else 'A') + unit[focus + 1:]
            pairs.append((unit, copy))
            changes.append((focus, strand))
        for (a, b), change in zip(place_pairs(name, pairs), changes):
            found['paralogs'].append([name, a, name, b, 600, *change])

        # Direct repeats: the inner ends of a long fragment look like an overlap.
        name, parts = f'{split}_direct', [genomic(rng, 500)]
        for _ in range(60):
            unit = genomic(rng, rng.randint(20, 60))
            start, gap = sum(map(len, parts)), rng.randint(150, 400)
            parts += [unit, genomic(rng, gap), unit, genomic(rng, 500)]
            found['direct'].append([name, start, len(unit) + gap, len(unit)])
        contigs[name] = ''.join(parts)
    lines = []
    for name, sequence in contigs.items():
        lines.append(f'>{name}\n')
        lines.extend(sequence[i:i + 80] + '\n' for i in range(0, len(sequence), 80))
    (out / 'small.fa').write_text(''.join(lines))
    (out / 'small.regions.json').write_text(json.dumps(regions) + '\n')


MOTIFS = b'GATTACA|CTGAAGG|TGCCTAA|AACTGGC'
KEY = 32


def mine_regions(fasta, seed=1, limit=600):
    """Find real paralogs of a genome, without an aligner.

    The words after a few fixed motifs are collected over the whole genome. A word seen
    exactly twice pairs two loci, which are then compared base by base. A stretch whose only
    difference is CpG to TpG (or CpA) is a paralog pair; one without any is an exact repeat.
    Nothing is added to the reference, so its word frequencies stay real. Other copies
    of a locus may exist: a listed pair is a known rival, not proof that there is no third.
    """
    words = defaultdict(list)
    pattern = re.compile(MOTIFS)
    for name, length in fasta.contigs.items():
        sequence = fasta.fetch(name, 0, length).encode()
        for match in pattern.finditer(sequence):
            word = sequence[match.end():match.end() + KEY]
            if len(word) == KEY and b'N' not in word:
                words[word].append((name, match.start()))
    pairs = sorted(tuple(places) for places in words.values() if len(places) == 2)
    del words
    regions = {split: {'paralogs': [], 'exact': [], 'direct': []} for split in REGIMES}
    owner = {name: split for split in REGIMES for name in split_contigs(fasta.contigs, split)}
    rng, reach = random.Random(f'mine:{seed}'), 700
    rng.shuffle(pairs)
    taken = defaultdict(list)

    def free(contig, start, end):
        if any(start < e and s < end for s, e in taken[contig]):
            return False
        taken[contig].append((start, end))
        return True

    for one, two in pairs:
        for (a, x), (b, y) in ((one, two), (two, one)):
            found = regions.get(owner.get(a))
            if found is None or (len(found['paralogs']) >= limit and len(found['exact']) >= limit):
                continue
            if min(x, y) < reach or x + reach > fasta.contigs[a] or y + reach > fasta.contigs[b]:
                continue
            first, second = fasta.fetch(a, x - reach, x + reach), fasta.fetch(b, y - reach, y + reach)
            if 'N' in first or 'N' in second or sum(map(str.__ne__, first, second)) > 40:
                continue
            cuts = [-1, *(i for i, (p, q) in enumerate(zip(first, second)) if p != q), 2 * reach]
            for left, middle, right in zip(cuts, cuts[1:], cuts[2:]):
                change = first[middle:middle + 1] + second[middle:middle + 1]
                if change == 'CT' and first[middle + 1:middle + 2] == 'G':
                    strand = '+'
                elif change == 'GA' and first[middle - 1:middle] == 'C':
                    strand = '-'
                else:
                    continue
                start, size = left + 1, right - left - 1
                if (min(middle - left, right - middle) > 60 and size >= 240 and len(found['paralogs']) < limit
                        and free(a, x - reach + start, x - reach + right)):
                    found['paralogs'].append([a, x - reach + start, b, y - reach + start, size, middle - start, strand])
            for left, right in zip(cuts, cuts[1:]):
                if (right - left > 400 and len(found['exact']) < limit
                        and free(a, x - reach + left + 1, x - reach + right)):
                    found['exact'].append([a, x - reach + left + 1, b, y - reach + left + 1, right - left - 1])
    # Direct repeats within the length of a fragment.
    for split, found in regions.items():
        contigs = split_contigs(fasta.contigs, split)
        weights = [fasta.contigs[c] for c in contigs]
        for _ in range(200_000):
            if len(found['direct']) >= limit:
                break
            contig = rng.choices(contigs, weights)[0]
            start = rng.randrange(1000, fasta.contigs[contig] - 2000)
            window = fasta.fetch(contig, start, start + 700)
            seen = {}
            for i in range(0, 680):
                word = window[i:i + 20]
                j = seen.setdefault(word, i)
                if i - j >= 120:
                    size = 20
                    while i + size < 700 and window[i + size] == window[j + size] and size < 60:
                        size += 1
                    if 'N' not in word and len({word[k:k + 3] for k in range(18)}) > 10:
                        found['direct'].append([contig, start + j, i - j, size])
                    break
    for found in regions.values():
        for kind in found.values():
            kind.sort()
    return regions


# ---- Molecules ---------------------------------------------------------------------


class Source:
    """Bases of one genomic piece on its original strand, after donor variants."""

    def __init__(self, fasta, contig, start, end, reverse, variants=None):
        variants = variants or {}
        reference = fasta.fetch(contig, start - 2, end + 2)
        if set(reference) - set('ACGT') or len(reference) != end - start + 4:
            raise ValueError('ambiguous reference')
        self.contig, self.start, self.end, self.reverse = contig, start, end, reverse
        columns, cigar = [], []

        def add(op, length=1):
            if cigar and cigar[-1][1] == op:
                cigar[-1][0] += length
            else:
                cigar.append([length, op])

        for position in range(start - 2, end + 2):
            inside, base = start <= position < end, reference[position - start + 2]
            change = variants.get(position, base) if inside else base
            if change == '':
                add('D')
                continue
            columns.append((change[0], position, base))
            if inside:
                add('=' if change[0] == base else 'X')
            if len(change) > 1:
                columns.extend((b, None, None) for b in change[1:])
                add('I', len(change) - 1)
        self.cigar = ''.join(f'{n}{op}' for n, op in cigar)
        if reverse:
            pairs = str.maketrans('ACGT', 'TGCA')
            columns = [(b.translate(pairs), p, r and r.translate(pairs)) for b, p, r in reversed(columns)]
        # CpG state of the reference cytosines of this strand: donor context decides.
        known = {p: r for _, p, r in columns if p is not None}
        step = -1 if reverse else 1
        self.columns = []
        for i in range(2, len(columns) - 2):
            base, position, original = columns[i]
            reference_cpg = original == 'C' and known.get(position + step, reference_base(reference, position + step,
                                                                                         start, reverse)) == 'G'
            donor_cpg = base == 'C' and columns[i + 1][0] == 'G'
            self.columns.append((base, position, reference_cpg, donor_cpg))


def reference_base(reference, position, start, reverse):
    base = reference[position - start + 2]
    return base.translate(str.maketrans('ACGT', 'TGCA')) if reverse else base


class Molecule:
    """A converted fragment in R1 orientation, with its truth."""

    def __init__(self, rng, sources, inserts, mode, regime, focus=None, fill_in=0, primer=0, pattern=None):
        """`focus` fixes the state of one (contig, position); `pattern` fixes all the others."""

        def draw(position):
            # Matched molecules must agree at each position, whatever their ends.
            return rng.random() if pattern is None else random.Random(f'{pattern}:{position}').random()

        bases, states, spans = [], [], []
        for i, source in enumerate(sources):
            if i:
                bases.extend(inserts[i - 1])
                states.extend([None] * len(inserts[i - 1]))
            strand = '-' if source.reverse else '+'
            for base, position, reference_cpg, donor_cpg in source.columns:
                state = None
                if mode == 'dna':
                    pass
                elif base == 'C':
                    methylated = donor_cpg and draw(position) < regime['methylated']
                    if focus and (source.contig, position) == focus[:2]:
                        methylated = focus[2]
                    kept = methylated or draw(('conversion', position)) < UNCONVERTED
                    if reference_cpg:
                        state = (source.contig, position, strand, ('M' if kept else 'U') if donor_cpg else None)
                    base = 'C' if kept else 'T'
                elif reference_cpg:
                    state = (source.contig, position, strand, None)
                bases.append(base)
                states.append(state)
            spans.append((source, len(source.columns)))
        if fill_in and mode != 'dna':
            # End repair copies the 3' end with unmethylated cytosines.
            for i in range(max(0, len(bases) - fill_in), len(bases)):
                bases[i] = 'T' if bases[i] == 'C' else bases[i]
                if states[i] and states[i][3]:
                    states[i] = (*states[i][:3], 'U')
        # R1 reads the original strand, or its copy in PBAT and half of a non-directional library.
        flip = mode == 'pbat' or (mode == 'non-directional' and rng.random() < 0.5)
        fields = []
        for i, (source, _) in enumerate(spans):
            if i and inserts[i - 1]:
                fields.append(f'ins:{len(inserts[i - 1])}')
            chemistry = 'DNA' if mode == 'dna' else 'G2A' if source.reverse else 'C2T'
            strand = '-' if source.reverse != flip else '+'
            fields.append(f'{source.contig}:{source.start}-{source.end}:{strand}:{chemistry}:{source.cigar}')
        self.bases = ''.join(bases)
        if flip:
            self.bases, states, fields = revcomp(self.bases), states[::-1], fields[::-1]
        self.states, self.segments = states, ';'.join(fields)
        self.protocol = 'DNA' if mode == 'dna' else ('CT' if flip else '') + ('OB' if sources[0].reverse else 'OT')
        self.unprimed = self.bases
        if primer:
            ends = set(range(primer)) | set(range(len(self.bases) - primer, len(self.bases)))
            self.bases = ''.join(substitute(rng, b) if i in ends and rng.random() < PRIMER_MISMATCH else b
                                 for i, b in enumerate(self.bases))


def donor_variants(rng, regime, start, end):
    """Sparse SNPs and small indels, away from the ends of the piece."""
    variants = {}
    for position in range(start + 5, end - 5):
        x = rng.random()
        if x < regime['snp']:
            variants[position] = 'snp'
        elif x < regime['snp'] + regime['indel']:
            if rng.random() < 0.5:
                for deleted in range(position, min(position + rng.randint(1, 3), end - 5)):
                    variants[deleted] = ''
            else:
                variants[position] = 'ins:' + random_bases(rng, rng.randint(1, 3))
    return variants


def resolve_variants(rng, fasta, contig, start, end, variants):
    """Turn variant descriptions into donor bases. Two in three SNPs are transitions."""
    reference = fasta.fetch(contig, start, end)
    resolved = {}
    for position, change in variants.items():
        base = reference[position - start]
        if change == 'snp':
            transition = {'A': 'G', 'G': 'A', 'C': 'T', 'T': 'C'}.get(base, base)
            change = transition if rng.random() < 2 / 3 else substitute(rng, base)
        elif change.startswith('ins:'):
            change = base + change[4:]
        resolved[position] = change
    return resolved


class Panel:
    """Draw the molecules of one panel."""

    def __init__(self, fasta, regions, panel, split, seed):
        self.fasta, self.regions, self.name = fasta, regions[split], panel
        self.mode, self.read_length, self.paired = PANELS[panel]
        self.regime = REGIMES[split]
        self.rng = random.Random(f'{split}:{panel}:{seed}')
        self.contigs = [c for c in split_contigs(fasta.contigs, split) if fasta.contigs[c] > 5000]
        self.weights = [fasta.contigs[c] for c in self.contigs]
        self.primer_trim = self.regime['trim'] if panel == 'pbat' else 0

    def locus(self, length, variants=True):
        while True:
            contig = self.rng.choices(self.contigs, self.weights)[0]
            start = self.rng.randrange(50, self.fasta.contigs[contig] - length - 50)
            try:
                return self.source(contig, start, start + length, self.rng.random() < 0.5, variants)
            except ValueError:
                continue

    def source(self, contig, start, end, reverse, variants=True):
        if start < 50 or end + 50 > self.fasta.contigs[contig]:
            raise ValueError('too close to a contig end')
        if variants is True:
            variants = donor_variants(self.rng, self.regime, start, end)
        if variants:
            variants = resolve_variants(self.rng, self.fasta, contig, start, end, variants)
        return Source(self.fasta, contig, start, end, reverse, variants)

    def insert_length(self, low=60):
        return max(low, min(900, round(self.rng.gauss(*self.regime['insert']))))

    def molecule(self, sources, inserts=(), **settings):
        return Molecule(self.rng, sources, inserts, self.mode, self.regime, **settings)

    def molecules(self):
        """Yield (molecule, tag, extra truth) without end."""
        yield from getattr(self, {'wgbs_pe100': 'ordinary', 'wgbs_pe150': 'ordinary', 'non_directional': 'ordinary',
                                  'dna': 'ordinary'}.get(self.name, self.name))()

    def ordinary(self):
        rng = self.rng
        tag = {'non_directional': 'non_directional', 'dna': 'dna'}.get(self.name, 'ordinary')
        while True:
            length = self.insert_length()
            fill_in = min(rng.randint(0, 12), rng.randint(0, 12)) if tag == 'ordinary' else 0
            draw = rng.random()
            if draw < 0.05:
                # SNPs every 12-18 bases leave few exact words in the read.
                source = self.locus(length, False)
                variants, position = {}, source.start + rng.randint(8, 16)
                while position < source.end - 5:
                    variants[position] = 'snp'
                    position += rng.randint(12, 18)
                yield self.molecule([self.source(source.contig, source.start, source.end, source.reverse, variants)],
                                    fill_in=fill_in), tag, {'note': 'spaced_snps'}
            elif draw < 0.06:
                # Independent molecules with the same ends. No tool can tell them from PCR copies.
                source = self.locus(length)
                for _ in range(2):
                    yield self.molecule([source]), tag, {'note': 'same_ends'}
            else:
                yield self.molecule([self.locus(length)], fill_in=fill_in), tag, {}

    def short_readthrough(self):
        rng = self.rng
        while True:
            short_tail = rng.random() < 0.25
            length = self.read_length - rng.randint(1, 5) if short_tail else rng.randint(30, 94)
            damage = rng.choices(['clean', 'mismatch', 'n', 'indel'], (4, 3, 1, 2))[0]
            yield (self.molecule([self.locus(length)]), 'short_adapter',
                   {'damage': damage, 'note': f'{"short_tail" if short_tail else "read_through"},{damage}'})

    def single_end(self):
        while True:
            yield self.molecule([self.locus(self.rng.randint(40, 300))]), 'se', {}

    def paralog_mu(self):
        """Matched M and U molecules at the CpG that a paralog lacks, plus exact repeats."""
        rng, regions = self.rng, self.regions
        while True:
            a, x, b, y, size, offset, strand = rng.choice(regions['paralogs'])
            used, focus = set(), (a, x + offset)
            rival = {'rival_loci': f'{b}:{y}-{y + size}:+', 'focus_cpgs': f'{a}:{x + offset}:{strand}'}

            def interval():
                # Both twins and both mates must reach the CpG inside the matching stretch.
                while True:
                    length = rng.randint(110, min(size - 2, 230))
                    start = rng.randint(max(0, offset - length + 12), min(size - length - 1, offset - 12))
                    inner = min(offset - start, start + length - 1 - offset)
                    if inner < self.read_length - 2 and not {start, start + 1} & used:
                        used.update((start, start + 1))
                        return start, length

            for _ in range(4):
                start, length = interval()
                pattern = rng.random()
                order = [('paralog_M', 0), ('paralog_U', 1)]
                if rng.random() < 0.5:
                    order = [('paralog_U', 0), ('paralog_M', 1)]
                for tag, shift in order:
                    source = Source(self.fasta, a, x + start + shift, x + start + shift + length, strand == '-')
                    yield (self.molecule([source], focus=(*focus, tag == 'paralog_M'), pattern=pattern), tag, rival)
            for _ in range(2):
                start, length = interval()
                source = Source(self.fasta, b, y + start, y + start + length, strand == '-')
                yield self.molecule([source]), 'repeat', {
                    'rival_loci': f'{a}:{x}-{x + size}:+', 'note': 'paralog_without_cpg'}
            if regions['exact']:
                a, x, b, y, size = rng.choice(regions['exact'])
                length = min(self.insert_length(), size)
                start = rng.randint(0, size - length)
                source = Source(self.fasta, a, x + start, x + start + length, rng.random() < 0.5)
                yield self.molecule([source]), 'repeat', {'rival_loci': f'{b}:{y}-{y + size}:+', 'note': 'exact_repeat'}

    def chimera(self, low, high):
        """Two sources joined where they share a chosen number of bases."""
        rng = self.rng
        first = self.locus(rng.randint(low, high))
        shared = rng.randint(*self.regime['junction'])
        length = rng.randint(low, high)
        tail = ''.join(c[0] for c in first.columns[len(first.columns) - shared:])
        while True:
            second = self.locus(length, False)
            window_start, window_end = second.start - 3000, second.end + 3000
            window = self.fasta.fetch(second.contig, max(0, window_start), window_end)
            window_start = max(0, window_start)
            pattern = revcomp(tail) if second.reverse else tail
            at = window.find(pattern, max(0, second.start - window_start - 2500))
            if at < 0:
                continue
            # The second source begins just after the shared bases on its own strand.
            if second.reverse:
                end = window_start + at
                start = end - length
            else:
                start = window_start + at + shared
                end = start + length
            try:
                second = self.source(second.contig, start, end, second.reverse)
            except ValueError:
                continue
            draw = rng.random()
            if draw < 0.7:
                insert, note = '', 'direct_junction'
            elif draw < 0.85:
                insert, note = random_bases(rng, rng.randint(1, 15)), 'random_insert'
            else:
                unit = random_bases(rng, rng.randint(1, 4))
                insert, note = (unit * 20)[:rng.randint(8, 20)], 'periodic_insert'
            return [first, second], [insert], note

    def indels_and_splits(self):
        rng = self.rng
        while True:
            if rng.random() < 0.5:
                sources, inserts, note = self.chimera(45, 130)
                yield self.molecule(sources, inserts), 'chimera', {'note': note}
                continue
            length = self.insert_length(90)
            source = self.locus(length, False)
            size = max(1, min(40, round(40 ** (rng.random() ** self.regime['indel_skew']))))
            # Keep the event inside a read, with bases on both sides.
            position = source.start + rng.randint(15, min(80, length - size - 16))
            if source.reverse:
                position = source.end - (position - source.start) - size
            insertion = rng.random() < 0.5
            variants = ({position: 'ins:' + random_bases(rng, size)} if insertion
                        else {p: '' for p in range(position, position + size)})
            source = self.source(source.contig, source.start, source.end, source.reverse, variants)
            yield self.molecule([source]), 'indel', {'note': f'{"insertion" if insertion else "deletion"}_{size}'}

    def false_controls(self):
        rng, n, used = self.rng, self.read_length, set()
        while True:
            if rng.random() < 0.5 and self.regions['direct']:
                contig, start, distance, size = rng.choice(self.regions['direct'])
                # One read ends in the first copy and the other starts in the second. They share at
                # least 18 bases of it. Distinct ends keep distinct molecules apart.
                early = rng.randint(0, size - 18)
                late = rng.randint(0, size - 18 - early)
                first = start + size - early - n
                length = distance + late + n - (size - early) + n
                place = contig, first, length, rng.random() < 0.5
                if first < 50 or length < 2 * n or place in used:
                    continue
                used.add(place)
                try:
                    source = self.source(contig, first, first + length, place[3])
                except ValueError:
                    continue
                yield self.molecule([source]), 'false_overlap', {'note': f'homologous_{size - early - late}'}
            else:
                length = self.insert_length(120)
                source = self.locus(length, False)
                at = rng.randint(20, min(70, length - 40))
                position = source.end - at - 20 if source.reverse else source.start + at
                changed = rng.sample(range(position, position + 20), rng.randint(*self.regime['cluster']))
                variants = {p: 'snp' for p in changed}
                if rng.random() < 0.4:
                    variants[max(changed) + 1] = ''
                source = self.source(source.contig, source.start, source.end, source.reverse, variants)
                yield self.molecule([source]), 'false_split', {'note': f'clustered_{len(variants)}'}

    def false_overlap_short(self):
        """A long fragment with matching outer ends looks shorter than either read."""
        n = self.read_length
        repeats = []
        for contig, first, distance, size in self.regions['direct']:
            # Use the same slice of each copy for the two outer ends. There
            # must be no real overlap and at least six bases of apparent tail.
            first_offset = max(0, 50 - first)
            size = min(size, self.fasta.contigs[contig] - 50 - first - distance)
            low = max(12, 2 * n - distance)
            high = min(size - first_offset, n - 6)
            if low > high:
                continue
            # Source also needs two definite flanking bases for CpG context.
            # Repeated words can be clean even when the fragment between them crosses Ns.
            region = self.fasta.fetch(contig, first + first_offset - 2, first + distance + size + 2)
            if set(region) <= set('ACGT'):
                repeats.append((contig, first, distance, size, first_offset, low, high))
        if not repeats:
            raise ValueError('false_overlap_short needs unambiguous direct repeats spanning at least two read lengths')
        while True:
            contig, first, distance, size, first_offset, low, high = self.rng.choice(repeats)
            overlap = self.rng.randint(low, high)
            start = first + self.rng.randint(first_offset, size - overlap)
            source = self.source(contig, start, start + distance + overlap, self.rng.random() < 0.5, False)
            yield self.molecule([source]), 'false_overlap_short', {'note': f'outer_homology_{overlap}'}

    def pbat(self):
        rng = self.rng
        while True:
            primer = rng.randint(6, 9) if self.primer_trim >= 9 else 6
            if rng.random() < 0.25:
                sources, inserts, note = self.chimera(55, 150)
                yield self.molecule(sources, inserts, primer=primer), 'chimera', {'note': note}
            else:
                yield self.molecule([self.locus(rng.randint(110, 300))], primer=primer), 'ordinary', {}


# ---- Sequencing -----------------------------------------------------------------------


def altered_adapter(rng, adapter, kind):
    """Damage the adapter within its first 20 bases, where it is recognised."""
    bases = list(adapter)
    if kind == 'mismatch':
        for i in rng.sample(range(1, 20), rng.randint(1, 3)):
            bases[i] = substitute(rng, bases[i])
    elif kind == 'n':
        bases[rng.randint(0, 11)] = 'N'
    elif kind == 'indel':
        i = rng.randint(2, 12)
        bases[i:i + 1] = [] if rng.random() < 0.5 else [bases[i], rng.choice('ACGT')]
    return ''.join(bases)


def sequence(rng, template, length, regime):
    first, loss, power, spread = regime['quality']
    bases, qualities = [], []
    for i, base in enumerate(template[:length]):
        q = max(2, min(40, round(rng.gauss(first - loss * (i / length) ** power, spread))))
        if base != 'N' and rng.random() < 10 ** (-q / 10):
            base = substitute(rng, base)
        elif rng.random() < 0.0002:
            base, q = 'N', 2
        bases.append(base)
        qualities.append(chr(q + 33))
    return ''.join(bases), ''.join(qualities)


def generate(fasta, regions, panel, split, seed, pairs, adapter=DEFAULT_ADAPTER):
    """Return the FASTQ texts and the truth rows of one panel."""
    kit = ADAPTERS[adapter]
    draw = Panel(fasta, regions, panel, split, seed)
    rng, n, trim = draw.rng, draw.read_length, draw.primer_trim
    reads = []
    molecules = draw.molecules()
    number = 0
    while len(reads) < pairs:
        molecule, tag, extra = next(molecules)
        copies = 1
        if panel in ('wgbs_pe100', 'wgbs_pe150', 'pbat') and extra.get('note') != 'same_ends':
            copies += rng.randint(1, 3) if rng.random() < draw.regime['pcr'] else 0
        adapters = [altered_adapter(rng, a, extra['damage']) for a in kit] if 'damage' in extra else kit
        reads.extend((number, copy, molecule, adapters, tag, extra) for copy in range(copies))
        number += 1
    reads = reads[:pairs]
    rng.shuffle(reads)

    fastqs, truth = [[] for _ in range(1 + draw.paired)], ['\t'.join(TRUTH_COLUMNS) + '\n']
    for i, (number, copy, molecule, adapters, tag, extra) in enumerate(reads):
        name, size = f'{panel}_{i:06d}', len(molecule.bases)
        for fastq, template, tail in zip(fastqs, (molecule.bases, revcomp(molecule.bases)), adapters):
            bases, qualities = sequence(rng, template + tail + 'G' * n, n, draw.regime)
            fastq.append(f'@{name}\n{bases}\n+\n{qualities}\n')
        covered = [state for q, state in enumerate(molecule.states)
                   if state and trim <= q < size - trim and (q < n or (draw.paired and q >= size - n))]
        segments = parse_segments(molecule.segments)
        widths = equivalent_shifts(fasta.fetch, molecule.unprimed, segments)[1]
        called = [f'{c}:{p}:{s}:{state}' for c, p, s, state in covered if state]
        absent = [f'{c}:{p}:{s}' for c, p, s, state in covered if not state]
        start = str(size) if size < n else '.'
        row = {
            'read_name': name, 'original_molecule_id': f'{panel}_m{number:06d}', 'panel': panel, 'mode': draw.mode,
            'strand_protocol': molecule.protocol, 'primer_trim': trim, 'adapter_start_r1': start,
            'adapter_start_r2': start if draw.paired else '.', 'true_fragment_len': size,
            'segments': molecule.segments, 'breakpoint_microhomology_bp': ','.join(map(str, widths)) or '.',
            'cpg_truth': ','.join(called) or '.', 'variant_cpgs': ','.join(absent) or '.',
            'rival_loci': extra.get('rival_loci', '.'), 'focus_cpgs': extra.get('focus_cpgs', '.'),
            'control_tag': 'pcr_copy' if copy else tag, 'note': extra.get('note', '.'),
        }
        truth.append('\t'.join(str(row[c]) for c in TRUTH_COLUMNS) + '\n')
    return [''.join(f) for f in fastqs], ''.join(truth)


def write_panel(fasta, regions, panel, split, seed, pairs, out, adapter=DEFAULT_ADAPTER):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    fastqs, truth = generate(fasta, regions, panel, split, seed, pairs, adapter)
    for mate, text in enumerate(fastqs, 1):
        write_gzip(out / f'R{mate}.fastq.gz', text)
    write_gzip(out / 'truth.tsv.gz', truth)


def add_adapter_argument(parser):
    parser.add_argument('--adapter', choices=ADAPTERS, default=DEFAULT_ADAPTER,
                        help='library preparation kit for all molecules in each sample (default: %(default)s)')


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('paths', nargs='+', type=Path)
    parser.add_argument('--make-small-ref', action='store_true')
    parser.add_argument('--mine-regions', action='store_true')
    parser.add_argument('--panels', nargs='+', choices=PANELS, default=DEFAULT_PANELS)
    parser.add_argument('--split', choices=REGIMES, default='dev')
    add_adapter_argument(parser)
    parser.add_argument('--pairs', type=int, default=2000)
    parser.add_argument('--seed', type=int, default=1)
    args = parser.parse_args()
    if args.make_small_ref:
        [out] = args.paths
        make_small_reference(out, args.seed)
    elif args.mine_regions:
        reference, out = args.paths
        out.write_text(json.dumps(mine_regions(Fasta(reference), args.seed)) + '\n')
    else:
        reference, regions, out = args.paths
        fasta, regions = Fasta(reference), json.loads(regions.read_text())
        for panel in args.panels:
            write_panel(fasta, regions, panel, args.split, args.seed, args.pairs, out / panel, args.adapter)


if __name__ == '__main__':
    main()
