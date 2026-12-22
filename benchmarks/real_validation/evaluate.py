#!/usr/bin/env python3
"""Evaluate mappers on real libraries: sites, clipped and split recovery, poly-G tails and gains.

Every report is JSON. None of them treats agreement between tools as the truth for a read.
"""

import argparse
import gzip
import json
import math
import re
import subprocess
import sys
from array import array
from bisect import bisect_right
from collections import Counter, defaultdict, namedtuple

CIGAR = re.compile(r'(\d+)([MIDNSHP=X])')
MATE_SUFFIX = re.compile(r'(?:[ _][12]:[YN]:.*|[ _]?/[12]|_[12]/[12])$')

Alignment = namedtuple('Alignment', 'name mate flag contig position mapq cigar tags')


def open_text(path):
    return gzip.open(path, 'rt') if str(path).endswith('.gz') else open(path)


def ratio(numerator, denominator):
    return numerator / denominator if denominator else None


# Reads


def read_name(name):
    """The name shared by both mates. Bismark joins the FASTQ comment to it, such as x_1:N:0:ACGT or x_1/1."""
    return MATE_SUFFIX.sub('', name)


def sam_lines(path):
    if not str(path).endswith('.bam'):
        with open_text(path) as lines:
            yield from lines
        return
    with subprocess.Popen(['samtools', 'view', path], stdout=subprocess.PIPE, text=True) as process:
        yield from process.stdout
    if process.returncode:
        raise RuntimeError(f'samtools view failed on {path}')


def primary_alignments(source):
    """Primary records, mapped or not.

    `1=path` and `2=path` give the mate of a single-end file. `swap=path` exchanges the mates of a paired file:
    Bismark flags R1 of a PBAT pair as the second mate, and BISCUIT reads PBAT mates in reverse order.
    """
    prefix, _, path = source.partition('=') if source.startswith(('1=', '2=', 'swap=')) else ('', '', source)
    first, second = {'1': (1, 1), '2': (2, 2), 'swap': (2, 1)}.get(prefix, (1, 2))
    for line in sam_lines(path):
        if line.startswith('@'):
            continue
        f = line.rstrip('\n').split('\t')
        flag = int(f[1])
        if flag & 0x900:
            continue
        tags = {tag[:2]: tag[5:] for tag in f[11:]}
        yield Alignment(read_name(f[0]), second if flag & 0x80 else first, flag, f[2], int(f[3]) - 1, int(f[4]),
                        [(int(n), op) for n, op in CIGAR.findall(f[5])], tags)


def alignment_class(record, min_clip=1):
    """Split when SA links another piece of the read; soft-clipped when bases are only left out."""
    if record.flag & 4:
        return 'unmapped'
    if 'SA' in record.tags:
        return 'split'
    clipped = sum(n for n, op in record.cigar if op in 'SH')
    return 'soft_clipped' if clipped >= min_clip else 'full_length'


def evidence_class(record):
    """Reading of ZT and MAPQ. A limited search without a known competitor cannot exceed MAPQ 20, nor can an
    unresolved competitor exceed 19. The BAM has no flag for a limited search, so that class is a proxy: it also
    holds low score margins, and a limited search with a wide margin counts as clear."""
    if record.flag & 4:
        return 'unmapped'
    if record.tags.get('ZT') == '1' or record.mapq == 0:
        return 'ambiguous'
    return 'clear' if record.mapq > 20 else 'search_limited_proxy'


def load_classes(sources, classify):
    """(name, mate) -> class. In a later file, only a mapped read replaces an unmapped one."""
    classes = {}
    for source in sources:
        for record in primary_alignments(source):
            key, value = (record.name, record.mate), classify(record)
            if classes.get(key, 'unmapped') == 'unmapped':
                classes[key] = value
    return classes


def transitions(test, baseline):
    return Counter((baseline.get(key, 'unmapped'), test.get(key, 'unmapped')) for key in test.keys() | baseline.keys())


def recovery_report(test, baseline=(), min_clip=1):
    """Reads recovered by soft clipping, by a split, or by a full-length alignment, each counted separately."""
    bases = defaultdict(Counter)

    def classify(record):
        name = alignment_class(record, min_clip)
        for n, op in record.cigar:
            if op in 'M=X':
                bases[name]['aligned'] += n
            elif op in 'SH':
                bases[name]['clipped'] += n
        return name

    classes = load_classes(test, classify)
    report = {'reads': dict(Counter(classes.values())), 'bases': {name: dict(c) for name, c in bases.items()}}
    if baseline:
        moves = transitions(classes, load_classes(baseline, lambda r: alignment_class(r, min_clip)))
        report |= gains_and_losses(moves)
        report['both_mapped'] = {f'{a}->{b}': n for (a, b), n in sorted(moves.items()) if 'unmapped' not in (a, b)}
    return report


def gains_and_losses(moves):
    return {
        'gained': {b: n for (a, b), n in sorted(moves.items()) if a == 'unmapped' != b},
        'lost': {a: n for (a, b), n in sorted(moves.items()) if b == 'unmapped' != a},
    }


def gains_report(citlali, baseline):
    """Reads CITLALI places and the baseline does not, by the strength of CITLALI's own evidence."""
    pairs = load_classes(citlali, lambda r: (evidence_class(r), alignment_class(r)) if not r.flag & 4 else 'unmapped')
    evidence = {key: value if value == 'unmapped' else value[0] for key, value in pairs.items()}
    mapped = load_classes(baseline, lambda r: 'unmapped' if r.flag & 4 else 'mapped')
    gained = Counter('/'.join(value) for key, value in pairs.items()
                     if value != 'unmapped' and mapped.get(key, 'unmapped') == 'unmapped')
    moves = transitions(evidence, mapped)
    return {
        'reads': dict(Counter(evidence.values())),
        'gained': {name: moves['unmapped', name] for name in ('clear', 'ambiguous', 'search_limited_proxy')},
        'gained_by_alignment': dict(sorted(gained.items())),
        'lost': moves['mapped', 'unmapped'],
    }


# Poly-G


def fastq(path):
    with open_text(path) as lines:
        for header in lines:
            bases = next(lines).rstrip('\n').upper()
            next(lines)
            yield read_name(header[1:].split()[0]), bases, next(lines).rstrip('\n')


def tail_length(bases, base, min_run=10):
    """Longest 3' tail that ends inward on `base` and is at least 90% `base`; 0 below `min_run`."""
    if bases[-min_run:].count(base) * 10 < min_run * 9:
        return 0
    best = matches = 0
    for length, observed in enumerate(reversed(bases), 1):
        if observed == base:
            matches += 1
            if matches * 10 >= length * 9:
                best = length
        elif (length - matches) * 10 > len(bases):
            break
    return best if best >= min_run else 0


def polyg_report(paths, sam=(), min_run=10, min_length=20):
    """Tails per mate. The other three bases give the background expected from real sequence."""
    mapped = {key for key, value in load_classes(sam, alignment_class).items() if value != 'unmapped'} if sam else None
    report = {}
    for mate, path in enumerate(paths, 1):
        tails, count, placed = Counter(), Counter(), Counter()
        lengths = Counter()
        for name, bases, qualities in fastq(path):
            count['reads'] += 1
            count['bases'] += len(bases)
            for base in 'ACT':
                tails[base] += tail_length(bases, base, min_run) > 0
            length = tail_length(bases, 'G', min_run)
            group = 'with_tail' if length else 'without_tail'
            count[group] += 1
            placed[group] += mapped is not None and (name, mate) in mapped
            if length:
                lengths[length // 10 * 10] += 1
                count['tail_bases'] += length
                count['tail_quality'] += sum(map(ord, qualities[-length:])) - 33 * length
                count['too_short'] += len(bases) - length < min_length
        report[f'R{mate}'] = {
            'reads': count['reads'],
            'polyg_reads': count['with_tail'],
            'polyg_fraction': ratio(count['with_tail'], count['reads']),
            'polyg_base_fraction': ratio(count['tail_bases'], count['bases']),
            'polyg_mean_quality': ratio(count['tail_quality'], count['tail_bases']),
            'reads_below_min_length_without_tail': count['too_short'],
            'polyg_length_bins': dict(sorted(lengths.items())),
            'other_base_tail_reads': dict(tails),
        }
        if mapped is not None:
            report[f'R{mate}']['mapped_fraction'] = {
                group: ratio(placed[group], count[group]) for group in ('with_tail', 'without_tail')}
    return report


# CpG sites. Positions are the 0-based forward coordinate of the C; both strands are summed.


def site_rows(path, kind):
    with open_text(path) as lines:
        for line in lines:
            if line.startswith(('track', '#', 'browser')) or not line.strip():
                continue
            f = line.split()
            start, end = int(f[1]), int(f[2])
            if kind == 'bedmethyl':
                # modkit: m rows count 5mC in column 12 and 5hmC in column 14. Bisulfite and EM-seq read both as C.
                if f[3] == 'm':
                    yield f[0], start - (f[5] == '-'), int(f[11]) + int(f[13]), int(f[12])
                continue
            if kind == 'cov':
                start -= 1
            if end - start != 2:
                raise ValueError(f'{path}: not strand-merged at {f[0]}:{f[1]}-{f[2]}')
            if kind == 'biscuit':
                depth = int(f[4])
                methylated = round(float(f[3]) * depth) if depth else 0
                yield f[0], start, methylated, depth - methylated
            else:
                yield f[0], start, int(f[4]), int(f[5])


def collect_sites(rows, contigs=None):
    """contig -> {position: (methylated, unmethylated)} in compact, sorted arrays; repeated positions are summed."""
    raw = defaultdict(lambda: tuple(array('I') for _ in range(3)))
    for contig, *values in rows:
        if contigs is None or contig in contigs:
            for column, value in zip(raw[contig], values):
                column.append(value)
    return dict(raw)


def load_sites(paths, kind, contigs=None):
    return collect_sites((row for path in paths for row in site_rows(path, kind)), contigs)


EPIC_SCALE = 10_000


def load_epic(matrix, manifest, samples, contigs=None):
    """Mean array beta over `samples`, stored as counts out of EPIC_SCALE. An array has no sequencing depth."""
    place = {}
    with open_text(manifest) as lines:
        column = {name: i for i, name in enumerate(next(lines).rstrip('\n').split('\t'))}
        for line in lines:
            f = line.rstrip('\n').split('\t')
            contig, start, end = (f[column[name]] for name in ('CpG_chrm', 'CpG_beg', 'CpG_end'))
            masked = 'MASK_general' in column and f[column['MASK_general']] == 'TRUE'
            if start.isdigit() and int(end) - int(start) == 2 and not masked:
                place[f[column['probeID']]] = contig, int(start)

    def rows():
        with open_text(matrix) as lines:
            header = next(lines).rstrip('\n').split('\t')
            columns = [header.index(sample) for sample in samples]
            for line in lines:
                f = line.rstrip('\n').split('\t')
                betas = [float(f[i]) for i in columns if f[i] not in ('NA', 'NaN', '')]
                if f[0] in place and betas:
                    methylated = round(sum(betas) / len(betas) * EPIC_SCALE)
                    yield *place[f[0]], methylated, EPIC_SCALE - methylated

    return collect_sites(rows(), contigs)


def covered(sites, contig, min_depth):
    total = {}
    for position, methylated, unmethylated in zip(*sites.get(contig, ((), (), ()))):
        m, u = total.get(position, (0, 0))
        total[position] = m + methylated, u + unmethylated
    return {position: counts for position, counts in total.items() if sum(counts) >= max(min_depth, 1)}


def load_variants(path, contigs=None):
    """contig -> {0-based position: kind} for the alleles that the genotype carries."""
    variants = defaultdict(dict)
    with open_text(path) as lines:
        for line in lines:
            if line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            if contigs is not None and f[0] not in contigs:
                continue
            position, ref, alts = int(f[1]) - 1, f[3].upper(), f[4].upper().split(',')
            if len(f) > 9:
                genotype = re.split(r'[/|]', f[9].split(':')[0])
                alts = [alts[int(i) - 1] for i in set(genotype) - {'0', '.'}]
            if not alts:
                continue
            if len(ref) == 1 and all(len(alt) == 1 for alt in alts):
                kind = {('C', 'T'): 'C/T', ('G', 'A'): 'G/A'}.get((ref, *alts), 'other_snp')
                variants[f[0]][position] = kind
            else:
                for i in range(position, position + len(ref)):
                    variants[f[0]].setdefault(i, 'indel')
    return variants


def load_regions(path):
    regions = defaultdict(list)
    with open_text(path) as lines:
        for line in lines:
            f = line.split()
            regions[f[0]].append((int(f[1]), int(f[2])))
    return {contig: sorted(spans) for contig, spans in regions.items()}


def stratum(contig, position, variants, regions):
    """Stratification only: a benchmark variant says nothing about where a read came from."""
    spans = regions.get(contig, ())
    i = bisect_right(spans, (position, math.inf)) - 1
    if i < 0 or position + 2 > spans[i][1]:
        return 'not_assessed'
    kinds = {variants.get(contig, {}).get(i) for i in (position, position + 1)}
    return next((kind for kind in ('C/T', 'G/A', 'other_snp', 'indel') if kind in kinds), 'non_snp')


class Difference:
    """Differences in methylation level over a set of sites."""

    def __init__(self, tolerance):
        self.tolerance, self.n, self.sum, self.absolute, self.square, self.discordant = tolerance, 0, 0.0, 0.0, 0.0, 0

    def add(self, a, b):
        d = level(a) - level(b)
        self.n += 1
        self.sum += d
        self.absolute += abs(d)
        self.square += d * d
        self.discordant += abs(d) > self.tolerance

    def report(self):
        return {'sites': self.n, 'mean_difference': ratio(self.sum, self.n),
                'mean_absolute_difference': ratio(self.absolute, self.n),
                'rms_difference': math.sqrt(self.square / self.n) if self.n else None,
                'discordant_sites': self.discordant}


def level(counts):
    return counts[0] / sum(counts)


def support(counts, truth, tolerance):
    if truth is None:
        return 'no_truth'
    return 'supported' if abs(level(counts) - level(truth)) <= tolerance else 'unsupported'


def site_report(calls, truth, comparator=None, variants=None, regions=None, fragments=None,
                min_depth=5, truth_min_depth=10, tolerance=0.2):
    """Compare calls, and optionally a second tool on the same input, with an orthogonal assay."""
    comparator_given, comparator = comparator is not None, comparator or {}
    differences = defaultdict(lambda: defaultdict(lambda: Difference(tolerance)))
    counts = defaultdict(Counter)
    for contig in sorted(calls.keys() | truth.keys() | comparator.keys()):
        all_ours = covered(calls, contig, 1)
        ours = {p: c for p, c in all_ours.items() if sum(c) >= min_depth}
        theirs, reference = covered(comparator, contig, min_depth), covered(truth, contig, truth_min_depth)
        for position in all_ours.keys() | theirs.keys() | reference.keys():
            a, b, t = ours.get(position), theirs.get(position), reference.get(position)
            strata = ['all']
            if variants is not None:
                strata.append(stratum(contig, position, variants, regions))
            for name in strata:
                count, difference = counts[name], differences[name]
                count['depth'] += sum(all_ours.get(position, ()))
                count['covered_sites'] += position in all_ours
                count['usable_sites'] += a is not None
                count['truth_sites_missing'] += t is not None and a is None
                if a and t:
                    difference['calls_vs_truth'].add(a, t)
                if not comparator_given:
                    continue
                if a and b:
                    difference['calls_vs_comparator'].add(a, b)
                    if t:
                        difference['shared_calls_vs_truth'].add(a, t)
                        difference['shared_comparator_vs_truth'].add(b, t)
                elif a:
                    count['additional', support(a, t, tolerance)] += 1
                elif b:
                    count['missing', support(b, t, tolerance)] += 1

    def summary(name):
        count = counts[name]
        result = {key: count[key] for key in ('covered_sites', 'usable_sites', 'depth', 'truth_sites_missing')}
        if fragments:
            result['depth_per_million_fragments'] = count['depth'] * 1e6 / fragments
            result['usable_sites_per_million_fragments'] = count['usable_sites'] * 1e6 / fragments
        result |= {key: value.report() for key, value in differences[name].items()}
        if comparator_given:
            for side in ('additional', 'missing'):
                result[side] = {key: count[side, key] for key in ('supported', 'unsupported', 'no_truth')}
        return result

    report = {'min_depth': min_depth, 'truth_min_depth': truth_min_depth, 'tolerance': tolerance, 'all': summary('all')}
    if variants is not None:
        report['strata_use'] = 'stratification only; not per-read origin truth'
        report['strata'] = {name: summary(name) for name in sorted(counts) if name != 'all'}
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)

    sites = commands.add_parser('sites', help='CpG sites against ONT or EPIC array levels')
    kinds = ('cov', 'bedgraph', 'biscuit', 'bedmethyl')
    sites.add_argument('--calls', nargs='+', required=True)
    sites.add_argument('--calls-format', choices=kinds, default='cov')
    sites.add_argument('--truth', nargs='+', required=True, help='files are summed; for epic, one beta matrix')
    sites.add_argument('--truth-format', choices=(*kinds, 'epic'), default='bedmethyl')
    sites.add_argument('--epic-manifest')
    sites.add_argument('--epic-samples', nargs='+')
    sites.add_argument('--comparator', nargs='+')
    sites.add_argument('--comparator-format', choices=kinds, default='cov')
    sites.add_argument('--vcf')
    sites.add_argument('--confident-bed')
    sites.add_argument('--contigs', nargs='+', help='limit memory by evaluating some contigs')
    sites.add_argument('--fragments', type=int, help='input fragments, before trimming')
    sites.add_argument('--min-depth', type=int, default=5)
    sites.add_argument('--truth-min-depth', type=int, default=10)
    sites.add_argument('--tolerance', type=float, default=0.2)

    recovery = commands.add_parser('recovery', help='soft-clipped and split placements, from CIGAR and SA')
    recovery.add_argument('--test', nargs='+', required=True, help='SAM or BAM; 2=FILE for single-end R2, swap=FILE for swapped mates')
    recovery.add_argument('--baseline', nargs='+', default=[])
    recovery.add_argument('--min-clip', type=int, default=1)

    gains = commands.add_parser('gains', help='clear, ambiguous and search-limited gains of CITLALI')
    gains.add_argument('--citlali', nargs='+', required=True)
    gains.add_argument('--baseline', nargs='+', required=True)

    polyg = commands.add_parser('polyg', help="3' poly-G tails in FASTQ")
    polyg.add_argument('fastq', nargs='+', help='R1, then R2')
    polyg.add_argument('--sam', nargs='+', default=[], help='alignments of the same untrimmed names')
    polyg.add_argument('--min-run', type=int, default=10)
    polyg.add_argument('--min-length', type=int, default=20)
    args = parser.parse_args()

    if args.command == 'sites':
        if bool(args.vcf) != bool(args.confident_bed):
            parser.error('--vcf and --confident-bed go together')
        if args.truth_format == 'epic':
            if not (args.epic_manifest and args.epic_samples and len(args.truth) == 1):
                parser.error('epic needs one --truth matrix, --epic-manifest and --epic-samples')
            truth = load_epic(args.truth[0], args.epic_manifest, args.epic_samples, args.contigs)
        else:
            truth = load_sites(args.truth, args.truth_format, args.contigs)
        result = site_report(
            load_sites(args.calls, args.calls_format, args.contigs), truth,
            load_sites(args.comparator, args.comparator_format, args.contigs) if args.comparator else None,
            load_variants(args.vcf, args.contigs) if args.vcf else None,
            load_regions(args.confident_bed) if args.vcf else None,
            args.fragments, args.min_depth, args.truth_min_depth, args.tolerance)
    elif args.command == 'recovery':
        result = recovery_report(args.test, args.baseline, args.min_clip)
    elif args.command == 'gains':
        result = gains_report(args.citlali, args.baseline)
    else:
        if len(args.fastq) > 2:
            parser.error('give R1, or R1 and R2')
        result = polyg_report(args.fastq, args.sam, args.min_run, args.min_length)
    json.dump(result, sys.stdout, indent=2)
    print()


if __name__ == '__main__':
    main()
