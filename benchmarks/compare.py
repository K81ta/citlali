#!/usr/bin/env python3
"""Run CITLALI, Bismark and BISCUIT on simulated reads and score them against the truth."""

import argparse
import gzip
import os
import shlex
import subprocess
from collections import Counter
from pathlib import Path

from simulate import CONDITIONS, load_fasta, open_text, revcomp, write_panel

TOOLS = ('citlali', 'bismark', 'biscuit')


class Runner:
    """Run shell command lines and keep them, with their messages, in one log."""

    def __init__(self, log):
        self.log = log

    def __call__(self, command):
        with open(self.log, 'a') as log:
            print(f'$ {command}', file=log, flush=True)
            subprocess.run(['bash', '-o', 'pipefail', '-ec', command], stdout=log, stderr=log, check=True)


def q(*paths):
    return ' '.join(shlex.quote(str(path)) for path in paths)


def prepare(sh, citlali, reference, index, threads, tools):
    (index / 'fasta').mkdir(parents=True)
    fasta = index / 'fasta/reference.fa'
    with open_text(reference) as source, open(fasta, 'w') as target:
        target.writelines(source)
    if 'citlali' in tools:
        sh(f'{q(citlali)} prepare {q(fasta)} -i meth -t {threads} -o {q(index / "citlali")}')
    if 'bismark' in tools:
        sh(f'bismark prepare {q(index / "fasta")}')
    if 'biscuit' in tools:
        sh(f'samtools faidx {q(fasta)} && biscuit index {q(fasta)}')


def run_citlali(sh, citlali, index, panel, out, direction, clip, threads):
    sh(f'{q(citlali)} run meth -r {q(index / "citlali")} -1 {q(panel / "R1.fastq.gz")} -2 {q(panel / "R2.fastq.gz")} '
       f'-d {direction} --trim {clip} -t {threads} -o {q(out / "run")}')
    return [out / 'run/alignments.bam'], out / 'run/methylation.cov.gz'


def run_bismark(sh, _, index, reads, out, direction, clip, threads):
    genome = q(index / 'fasta')

    def arm(name, options, files, paired):
        folder = out / name
        folder.mkdir()
        sh(f'bismark --genome {genome} -p {threads} --basename {name} -o {q(folder)} --temp_dir {q(folder)} '
           f'{options} {files}')
        bam = folder / (f'{name}_pe.bam' if paired else f'{name}.bam')
        sh(f'cd {q(folder)} && bismark dedup {"-p" if paired else "-s"} --bam --outfile dedup {q(bam)}')
        sh(f'cd {q(folder)} && bismark extract {"-p" if paired else "-s"} --gzip dedup.deduplicated.bam')
        return bam

    pbat = direction == 'pbat'
    bams = [arm('pair', '--pbat --unmapped' if pbat else '', f'-1 {q(reads[0])} -2 {q(reads[1])}', True)]
    if pbat:
        # Bismark's documented strategy for PBAT: map the mates of unplaced pairs separately.
        for mate, options in ((1, '--pbat'), (2, '')):
            left = q(out / f'pair/pair_unmapped_reads_{mate}.fq.gz')
            bams.append(arm(f'single{mate}', options, left, False))
    calls = q(*sorted(out.glob('*/CpG_*.txt.gz')))
    sh(f'cd {q(out)} && bismark bedgraph -o merged.bedGraph.gz --dir {q(out)} {calls}')
    return bams, out / 'merged.bismark.cov.gz'


def run_biscuit(sh, _, index, reads, out, direction, clip, threads):
    fasta, bam = q(index / 'fasta/reference.fa'), out / 'marked.bam'
    filters = '-5 0 -3 0'  # the simulated ends carry no bias
    if direction == 'pbat':
        reads = reads[::-1]
        filters += ' -p'  # keep improper pairs, which chimeric fragments produce
    sh(f'biscuit align -@ {threads} -Y -b 1 {fasta} {q(*reads)} | dupsifter -O {q(out / "dupsifter.stat")} {fasta} - '
       f'| samtools sort -@ {threads} --write-index -o {q(bam)}##idx##{q(bam)}.bai -')
    sh(f'biscuit pileup -@ {threads} {filters} -o {q(out / "calls.vcf")} {fasta} {q(bam)}')
    sh(f'biscuit vcf2bed -t cg -c {q(out / "calls.vcf")} > {q(out / "calls.bed")}')
    return [bam], out / 'calls.bed'


RUN = {'citlali': run_citlali, 'bismark': run_bismark, 'biscuit': run_biscuit}


def load_truth(panel):
    """Expected coordinates for every read base, and M/U molecule counts per cytosine."""
    expected, calls = {}, Counter()
    with gzip.open(panel / 'truth.tsv.gz', 'rt') as rows:
        next(rows)
        for row in rows:
            name, original, clip, segments, cpgs = row.rstrip('\n').split('\t')
            template = []
            for segment in segments.split(','):
                contig, interval, strand = segment.rsplit(':', 2)
                start, end = map(int, interval.split('-'))
                positions = range(start, end) if strand == '+' else range(end - 1, start - 1, -1)
                template += [(contig, position, strand) for position in positions]
            other = [(c, p, '-' if s == '+' else '+') for c, p, s in reversed(template)]
            expected[name] = int(clip), (template, other)
            if name == original and cpgs != '.':
                for cpg in cpgs.split(','):
                    contig, position, state = cpg.rsplit(':', 2)
                    calls[contig, int(position), state] += 1
    return expected, calls


def load_reads(panel):
    reads = {}
    for mate in (1, 2):
        with gzip.open(panel / f'R{mate}.fastq.gz', 'rt') as lines:
            for name in lines:
                reads.setdefault(name[1:].strip(), []).append(next(lines).strip())
                next(lines), next(lines)
    return reads


def aligned_bases(bams, reads):
    """Yield (name, mate, read offset, (contig, position, strand), MAPQ), primary alignments first."""
    for selection in ('-F 0x904', '-f 0x800 -F 0x4'):
        for bam in bams:
            view = subprocess.Popen(['samtools', 'view', *selection.split(), str(bam)], stdout=subprocess.PIPE, text=True)
            for line in view.stdout:
                name, flag, contig, position, mapq, cigar, _, _, _, sequence = line.split('\t')[:10]
                name = name.removesuffix('/1').removesuffix('/2')
                position, mapq = int(position) - 1, int(mapq)
                # Locate the possibly trimmed record in the original read. Bismark
                # sets mate and strand flags by its own convention for PBAT, so
                # try the opposite strand when the flagged one does not match.
                shown_as = {False: sequence, True: revcomp(sequence)}
                flagged = bool(int(flag) & 16)
                mate, reverse, first = next(
                    (mate, reverse, read.index(shown))
                    for reverse in (flagged, not flagged)
                    for shown in (shown_as[reverse],)
                    for mate, read in enumerate(reads[name]) if shown in read)
                offset, digits = 0, ''
                for char in cigar:
                    if char.isdigit():
                        digits += char
                        continue
                    length, digits = int(digits), ''
                    if char in 'M=X':
                        for i in range(length):
                            at = offset + i
                            at = first + (len(sequence) - 1 - at if reverse else at)
                            yield name, mate, at, (contig, position + i, '-' if reverse else '+'), mapq
                    offset += length if char in 'MIS=X' else 0
                    position += length if char in 'MDN=X' else 0
            view.stdout.close()
            if view.wait():
                raise RuntimeError(f'samtools view failed on {bam}')


def load_calls(path):
    calls = Counter()
    with open_text(path) as rows:
        for row in rows:
            fields = row.split()
            start = int(fields[1]) - (path.suffix == '.gz')  # Bismark coverage is 1-based, BED is 0-based
            for state, count in zip('MU', map(int, fields[4:6])):
                if count:
                    calls[fields[0], start, state] += count
    return calls


def score(panel, bams, calls):
    expected, truth = load_truth(panel)
    total = sum(max(0, min(100, len(mates[0])) - clip) * 2 for clip, mates in expected.values())
    seen, correct, ambiguous = set(), 0, 0
    for name, mate, at, placed, mapq in aligned_bases(bams, load_reads(panel)):
        clip, mates = expected[name]
        if at < clip or (name, mate, at) in seen:
            continue
        seen.add((name, mate, at))
        if at < len(mates[mate]) and mates[mate][at] == placed:
            correct += 1
        elif mapq == 0:
            ambiguous += 1
    observed = load_calls(calls)
    matched = (truth & observed).total()
    return {'bases': total, 'bases_correct': correct, 'bases_wrong': len(seen) - correct - ambiguous,
            'bases_wrong_mapq0': ambiguous,
            'cpgs': truth.total(), 'cpgs_correct': matched, 'cpgs_wrong': observed.total() - matched}


NAMES = {'citlali': 'CITLALI', 'bismark': 'Bismark', 'biscuit': 'BISCUIT'}


def table(rows, condition):
    lines = [f"{'| Condition ' if condition else ''}| Tool | CpG calls correct | CpG calls wrong "
             '| Bases placed correctly | Bases placed elsewhere | Elsewhere, MAPQ 0 |',
             f"{'| --- ' if condition else ''}| --- | ---: | ---: | ---: | ---: | ---: |"]
    for row in rows:
        lines.append((f"| `{row['condition']}` " if condition else '') + f"| {NAMES[row['tool']]} "
                     f"| {row['cpgs_correct']:,} / {row['cpgs']:,} ({row['cpgs_correct'] / row['cpgs']:.1%}) "
                     f"| {row['cpgs_wrong']:,} | {row['bases_correct'] / row['bases']:.2%} "
                     f"| {row['bases_wrong'] / row['bases']:.2%} | {row['bases_wrong_mapq0'] / row['bases']:.2%} |")
    return '\n'.join(lines) + '\n'


def markdown(rows):
    combined = {}
    for row in rows:
        total = combined.setdefault(row['tool'], {'tool': row['tool']})
        for key, value in row.items():
            if key not in ('condition', 'tool'):
                total[key] = total.get(key, 0) + value
    return f"## Combined\n\n{table(combined.values(), False)}\n## By condition\n\n{table(rows, True)}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reference', type=Path, help='FASTA, plain or gzip')
    parser.add_argument('out', type=Path, help='new output directory')
    parser.add_argument('--citlali', type=Path, default=Path(__file__).parents[1] / 'target/release/citlali')
    parser.add_argument('--conditions', nargs='+', choices=CONDITIONS, default=list(CONDITIONS))
    parser.add_argument('--tools', nargs='+', choices=TOOLS, default=list(TOOLS))
    parser.add_argument('--pairs', type=int, default=10000)
    parser.add_argument('--seed', type=int, default=1)
    parser.add_argument('--threads', type=int, default=min(8, os.cpu_count()))
    args = parser.parse_args()
    out, citlali = args.out.resolve(), args.citlali.resolve()
    out.mkdir(parents=True)
    sh = Runner(out / 'commands.log')
    prepare(sh, citlali, args.reference, out / 'index', args.threads, args.tools)
    genome, rows = load_fasta(args.reference), []
    for condition in args.conditions:
        direction, _, clip, _ = CONDITIONS[condition]
        panel = out / condition / 'reads'
        write_panel(genome, condition, args.pairs, args.seed, panel)
        trimmed = None
        for tool in args.tools:
            folder = out / condition / tool
            folder.mkdir()
            if tool != 'citlali' and trimmed is None:
                clips = f'--clip_R1 {clip} --clip_R2 {clip}' if clip else ''
                sh(f'trim_galore --paired {clips} -o {q(out / condition / "trimmed")} '
                   f'{q(panel / "R1.fastq.gz", panel / "R2.fastq.gz")}')
                trimmed = [out / condition / f'trimmed/R{mate}_val_{mate}.fq.gz' for mate in (1, 2)]
            reads = panel if tool == 'citlali' else trimmed
            bams, calls = RUN[tool](sh, citlali, out / 'index', reads, folder, direction, clip, args.threads)
            rows.append({'condition': condition, 'tool': tool, **score(panel, bams, calls)})
            print(rows[-1], flush=True)
    with open(out / 'summary.tsv', 'w') as table:
        print(*rows[0], sep='\t', file=table)
        for row in rows:
            print(*row.values(), sep='\t', file=table)
    (out / 'summary.md').write_text(markdown(rows))
    print(markdown(rows))


if __name__ == '__main__':
    main()
