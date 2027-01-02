#!/usr/bin/env python3
"""Run fixed comparisons on simulated panels or a real FASTQ library."""

import argparse
import csv
import hashlib
import json
import os
import shlex
import shutil
import subprocess
import sys
import time
from pathlib import Path

import aligners
import other_callers
from scoring import observations, score
from simulate import CONDITIONS, load_fasta, open_text, write_panel
from trimming import trim

HERE = Path(__file__).resolve().parent
DIRECTIONS = {name: v[0] for name, v in CONDITIONS.items()} | {'em-seq': 'directional', 'dna': 'dna'}
DEFAULTS = ('wgbs', 'wgbs-mixed', 'pbat', 'pbat-mixed', 'rrbs')
COMMON = ('citlali', 'bismark', 'biscuit', 'bsbolt', 'abismal', 'gembs', 'bsmap', 'hisat-3n')
DIRECTIONAL = ('bwa-meth', 'minibwa')
DNA = ('citlali', 'bwa-mem2', 'bowtie2', 'minibwa-dna')
TRIMMERS = ('trim-galore', 'cutadapt', 'fastp', 'adapterremoval', 'none')
SWAP = ('biscuit', 'bsbolt', 'bsmap', *DIRECTIONAL)
ISOLATED = ('bsbolt', 'gembs', 'bsmap')
ENVS = HERE / '.pixi/envs'


def workflows(library, paired, suite):
    """Declare eligibility independently of which executables happen to be installed."""
    direction = DIRECTIONS[library]
    if direction == 'dna':
        return [(tool, 'raw') for tool in DNA] if suite == 'main' else []
    tools = COMMON
    if direction == 'directional' or (direction == 'pbat' and paired):
        tools += DIRECTIONAL
    if suite == 'trimmers':
        if library == 'rrbs':
            return []
        return [(tool, trimmer) for tool in ('bismark', 'minibwa') if tool in tools for trimmer in TRIMMERS]
    rows = [(tool, 'trim-galore') for tool in tools]
    if library != 'rrbs':
        rows.insert(0, ('citlali', 'internal'))
    return rows


def q(*paths):
    return shlex.join(map(str, paths))


class Runner:
    def __init__(self, out, tool):
        self.out = out
        envs = ['default', 'panel']
        if tool in ('bsbolt', 'gembs'):
            envs.insert(0, tool)
        elif tool == 'bsmap':
            envs.append(tool)  # only methratio.py needs the legacy samtools
        self.path = os.pathsep.join([*(str(ENVS / env / 'bin') for env in envs), os.environ['PATH']])

    def __call__(self, command):
        with (self.out / 'commands.log').open('a') as log:
            print(f'$ {command}', file=log, flush=True)
            subprocess.run(['bash', '-o', 'pipefail', '-ec', command], cwd=self.out,
                           env=dict(os.environ, PATH=self.path), stdout=log, stderr=log, check=True)


def bismark(sh, fasta, reads, out, direction, threads, dedup):
    sh(f'bismark prepare {q(fasta.parent)}')
    paired = len(reads) == 2
    mode = {'directional': '', 'pbat': '--pbat', 'non-directional': '--non_directional'}[direction]
    inputs = f'-1 {q(reads[0])} -2 {q(reads[1])}' if paired else q(reads[0])
    # Bismark launches one Bowtie 2 process per candidate strand.
    per_process = threads // (4 if direction == 'non-directional' else 2)
    parallel = f'-p {per_process}' if per_process >= 2 else ''
    sh(f'bismark --genome {q(fasta.parent)} --icpc {parallel} --basename reads -o . --temp_dir . {mode} {inputs}')
    bam = 'reads_pe.bam' if paired else 'reads.bam'
    layout = '-p' if paired else '-s'
    if dedup:
        sh(f'bismark dedup {layout} --bam --outfile dedup {bam}')
    source = 'dedup.deduplicated.bam' if dedup else bam
    sh(f'bismark extract {layout} --gzip {source}')
    sh('bismark bedgraph -o merged.bedGraph.gz --dir . CpG_*.txt.gz')
    return out / bam, out / 'merged.bismark.cov.gz', 'coverage'


def biscuit(sh, fasta, reads, out, direction, threads, dedup):
    ref = q(fasta)
    sh(f'samtools faidx {ref} && biscuit index {ref}')
    mode = {'directional': 1, 'pbat': 3, 'non-directional': 0}[direction]
    mark = f'| dupsifter -O dupsifter.stat {ref} - ' if dedup else ''
    sh(f'biscuit align -@ {threads} -Y -b {mode} {ref} {q(*reads)} {mark}'
       f'| samtools sort -@ {threads} --write-index -o marked.bam -')
    sh(f'biscuit pileup -@ {threads} -5 0 -3 0 -o calls.vcf {ref} marked.bam')
    sh('biscuit vcf2bed -t cg -c calls.vcf > calls.bed')
    return out / 'marked.bam', out / 'calls.bed', 'bedgraph'


def run(args, tool, library, reads, out, clips, trimmer):
    sh = Runner(out, tool)
    direction = DIRECTIONS[library]
    paired = len(reads) == 2
    dedup = paired and library not in ('rrbs', 'dna')
    fasta = out / 'ref/reference.fa'
    fasta.parent.mkdir()
    fasta.hardlink_to(args.out / 'reference.fa')
    if paired and direction == 'pbat' and tool in SWAP:
        reads, direction = reads[::-1], 'directional'
    t = args.threads
    if tool == 'citlali':
        mode = 'dna' if direction == 'dna' else 'meth'
        sh(f'{q(args.citlali)} prepare {q(fasta)} -i {mode} -t {t} -o index')
        inputs = f'-1 {q(reads[0])}' + (f' -2 {q(reads[1])}' if paired else '')
        options = '' if mode == 'dna' else f'-d {direction}'
        if trimmer in ('trim-galore', 'raw'):
            options += ' --adapter none --trim 0'
        elif any(clips):
            options += ' --trim ' + ','.join(map(str, clips))
        if not dedup:
            options += ' --no-dedup'
        sh(f'{q(args.citlali)} run {mode} -r index {inputs} {options} -t {t} -o run')
        calls = out / 'run/methylation.cov.gz' if mode == 'meth' else None
        return out / 'run/alignments.bam', calls, 'coverage' if calls else None
    if tool == 'bismark':
        return bismark(sh, fasta, reads, out, direction, t, dedup)
    if tool == 'biscuit':
        return biscuit(sh, fasta, reads, out, direction, t, dedup)
    module = other_callers if tool in ISOLATED else aligners
    return module.run(sh, tool, fasta, reads, out, direction, t, dedup)


def count_reads(path):
    with open_text(path) as lines:
        return sum(1 for _ in lines) // 4


def compare(args, library, jobs, genome):
    root = args.out / library
    root.mkdir()
    panel = root / 'reads'
    if args.reads:
        raw, clips = args.reads, args.clips
    else:
        write_panel(genome, library, args.pairs, args.seed, panel, single=args.single)
        raw = [panel / 'R1.fastq.gz'] if args.single else [panel / 'R1.fastq.gz', panel / 'R2.fastq.gz']
        clips = (CONDITIONS[library][2],) * len(raw)
    n = count_reads(raw[0])
    trimmed = {'internal': (raw, n, 0), 'raw': (raw, n, 0)}
    for tool, trimmer in jobs:
        if trimmer not in trimmed:
            folder = root / trimmer
            folder.mkdir()
            start = time.monotonic()
            reads = trim(Runner(folder, trimmer), trimmer, raw, folder, clips, library == 'rrbs', args.threads)
            seconds = round(time.monotonic() - start, 3)
            trimmed[trimmer] = reads, count_reads(reads[0]), seconds
        reads, kept, preprocessing = trimmed[trimmer]
        folder = root / f'{tool}-{trimmer}'
        folder.mkdir()
        start = time.monotonic()
        bam, calls, fmt = run(args, tool, library, reads, folder, clips, trimmer)
        row = dict(library=library, layout='SE' if args.single else 'PE', tool=tool, trimmer=trimmer,
                   input_fragments=n, retained_fragments=kept, trim_seconds=preprocessing,
                   workflow_seconds=round(time.monotonic() - start, 3), format=fmt)
        if args.reads:
            row['mapped_primary_reads'] = int(subprocess.check_output(['samtools', 'view', '-c', '-F', '0x904', bam]))
            if calls:
                row['observed_cpgs'] = sum(m + u for _, _, m, u in observations(calls, fmt))
        else:
            row.update(score(panel, [bam], calls, fmt, len(raw), rrbs=library == 'rrbs',
                             swapped=not args.single and DIRECTIONS[library] == 'pbat' and tool in SWAP))
        print(row, flush=True)
        yield row


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reference', type=Path, help='FASTA, plain or gzip')
    parser.add_argument('out', type=Path, help='new output directory')
    parser.add_argument('--citlali', type=Path, default=HERE.parent / 'target/release/citlali')
    parser.add_argument('--suite', choices=('main', 'trimmers'), default='main')
    parser.add_argument('--conditions', nargs='+', choices=DIRECTIONS)
    parser.add_argument('--tools', nargs='+', choices=sorted(set(COMMON + DIRECTIONAL + DNA)))
    parser.add_argument('--reads', nargs='+', type=Path, help='one or two real FASTQ files in sequencing order')
    parser.add_argument('--clips', nargs='+', type=int, help="calibrated 5' lengths in sequencing order")
    parser.add_argument('--single', action='store_true', help='simulate single-end reads')
    parser.add_argument('--pairs', type=int, default=10000, help='simulated fragments per library')
    parser.add_argument('--seed', type=int, default=20270102)
    parser.add_argument('--threads', type=int, default=min(8, os.cpu_count()))
    args = parser.parse_args()
    if args.reads:
        if len(args.conditions or []) != 1 or len(args.reads) > 2 or args.single:
            parser.error('supply one condition and one or two real read files, without --single')
        if any(r.suffix != '.gz' for r in args.reads):
            parser.error('--reads requires gzip-compressed FASTQ files ending in .gz')
        args.reads = [r.resolve() for r in args.reads]
        args.single = len(args.reads) == 1
        if args.conditions[0] in ('rrbs', 'dna'):
            args.clips = args.clips or [0] * len(args.reads)
            if any(args.clips):
                parser.error('DNA and MspI RRBS do not take extra clips')
        if len(args.clips or []) != len(args.reads) or min(args.clips) < 0:
            parser.error('specify one nonnegative --clips length per FASTQ')
    elif args.clips or any(c not in CONDITIONS for c in args.conditions or []):
        parser.error('EM-seq, DNA and custom --clips require real --reads')
    if args.pairs < 1 or args.threads < 1:
        parser.error('threads and fragment count must be positive')
    conditions = args.conditions or [c for c in DEFAULTS if workflows(c, not args.single, args.suite)]
    plan = {}
    for library in conditions:
        jobs = workflows(library, not args.single, args.suite)
        if args.tools:
            missing = set(args.tools) - {tool for tool, _ in jobs}
            if missing:
                parser.error(f'{library} does not support {sorted(missing)} in this suite and layout')
            jobs = [(tool, trimmer) for tool, trimmer in jobs if tool in args.tools]
        if not jobs:
            parser.error(f'{library} is ineligible for the {args.suite} suite')
        plan[library] = jobs
    selected = {tool for jobs in plan.values() for tool, _ in jobs}
    envs = {'default', *selected.intersection(ISOLATED)}
    if selected.intersection((*DIRECTIONAL, 'abismal', 'hisat-3n', 'minibwa-dna', 'bwa-mem2')) or args.suite == 'trimmers':
        envs.add('panel')
    for env in sorted(envs):
        if not (ENVS / env / 'bin').is_dir():
            parser.error(f'missing Pixi environment {env}, install the locked environments first')
    # The scorer and the primary-record counter also invoke samtools.
    os.environ['PATH'] = str(ENVS / 'default/bin') + os.pathsep + os.environ['PATH']
    args.out = args.out.resolve()
    args.citlali = args.citlali.resolve()
    args.out.mkdir(parents=True)
    inputs = [args.reference, *(args.reads or []), HERE / 'pixi.lock']
    inputs.extend(HERE / name for name in ('compare.py', 'aligners.py', 'other_callers.py', 'scoring.py',
                                           'simulate.py', 'trimming.py'))
    if 'citlali' in selected:
        inputs.append(args.citlali)
    metadata = dict(argv=sys.argv, plan=plan, seed=args.seed, threads=args.threads,
                    sha256={str(p.resolve()): digest(p) for p in inputs})
    (args.out / 'manifest.json').write_text(json.dumps(metadata, indent=2) + '\n')
    with open_text(args.reference) as source, (args.out / 'reference.fa').open('w') as target:
        shutil.copyfileobj(source, target)
    genome = None if args.reads else load_fasta(args.out / 'reference.fa')
    fields = 'library layout tool trimmer input_fragments retained_fragments trim_seconds workflow_seconds format'
    fields += (' mapped_primary_reads observed_cpgs' if args.reads else
               ' bases bases_correct bases_wrong bases_wrong_mapq0 cpgs cpgs_correct cpgs_wrong')
    partial = args.out / 'summary.partial.tsv'
    with partial.open('w') as table:
        writer = csv.DictWriter(table, fieldnames=fields.split(), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for library, jobs in plan.items():
            for row in compare(args, library, jobs, genome):
                writer.writerow(row)
                table.flush()
    partial.rename(args.out / 'summary.tsv')


if __name__ == '__main__':
    main()
