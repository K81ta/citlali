#!/usr/bin/env python3
"""Generate panels, run `citlali-bench-diag` on them, and freeze the scored result.

  run_baseline.py FASTA INDEX REGIONS OUT [--exhaustive] [--arm-panels paralog_mu ...]

`--rescore` scores the reads and runs that OUT already holds, without mapping again.

Writes `manifest.json` (revision, versions, reference, seeds, split, denominators),
`breakdown.json` and `breakdown.md` to OUT, next to the reads and runs. The arms with an enlarged
search budget or injected true loci are diagnostic: they locate a loss, and no release does them.
Each uninjected run also gets wrong-mapq20.tsv: one row per wrong mate/source unit. Displacement is
reported minus true coordinate (forward reference direction), with missing values for incomparable loci.
"""

import argparse
import hashlib
import json
import platform
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import generate
from common import Fasta
from oracle import SmallReference
from score import SECTIONS, evaluate, markdown, write_wrong_mapq20

ROOT = Path(__file__).parents[2]
SAME_AS_PRODUCTION = ('mapping.citlali-fragments', 'methylation.cov.gz')


def output(*command):
    return subprocess.run(command, cwd=ROOT, check=True, capture_output=True, text=True).stdout.strip()


def execute(command, log):
    with open(log, 'w') as stream:
        print('$', *command, file=stream, flush=True)
        if subprocess.run(command, stdout=stream, stderr=stream).returncode:
            raise SystemExit(f'failed, see {log}')


def md5(path):
    with open(path, 'rb') as handle:
        return hashlib.file_digest(handle, 'md5').hexdigest()


def evaluate_run(job):
    fasta, reads, run, exhaustive = job
    fasta = Fasta(fasta)
    case_rows = []
    result = evaluate(fasta, reads, 'citlali', run, SmallReference(fasta) if exhaustive else None, case_rows=case_rows)
    if 'wrong_loci_at_mapq20' in result:
        write_wrong_mapq20(run, case_rows)
    (run / 'score.json').write_text(json.dumps(result, indent=1) + '\n')
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('fasta', type=Path, help='uncompressed reference')
    parser.add_argument('index', type=Path, help='output of citlali prepare for the same reference')
    parser.add_argument('regions', type=Path, help='regions JSON from generate.py')
    parser.add_argument('out', type=Path, help='output directory, new unless --rescore')
    parser.add_argument('--panels', nargs='+', choices=generate.PANELS, default=generate.DEFAULT_PANELS)
    parser.add_argument('--arm-panels', nargs='*', choices=generate.PANELS, default=[],
                        help='panels to repeat with --enlarge-budget and with --inject-truth')
    parser.add_argument('--split', choices=generate.REGIMES, default='dev')
    parser.add_argument('--pairs', type=int, default=2000)
    parser.add_argument('--seed', type=int, default=1)
    parser.add_argument('--threads', type=int, default=8)
    parser.add_argument('--exhaustive', action='store_true', help='add the exhaustive oracle; small reference only')
    parser.add_argument('--rescore', action='store_true', help='keep the reads, runs and run revision of OUT')
    parser.add_argument('--reference-name', help='recorded in the manifest')
    parser.add_argument('--bench', type=Path, default=ROOT / 'target/release/citlali-bench-diag')
    parser.add_argument('--against', type=Path, help='a production citlali whose output must be identical')
    args = parser.parse_args()
    out = args.out.resolve()
    previous = json.loads((out / 'manifest.json').read_text()) if args.rescore else None
    if not previous:
        out.mkdir(parents=True)
    regions, fasta = json.loads(args.regions.read_text()), Fasta(args.fasta)

    jobs, identical = {}, {}
    for panel in args.panels:
        reads = out / 'reads' / panel
        if not previous:
            generate.write_panel(fasta, regions, panel, args.split, args.seed, args.pairs, reads)
        mode, _, paired = generate.PANELS[panel]
        inputs = ['-r', args.index, '-1', reads / 'R1.fastq.gz', *(['-2', reads / 'R2.fastq.gz'] if paired else []),
                  '-t', str(args.threads)]
        if panel == 'pbat':
            # The opposite mate can copy a primer at the end of a short fragment.
            trim = str(generate.REGIMES[args.split]['trim'])
            inputs += ['--trim', trim, '--trim-3p', trim, '--end-3p', 'fragment']
        arms = {'baseline': []}
        if panel in args.arm_panels:
            arms |= {'enlarged budget': ['--enlarge-budget'], 'injected truth': ['--inject-truth',
                                                                                reads / 'truth.tsv.gz']}
        for arm, options in arms.items():
            run = out / 'runs' / f'{panel}.{arm.split()[0]}'
            run.parent.mkdir(exist_ok=True)
            if not previous:
                execute([args.bench, '--mode', mode, *inputs, '-o', run, *options], f'{run}.log')
            jobs[panel, arm] = args.fasta, reads, run, args.exhaustive
        if args.against:
            run = out / 'runs' / f'{panel}.production'
            analysis = ['dna'] if mode == 'dna' else ['meth', '-d', mode]
            if not previous:
                execute([args.against, 'run', *analysis, *inputs, '-o', run], f'{run}.log')
            names = SAME_AS_PRODUCTION[:1 if mode == 'dna' else 2]
            identical[panel] = all((run / n).read_bytes() == (out / 'runs' / f'{panel}.baseline' / n).read_bytes()
                                   for n in names)
        print(panel, flush=True)
    inputs_md5 = {p: md5(out / 'reads' / p / 'truth.tsv.gz') for p in args.panels}

    with ProcessPoolExecutor(args.threads) as pool:
        results = dict(zip(jobs, pool.map(evaluate_run, jobs.values())))
    breakdown, table = {}, {}
    for (panel, arm), result in results.items():
        breakdown.setdefault(panel, {})[arm] = result
        table[panel if arm == 'baseline' else f'{panel}, {arm}'] = result

    manifest = {
        'revision': output('git', 'rev-parse', 'HEAD'),
        'uncommitted_changes': bool(output('git', 'status', '--porcelain')),
        'scoring_revision': output('git', 'rev-parse', 'HEAD'),
        'versions': {
            'citlali-bench-diag md5': md5(args.bench),
            'python': platform.python_version(),
        },
        'reference': {'name': args.reference_name or args.fasta.name, 'md5': md5(args.fasta),
                      'contigs': len(fasta.contigs), 'bases': sum(fasta.contigs.values()),
                      'regions_md5': md5(args.regions),
                      'regions': {kind: len(found) for kind, found in regions[args.split].items()}},
        'split': args.split, 'seed': args.seed, 'pairs_per_panel': args.pairs, 'threads': args.threads,
        'contigs_of_split': generate.split_contigs(fasta.contigs, args.split),
        'regime': generate.REGIMES[args.split],
        'truth_md5': inputs_md5,
        'panels': {p: dict(zip(('mode', 'read_length', 'paired'), generate.PANELS[p])) for p in args.panels},
        'arms': {p: list(arms) for p, arms in breakdown.items()},
        'exhaustive_oracle': args.exhaustive,
        'denominators': {p: {s: {m: v[1] for m, v in metrics.items() if isinstance(v, list)}
                             for s, metrics in arms['baseline'].items() if s in SECTIONS}
                         for p, arms in breakdown.items()},
    }
    if args.against:
        manifest['versions']['production citlali'] = output(args.against.resolve(), '--version')
        manifest['versions']['production citlali md5'] = md5(args.against)
        manifest['same_output_as_production'] = identical
    if previous:
        settings = 'reference', 'split', 'seed', 'pairs_per_panel', 'arms', 'exhaustive_oracle'
        if changed := [k for k in settings if manifest[k] != previous[k]]:
            sys.exit(f'--rescore needs the settings of the first run: {changed}')
        manifest |= {k: previous[k] for k in ('revision', 'versions', 'threads')}
    (out / 'manifest.json').write_text(json.dumps(manifest, indent=1) + '\n')
    (out / 'breakdown.json').write_text(json.dumps(breakdown, indent=1) + '\n')
    (out / 'breakdown.md').write_text(
        f'# Placement breakdown: {manifest["reference"]["name"]}\n\n'
        f'Runs of revision `{manifest["revision"]}`, scored at `{manifest["scoring_revision"]}`, split '
        f'`{args.split}`, seed {args.seed}, {args.pairs:,} fragments per panel. Every cell is count / denominator.\n\n'
        + ('The exhaustive oracle covers the small reference, ungapped placements, within MAX_EDITS. '
           if args.exhaustive else '')
        + '`equal_cost_alt` and `lower_cost_alt` compare the reported path with the true one only. They do not prove '
        'that a read is ambiguous genome-wide.\n\n' + markdown(table))
    if not all(identical.values()):
        sys.exit(f'the diagnostic run differs from production: {identical}')


if __name__ == '__main__':
    main()
