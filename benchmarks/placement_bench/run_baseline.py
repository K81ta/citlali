#!/usr/bin/env python3
"""Generate panels, run `citlali-bench-diag` on them, and freeze the scored result.

  run_baseline.py FASTA INDEX REGIONS OUT [--exhaustive] [--arm-panels paralog_mu ...]

`--rescore` verifies and scores the same reads and run outputs, without mapping again.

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
DIAGNOSTIC_EVIDENCE = ('alignments.bam', 'stage_trace.jsonl.gz', 'molecule_cpg_calls.tsv.gz', 'summary.json')


def output(*command):
    return subprocess.run(command, cwd=ROOT, check=True, capture_output=True, text=True).stdout.strip()


def execute(command, log):
    with open(log, 'w') as stream:
        print('$', *command, file=stream, flush=True)
        if subprocess.run(command, stdout=stream, stderr=stream).returncode:
            raise SystemExit(f'failed, see {log}')


def digest(path, algorithm):
    with open(path, 'rb') as handle:
        return hashlib.file_digest(handle, algorithm).hexdigest()


def fingerprint(out, files):
    evidence = {}
    for path, required in files:
        key = path.relative_to(out).as_posix()
        try:
            evidence[key] = digest(path, 'sha256')
        except FileNotFoundError:
            if required:
                sys.exit(f'missing benchmark evidence: {path}')
            evidence[key] = None
    return evidence


def require_same(expected, observed, label):
    changed = sorted(key for key in expected.keys() | observed.keys()
                     if expected.get(key, ...) != observed.get(key, ...))
    if changed:
        sys.exit(f'{label}: {", ".join(changed)}')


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
    fresh = previous is None
    compare_production = bool(args.against) if fresh else 'same_output_as_production' in previous
    if args.rescore and args.against:
        parser.error('--against only applies to a new mapping run; --rescore keeps the recorded comparison')

    def truth_md5():
        try:
            return {p: digest(out / 'reads' / p / 'truth.tsv.gz', 'md5') for p in args.panels}
        except FileNotFoundError as exc:
            sys.exit(f'missing benchmark truth: {exc.filename}')

    if not fresh:
        if 'truth_md5' in previous:
            require_same(previous['truth_md5'], truth_md5(), '--rescore truth differs from the mapping run')
        if not previous.get('evidence_sha256') or 'truth_md5' not in previous:
            sys.exit('--rescore cannot verify this older manifest; map again in a new output directory')

    regions, fasta = json.loads(args.regions.read_text()), Fasta(args.fasta)
    current_revision = output('git', 'rev-parse', 'HEAD')
    current_dirty = bool(output('git', 'status', '--porcelain'))
    python_version = platform.python_version()
    arms = {
        panel: ['baseline', 'enlarged budget', 'injected truth'] if panel in args.arm_panels else ['baseline']
        for panel in args.panels
    }
    settings = {
        'reference': {'name': args.reference_name or args.fasta.name, 'md5': digest(args.fasta, 'md5'),
                      'contigs': len(fasta.contigs), 'bases': sum(fasta.contigs.values()),
                      'regions_md5': digest(args.regions, 'md5'),
                      'regions': {kind: len(found) for kind, found in regions[args.split].items()}},
        'split': args.split, 'seed': args.seed, 'pairs_per_panel': args.pairs,
        'panels': {p: dict(zip(('mode', 'read_length', 'paired'), generate.PANELS[p])) for p in args.panels},
        'arms': arms, 'exhaustive_oracle': args.exhaustive,
    }
    if not fresh:
        require_same({key: previous[key] for key in settings}, settings,
                     '--rescore needs the settings of the mapping run')
    else:
        versions = {
            'citlali-bench-diag md5': digest(args.bench, 'md5'),
            'citlali-bench-diag sha256': digest(args.bench, 'sha256'),
            'python': python_version,
        }
        if compare_production:
            versions['production citlali'] = output(args.against.resolve(), '--version')
            versions['production citlali md5'] = digest(args.against, 'md5')
            versions['production citlali sha256'] = digest(args.against, 'sha256')
        out.mkdir(parents=True)

    jobs, input_evidence, input_files, run_files = {}, {}, [], []
    for panel in args.panels:
        reads = out / 'reads' / panel
        mode, _, paired = generate.PANELS[panel]
        panel_files = [(reads / 'R1.fastq.gz', True), (reads / 'R2.fastq.gz', bool(paired)),
                       (reads / 'truth.tsv.gz', True)]
        input_files.extend(panel_files)
        if fresh:
            generate.write_panel(fasta, regions, panel, args.split, args.seed, args.pairs, reads)
            input_evidence.update(fingerprint(out, panel_files))
        inputs = ['-r', args.index, '-1', reads / 'R1.fastq.gz', *(['-2', reads / 'R2.fastq.gz'] if paired else []),
                  '-t', str(args.threads)]
        if panel == 'pbat':
            # The opposite mate can copy a primer at the end of a short fragment.
            trim = str(generate.REGIMES[args.split]['trim'])
            inputs += ['--trim', trim, '--trim-3p', trim, '--end-3p', 'fragment']
        parity_files = SAME_AS_PRODUCTION[:1 if mode == 'dna' else 2]
        options = {'baseline': [], 'enlarged budget': ['--enlarge-budget'],
                   'injected truth': ['--inject-truth', reads / 'truth.tsv.gz']}
        for arm in arms[panel]:
            run = out / 'runs' / f'{panel}.{arm.split()[0]}'
            if fresh:
                run.parent.mkdir(exist_ok=True)
                execute([args.bench, '--mode', mode, *inputs, '-o', run, *options[arm]], f'{run}.log')
            jobs[panel, arm] = args.fasta, reads, run, args.exhaustive
            run_files.extend((run / name, True) for name in (*DIAGNOSTIC_EVIDENCE, *parity_files))
        if compare_production:
            run = out / 'runs' / f'{panel}.production'
            if fresh:
                analysis = ['dna'] if mode == 'dna' else ['meth', '-d', mode]
                execute([args.against, 'run', *analysis, *inputs, '-o', run], f'{run}.log')
            run_files.extend((run / name, True) for name in parity_files)
        print(panel, flush=True)

    observed_inputs = fingerprint(out, input_files)
    if fresh:
        require_same(input_evidence, observed_inputs, 'benchmark inputs changed during mapping')
    evidence = observed_inputs | fingerprint(out, run_files)
    if not fresh:
        require_same(previous['evidence_sha256'], evidence, '--rescore evidence differs from the mapping run')
        manifest = previous
    else:
        manifest = settings | {
            'revision': current_revision,
            'uncommitted_changes': current_dirty,
            'versions': versions,
            'threads': args.threads,
            'contigs_of_split': generate.split_contigs(fasta.contigs, args.split),
            'regime': generate.REGIMES[args.split],
            'truth_md5': truth_md5(),
            'evidence_sha256': evidence,
        }
        if compare_production:
            identical = {
                panel: all(evidence[f'runs/{panel}.production/{name}'] == evidence[f'runs/{panel}.baseline/{name}']
                           for name in SAME_AS_PRODUCTION[:1 if generate.PANELS[panel][0] == 'dna' else 2])
                for panel in args.panels
            }
            if not all(identical.values()):
                sys.exit(f'the diagnostic run differs from production: {identical}')
            manifest['same_output_as_production'] = identical

    with ProcessPoolExecutor(args.threads) as pool:
        results = dict(zip(jobs, pool.map(evaluate_run, jobs.values())))
    breakdown, table = {}, {}
    for (panel, arm), result in results.items():
        breakdown.setdefault(panel, {})[arm] = result
        table[panel if arm == 'baseline' else f'{panel}, {arm}'] = result

    manifest.update(
        scoring_revision=current_revision,
        scoring_uncommitted_changes=current_dirty,
        scoring_python=python_version,
        denominators={p: {s: {m: v[1] for m, v in metrics.items() if isinstance(v, list)}
                          for s, metrics in runs['baseline'].items() if s in SECTIONS}
                      for p, runs in breakdown.items()},
    )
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


if __name__ == '__main__':
    main()
