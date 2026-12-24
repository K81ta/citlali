#!/usr/bin/env python3
"""Compare fragment MAPQ with a score-weighted count of retained rivals, without remapping."""

import argparse
import csv
import gzip
import json
import math
import sys
from pathlib import Path

from score import Fasta, classify_units, group_alignments, load_truth, outcome, place_bases


def compare(report, witnesses):
    """Keep the fragment's native ceilings. Only add evidence from separately scored identities."""
    current = report['mapq']
    features = report['mapq_evidence']
    best, second = features['best_score'], features['best_competitor_score']
    rivals = [w['score'] for w in witnesses[1:]]
    if (not witnesses or best != witnesses[0]['score'] or len(rivals) != features['observed_competitors']
            or (second is None) != features['competitor_absent_censored']
            or rivals and (second is None or max(rivals) > second)):
        raise ValueError('reported margin and retained witness list disagree')
    gap = None
    if second is not None:
        scaled = (best - second) * 4343
        gap = (1 if scaled >= 0 else -1) * (abs(scaled) // (1000 << 32))

    if features['unresolved_competitor']:
        status = 'unresolved'
    elif second is None:
        status = 'no_score'
    elif not rivals:
        status = 'bound_only'
    elif second > max(rivals):
        status = 'bound_dominates'
    else:
        status = 'witnessed'

    trial = current
    if status == 'witnessed' and len(rivals) > 1 and not report['equal_best_distinct_identity']:
        # The runner-up contributes one. Weaker witnesses contribute according to their natural-log scores.
        relative = sum(math.exp((s - second) / (1 << 32)) for s in rivals)
        penalty = math.floor(10 * math.log10(relative) + 0.5)
        trial = min(current, max(1, gap - 10 * int(report['search_limited']) - penalty))
    return status, len(rivals), gap, current, trial


def audit(fasta, panel, run, output):
    options = json.loads((run / 'summary.json').read_text())['options']
    if options['enlarge_budget'] or options['inject_truth']:
        raise ValueError('use the baseline run, without enlarged search or truth injection')
    truths = load_truth(panel, Fasta(fasta))
    alignments = group_alignments([run / 'alignments.bam'])
    writer = csv.writer(output, delimiter='\t', lineterminator='\n')
    writer.writerow(('fragment', 'truth_outcome', 'search_limited', 'evidence', 'observed_rivals',
                     'margin_phred', 'fragment_mapq', 'count_adjusted_mapq'))
    with gzip.open(run / 'stage_trace.jsonl.gz', 'rt') as traces:
        for line in traces:
            fragment = json.loads(line)
            name, report = fragment['name'], fragment['report']
            truth = truths.pop(name)
            records = [a for a in alignments.get(name, ()) if not a.secondary]
            label = outcome(classify_units(truth, place_bases(truth, records)[0]).values())
            values = compare(report, fragment['mapping']['placement']['witnesses']) if report['mapped'] else (
                'unmapped', 0, None, None, None)
            writer.writerow((name, label, int(report['search_limited']), *('NA' if v is None else v for v in values)))
    if truths:
        raise ValueError(f'trace missing {len(truths)} truth fragments')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ('reference', 'panel', 'run'):
        parser.add_argument(argument, type=Path)
    args = parser.parse_args()
    audit(args.reference, args.panel, args.run, sys.stdout)
