#!/usr/bin/env python3
"""Audit final CpG calls from one citlali-bench-diag run; this is not a split-search ablation."""

import argparse
import csv
import gzip
import json
import sqlite3
from collections import Counter
from contextlib import closing, nullcontext
from pathlib import Path

from common import rows

SOURCES = ('single_source', 'observed_split', 'unobserved_transition', 'unclassified')
ATTRIBUTABLE = {'complete', 'partial_direct', 'partial_opposite'}


def source(report, kind):
    if kind not in ATTRIBUTABLE or not report or not report['mapped']:
        return 'unclassified'
    segments, transitions = report['segments'], report['transitions']
    if len(segments) == 1 and not transitions:
        return 'single_source'
    if (len(segments) > 1 and len(transitions) == len(segments) - 1
            and set(transitions) <= {'observed_split', 'unobserved_transition'}):
        return 'observed_split' if 'observed_split' in transitions else 'unobserved_transition'
    return 'unclassified'


def calls_by_source(run):
    # Both native streams are sorted by representative global ordinal. An
    # unattributable reduction still has a journal ordinal but it is not an owner.
    with gzip.open(run / 'stage_trace.jsonl.gz', 'rt') as lines:
        trace = (json.loads(line) for line in lines)
        fragment, previous_trace, previous_call = None, -1, -1
        for row in rows(run / 'molecule_cpg_calls.tsv.gz'):
            ordinal = int(row['global_ordinal'])
            if ordinal < 0 or ordinal < previous_call:
                raise ValueError('CpG calls are not in global ordinal order')
            previous_call = ordinal
            while fragment is None or fragment['ordinal'] < ordinal:
                fragment = next(trace, None)
                if fragment is None:
                    raise ValueError(f'CpG call at ordinal {ordinal} has no trace')
                if fragment['ordinal'] <= previous_trace:
                    raise ValueError('stage trace is not in strictly increasing global ordinal order')
                previous_trace = fragment['ordinal']
            if fragment['ordinal'] != ordinal or fragment['name'] != row['read_name']:
                raise ValueError(f'CpG call at ordinal {ordinal} does not match its trace')
            if row['state'] not in ('M', 'U') or row['strand'] not in ('+', '-'):
                raise ValueError(f'invalid call at ordinal {ordinal}')
            position = int(row['pos_0based'])
            if position < 0:
                raise ValueError(f'negative CpG position at ordinal {ordinal}')
            yield source(fragment['report'], row['attribution_kind']), row, position


def coverage(path):
    with gzip.open(path, 'rt') as lines:
        for line in lines:
            contig, start, end, _, m, u = line.rstrip('\n').split('\t')
            m, u, start = int(m), int(u), int(start)
            if start <= 0 or int(end) != start or min(m, u) < 0 or m + u == 0:
                raise ValueError(f'invalid strand-specific coverage row at {contig}:{start}')
            yield contig, start - 1, m, u


def audit(run, site_path=None):
    totals = {s: Counter(M=0, U=0) for s in SOURCES}
    scope_totals = dict.fromkeys(('shared', 'split_only', 'single_source_only', 'other'), 0)
    scope_mu = {scope: {s: Counter(M=0, U=0) for s in SOURCES} for scope in scope_totals}
    abs_difference = 0.
    # SQLite's anonymous temporary database lets the sites exceed memory.
    with closing(sqlite3.connect('')) as db:
        db.executescript('''
            CREATE TABLE calls(contig TEXT, position INTEGER, source TEXT, m INTEGER, u INTEGER,
                               PRIMARY KEY(contig, position, source)) WITHOUT ROWID;
            CREATE TABLE standard(contig TEXT, position INTEGER, m INTEGER, u INTEGER,
                                  PRIMARY KEY(contig, position)) WITHOUT ROWID;
            ''')
        def entries():
            for origin, row, position in calls_by_source(run):
                state = row['state']
                totals[origin][state] += 1
                yield row['contig'], position, origin, state == 'M', state == 'U'
        db.executemany('''INSERT INTO calls VALUES (?, ?, ?, ?, ?)
            ON CONFLICT(contig, position, source) DO UPDATE SET m = m + excluded.m, u = u + excluded.u''', entries())
        db.executemany('INSERT INTO standard VALUES (?, ?, ?, ?)', coverage(run / 'methylation.cov.gz'))
        # Check both directions before creating the output; an offset mismatch or
        # a missing site is not hidden by equal library totals.
        mismatch = db.execute('''
            WITH summed AS (SELECT contig, position, sum(m) m, sum(u) u FROM calls GROUP BY contig, position)
            SELECT * FROM (SELECT * FROM summed EXCEPT SELECT * FROM standard)
            UNION ALL
            SELECT * FROM (SELECT * FROM standard EXCEPT SELECT * FROM summed)
            LIMIT 1''').fetchone()
        if mismatch:
            contig, position, *_ = mismatch
            raise ValueError(f'journal categories do not add up to coverage at {contig}:{position} (0-based)')
        select = ', '.join(f"sum(CASE WHEN source = '{s}' THEN {c} ELSE 0 END)" for s in SOURCES for c in 'mu')
        sites = db.execute(f'SELECT contig, position, {select} FROM calls GROUP BY contig, position ORDER BY contig, position')
        header = [key for s in SOURCES for key in (f'{s}_m', f'{s}_u')]
        with (site_path.open('x', newline='') if site_path else nullcontext()) as out:
            writer = csv.writer(out, delimiter='\t', lineterminator='\n') if out is not None else None
            if writer:
                writer.writerow(['contig', 'pos_0based', 'scope', *header])
            for contig, position, *counts in sites:
                sm, su, pm, pu, *other = counts
                single, split = sm + su, pm + pu
                if single and split:
                    scope = 'shared'
                    abs_difference += abs(sm / single - pm / split)
                elif split and not any(other):
                    scope = 'split_only'
                elif single and not any(other):
                    scope = 'single_source_only'
                else:
                    scope = 'other'
                scope_totals[scope] += 1
                for s, m, u in zip(SOURCES, counts[::2], counts[1::2], strict=True):
                    scope_mu[scope][s].update(M=m, U=u)
                if writer:
                    writer.writerow([contig, position, scope, *counts])
    scopes = {s: {'sites': n, 'calls_by_placement': scope_mu[s]} for s, n in scope_totals.items()}
    shared = scopes['shared']['sites']
    return {
        'coverage_adds_up_at_every_position': True,
        'calls_by_placement': totals,
        'by_site_scope': scopes,
        'shared_site_agreement_not_truth': {
            'sites': shared, 'mean_absolute_beta_difference': abs_difference / shared if shared else None,
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run', type=Path, help='citlali-bench-diag output directory')
    parser.add_argument('--sites', type=Path, help='write the position-level table to a new TSV')
    args = parser.parse_args()
    try:
        print(json.dumps(audit(args.run, args.sites), indent=2))
    except (OSError, KeyError, ValueError, sqlite3.Error) as e:
        parser.exit(1, f'error: {e}\n')


if __name__ == '__main__':
    main()
