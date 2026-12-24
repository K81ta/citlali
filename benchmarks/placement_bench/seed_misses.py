"""Inspect the actual anchor and ranked-witness evidence for MAPQ >= 20 mate/source units.

    # Tiny, deliberately adversarial DNA pair and its clean control.
    python3 seed_misses.py example reads
    citlali prepare reads/genome.fa --indexes dna -o ref
    citlali-bench-diag --mode dna -r ref -1 reads/R1.fastq.gz -2 reads/R2.fastq.gz -o run
    python3 seed_misses.py score reads/genome.fa reads run > units.tsv

The same score command accepts any natural run from run_baseline.py. Each row is one
mate/source unit at BAM MAPQ >= 20 (including correct, wrong and alternative placements).
score.py decides the verdict. The two coordinate columns use the sequenced mate's strand;
the competitor column uses the fragment's R1 orientation. Coordinates are 0-based, half-open.

A region has anchor support if a retained anchor overlaps it on the correct strand and
chemistry, and ranked support if a witness spans at least half its observed bases.
These describe the locus, not an exact CIGAR or which read supplied the anchor. The trace
does not list candidates discarded before ranking. A missing anchor is not itself proof
of an exact-seed miss. The best competitor is reported for the fragment, not the mate.
A proper subset of the selected spans can mean that a mate was left unplaced; the spans
are shown rather than inferring a change of genomic place from a score. An untraced
upper bound can tie a retained witness at the reported score; it has no recorded locus.
"""

import argparse
import csv
import gzip
import json
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

from common import Fasta, TRUTH_COLUMNS, expand, revcomp, write_gzip
from score import check_trace, classify_units, group_alignments, load_truth, merge, on_segment, place_bases, shared


def example(out):
    """One error every 8 bases at the true R2 locus; five differences but one long match at a decoy."""
    rng = random.Random(184)

    def bases(n):
        return ''.join(rng.choices('ACGT', k=n))

    def mutate(sequence, offsets):
        changed = list(sequence)
        for offset in offsets:
            changed[offset] = 'CGTA'['ACGT'.index(changed[offset])]
        return ''.join(changed)

    truth = bases(400)
    clean = truth[270:302]
    noisy = mutate(clean, (7, 15, 23, 31))
    decoy = bases(48) + mutate(noisy, (15, 17, 20, 24, 29)) + bases(40)
    out.mkdir(parents=True)
    (out / 'genome.fa').write_text(f'>truth\n{truth}\n>decoy\n{decoy}\n')
    table, fastqs = ['\t'.join(TRUTH_COLUMNS)], [[], []]
    for name, mate in [('probe', noisy), ('control', clean)]:
        row = dict.fromkeys(TRUTH_COLUMNS, '.')
        row.update(read_name=name, original_molecule_id=name, panel='seed_miss', mode='dna', strand_protocol='DNA',
                   primer_trim=0, true_fragment_len=270, segments='truth:32-302:+:DNA:270=')
        table.append('\t'.join(str(row[c]) for c in TRUTH_COLUMNS))
        for reads, seq in zip(fastqs, [truth[32:64], revcomp(mate)]):
            reads.append(f'@{name}\n{seq}\n+\n{"I" * len(seq)}\n')
    for i, reads in enumerate(fastqs, 1):
        write_gzip(out / f'R{i}.fastq.gz', ''.join(reads))
    write_gzip(out / 'truth.tsv.gz', '\n'.join(table) + '\n')


def signature(witness):
    return tuple(sorted((c['contig'], c['start'], c['end'], c['orientation'], c['comparison'])
                        for c in witness['components']))


def competitor(evidence, witnesses):
    """Describe all retained alternatives at the reported *fragment* competitor score."""
    target = evidence['best_competitor_score']
    if target is None:
        return 'none', '.'
    matches = {signature(w) for w in witnesses[1:] if w['score'] == target}
    if not matches:
        return 'untraced_at_score', '.'
    top = Counter(signature(witnesses[0]))
    kinds = {'subset_of_selected' if Counter(spans) < top else
             'same_spans' if Counter(spans) == top else 'different_spans' for spans in matches}
    display = '|'.join(','.join(f'{c}:{a}-{b}:{d}:{m}' for c, a, b, d, m in spans)
                       for spans in sorted(matches))
    return '+'.join(sorted(kinds)), display


def region_evidence(segment, seen, anchors, witnesses):
    """Same-locus observations, not proof that a precise (query, reference) path was considered."""
    origins = {a['origin'] for a in anchors if on_segment(a, segment, seen)}
    # An R1 witness cannot stand in for R2 across a long unread insert.
    for w in witnesses:
        spans = merge([(c['start'], c['end']) for c in w['components'] if on_segment(c, segment, seen)])
        if 2 * shared(seen, spans) >= sum(b - a for a, b in seen):
            stage = 'top_score_span' if w['score'] == witnesses[0]['score'] else 'lower_score_span'
            break
    else:
        stage = 'anchor_no_ranked_span' if origins else 'no_anchor_or_ranked_span'
    return stage, '+'.join(sorted(origins)) or '.'


def bam_loci(records, mate, offsets):
    # A supplementary record cannot replace a base already placed by the primary.
    placed = {}
    for record in sorted((a for a in records if a.mate == mate + 1), key=lambda a: a.supplementary):
        for q, (contig, p) in expand(record.blocks).items():
            if q in offsets:
                placed.setdefault(q, (contig, p, record.reverse))
    loci = defaultdict(list)
    for contig, p, reverse in placed.values():
        loci[contig, '-' if reverse else '+'].append((p, p + 1))
    return ','.join(f'{c}:{a}-{b}:{s}' for (c, s), intervals in sorted(loci.items())
                    for a, b in merge(intervals)) or '.'


def audit(fasta, panel, run, output):
    options = json.loads((run / 'summary.json').read_text())['options']
    if options['enlarge_budget'] or options['inject_truth']:
        raise ValueError('use the natural baseline for attribution, not truth injection or an enlarged budget')
    truths = load_truth(panel, Fasta(fasta))
    alignments = group_alignments([run / 'alignments.bam'])
    table = csv.writer(output, delimiter='\t', lineterminator='\n')
    table.writerow('name mate segment verdict bam_mapq right_bases wrong_bases truth_0based bam_0based region_evidence '
                   'anchor_origins fragment_limited fragment_unresolved fragment_competitor competitor_spans'.split())
    with gzip.open(run / 'stage_trace.jsonl.gz', 'rt') as lines:
        for row in map(json.loads, lines):
            check_trace([row])
            name = row['name']
            truth = truths.pop(name)
            records = [a for a in alignments.get(name, ()) if not a.secondary]
            verdicts = classify_units(truth, place_bases(truth, records)[0])
            mapping, report = row['mapping'], row['report']
            witnesses = (mapping['placement'] or {}).get('witnesses', [])
            for (mate, index), (verdict, mapq, _, wrong, right) in sorted(verdicts.items()):
                if mapq is None or mapq < 20:
                    continue
                segment = truth.segments[index]
                offsets = truth.offsets(index, mate)
                positions = [truth.places[truth.fragment_offset(mate, q)][2] for q in offsets]
                seen = merge((p, p + 1) for p in positions)
                strand = '-' if segment.reverse != bool(mate) else '+'
                extents = ','.join(f'{segment.contig}:{a}-{b}:{strand}' for a, b in seen)
                stage, origins = region_evidence(segment, seen, mapping['anchors'], witnesses)
                evidence = report['mapq_evidence']
                table.writerow((name, mate + 1, index + 1, verdict, mapq, right, wrong, extents,
                                bam_loci(records, mate, offsets), stage, origins,
                                report['search_limited'], evidence['unresolved_competitor'],
                                *competitor(evidence, witnesses)))
    if truths:
        raise ValueError(f'stage trace missing {len(truths)} truth fragments')


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(required=True, dest='command')
    commands.add_parser('example').add_argument('out', type=Path)
    score = commands.add_parser('score')
    for name in ['fasta', 'panel', 'run']:
        score.add_argument(name, type=Path)
    args = parser.parse_args()
    if args.command == 'example':
        example(args.out)
    else:
        audit(args.fasta, args.panel, args.run, sys.stdout)


if __name__ == '__main__':
    main()
