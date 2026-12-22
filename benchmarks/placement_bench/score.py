#!/usr/bin/env python3
"""Score one run against the truth of a panel, down to single molecule-CpG calls.

  score.py FASTA PANEL RUN --tool citlali|bismark|biscuit [--exhaustive] [-o DIR]

RUN is an output directory of `citlali-bench-diag`, or a tool directory in the layout that
`../compare.py` writes. Every metric is a pair [count, denominator]. `SECTIONS` defines
what each one counts. `--exhaustive` searches the whole reference for rival placements and is
meant for the small reference only.
"""

import argparse
import gzip
import json
import re
import subprocess
import sys
from collections import Counter, defaultdict, namedtuple
from pathlib import Path

from common import Fasta, items, parse_segments, read_bam, read_fastq, revcomp, rows
from oracle import MAX_EDITS, SmallReference, equivalent_shifts, path_cost, truth_places

CLASSES = ('correct', 'microhomology_equivalent', 'indistinguishable_tie', 'separable_wrong', 'wrong_strand',
           'unmapped')
RIGHT = CLASSES[:2]
MAPQ_BINS = ((0, 0), (1, 9), (10, 19), (20, 29), (30, 59), (60, 255))
# A truth segment shorter than this is not expected to be found.
MIN_SEGMENT = 20
# Mates further apart than this were placed as two segments.
MAX_GAP = 2000

SECTIONS = {
    'bases': ('Placement of bases', 'Of the sequenced genomic bases: not adapters, trimmed primers or random inserts. '
              '`unmapped` includes clipped bases. A wrong placement is an `indistinguishable_tie` if it explains '
              'the bases of the true segment with no more edits than the truth, and `separable_wrong` otherwise.'),
    'fragments': ('Placement of fragments', 'The most frequent class among the placed bases of each fragment.'),
    'structure': ('Overlaps and splits', '`false_overlap`: the mates share reference bases although the reads do not '
                  'overlap; of the non-overlapping fragments with both mates placed. `false_split`: of the placed '
                  f'one-segment fragments. `missed_split`: of the placed fragments with two segments of at least '
                  f'{MIN_SEGMENT} observed bases. `inserted_bases_placed`: of the random bases between two segments.'),
    'wrong_by_mapq': ('Separable errors by MAPQ', '`separable_wrong` and `wrong_strand` bases, of all placed bases in '
                      'that MAPQ bin.'),
    'ends_evidence': ('Stage 1: physical ends, evidence', 'How the fragment ends were resolved, of all fragments.'),
    'ends_truth': ('Stage 1: physical ends, truth', 'Fragments by what the reads really show. The denominators are the '
                   'fragments that end inside the reads (`adapter`), whose reads overlap without adapter (`overlap`), '
                   'and whose reads do not meet (`apart`, where leaving the length unresolved is right).'),
    'discovery': ('Stage 2: discovery', f'Truth segments with at least {MIN_SEGMENT} observed bases that have an anchor '
                  'on their locus, strand and comparison. `rival_anchor`: of the fragments with a known rival '
                  'locus. `truth_without_rival`: only the true one of the two was found.'),
    'limits': ('Stage 2: search limits', 'Of all fragments. `limited_*` splits `search_limited` by cause. '
               '`maximal_flank_drop` is not flagged as limited by the mapper. `rescue_eligible`: '
               'a primary anchor could seed a rescue. Causes can overlap.'),
    'words': ('Stage 2: occurrences of the searched words', 'Of all occurrences of the primary and rescue words. '
              '`true_truncation`: never examined. `flank_rejected`: extend worse than the examined ones. '
              '`maximal_flank_dropped`: examined and not kept, because another hit extends further. '
              '`below_minimum_flank`: the part of these with a flank too short to be kept.'),
    'ranking': ('Stage 3: refinement and ranking', 'Best rank of a candidate that covers at least half of each truth '
                'segment, of the fragments with such a segment. `lost_after_discovery`: anchors existed for every '
                'segment, but no such candidate was kept (at most 32, or 128 with the enlarged budget; repeats with '
                'more equal copies end here). `not_discovered`: a segment had no anchor.'),
    'reporting': ('Stage 4: reporting', 'Of the mapped fragments.'),
    'mapq': ('Stage 4: MAPQ', 'Mapped fragments by MAPQ.'),
    'mapq_limited': ('Stage 4: MAPQ of limited searches', 'Mapped fragments with `search_limited`, by MAPQ.'),
    'masked': ('Stage 4: finalizer masks', 'Aligned read bases withheld from calling, of all physical bases of the '
               'mapped fragments.'),
    'acceptance': ('Stage 5: acceptance', 'Raw observations of the quantified fragments by the rule that accepted them.'),
    'routes': ('Stage 5: quantification route', 'Of all fragments.'),
    'calls': ('Molecule CpG calls', 'Of the calls that were made. `variant_site`: the molecule has no CpG there. '
              '`unattributable_partial`: a call merged from the partial rows of several fragments.'),
    'sites': ('True molecule CpGs', 'Of the CpGs covered by a molecule, counted once per molecule. `over_merged`: every '
              'read of the molecule was discarded as the copy of another molecule.'),
    'totals': ('Site totals', 'What remains visible without molecules: `absolute_error` sums |called - true| over M and '
               'U of every site, against the true total. Opposite errors cancel here.'),
    'focus': ('CpGs that a paralog lacks', 'Molecules with a call of the right state at the diverged CpG, of the true M '
              'and U molecules. `beta_bias`: mean over sites of the called minus the true methylation level.'),
    'exhaustive': ('Exhaustive oracle', 'Truth segments, labelled by a search of the whole reference for ungapped '
                   'placements with no more edits than the truth. `unique_*` and `tied_*` are of the segments with '
                   f'that label. `not_evaluated`: an indel, more than {MAX_EDITS} edits, or too few bases per edit. '
                   '`pairwise_tie_unique`: called a tie by comparing two paths, but unique in the search.'),
}

Call = namedtuple('Call', 'name contig position strand state kind', defaults=('complete',))


class Truth:
    """One sequenced fragment: its true path, and the bases that can be scored."""

    def __init__(self, row, reads, fetch):
        self.row, self.reads, self.fetch = row, reads, fetch
        self.name, self.molecule = row['read_name'], row['original_molecule_id']
        self.length, self.trim = int(row['true_fragment_len']), int(row['primer_trim'])
        self.segments = parse_segments(row['segments'])
        self.places = truth_places(self.segments)
        self.scored = [{o for o in range(min(len(read), self.length))
                        if self.trim <= o < self.length - self.trim} for read in reads]
        self.observed = {self.fragment_offset(m, o) for m, offsets in enumerate(self.scored) for o in offsets}
        self.cpgs = {}
        for item in items(row['cpg_truth']):
            contig, position, strand, state = item.rsplit(':', 3)
            self.cpgs[contig, int(position), strand] = state
        self.variants = {(c, int(p), s) for c, p, s in (i.rsplit(':', 2) for i in items(row['variant_cpgs']))}
        self.focus = {(c, int(p), s) for c, p, s in (i.rsplit(':', 2) for i in items(row['focus_cpgs']))}
        self.rivals = []
        for item in items(row['rival_loci']):
            contig, interval, _ = item.rsplit(':', 2)
            self.rivals.append((contig, *map(int, interval.split('-'))))
        self._shifts = None

    def fragment_offset(self, mate, offset):
        return self.length - 1 - offset if mate else offset

    @property
    def shifts(self):
        """Coordinates that are as good as the true one next to a breakpoint."""
        if self._shifts is None:
            bases = ['-'] * self.length
            for mate in reversed(range(len(self.reads))):
                read = revcomp(self.reads[mate]) if mate else self.reads[mate]
                for o in self.scored[mate]:
                    bases[self.fragment_offset(mate, o)] = read[len(read) - 1 - o if mate else o]
            self._shifts = equivalent_shifts(self.fetch, ''.join(bases), self.segments)[0]
        return self._shifts

    def blocks(self, segment, mate):
        """The true blocks of one segment in the coordinates of a read."""
        blocks = self.segments[segment].blocks
        if mate:
            return [b._replace(query=self.length - b.query - b.length, reverse=not b.reverse) for b in blocks]
        return blocks

    def offsets(self, segment, mate):
        return {o for o in self.scored[mate]
                if self.places.get(self.fragment_offset(mate, o), (None,))[0] == segment}

    def extents(self, minimum=MIN_SEGMENT):
        """Observed reference intervals of every segment with enough observed bases."""
        found = defaultdict(list)
        for q in self.observed:
            if q in self.places:
                segment, _, position = self.places[q]
                found[segment].append((position, position + 1))
        return {i: merge(p) for i, p in sorted(found.items()) if len(p) >= minimum}


def merge(intervals):
    merged = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(end, merged[-1][1])
        else:
            merged.append([start, end])
    return merged


def shared(first, second):
    return sum(max(0, min(b, d) - max(a, c)) for a, b in first for c, d in second)


def load_truth(panel, fasta):
    files = [f for f in (panel / 'R1.fastq.gz', panel / 'R2.fastq.gz') if f.exists()]
    reads = defaultdict(list)
    for file in files:
        for name, bases, _ in read_fastq(file):
            reads[name].append(bases)
    return {row['read_name']: Truth(row, reads[row['read_name']], fasta.fetch) for row in rows(panel / 'truth.tsv.gz')}


# ---- Placement -----------------------------------------------------------------------


def place_bases(truth, alignments):
    """Class, MAPQ and record of every scored genomic base, and the placed inserted bases."""
    placed = {}
    for index, a in enumerate(sorted(alignments, key=lambda a: a.supplementary)):
        for b in a.blocks:
            for i in range(b.length):
                key = a.mate - 1, b.query + i
                if key not in placed:
                    position = b.start + (b.length - 1 - i if b.reverse else i)
                    placed[key] = b.contig, position, b.reverse != (a.mate == 2), a.chemistry, a.mapq, index
    alignments = sorted(alignments, key=lambda a: a.supplementary)
    result, wrong, right, inserted = {}, defaultdict(list), defaultdict(list), [0, 0]
    for mate, offsets in enumerate(truth.scored):
        for o in offsets:
            q, found = truth.fragment_offset(mate, o), placed.get((mate, o))
            if q not in truth.places:
                inserted[0] += found is not None
                inserted[1] += 1
                continue
            index, contig, position = truth.places[q]
            segment = truth.segments[index]
            if found is None:
                result[mate, o] = 'unmapped', None
                continue
            at, reverse, chemistry, mapq, record = found[:2], *found[2:]
            same_strand = reverse == segment.reverse and chemistry in (None, segment.chemistry)
            if at == (contig, position) and same_strand:
                label = 'correct'
                right[index, mate].append(position)
            elif any((*at, reverse) == s[:3] and chemistry in (None, s[3]) for s in truth.shifts.get(q, ())):
                label = 'microhomology_equivalent'
            elif not same_strand and at[0] == contig and segment.start <= at[1] < segment.end:
                label = 'wrong_strand'
            else:
                label = None
                wrong[index].append((mate, o, record, at))
            result[mate, o] = label, mapq
    shares = defaultdict(Counter)
    for mate, o in result:
        if (mate, o) in placed:
            shares[placed[mate, o][5]][truth.places[truth.fragment_offset(mate, o)][0]] += 1
    home = {record: segments.most_common(1)[0][0] for record, segments in shares.items()}

    def explained_by(record, index, mate):
        """Offsets of a segment that a record must explain. Others may explain the rest of them.

        A record that runs a few bases past a junction answers for those bases alone.
        """
        for o in truth.offsets(index, mate):
            owner = placed[mate, o][5] if (mate, o) in placed else None
            if owner == record or home[record] == index and (
                    owner is None or home[owner] == index and result[mate, o][0] not in RIGHT):
                yield o

    for index, bases in wrong.items():
        # Records near each other are one placement: either mate may tell two copies apart.
        groups = []
        for record in sorted({r for _, _, r, _ in bases}):
            found = [x for x in bases if x[2] == record]
            contig, position = found[0][3]
            group = next((g for g in groups if g[0] == contig and abs(g[1] - position) <= MAX_GAP), None)
            if group is None:
                groups.append(group := (contig, position, []))
            group[2].extend(found)
        for contig, position, found in groups:
            separable, reported, true = False, 0, 0
            for mate, record in {(m, r) for m, _, r, _ in found}:
                offsets = set(explained_by(record, index, mate))
                read, chemistry = truth.reads[mate], alignments[record].chemistry or 'DNA'
                reported += path_cost(truth.fetch, read, alignments[record].blocks, offsets, chemistry)
                true += path_cost(truth.fetch, read, truth.blocks(index, mate), offsets)
                anchor = right.get((index, 1 - mate))
                separable |= bool(anchor) and (contig != truth.segments[index].contig
                                               or abs(position - anchor[0]) > MAX_GAP)
            label = 'separable_wrong' if separable or reported > true else 'indistinguishable_tie'
            for mate, o, _, _ in found:
                result[mate, o] = label, result[mate, o][1]
    return result, inserted


def structure(truth, alignments):
    """Whether the mates share reference bases, and whether several segments were reported."""
    covered = [set(), set()]
    for a in alignments:
        for b in a.blocks:
            covered[a.mate - 1].update((b.contig, p) for p in range(b.start, b.start + b.length))
    spans = [(b.contig, a.mate - 1, b.reverse != (a.mate == 2), b.start) for a in alignments for b in a.blocks]
    split = any(a.supplementary for a in alignments) or len({(c, r) for c, _, r, _ in spans}) > 1
    split = split or (bool(spans) and max(s[3] for s in spans) - min(s[3] for s in spans) > MAX_GAP)
    return all(covered), bool(covered[0] & covered[1]), split


def mapq_bin(mapq):
    low, high = next(b for b in MAPQ_BINS if b[0] <= mapq <= b[1])
    return str(low) if low == high or low == 60 else f'{low}-{high}'


BIN_NAMES = tuple(mapq_bin(low) for low, _ in MAPQ_BINS)


def table(counts, names, denominator):
    return {name: [counts[name], denominator] for name in names}


def score_placement(truths, alignments):
    """Base and fragment metrics, plus {name: (class, {(segment): class}, MAPQ)} for the later stages."""
    bases, fragments, by_mapq = Counter(), Counter(), Counter()
    shape, shape_of, inserted, details = Counter(), Counter(), [0, 0], {}
    for name, truth in truths.items():
        records = [a for a in alignments.get(name, ()) if not a.secondary]
        result, extra = place_bases(truth, records)
        inserted = [a + b for a, b in zip(inserted, extra)]
        counts, segments = Counter(), defaultdict(Counter)
        for (mate, o), (label, mapq) in result.items():
            counts[label] += 1
            segments[truth.places[truth.fragment_offset(mate, o)][0]][label] += 1
            if mapq is not None:
                by_mapq[mapq_bin(mapq), label] += 1
        bases += counts

        def majority(counts):
            return max(CLASSES, key=lambda c: (counts[c] if c != 'unmapped' else 0.5, -CLASSES.index(c)))

        label = majority(counts)
        fragments[label] += 1
        mapq = min((a.mapq for a in records), default=None)
        details[name] = label, {i: majority(c) for i, c in segments.items()}, mapq
        both, overlap, split = structure(truth, records)
        if both and truth.length >= sum(map(len, truth.reads)):
            shape_of['false_overlap'] += 1
            shape['false_overlap'] += overlap
        if records and len(truth.segments) == 1:
            shape_of['false_split'] += 1
            shape['false_split'] += split
        elif records and len(truth.extents()) > 1:
            shape_of['missed_split'] += 1
            shape['missed_split'] += not split
    placed = {b: sum(by_mapq[b, c] for c in CLASSES) for b in BIN_NAMES}
    return {
        'bases': table(bases, CLASSES, bases.total()),
        'fragments': table(fragments, CLASSES, len(truths)),
        'structure': {k: [shape[k], shape_of[k]] for k in ('false_overlap', 'false_split', 'missed_split')}
        | {'inserted_bases_placed': inserted},
        'wrong_by_mapq': {f'MAPQ {b}': [by_mapq[b, 'separable_wrong'] + by_mapq[b, 'wrong_strand'], placed[b]]
                          for b in BIN_NAMES},
    }, details


def score_exhaustive(truths, details, reference):
    """Label truth segments as unique or tied without any aligner, and compare."""
    counts, labels = Counter(), Counter()
    names = ('unique_right', 'unique_wrong', 'unique_wrong_mapq20', 'unique_unmapped',
             'tied_right', 'tied_mapq20', 'pairwise_tie_unique')
    for name, truth in truths.items():
        for index in truth.extents():
            queries, cost, gapped = [], 0, False
            for mate, read in enumerate(truth.reads):
                offsets = truth.offsets(index, mate)
                if not offsets:
                    continue
                first, end = min(offsets), max(offsets) + 1
                blocks = truth.blocks(index, mate)
                gapped |= not any(b.query <= first and end <= b.query + b.length for b in blocks)
                cost += path_cost(truth.fetch, read, blocks, offsets)
                queries.append((truth.length - end, revcomp(read[first:end])) if mate else (first, read[first:end]))
            shortest = min(len(b) for _, b in queries)
            if gapped or cost > MAX_EDITS or shortest < 8 * (cost + 1) or max(b.count('N') for _, b in queries) > 1:
                labels['not_evaluated'] += 1
                continue
            segment = truth.segments[index]
            rivals = [r for r in reference.rivals(queries, truth.row['mode'], cost)
                      if not (r[0] == segment.contig and segment.start - 50 <= r[1] < segment.end + 50
                              and r[2:4] == (segment.reverse, segment.chemistry))]
            label, mapq = details[name][1].get(index, 'unmapped'), details[name][2]
            kind = 'tied' if rivals else 'unique'
            labels[kind] += 1
            confident = mapq is not None and mapq >= 20
            if label in RIGHT:
                counts[f'{kind}_right'] += 1
            elif label == 'unmapped':
                counts[f'{kind}_unmapped'] += 1
            else:
                counts[f'{kind}_wrong'] += 1
                counts[f'{kind}_wrong_mapq20'] += confident
            counts[f'{kind}_mapq20'] += confident
            counts['pairwise_tie_unique'] += kind == 'unique' and label == 'indistinguishable_tie'
    total = labels.total()
    return {'exhaustive': {k: [labels[k], total] for k in ('unique', 'tied', 'not_evaluated')}
            | {k: [counts[k], labels['tied' if k.startswith('tied') else 'unique']] for k in names}}


# ---- Stages of CITLALI ------------------------------------------------------------------


def overlaps(item, contig, start, end):
    first = item.get('support_reference_start', item.get('start'))
    last = item.get('support_reference_end', item.get('end'))
    return item['contig'] == contig and first < end and start < last


def on_segment(item, segment, intervals):
    return (any(overlaps(item, segment.contig, *i) for i in intervals) and (item['orientation'] == '-') == segment.reverse
            and item['comparison'] == segment.chemistry)


def truth_rank(truth, extents, placement):
    """(rank, tied with the best) of the first candidate that follows the truth."""
    if not placement or not placement['witnesses']:
        return None
    best = placement['witnesses'][0]['score']
    for rank, witness in enumerate(placement['witnesses'], 1):
        if all(shared(seen, merge([(c['start'], c['end']) for c in witness['components']
                                   if on_segment(c, truth.segments[i], seen)])) * 2 >= sum(e - s for s, e in seen)
               for i, seen in extents.items()):
            return rank, witness['score'] == best
    return None


def score_stages(truths, trace, details):
    ends, shown, shown_of = Counter(), Counter(), Counter()
    found, found_of, limits, ranks = Counter(), Counter(), Counter(), Counter()
    searched = Counter()
    reports, mapqs, limited_mapqs, masks, atoms = Counter(), Counter(), Counter(), Counter(), 0
    acceptance, routes, ranked, mapped = Counter(), Counter(), 0, 0
    for fragment in trace:
        truth, mapping, report = truths[fragment['name']], fragment['mapping'], fragment['report']
        # 1. Physical ends.
        resolution, length = report['physical_resolution'], report['fragment_length']
        ends[resolution] += 1
        ends['conflict'] += report['overlap_adapter_conflict']
        sizes = [len(read) for read in truth.reads]
        relation = ('adapter' if truth.length < max(sizes) else
                    'overlap' if len(sizes) == 2 and truth.length < sum(sizes) else 'apart')
        shown_of[relation] += 1
        right = length == truth.length
        shown[relation, 'right_length' if right else 'unresolved' if length is None else 'wrong_length'] += 1
        # 2. Discovery.
        extents, anchors, complete = truth.extents(), mapping['anchors'], True
        for i, seen in extents.items():
            origins = {a['origin'] for a in anchors if on_segment(a, truth.segments[i], seen)}
            found_of['segments'] += 1
            found['truth_primary'] += 'primary' in origins
            found['truth_only_by_rescue'] += 'rescue' in origins and 'primary' not in origins
            found['truth_only_injected'] += origins == {'injected'}
            found['truth_missing'] += not origins
            complete &= bool(origins)
        if truth.rivals and extents:
            rival = any(overlaps(a, *r) for a in anchors for r in truth.rivals)
            found_of['rivals'] += 1
            found['rival_anchor'] += rival
            found['truth_without_rival'] += complete and not rival
        words = [mapping['primary_words'], mapping['rescue_words']]
        for w in words:
            searched.update(w)
        truncated, rejected = (any(w[k] for w in words) for k in ('true_truncation_occurrences',
                                                                  'flank_rejected_occurrences'))
        limits['search_limited'] += report['search_limited']
        limits['limited_true_truncation'] += truncated
        limits['limited_flank_rejection_only'] += rejected and not truncated
        limits['limited_anchor_budget'] += report['anchor_budget_reached'] or mapping['seed_limit_reached']
        limits['maximal_flank_drop'] += any(w['maximal_flank_dropped_hits'] for w in words)
        limits['rescue_eligible'] += mapping['rescue']['eligible_primary_anchors'] > 0
        limits['rescue_ran'] += mapping['rescue']['ran']
        limits['rescue_truncated'] += mapping['rescue']['truncated']
        limits['rescue_added_anchors'] += mapping['rescue']['anchors_added'] > 0
        # 3. Ranking.
        if extents:
            ranked += 1
            rank = truth_rank(truth, extents, mapping['placement'])
            if rank:
                ranks['top_1' if rank[0] == 1 else 'tied_with_top_1' if rank[1]
                      else 'top_2_to_32' if rank[0] <= 32 else 'below_32'] += 1
            else:
                ranks['lost_after_discovery' if complete else 'not_discovered'] += 1
        # 4. Reporting.
        if report['mapped']:
            mapped += 1
            evidence = report['mapq_evidence'] or {}
            components = (mapping['placement'] or {}).get('components', ())
            reports['equal_best_distinct_identity'] += report['equal_best_distinct_identity']
            reports['periodic_competitor'] += any(c['periodic_competitor'] for c in components)
            reports['unresolved_competitor'] += any(c['unresolved_competitor'] for c in components)
            reports['competitor_absent_censored'] += bool(evidence.get('competitor_absent_censored'))
            wrong = details[truth.name][0] in ('separable_wrong', 'wrong_strand')
            reports['separable_wrong_mapq20'] += wrong and report['mapq'] >= 20
            mapqs[mapq_bin(report['mapq'])] += 1
            if report['search_limited']:
                limited_mapqs[mapq_bin(report['mapq'])] += 1
            masks.update(mapping['masked_atoms'])
            atoms += evidence.get('physical_atoms', 0)
        # 5. Quantification.
        acceptance.update(fragment['quantification']['acceptance'] or {})
        routes[fragment['quantification']['route'] or 'none'] += 1
    total = len(truths)
    result = {
        'ends_evidence': table(ends, ('direct_overlap', 'adapter_supported', 'reference_supported', 'single_end',
                                      'unresolved', 'conflict'), total),
        'ends_truth': {f'{r}_{k}': [shown[r, k], shown_of[r]] for r in ('adapter', 'overlap', 'apart')
                       for k in ('right_length', 'wrong_length', 'unresolved')},
        'discovery': table(found, ('truth_primary', 'truth_only_by_rescue', 'truth_only_injected', 'truth_missing'),
                           found_of['segments'])
        | table(found, ('rival_anchor', 'truth_without_rival'), found_of['rivals']),
        'limits': table(limits, ('search_limited', 'limited_true_truncation', 'limited_flank_rejection_only',
                                 'limited_anchor_budget', 'maximal_flank_drop', 'rescue_eligible', 'rescue_ran',
                                 'rescue_truncated', 'rescue_added_anchors'), total),
        'words': {name: [searched[key], searched['occurrences']] for name, key in (
            ('true_truncation', 'true_truncation_occurrences'), ('flank_rejected', 'flank_rejected_occurrences'),
            ('maximal_flank_dropped', 'maximal_flank_dropped_hits'),
            ('below_minimum_flank', 'below_minimum_flank_hits'))},
        'ranking': table(ranks, ('top_1', 'tied_with_top_1', 'top_2_to_32', 'below_32', 'lost_after_discovery',
                                 'not_discovered'), ranked),
        'reporting': table(reports, ('equal_best_distinct_identity', 'periodic_competitor', 'unresolved_competitor',
                                     'competitor_absent_censored', 'separable_wrong_mapq20'), mapped),
        'mapq': {f'MAPQ {b}': [mapqs[b], mapped] for b in BIN_NAMES},
        'mapq_limited': {f'MAPQ {b}': [limited_mapqs[b], limited_mapqs.total()] for b in BIN_NAMES},
        'masked': table(masks, ('unconverted_edge', 'microhomology_shift', 'uncertain_extension', 'unanchored_tail'),
                        atoms),
        'routes': table(routes, ('complete', 'partial', 'unavailable', 'none'), total),
    }
    if acceptance:
        result['acceptance'] = table(acceptance, ('mapq_ge_20', 'shared_range_exception', 'tied_single_source_exception',
                                                  'rejected', 'without_coordinate'), acceptance.total())
    return result


# ---- Molecule CpG calls -----------------------------------------------------------------


def score_calls(truths, calls, discarded):
    """Compare calls to true molecule CpGs. `discarded` maps a read to the read that replaced it, or None."""
    truth, variants, focus, reads = {}, set(), set(), defaultdict(list)
    for t in truths.values():
        reads[t.molecule].append(t.name)
        truth.update({(t.molecule, *site): state for site, state in t.cpgs.items()})
        variants.update((t.molecule, *site) for site in t.variants)
        focus.update((t.molecule, *site) for site in t.focus)

    made, merged, partition = defaultdict(list), Counter(), Counter()
    called_totals = Counter()
    for call in calls:
        site = call.contig, call.position, call.strand
        called_totals[site, call.state] += 1
        if call.kind == 'unattributable':
            partition['unattributable_partial'] += 1
            merged[site] += 1
        else:
            made[truths[call.name].molecule, *site].append(call.state)

    outcome = Counter()
    state_of = {}
    for key, states in made.items():
        if key in truth:
            state_of[key] = 'correct' if truth[key] in states else 'wrong_state'
            partition[state_of[key]] += 1
            partition['duplicate_double_count'] += len(states) - 1
        else:
            partition['variant_site' if key in variants else 'wrong_locus'] += len(states)

    def over_merged(molecule):
        """No read of the molecule stands for itself, and one was given to another molecule."""
        given_away = False
        for name in reads[molecule]:
            if name in discarded:
                other = discarded[name]
                given_away |= other is None or truths[other].molecule != molecule
            elif name in used:
                return False
        return given_away

    used = {call.name for call in calls}
    lost = {}
    for key in truth:
        if key not in state_of:
            if key[0] not in lost:
                lost[key[0]] = over_merged(key[0])
            if lost[key[0]]:
                state_of[key] = 'over_merged'
            elif merged[key[1:]] > 0:
                merged[key[1:]] -= 1
                state_of[key] = 'unattributable_partial'
            else:
                state_of[key] = 'no_call_or_lost'
        outcome[state_of[key]] += 1

    true_totals = Counter((key[1:], state) for key, state in truth.items())
    result = {
        'calls': table(partition, ('correct', 'wrong_state', 'wrong_locus', 'variant_site', 'duplicate_double_count',
                                   'unattributable_partial'), partition.total()),
        'sites': table(outcome, ('correct', 'wrong_state', 'over_merged', 'unattributable_partial', 'no_call_or_lost'),
                       len(truth)),
        'totals': site_totals(true_totals, called_totals),
    }
    if focus:
        states = {s: [k for k in focus if truth.get(k) == s] for s in 'MU'}
        sites = {k[1:] for k in focus}
        bias = []
        for site in sites:
            (m, u), (tm, tu) = ([c[site, s] for s in 'MU'] for c in (called_totals, true_totals))
            if m + u and tm + tu:
                bias.append(m / (m + u) - tm / (tm + tu))
        result['focus'] = {f'{s}_recovered': [sum(state_of[k] == 'correct' for k in keys), len(keys)]
                           for s, keys in states.items()}
        result['focus'] |= {'sites_called': [len(bias), len(sites)],
                            'beta_bias': round(sum(bias) / len(bias), 4) if bias else None}
    return result


def site_totals(true, called):
    keys = true.keys() | called.keys()
    return {'absolute_error': [sum(abs(true[k] - called[k]) for k in keys), true.total()],
            'M_called_over_true': [sum(n for (_, s), n in called.items() if s == 'M'),
                                   sum(n for (_, s), n in true.items() if s == 'M')],
            'U_called_over_true': [sum(n for (_, s), n in called.items() if s == 'U'),
                                   sum(n for (_, s), n in true.items() if s == 'U')]}


# ---- Outputs of the tools -----------------------------------------------------------------


def group_alignments(paths, truths=None):
    found = defaultdict(list)
    for path in paths:
        for a in read_bam(path):
            found[a.name].append(relocate(a, truths[a.name].reads) if truths else a)
    return found


def relocate(a, reads):
    """Express a record in its original read.

    Trimming shifts offsets. Bismark swaps mate and strand flags for the complementary strands,
    and BISCUIT gets the mates of PBAT libraries swapped. The sequence settles all of it.
    """
    size = len(a.bases)
    for reverse in (a.reverse, not a.reverse):
        shown = revcomp(a.bases) if reverse else a.bases
        for mate, read in enumerate(reads, 1):
            first = read.find(shown)
            if first >= 0:
                blocks = [b._replace(query=first + (b.query if reverse == a.reverse else size - b.query - b.length),
                                     reverse=reverse) for b in a.blocks]
                return a._replace(mate=mate, reverse=reverse, blocks=blocks)
    raise ValueError(f'{a.name}: the record is not a part of its read')


def read_citlali(run):
    """Alignments, calls, discarded reads and the stage trace of a `citlali-bench-diag` run."""
    with gzip.open(run / 'stage_trace.jsonl.gz', 'rt') as lines:
        trace = [json.loads(line) for line in lines]
    names = {t['ordinal']: t['name'] for t in trace}
    discarded = {t['name']: names[t['quantification']['duplicate_of']] for t in trace
                 if t['quantification']['duplicate_of'] is not None}
    path, calls = run / 'molecule_cpg_calls.tsv.gz', None
    if path.exists():
        calls = [Call(r['read_name'], r['contig'], int(r['pos_0based']), r['strand'], r['state'], r['attribution_kind'])
                 for r in rows(path)]
    return group_alignments([run / 'alignments.bam']), calls, discarded, trace


def bismark_calls(paths):
    """Calls of `CpG_{OT,OB,CTOT,CTOB}_*.txt.gz`. The file name holds the strand."""
    for path in paths:
        strand = '+' if re.match(r'CpG_(CT)?OT_', Path(path).name) else '-'
        with gzip.open(path, 'rt') as lines:
            for line in lines:
                fields = line.rstrip('\n').split('\t')
                if len(fields) == 5:
                    name, _, contig, position, letter = fields
                    yield Call(re.sub(r'/[12]$', '', name), contig, int(position) - 1, strand,
                               'M' if letter == 'Z' else 'U')


def read_bismark(run, truths):
    kept = group_alignments(sorted(run.glob('*/dedup.deduplicated.bam')), truths)
    everything = [p for p in sorted(run.glob('*/*.bam')) if p.name != 'dedup.deduplicated.bam']
    if not everything:
        raise FileNotFoundError(f'no Bismark BAM in {run}')
    discarded = {a.name: None for path in everything for a in read_bam(path) if a.name not in kept}
    return group_alignments(everything, truths), list(bismark_calls(sorted(run.glob('*/CpG_*.txt.gz')))), discarded


def epibed_calls(path, reference_strand):
    """Calls of a BISCUIT epiBED. In the run-length CG string only an insertion uses no reference base."""
    with open(path) as lines:
        for line in lines:
            contig, start, _, name, _, strand, cg = line.rstrip('\n').split('\t')[:7]
            position = int(start)
            for letter, count in re.findall(r'([A-Za-z.])(\d*)', cg):
                count = int(count or 1)
                if letter in 'MU':
                    for p in range(position, position + count):
                        yield Call(re.sub(r'/[12]$', '', name), contig, p, reference_strand(contig, p), letter)
                position += 0 if letter == 'i' else count


def pileup_totals(path, reference_strand):
    totals = Counter()
    with open(path) as lines:
        for line in lines:
            fields = line.split('\t')
            site = fields[0], int(fields[1]), reference_strand(fields[0], int(fields[1]))
            totals.update({(site, s): int(n) for s, n in zip('MU', fields[4:6]) if int(n)})
    return totals


def make_epibed(run, fasta, pbat):
    """Extract the epiBED with the filters that `../compare.py` gives to `biscuit pileup`."""
    snps, out = run / 'snp.bed', run / 'epiread.bed'
    with open(snps, 'w') as target:
        subprocess.run(['biscuit', 'vcf2bed', '-t', 'snp', run / 'calls.vcf'], stdout=target, check=True)
    subprocess.run(['biscuit', 'epiread', '-@', '2', '-5', '0', '-3', '0', *(['-p'] if pbat else []), '-B', snps,
                    '-o', out, fasta.path, run / 'marked.bam'], check=True)
    return out


def read_biscuit(run, truths, fasta):
    """Molecule calls are used only if they add up to the site totals of `biscuit pileup`."""
    def strand(contig, position):
        return '+' if fasta.fetch(contig, position, position + 1) == 'C' else '-'

    alignments = group_alignments([run / 'marked.bam'], truths)
    epibed = run / 'epiread.bed'
    if not epibed.exists():
        make_epibed(run, fasta, next(iter(truths.values())).row['mode'] == 'pbat')
    calls, totals = list(epibed_calls(epibed, strand)), pileup_totals(run / 'calls.bed', strand)
    sums = Counter(((c.contig, c.position, c.strand), c.state) for c in calls)
    difference = sum(abs(sums[k] - totals[k]) for k in sums.keys() | totals.keys())
    discarded = {name: None for name, records in alignments.items() if all(a.duplicate for a in records)}
    return alignments, calls, discarded, totals, difference


def evaluate(fasta, panel, tool, run, exhaustive=None):
    """All sections for one run. `exhaustive` is a SmallReference or None."""
    truths = load_truth(Path(panel), fasta)
    run, trace, notes = Path(run), None, []
    if tool == 'citlali':
        alignments, calls, discarded, trace = read_citlali(run)
    elif tool == 'bismark':
        alignments, calls, discarded = read_bismark(run, truths)
    else:
        alignments, calls, discarded, totals, difference = read_biscuit(run, truths, fasta)
        if difference:
            notes.append(f'epiBED and pileup totals differ by {difference} calls of {totals.total()}: '
                         'no molecule-level comparison')
            calls = None
    result, details = score_placement(truths, alignments)
    if exhaustive:
        result |= score_exhaustive(truths, details, exhaustive)
    if trace is not None:
        result |= score_stages(truths, trace, details)
    if calls is not None and any(t.row['mode'] != 'dna' for t in truths.values()):
        result |= score_calls(truths, calls, discarded)
    elif notes:
        molecules = {(t.molecule, *site): state for t in truths.values() for site, state in t.cpgs.items()}
        result['totals'] = site_totals(Counter((k[1:], s) for k, s in molecules.items()), totals)
    if notes:
        result['notes'] = notes
    return {name: result[name] for name in (*SECTIONS, 'notes') if name in result}


def cell(value):
    if isinstance(value, list):
        n, d = value
        return f'{n:,} / {d:,}' + (f' ({n / d:.2%})' if d else '')
    return '-' if value is None else f'{value:+.4f}'


def markdown(results):
    """One table per section, with a row for each entry of {row label: evaluation}."""
    lines = []
    for section, (title, definition) in SECTIONS.items():
        shown = {label: r[section] for label, r in results.items() if section in r}
        if not shown:
            continue
        columns = list(dict.fromkeys(c for metrics in shown.values() for c in metrics))
        lines += [f'### {title}', '', definition, '', '| Run | ' + ' | '.join(f'`{c}`' for c in columns) + ' |',
                  '| --- |' + ' ---: |' * len(columns)]
        lines += [f'| {label} | ' + ' | '.join(cell(m.get(c)) for c in columns) + ' |' for label, m in shown.items()]
        lines.append('')
    for label, r in results.items():
        lines += [f'- {label}: {note}' for note in r.get('notes', ())]
    return '\n'.join(lines).rstrip() + '\n'


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('fasta', type=Path, help='uncompressed reference')
    parser.add_argument('panel', type=Path, help='directory written by generate.py')
    parser.add_argument('run', type=Path)
    parser.add_argument('--tool', choices=('citlali', 'bismark', 'biscuit'), default='citlali')
    parser.add_argument('--exhaustive', action='store_true', help='small reference only')
    parser.add_argument('-o', '--out', type=Path, help='write score.json and score.md here')
    args = parser.parse_args()
    fasta = Fasta(args.fasta)
    result = evaluate(fasta, args.panel, args.tool, args.run, SmallReference(fasta) if args.exhaustive else None)
    report = markdown({f'{args.panel.name}, {args.tool}': result})
    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
        (args.out / 'score.json').write_text(json.dumps(result, indent=1) + '\n')
        (args.out / 'score.md').write_text(report)
    sys.stdout.write(report)


if __name__ == '__main__':
    main()
