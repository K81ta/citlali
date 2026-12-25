#!/usr/bin/env python3
"""Score one run against the truth of a panel, down to single molecule-CpG calls.

  score.py FASTA PANEL RUN --tool citlali|bismark|biscuit [--exhaustive] [-o DIR]

RUN is an output directory of `citlali-bench-diag`, or a tool directory in the layout that
`../compare.py` writes. Every metric is a pair [count, denominator]. `SECTIONS` defines
what each one counts. `--exhaustive` searches the whole reference for rival placements and is
meant for the small reference only. With -o, wrong-mapq20.tsv lists wrong mate/source units
from uninjected CITLALI runs, including enlarged-budget runs (header only for other inputs).
Genomic spans of the affected bases are 0-based half-open, with contig and read strand. Signed
displacements are reported minus true reference coordinates, or '.' for incompatible frames.
"""

import argparse
import csv
import gzip
import json
import re
import subprocess
import sys
from collections import Counter, defaultdict, namedtuple
from pathlib import Path

from common import Fasta, items, parse_segments, read_bam, read_fastq, revcomp, rows
from oracle import MAX_EDITS, SmallReference, equivalent_shifts, path_cost, truth_places

CLASSES = ('correct', 'microhomology_equivalent', 'equal_cost_alt', 'lower_cost_alt', 'separable_wrong',
           'wrong_strand', 'unmapped')
RIGHT, ALT, WRONG = CLASSES[:2], CLASSES[2:4], CLASSES[4:6]
OUTCOMES = ('complete_correct', 'partial_recovery', 'any_tie_no_wrong', 'any_wrong', 'all_unmapped')
ORACLE_CLASSES = ('unique', 'tied', 'better_alt')
MAPQ_BINS = ((0, 0), (1, 9), (10, 19), (20, 29), (30, 59), (60, 255))
# A truth segment shorter than this is not expected to be found.
MIN_SEGMENT = 20
# Mates further apart than this were placed as two segments.
MAX_GAP = 2000

SECTIONS = {
    'bases': (
        'Placement of bases',
        'Of the sequenced genomic bases: not adapters, trimmed primers or random inserts. `unmapped` includes '
        'clipped bases. The reported path is compared with the true path alone: it needs as many edits '
        '(`equal_cost_alt`), fewer (`lower_cost_alt`), or more (`separable_wrong`). A copy far from a correctly '
        'placed mate is also `separable_wrong`. This is a pairwise comparison, not a genome-wide proof of '
        'ambiguity.'),
    'fragments': (
        'Placement of fragments',
        'A unit is the part of one true segment that one mate reads. One `separable_wrong` or `wrong_strand` base '
        'makes the unit wrong. Without one, an alternative base makes it a tie. Otherwise it is right if any base '
        'is placed. `any_wrong`: a unit is wrong. `any_tie_no_wrong`: none is wrong and one is a tie. '
        '`complete_correct`: every genomic base of every unit is right. `partial_recovery`: only right bases, but '
        'some are clipped or unmapped. These and `all_unmapped` add up to all fragments. '
        '`all_units_touched_right` is a separate count: every unit is right, however much of it is clipped.'),
    'units': (
        'Placement of mate/source units',
        'Class of each unit, as defined above, of all units. `alt_beside_right`: the alternative '
        'units with other bases at the truth. The read was split, and only the misplaced piece is compared: the '
        'junction itself is not charged, so these are not evidence of ambiguity. `wrong_under_10_bases`: the wrong '
        'units with fewer than 10 wrong bases, mostly beside an indel or a junction. `right_clipped`: right units '
        'with a clipped base. `right_mostly_clipped`: the part of these with under half of their bases placed.'),
    'units_by_mapq': (
        'Wrong units by MAPQ',
        'Wrong units, of the units with a placed base in that MAPQ bin. A unit has the MAPQ of its own record: '
        'the wrong one if it is wrong, else the one with most of its bases. `wrong_at_mapq20` pools every unit '
        'with MAPQ 20 or more.'),
    'wrong_loci_at_mapq20': (
        'Which locus was reported for wrong units at MAPQ ≥ 20?',
        'Of all admitted mate/source units, as in `wrong_at_mapq20`. A wrong record disjoint from the '
        'observed true interval can be at a `different_locus`, including on the same contig. An extension '
        'of the same record across a split can be a wrong breakpoint instead; it is ambiguous. '
        '`local_alignment` requires the same contig, strand and chemistry and containment in the true range '
        'of the reported offsets, or a right base on that record with all its spans touching the true interval. '
        'Uncertain overlaps and mixed or incompatible assignments are `ambiguous_locus`. The classes sum to the '
        'existing high-MAPQ wrong-unit count; there is no distance cutoff. See `wrong-mapq20.tsv` for individual cases.'),
    **{f'wrong_locus_search_evidence_{scope}': (
        f'Retained search evidence for {label} different-locus errors at MAPQ ≥ 20',
        'Of the different-locus units in this scope. A whole-read error covers all BAM-placed scored genomic '
        'bases of that mate in one offending unit; clipped bases do not affect this split. A retained true span covers at least '
        'half the affected true coordinates on the same mate. An anchor supports a region, not a mate assignment. '
        'A missing retained span does not distinguish never discovered from dropped earlier.')
        for scope, label in (('whole_read', 'whole-read'), ('partial_read', 'partial-read'))},
    **{f'wrong_locus_competitor_evidence_{scope}': (
        f'Best fragment competitor for {label} different-locus errors',
        'Of the different-locus units in this scope. For each offending mate/source BAM record, compare its '
        'aligned reference interval with where score-matched retained witnesses put the same raw interval. '
        'If fewer than half of the raw offsets are covered, count the interval as unplaced. Otherwise at least '
        'half of the BAM reference interval is needed to count as the same locus. If even the outer bound falls '
        'short, the locus is different; if only the outer bound reaches half, it is unknown. Mixed means '
        'records or witnesses disagree. Bounds use the affine gap band and express spans, not individual alignments. '
        '`search_limited` is fragment-wide and can overlap other classes.')
        for scope, label in (('whole_read', 'whole-read'), ('partial_read', 'partial-read'))},
    'fragments_majority': (
        'Fragments by majority of bases (auxiliary)',
        'The most frequent class among the placed bases. This hides a wrong or unmapped mate behind a correct '
        'one.'),
    'structure': (
        'Overlaps and splits',
        '`false_overlap`: the mates share reference bases although the reads do not overlap; of the '
        'non-overlapping fragments with both mates placed. `false_split`: of the placed one-segment fragments. '
        f'`missed_split`: of the placed fragments with two segments of at least {MIN_SEGMENT} observed bases. '
        '`inserted_bases_placed`: of the random bases between two segments.'),
    'wrong_by_mapq': (
        'Wrong bases by MAPQ',
        '`separable_wrong` and `wrong_strand` bases, of all placed bases in that MAPQ bin.'),
    'ends_evidence': (
        'Stage 1: physical ends, evidence',
        'How the fragment ends were resolved, of all fragments.'),
    'ends_truth': (
        'Stage 1: physical ends, truth',
        'Fragments by what the reads really show. The denominators are the fragments that end inside the reads '
        '(`adapter`), whose reads overlap without adapter (`overlap`), and whose reads do not meet (`apart`, '
        'where leaving the length unresolved is right).'),
    'discovery': (
        'Stage 2: discovery',
        f'Truth segments with at least {MIN_SEGMENT} observed bases, by the anchors on their locus, strand and '
        'comparison. `natural_missing`: no primary or rescue anchor. `truth_only_injected`: the part of these '
        'that `--inject-truth` supplied after discovery. `post_injection_missing`: the rest, in runs with '
        'injection. `rival_anchor`: of the fragments with a known rival locus. `truth_without_rival`: only the '
        'true one of the two was found.'),
    'limits': (
        'Stage 2: search limits',
        'Of all fragments. `search_limited` is the limit flag used for the reported placement. The cause counts '
        'cover both searches if an overlap was checked against the separated mates, including the losing search. '
        '`limited_anchor_budget` counts a seed or anchor budget reached in either search. `maximal_flank_drop` is not flagged as '
        'limited by the mapper. `rescue_added_anchors`: a mate was searched beside the other one, and anchors '
        'were added. Causes can overlap.'),
    'words': (
        'Stage 2: occurrences of the searched words',
        'Of all occurrences of the searched words. `true_truncation`: never examined. `flank_rejected`: '
        'ruled out by the right flank, not a search limit. `maximal_flank_dropped`: examined but below the best or minimum '
        'flank score. `below_minimum_flank`: the part of these below the minimum flank score.'),
    'ranking': (
        'Stage 3: refinement and ranking',
        'Best rank of a candidate that covers at least half of each truth segment, of the fragments with such a '
        'segment. `lost_after_discovery`: anchors existed for every segment, but no such candidate was kept (at '
        'most 32, or 128 with the enlarged budget; repeats with more equal copies end here). `not_discovered`: a '
        'segment had no anchor, not even an injected one.'),
    'reporting': ('Stage 4: reporting', 'Of the mapped fragments.'),
    'mapq': ('Stage 4: MAPQ', 'Selected genomic sources by their own MAPQ, as in the BAM.'),
    'mapq_limited': ('Stage 4: MAPQ of limited searches', 'Sources of fragments with `search_limited`, by MAPQ.'),
    'masked': (
        'Stage 4: finalizer masks',
        'Aligned read bases withheld from calling, of all physical bases of the mapped fragments.'),
    'acceptance': (
        'Stage 5: acceptance',
        'Raw observations of the quantified fragments by the rule that accepted them.'),
    'routes': ('Stage 5: quantification route', 'Of all fragments.'),
    'calls': (
        'Molecule CpG calls',
        'Of the calls that were made. `variant_site`: the molecule has no CpG there. `unattributable_partial`: a '
        'call merged from the partial rows of several fragments. It cannot be credited to a molecule, so it '
        'appears in this table only.'),
    'sites': (
        'True molecule CpGs',
        'Of the CpGs covered by a molecule, counted once per molecule. `over_merged`: no read stands for the '
        'molecule, and one was discarded as the copy of a known other molecule. `discarded_unknown_rep`: the '
        'same, but the tool does not say which read replaced it.'),
    'totals': (
        'Site totals',
        'What remains visible without molecules: `absolute_error` sums |called - true| over M and U of every '
        'site, against the true total. Opposite errors cancel here.'),
    'focus': (
        'CpGs that a paralog lacks',
        'Molecules with a call of the right state at the diverged CpG, of the true M and U molecules. '
        '`beta_bias`: mean over sites of the called minus the true methylation level.'),
    'exhaustive': (
        'Exhaustive oracle',
        f'Scope: small reference, ungapped, within MAX_EDITS ({MAX_EDITS}). Of all truth segments, by the other '
        'placements that the search finds, told apart by the exact coordinates of both mates. `better_alt`: one '
        'needs fewer edits than the truth. `tied`: the best one needs as many. `unique`: all need more. '
        f'`not_evaluated`: an indel, more than {MAX_EDITS} edits, or too few bases per edit.'),
} | {
    f'exhaustive_{kind}': (
        f'Exhaustive oracle: `{kind}` segments',
        f'Of the `{kind}` segments, with the classes of fragments applied to one segment: `_right` is '
        '`complete_correct`, `_partial` is `partial_recovery`, and `_touched_right` is the separate count. `_alt`: '
        'an alternative of equal or lower cost in the pairwise comparison, which can be gapped. `_wrong_mapq20`: '
        'a wrong unit has MAPQ 20 or more. `_mapq20`: any unit has.')
    for kind in ORACLE_CLASSES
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


def load_truth(panel, fasta, *, paired=None):
    files = (panel / 'R1.fastq.gz', panel / 'R2.fastq.gz')
    if paired is None:
        files = [f for f in files if f.exists()]
    elif not paired:
        files = files[:1]
    reads = defaultdict(list)
    for file in files:
        for name, bases, _ in read_fastq(file):
            reads[name].append(bases)
    return {row['read_name']: Truth(row, reads[row['read_name']], fasta.fetch) for row in rows(panel / 'truth.tsv.gz')}


# ---- Placement -----------------------------------------------------------------------


def place_bases(truth, alignments, *, placed=None):
    """Class and MAPQ of scored bases; optionally collect their primary-first BAM assignments."""
    if placed is None:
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
            label = ('separable_wrong' if separable or reported > true else
                     'lower_cost_alt' if reported < true else 'equal_cost_alt')
            for mate, o, _, _ in found:
                result[mate, o] = label, result[mate, o][1]
    return result, inserted


def classify_units(truth, result):
    """{(mate, segment): (class, MAPQ of the record that decides it, share placed, wrong bases, right bases)}"""
    units = defaultdict(list)
    for (mate, o), base in result.items():
        units[mate, truth.places[truth.fragment_offset(mate, o)][0]].append(base)
    verdicts = {}
    for unit, bases in units.items():
        labels = Counter(label for label, _ in bases)
        kind = next((k for k in (WRONG, ALT, RIGHT) if any(labels[c] for c in k)), None)
        if kind is None:
            verdicts[unit] = 'unmapped', None, 0, 0, 0
            continue
        deciding = Counter(mapq for label, mapq in bases if label in kind)
        mapq = deciding.most_common(1)[0][0] if kind == RIGHT else max(deciding)
        verdicts[unit] = (max(kind, key=lambda c: labels[c]), mapq, 1 - labels['unmapped'] / len(bases),
                          sum(labels[c] for c in WRONG), sum(labels[c] for c in RIGHT))
    return verdicts


def outcome(units):
    """The class of a fragment from its units. No unit can hide another, and no base a clipped one."""
    verdicts = [verdict for verdict, *_ in units]
    if any(v in WRONG for v in verdicts):
        return 'any_wrong'
    if any(v in ALT for v in verdicts):
        return 'any_tie_no_wrong'
    if all(v == 'unmapped' for v in verdicts):
        return 'all_unmapped'
    return 'complete_correct' if all(placed == 1 for _, _, placed, *_ in units) else 'partial_recovery'


def touched_right(units):
    """Whether every unit has a right base and nothing else but clipped ones."""
    return bool(units) and all(verdict in RIGHT for verdict, *_ in units)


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
    """Base, unit and fragment metrics, plus the units of every fragment."""
    bases, majority, by_mapq = Counter(), Counter(), Counter()
    fragments, units, admitted, wrong_units = Counter(), Counter(), Counter(), Counter()
    shape, shape_of, inserted, details = Counter(), Counter(), [0, 0], {}
    for name, truth in truths.items():
        records = [a for a in alignments.get(name, ()) if not a.secondary]
        result, extra = place_bases(truth, records)
        inserted = [a + b for a, b in zip(inserted, extra)]
        counts = Counter(label for label, _ in result.values())
        by_mapq.update((mapq_bin(mapq), label) for label, mapq in result.values() if mapq is not None)
        bases += counts
        majority[max(CLASSES, key=lambda c: (counts[c] if c != 'unmapped' else 0.5, -CLASSES.index(c)))] += 1

        details[name] = classify_units(truth, result)
        found = list(details[name].values())
        fragments[outcome(found)] += 1
        fragments['all_units_touched_right'] += touched_right(found)
        for verdict, mapq, placed, misplaced, kept in found:
            units[verdict] += 1
            units['alt_beside_right'] += verdict in ALT and kept > 0
            units['wrong_under_10_bases'] += 0 < misplaced < 10
            units['right_clipped'] += verdict in RIGHT and placed < 1
            units['right_mostly_clipped'] += verdict in RIGHT and placed < 0.5
            if mapq is not None:
                for group in (f'MAPQ {mapq_bin(mapq)}', *(['wrong_at_mapq20'] if mapq >= 20 else [])):
                    admitted[group] += 1
                    wrong_units[group] += verdict in WRONG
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
        'fragments': table(fragments, (*OUTCOMES, 'all_units_touched_right'), len(truths)),
        'units': table(units, (*CLASSES, 'alt_beside_right', 'wrong_under_10_bases', 'right_clipped',
                               'right_mostly_clipped'), sum(units[c] for c in CLASSES)),
        'units_by_mapq': {g: [wrong_units[g], admitted[g]]
                          for g in (*(f'MAPQ {b}' for b in BIN_NAMES), 'wrong_at_mapq20')},
        'fragments_majority': table(majority, CLASSES, len(truths)),
        'structure': {k: [shape[k], shape_of[k]] for k in ('false_overlap', 'false_split', 'missed_split')}
        | {'inserted_bases_placed': inserted},
        'wrong_by_mapq': {f'MAPQ {b}': [by_mapq[b, 'separable_wrong'] + by_mapq[b, 'wrong_strand'], placed[b]]
                          for b in BIN_NAMES},
    }, details


def score_exhaustive(truths, details, reference):
    """Label truth segments as unique, tied or beaten without any aligner, and compare.

    Scope: small reference, ungapped, within MAX_EDITS.
    """
    counts, labels = Counter(), Counter()
    suffixes = {'complete_correct': 'right', 'partial_recovery': 'partial', 'any_tie_no_wrong': 'alt',
                'any_wrong': 'wrong', 'all_unmapped': 'unmapped'}
    names = (*suffixes.values(), 'touched_right', 'wrong_mapq20', 'mapq20')
    for name, truth in truths.items():
        for index in truth.extents():
            queries, starts, cost, gapped = [], [], 0, False
            for mate, read in enumerate(truth.reads):
                offsets = truth.offsets(index, mate)
                if not offsets:
                    continue
                first, end = min(offsets), max(offsets) + 1
                blocks = truth.blocks(index, mate)
                gapped |= not any(b.query <= first and end <= b.query + b.length for b in blocks)
                cost += path_cost(truth.fetch, read, blocks, offsets)
                ends = (truth.places[truth.fragment_offset(mate, o)][2] for o in (first, end - 1))
                starts.append(min(ends))
                queries.append((truth.length - end, revcomp(read[first:end])) if mate else (first, read[first:end]))
            shortest = min(len(b) for _, b in queries)
            if gapped or cost > MAX_EDITS or shortest < 8 * (cost + 1) or max(b.count('N') for _, b in queries) > 1:
                labels['not_evaluated'] += 1
                continue
            segment = truth.segments[index]
            placements = {r[:5]: r[5] for r in reference.rivals(queries, truth.row['mode'], cost)}
            first, second = (*starts, None)[:2]
            exact = segment.contig, first, second, segment.reverse, segment.chemistry
            if placements.pop(exact, None) != cost:
                raise RuntimeError(f'{name}: the search missed the true placement {exact} with {cost} edits')
            best = min(placements.values(), default=cost + 1)
            kind = 'better_alt' if best < cost else 'tied' if best == cost else 'unique'
            labels[kind] += 1
            units = [unit for (_, i), unit in details[name].items() if i == index]
            counts[kind, suffixes[outcome(units)]] += 1
            counts[kind, 'touched_right'] += touched_right(units)
            counts[kind, 'wrong_mapq20'] += any(v in WRONG and mapq >= 20 for v, mapq, *_ in units)
            counts[kind, 'mapq20'] += any((mapq or 0) >= 20 for _, mapq, *_ in units)
    return {'exhaustive': table(labels, (*ORACLE_CLASSES, 'not_evaluated'), labels.total())} | {
        f'exhaustive_{kind}': {f'{kind}_{n}': [counts[kind, n], labels[kind]] for n in names}
        for kind in ORACLE_CLASSES}


# ---- Stages of CITLALI ------------------------------------------------------------------


def overlaps(item, contig, start, end):
    first = item.get('support_reference_start', item.get('start'))
    last = item.get('support_reference_end', item.get('end'))
    return item['contig'] == contig and first < end and start < last


def on_segment(item, segment, intervals):
    return (any(overlaps(item, segment.contig, *i) for i in intervals)
            and (item['orientation'] == '-') == segment.reverse and item['comparison'] == segment.chemistry)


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


def wrong_record_locus(segment, seen, observations, also_places_other_source):
    """Classify the record's locus using only offsets belonging to the offending mate/source."""
    start, end = seen[0][0], seen[-1][1]
    spans = merge((pos, pos + 1) for _, _, (contig, pos, *_) in observations if contig == segment.contig)
    if not shared(spans, ((start, end),)):
        return 'ambiguous_locus' if also_places_other_source else 'different_locus'
    if any(contig != segment.contig or reverse != segment.reverse or chemistry not in (None, segment.chemistry)
           for _, _, (contig, _, reverse, chemistry, *_) in observations):
        return 'ambiguous_locus'
    # A deletion can open a hole in the true path. With overhangs, require right bases on this
    # record and no separate distant span. Do not decide from a chosen displacement threshold.
    expected = [pos for pos, _, _ in observations]
    contained = min(expected) <= spans[0][0] and spans[-1][1] <= max(expected) + 1
    anchored = (any(label in RIGHT for _, label, _ in observations)
                and all(a < end and start < b for a, b in spans))
    return 'local_alignment' if contained or anchored else 'ambiguous_locus'


def wrong_unit_loci(truth, labels, placed, wrong_units):
    """Yield locus class, affected raw offsets and the mate's number of placed scored genomic bases."""
    seen, records = defaultdict(list), defaultdict(lambda: defaultdict(list))
    right_sources, mate_placed_bases = defaultdict(set), Counter()
    for (mate, offset), (label, _) in labels.items():
        index, _, pos = truth.places[truth.fragment_offset(mate, offset)]
        unit = mate, index
        assignment = placed.get((mate, offset))
        if assignment is not None:
            mate_placed_bases[mate] += 1
            if label in RIGHT:
                right_sources[assignment[-1]].add(index)
        if unit in wrong_units:
            seen[unit].append((pos, pos + 1))
            if assignment:
                records[unit][assignment[-1]].append((offset, pos, label, assignment))
    for unit in sorted(wrong_units):
        mate, index = unit
        extents = merge(seen[unit])
        kinds, affected, reported = set(), {}, {}
        for rec, record in records[unit].items():
            wrong = {q: (pos, a) for q, pos, label, a in record if label in WRONG and a[4] >= 20}
            if not wrong:
                continue
            affected.update(wrong)
            positions = [a[1] for _, _, _, a in record]
            reported[rec] = ((min(positions), max(positions) + 1), merge((q, q + 1) for q, *_ in record))
            kinds.add(wrong_record_locus(truth.segments[index], extents, [item[1:] for item in record],
                                         bool(right_sources[rec] - {index})))
        kind = next(iter(kinds)) if len(kinds) == 1 else 'ambiguous_locus'
        yield unit, kind, affected, reported, mate_placed_bases[mate]


def reference_span_bounds(component, mate, read, first, last):
    """Guaranteed inner and possible outer spans of this raw mate slice, not an exact traceback."""
    n, m = component['query_length'], component['end'] - component['start']
    ins, delete = component['gap_band']

    def boundary(raw):
        q = read['component_offset'] + raw - read['start']
        # Both paths consume the full component; only internal boundaries can move.
        if q == 0 or q == n:
            return (0, 0) if q == 0 else (m, m)
        return max(0, q - ins), min(m, q + delete)

    low, high = boundary(first)
    end_low, end_high = boundary(last)
    reverse = (component['orientation'] == '-') != bool(mate)
    origin = component['end'] if reverse else component['start']

    def oriented(a, b):
        return (origin - b, origin - a) if reverse else (origin + a, origin + b)

    return oriented(high, end_low) if high < end_low else None, oriented(low, end_high)


def project_witness(witness, mate, raw_intervals):
    """Project only the relevant raw mate intervals, including slices of a joint component."""
    projected = []
    for component in witness['components']:
        if (read := component['reads'][mate]) is None:
            continue
        for a, b in raw_intervals:
            first, last = max(a, read['start']), min(b, read['end'])
            if first < last:
                inner, outer = reference_span_bounds(component, mate, read, first, last)
                projected.append((component, (first, last), inner, outer))
    return projected


def half_overlap(candidates, target):
    """True if mandated, false if impossible, or None when the gap band straddles half."""
    denominator = sum(b - a for a, b in target)
    inner = merge(inner for _, _, inner, _ in candidates if inner is not None)
    outer = merge(outer for _, _, _, outer in candidates)
    if 2 * shared(target, inner) >= denominator:
        return True
    return None if 2 * shared(target, outer) >= denominator else False


def same_route(component, contig, reverse, comparison):
    return (component['contig'] == contig and (component['orientation'] == '-') == reverse
            and component['comparison'] == comparison)


def mate_competitor_locus(witness, mate, affected, reported):
    """Where the competing witness puts the erroneous BAM raw intervals, relative to those BAM loci."""
    routes = {a[-1]: (a[0], a[2], a[3] or 'DNA') for _, a in affected.values()}
    states = set()
    for record, (ref, raw) in reported.items():
        projected = project_witness(witness, mate, raw)
        if 2 * shared(raw, merge(p[1] for p in projected)) < sum(b - a for a, b in raw):
            states.add('unplaced')
            continue
        comparable = [p for p in projected if same_route(p[0], *routes[record])]
        same = half_overlap(comparable, (ref,))
        states.add('same_as_bam' if same else 'unknown_mate_locus' if same is None else 'different_from_bam')
    return next(iter(states)) if len(states) == 1 else 'mixed_mate_locus'


def wrong_locus_evidence(segment, mate, affected, reported, fragment):
    result = dict(truth_support='trace_unavailable', competitor='trace_unavailable', contender_witnesses='.',
                  competitor_score=None, search_limited=None)
    if fragment is None:
        return result
    mapping, report = fragment['mapping'], fragment['report']
    placement, evidence = mapping['placement'], report['mapq_evidence']
    witnesses = placement['witnesses'] if placement else ()
    if (not evidence or not witnesses or witnesses[0]['score'] != evidence['best_score']
            or len(witnesses) != evidence['observed_competitors'] + 1):
        return result
    seen = merge((p, p + 1) for p, _ in affected.values())
    raw = merge((q, q + 1) for q in affected)
    target, support, kinds = evidence['best_competitor_score'], set(), {}
    for rank, witness in enumerate(witnesses, 1):
        projected = project_witness(witness, mate, raw)
        in_region = [p for p in projected if same_route(p[0], segment.contig, segment.reverse, segment.chemistry)]
        support.add(half_overlap(in_region, seen))
        if rank > 1 and witness['score'] == target:
            kinds[rank] = mate_competitor_locus(witness, mate, affected, reported)
    stage = ('retained_true_span' if True in support else 'ranked_support_unknown' if None in support else
             'anchor_no_ranked_span' if any(on_segment(a, segment, seen) for a in mapping['anchors'])
             else 'no_anchor_or_ranked_span')
    options = set(kinds.values())
    rival = ('none' if target is None else 'untraced_at_score' if not options else
             next(iter(options)) if len(options) == 1 else 'mixed_mate_locus')
    return dict(truth_support=stage, competitor=rival, competitor_score=target,
                contender_witnesses=','.join(f'{rank}:{kind}' for rank, kind in kinds.items()) or '.',
                search_limited=report['search_limited'])


def displacement(segment, affected):
    """Signed reference displacement; all erroneous positions need a shared coordinate frame."""
    distances = []
    for expected, (contig, pos, reverse, chemistry, _, _) in affected.values():
        if contig != segment.contig or reverse != segment.reverse or chemistry not in (None, segment.chemistry):
            return None, None
        distances.append(pos - expected)
    return (min(distances), max(distances)) if distances else (None, None)


def display_loci(bases, mate):
    groups = defaultdict(list)
    for contig, pos, reverse in bases:
        groups[contig, '-' if reverse != bool(mate) else '+'].append((pos, pos + 1))
    return ','.join(f'{contig}:{a}-{b}:{strand}' for (contig, strand), spans in sorted(groups.items())
                    for a, b in merge(spans)) or '.'


def score_wrong_loci(truths, alignments, details, trace, admitted, case_rows=None):
    """Attribute existing high-MAPQ wrong-unit counts, without changing the definition of 'wrong'."""
    traces = {f['name']: f for f in trace}
    loci, stages, rivals, off_locus = Counter(), defaultdict(Counter), defaultdict(Counter), Counter()
    for name, units in details.items():
        wrong = {u for u, (label, mapq, *_) in units.items() if label in WRONG and mapq >= 20}
        if not wrong:
            continue
        truth = truths[name]
        records = [a for a in alignments.get(name, ()) if not a.secondary]
        placed = {}
        labels, _ = place_bases(truth, records, placed=placed)
        for (mate, index), kind, affected, reported, mate_placed_bases in wrong_unit_loci(truth, labels, placed, wrong):
            loci[kind] += 1
            if kind != 'different_locus' and case_rows is None:
                continue
            scope = 'whole_read' if len(affected) == mate_placed_bases else 'partial_read'
            segment = truth.segments[index]
            evidence = wrong_locus_evidence(segment, mate, affected, reported, traces.get(name))
            if kind == 'different_locus':
                off_locus[scope] += 1
                stages[scope][evidence['truth_support']] += 1
                rivals[scope][evidence['competitor']] += 1
                rivals[scope]['search_limited'] += bool(evidence['search_limited'])
            if case_rows is not None:
                lo, hi = displacement(segment, affected)
                truth_locus = display_loci(((segment.contig, p, segment.reverse) for p, _ in affected.values()), mate)
                bam_locus = display_loci((a[:3] for _, a in affected.values()), mate)
                case_rows.append(dict(read=name, mate=mate + 1, source=index + 1, mapq=units[mate, index][1],
                                      locus=kind, scope=scope, affected_bases=len(affected), mate_placed_genomic_bases=mate_placed_bases,
                                      truth_0based=truth_locus, bam_0based=bam_locus,
                                      min_displacement_bp=lo, max_displacement_bp=hi, **evidence))
    result = {'wrong_loci_at_mapq20': table(loci, ('local_alignment', 'different_locus', 'ambiguous_locus'), admitted)}
    for scope in ('whole_read', 'partial_read'):
        result[f'wrong_locus_search_evidence_{scope}'] = table(stages[scope], ('no_anchor_or_ranked_span',
            'anchor_no_ranked_span', 'retained_true_span', 'ranked_support_unknown', 'trace_unavailable'), off_locus[scope])
        result[f'wrong_locus_competitor_evidence_{scope}'] = table(rivals[scope], ('none', 'untraced_at_score',
            'same_as_bam', 'unplaced', 'different_from_bam', 'mixed_mate_locus', 'unknown_mate_locus',
            'trace_unavailable', 'search_limited'), off_locus[scope])
    return result


def write_wrong_mapq20(out, case_rows):
    fields = ('read', 'mate', 'source', 'mapq', 'locus', 'scope', 'affected_bases', 'mate_placed_genomic_bases',
              'truth_0based', 'bam_0based', 'min_displacement_bp', 'max_displacement_bp',
              'truth_support', 'competitor', 'competitor_score',
              'contender_witnesses', 'search_limited')
    with (out / 'wrong-mapq20.tsv').open('w', newline='') as file:
        writer = csv.writer(file, delimiter='\t', lineterminator='\n')
        writer.writerow(fields)
        writer.writerows(['.' if row[f] is None else row[f] for f in fields] for row in case_rows)


def score_stages(truths, trace, injected=False):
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
            found['natural_missing'] += not origins & {'primary', 'rescue'}
            found['post_injection_missing'] += not origins
            complete &= bool(origins)
        if truth.rivals and extents:
            rival = any(overlaps(a, *r) for a in anchors for r in truth.rivals)
            found_of['rivals'] += 1
            found['rival_anchor'] += rival
            found['truth_without_rival'] += complete and not rival
        words = mapping['primary_words']
        searched.update(words)
        truncated = words['true_truncation_occurrences'] > 0
        limits['search_limited'] += report['search_limited']
        limits['limited_true_truncation'] += truncated
        limits['limited_anchor_budget'] += mapping['anchor_budget_reached'] or mapping['seed_limit_reached']
        limits['maximal_flank_drop'] += words['maximal_flank_dropped_hits'] > 0
        limits['rescue_added_anchors'] += any(a['origin'] == 'rescue' for a in anchors)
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
            reports['competitor_absent'] += bool(evidence) and evidence['best_competitor_score'] is None
            bins = [mapq_bin(source['mapq']) for source in report['segments']]
            mapqs.update(bins)
            if report['search_limited']:
                limited_mapqs.update(bins)
            masks.update(mapping['masked_atoms'])
            atoms += evidence.get('physical_atoms', 0)
        # 5. Quantification.
        acceptance.update(fragment['quantification']['acceptance'] or {})
        routes[fragment['quantification']['route'] or 'none'] += 1
    total = len(truths)
    result = {
        'ends_evidence': table(ends, ('direct_overlap', 'adapter_supported', 'reference_supported', 'single_end',
                                      'unresolved'), total),
        'ends_truth': {f'{r}_{k}': [shown[r, k], shown_of[r]] for r in ('adapter', 'overlap', 'apart')
                       for k in ('right_length', 'wrong_length', 'unresolved')},
        'discovery': table(found, ('truth_primary', 'truth_only_by_rescue', 'natural_missing', 'truth_only_injected',
                                   'post_injection_missing'), found_of['segments'])
        | ({} if injected else {'post_injection_missing': None})
        | table(found, ('rival_anchor', 'truth_without_rival'), found_of['rivals']),
        'limits': table(limits, ('search_limited', 'limited_true_truncation',
                                 'limited_anchor_budget', 'maximal_flank_drop', 'rescue_added_anchors'), total),
        'words': {name: [searched[key], searched['occurrences']] for name, key in (
            ('true_truncation', 'true_truncation_occurrences'), ('flank_rejected', 'flank_rejected_occurrences'),
            ('maximal_flank_dropped', 'maximal_flank_dropped_hits'),
            ('below_minimum_flank', 'below_minimum_flank_hits'))},
        'ranking': table(ranks, ('top_1', 'tied_with_top_1', 'top_2_to_32', 'below_32', 'lost_after_discovery',
                                 'not_discovered'), ranked),
        'reporting': table(reports, ('equal_best_distinct_identity', 'periodic_competitor', 'unresolved_competitor',
                                     'competitor_absent'), mapped),
        'mapq': {f'MAPQ {b}': [mapqs[b], mapqs.total()] for b in BIN_NAMES},
        'mapq_limited': {f'MAPQ {b}': [limited_mapqs[b], limited_mapqs.total()] for b in BIN_NAMES},
        'masked': table(masks, ('unconverted_edge', 'microhomology_shift', 'uncertain_extension', 'unanchored_tail'),
                        atoms),
        'routes': table(routes, ('complete', 'partial', 'unavailable', 'none'), total),
    }
    if acceptance:
        result['acceptance'] = table(acceptance, ('mapq_ge_20', 'shared_range_exception',
                                                  'tied_single_source_exception',
                                                  'rejected', 'without_coordinate'), acceptance.total())
    return result


# ---- Molecule CpG calls -----------------------------------------------------------------


def site_verdicts(truths, calls, discarded):
    """({(molecule, *site): verdict}, true states, classes of the calls).

    `discarded` maps a read to the read that replaced it, or None if the tool does not say.
    """
    truth, variants, reads = {}, set(), defaultdict(list)
    for t in truths.values():
        reads[t.molecule].append(t.name)
        truth.update({(t.molecule, *site): state for site, state in t.cpgs.items()})
        variants.update((t.molecule, *site) for site in t.variants)

    made, partition = defaultdict(list), Counter()
    for call in calls:
        site = call.contig, call.position, call.strand
        if call.kind == 'unattributable':
            partition['unattributable_partial'] += 1
        else:
            made[truths[call.name].molecule, *site].append(call.state)

    state_of = {}
    for key, states in made.items():
        if key in truth:
            state_of[key] = 'correct' if truth[key] in states else 'wrong_state'
            partition[state_of[key]] += 1
            partition['duplicate_double_count'] += len(states) - 1
        else:
            partition['variant_site' if key in variants else 'wrong_locus'] += len(states)

    used = {call.name for call in calls}

    def fate(molecule):
        """Why a molecule has no call at a site, as far as the output of the tool proves it."""
        if any(name in used and name not in discarded for name in reads[molecule]):
            return 'no_call_or_lost'
        replaced_by = [discarded[name] for name in reads[molecule] if name in discarded]
        if any(other is not None and truths[other].molecule != molecule for other in replaced_by):
            return 'over_merged'
        return 'discarded_unknown_rep' if None in replaced_by else 'no_call_or_lost'

    fates = {}
    for key in truth:
        if key not in state_of:
            if key[0] not in fates:
                fates[key[0]] = fate(key[0])
            state_of[key] = fates[key[0]]
    return state_of, truth, partition


def score_calls(truths, calls, discarded):
    """Tables of the calls, the true molecule CpGs and the site totals."""
    state_of, truth, partition = site_verdicts(truths, calls, discarded)
    outcomes = Counter(state_of.values())
    focus = {(t.molecule, *site) for t in truths.values() for site in t.focus}
    called_totals = Counter(((c.contig, c.position, c.strand), c.state) for c in calls)
    true_totals = Counter((key[1:], state) for key, state in truth.items())
    result = {
        'calls': table(partition, ('correct', 'wrong_state', 'wrong_locus', 'variant_site', 'duplicate_double_count',
                                   'unattributable_partial'), partition.total()),
        'sites': table(outcomes, ('correct', 'wrong_state', 'over_merged', 'discarded_unknown_rep', 'no_call_or_lost'),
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


# The fields of `mapping` in the stage trace, as `src/diagnostics.rs` writes them.
MAPPING_FIELDS = {'primary_words', 'thinned_hits', 'seed_limit_reached', 'anchor_budget_reached', 'rescued_anchors', 'separated_fallback',
                  'anchors', 'placement', 'masked_atoms'}


def check_trace(trace):
    """A trace of another version would be scored with parts of it silently left out."""
    for fragment in trace:
        if different := MAPPING_FIELDS ^ set(fragment['mapping']):
            raise ValueError(f"the stage trace of {fragment['name']} is from another version of citlali-bench-diag "
                             f"(different fields: {', '.join(sorted(different))}); "
                             'score it with the score.py of the version that wrote it')
        placement = fragment['mapping']['placement'] or {}
        for witness in placement.get('witnesses', ()):
            for component in witness['components']:
                if (not {'reads', 'query_length', 'gap_band'} <= component.keys()
                        or len(component['reads']) != 2
                        or any(read is not None and not {'start', 'end', 'component_offset'} <= read.keys()
                               for read in component['reads'])):
                    raise ValueError(f"the stage trace of {fragment['name']} lacks current mate span fields; "
                                     'rerun with the matching citlali-bench-diag')



def discarded_reads(trace):
    """The read that replaced each duplicate, or None where only some pair with the same end is known to."""
    names = {t['ordinal']: t['name'] for t in trace}
    discarded = {}
    for fragment in trace:
        quantification = fragment['quantification']
        if quantification['duplicate_of'] is not None:
            discarded[fragment['name']] = names[quantification['duplicate_of']]
        elif quantification.get('represented_by_pair', False):
            discarded[fragment['name']] = None
    return discarded


def read_citlali(run):
    """Alignments, calls, discarded reads and the stage trace of a `citlali-bench-diag` run."""
    with gzip.open(run / 'stage_trace.jsonl.gz', 'rt') as lines:
        trace = [json.loads(line) for line in lines]
    check_trace(trace)
    discarded = discarded_reads(trace)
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


def evaluate(fasta, panel, tool, run, exhaustive=None, *, case_rows=None, paired=None):
    """All sections for one run. `exhaustive` is a SmallReference or None."""
    truths = load_truth(Path(panel), fasta, paired=paired)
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
        options = json.loads((run / 'summary.json').read_text())['options']
        result |= score_stages(truths, trace, options['inject_truth'])
        if not options['inject_truth']:
            result |= score_wrong_loci(truths, alignments, details, trace,
                                       result['units_by_mapq']['wrong_at_mapq20'][1], case_rows)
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
    parser.add_argument('-o', '--out', type=Path, help='write score.json, score.md and wrong-mapq20.tsv')
    args = parser.parse_args()
    fasta = Fasta(args.fasta)
    case_rows = [] if args.out else None
    result = evaluate(fasta, args.panel, args.tool, args.run, SmallReference(fasta) if args.exhaustive else None,
                      case_rows=case_rows)
    report = markdown({f'{args.panel.name}, {args.tool}': result})
    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
        (args.out / 'score.json').write_text(json.dumps(result, indent=1) + '\n')
        (args.out / 'score.md').write_text(report)
        write_wrong_mapq20(args.out, case_rows)
    sys.stdout.write(report)


if __name__ == '__main__':
    main()
