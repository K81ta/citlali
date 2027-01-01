#!/usr/bin/env python3
"""Planted failures: each kind of error must be reported as itself, with nothing else.

`python3 -m unittest discover -s benchmarks/placement_bench` runs everything. The end-to-end
test needs `citlali` and `citlali-bench-diag` in target/release or target/debug, and is skipped
without them. If CITLALI_BIN names their directory, a missing binary is an error instead.
"""

import csv
import gzip
import json
import os
import random
import subprocess
import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).parent))

import generate
import score
from common import TRUTH_COLUMNS, Alignment, Block, Fasta, parse_segments, read_fastq, revcomp, rows, write_gzip
from oracle import CONVERT, ROUTES, SmallReference, equivalent_shifts, mismatches, path_cost
from split_calls import audit

ROOT = Path(__file__).parents[2]


class TraceVersion(unittest.TestCase):
    def test_a_trace_of_another_version_is_refused(self):
        mapping = dict.fromkeys(score.MAPPING_FIELDS)
        score.check_trace([{'name': 'a', 'mapping': mapping}])
        missing = {k: v for k, v in mapping.items() if k != 'anchors'}
        for other, field in ((mapping | {'rescue_words': {}}, 'rescue_words'), (missing, 'anchors')):
            with self.assertRaisesRegex(ValueError, f'{field}.*version that wrote it'):
                score.check_trace([{'name': 'a', 'mapping': mapping}, {'name': 'b', 'mapping': other}])

    def test_old_witness_coordinates_require_a_new_trace(self):
        mapping = dict.fromkeys(score.MAPPING_FIELDS)
        read = {'start': 0, 'end': 10, 'reference_at_start': None}
        component = {'reads': [read, None]}
        trace = [{'name': 'a', 'mapping': mapping}]
        mapping['placement'] = {'witnesses': [{'components': [component]}]}
        with self.assertRaisesRegex(ValueError, 'lacks current mate span fields'):
            score.check_trace(trace)
        component.update(start=100, end=110)
        read.pop('reference_at_start')
        read['end'] = 11
        with self.assertRaisesRegex(ValueError, 'lacks current mate span fields'):
            score.check_trace(trace)
        read['end'] = 10
        score.check_trace(trace)


class Bench(unittest.TestCase):
    """A reference of random contigs `one` and `two`, where `two` holds a copy of one[200:600]."""

    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.temp.cleanup)
        rng = random.Random(7)
        one, two = (''.join(rng.choices('ACGT', k=3000)) for _ in range(2))
        # The copy differs at one base, at 700 instead of 400.
        copy = one[200:400] + {'A': 'G', 'G': 'A', 'C': 'A', 'T': 'G'}[one[400]] + one[401:600]
        two = two[:500] + copy + two[900:]
        # An exact second copy of another stretch.
        two = two[:1500] + one[1500:1800] + two[1800:]
        cls.sequences = {'one': one, 'two': two}
        path = Path(cls.temp.name) / 'ref.fa'
        path.write_text(''.join(f'>{n}\n' + ''.join(s[i:i + 60] + '\n' for i in range(0, len(s), 60))
                                for n, s in cls.sequences.items()))
        cls.fasta = Fasta(path)

    def truth(self, name, segments, molecule=None, cpgs='.', bases=None, read=100, mates=2, **row):
        parsed = parse_segments(segments)
        length = max(b.query + b.length for s in parsed for b in s.blocks)
        if bases is None:
            bases = ['A'] * length
            for s in parsed:
                for b in s.blocks:
                    piece = self.sequences[b.contig][b.start:b.start + b.length].translate(CONVERT[b.chemistry])
                    bases[b.query:b.query + b.length] = revcomp(piece) if b.reverse else piece
            bases = ''.join(bases)
        fields = dict.fromkeys(TRUTH_COLUMNS, '.') | {
            'read_name': name, 'original_molecule_id': molecule or name, 'mode': 'directional', 'primer_trim': '0',
            'true_fragment_len': str(length), 'segments': segments, 'cpg_truth': cpgs} | row
        return score.Truth(fields, [bases[:read], revcomp(bases)[:read]][:mates], self.fasta.fetch)

    def test_search_limits_are_separate_from_index_probe_counts(self):
        truth = self.truth('r', 'one:10-130:+:DNA:120=', bases='A' * 120)
        mapping = dict(primary_words=Counter(occurrences=40, nominated=35, probes=57), anchors=[],
                       placement=None, anchor_budget_reached=True, seed_limit_reached=False)
        fragment = dict(name='r', mapping=mapping,
                        report=dict(physical_resolution='direct_overlap', fragment_length=120,
                                    mapped=False, search_limited=True),
                        quantification=dict(route=None, acceptance=None))
        stages = score.score_stages({'r': truth}, [fragment])
        self.assertEqual(stages['words']['nominated_per_occurrences'], [35, 40])
        self.assertEqual(stages['words']['nominated_per_probes'], [35, 57])
        limits = stages['limits']
        self.assertEqual(limits['limited_anchor_budget'], [1, 1])
        self.assertEqual(limits['limited_seed_budget'], [0, 1])
        self.assertEqual(limits['search_limited'], [1, 1])

    def test_mapq_of_each_source_of_a_split_fragment(self):
        truth = self.truth('r', 'one:10-130:+:DNA:120=', bases='A' * 120)
        mapping = dict(primary_words=Counter(occurrences=1), anchors=[], placement=None, anchor_budget_reached=False,
                       seed_limit_reached=False, masked_atoms={})
        fragment = dict(name='r', mapping=mapping,
                        report=dict(physical_resolution='direct_overlap', fragment_length=120, mapped=True,
                                    search_limited=True, equal_best_distinct_identity=True,
                                    mapq_evidence=dict(best_competitor_score=None, physical_atoms=120),
                                    segments=[dict(mapq=60), dict(mapq=0)]),
                        quantification=dict(route=None, acceptance=None))
        stages = score.score_stages({'r': truth}, [fragment])
        for section in ('mapq', 'mapq_limited'):
            self.assertEqual({k: v for k, v in stages[section].items() if v[0]},
                             {'MAPQ 0': [1, 2], 'MAPQ 60': [1, 2]})
        self.assertEqual(stages['reporting']['competitor_absent'], [1, 1])
        # A field that the trace lost must not read as zero.
        del fragment['report']['mapq_evidence']['physical_atoms']
        with self.assertRaises(KeyError):
            score.score_stages({'r': truth}, [fragment])

    @staticmethod
    def alignments(truth, records):
        """Records given as (mate, contig, start, reverse, chemistry, first offset, length[, MAPQ])."""
        alignments = []
        for mate, contig, start, reverse, chemistry, first, length, *mapq in records:
            supplementary = mate in {a.mate for a in alignments}
            block = Block(first, length, contig, start, reverse, chemistry)
            alignments.append(Alignment(truth.name, mate, False, supplementary, False, *(mapq or [60]), reverse,
                                        chemistry, [block], ''))
        return alignments

    def place(self, truth, *records):
        result, _ = score.score_placement({truth.name: truth}, {truth.name: self.alignments(truth, records)})
        bases = {k: n for k, (n, _) in result['bases'].items() if n}
        denominators = {d for _, d in result['bases'].values()}
        self.assertEqual(denominators, {sum(bases.values())})
        return bases, result

    def exhaustive(self, truth, *records):
        """The oracle class of a one-segment truth, and the metrics of that class that count it."""
        details = score.score_placement({truth.name: truth}, {truth.name: self.alignments(truth, records)})[1]
        result = score.score_exhaustive({truth.name: truth}, details, SmallReference(self.fasta))
        [kind] = (k for k, (n, _) in result['exhaustive'].items() if n)
        for other in score.ORACLE_CLASSES:
            self.assertEqual({d for _, d in result[f'exhaustive_{other}'].values()}, {int(other == kind)})
        return kind, {k for k, (n, _) in result[f'exhaustive_{kind}'].items() if n}

    def calls(self, truths, calls, discarded=None):
        result = score.score_calls({t.name: t for t in truths}, calls, discarded or {})
        made, sites = ({k: n for k, (n, _) in result[s].items() if n} for s in ('calls', 'sites'))
        return made, sites, result


class PlacementTest(Bench):
    PAIR = (1, 'one', 1000, False, 'C2T', 0, 100), (2, 'one', 1100, True, 'C2T', 0, 100)

    def test_correct(self):
        bases, result = self.place(self.truth('r', 'one:1000-1200:+:C2T:200='), *self.PAIR)
        self.assertEqual(bases, {'correct': 200})
        self.assertEqual(result['structure']['false_overlap'], [0, 1])
        self.assertEqual(result['structure']['false_split'], [0, 1])

    def test_unavailable_mapq_counts_for_placement_only(self):
        truth = self.truth('r', 'one:1000-1200:+:C2T:200=')
        bases, result = self.place(truth, (1, 'two', 2000, False, 'C2T', 0, 100, 255),
                                   (2, 'one', 1100, True, 'C2T', 0, 100, 20))
        self.assertEqual(bases, {'separable_wrong': 100, 'correct': 100})
        self.assertEqual(result['wrong_by_mapq']['MAPQ unavailable'], [100, 100])
        self.assertEqual(result['units_by_mapq']['MAPQ unavailable'], [1, 1])
        self.assertEqual(result['units_by_mapq']['wrong_at_mapq20'], [0, 1])
        self.assertEqual(result['units_by_mapq']['MAPQ 60'], [0, 0])

    def test_wrong_locus_and_unmapped(self):
        truth = self.truth('r', 'one:1000-1200:+:C2T:200=')
        bases, result = self.place(truth, (1, 'two', 2000, False, 'C2T', 0, 100), (2, 'two', 2100, True, 'C2T', 0, 80))
        self.assertEqual(bases, {'separable_wrong': 180, 'unmapped': 20})
        self.assertEqual(result['wrong_by_mapq']['MAPQ 60'], [180, 180])
        self.assertEqual(self.outcome(result), 'any_wrong')
        self.assertEqual(self.place(truth)[0], {'unmapped': 200})

    @staticmethod
    def outcome(result):
        [name] = (k for k, (n, _) in result['fragments'].items() if n and k in score.OUTCOMES)
        return name

    def test_a_correct_mate_does_not_hide_a_misplaced_one(self):
        truth = self.truth('r', 'one:1000-1400:+:C2T:400=')
        bases, result = self.place(truth, (1, 'one', 1000, False, 'C2T', 0, 100),
                                   (2, 'two', 2000, True, 'C2T', 0, 90, 37))
        self.assertEqual(bases, {'correct': 100, 'separable_wrong': 90, 'unmapped': 10})
        self.assertEqual(self.outcome(result), 'any_wrong')
        self.assertEqual(result['fragments_majority']['correct'], [1, 1])
        self.assertEqual(result['units']['separable_wrong'], [1, 2])
        self.assertEqual(result['units_by_mapq']['MAPQ 60'], [0, 1])
        self.assertEqual(result['units_by_mapq']['MAPQ 30-59'], [1, 1])
        self.assertEqual(result['units_by_mapq']['wrong_at_mapq20'], [1, 2])

    def test_a_correct_mate_does_not_hide_an_unmapped_one(self):
        truth = self.truth('r', 'one:1000-1400:+:C2T:400=')
        _, result = self.place(truth, (1, 'one', 1000, False, 'C2T', 0, 100))
        self.assertEqual(self.outcome(result), 'partial_recovery')
        self.assertEqual(result['fragments']['all_units_touched_right'], [0, 1])
        self.assertEqual((result['units']['correct'], result['units']['unmapped']), ([1, 2], [1, 2]))
        # The unmapped mate is not admitted to any bin.
        self.assertEqual(result['units_by_mapq']['wrong_at_mapq20'], [0, 1])

    def loci(self, truth, *records, trace=(), cases=None):
        truths, mapped = {truth.name: truth}, {truth.name: self.alignments(truth, records)}
        counts, details = score.score_placement(truths, mapped)
        wrong, admitted = counts['units_by_mapq']['wrong_at_mapq20']
        audit = score.score_wrong_loci(truths, mapped, details, trace, admitted, cases)
        bins = audit['wrong_loci_at_mapq20'].values()
        self.assertEqual({d for _, d in bins}, {admitted})
        self.assertEqual(sum(n for n, _ in bins), wrong)
        return counts, audit

    def test_wrong_locus_uses_the_failed_mates_truth_interval(self):
        truth = self.truth('r', 'one:1000-1400:+:DNA:400=')
        for contig, start in (('two', 2000), ('one', 1120)):
            with self.subTest(contig=contig, start=start):
                # 1120 is on the truth segment, but in the unread gap, not where mate 2 belongs.
                counts, audit = self.loci(truth, (1, 'one', 1000, False, 'DNA', 0, 100),
                                         (2, contig, start, True, 'DNA', 0, 100, 42))
                self.assertEqual(counts['units_by_mapq']['wrong_at_mapq20'], [1, 2])
                self.assertEqual(audit['wrong_loci_at_mapq20']['different_locus'], [1, 2])
                self.assertEqual(audit['wrong_locus_search_evidence_whole_read']['trace_unavailable'], [1, 1])

    def test_clipping_one_base_does_not_change_whole_read_errors_to_partial(self):
        truth = self.truth('r', 'one:1000-1400:+:DNA:400=')
        for length in (100, 99):
            with self.subTest(length=length):
                cases = []
                counts, audit = self.loci(truth, (1, 'one', 1000, False, 'DNA', 0, 100),
                                         (2, 'two', 2000, True, 'DNA', 0, length, 42), cases=cases)
                self.assertEqual(counts['bases']['unmapped'], [100 - length, 200])
                self.assertEqual(audit['wrong_locus_search_evidence_whole_read']['trace_unavailable'], [1, 1])
                self.assertEqual(audit['wrong_locus_search_evidence_partial_read']['trace_unavailable'], [0, 0])
                [case] = cases
                self.assertEqual((case['scope'], case['affected_bases'], case['mate_placed_genomic_bases']),
                                 ('whole_read', length, length))

    def test_local_deletion_reports_signed_displacement_without_a_size_cutoff(self):
        ref = self.sequences['one']
        for shift in (1, 9, 10):
            start = next(s for s in range(1000, 1200)
                         if all(a != b for a, b in zip(ref[s + 29:s + 32], ref[s + 29 + shift:s + 32 + shift])))
            end = start + 32 + shift
            truth = self.truth('r', f'one:{start}-{end}:+:DNA:29={shift}D3=', read=32, mates=1)
            for mapq in (19, 20, 58):
                with self.subTest(shift=shift, mapq=mapq):
                    cases = []
                    counts, audit = self.loci(truth, (1, 'one', start, False, 'DNA', 0, 32, mapq), cases=cases)
                    self.assertEqual(counts['bases']['separable_wrong'], [3, 32])
                    self.assertEqual(counts['units']['wrong_under_10_bases'], [1, 1])
                    self.assertEqual(audit['wrong_loci_at_mapq20']['local_alignment'], [int(mapq >= 20)] * 2)
                    if mapq >= 20:
                        [case] = cases
                        self.assertEqual((case['read'], case['scope'], case['mapq']), ('r', 'partial_read', mapq))
                        self.assertEqual((case['min_displacement_bp'], case['max_displacement_bp']), (-shift, -shift))
                    else:
                        self.assertEqual(cases, [])

    def test_displacement_is_available_for_unconfirmed_locus_but_not_other_contigs_or_strands(self):
        truth = self.truth('r', 'one:1000-1100:+:DNA:100=', mates=1)
        for contig, shift, reverse, expected in (('one', 5, False, 5), ('one', 10, False, 10),
                                                 ('one', -9, False, -9), ('two', 5, False, None),
                                                 ('one', 0, True, None)):
            with self.subTest(contig=contig, shift=shift, reverse=reverse):
                cases = []
                self.loci(truth, (1, contig, 1000 + shift, reverse, 'DNA', 0, 100), cases=cases)
                [case] = cases
                self.assertEqual((case['min_displacement_bp'], case['max_displacement_bp']), (expected, expected))
                self.assertEqual((case['affected_bases'], case['mate_placed_genomic_bases']), (100, 100))

    def test_partial_overlap_without_path_support_is_ambiguous(self):
        truth = self.truth('r', 'one:1000-1100:+:DNA:100=', mates=1)
        for start, reverse in ((1080, False), (1000, True)):
            with self.subTest(start=start, reverse=reverse):
                _, audit = self.loci(truth, (1, 'one', start, reverse, 'DNA', 0, 100, 35))
                self.assertEqual(audit['wrong_loci_at_mapq20']['ambiguous_locus'], [1, 1])

    def test_split_boundary_overrun_is_not_evidence_of_a_missed_locus(self):
        ref = self.sequences['one']
        start = next(s for s in range(1000, 1200)
                     if all(a != b for a, b in zip(ref[s + 97:s + 100], ref[s + 106:s + 109])))
        # Both a different-contig overrun and a same-contig overrun displaced by nine bases.
        for contig, second in (('two', 2000), ('one', start + 106)):
            with self.subTest(contig=contig, second=second):
                truth = self.truth('r', f'one:{start}-{start + 97}:+:DNA:97=;{contig}:{second}-{second + 100}:+:DNA:100=',
                                   mates=1)
                counts, audit = self.loci(truth, (1, 'one', start, False, 'DNA', 0, 100))
                self.assertEqual(counts['units_by_mapq']['wrong_at_mapq20'], [1, 2])
                self.assertEqual(audit['wrong_loci_at_mapq20']['ambiguous_locus'], [1, 2])

    def test_search_and_competitor_evidence_use_the_offending_mate_offsets(self):
        truth = self.truth('r', 'one:1000-1400:+:DNA:400=')
        records = ((1, 'one', 1000, False, 'DNA', 0, 100), (2, 'two', 2000, True, 'DNA', 0, 100, 42))

        def span(contig, start, end, mate, *, raw_start=0):
            reads = [None, None]
            reads[mate] = dict(start=raw_start, end=raw_start + end - start)
            return dict(contig=contig, start=start, end=end, orientation='+', comparison='DNA', reads=reads)

        r1 = span('one', 1000, 1100, 0)
        r2 = span('one', 1300, 1400, 1)
        decoy = span('two', 2000, 2100, 1)
        witnesses = [dict(score=9, components=[r1, decoy]), dict(score=7, components=[r1])]
        mapping = dict(anchors=[r1 | {'origin': 'primary'}], placement={'witnesses': witnesses})
        evidence = dict(best_score=9, best_competitor_score=7, observed_competitors=1)
        trace = [dict(name='r', mapping=mapping, report=dict(mapq_evidence=evidence, search_limited=True))]

        def expect(stage, rival, reads=records, scope='whole_read'):
            cases = []
            _, audit = self.loci(truth, *reads, trace=trace, cases=cases)
            [case] = cases
            self.assertEqual(audit[f'wrong_locus_search_evidence_{scope}'][stage], [1, 1])
            self.assertEqual(audit[f'wrong_locus_competitor_evidence_{scope}'][rival], [1, 1])
            self.assertEqual(audit[f'wrong_locus_competitor_evidence_{scope}']['search_limited'], [1, 1])
            other = 'partial_read' if scope == 'whole_read' else 'whole_read'
            self.assertEqual(set(map(tuple, audit[f'wrong_locus_search_evidence_{other}'].values())), {(0, 0)})
            self.assertEqual((case['mate'], case['mapq'], case['scope']), (2, 42, scope))
            return case['contender_witnesses']

        expect('no_anchor_or_ranked_span', 'unplaced')
        mapping['anchors'].append(r2 | {'origin': 'rescue'})
        expect('anchor_no_ranked_span', 'unplaced')
        # Only R1 moves; R2 keeps the area of the erroneous BAM mate.
        witnesses[1]['components'] = [span('two', 2000, 2100, 0), decoy]
        expect('anchor_no_ranked_span', 'same_as_bam')
        # Denominator is R2's 100 bp BAM interval, not both mates or the candidate.
        for start, rival in ((2050, 'same_as_bam'), (2051, 'different_from_bam')):
            witnesses[1]['components'] = [r1, span('two', start, start + 100, 1)]
            expect('anchor_no_ranked_span', rival)
        for raw_count, rival in ((99, 'same_as_bam'), (60, 'same_as_bam'),
                                 (50, 'same_as_bam'), (49, 'unplaced')):
            witnesses[1]['components'] = [r1, span('two', 2000, 2000 + raw_count, 1)]
            expect('anchor_no_ranked_span', rival)
        joint_decoy = span('two', 1950, 2050, 1)
        joint_decoy['reads'] = [dict(start=0, end=100)] * 2
        witnesses[1]['components'] = [joint_decoy]
        expect('anchor_no_ranked_span', 'same_as_bam')
        witnesses[1]['components'] = [r1, decoy]
        witnesses.append(dict(score=7, components=[r2]))
        evidence['observed_competitors'] += 1
        self.assertEqual(expect('retained_true_span', 'mixed_mate_locus'), '2:same_as_bam,3:different_from_bam')
        evidence['best_competitor_score'] = 8
        expect('retained_true_span', 'untraced_at_score')
        evidence['best_competitor_score'] = 7
        witnesses.pop(1)
        evidence['observed_competitors'] -= 1
        expect('retained_true_span', 'different_from_bam')
        split_record = (records[0], (2, 'one', 1320, True, 'DNA', 0, 80),
                        (2, 'two', 2000, True, 'DNA', 80, 20, 42))
        expect('retained_true_span', 'different_from_bam', split_record, 'partial_read')
        # The erroneous mate/source record has 20 raw bases. Count the union of two rival pieces.
        for second, rival in ((3, 'same_as_bam'), (2, 'unplaced')):
            witnesses[1]['components'] = [r1, span('two', 2013, 2020, 1, raw_start=80),
                                          span('two', 2013 - second, 2013, 1, raw_start=87)]
            expect('anchor_no_ranked_span', rival, split_record, 'partial_read')
        joint = span('one', 1300, 1400, 1)
        joint['reads'] = [dict(start=0, end=100)] * 2
        witnesses[1]['components'] = [joint]
        expect('retained_true_span', 'different_from_bam')

    def test_joint_witness_subintervals_follow_the_mate_raw_direction(self):
        read = dict(start=0, end=100)
        component = dict(start=1000, end=1100, orientation='+', reads=[read, read])
        witness = {'components': [component]}
        self.assertEqual(score.project_witness(witness, 1, [(20, 40)])[0][2], (1060, 1080))
        self.assertEqual(score.project_witness(witness, 1, [(0, 100)])[0][2], (1000, 1100))
        component['orientation'] = '-'
        self.assertEqual(score.project_witness(witness, 1, [(20, 40)])[0][2], (1020, 1040))

    def test_witness_projection_omits_inserted_and_unobserved_bases(self):
        witness = {'components': [
            dict(start=1000, end=1030, orientation='+', reads=[dict(start=0, end=30), None]),
            dict(start=1040, end=1100, orientation='+', reads=[dict(start=40, end=100), None]),
            dict(start=1300, end=1400, orientation='+', reads=[None, dict(start=0, end=100)])]}
        parts = score.project_witness(witness, 0, [(20, 50)])
        self.assertEqual([p[1:] for p in parts], [((20, 30), (1020, 1030)), ((40, 50), (1040, 1050))])
        self.assertFalse(score.half_overlap(parts, [(1030, 1040)]))
        self.assertFalse(score.half_overlap(parts, [(1100, 1300)]))

    def test_one_right_base_is_not_complete(self):
        truth = self.truth('r', 'one:1000-1100:+:C2T:100=', mates=1)
        for length, name, metric in ((1, 'partial_recovery', 'unique_partial'),
                                     (99, 'partial_recovery', 'unique_partial'),
                                     (100, 'complete_correct', 'unique_right')):
            record = 1, 'one', 1000, False, 'C2T', 0, length
            _, result = self.place(truth, record)
            self.assertEqual(self.outcome(result), name)
            self.assertEqual(result['fragments']['all_units_touched_right'], [1, 1])
            self.assertEqual(result['units']['right_clipped'], [int(length < 100), 1])
            self.assertEqual(self.exhaustive(truth, record),
                             ('unique', {metric, 'unique_touched_right', 'unique_mapq20'}))

    def test_a_complete_mate_does_not_hide_a_clipped_one(self):
        truth = self.truth('r', 'one:1000-1400:+:C2T:400=')
        bases, result = self.place(truth, (1, 'one', 1000, False, 'C2T', 0, 100),
                                   (2, 'one', 1350, True, 'C2T', 0, 50))
        self.assertEqual(bases, {'correct': 150, 'unmapped': 50})
        self.assertEqual(self.outcome(result), 'partial_recovery')
        self.assertEqual(result['fragments']['all_units_touched_right'], [1, 1])

    def test_a_long_split_arm_does_not_hide_a_short_misplaced_one(self):
        truth = self.truth('r', 'one:1000-1080:+:C2T:80=;two:2000-2020:+:C2T:20=')
        for mapq, wrong in ((25, [1, 3]), (5, [0, 2])):
            _, result = self.place(truth, (1, 'one', 1000, False, 'C2T', 0, 80),
                                   (1, 'two', 2500, False, 'C2T', 80, 20, mapq),
                                   (2, 'one', 1000, True, 'C2T', 20, 80))
            self.assertEqual(self.outcome(result), 'any_wrong')
            self.assertEqual(result['fragments_majority']['correct'], [1, 1])
            self.assertEqual(result['units']['separable_wrong'], [1, 4])
            self.assertEqual(result['units']['unmapped'], [1, 4])
            self.assertEqual(result['units_by_mapq']['wrong_at_mapq20'], wrong)
            self.assertEqual(result['units_by_mapq'][f'MAPQ {score.mapq_bin(mapq)}'], [1, 1])

    def test_lower_cost_alternative(self):
        # The donor carries the base of the copy, so the copy explains the reads better.
        bases = list(self.sequences['one'][310:510].translate(CONVERT['C2T']))
        bases[90] = 'G'
        truth = self.truth('r', 'one:310-510:+:C2T:90=1X109=', bases=''.join(bases))
        found, result = self.place(truth, (1, 'two', 610, False, 'C2T', 0, 100), (2, 'two', 710, True, 'C2T', 0, 100))
        self.assertEqual(found, {'lower_cost_alt': 200})
        self.assertEqual(self.outcome(result), 'any_tie_no_wrong')

    def test_wrong_strand(self):
        truth = self.truth('r', 'one:1000-1200:+:C2T:200=')
        bases, _ = self.place(truth, (1, 'one', 1000, True, 'G2A', 0, 100), (2, 'one', 1100, False, 'G2A', 0, 100))
        self.assertEqual(bases, {'wrong_strand': 200})
        bases, _ = self.place(truth, *((*r[:4], 'G2A', *r[5:]) for r in self.PAIR))
        self.assertEqual(bases, {'wrong_strand': 200})

    def test_equal_cost_alternative(self):
        truth = self.truth('r', 'one:1500-1700:+:C2T:200=')
        bases, _ = self.place(truth, (1, 'two', 1500, False, 'C2T', 0, 100), (2, 'two', 1600, True, 'C2T', 0, 100))
        self.assertEqual(bases, {'equal_cost_alt': 200})
        # A clipped record must answer for the bases that it leaves out.
        clipped = self.truth('r', 'one:1750-1950:+:C2T:200=')
        bases, _ = self.place(clipped, (1, 'two', 1750, False, 'C2T', 0, 50))
        self.assertEqual(bases, {'separable_wrong': 50, 'unmapped': 150})

    def test_one_difference_separates_copies(self):
        # The copy has G for A. Only the converted G2A strand reads both as A.
        self.assertEqual((self.sequences['one'][400], self.sequences['two'][700]), ('A', 'G'))
        for chemistry, label in (('C2T', 'separable_wrong'), ('G2A', 'equal_cost_alt')):
            truth = self.truth('r', f'one:310-510:+:{chemistry}:200=')
            bases, _ = self.place(truth, (1, 'two', 610, False, chemistry, 0, 100),
                                  (2, 'two', 710, True, chemistry, 0, 100))
            self.assertEqual(bases, {label: 200})
        # A mate at the truth rules out a distant copy for the other mate.
        exact = self.truth('r', 'one:1500-1700:+:C2T:200=')
        bases, _ = self.place(exact, (1, 'one', 1500, False, 'C2T', 0, 100), (2, 'two', 1600, True, 'C2T', 0, 100))
        self.assertEqual(bases, {'correct': 100, 'separable_wrong': 100})

    def test_microhomology_equivalent_breakpoint(self):
        one, two = self.sequences['one'], self.sequences['two']
        # Find a junction whose next three bases agree on both sides, and the fourth does not.
        end, start = next((e, s) for e in range(1000, 1400) for s in range(2000, 2800)
                          if one[e:e + 3].translate(CONVERT['C2T']) == two[s:s + 3].translate(CONVERT['C2T'])
                          and 'C' not in one[e:e + 4] + two[s:s + 4] and one[e + 3] != two[s + 3])
        truth = self.truth('r', f'one:{end - 60}-{end}:+:C2T:60=;two:{start}-{start + 140}:+:C2T:140=')

        def shifted(n):
            return self.place(truth, (1, 'one', end - 60, False, 'C2T', 0, 60 + n),
                              (2, 'two', start + 40, True, 'C2T', 0, 100),
                              (1, 'two', start + n, False, 'C2T', 60 + n, 40 - n))[0]

        self.assertEqual(shifted(0), {'correct': 200})
        self.assertEqual(shifted(3), {'correct': 197, 'microhomology_equivalent': 3})
        self.assertEqual(shifted(4), {'correct': 196, 'microhomology_equivalent': 3, 'separable_wrong': 1})

    def test_false_overlap_and_split(self):
        truth = self.truth('r', 'one:1000-1400:+:C2T:400=')
        _, result = self.place(truth, (1, 'one', 1000, False, 'C2T', 0, 100), (2, 'one', 1080, True, 'C2T', 0, 100))
        self.assertEqual(result['structure']['false_overlap'], [1, 1])
        _, result = self.place(truth, (1, 'one', 1000, False, 'C2T', 0, 100), (2, 'two', 2000, True, 'C2T', 0, 100))
        self.assertEqual(result['structure']['false_split'], [1, 1])
        chimera = self.truth('r', 'one:1000-1100:+:C2T:100=;two:2000-2100:+:C2T:100=')
        _, result = self.place(chimera, (1, 'one', 1000, False, 'C2T', 0, 100))
        self.assertEqual(result['structure']['missed_split'], [1, 1])


class CallTest(Bench):
    def molecule(self, name, state, molecule=None):
        return self.truth(name, 'one:1000-1200:+:C2T:200=', molecule, f'one:1050:+:{state}')

    @staticmethod
    def call(name, state, position=1050, kind='complete'):
        return score.Call(name, 'one', position, '+', state, kind)

    def test_swapped_states(self):
        truths = [self.molecule('a', 'M'), self.molecule('b', 'U')]
        made, sites, result = self.calls(truths, [self.call('a', 'U'), self.call('b', 'M')])
        self.assertEqual((made, sites), ({'wrong_state': 2}, {'wrong_state': 2}))
        self.assertEqual(result['totals']['absolute_error'], [0, 2])

    def test_lost_molecule_hidden_by_a_double_count(self):
        truths = [self.molecule('a', 'M'), self.molecule('a2', 'M', 'a'), self.molecule('b', 'M')]
        made, sites, result = self.calls(truths, [self.call('a', 'M'), self.call('a2', 'M')])
        self.assertEqual(made, {'correct': 1, 'duplicate_double_count': 1})
        self.assertEqual(sites, {'correct': 1, 'no_call_or_lost': 1})
        self.assertEqual(result['totals']['absolute_error'], [0, 2])

    def test_over_merged_molecules(self):
        truths = [self.molecule('a', 'M'), self.molecule('b', 'M'), self.molecule('a2', 'M', 'a')]
        calls = [self.call('a', 'M')]
        for replaced_by, verdict in (('a', 'over_merged'), (None, 'discarded_unknown_rep')):
            made, sites, result = self.calls(truths, calls, {'a2': 'a', 'b': replaced_by})
            self.assertEqual((made, sites), ({'correct': 1}, {'correct': 1, verdict: 1}))
            self.assertEqual(result['totals']['absolute_error'], [1, 2])
        # Merging the copies of one molecule is right.
        self.assertEqual(self.calls(truths[::2], calls, {'a2': 'a'})[1], {'correct': 1})

    def test_fragment_represented_by_a_pair(self):
        truths = [self.molecule(name, 'M') for name in ('pair', 'copy', 'one_mate', 'lost')]
        trace = [dict(ordinal=i, name=t.name, quantification=dict(duplicate_of=of, represented_by_pair=by_pair))
                 for i, (t, of, by_pair) in enumerate(zip(truths, (None, 0, None, None), (False, False, True, False)))]
        discarded = score.discarded_reads(trace)
        self.assertEqual(discarded, {'copy': 'pair', 'one_mate': None})
        # Older traces have no such field.
        for fragment in trace:
            del fragment['quantification']['represented_by_pair']
        self.assertEqual(score.discarded_reads(trace), {'copy': 'pair'})
        made, sites, _ = self.calls(truths, [self.call('pair', 'M')], discarded)
        self.assertEqual(made, {'correct': 1})
        self.assertEqual(sites, {'correct': 1, 'over_merged': 1, 'discarded_unknown_rep': 1, 'no_call_or_lost': 1})

    def test_wrong_locus_variant_and_partial(self):
        truths = [self.molecule('a', 'M'), self.molecule('b', 'U')]
        truths[0].variants.add(('one', 1060, '+'))
        calls = [self.call('a', 'M', 1070), self.call('a', 'M', 1060), self.call('a', 'U', kind='unattributable')]
        made, sites, _ = self.calls(truths, calls)
        self.assertEqual(made, {'wrong_locus': 1, 'variant_site': 1, 'unattributable_partial': 1})
        self.assertEqual(sites, {'no_call_or_lost': 2})

    def test_verdicts_do_not_depend_on_the_order(self):
        truths = [self.molecule('a', 'M'), self.molecule('b', 'U')]
        calls = [self.call('c', 'M', kind='unattributable')]
        for discarded, verdict in (({}, 'no_call_or_lost'), ({'b': None}, 'discarded_unknown_rep'),
                                   ({'b': 'a'}, 'over_merged')):
            verdicts = []
            for ordered in (truths, truths[::-1]):
                made, _, result = self.calls(ordered, calls, discarded)
                self.assertEqual(made, {'unattributable_partial': 1})
                verdicts.append(score.site_verdicts({t.name: t for t in ordered}, calls, discarded)[0])
            self.assertEqual(verdicts[0], verdicts[1])
            site = 'one', 1050, '+'
            self.assertEqual(verdicts[0], {('a', *site): 'no_call_or_lost', ('b', *site): verdict})

    def test_paralog_bias(self):
        truths = [self.molecule('a', 'M'), self.molecule('b', 'U')]
        for t in truths:
            t.focus.add(('one', 1050, '+'))
        focus = self.calls(truths, [self.call('a', 'M')])[2]['focus']
        self.assertEqual(focus, {'M_recovered': [1, 1], 'U_recovered': [0, 1], 'sites_called': [1, 1],
                                 'beta_bias': 0.5})


class OracleTest(Bench):
    def test_placements_match_a_full_scan(self):
        reference = SmallReference(self.fasta)
        rng = random.Random(3)
        for case in range(24):
            reverse, chemistry = rng.choice(ROUTES['non-directional'])
            contig, start = rng.choice(['one', 'two']), rng.randrange(150, 1900)
            window = list(self.sequences[contig][start:start + 60].translate(CONVERT[chemistry]))
            for i in rng.sample(range(60), case % 4):
                window[i] = rng.choice('ACGT')
            bases = ''.join(window)
            expected = {}
            for at in range(len(reference.text) - 59):
                target = reference.text[at:at + 60]
                if '#' not in target and (edits := mismatches(bases, target, chemistry)) <= 4:
                    expected[at] = edits
            self.assertTrue(expected)
            self.assertEqual(reference.placements(bases, chemistry, 4), expected)

    def test_pairs(self):
        reference = SmallReference(self.fasta)
        fragment = self.sequences['one'][1500:1790].translate(CONVERT['C2T'])
        queries = [(0, fragment[:80]), (210, fragment[210:])]
        self.assertEqual(reference.rivals(queries, 'directional', 0),
                         [('one', 1500, 1710, False, 'C2T', 0), ('two', 1500, 1710, False, 'C2T', 0)])
        # An overlap fixes the distance between the mates.
        self.assertEqual(len(reference.rivals([(0, fragment[:80]), (40, fragment[40:120])], 'directional', 0)), 2)
        self.assertEqual(reference.rivals([(0, fragment[:80]), (41, fragment[40:120])], 'directional', 0), [])

    def one_edit(self, base):
        """Reads of one[310:510] with one edit, where the copy in `two` differs."""
        bases = list(self.sequences['one'][310:510].translate(CONVERT['C2T']))
        bases[90] = base
        truth = self.truth('r', 'one:310-510:+:C2T:90=1X109=', bases=''.join(bases))
        return self.exhaustive(truth, (1, 'one', 310, False, 'C2T', 0, 100), (2, 'one', 410, True, 'C2T', 0, 100))

    def test_a_rival_with_fewer_edits_is_better(self):
        self.assertEqual(self.one_edit(self.sequences['two'][700]),
                         ('better_alt', {'better_alt_right', 'better_alt_touched_right', 'better_alt_mapq20'}))

    def test_a_rival_with_as_many_edits_is_tied(self):
        # Neither copy has a T (or C) there.
        self.assertEqual(self.one_edit('T'), ('tied', {'tied_right', 'tied_touched_right', 'tied_mapq20'}))

    def small(self, sequence):
        path = Path(self.temp.name) / 'tandem.fa'
        path.write_text(f'>t\n{sequence}\n')
        return Fasta(path)

    def expected_pairs(self, sequence, queries, limit, max_gap):
        """Every placement of two separated mates, by trying all pairs of positions."""
        found = set()
        for reverse, chemistry in ROUTES['directional']:
            costs = [{at: mismatches(bases, sequence[at:at + len(bases)], chemistry)
                      for at in range(len(sequence) - len(bases) + 1)}
                     for bases in (revcomp(b) if reverse else b for _, b in queries)]
            sizes = [len(b) for _, b in queries]
            for x, first in costs[0].items():
                if first > limit:
                    continue
                for y, second in costs[1].items():
                    gap = x - y - sizes[1] if reverse else y - x - sizes[0]
                    if 0 <= gap <= max_gap and first + second <= limit:
                        found.add(('t', x, y, reverse, chemistry, first + second))
        return found

    def check_tandem(self, sequence, segment, limit, max_gap, count):
        fasta = self.small(sequence)
        start, end = segment
        fragment = sequence[start:end].translate(CONVERT['C2T'])
        queries = [(0, fragment[:60]), (len(fragment) - 60, fragment[-60:])]
        expected = self.expected_pairs(sequence, queries, limit, max_gap)
        self.assertEqual(len(expected), count)
        found = SmallReference(fasta).rivals(queries, 'directional', limit, max_gap)
        self.assertEqual(set(found), expected)
        self.assertEqual(len(found), len(expected))
        # The scorer must call the true segment tied, although one mate is where it should be.
        table = dict.fromkeys(TRUTH_COLUMNS, '.') | {
            'read_name': 'r', 'original_molecule_id': 'r', 'mode': 'directional', 'primer_trim': '0',
            'true_fragment_len': str(end - start), 'segments': f't:{start}-{end}:+:C2T:{end - start}='}
        truth = score.Truth(table, [fragment[:60], revcomp(fragment)[:60]], fasta.fetch)
        records = [Alignment('r', m, False, False, False, 60, m == 2, 'C2T',
                             [Block(0, 60, 't', at, m == 2, 'C2T')], '') for m, at in ((1, start), (2, end - 60))]
        details = score.score_placement({'r': truth}, {'r': records})[1]
        labels = score.score_exhaustive({'r': truth}, details, SmallReference(fasta))
        self.assertEqual(labels['exhaustive']['tied'], [1, 1])
        self.assertEqual(labels['exhaustive_tied']['tied_right'], [1, 1])

    def test_tandem_copy_within_50_bases(self):
        one, two = self.sequences['one'], self.sequences['two']
        # A repeat of a 40-base unit. The mates fit at 200 + 40i and 220 + 40j (i, j < 5), and 10 of
        # these pairs keep the order without overlap.
        sequence = one[1000:1200] + one[2000:2040] * 6 + two[2000:2200]
        for limit in (0, 2):
            self.check_tandem(sequence, (200, 360), limit, 1000, 10)

    def test_two_copies_of_the_second_mate(self):
        one, two = self.sequences['one'], self.sequences['two']
        mate = one[2100:2160]
        sequence = one[1000:1200] + two[2000:2050] + mate + two[2100:2130] + mate + two[2200:2400]
        for limit in (0, 2):
            self.check_tandem(sequence, (140, 310), limit, 1000, 2)

    def test_path_cost_counts_edits_and_gaps(self):
        one = self.sequences['one']
        read = one[1000:1050] + one[1055:1105]
        gapped = [Block(0, 50, 'one', 1000, False, 'DNA'), Block(50, 50, 'one', 1055, False, 'DNA')]
        everything = set(range(100))
        self.assertEqual(path_cost(self.fasta.fetch, read, gapped, everything), 1)
        self.assertEqual(path_cost(self.fasta.fetch, read, gapped, set(range(40))), 0)
        self.assertEqual(path_cost(self.fasta.fetch, read, gapped[:1], everything),
                         mismatches(read[50:], one[1050:1100], 'DNA'))
        # The same path in the other orientation.
        mirrored = [Block(100 - b.query - b.length, b.length, b.contig, b.start, True, 'DNA') for b in gapped]
        self.assertEqual(path_cost(self.fasta.fetch, revcomp(read), mirrored, everything), 1)

    def test_no_shift_without_microhomology(self):
        one, two = self.sequences['one'], self.sequences['two']
        end, start = next((e, s) for e in range(1000, 1100) for s in range(2000, 2100)
                          if one[e] != two[s] and one[e - 1] != two[s - 1])
        segments = parse_segments(f'one:{end - 50}-{end}:+:DNA:50=;two:{start}-{start + 50}:+:DNA:50=')
        fragment = one[end - 50:end] + two[start:start + 50]
        self.assertEqual(equivalent_shifts(self.fasta.fetch, fragment, segments), ({}, [0]))


class ParserTest(Bench):
    def test_bismark_calls(self):
        path = Path(self.temp.name) / 'CpG_CTOB_sample.txt.gz'
        path.write_bytes(gzip.compress(b'Bismark methylation extractor version v3\n'
                                       b'r1/1\t+\tone\t11\tZ\nr2\t-\tone\t12\tz\n'))
        self.assertEqual(list(score.bismark_calls([path])),
                         [score.Call('r1', 'one', 10, '-', 'M'), score.Call('r2', 'one', 11, '-', 'U')])

    def test_epibed_calls(self):
        path = Path(self.temp.name) / 'epi.bed'
        # Two filtered bases, M, an insertion of 2, a deletion of 3, and two U.
        path.write_text('one\t100\t109\tr1\t1\t+\tF2Mi2D3xU2\t.\tx9\n')
        calls = list(score.epibed_calls(path, lambda *_: '+'))
        self.assertEqual([(c.position, c.state) for c in calls], [(102, 'M'), (107, 'U'), (108, 'U')])

    def test_relocate_finds_the_original_read(self):
        reads = ['ACGTTGCAAC', 'GGATCCTTAA']
        # Trimmed by two bases, and flagged as the other mate and strand.
        record = Alignment('r', 1, False, False, False, 60, False, 'C2T', [Block(0, 5, 'one', 50, False, 'C2T')],
                           revcomp('ATCCTTAA'))
        moved = score.relocate(record, reads)
        self.assertEqual((moved.mate, moved.reverse), (2, True))
        self.assertEqual(moved.blocks, [Block(5, 5, 'one', 50, True, 'C2T')])


def binaries():
    if 'CITLALI_BIN' in os.environ:
        folder = Path(os.environ['CITLALI_BIN'])
        paths = folder / 'citlali', folder / 'citlali-bench-diag'
        missing = [str(path) for path in paths if not path.exists()]
        if missing:
            raise FileNotFoundError(f"CITLALI_BIN is set, but missing: {', '.join(missing)}")
        return paths
    for folder in (ROOT / 'target/release', ROOT / 'target/debug'):
        if (folder / 'citlali-bench-diag').exists() and (folder / 'citlali').exists():
            return folder / 'citlali', folder / 'citlali-bench-diag'
    return None


def write_seed_miss_fixture(out):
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


@unittest.skipUnless(binaries(), 'citlali and citlali-bench-diag are not built')
class EndToEndTest(unittest.TestCase):
    def test_seed_miss_fixture_with_score_command(self):
        citlali, diagnostic = binaries()
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            panel, index, run = tmp / 'panel', tmp / 'ref', tmp / 'run'
            write_seed_miss_fixture(panel)
            ref = panel / 'genome.fa'
            fasta = Fasta(ref)
            with fasta.data:
                self.assertEqual(fasta.contigs, {'truth': 400, 'decoy': 120})
                source, decoy = fasta.fetch('truth', 270, 302), fasta.fetch('decoy', 48, 80)
                mates = {n: revcomp(b) for n, b, _ in read_fastq(panel / 'R2.fastq.gz')}
                probe = mates['probe']
                self.assertEqual(source, mates['control'])
                self.assertEqual([i for i, (a, b) in enumerate(zip(source, probe)) if a != b], [7, 15, 23, 31])
                self.assertEqual(sum(a != b for a, b in zip(decoy, probe)), 5)
                self.assertEqual(decoy[:15], probe[:15])
            subprocess.run([citlali, 'prepare', ref, '--indexes', 'dna', '-o', index,
                            '-t', '1', '-m', '1GiB'], check=True, capture_output=True)
            subprocess.run([diagnostic, '--mode', 'dna', '-r', index, '-1', panel / 'R1.fastq.gz',
                            '-2', panel / 'R2.fastq.gz', '-o', run, '-t', '1', '-m', '1GiB'],
                           check=True, capture_output=True)
            subprocess.run([sys.executable, score.__file__, ref, panel, run, '-o', tmp / 'score'],
                           check=True, capture_output=True)
            result = json.loads((tmp / 'score' / 'score.json').read_text())
            wrong, admitted = result['units_by_mapq']['wrong_at_mapq20']
            # This is a reproducible challenge, not a requirement for the mapper to keep making the error.
            self.assertEqual(result['wrong_loci_at_mapq20']['different_locus'], [wrong, admitted])
            self.assertEqual(sum(n for n, _ in result['wrong_locus_search_evidence_whole_read'].values()), wrong)
            with (tmp / 'score' / 'wrong-mapq20.tsv').open() as file:
                cases = list(csv.DictReader(file, delimiter='\t'))
            self.assertEqual(len(cases), wrong)
            for case in cases:
                self.assertEqual((case['read'], case['mate'], case['scope']), ('probe', '2', 'whole_read'))
                self.assertEqual(case['min_displacement_bp'], '.')
                self.assertEqual(case['competitor'], 'unplaced')
                self.assertNotIn('unresolved_competitor', case)
                self.assertEqual(case['mate_placed_genomic_bases'], '32')
                self.assertEqual(case['truth_0based'], 'truth:270-302:-')
                self.assertEqual(case['bam_0based'], 'decoy:48-80:-')
            if cases:
                with gzip.open(run / 'stage_trace.jsonl.gz', 'rt') as lines:
                    probe_trace = next(f for f in map(json.loads, lines) if f['name'] == 'probe')
                witness = probe_trace['mapping']['placement']['witnesses'][0]
                for component, _, span in score.project_witness(witness, 1, [(0, 32)]):
                    if component['contig'] == 'decoy':
                        self.assertEqual(span, (48, 80))
                        break
                else:
                    self.fail('R2 footprint of the decoy witness was not traced')

            for mode in ('enlarged', 'injected'):
                arm = tmp / mode
                extra = ['--enlarge-budget'] if mode == 'enlarged' else ['--inject-truth', panel / 'truth.tsv.gz']
                subprocess.run([diagnostic, '--mode', 'dna', '-r', index, '-1', panel / 'R1.fastq.gz',
                                '-2', panel / 'R2.fastq.gz', '-o', arm, '-t', '1', '-m', '1GiB', *extra],
                               check=True, capture_output=True)
                subprocess.run([sys.executable, score.__file__, ref, panel, arm, '-o', arm],
                               check=True, capture_output=True)
                arm_result = json.loads((arm / 'score.json').read_text())
                self.assertEqual('wrong_loci_at_mapq20' in arm_result, mode == 'enlarged')
                with (arm / 'wrong-mapq20.tsv').open() as file:
                    n = len(list(csv.DictReader(file, delimiter='\t')))
                self.assertEqual(n, arm_result['units_by_mapq']['wrong_at_mapq20'][0] if mode == 'enlarged' else 0)


    def test_run(self):
        citlali, diagnostic = binaries()
        with tempfile.TemporaryDirectory() as temp:
            temp = Path(temp)
            generate.make_small_reference(temp)
            fasta = Fasta(temp / 'small.fa')
            regions = json.loads((temp / 'small.regions.json').read_text())
            subprocess.run([citlali, 'prepare', temp / 'small.fa', '-o', temp / 'ref', '-t', '2', '-m', '1GiB'],
                           check=True, capture_output=True)
            for panel in ('paralog_mu', 'indels_and_splits'):
                reads, run = temp / panel, temp / f'{panel}.run'
                generate.write_panel(fasta, regions, panel, 'dev', 1, 200, reads)
                subprocess.run([diagnostic, '--mode', 'directional', '-r', temp / 'ref', '-1', reads / 'R1.fastq.gz',
                                '-2', reads / 'R2.fastq.gz', '-o', run, '-t', '2', '-m', '1GiB'],
                               check=True, capture_output=True)
                calls = Counter((r['contig'], int(r['pos_0based']), r['state'])
                                for r in rows(run / 'molecule_cpg_calls.tsv.gz'))
                states = Counter(state for *_, state in calls.elements())
                if panel == 'paralog_mu':
                    # The copies differ only by a CpG that is TpG, so no state may be counted.
                    self.assertEqual(calls.total(), 0)
                else:
                    self.assertGreater(states['M'], 0)
                    self.assertGreater(states['U'], 0)
                expected = Counter()
                with gzip.open(run / 'methylation.cov.gz', 'rt') as lines:
                    for line in lines:
                        contig, start, _, _, m, u = line.split()
                        expected.update({(contig, int(start) - 1, s): int(n)
                                         for s, n in (('M', m), ('U', u)) if int(n)})
                self.assertEqual(calls, expected)
                self.assertTrue(json.loads((run / 'summary.json').read_text())['cov_gz_parity']['identical'])

                origins = audit(run)
                self.assertTrue(origins['coverage_adds_up_at_every_position'])
                if panel == 'indels_and_splits':
                    self.assertGreater(origins['calls_by_placement']['observed_split'].total(), 0)
                    self.assertGreater(origins['by_site_scope']['split_only']['sites'], 0)

                with gzip.open(run / 'stage_trace.jsonl.gz', 'rt') as lines:
                    trace = [json.loads(line) for line in lines]
                self.assertEqual(len(trace), 200)
                for fragment in trace:
                    mapping = fragment['mapping']
                    if mapping['placement'] is None:
                        self.assertEqual(mapping['primary_words']['words'], 0)
                        self.assertFalse(mapping['anchors'])
                        self.assertTrue(fragment['report']['search_limited'])
                        self.assertEqual(len(fragment['report']['segments']), 1)
                        self.assertTrue(fragment['report']['segments'][0]['evidence'])
                    else:
                        self.assertTrue(mapping['anchors'])
                        self.assertTrue(mapping['placement']['witnesses'])
                    for key in ('primary_words', 'masked_atoms'):
                        self.assertTrue(fragment['mapping'][key])
                    self.assertTrue(all(s['mapq'] is not None for s in fragment['report']['segments']))
                    self.assertIsNotNone(fragment['report']['physical_resolution'])
                    self.assertIsNotNone(fragment['quantification']['route'])

                result = score.evaluate(fasta, reads, 'citlali', run, SmallReference(fasta))
                self.assertEqual(set(result) - {'focus', 'notes'}, set(score.SECTIONS) - {'focus'})
                self.assertEqual(result['sites']['wrong_state'][0], 0)
                self.assertEqual(result['calls']['correct'][1], calls.total())
                table = score.markdown({panel: result})
                if panel == 'paralog_mu':
                    # Neither copy has a uniquely supported span. The saved tie flag
                    # applies to reported spans, while the trace retains both scores.
                    for f in trace:
                        report = f['report']
                        self.assertFalse(report['mapped'])
                        self.assertFalse(report['equal_best_distinct_identity'])
                        evidence = report['mapq_evidence']
                        self.assertEqual(evidence['best_score'], evidence['best_competitor_score'])
                        starts = {(w['components'][0]['contig'], w['components'][0]['start'])
                                  for w in f['mapping']['placement']['witnesses']
                                  if w['score'] == evidence['best_score']}
                        self.assertGreaterEqual(len(starts), 2)
                    fragment = trace[0]
                    runs = fragment['mapping']['placement']['witnesses'][0]['components']
                    winner = next(c for c in runs if c['reads'][0] is not None)
                    segment = SimpleNamespace(contig=winner['contig'], reverse=winner['orientation'] == '-',
                                              chemistry=winner['comparison'])
                    pos = winner['start']
                    offsets = winner['reads'][0]
                    raw = offsets['end'] - 1 if segment.reverse else offsets['start']
                    affected = {raw: (pos, (segment.contig, pos, segment.reverse, segment.chemistry, 0, 0))}
                    reported = {0: ((pos, pos + 1), [(raw, raw + 1)])}
                    evidence = score.wrong_locus_evidence(segment, 0, affected, reported, fragment)
                    self.assertNotEqual(evidence['truth_support'], 'trace_unavailable')
                    self.assertNotEqual(evidence['contender_witnesses'], '.')
                    self.assertEqual(evidence['competitor_score'], fragment['report']['mapq_evidence']['best_score'])
                    self.assertTrue(any(f['mapping']['masked_atoms']['state_dependent'] > 0 for f in trace))
                    for recovered in ('M_recovered', 'U_recovered'):
                        self.assertEqual(result['focus'][recovered][0], 0)
                        self.assertGreater(result['focus'][recovered][1], 0)
                    self.assertEqual(result['focus']['sites_called'][0], 0)
                    self.assertIn(panel, table)
                else:
                    self.assertIn('| `correct` |', table)


if __name__ == '__main__':
    unittest.main()
