#!/usr/bin/env python3
"""Planted failures: each kind of error must be reported as itself, with nothing else.

`python3 -m unittest discover -s benchmarks/placement_bench` runs everything. The end-to-end
test needs `citlali` and `citlali-bench-diag` in target/release or target/debug, or in the
directory named by CITLALI_BIN, and is skipped without them.
"""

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

sys.path.insert(0, str(Path(__file__).parent))

import generate
import score
from common import TRUTH_COLUMNS, Alignment, Block, Fasta, parse_segments, revcomp, rows
from oracle import CONVERT, ROUTES, SmallReference, equivalent_shifts, mismatches, path_cost

ROOT = Path(__file__).parents[2]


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

    def truth(self, name, segments, molecule=None, cpgs='.', bases=None, read=100, **row):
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
        return score.Truth(fields, [bases[:read], revcomp(bases)[:read]], self.fasta.fetch)

    def place(self, truth, *records):
        """Score records given as (mate, contig, start, reverse, chemistry, first offset, length)."""
        alignments = [Alignment(truth.name, mate, False, i > 1, False, 60, reverse, chemistry,
                                [Block(first, length, contig, start, reverse, chemistry)], '')
                      for i, (mate, contig, start, reverse, chemistry, first, length) in enumerate(records)]
        result, _ = score.score_placement({truth.name: truth}, {truth.name: alignments})
        bases = {k: n for k, (n, _) in result['bases'].items() if n}
        denominators = {d for _, d in result['bases'].values()}
        self.assertEqual(denominators, {sum(bases.values())})
        return bases, result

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

    def test_wrong_locus_and_unmapped(self):
        truth = self.truth('r', 'one:1000-1200:+:C2T:200=')
        bases, result = self.place(truth, (1, 'two', 2000, False, 'C2T', 0, 100), (2, 'two', 2100, True, 'C2T', 0, 80))
        self.assertEqual(bases, {'separable_wrong': 180, 'unmapped': 20})
        self.assertEqual(result['wrong_by_mapq']['MAPQ 60'], [180, 180])
        self.assertEqual(self.place(truth)[0], {'unmapped': 200})

    def test_wrong_strand(self):
        truth = self.truth('r', 'one:1000-1200:+:C2T:200=')
        bases, _ = self.place(truth, (1, 'one', 1000, True, 'G2A', 0, 100), (2, 'one', 1100, False, 'G2A', 0, 100))
        self.assertEqual(bases, {'wrong_strand': 200})
        bases, _ = self.place(truth, *((*r[:4], 'G2A', *r[5:]) for r in self.PAIR))
        self.assertEqual(bases, {'wrong_strand': 200})

    def test_indistinguishable_tie(self):
        truth = self.truth('r', 'one:1500-1700:+:C2T:200=')
        bases, _ = self.place(truth, (1, 'two', 1500, False, 'C2T', 0, 100), (2, 'two', 1600, True, 'C2T', 0, 100))
        self.assertEqual(bases, {'indistinguishable_tie': 200})
        # A clipped record must answer for the bases that it leaves out.
        clipped = self.truth('r', 'one:1750-1950:+:C2T:200=')
        bases, _ = self.place(clipped, (1, 'two', 1750, False, 'C2T', 0, 50))
        self.assertEqual(bases, {'separable_wrong': 50, 'unmapped': 150})

    def test_one_difference_separates_copies(self):
        # The copy has G for A. Only the converted G2A strand reads both as A.
        self.assertEqual((self.sequences['one'][400], self.sequences['two'][700]), ('A', 'G'))
        for chemistry, label in (('C2T', 'separable_wrong'), ('G2A', 'indistinguishable_tie')):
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
        for replaced_by in ('a', None):
            made, sites, result = self.calls(truths, calls, {'a2': 'a', 'b': replaced_by})
            self.assertEqual((made, sites), ({'correct': 1}, {'correct': 1, 'over_merged': 1}))
            self.assertEqual(result['totals']['absolute_error'], [1, 2])
        # Merging the copies of one molecule is right.
        self.assertEqual(self.calls(truths[::2], calls, {'a2': 'a'})[1], {'correct': 1})

    def test_wrong_locus_variant_and_partial(self):
        truths = [self.molecule('a', 'M'), self.molecule('b', 'U')]
        truths[0].variants.add(('one', 1060, '+'))
        calls = [self.call('a', 'M', 1070), self.call('a', 'M', 1060), self.call('a', 'U', kind='unattributable')]
        made, sites, _ = self.calls(truths, calls)
        self.assertEqual(made, {'wrong_locus': 1, 'variant_site': 1, 'unattributable_partial': 1})
        self.assertEqual(sites, {'unattributable_partial': 1, 'no_call_or_lost': 1})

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
                         [('one', 1500, False, 'C2T', 0), ('two', 1500, False, 'C2T', 0)])
        # An overlap fixes the distance between the mates.
        self.assertEqual(len(reference.rivals([(0, fragment[:80]), (40, fragment[40:120])], 'directional', 0)), 2)
        self.assertEqual(reference.rivals([(0, fragment[:80]), (41, fragment[40:120])], 'directional', 0), [])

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
    folders = [os.environ['CITLALI_BIN']] if 'CITLALI_BIN' in os.environ else [
        ROOT / 'target/release', ROOT / 'target/debug']
    for folder in map(Path, folders):
        if (folder / 'citlali-bench-diag').exists() and (folder / 'citlali').exists():
            return folder / 'citlali', folder / 'citlali-bench-diag'
    return None


@unittest.skipUnless(binaries(), 'citlali and citlali-bench-diag are not built')
class EndToEndTest(unittest.TestCase):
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
                self.assertGreater(calls.total(), 0)
                expected = Counter()
                with gzip.open(run / 'methylation.cov.gz', 'rt') as lines:
                    for line in lines:
                        contig, start, _, _, m, u = line.split()
                        expected.update({(contig, int(start) - 1, s): int(n) for s, n in (('M', m), ('U', u)) if int(n)})
                self.assertEqual(calls, expected)
                self.assertTrue(json.loads((run / 'summary.json').read_text())['cov_gz_parity']['identical'])

                with gzip.open(run / 'stage_trace.jsonl.gz', 'rt') as lines:
                    trace = [json.loads(line) for line in lines]
                self.assertEqual(len(trace), 200)
                for fragment in trace:
                    self.assertTrue(fragment['mapping']['anchors'])
                    self.assertTrue(fragment['mapping']['placement']['witnesses'])
                    for key in ('primary_words', 'rescue_words', 'rescue', 'masked_atoms'):
                        self.assertTrue(fragment['mapping'][key])
                    self.assertIsNotNone(fragment['report']['mapq'])
                    self.assertIsNotNone(fragment['report']['physical_resolution'])
                    self.assertIsNotNone(fragment['quantification']['route'])

                result = score.evaluate(fasta, reads, 'citlali', run, SmallReference(fasta))
                self.assertEqual(set(result) - {'focus', 'notes'}, set(score.SECTIONS) - {'focus'})
                self.assertEqual(result['sites']['wrong_state'][0], 0)
                self.assertEqual(result['calls']['correct'][1], calls.total())
                self.assertIn('| `correct` |', score.markdown({panel: result}))


if __name__ == '__main__':
    unittest.main()
