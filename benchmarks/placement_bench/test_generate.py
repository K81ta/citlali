"""Sample adapter kits and truth geometry for false-overlap controls."""

import csv
import io
import json
import random
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).parent))

import generate
from common import Fasta, parse_segments, read_fastq, revcomp, rows


class SampleAdapters(unittest.TestCase):
    KITS = {
        'truseq': ('AGATCGGAAGAGCACACGTCTGAACTCCAGTCA', 'AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT'),
        'nextera': ('CTGTCTCTTATACACATCTCCGAGCCCACGAGAC', 'CTGTCTCTTATACACATCTGACGCTGCCGACGA'),
        'mgi': ('AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA', 'AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG'),
        'elevate': ('ATGTCGGAAGGTGTGCAGGCTACCGCTTGTCAACT', 'ATGTCGGAAGGTGTCTGGTGAGCCAATCCAGCACG'),
    }

    @classmethod
    def setUpClass(cls):
        temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        cls.root = Path(temp.name)
        generate.make_small_reference(cls.root)
        cls.fasta = Fasta(cls.root / 'small.fa')
        cls.regions = json.loads((cls.root / 'small.regions.json').read_text())

    def test_one_kit_per_sample_in_both_splits(self):
        def clean(rng, template, length, regime):
            return template[:length], 'I' * length

        for split in ('dev', 'eval'):
            for kit, adapters in self.KITS.items():
                with self.subTest(split=split, kit=kit):
                    out = self.root / split / kit
                    argv = ['generate.py', self.root / 'small.fa', self.root / 'small.regions.json', out,
                            '--panels', 'short_readthrough', '--split', split, '--pairs', '64']
                    if kit != 'truseq':
                        argv.extend(['--adapter', kit])
                    # Expose the kit on every molecule, before damage and sequencing errors.
                    with (
                        patch.object(sys, 'argv', list(map(str, argv))),
                        patch.object(generate, 'sequence', clean),
                        patch.object(generate, 'altered_adapter', lambda rng, seq, kind: seq),
                    ):
                        generate.main()
                    panel = out / 'short_readthrough'
                    truth = list(rows(panel / 'truth.tsv.gz'))
                    self.assertEqual(len(truth), 64)
                    for mate, adapter in enumerate(adapters, 1):
                        reads = read_fastq(panel / f'R{mate}.fastq.gz')
                        for row, (name, bases, _) in zip(truth, reads, strict=True):
                            self.assertEqual(name, row['read_name'])
                            start = int(row[f'adapter_start_r{mate}'])
                            self.assertEqual(bases[start:], (adapter + 'G' * 100)[:100 - start])
                        self.assertTrue(any(int(r['true_fragment_len']) + len(adapter) <= 100 for r in truth))

    def test_damage_preserves_the_selected_adapter_outside_the_affected_bases(self):
        rng = random.Random(23)
        for pair in self.KITS.values():
            for seq in pair:
                self.assertEqual(generate.altered_adapter(rng, seq, 'clean'), seq)
                for kind in ('mismatch', 'n', 'indel'):
                    damaged = generate.altered_adapter(rng, seq, kind)
                    self.assertTrue(damaged.endswith(seq[20:]))
                    if kind == 'indel':
                        self.assertEqual(abs(len(damaged) - len(seq)), 1)
                    else:
                        errors = sum(a != b for a, b in zip(damaged, seq, strict=True))
                        self.assertIn(errors, range(1, 4))
                        self.assertEqual(damaged.count('N'), int(kind == 'n'))

    def test_damage_and_false_controls_keep_the_same_truth_across_kits(self):
        for panel in ('short_readthrough', 'false_controls'):
            args = self.fasta, self.regions, panel, 'dev', 1, 100
            default_reads, truth = generate.generate(*args)
            for kit in self.KITS:
                reads, actual = generate.generate(*args, adapter=kit)
                self.assertEqual(actual, truth)
                if panel == 'false_controls' or kit == 'truseq':
                    self.assertEqual(reads, default_reads)
                else:
                    self.assertNotEqual(reads, default_reads)
            if panel == 'short_readthrough':
                for kind in ('clean', 'mismatch', 'n', 'indel'):
                    self.assertIn(f'read_through,{kind}', truth)
            else:
                for row in csv.DictReader(io.StringIO(truth), delimiter='\t'):
                    self.assertEqual((row['adapter_start_r1'], row['adapter_start_r2']), ('.', '.'))


class ShortFalseOverlap(unittest.TestCase):
    def test_outer_homology_does_not_make_adapter_or_overlapping_reads(self):
        rng = random.Random(233)
        genome = list(generate.random_bases(rng, 6000))
        first, distance, size = 1000, 260, 24
        repeat = generate.random_bases(rng, size)
        for start in (first, first + distance):
            genome[start:start + size] = repeat
        # Both copies of this repeat are clean, but they straddle an assembly gap.
        invalid = first + 1500
        for start in (invalid, invalid + distance):
            genome[start:start + size] = repeat
        genome[invalid + 100] = 'N'
        # An adapter-like sequence in the reference is still genomic truth.
        adapter = generate.ADAPTERS['truseq'][0]
        genome[first + size:first + size + len(adapter)] = adapter

        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / 'ref.fa'
            path.write_text('>dev_repeat\n' + ''.join(genome) + '\n')
            fasta = Fasta(path)
            regions = {'dev': {'direct': [['dev_repeat', invalid, distance, size]]}}
            with self.assertRaisesRegex(ValueError, 'needs unambiguous direct repeats'):
                generate.generate(fasta, regions, 'false_overlap_short', 'dev', 1, 1)
            regions['dev']['direct'].append(['dev_repeat', first, distance, size])
            with patch.object(generate, 'sequence', lambda rng, bases, n, regime: (bases[:n], 'I' * n)):
                reads, truth = generate.generate(fasta, regions, 'false_overlap_short', 'dev', 1, 32)
            mates = [{h[1:]: s for h, s in zip(f.splitlines()[::4], f.splitlines()[1::4])}
                     for f in reads]
            for row in csv.DictReader(io.StringIO(truth), delimiter='\t'):
                with self.subTest(pair=row['read_name']):
                    self.assertEqual(row['control_tag'], 'false_overlap_short')
                    self.assertEqual((row['adapter_start_r1'], row['adapter_start_r2']), ('.', '.'))
                    overlap = int(row['note'].removeprefix('outer_homology_'))
                    self.assertTrue(12 <= overlap <= size)
                    segment, = parse_segments(row['segments'])
                    self.assertTrue(first <= segment.start < first + size)
                    self.assertEqual(segment.end, segment.start + distance + overlap)
                    self.assertEqual(int(row['true_fragment_len']), distance + overlap)
                    template = fasta.fetch(segment.contig, segment.start, segment.end)
                    oriented = revcomp(template) if segment.reverse else template
                    r1, r2 = (mate[row['read_name']] for mate in mates)
                    self.assertEqual((len(r1), len(r2)), (100, 100))
                    self.assertGreaterEqual(len(oriented), len(r1) + len(r2))
                    self.assertEqual(r1, oriented[:len(r1)])
                    self.assertEqual(r2, revcomp(oriented[-len(r2):]))
                    self.assertEqual(r1[:overlap], revcomp(r2[:overlap]))
            self.assertTrue(any(adapter in read for mate in mates for read in mate.values()))


if __name__ == '__main__':
    unittest.main()
