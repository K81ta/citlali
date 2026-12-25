"""Truth geometry for the short false-overlap panel."""

import csv
import io
import random
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).parent))

import generate
from common import Fasta, parse_segments, revcomp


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
