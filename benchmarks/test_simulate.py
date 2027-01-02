"""Check the truth independently of any mapper or methylation caller."""

import gzip
import tempfile
import unittest
from pathlib import Path

from simulate import READ_LENGTH, simulate, write_panel


class SimulatedLibraries(unittest.TestCase):
    def test_mixed_strands_and_single_end_coverage(self):
        # On this reference a CpG cytosine is even on + and odd on -.
        genome = {'ref': 'CG' * 1000}
        for condition in ('wgbs-mixed', 'pbat-mixed'):
            for single in (False, True):
                complementary = 0
                for name, reads, row in simulate(genome, condition, 40, 1, single):
                    _, original, clip, segment, cpgs = row
                    _, interval, strand = segment.split(':')
                    start, end = map(int, interval.split('-'))
                    calls = {int(call.split(':')[1]) for call in cpgs.split(',')}
                    parity = min(calls) % 2
                    complementary += parity != (strand == '-')
                    positions = list(range(start, end))[::1 if strand == '+' else -1]
                    covered = set(positions[int(clip):READ_LENGTH])
                    if single:
                        self.assertEqual(original, name)
                    else:
                        covered.update(positions[::-1][int(clip):READ_LENGTH])
                    self.assertEqual(calls, {p for p in covered if p % 2 == parity})
                self.assertEqual(complementary, 20)

    def test_rrbs_keeps_original_cpg_and_excludes_fill_in(self):
        genome = {'ref': 'CCGG' + 'A' * 60 + 'CCGG'}
        for name, reads, row in simulate(genome, 'rrbs', 3, 4):
            _, original, _, segment, cpgs = row
            self.assertEqual(name, original)
            self.assertEqual(segment[:-1], 'ref:1-67:')
            self.assertEqual(cpgs.rsplit(':', 1)[0], 'ref:1' if segment.endswith('+') else 'ref:66')
            self.assertEqual(reads[0][0][64:66], 'TG')
            self.assertEqual(reads[1][0][:2], 'CA')

    def test_single_end_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            write_panel({'ref': 'CG' * 1000}, 'pbat', 3, 4, out, single=True)
            self.assertEqual({p.name for p in out.iterdir()}, {'R1.fastq.gz', 'truth.tsv.gz'})
            with gzip.open(out / 'R1.fastq.gz', 'rt') as reads:
                self.assertEqual(len(reads.readlines()), 12)
