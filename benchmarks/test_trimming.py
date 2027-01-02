"""Check the actual FASTQs passed to the mapper, including MspI fill-in."""

import gzip
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from simulate import ADAPTERS, revcomp
from trimming import trim


class Trimming(unittest.TestCase):
    fragment = 'GGTGGGTTGGTTTGTTGGAAGGTTTGTGAGGATTGGAAGTGTGTGTGGGGG'

    def run_trim(self, method, clips, rrbs=False):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / 'trimmed'
            out.mkdir()
            reads = []
            for i, insert in enumerate((self.fragment, revcomp(self.fragment))[:len(clips)]):
                reads.append(Path(tmp) / f"mate {i}'s reads.fq.gz")
                with gzip.open(reads[-1], 'wt') as fastq:
                    # One read-through and one undersized insert without an adapter.
                    for name, seq in [('keep', insert + ADAPTERS[i][:14]), ('drop', insert[:19])]:
                        print('@' + name, seq, '+', 'I' * len(seq), sep='\n', file=fastq)

            def sh(command):
                subprocess.run(['bash', '-o', 'pipefail', '-ec', command], cwd=out, check=True,
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

            result = []
            for path in trim(sh, method, reads, out, clips, rrbs, 1):
                with gzip.open(path, 'rt') as fastq:
                    result.append(fastq.read().splitlines()[1::4])
            return result

    @unittest.skipUnless(shutil.which('trim_galore'), 'requires Trim Galore')
    def test_rrbs(self):
        self.assertEqual(self.run_trim('trim-galore', (0,), True), [[self.fragment[:-2]]])
        self.assertEqual(self.run_trim('trim-galore', (0, 0), True),
                         [[self.fragment[:-2]], [revcomp(self.fragment)[2:]]])

    @unittest.skipUnless(all(shutil.which(tool) for tool in ('trim_galore', 'cutadapt', 'fastp', 'adapterremoval')),
                         'requires all trimmers')
    def test_fixed_cut_and_adapters(self):
        for method in ('none', 'trim-galore', 'cutadapt', 'fastp', 'adapterremoval'):
            for clips in ((3,), (3, 0)):
                with self.subTest(method=method, clips=clips):
                    inserts = (self.fragment[3:], revcomp(self.fragment))
                    expected = [[s + (a[:14] if method == 'none' else '')]
                                for s, a in zip(inserts[:len(clips)], ADAPTERS)]
                    self.assertEqual(self.run_trim(method, clips), expected)
