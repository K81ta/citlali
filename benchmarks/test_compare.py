"""Positive controls for the comparator and placement scorer used by compare.py."""

import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from compare import aligned_bases, load_calls
from simulate import revcomp


@unittest.skipUnless(shutil.which('samtools') and shutil.which('biscuit'), 'requires samtools and BISCUIT')
class SoftClippedSplit(unittest.TestCase):
    def test_split_sequence_offsets_and_proper_pair_filter(self):
        # One proper control pair and one improper split pair. Its R1 bases
        # [0,50) come from A, [50,100) from B, with an unmethylated CpG on B.
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            a, b = [list('A' * 400) for _ in range(2)]
            for ref, pos in ((a, 10), (a, 225), (b, 16), (b, 105)):
                ref[pos:pos + 2] = 'CG'
            a, b = ''.join(a), ''.join(b)
            (d / 'ref.fa').write_text(f'>A\n{a}\n>B\n{b}\n')
            r1 = a[:50] + b[:16] + 'T' + b[17:50]
            r2 = b[80:180]

            def record(name, flag, ref, pos, cigar, mate_ref, mate_pos, length, seq, score):
                return (f'{name}\t{flag}\t{ref}\t{pos}\t60\t{cigar}\t{mate_ref}\t{mate_pos}\t{length}\t'
                        f'{seq}\t{"I" * len(seq)}\tAS:i:{score}\tNM:i:0\tYD:A:f\n')

            (d / 'pair.sam').write_text(
                '@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:A\tLN:400\n@SQ\tSN:B\tLN:400\n'
                + record('split', 97, 'A', 1, '50M50S', 'B', 81, 0, r1, 50)
                + record('proper', 99, 'A', 201, '50M', '=', 301, 150, a[200:250], 50)
                + record('proper', 147, 'A', 301, '50M', '=', 201, -150, a[300:350], 50)
                + record('split', 97 | 2048, 'B', 1, '50S50M', '=', 81, 0, r1, 50)
                + record('split', 145, 'B', 81, '100M', 'A', 1, 0, r2, 100))

            def run(*args):
                return subprocess.run(args, cwd=d, capture_output=True, text=True, check=True).stdout

            run('samtools', 'faidx', 'ref.fa')
            run('samtools', 'view', '--write-index', '-bo', 'pair.bam', 'pair.sam')
            reads = {'split': (r1, revcomp(r2)), 'proper': (a[200:250], revcomp(a[300:350]))}
            split = [(offset, place) for name, mate, offset, place, _ in aligned_bases([d / 'pair.bam'], reads)
                     if name == 'split' and mate == 0]
            self.assertEqual(split, [(i, ('A' if i < 50 else 'B', i % 50, '+')) for i in range(100)])
            for include_improper in (False, True):
                args = ['-p'] if include_improper else []
                run('biscuit', 'pileup', '-@', '1', *args, '-5', '0', '-3', '0', '-o', 'calls.vcf',
                    'ref.fa', 'pair.bam')
                (d / 'calls.bed').write_text(run('biscuit', 'vcf2bed', '-t', 'cg', '-c', 'calls.vcf'))
                expected = {('A', 225, 'M'): 1}
                if include_improper:
                    expected.update({('A', 10, 'M'): 1, ('B', 16, 'U'): 1, ('B', 105, 'M'): 1})
                self.assertEqual(load_calls(d / 'calls.bed'), expected)
