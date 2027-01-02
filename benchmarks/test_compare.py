"""Positive controls for the comparator and placement scorer used by compare.py."""

import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from scoring import aligned_bases, load_calls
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


class Matrix(unittest.TestCase):
    def test_protocol_eligibility(self):
        from compare import workflows

        def tools(name, paired=True, suite='main'):
            return {t for t, _ in workflows(name, paired, suite)}

        self.assertEqual(tools('wgbs'), tools('em-seq'))
        self.assertEqual(tools('pbat'), tools('wgbs'))
        self.assertEqual(tools('pbat-mixed'), tools('wgbs-mixed'))
        self.assertEqual(tools('pbat') - tools('pbat', False), {'bwa-meth', 'minibwa'})
        self.assertEqual(tools('pbat', False), tools('pbat-mixed'))
        self.assertEqual(tools('wgbs', suite='trimmers'), {'bismark', 'minibwa'})
        self.assertEqual(tools('pbat-mixed', suite='trimmers'), {'bismark'})
        self.assertEqual(tools('rrbs', suite='trimmers'), set())
        self.assertEqual({t for _, t in workflows('rrbs', True, 'main')}, {'trim-galore'})
        self.assertEqual(tools('dna'), {'citlali', 'minibwa-dna', 'bwa-mem2', 'bowtie2'})

    def test_native_count_coordinates(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'calls'
            for fmt, line in (
                ('coverage', 'chr 11 11 60 3 2'),
                ('bedgraph', 'track type=bedGraph\nchr 10 11 60 3 2'),
                ('cgmap', 'chr C 11 CG CG 0.6 3 5'),
                ('methratio', 'chr pos strand context ratio eff C CT\nchr 11 + CG 0.6 5 3 5'),
                ('dnmtools', 'chr 10 + CpG 0.6 5'),
            ):
                with self.subTest(fmt=fmt):
                    path.write_text(line + '\n')
                    self.assertEqual(load_calls(path, fmt), {('chr', 10, 'M'): 3, ('chr', 10, 'U'): 2})
            path.write_text('Contig Pos0 Pos1 Ref Call Flags Meth non_conv conv\n'
                            'chr 10 11 C C . . 3 0\nchr 12 13 G G . . 0 2\n'
                            'chr 21 22 T C . . 0 1\nchr 23 24 G G . . 1 0\n')
            self.assertEqual(load_calls(path, 'mextr'), {('chr', 10, 'M'): 3, ('chr', 11, 'U'): 2})
