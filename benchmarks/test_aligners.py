"""Check placement and molecule counting on PCR copies of one known fragment."""

import gzip
import random
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import aligners
import other_callers
from scoring import load_calls
from simulate import revcomp


@unittest.skipUnless(shutil.which('samtools'), 'requires samtools')
class ComparatorControls(unittest.TestCase):
    def check_fragment(self, tool, direction, paired, dedup):
        # A converted strand with an unmethylated CpG shared by the two mates.
        genome = ''.join(random.Random(42).choices('ACGT', k=10000))
        genome = genome[:4080] + 'CG' + genome[4082:]
        fragment = genome[4000:4160]
        if direction != 'dna':
            fragment = fragment.replace('C', 'T')
        if direction == 'pbat':
            fragment = revcomp(fragment)
        templates = [fragment]
        if tool in ('minibwa', 'bwa-meth', 'bsbolt'):
            # Opposite converted strands with identical endpoints must survive independently.
            templates.append(revcomp(genome[4000:4160]).replace('C', 'T'))
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            fasta = out / 'ref.fa'
            fasta.write_text(f'>ref\n{genome}\n')
            reads = []
            for i in range(2 if paired else 1):
                reads.append(out / f'mate{i}.fq.gz')
                with gzip.open(reads[-1], 'wt') as fq:
                    # BWA estimates the insert distribution only with enough pairs.
                    for strand, template in enumerate(templates):
                        seq = revcomp(template[-100:]) if i else template[:100]
                        for copy in range(8):
                            print(f'@copy{copy}_{strand}', seq, '+', 'I' * len(seq), sep='\n', file=fq)

            def sh(command):
                subprocess.run(['bash', '-o', 'pipefail', '-ec', command], cwd=out, check=True,
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

            module = other_callers if tool == 'bsbolt' else aligners
            bam, calls, fmt = module.run(sh, tool, fasta, reads, out, direction, 1, dedup)
            mapped = subprocess.check_output(['samtools', 'view', '-c', '-F', '0x904', bam])
            self.assertEqual(int(mapped), 8 * len(reads) * len(templates))
            if direction == 'dna' or tool == 'hisat-3n':
                self.assertEqual((calls, fmt), (None, None))
                return
            observed = load_calls(calls, fmt)
            for pos in range(4080, 4080 + len(templates)):
                self.assertEqual(observed['ref', pos, 'U'], 1 if dedup else 8)

    @unittest.skipUnless(shutil.which('bsbolt'), 'requires BSBolt')
    def test_bsbolt_preserves_both_strands(self):
        self.check_fragment('bsbolt', 'directional', True, True)

    @unittest.skipUnless(all(shutil.which(t) for t in ('bwameth.py', 'minibwa', 'MethylDackel')),
                         'requires both MethylDackel pipelines')
    def test_paired_overlap(self):
        for tool in ('bwa-meth', 'minibwa'):
            for dedup in (True, False):
                with self.subTest(tool=tool, dedup=dedup):
                    self.check_fragment(tool, 'directional', True, dedup)

    @unittest.skipUnless(shutil.which('abismal') and shutil.which('dnmtools'), 'requires Abismal and DNMTools')
    def test_complementary_pair(self):
        self.check_fragment('abismal', 'pbat', True, True)

    @unittest.skipUnless(shutil.which('hisat-3n'), 'requires HISAT-3N')
    def test_complementary_single(self):
        self.check_fragment('hisat-3n', 'pbat', False, False)

    @unittest.skipUnless(all(shutil.which(t) for t in ('bwa-mem2', 'minibwa', 'bowtie2')), 'requires DNA aligners')
    def test_dna(self):
        for tool in ('bwa-mem2', 'minibwa-dna', 'bowtie2'):
            with self.subTest(tool=tool):
                self.check_fragment(tool, 'dna', True, False)
