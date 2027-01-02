"""Check both strands of native CpG files against the tutorial reference."""

import gzip
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from other_callers import run
from scoring import load_calls


class NativeCallers(unittest.TestCase):
    def check_calls(self, tool, direction, mates):
        example = Path(__file__).resolve().parents[1] / 'example'
        reads = [example / f'sample_R{i}.fastq.gz' for i in mates]
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / ('long-path-' * 12)
            out.mkdir()
            fasta = out / 'ref.fa'
            fasta.write_bytes(gzip.decompress((example / 'genome.fa.gz').read_bytes()))
            ref = ''.join(fasta.read_text().splitlines()[1:])

            def sh(command):
                subprocess.run(['bash', '-o', 'pipefail', '-ec', command], cwd=out, check=True,
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

            bam, counts, fmt = run(sh, tool, fasta, reads, out, direction, 2, len(reads) == 2)
            subprocess.run(['samtools', 'quickcheck', bam], check=True)
            calls = load_calls(counts, fmt)
            self.assertEqual({state for _, _, state in calls}, {'M', 'U'})
            positions = {pos for _, pos, _ in calls}
            self.assertEqual({ref[p] for p in positions}, {'C', 'G'})
            for p in positions:
                start = p if ref[p] == 'C' else p - 1
                self.assertEqual(ref[start:start + 2], 'CG')

    @unittest.skipUnless(shutil.which('gemBS'), 'requires gemBS')
    def test_gembs_complementary_pair(self):
        self.check_calls('gembs', 'pbat', [2, 1])

    @unittest.skipUnless(shutil.which('bsbolt'), 'requires BSBolt')
    def test_bsbolt_undirected_single(self):
        self.check_calls('bsbolt', 'non-directional', [2])

    @unittest.skipUnless(shutil.which('bsmap'), 'requires BSMAP')
    def test_bsmap_directional_pair(self):
        self.check_calls('bsmap', 'directional', [1, 2])
