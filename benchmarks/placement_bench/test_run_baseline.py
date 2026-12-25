"""Rescoring must use the observed reads, truth and diagnostic files of the run."""

from contextlib import redirect_stdout
from io import StringIO
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import run_baseline
from common import write_gzip


class InlinePool:
    def __init__(self, threads):
        pass

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        pass

    map = staticmethod(map)


class RescoreTest(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        work = Path(temp.name)
        self.fasta = work / 'ref.fa'
        self.fasta.write_text('>dev_chr\nACGTACGT\nACGTACGT\n')
        self.regions = work / 'regions.json'
        self.regions.write_text('{"dev": {}}\n')
        self.binary = work / 'citlali-bench-diag'
        self.binary.write_bytes(b'first binary')
        self.out = work / 'out'
        self.manifest = self.out / 'manifest.json'
        self.scorer = 'source-at-run'
        self.dirty = False
        self.start_stub('output', side_effect=self.git)
        self.mapper = self.start_stub('execute', side_effect=self.write_run)
        generate = patch.object(run_baseline.generate, 'write_panel', side_effect=self.write_panel)
        generate.start()
        self.addCleanup(generate.stop)
        self.start_stub('ProcessPoolExecutor', InlinePool)
        self.evaluate = self.start_stub('evaluate_run', return_value={'totals': {'correct': [1, 1]}})

    def start_stub(self, name, *args, **kwargs):
        stub = patch.object(run_baseline, name, *args, **kwargs)
        self.addCleanup(stub.stop)
        return stub.start()

    def git(self, *args):
        if args == ('git', 'rev-parse', 'HEAD'):
            return self.scorer
        if args == ('git', 'status', '--porcelain'):
            return ' M score.py' if self.dirty else ''
        raise AssertionError(args)

    @staticmethod
    def write_panel(fasta, regions, panel, split, seed, pairs, out):
        out.mkdir(parents=True)
        write_gzip(out / 'R1.fastq.gz', '@r\nACGT\n+\nIIII\n')
        if run_baseline.generate.PANELS[panel][2]:
            write_gzip(out / 'R2.fastq.gz', '@r\nTGCA\n+\nIIII\n')
        write_gzip(out / 'truth.tsv.gz', 'read_name\tcontrol_tag\nr\toriginal\n')

    @staticmethod
    def write_run(command, log):
        out = command[command.index('-o') + 1]
        out.mkdir()
        for name in (*run_baseline.DIAGNOSTIC_EVIDENCE, *run_baseline.SAME_AS_PRODUCTION):
            (out / name).write_text('{"name":"r","payload":"original"}\n')

    def invoke(self, *args):
        argv = ['run_baseline.py', str(self.fasta), 'index', str(self.regions), str(self.out),
                '--pairs', '1', '--panels', 'wgbs_pe100', 'single_end', '--bench', str(self.binary),
                '--arm-panels', 'wgbs_pe100', *args]
        with patch.object(sys, 'argv', argv), redirect_stdout(StringIO()):
            run_baseline.main()

    def refuse(self, error):
        before = {name: (self.out / name).read_bytes()
                  for name in ('manifest.json', 'breakdown.json', 'breakdown.md')}
        self.evaluate.reset_mock()
        with self.assertRaisesRegex(SystemExit, error):
            self.invoke('--rescore')
        self.evaluate.assert_not_called()
        self.assertEqual(before, {name: (self.out / name).read_bytes() for name in before})

    def test_rescore_keeps_the_original_mapper_and_records_the_scorer(self):
        self.invoke()
        before = json.loads(self.manifest.read_text())
        self.assertEqual(self.mapper.call_count, 4)
        self.assertEqual(self.evaluate.call_count, 4)
        self.assertIn('reads/wgbs_pe100/R2.fastq.gz', before['evidence_sha256'])
        self.assertIsNone(before['evidence_sha256']['reads/single_end/R2.fastq.gz'])
        self.assertIn('runs/wgbs_pe100.injected/stage_trace.jsonl.gz', before['evidence_sha256'])
        self.binary.unlink()
        self.scorer = 'new-scorer'
        self.dirty = True
        self.invoke('--rescore')
        self.assertEqual(self.mapper.call_count, 4)
        self.assertEqual(self.evaluate.call_count, 8)
        after = json.loads(self.manifest.read_text())
        for key in ('revision', 'versions', 'uncommitted_changes', 'evidence_sha256', 'truth_md5'):
            self.assertEqual(after[key], before[key])
        self.assertEqual(after['scoring_revision'], 'new-scorer')
        self.assertTrue(after['scoring_uncommitted_changes'])

    def test_input_change_during_mapping_is_refused_before_recording_evidence(self):
        def change_input(command, log):
            self.write_run(command, log)
            write_gzip(command[command.index('-1') + 1], '@r\nTCGT\n+\nIIII\n')

        self.mapper.side_effect = change_input
        with self.assertRaisesRegex(SystemExit, 'inputs changed during mapping'):
            self.invoke()
        self.evaluate.assert_not_called()
        self.assertFalse(self.manifest.exists())

    def test_changed_read_bases_with_the_same_name_are_refused(self):
        self.invoke()
        write_gzip(self.out / 'reads/wgbs_pe100/R2.fastq.gz', '@r\nTGCT\n+\nIIII\n')
        self.refuse(r'evidence differs.*reads/wgbs_pe100/R2.fastq.gz')

    def test_stale_trace_with_the_same_read_name_is_refused(self):
        self.invoke()
        trace = self.out / 'runs/wgbs_pe100.baseline/stage_trace.jsonl.gz'
        trace.write_text('{"name":"r","payload":"stale"}\n')
        self.refuse(r'evidence differs.*runs/wgbs_pe100.baseline/stage_trace.jsonl.gz')

    def test_adding_an_unobserved_mate_is_refused(self):
        self.invoke()
        write_gzip(self.out / 'reads/single_end/R2.fastq.gz', '@r\nTGCA\n+\nIIII\n')
        self.refuse(r'evidence differs.*reads/single_end/R2.fastq.gz')

    def test_old_truth_digest_is_checked_and_old_manifests_are_refused(self):
        self.invoke()
        legacy = json.loads(self.manifest.read_text())
        legacy.pop('evidence_sha256')
        self.manifest.write_text(json.dumps(legacy))
        self.refuse('cannot verify this older manifest')
        write_gzip(self.out / 'reads/wgbs_pe100/truth.tsv.gz', 'read_name\tcontrol_tag\nr\tchanged\n')
        self.refuse('truth differs from the mapping run: wgbs_pe100')
