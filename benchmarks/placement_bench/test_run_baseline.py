"""Rescoring must use the observed reads, truth and diagnostic files of the run."""

from contextlib import redirect_stdout
from io import StringIO
import json
from pathlib import Path
import shutil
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
        self.generator = generate.start()
        self.addCleanup(generate.stop)
        self.start_stub('ProcessPoolExecutor', InlinePool)
        self.evaluate = self.start_stub('evaluate_run', side_effect=self.score_run)

    def start_stub(self, name, *args, **kwargs):
        stub = patch.object(run_baseline, name, *args, **kwargs)
        self.addCleanup(stub.stop)
        return stub.start()

    def git(self, *args):
        if args == ('git', 'rev-parse', 'HEAD'):
            return self.scorer
        if args == ('git', 'status', '--porcelain'):
            return ' M score.py' if self.dirty else ''
        if len(args) == 2 and args[1] == '--version':
            return 'citlali test'
        raise AssertionError(args)

    @staticmethod
    def write_panel(fasta, regions, panel, split, seed, pairs, out, adapter):
        out.mkdir(parents=True)
        write_gzip(out / 'R1.fastq.gz', '@r\nACGT\n+\nIIII\n')
        if run_baseline.generate.PANELS[panel][2]:
            write_gzip(out / 'R2.fastq.gz', '@r\nTGCA\n+\nIIII\n')
        write_gzip(out / 'truth.tsv.gz', 'read_name\tcontrol_tag\nr\toriginal\n')

    @staticmethod
    def write_run(command, log):
        out = command[command.index('-o') + 1]
        out.mkdir()
        for name in (*run_baseline.SCORED_OUTPUTS, *run_baseline.SAME_AS_PRODUCTION):
            (out / name).write_text('{"name":"r","payload":"original"}\n')

    @staticmethod
    def score_run(job):
        result = {'totals': {'correct': [1, 1]}}
        (job[2] / 'score.json').write_text(json.dumps(result))
        return result

    def invoke(self, *args):
        argv = ['run_baseline.py', str(self.fasta), 'index', str(self.regions), str(self.out),
                '--pairs', '1', '--panels', 'wgbs_pe100', 'single_end', '--bench', str(self.binary),
                '--arm-panels', 'wgbs_pe100', *args]
        with patch.object(sys, 'argv', argv), redirect_stdout(StringIO()):
            run_baseline.main()

    def refuse(self, error, *args):
        before = {name: (self.out / name).read_bytes()
                  for name in ('manifest.json', 'breakdown.json', 'breakdown.md')}
        self.evaluate.reset_mock()
        with self.assertRaisesRegex(SystemExit, error):
            self.invoke('--rescore', *args)
        self.evaluate.assert_not_called()
        self.assertEqual(before, {name: (self.out / name).read_bytes() for name in before})

    def test_rescore_keeps_the_original_mapper_and_records_the_scorer(self):
        self.invoke()
        before = json.loads(self.manifest.read_text())
        self.assertEqual(before['adapter'], 'truseq')
        self.assertEqual(self.mapper.call_count, 4)
        self.assertEqual(self.evaluate.call_count, 4)
        self.assertIn('reads/wgbs_pe100/R2.fastq.gz', before['evidence_sha256'])
        self.assertNotIn('reads/single_end/R2.fastq.gz', before['evidence_sha256'])
        self.assertIn('runs/wgbs_pe100.injected/stage_trace.jsonl.gz', before['evidence_sha256'])
        self.binary.unlink()
        self.scorer = 'new-scorer'
        self.dirty = True
        self.invoke('--rescore')
        self.assertEqual(self.mapper.call_count, 4)
        self.assertEqual(self.evaluate.call_count, 8)
        after = json.loads(self.manifest.read_text())
        for key in ('revision', 'versions', 'uncommitted_changes', 'evidence_sha256'):
            self.assertEqual(after[key], before[key])
        self.assertEqual(after['scoring_revision'], 'new-scorer')
        self.assertTrue(after['scoring_uncommitted_changes'])
        report = (self.out / 'breakdown.md').read_text()
        self.assertIn('Mapping checkout `source-at-run`.', report)
        self.assertIn('Scoring checkout `new-scorer` with local changes.', report)
        self.assertIn(before['versions']['citlali-bench-diag sha256'], report)

    def test_adapter_is_fixed_for_all_panels_and_checked_on_rescore(self):
        self.invoke('--adapter', 'elevate')
        self.assertEqual([call.kwargs['adapter'] for call in self.generator.call_args_list], ['elevate'] * 2)
        self.refuse('needs the settings of the mapping run: adapter')
        self.refuse('needs the settings of the mapping run: adapter', '--adapter', 'mgi')
        self.invoke('--rescore', '--adapter', 'elevate')
        self.assertEqual(json.loads(self.manifest.read_text())['adapter'], 'elevate')
        self.assertEqual(self.generator.call_count, 2)
        self.assertEqual(self.mapper.call_count, 4)

    def test_old_mixed_panel_is_not_assumed_to_be_truseq(self):
        self.invoke()
        legacy = json.loads(self.manifest.read_text())
        legacy.pop('adapter')
        self.manifest.write_text(json.dumps(legacy))
        self.refuse('cannot verify the adapter kit')

    def test_different_panels_get_a_settings_error_before_opening_evidence(self):
        self.invoke()
        self.refuse(r'needs the settings of the mapping run: arms, panels', '--panels', 'dna')

    def test_parity_mismatch_saves_scores_and_can_be_rescored_without_parity_files(self):
        def change_production(command, log):
            self.write_run(command, log)
            out = command[command.index('-o') + 1]
            if out.name == 'wgbs_pe100.production':
                (out / 'methylation.cov.gz').write_text('not the diagnostic counts')

        self.mapper.side_effect = change_production
        with self.assertRaisesRegex(SystemExit, 'diagnostic run differs from production'):
            self.invoke('--against', str(self.binary))

        before = json.loads(self.manifest.read_text())
        self.assertEqual(before['same_output_as_production'], {'wgbs_pe100': False, 'single_end': True})
        self.assertNotIn('truth_md5', before)
        self.assertTrue((self.out / 'breakdown.json').is_file())
        self.assertTrue((self.out / 'runs/wgbs_pe100.baseline/score.json').is_file())
        self.assertTrue(all(not key.endswith(run_baseline.SAME_AS_PRODUCTION) and '.production/' not in key
                            for key in before['evidence_sha256']))
        for panel in ('wgbs_pe100', 'single_end'):
            shutil.rmtree(self.out / 'runs' / f'{panel}.production')
        for run in (self.out / 'runs').iterdir():
            if run.is_dir():
                for name in run_baseline.SAME_AS_PRODUCTION:
                    (run / name).unlink()

        self.invoke('--rescore')
        self.assertEqual(self.mapper.call_count, 6)
        self.assertEqual(self.evaluate.call_count, 8)
        self.assertEqual(json.loads(self.manifest.read_text())['same_output_as_production'],
                         before['same_output_as_production'])

    def test_changed_read_bases_with_the_same_name_are_refused(self):
        self.invoke()
        write_gzip(self.out / 'reads/wgbs_pe100/R2.fastq.gz', '@r\nTGCT\n+\nIIII\n')
        self.refuse(r'evidence differs.*reads/wgbs_pe100/R2.fastq.gz')

    def test_stale_trace_with_the_same_read_name_is_refused(self):
        self.invoke()
        trace = self.out / 'runs/wgbs_pe100.baseline/stage_trace.jsonl.gz'
        trace.write_text('{"name":"r","payload":"stale"}\n')
        self.refuse(r'evidence differs.*runs/wgbs_pe100.baseline/stage_trace.jsonl.gz')

    def test_stray_r2_is_ignored_for_single_end_scoring(self):
        self.invoke()
        r2 = self.out / 'reads/single_end/R2.fastq.gz'
        for payload in (b'stray file', b'changed stray file'):
            r2.write_bytes(payload)
            self.invoke('--rescore')
            self.assertFalse(self.evaluate.call_args.args[0][3])
        self.assertEqual(self.mapper.call_count, 4)
        self.assertEqual(self.evaluate.call_count, 12)

    def test_missing_r2_is_refused_for_paired_scoring(self):
        self.invoke()
        (self.out / 'reads/wgbs_pe100/R2.fastq.gz').unlink()
        self.refuse(r'missing benchmark evidence:.*reads/wgbs_pe100/R2.fastq.gz')

    def test_changed_truth_is_refused(self):
        self.invoke()
        write_gzip(self.out / 'reads/wgbs_pe100/truth.tsv.gz', 'read_name\tcontrol_tag\nr\tchanged\n')
        self.refuse(r'evidence differs.*reads/wgbs_pe100/truth.tsv.gz')

    def test_old_manifests_without_fingerprints_are_refused(self):
        self.invoke()
        legacy = json.loads(self.manifest.read_text())
        legacy.pop('evidence_sha256')
        self.manifest.write_text(json.dumps(legacy))
        self.refuse('cannot verify this older manifest')
