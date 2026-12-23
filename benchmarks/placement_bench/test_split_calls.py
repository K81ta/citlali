import gzip
import json
import tempfile
import unittest
from pathlib import Path

from split_calls import audit


class SplitCallTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.run_dir = Path(directory.name)
        records = [
            (1, 'shared_name', [], 1),
            (2, 'shared_name', ['observed_split'], 2),
            (3, 'separated', ['unobserved_transition'], 2),
            (4, 'split_partial', ['observed_split'], 2),
        ]
        with gzip.open(self.run_dir / 'stage_trace.jsonl.gz', 'wt') as out:
            for ordinal, name, transitions, n in records:
                out.write(json.dumps({'ordinal': ordinal, 'name': name,
                                      'report': {'mapped': True, 'segments': [{}] * n, 'transitions': transitions}}) + '\n')
        with gzip.open(self.run_dir / 'molecule_cpg_calls.tsv.gz', 'wt') as out:
            out.write('read_name\tglobal_ordinal\tgroup_ordinal\tcontig\tpos_0based\tstrand\tstate\tattribution_kind\n')
            for fields in (
                ('shared_name', 1, 20, 'one', 2, '+', 'M', 'complete'),
                ('shared_name', 1, 20, 'one', 8, '-', 'U', 'complete'),
                ('shared_name', 2, 22, 'one', 2, '+', 'U', 'complete'),
                ('shared_name', 2, 22, 'two', 0, '-', 'M', 'complete'),
                ('shared_name', 2, 22, 'two', 4, '-', 'M', 'complete'),
                ('separated', 3, 23, 'two', 4, '-', 'U', 'partial_opposite'),
                ('split_partial', 4, 24, 'one', 14, '+', 'U', 'unattributable'),
            ):
                out.write('\t'.join(map(str, fields)) + '\n')
        self.coverage = [('one', 3, 1, 1), ('one', 9, 0, 1), ('one', 15, 0, 1),
                         ('two', 1, 1, 0), ('two', 5, 1, 1)]
        self.write_coverage()

    def write_coverage(self):
        with gzip.open(self.run_dir / 'methylation.cov.gz', 'wt') as out:
            for contig, base, m, u in reversed(self.coverage):
                out.write(f'{contig}\t{base}\t{base}\t0\t{m}\t{u}\n')

    def test_scopes_and_parity(self):
        sites = self.run_dir / 'sites.tsv'
        result = audit(self.run_dir, sites)
        self.assertTrue(result['coverage_adds_up_at_every_position'])
        self.assertEqual(result['calls_by_placement'], {
            'single_source': {'M': 1, 'U': 1}, 'observed_split': {'M': 2, 'U': 1},
            'unobserved_transition': {'M': 0, 'U': 1}, 'unclassified': {'M': 0, 'U': 1},
        })
        self.assertEqual({s: v['sites'] for s, v in result['by_site_scope'].items()},
                         {'shared': 1, 'split_only': 1, 'single_source_only': 1, 'other': 2})
        self.assertEqual(result['shared_site_agreement_not_truth']['mean_absolute_beta_difference'], 1.)
        self.assertIn('two\t0\tsplit_only\t0\t0\t1\t0\t0\t0\t0\t0\n', sites.read_text())

    def test_opposite_strand_reference_bases_stay_separate(self):
        journal = self.run_dir / 'molecule_cpg_calls.tsv.gz'
        with gzip.open(journal, 'rt') as f:
            text = f.read()
        with gzip.open(journal, 'wt') as f:
            f.write(text.replace('two\t0\t-\tM', 'one\t3\t-\tM'))
        self.coverage[-2] = 'one', 4, 1, 0
        self.write_coverage()
        sites = self.run_dir / 'sites.tsv'
        result = audit(self.run_dir, sites)
        self.assertEqual(result['by_site_scope']['shared']['sites'], 1)
        self.assertIn('one\t2\tshared\t1\t0\t0\t1\t0\t0\t0\t0\n', sites.read_text())
        self.assertIn('one\t3\tsplit_only\t0\t0\t1\t0\t0\t0\t0\t0\n', sites.read_text())

    def test_wrong_ordinal_is_not_rescued_by_a_matching_read_name(self):
        journal = self.run_dir / 'molecule_cpg_calls.tsv.gz'
        with gzip.open(journal, 'rt') as f:
            lines = f.readlines()
        lines[1], lines[3] = lines[3], lines[1]
        with gzip.open(journal, 'wt') as f:
            f.writelines(lines)
        with self.assertRaisesRegex(ValueError, 'not in global ordinal order'):
            audit(self.run_dir)

    def test_global_parity_cannot_hide_a_site_mismatch(self):
        sites = self.run_dir / 'sites.tsv'
        self.coverage[1] = ('one', 10, 0, 1)
        self.write_coverage()
        with self.assertRaisesRegex(ValueError, 'do not add up to coverage at one:8'):
            audit(self.run_dir, sites)
        self.assertFalse(sites.exists())


if __name__ == '__main__':
    unittest.main()
