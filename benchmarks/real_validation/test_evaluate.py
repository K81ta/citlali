import gzip
import json
import random
import re
import tempfile
import unittest
from pathlib import Path

import evaluate
import hairpin_proxy

HERE = Path(__file__).parent


def sam(name, flag=0, pos=101, mapq=40, cigar='50M', *tags, contig='chr1'):
    return '\t'.join([name, str(flag), '*' if flag & 4 else contig, str(pos), str(mapq), cigar, '*', '0', '0', '*', '*', *tags])


UNMAPPED = {'flag': 4, 'pos': 0, 'mapq': 0, 'cigar': '*'}


class Files(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.folder = Path(folder.name)

    def write(self, name, *lines):
        path = self.folder / name
        text = ''.join(f'{line}\n' for line in lines)
        path.write_bytes(gzip.compress(text.encode()) if name.endswith('.gz') else text.encode())
        return str(path)

    def fastq(self, name, reads):
        return self.write(name, *(line for n, bases, q in reads for line in (f'@{n}', bases, '+', q * len(bases))))


class Reads(Files):
    def test_names_of_both_mates_and_of_bismark_agree(self):
        for name in ('SRR1.7', 'SRR1.7/1', 'SRR1.7_1/1', 'SRR1.7_2:N:0:ACGT', 'SRR1.7 1:N:0:ACGT'):
            self.assertEqual(evaluate.read_name(name), 'SRR1.7')
        self.assertEqual(evaluate.read_name('run_1_22'), 'run_1_22')

    def test_soft_clips_and_splits_are_separate(self):
        test = self.write('test.sam', '@HD\tVN:1.6', sam('full'), sam('clip', cigar='30M20S'), sam('base'),
                          sam('split', 0, 101, 40, '30M20S', 'SA:Z:chr2,5,+,30S20M,40,0;'),
                          sam('split', 2048, 5, 40, '30H20M', 'SA:Z:chr1,101,+,30M20S,40,0;', contig='chr2'),
                          sam('none', **UNMAPPED))
        baseline = self.write('base.sam', *(sam(n, **UNMAPPED) for n in ('full', 'clip', 'split')), sam('base'),
                              sam('none'))
        report = evaluate.recovery_report([test], [baseline])
        self.assertEqual(report['reads'], {'full_length': 2, 'soft_clipped': 1, 'split': 1, 'unmapped_by_mapper': 1})
        self.assertEqual(report['gained'], {'full_length': 1, 'soft_clipped': 1, 'split': 1})
        self.assertEqual(report['lost'], {'full_length': 1})
        self.assertEqual(report['both_mapped'], {'full_length->full_length': 1})
        self.assertEqual(report['bases']['soft_clipped'], {'aligned': 30, 'inserted': 0, 'clipped': 20})
        self.assertEqual(report['bases']['split'], {'aligned': 50, 'inserted': 0, 'clipped': 0})
        self.assertEqual(evaluate.recovery_report([test], min_clip=21)['reads']['full_length'], 3)

    def test_single_end_rescue_of_r2_joins_the_pair(self):
        pair = self.write('pair.sam', sam('a_1:N:0:X', 99), sam('a_2:N:0:X', 147))
        single = self.write('single2.sam', sam('b_2:N:0:X'))
        self.assertEqual(set(evaluate.load_reads([pair, f'2={single}'], evaluate.alignment_class)),
                         {('a', 1), ('a', 2), ('b', 2)})

    def test_swapped_mates_of_a_pbat_pair(self):
        pair = self.write('pair=x.sam', sam('a', 147), sam('a', 99, cigar='40M10S'))
        self.assertEqual(evaluate.load_reads([f'swap={pair}'], evaluate.alignment_class),
                         {('a', 1): 'full_length', ('a', 2): 'soft_clipped'})

    def test_a_mate_in_two_files_is_adopted_once(self):
        first, second = self.write('a.sam', sam('x')), self.write('b.sam', sam('x', pos=5001))
        report = evaluate.recovery_report([first, second])
        self.assertEqual(report['reads'], {'full_length': 1})
        self.assertEqual(report['bases'], {'full_length': {'aligned': 50, 'inserted': 0, 'clipped': 0}})

    def test_supplementary_records_come_from_the_adopted_file(self):
        tag = 'SA:Z:chr2,5,+,40S60M,40,0;'
        unmapped = self.write('a.sam', sam('x', **UNMAPPED))
        adopted = self.write('b.sam', sam('x', 0, 101, 40, '40M60S', tag))
        other = self.write('c.sam', sam('x', 0, 101, 40, '40M60S', tag), sam('x', 2048, 5, 40, '40H60M'))
        report = evaluate.recovery_report([unmapped, adopted, other])
        self.assertEqual(report['bases']['split'], {'aligned': 40, 'inserted': 0, 'clipped': 60})
        self.assertEqual(report['split_reads_with_missing_supplementary'], 1)
        self.assertIn('SA lists pieces', report['split_caveat'])

    def test_split_pieces_share_the_read_coordinates(self):
        tag = 'SA:Z:chr2,5,+,40S60M,40,0;'
        for name, primary, pieces, expected in (
                ('adjacent', (0, '40M60S'), [(2048, '40H60M')], (100, 0, 0)),
                ('overlap', (0, '50M50S'), [(2048, '40H60M')], (100, 0, 0)),
                ('opposite strands', (0, '40M60S'), [(2064, '60M40H')], (100, 0, 0)),
                ('gap', (16, '60S40M'), [(2064, '50M50H')], (90, 0, 10)),
                ('insertion', (0, '20M5I15M60S'), [(2048, '40H60M')], (95, 5, 0)),
                ('ignored', (0, '40M60S'), [(2048, '40H60M'), (256, '100M'), (2052, '100M')], (100, 0, 0))):
            with self.subTest(name):
                flag, cigar = primary
                path = self.write('s.sam', *(sam('x', f, 5, 40, c) for f, c in pieces),
                                  sam('x', flag, 101, 40, cigar, tag))
                report = evaluate.recovery_report([path])
                self.assertEqual(report['reads'], {'split': 1})
                self.assertEqual(tuple(report['bases']['split'].values()), expected)
                self.assertEqual(report['split_reads_with_missing_supplementary'], 0)

    def test_fixed_input_cohort(self):
        def reads(name, names, mate):
            return self.fastq(name, [(f'{n} {mate}/{mate}', 'ACGT', 'I') for n in names])

        names = ('mapped', 'unmapped', 'trimmed', 'missing')
        kept = [n for n in names if n != 'trimmed']
        raw = [reads(f'raw{m}.fq', names, m) for m in (1, 2)]
        cut = [reads(f'cut{m}.fq.gz', kept, m) for m in (1, 2)]
        test = self.write('t.sam', *(sam('mapped', f) for f in (99, 147)), *(sam('unmapped', f) for f in (77, 141)),
                          sam('stranger'))
        base = self.write('b.sam', sam('missing', 99), sam('unmapped', 77, 0, 0, '*'))
        report = evaluate.recovery_report([test], [base], input_fastq=raw, trimmed_fastq=cut)
        self.assertEqual((report['denominator_source'], report['denominator_reads']), ('input_fastq_cohort', 8))
        self.assertEqual(report['reads'], {'full_length': 2, 'unmapped_by_mapper': 2, 'removed_by_preprocessing': 2,
                                           'missing_from_output': 2})
        self.assertEqual((report['gained_from'], report['lost_to']),
                         ({'missing_from_output': 2}, {'missing_from_output': 1}))
        self.assertEqual((report['output_reads_outside_input'], report['bases']['full_length']['aligned']), (1, 100))
        self.assertNotIn('caveat', report)

        report = evaluate.gains_report([test], [base], input_fastq=[f'2={raw[1]}', f'1={raw[0]}'])
        self.assertEqual(report['reads'], {'clear': 2, 'unmapped_by_mapper': 2, 'missing_from_output': 4})
        self.assertIn('also holds reads removed by preprocessing', report['caveat'])

        report = evaluate.gains_report([test], [base], input_fastq=raw, baseline_trimmed_fastq=cut)
        self.assertEqual(report['reads']['missing_from_output'], 4)

    def test_sam_union_is_named_as_the_denominator(self):
        path = self.write('t.sam', sam('a'), sam('b', **UNMAPPED))
        for report in (evaluate.recovery_report([path]), evaluate.gains_report([path], [path])):
            self.assertEqual((report['denominator_source'], report['denominator_reads']), ('sam_union_only', 2))
            self.assertIn('hidden', report['caveat'])

    def test_cohort_input_errors(self):
        raw = self.fastq('raw.fq', [('a', 'ACGT', 'I')])
        other = self.fastq('other.fq', [('b', 'ACGT', 'I')])
        test = [self.write('t.sam', sam('a'))]
        for message, options in (('needs the input', {'trimmed_fastq': [raw]}),
                                 ('lacks', {'input_fastq': [raw], 'trimmed_fastq': [other]}),
                                 ('twice', {'input_fastq': [f'1={raw}', f'1={raw}']}),
                                 ('mark every', {'input_fastq': [raw, f'2={raw}']})):
            with self.subTest(message), self.assertRaisesRegex(ValueError, message):
                evaluate.recovery_report(test, **options)

    def test_gains_by_evidence(self):
        citlali = self.write(
            'c.sam', sam('clear', 0, 101, 21, '50M', 'ZT:i:0'), sam('limited', 0, 101, 20, '40M10S', 'ZT:i:0'),
            sam('tied', 0, 101, 0, '50M', 'ZT:i:1'), sam('shared', 0, 101, 60, '50M', 'ZT:i:0'),
            sam('lost', **UNMAPPED))
        baseline = self.write('b.sam', sam('shared'), sam('lost'))
        report = evaluate.gains_report([citlali], [baseline])
        self.assertEqual(report['gained'], {'clear': 1, 'ambiguous': 1, 'search_limited_proxy': 1})
        self.assertEqual(report['gained_by_alignment'], {
            'ambiguous/full_length': 1, 'clear/full_length': 1, 'search_limited_proxy/soft_clipped': 1})
        self.assertEqual((report['lost'], report['reads']['clear']), (1, 2))


class PolyG(Files):
    def test_tail_length(self):
        self.assertEqual(evaluate.tail_length('ACTAT' + 'G' * 12, 'G'), 12)
        self.assertEqual(evaluate.tail_length('ACTAT' + 'G' * 9, 'G'), 0)
        self.assertEqual(evaluate.tail_length('ACTAT' + 'G' * 10 + 'A' + 'G' * 9, 'G'), 20)
        self.assertEqual(evaluate.tail_length('G' * 12 + 'ACTAT', 'G'), 0)
        self.assertEqual(evaluate.tail_length('G' * 30, 'G'), 30)

    def test_prevalence_and_impact(self):
        body = 'ACTATCATTACTATCATTACACT'
        r1 = self.fastq('r1.fastq.gz', [('a 1/1', body + 'G' * 16, 'I'), ('b 1/1', body, 'I'),
                                        ('c 1/1', 'ACT' + 'G' * 20, 'I'), ('d 1/1', body + 'A' * 15, 'I')])
        r2 = self.fastq('r2.fastq', [(n, body, 'I') for n in 'abcd'])
        mapped = self.write('m.sam', sam('a', **UNMAPPED), sam('b'), sam('c'), sam('d'))
        report = evaluate.polyg_report([r1, r2], [mapped])
        self.assertEqual((report['R1']['polyg_reads'], report['R1']['polyg_fraction']), (2, 0.5))
        self.assertEqual(report['R1']['polyg_length_bins'], {10: 1, 20: 1})
        self.assertAlmostEqual(report['R1']['polyg_base_fraction'], 36 / (39 + 23 + 23 + 38))
        self.assertEqual(report['R1']['polyg_mean_quality'], 40)
        self.assertEqual(report['R1']['reads_below_min_length_without_tail'], 1)
        self.assertEqual(report['R1']['other_base_tail_reads'], {'A': 1, 'C': 0, 'T': 0})
        self.assertEqual(report['R1']['mapped_fraction'], {'with_tail': 0.5, 'without_tail': 1.0})
        self.assertEqual(report['R2']['polyg_reads'], 0)


class Sites(Files):
    def test_formats_give_the_same_sites(self):
        expected = {10: (3, 1)}
        row = 'chr1\t{}\t{}\t{}\t{}\t.\t{}\t{}\t0,0,0\t4\t0\t{}\t{}\t{}\t0\t0\t0\t0'
        for kind, lines in {
            'cov': ['chr1\t11\t12\t75\t3\t1'],
            'bedgraph': ['track type="bedGraph"', 'chr1\t10\t12\t75\t3\t1'],
            'biscuit': ['chr1\t10\t12\t0.750\t4'],
            # 5mC and 5hmC both read as methylated; h and a rows are skipped
            'bedmethyl': [row.format(10, 11, 'h', 4, 10, 11, 1, 1, 2), row.format(10, 11, 'm', 4, 10, 11, 2, 1, 1)],
        }.items():
            with self.subTest(kind):
                sites = evaluate.load_sites([self.write(kind, *lines)], kind)
                self.assertEqual(evaluate.covered(sites, 'chr1', 1), expected)

    def test_minus_strand_and_several_files_are_summed(self):
        plus = 'chr1\t10\t11\tm\t4\t+\t10\t11\t0\t4\t0\t3\t1\t0\t0\t0\t0\t0'
        minus = 'chr1\t11\t12\tm\t4\t-\t11\t12\t0\t4\t0\t1\t3\t0\t0\t0\t0\t0'
        sites = evaluate.load_sites([self.write('a', plus, minus), self.write('b.gz', plus)], 'bedmethyl')
        self.assertEqual(evaluate.covered(sites, 'chr1', 1), {10: (7, 5)})

    def test_unmerged_strands_are_refused(self):
        with self.assertRaisesRegex(ValueError, 'not strand-merged'):
            evaluate.load_sites([self.write('x.cov', 'chr1\t11\t11\t75\t3\t1')], 'cov')

    def test_epic_mean_and_mask(self):
        matrix = self.write('beta.gz', 'id\ts1\ts2\ts3', 'cg1\t0.2\t0.4\t1', 'cg2\t0.5\tNA\t1', 'cg3\t1\t1\t1')
        manifest = self.write('m.tsv', 'CpG_chrm\tCpG_beg\tCpG_end\tprobeID\tMASK_general', 'chr1\t10\t12\tcg1\tFALSE',
                              'chr1\t20\t22\tcg2\tFALSE', 'chr1\t30\t32\tcg3\tTRUE', 'NA\tNA\tNA\tcg4\tFALSE')
        sites = evaluate.covered(evaluate.load_epic(matrix, manifest, ['s1', 's2']), 'chr1', 10)
        self.assertEqual({p: evaluate.level(c) for p, c in sites.items()}, {10: 0.3, 20: 0.5})

    def test_strata(self):
        head = '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002'
        record = 'chr1\t{}\t.\t{}\t{}\t50\tPASS\t.\tGT\t{}'
        vcf = self.write('v.vcf.gz', head, record.format(11, 'C', 'T', '0|1'), record.format(22, 'G', 'A', '1/1'),
                         record.format(31, 'C', 'A', '0/1'), record.format(40, 'ACG', 'A', '0/1'),
                         record.format(51, 'C', 'T,A', '0/2'), record.format(61, 'C', 'T', '0/0'))
        regions = evaluate.load_regions(self.write('r.bed', 'chr1\t0\t91'))
        variants = evaluate.load_variants(vcf)
        kinds = {p: evaluate.stratum('chr1', p, variants, regions) for p in (10, 20, 30, 40, 50, 60, 80, 90)}
        self.assertEqual(kinds, {10: 'C/T', 20: 'G/A', 30: 'other_snp', 40: 'indel', 50: 'other_snp', 60: 'non_snp',
                                 80: 'non_snp', 90: 'not_assessed'})
        self.assertEqual(evaluate.stratum('chrX', 10, variants, regions), 'not_assessed')

    def test_report(self):
        def sites(rows):
            return evaluate.collect_sites(('chr1', *row) for row in rows)

        calls = sites([(10, 10, 0), (20, 10, 0), (30, 0, 10), (40, 10, 0), (50, 1, 0)])
        comparator = sites([(10, 5, 5), (60, 10, 0), (70, 0, 10)])
        truth = sites([(10, 18, 2), (20, 20, 0), (30, 20, 0), (50, 20, 0), (60, 20, 0), (70, 5, 0)])
        variants, regions = {'chr1': {10: 'C/T'}}, {'chr1': [(0, 100)]}
        report = evaluate.site_report(calls, truth, comparator, variants, regions, fragments=2_000_000)
        total = report['all']
        self.assertEqual((total['usable_sites'], total['covered_sites'], total['depth']), (4, 5, 41))
        self.assertEqual(total['depth_per_million_fragments'], 20.5)
        self.assertEqual(total['usable_sites_per_million_fragments'], 2)
        self.assertEqual(total['additional'], {'concordant': 1, 'discordant': 1, 'no_truth': 1})
        self.assertEqual(total['missing'], {'concordant': 1, 'discordant': 0, 'no_truth': 1})
        self.assertEqual(total['truth_sites_missing'], 2)
        self.assertEqual((total['calls_vs_truth']['sites'], total['calls_vs_truth']['discordant_sites']), (3, 1))
        self.assertAlmostEqual(total['calls_vs_truth']['mean_difference'], (0.1 + 0 - 1) / 3)
        self.assertAlmostEqual(total['shared_calls_vs_truth']['mean_absolute_difference'], 0.1)
        self.assertAlmostEqual(total['shared_comparator_vs_truth']['mean_difference'], -0.4)
        self.assertAlmostEqual(total['calls_vs_comparator']['rms_difference'], 0.5)
        self.assertEqual(report['strata']['C/T']['usable_sites'], 1)
        self.assertEqual(report['strata']['non_snp']['usable_sites'], 3)
        self.assertIn('stratification only', report['strata_use'])


def hairpin_pair(top, methylated=(), length=101):
    """Read the molecule top + A + hairpin + reverse complement of top, after bisulfite conversion, from both ends."""
    molecule = top + 'A' + hairpin_proxy.HAIRPIN + revcomp(top)
    protected = {i for site in methylated for i in (site, len(molecule) - 2 - site)}
    converted = ''.join('T' if b == 'C' and i not in protected else b for i, b in enumerate(molecule))
    assert all(top[i:i + 2] == 'CG' for i in methylated)
    return converted[:length], revcomp(converted)[:length]


def revcomp(sequence):
    return sequence.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


class Hairpin(Files):
    def setUp(self):
        super().setUp()
        rng = random.Random(72)
        self.top = 'TA' + ''.join(rng.choice('ACGT') for _ in range(76)) + 'CGTT'

    def test_two_strands_give_the_original_sequence(self):
        site = self.top.index('CG')
        for top in (self.top, self.top * 2):  # read-through into the hairpin, and a fragment longer than the read
            r1, r2 = hairpin_pair(top, [site])
            self.assertEqual((r1[site], r2[site + 1]), ('C', 'G'))
            status, sequence = hairpin_proxy.reconstruct(r1, r2)
            self.assertEqual((status, sequence), ('recovered', top[:101]))

    def test_unusable_pairs(self):
        r1, r2 = hairpin_pair(self.top)
        self.assertEqual(hairpin_proxy.reconstruct(*hairpin_pair(self.top[:30]))[0], 'short')
        self.assertEqual(hairpin_proxy.reconstruct(r1, r2[1:])[0], 'discordant')
        self.assertEqual(hairpin_proxy.reconstruct('CA' * 30, 'CA' * 30)[0], 'unconverted')
        error = self.top.index('A', 20)
        broken = r1[:error] + 'C' + r1[error + 1:]
        status, sequence = hairpin_proxy.reconstruct(broken, r2)
        self.assertEqual((status, sequence.count('N')), ('recovered', 1))

    def test_files(self):
        r1, r2 = hairpin_pair(self.top)
        a = self.fastq('a.fq', [('x/1', r1, 'I'), ('y/1', 'ACGT', 'I')])
        b = self.fastq('b.fq', [('x/2', r2, '5'), ('y/2', 'ACGT', 'I')])
        out = [str(self.folder / name) for name in ('recovered.fq.gz', 'converted.fq.gz')]
        self.assertEqual(hairpin_proxy.reconstruct_files(a, b, *out), {'recovered': 1, 'short': 1})
        n = len(self.top)
        self.assertEqual(list(evaluate.fastq(out[0])), [('x', self.top, '5' * n)])
        self.assertEqual(list(evaluate.fastq(out[1])), [('x', r1[:n], 'I' * n)])

    def scored(self, truth, *records, **options):
        return hairpin_proxy.score(self.write('truth.sam', *truth), self.write('test.sam', *records), **options)

    def outcome(self, report):
        """The only outcome, with its base counts."""
        names = [name for name in hairpin_proxy.OUTCOMES if report[name]]
        self.assertEqual(sum(report[name] for name in names), report['proxy_selected_reads'])
        self.assertEqual(sum(report[key] for key in hairpin_proxy.BASES[:3]), 100)
        return *names, report['correct_bases'], report['wrong_bases'], report['unplaced_bases']

    def test_complete_partial_and_wrong_split(self):
        truth = [sam('x', mapq=60, cigar='100M')]
        self.assertEqual(self.outcome(self.scored(truth, sam('x', cigar='100M'))), ('complete_correct', 100, 0, 0))
        short = sam('x', 0, 101, 40, '10M90S')
        self.assertEqual(self.outcome(self.scored(truth, short)), ('partial_correct', 10, 0, 90))
        elsewhere = sam('x', 2048, 9001, 40, '10H90M', contig='chr2')
        for records in ((short, elsewhere), (elsewhere, short)):
            report = self.scored(truth, *records)
            self.assertEqual(self.outcome(report), ('any_wrong', 10, 90, 0))
            self.assertEqual(report['by_alignment']['split']['any_wrong'], 1)
        self.assertEqual(report['wrong_fraction_of_placed'], 1)
        self.assertEqual(report['wrong_base_fraction_of_placed'], 0.9)

    def test_reverse_strand_pieces_with_hard_clips(self):
        # Reverse strand: the 5' end of the read is at the right, so 90M10H holds offsets 10-99 of the read.
        truth = [sam('x', 16, 101, 60, '100M')]
        report = self.scored(truth, sam('x', 16, 191, 40, '90S10M'), sam('x', 2064, 101, 40, '90M10H'))
        self.assertEqual(self.outcome(report), ('complete_correct', 100, 0, 0))

    def test_overlapping_pieces(self):
        truth = [sam('x', mapq=60, cigar='100M')]
        first = sam('x', 0, 101, 40, '60M40S')
        agree, disagree = sam('x', 2048, 141, 40, '40H60M'), sam('x', 2048, 5001, 40, '40H60M')
        self.assertEqual(self.outcome(self.scored(truth, first, agree)), ('complete_correct', 100, 0, 0))
        for records in ((first, disagree), (disagree, first)):
            self.assertEqual(self.outcome(self.scored(truth, *records)), ('any_wrong', 40, 60, 0))

    def test_origin_score(self):
        names = ('same', 'clipped', 'reverse', 'strand', 'elsewhere', 'unplaced', 'tied', 'absent')
        report = self.scored(
            [*(sam(n, 16 if n == 'reverse' else 0, mapq=60) for n in names), sam('repeat', mapq=0),
             sam('partial', mapq=60, cigar='40M10S')],
            sam('same'), sam('same', 256, 7001), sam('clipped', pos=111, cigar='10S40M'),
            sam('reverse', 16, 101, 40, '45M5S'), sam('strand', 16), sam('elsewhere', pos=5001, mapq=10),
            sam('unplaced', **UNMAPPED), sam('tied', 0, 9001, 0, '50M', 'ZT:i:1'), sam('repeat'), sam('partial'))
        self.assertEqual((report['recovered_reads'], report['proxy_selected_reads']), (10, 8))
        self.assertEqual([report[name] for name in hairpin_proxy.OUTCOMES], [1, 2, 3, 2])
        self.assertEqual((report['absent_from_converted_sam'], report['wrong_fraction_of_placed']), (1, 0.5))
        self.assertEqual([report['confident'][name] for name in hairpin_proxy.OUTCOMES], [1, 2, 1, 0])
        self.assertEqual(report['by_alignment']['soft_clipped']['partial_correct'], 2)
        self.assertIn('single-end, single-strand', report['scope'])
        self.assertIn('not independent ground truth', report['proxy_selection_rule'])

    def test_bases_outside_the_expected_places(self):
        report = self.scored([sam('x', mapq=60, cigar='40M10I50M')], sam('x', cigar='100M'))
        self.assertEqual([report[key] for key in hairpin_proxy.BASES], [40, 50, 0, 10])

    def test_inputs_that_cannot_be_compared(self):
        truth = [sam('x', mapq=60, cigar='100M')]
        with self.assertRaisesRegex(ValueError, 'different read lengths'):
            self.scored(truth, sam('x', cigar='90M'))
        with self.assertRaisesRegex(ValueError, 'without a mapped primary'):
            self.scored(truth, sam('x', 2048, 101, 40, '10H90M'))

    def test_paired_input_is_refused(self):
        truth = self.write('truth.sam', sam('x', mapq=60))
        with self.assertRaisesRegex(ValueError, 'single-end'):
            hairpin_proxy.score(truth, self.write('pair.sam', sam('x', 99), sam('x', 147)))


class Manifest(unittest.TestCase):
    def test_status_and_remaining_work(self):
        self.assertTrue(self.manifest['status'].startswith('preparation'))
        self.assertIn('prepared_on', self.manifest)
        remaining = ' '.join(self.manifest['evaluation']['remaining_issue_72_work'])
        self.assertIn('true 3-prime endpoint', remaining)
        self.assertIn('DNA', remaining)
        ont = self.manifest['panels']['epiqc']['truth']['ont']
        self.assertIn('separate culture', ont['specimen_relation'])

    def setUp(self):
        self.manifest = json.loads((HERE / 'manifest.json').read_text())

    def runs(self, node):
        if isinstance(node, dict):
            if 'fastq' in node:
                yield node
            for value in node.values():
                yield from self.runs(value)
        elif isinstance(node, list):
            for value in node:
                yield from self.runs(value)

    def test_runs(self):
        runs = list(self.runs(self.manifest['panels']))
        self.assertEqual(len({run['run'] for run in runs}), len(runs))
        for run in runs:
            self.assertRegex(run['run'], r'^SRR\d+$')
            self.assertEqual([url['url'].rsplit('/', 1)[1] for url in run['fastq']],
                             [f'{run["run"]}_{mate}.fastq.gz' for mate in (1, 2)])
            self.assertTrue(all(re.fullmatch('[0-9a-f]{32}', file['md5']) for file in run['fastq']))
            self.assertEqual(sum(file['bytes'] for file in run['fastq']), run['compressed_bytes'])

    def test_random_priming_is_quoted_and_exclusions_stay_out(self):
        for panel in ('mouse_pbat_1', 'mouse_pbat_2'):
            self.assertIn('random', self.manifest['panels'][panel]['extract_protocol_quote'])
            self.assertLessEqual({'original_study', 'matched_5p_3p'}, self.manifest['panels'][panel]['preprocessing'].keys())
        used = {run['run'] for run in self.runs(self.manifest['panels'])}
        excluded = self.manifest['excluded_or_separate_panels']
        self.assertIn('GSE248696', {entry['accession'] for entry in excluded})
        self.assertFalse(used & {run for entry in excluded for run in entry['runs']})

    def test_hairpin_sequence(self):
        self.assertEqual(self.manifest['panels']['hairpin_bs']['hairpin']['sequence'], hairpin_proxy.HAIRPIN)


if __name__ == '__main__':
    unittest.main()
