import gzip
import json
import random
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import endpoints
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
        test = self.write('t.sam', *(sam('mapped', f) for f in (99, 147)), *(sam('unmapped', f) for f in (77, 141)))
        base = self.write('b.sam', sam('missing', 99), sam('unmapped', 77, 0, 0, '*'))
        report = evaluate.recovery_report([test], [base], input_fastq=raw, trimmed_fastq=cut)
        self.assertEqual((report['denominator_source'], report['denominator_reads']), ('input_fastq_cohort', 8))
        self.assertEqual(report['reads'], {'full_length': 2, 'unmapped_by_mapper': 2, 'removed_by_preprocessing': 2,
                                           'missing_from_output': 2})
        self.assertEqual((report['gained_from'], report['lost_to']),
                         ({'missing_from_output': 2}, {'missing_from_output': 1}))
        self.assertEqual((report['output_reads_outside_input'], report['bases']['full_length']['aligned']), (0, 100))
        self.assertNotIn('caveat', report)

        report = evaluate.gains_report([test], [base], input_fastq=[f'2={raw[1]}', f'1={raw[0]}'])
        self.assertEqual(report['reads'], {'clear': 2, 'unmapped_by_mapper': 2, 'missing_from_output': 4})
        self.assertIn('also holds reads removed by preprocessing', report['caveat'])

        report = evaluate.gains_report([test], [base], input_fastq=raw, baseline_trimmed_fastq=cut)
        self.assertEqual(report['reads']['missing_from_output'], 4)

    def test_output_reads_outside_the_input_are_refused(self):
        raw = [self.fastq(f'raw{m}.fq', [(f'a {m}/{m}', 'ACGT', 'I')]) for m in (1, 2)]
        good = self.write('good.sam', sam('a', 99))
        bad = self.write('bad.sam', *(sam(f'stranger{i}') for i in range(7)))
        for report in (evaluate.recovery_report, evaluate.gains_report, evaluate.endpoints_report):
            for files in (([bad], [good]), ([good], [bad])):
                with self.subTest(report.__name__), self.assertRaises(ValueError) as caught:
                    report(*files, input_fastq=raw)
                message = str(caught.exception)
                self.assertIn("7 output reads are not in the input FASTQ, such as ('stranger0', 1), ", message)
                self.assertEqual(message.count('stranger'), 5)
                self.assertNotIn('--icpc', message)
        with self.assertRaisesRegex(ValueError, 'not in the input FASTQ'):
            evaluate.dna_report('standard_dna', good, bad, input_fastq=raw)

    def test_bismark_names_of_ena_reads_need_icpc(self):
        raw = [self.fastq(f'raw{m}.fq', [(f'SRR13051113.12 12/{m}', 'ACGT', 'I')]) for m in (1, 2)]
        test = self.write('t.sam', sam('SRR13051113.12', 99))
        joined = self.write('b.sam', sam('SRR13051113.12_12/1', 99), sam('SRR13051113.12_12/2', 147))
        with self.assertRaisesRegex(ValueError, r"2 output reads .*\('SRR13051113.12_12', 1\).* --icpc"):
            evaluate.gains_report([test], [joined], input_fastq=raw)
        icpc = self.write('icpc.sam', sam('SRR13051113.12', 99), sam('SRR13051113.12', 147))
        report = evaluate.gains_report([test], [icpc], input_fastq=raw)
        self.assertEqual((report['output_reads_outside_input'], report['lost']), (0, 1))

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


def revcomp(sequence):
    return sequence.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


class BismarkStrand(Files):
    """Single-end Bismark records of G>A reads carry the original strand in 0x10, not the strand of the read."""

    def record(self, flag, *tags, cigar='30M20S'):
        return next(evaluate.alignments(self.write('r.sam', sam('x', flag, 101, 40, cigar, *tags))))

    def test_strand_and_offsets(self):
        low, high = (1 << 30) - 1, ((1 << 30) - 1) << 20
        for name, flag, tags, reverse in (
                ('Bismark --pbat', 0, ('XR:Z:GA', 'XG:Z:CT'), True),
                ('Bismark --pbat', 16, ('XR:Z:GA', 'XG:Z:GA'), False),
                ('Bismark', 0, ('XR:Z:CT', 'XG:Z:CT'), False),
                ('Bismark', 16, ('XR:Z:CT', 'XG:Z:GA'), True),
                ('Bismark pair', 163, ('XR:Z:GA', 'XG:Z:GA'), False),
                ('Bismark pair', 147, ('XR:Z:GA', 'XG:Z:CT'), True),
                ('Bismark pair', 99, ('XR:Z:CT', 'XG:Z:CT'), False),
                ('Bismark pair', 83, ('XR:Z:CT', 'XG:Z:GA'), True),
                # CITLALI writes the same tags with the flag of the SAM specification.
                ('CITLALI -d pbat', 0, ('XR:Z:GA', 'XG:Z:GA', 'ZT:i:0'), False),
                ('CITLALI -d pbat', 16, ('XR:Z:GA', 'XG:Z:CT', 'ZT:i:0'), True),
                ('CITLALI -d pbat', 2064, ('XR:Z:GA', 'XG:Z:CT', 'ZT:i:0'), True),
                ('no tags', 0, (), False), ('no tags', 16, (), True)):
            with self.subTest(name, flag=flag, tags=tags):
                record = self.record(flag, *tags)
                self.assertEqual(evaluate.record_reverse(record), reverse)
                places = evaluate.template_positions(record)
                self.assertEqual(places[49 if reverse else 0], ('chr1', reverse, 100))
                self.assertEqual(set(places), set(range(20, 50) if reverse else range(30)))
                self.assertEqual(evaluate.query_masks(record), (high if reverse else low, 0))

    def test_insertion(self):
        self.assertEqual(evaluate.query_masks(self.record(0, 'XR:Z:GA', 'XG:Z:CT', cigar='10M5I35M'))[1], 31 << 35)
        self.assertEqual(evaluate.query_masks(self.record(16, 'XR:Z:GA', 'XG:Z:GA', cigar='10M5I35M'))[1], 31 << 10)


class NonDirectional(Files):
    """Bismark --non_directional files hold R1, then R2, but flag R1 of CTOT and CTOB pairs as the second mate."""
    STRANDS = {'OT': (99, 147), 'OB': (83, 163), 'CTOT': (147, 99), 'CTOB': (163, 83)}

    def source(self, *lines):
        return 'nondir=' + self.write('nd=x.sam', *lines)

    def test_four_strands(self):
        for strand, (r1, r2) in self.STRANDS.items():
            with self.subTest(strand):
                source = self.source('@HD\tVN:1.0\tSO:unsorted', sam('x', r1, 101), sam('x', r2, 201))
                reads = evaluate.load_reads([source], lambda primary, extra: (primary.flag, primary.position))
                self.assertEqual(reads, {('x', 1): (r1, 100), ('x', 2): (r2, 200)})

    def test_identical_mates_with_one_clipped(self):
        bases = 'TTGATTAGTTAGGTTTAGATGGATTTGTATTAGGATAGTTTAGGATTTGA'
        raw = [self.fastq(f'raw{m}.fq', [('x', bases, 'I')]) for m in (1, 2)]
        r1_only = '1=' + self.write('r1.sam', sam('x'))
        for strand, flags in self.STRANDS.items():
            for clipped in (1, 2):
                with self.subTest(strand, clipped=clipped):
                    source = self.source(*(
                        sam('x', flag, 101, 0 if mate == clipped else 40, '30M20S' if mate == clipped else '50M')
                        for mate, flag in enumerate(flags, 1)))
                    kinds = {1: 'full_length', 2: 'full_length', clipped: 'soft_clipped'}
                    self.assertEqual(evaluate.load_reads([source], evaluate.alignment_class),
                                     {('x', mate): kind for mate, kind in kinds.items()})
                    for report in (evaluate.recovery_report, evaluate.endpoints_report):
                        result = report([source], [r1_only], input_fastq=raw)
                        result = result.get('all', result)
                        self.assertEqual(result['both_mapped'], {f'full_length->{kinds[1]}': 1})
                        self.assertEqual(result['gained'], {kinds[2]: 1})
                    report = evaluate.polyg_report(raw, [source])
                    self.assertEqual([report[f'R{mate}']['confident_mapped_fraction']['without_tail']
                                      for mate in (1, 2)], [int(mate != clipped) for mate in (1, 2)])

    def test_refused_files(self):
        x, y = [sam('x', 99), sam('x', 147)], [sam('y', 147), sam('y', 99)]
        for message, lines in (
                ('unsorted', ['@HD\tVN:1.6\tSO:coordinate', *x]), ('unsorted', ['@HD\tVN:1.6\tSO:queryname', *x]),
                ('unsorted', ['@HD\tVN:1.6\tSO:unsorted\tGO:query', *x]),
                ('x is not followed by its mate', [x[0], y[0], x[1], y[1]]),
                ('x occurs in more than one pair', [*x, *y, *x]),
                ('y is not followed by its mate', [*x, y[0]]),
                ('mate flags of x', [x[0], x[0]]), ('mate flags of x', [sam('x', 65 | 128), x[1]]),
                ('unpaired or supplementary', [sam('x'), sam('x', 16)]),
                ('unpaired or supplementary', [x[0], sam('x', 2147), x[1]])):
            with self.subTest(message, lines=len(lines)), self.assertRaisesRegex(ValueError, message):
                evaluate.load_reads([self.source(*lines)], evaluate.alignment_class)

    def test_command_line(self):
        source = self.source(sam('x', 147), sam('x', 99))
        r1 = self.fastq('r1.fq', [('x', 'ACGT', 'I')])
        run = subprocess.run([sys.executable, HERE / 'evaluate.py', 'polyg', r1, r1, '--sam', source],
                             capture_output=True, text=True, check=True)
        self.assertEqual(json.loads(run.stdout)['R2']['mapped_fraction']['without_tail'], 1)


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
        self.assertEqual(report['R1']['confident_mapped_fraction'], {'with_tail': 0.5, 'without_tail': 1.0})
        self.assertEqual(report['R2']['polyg_reads'], 0)
        self.assertNotIn('confident_mapped_fraction', evaluate.polyg_report([r1, r2])['R1'])

    def test_confident_placements(self):
        tail = 'ACTATCATTACTATCATTACACT' + 'G' * 16
        r1 = self.fastq('r1.fq', [(n, tail, 'I') for n in 'abcd'])
        mapped = self.write('m.sam', sam('a', 0, 101, 0), sam('b', 0, 101, 19), sam('c', 0, 101, 20),
                            sam('d', 0, 101, 40, '50M', 'ZT:i:1'))
        report = evaluate.polyg_report([r1], [mapped])
        self.assertEqual(report['R1']['mapped_fraction'], {'with_tail': 1, 'without_tail': None})
        self.assertEqual(report['R1']['confident_mapped_fraction'], {'with_tail': 0.25, 'without_tail': None})
        self.assertIn('MAPQ >= 20 and not ZT:i:1', report['confident_rule'])

    def test_unmatched_names_are_refused(self):
        r1 = self.fastq('r1.fq', [('a', 'ACGT', 'I')])
        with self.assertRaisesRegex(ValueError, '1 output reads .* --icpc'):
            evaluate.polyg_report([r1], [self.write('m.sam', sam('a_7/1', 99))])
        evaluate.polyg_report([r1], [self.write('m.sam', sam('a', 99), sam('a', 147))])  # R2 was not given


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

    def test_single_end_bismark_pbat_records(self):
        for truth_flag, flag, genome in ((16, 0, 'CT'), (0, 16, 'GA')):
            with self.subTest(genome):
                truth = [sam('x', truth_flag, 101, 60, '100M')]
                record = sam('x', flag, 101, 40, '90M10S', 'XR:Z:GA', f'XG:Z:{genome}')
                self.assertEqual(self.outcome(self.scored(truth, record)), ('partial_correct', 90, 0, 10))
                # The same flag without the G>A tag is the other strand.
                self.assertEqual(self.outcome(self.scored(truth, sam('x', flag, 101, 40, '90M10S')))[0], 'any_wrong')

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


NO_EVIDENCE = 'ambiguous', 'no_overlap_or_adapter', None
ADAPTERS = 'AGATCGGAAGAGCACACGTCTGAAC', 'AGATCGGAAGAGCGTCGTGTAGGGA'


def mates(fragment, length, adapters=ADAPTERS):
    """R1 and R2 of a fragment. A read that passes its end continues into the adapter."""
    return tuple((strand + adapter + 'A' * length)[:length]
                 for strand, adapter in zip((fragment, revcomp(fragment)), adapters))


class Endpoints(Files):
    def setUp(self):
        super().setUp()
        rng = random.Random(3)
        self.genome = ''.join(rng.choice('ACGT') for _ in range(400))

    def classify(self, size, length=50, adapters=(None, None), **options):
        return endpoints.classify(*mates(self.genome[:size], length), adapters, **options)

    def test_mate_overlap(self):
        for size in (20, 35, 49, 50):
            with self.subTest(size):
                self.assertEqual(self.classify(size), ('true_3p_endpoint', 'overlap', size))
        for size, expected in ((51, ('non_read_through', 'overlap_of_longer_fragment', None)),
                               (80, ('non_read_through', 'overlap_of_longer_fragment', None)),
                               (81, NO_EVIDENCE), (300, NO_EVIDENCE)):
            with self.subTest(size):
                self.assertEqual(self.classify(size), expected)

    def test_absent_evidence_is_ambiguous(self):
        swap = str.maketrans('ACGT', 'CATG')
        for size in (10, 12, 19):
            r1, r2 = mates(self.genome[:size], 50)
            wrong_ends = [bases[:30] + bases[30:].translate(swap) for bases in (r1, r2)]
            no_calls = [bases[:30] + 'N' * 20 for bases in (r1, r2)]
            for name, pair in (('clean', (r1, r2)), ('mismatched', wrong_ends), ('low quality', no_calls)):
                with self.subTest(name, size=size):
                    self.assertEqual(endpoints.classify(*pair), NO_EVIDENCE)
        # The same poor ends hide the overlap of fragments that are long enough for the rule.
        for size in (25, 60):
            r1, r2 = mates(self.genome[:size], 50)
            with self.subTest('mismatched overlap', size=size):
                self.assertEqual(endpoints.classify(r1.translate(swap), r2), NO_EVIDENCE)

    def test_bisulfite_reads_overlap_without_a_conversion_rule(self):
        converted = self.genome[:40].replace('C', 'T')
        self.assertEqual(endpoints.classify(*mates(converted, 50)), ('true_3p_endpoint', 'overlap', 40))

    def test_mates_of_unequal_length(self):
        r1, r2 = mates(self.genome[:70], 100)
        self.assertEqual(endpoints.classify(r1, r2[:40]), ('true_3p_endpoint', 'overlap', 70))
        self.assertEqual(endpoints.classify(r1[:60], r2[:40]).kind, 'non_read_through')

    def test_adapter_read_through(self):
        self.assertEqual(self.classify(30, adapters=ADAPTERS), ('true_3p_endpoint', 'overlap_and_adapter', 30))
        # Too short for the overlap rule: only the adapter shows the end.
        self.assertEqual(self.classify(12), NO_EVIDENCE)
        self.assertEqual(self.classify(12, adapters=ADAPTERS), ('true_3p_endpoint', 'adapter', 12))
        self.assertEqual(self.classify(12, adapters=(ADAPTERS[0], None)), ('true_3p_endpoint', 'adapter', 12))
        # A tail below min_adapter cannot be checked and does not contradict the overlap.
        self.assertEqual(self.classify(45, adapters=ADAPTERS), ('true_3p_endpoint', 'overlap', 45))
        self.assertEqual(self.classify(300, adapters=ADAPTERS), NO_EVIDENCE)

    def test_ambiguous_evidence(self):
        r1, r2 = mates(self.genome[:30], 50)
        other = mates(self.genome[200:230], 50)[1]
        third = mates(self.genome[:20], 50)[1]
        wrong = 'CTGTCTCTTATACACATCT'
        for evidence, arguments in (
                ('overlap_adapter_conflict', (r1, r2, (wrong, wrong))),
                ('overlap_adapter_conflict', (r1, other, (ADAPTERS[0], None))),
                ('adapters_disagree', (r1, third, ADAPTERS)),
                ('no_insert', (*mates('', 50), ADAPTERS)),
                ('several_overlaps', ('AC' * 25, 'GT' * 25)),
                ('too_few_bases', (r1[:15], r2)),
                ('too_few_bases', (r1[:15] + 'N' * 35, r2))):
            with self.subTest(evidence):
                self.assertEqual(endpoints.classify(*arguments), ('ambiguous', evidence, None))

    def test_mismatches_and_n(self):
        r1, r2 = mates(self.genome[:40], 50)
        swap = str.maketrans('ACGT', 'CATG')
        for changed, expected in ((4, ('true_3p_endpoint', 'overlap', 40)), (5, NO_EVIDENCE)):
            self.assertEqual(endpoints.classify(r1[:changed].translate(swap) + r1[changed:], r2), expected)
        self.assertEqual(endpoints.classify('N' * 10 + r1[10:], r2).length, 40)

    def library(self):
        """2 x 100 reads. end: 60 bp, long: 150 bp with a 50 bp overlap, apart: 300 bp without evidence,
        repeat: several overlaps, lost: 60 bp and absent from the BAM."""
        pairs = {'end': mates(self.genome[:60], 100), 'long': mates(self.genome[:150], 100),
                 'apart': mates(self.genome[:300], 100),
                 'repeat': ('AC' * 50, 'GT' * 50), 'lost': mates(self.genome[100:160], 100)}
        return [self.fastq(f'raw{m + 1}.fq', [(f'{n}/{m + 1}', reads[m], 'I') for n, reads in pairs.items()])
                for m in (0, 1)]

    def test_report(self):
        raw = self.library()
        tag = 'SA:Z:chr2,5,+,40H60M,40,0;'
        test = self.write(
            't.sam', sam('end', 99, cigar='60M40S'), sam('end', 147, cigar='30S70M'),
            sam('long', 99, 101, 40, '50M50S', tag), sam('long', 2147, 5, 40, '40H60M', contig='chr2'),
            sam('long', 147, cigar='100M'), sam('repeat', 77, 0, 0, '*'), sam('repeat', 141, 0, 0, '*'),
            sam('apart', 99, cigar='100M'), sam('apart', 147, 301, cigar='100M'))
        base = self.write('b.sam', sam('end', 99, cigar='60M'), sam('long', 147, cigar='100M'))
        report = evaluate.endpoints_report([test], [base], adapters=ADAPTERS, input_fastq=raw)
        strata = report['strata']
        self.assertEqual({kind: value['pairs'] for kind, value in strata.items()},
                         {'true_3p_endpoint': 2, 'non_read_through': 1, 'ambiguous': 2})
        end, longer = strata['true_3p_endpoint'], strata['non_read_through']
        self.assertEqual(end['evidence'], {'overlap_and_adapter': 2})
        self.assertEqual(end['reads'], {'soft_clipped': 2, 'missing_from_output': 2})
        self.assertEqual((end['gained'], end['both_mapped']),
                         ({'soft_clipped': 1}, {'full_length->soft_clipped': 1}))
        # R2 is on the reverse strand: 30S70M leaves out its last 30 bases and aligns 10 adapter bases.
        self.assertEqual(end['fragment_end']['test'], {
            'assessed_reads': 2, 'not_assessed_trimmed_reads': 0, 'last_insert_base_aligned': 2,
            'insert_bases': {'aligned': 120, 'inserted': 0, 'clipped': 0},
            'beyond_end_bases': {'aligned': 10, 'inserted': 0, 'clipped': 70}})
        self.assertEqual(end['fragment_end']['baseline']['not_assessed_trimmed_reads'], 1)
        self.assertEqual(longer['evidence'], {'overlap_of_longer_fragment': 1})
        self.assertEqual(longer['reads'], {'split': 1, 'full_length': 1})
        # The two pieces share offsets 40-49, which count once.
        self.assertEqual(longer['bases']['split'], {'aligned': 100, 'inserted': 0, 'clipped': 0})
        self.assertEqual(strata['ambiguous']['evidence'], {'no_overlap_or_adapter': 1, 'several_overlaps': 1})
        self.assertEqual(strata['ambiguous']['reads'], {'unmapped_by_mapper': 2, 'full_length': 2})
        self.assertEqual((report['all']['denominator_source'], report['all']['denominator_reads']),
                         ('input_fastq_cohort', 10))
        for kind in report['all']['reads'].keys() | {kind for value in strata.values() for kind in value['reads']}:
            self.assertEqual(sum(value['reads'].get(kind, 0) for value in strata.values()), report['all']['reads'][kind])
        self.assertEqual(sum(value['denominator_reads'] for value in strata.values()), 10)
        self.assertNotIn('subset_caveat', report)

    def test_fragment_end_of_single_end_bismark_pbat_records(self):
        # R2 of `end` aligns to the reverse strand with its last 30 bases clipped, as in test_report.
        raw = self.library()
        expected = {'assessed_reads': 1, 'not_assessed_trimmed_reads': 0, 'last_insert_base_aligned': 1,
                    'insert_bases': {'aligned': 60, 'inserted': 0, 'clipped': 0},
                    'beyond_end_bases': {'aligned': 10, 'inserted': 0, 'clipped': 30}}
        for flag, cigar, tags in ((0, '30S70M', ('XR:Z:GA', 'XG:Z:CT')), (16, '70M30S', ('XR:Z:GA', 'XG:Z:GA')),
                                  (0, '70M30S', ('XR:Z:CT', 'XG:Z:CT')), (16, '30S70M', ('XR:Z:CT', 'XG:Z:GA'))):
            with self.subTest(flag=flag, tags=tags):
                source = '2=' + self.write('s.sam', sam('end', flag, 101, 40, cigar, *tags))
                report = evaluate.endpoints_report([source], adapters=ADAPTERS, input_fastq=raw)
                self.assertEqual(report['strata']['true_3p_endpoint']['fragment_end']['test'], expected)

    def test_without_adapter_or_baseline(self):
        raw = self.library()
        report = evaluate.endpoints_report([self.write('t.sam', sam('end', 99))], input_fastq=raw)
        self.assertRegex(report['subset_caveat'], r'below 20 bases .* count as ambiguous \(no_overlap_or_adapter\)')
        self.assertNotIn('non_read_through', report['subset_caveat'])
        self.assertEqual(report['strata']['true_3p_endpoint']['evidence'], {'overlap': 2})
        self.assertNotIn('gained', report['all'])
        self.assertNotIn('baseline', report['strata']['true_3p_endpoint']['fragment_end'])

    def test_input_errors(self):
        test = [self.write('t.sam', sam('a'))]
        a, b = (self.fastq(f'{n}.fq', [(n, 'ACGT', 'I')]) for n in 'ab')
        more = self.fastq('more.fq', [(n, 'ACGT', 'I') for n in 'ab'])
        for message, options in (('same order', {'input_fastq': [a, b]}), ('same order', {'input_fastq': [a, more]}),
                                 ('R2 file for every', {'input_fastq': [a]}),
                                 ('at least 12', {'input_fastq': [a, a], 'adapters': ('ACGT', None)})):
            with self.subTest(message), self.assertRaisesRegex(ValueError, message):
                evaluate.endpoints_report(test, **options)


class Dna(Files):
    def raw(self, *names):
        return [self.fastq(f'raw{m}.fq', [(f'{n}/{m}', 'ACGT', 'I') for n in names]) for m in (1, 2)]

    def report(self, names, citlali, baseline, **options):
        return evaluate.dna_report('short_fragment_dna', self.write('c.sam', *citlali), self.write('b.sam', *baseline),
                                   'Bowtie 2', input_fastq=self.raw(*names), **options)

    def test_categories_and_accounting(self):
        names = ('proper', 'apart', 'single', 'none', 'cut', 'gone')
        cut = [self.fastq(f'cut{m}.fq', [(n, 'ACGT', 'I') for n in names if n != 'cut']) for m in (1, 2)]
        citlali = [sam('proper', 99, 101, 60, '50M'), sam('proper', 147, 201, 45, '10S40M'),
                   sam('apart', 65, 101, 5, '30M20S', 'SA:Z:chr2,5,+,30S20M,40,0;'),
                   sam('apart', 2113, 5, 40, '30H20M', contig='chr2'), sam('apart', 129, 9001, 0),
                   sam('single', 73, 101, 255), sam('single', 133, 0, 0, '*'),
                   sam('none', 77, 0, 0, '*'), sam('none', 141, 0, 0, '*')]
        report = self.report(names, citlali, [sam('proper', 99), sam('proper', 147, 201)], trimmed_fastq=cut)
        ours, theirs = report['tools']['citlali'], report['tools']['baseline']
        self.assertEqual((report['denominator_pairs'], report['denominator_reads']), (6, 12))
        self.assertEqual(ours['reads'], {'full_length': 3, 'soft_clipped': 1, 'split': 1, 'unmapped_by_mapper': 3,
                                         'missing_from_output': 2, 'removed_by_preprocessing': 2})
        self.assertEqual(ours['pairs'], {'properly_paired': 1, 'discordant': 1, 'single_mate_mapped': 1,
                                         'neither_mapped': 3})
        self.assertEqual({k: n for k, n in ours['mapq'].items() if n},
                         {'0': 1, '1-9': 1, '40-49': 1, '60-254': 1, 'unavailable': 1})
        self.assertEqual((ours['insert_size']['pairs'], ours['insert_size']['quantiles']['p50']), (1, 140))
        self.assertEqual((theirs['name'], theirs['insert_size']['quantiles']['p50']), ('Bowtie 2', 150))
        self.assertEqual((theirs['reads']['missing_from_output'], theirs['reads']['removed_by_preprocessing']), (8, 2))
        for tool in (ours, theirs):
            self.assertEqual((sum(tool['reads'].values()), sum(tool['pairs'].values())), (12, 6))
        self.assertEqual(sum(report['agreement']['reads'].values()), 12)
        self.assertEqual(report['agreement']['other_tool_status'], {'only_citlali': {'missing_from_output': 3}})
        self.assertEqual(report['agreement']['pairs_baseline_to_citlali'], {
            'neither_mapped->discordant': 1, 'neither_mapped->neither_mapped': 3,
            'neither_mapped->single_mate_mapped': 1, 'properly_paired->properly_paired': 1})
        self.assertIn('Neither is ground truth', report['use'])

    def test_quantiles(self):
        sizes = evaluate.Counter(range(1, 101))
        self.assertEqual(evaluate.quantiles(sizes), {f'p{q}': q for q in evaluate.QUANTILES})
        self.assertEqual(set(evaluate.quantiles(evaluate.Counter([167] * 3)).values()), {167})
        self.assertEqual(evaluate.quantiles(evaluate.Counter()), {})

    def test_agreement(self):
        tag = 'SA:Z:chr2,5,+,30S20M,40,0;'
        plain = [sam('x', 99)]
        for expected, ours, theirs in (
                ('same_span', [sam('x', 99, 106)], plain),
                ('different_locus', [sam('x', 99, 107)], plain),
                ('one_end_agrees', [sam('x', 99, 121, 40, '20S30M')], plain),
                ('one_end_agrees', [sam('x', 99, 101, 40, '25M20D25M')], plain),
                ('only_another_piece_agrees', [sam('x', 99, 101, 40, '30M20S', tag),
                                               sam('x', 2147, 5, 40, '30H20M', contig='chr2')],
                 [sam('x', 99, 5, 40, '30S20M', contig='chr2')]),
                ('opposite_strand', [sam('x', 83)], plain),
                ('different_locus', [sam('x', 83, 9001)], plain),
                ('different_locus', [sam('x', 99, contig='chr2')], plain),
                ('only_citlali', plain, [sam('x', 77, 0, 0, '*')]),
                ('only_baseline', [], plain),
                ('neither', [], [])):
            with self.subTest(expected):
                reads = self.report(['x'], ours, theirs)['agreement']['reads']
                self.assertEqual({k: n for k, n in reads.items() if n and k != 'neither'},
                                 {} if expected == 'neither' else {expected: 1})
                self.assertEqual(sum(reads.values()), 2)

    def bases(self, ours, theirs, stratum='one_end_agrees'):
        """The base counts of one read in the order of BASE_AGREEMENT, and the whole `bases` report."""
        agreement = self.report(['x'], ours, theirs)['agreement']
        self.assertEqual(agreement['bases_by_stratum'], {stratum: agreement['bases']})
        return [agreement['bases'][key] for key in evaluate.BASE_AGREEMENT], agreement['bases']

    def test_base_agreement(self):
        full = [sam('x', 99, 101, 40, '100M')]
        for name, ours, theirs, expected in (
                ('clipped', [sam('x', 99, 101, 40, '10M90S')], full, [10, 0, 0, 90, 0]),
                ('clipped baseline', full, [sam('x', 99, 101, 40, '10M90S')], [10, 0, 90, 0, 0]),
                ('split', [sam('x', 99, 101, 40, '10M90S'), sam('x', 2147, 5001, 40, '10H90M', contig='chr2')], full,
                 [10, 90, 0, 0, 0]),
                ('reverse', [sam('x', 83, 191, 40, '90S10M')], [sam('x', 83, 101, 40, '100M')], [10, 0, 0, 90, 0]),
                # Reverse strand: 90M10H holds offsets 10-99 of the read.
                ('reverse split', [sam('x', 83, 191, 40, '90S10M'), sam('x', 2131, 101, 40, '90M10H')],
                 [sam('x', 83, 101, 40, '100M')], [100, 0, 0, 0, 0]),
                ('deletion', [sam('x', 99, 101, 40, '25M20D25M')], [sam('x', 99, 101, 40, '50M')], [25, 25, 0, 0, 0]),
                ('insertion', [sam('x', 99, 101, 40, '50M10I30M10S')], [sam('x', 99, 101, 40, '90M10S')],
                 [50, 30, 0, 10, 10])):
            with self.subTest(name):
                counts, report = self.bases(ours, theirs)
                self.assertEqual(counts, expected)
                self.assertEqual((report['assessed_both_mapped_reads'], report['uncomparable_length_reads']), (1, 0))
                self.assertEqual(report['same_coordinate_fraction_of_read_bases'], expected[0] / sum(expected))
                self.assertEqual(report['same_coordinate_fraction_of_union_aligned'], expected[0] / sum(expected[:4]))

    def test_conflicting_pieces_never_agree(self):
        # The pieces share offsets 40-59 but put them at different places.
        first, second = sam('x', 99, 101, 40, '60M40S'), sam('x', 2147, 5001, 40, '40H60M')
        for theirs, expected in (('100M', [40, 60, 0, 0, 0]), ('40M60S', [40, 0, 60, 0, 0])):
            with self.subTest(theirs):
                other = [sam('x', 99, 101, 40, theirs)]
                self.assertEqual(self.bases([first, second], other)[0], expected)
                swapped = [expected[i] for i in (0, 1, 3, 2, 4)]
                self.assertEqual(self.bases(other, [first, second])[0], swapped)
        self.assertEqual(self.bases([first, second], [first, second], 'same_span')[0], [80, 20, 0, 0, 0])
        # Pieces that agree on the shared offsets are no conflict.
        agreeing = [first, sam('x', 2147, 141, 40, '40H60M')]
        self.assertEqual(self.bases(agreeing, [sam('x', 99, 101, 40, '100M')])[0], [100, 0, 0, 0, 0])

    def test_reads_of_different_length_have_no_base_comparison(self):
        counts, report = self.bases([sam('x', 99, 101, 40, '100M')], [sam('x', 99, 101, 40, '90M')])
        self.assertEqual(counts, [0] * 5)
        self.assertEqual((report['assessed_both_mapped_reads'], report['uncomparable_length_reads']), (0, 1))
        self.assertIsNone(report['same_coordinate_fraction_of_read_bases'])
        self.assertIsNone(report['same_coordinate_fraction_of_union_aligned'])
        with self.assertRaisesRegex(ValueError, 'different read lengths'):
            self.bases([sam('x', 99, 101, 40, '10M90S'), sam('x', 2147, 5001, 40, '10H80M')], [])

    def test_base_agreement_by_stratum(self):
        agreement = self.report(
            ['x', 'y'], [sam('x', 99), sam('x', 147, 201, 40, '10M40S'), sam('y', 99), sam('y', 147, 301)],
            [sam('x', 99), sam('x', 147, 201), sam('y', 99, 9001), sam('y', 147, 301, 40, '40M')])['agreement']
        strata = agreement['bases_by_stratum']
        self.assertEqual({kind: [value[key] for key in evaluate.BASE_AGREEMENT] for kind, value in strata.items()},
                         {'same_span': [50, 0, 0, 0, 0], 'one_end_agrees': [10, 0, 0, 40, 0],
                          'different_locus': [0, 50, 0, 0, 0]})
        self.assertEqual(strata['one_end_agrees']['uncomparable_length_reads'], 1)
        for key in ('assessed_both_mapped_reads', 'uncomparable_length_reads', *evaluate.BASE_AGREEMENT):
            self.assertEqual(agreement['bases'][key], sum(value[key] for value in strata.values()))
        self.assertEqual(agreement['bases']['same_coordinate_fraction_of_read_bases'], 60 / 150)

    def test_mapq_of_disagreements(self):
        report = self.report(['x'], [sam('x', 99, 101, 60), sam('x', 147, 201, 0)],
                             [sam('x', 99, 9001, 1), sam('x', 147, 9101, 42)])
        self.assertEqual(report['agreement']['reads_with_mapq_at_least_20'],
                         {'different_locus': {'only_baseline': 1, 'only_citlali': 1}})

    def test_input_needs_pairs(self):
        path = self.write('t.sam', sam('a', 99))
        with self.assertRaisesRegex(ValueError, 'without a mate'):
            evaluate.dna_report('standard_dna', path, path, input_fastq=self.raw('a')[:1])

    def test_command_line(self):
        path = self.write('t.sam', sam('a', 99), sam('a', 147, 201))
        for command in (['dna', '--panel', 'short_read_dna', '--citlali', path, '--baseline', path],
                        ['endpoints', '--test', path, '--adapter1', ADAPTERS[0]]):
            run = subprocess.run([sys.executable, HERE / 'evaluate.py', *command, '--input-fastq', *self.raw('a')],
                                 capture_output=True, text=True, check=True)
            self.assertIn('input_fastq_cohort', run.stdout)
            self.assertIsInstance(json.loads(run.stdout), dict)


class Manifest(unittest.TestCase):
    def test_status_and_remaining_work(self):
        self.assertTrue(self.manifest['status'].startswith('preparation'))
        self.assertIn('prepared_on', self.manifest)
        citlali = self.manifest['tools']['citlali']
        commit = '50f4aed254b5be990e4d6dde6c06effd127f80e0'
        self.assertEqual(citlali['commit'], commit)
        for text in (self.manifest['status'], self.manifest['execution'], citlali['state']):
            self.assertIn(f'frozen at {commit}', text.lower())
        self.assertEqual(citlali['binary_sha256'], 'acdc73473b2da539a4c635213a9a31a00196c3c73f325a1536e058d44bc61472')
        for text in ('#87', '#89', '#90', '#93', 'do not rebuild', 'explicitly frozen'):
            self.assertIn(text, citlali['state'])
        self.assertIn('recorded from the 500k calibration runs', self.manifest['status'])
        self.assertIn('No evaluation panel has been started', self.manifest['status'])
        for text in ('Smoke test', '500k calibration slices', 'complete; no evaluation panel has been started'):
            self.assertIn(text, self.manifest['execution'])
        verification = self.manifest['verification']
        self.assertIn('first 500,000 pairs', verification['not_done'])
        self.assertIn('public SRA bucket', verification['later_checks'])
        self.assertIn('500k calibration slices', verification['later_checks'])
        confirm = {entry['item']: entry['reason'] for entry in self.manifest['manual_confirmation']}
        self.assertNotIn('matched trim lengths', confirm)
        self.assertIn('500k calibration', confirm['GSE76261 trimming'])
        for text in ('500k calibration', '1.1-1.2%', '2.4-3.2%'):
            self.assertIn(text, confirm['PRJNA1338699 adapter state'])
        remaining = ' '.join(self.manifest['evaluation']['remaining_issue_72_work'])
        self.assertNotIn('pin tools.citlali.commit', remaining)
        for done in ('trim lengths', 'insert size'):
            self.assertNotIn(done, remaining)
        for text in ('sort order', 'uniformly across the full file', 'none has been started'):
            self.assertIn(text, remaining)
        self.assertNotIn('3-prime clips', remaining)
        self.assertNotIn('endpoint', remaining)
        ont = self.manifest['panels']['epiqc']['truth']['ont']
        self.assertIn('separate culture', ont['specimen_relation'])
        scope = self.manifest['panels']['epiqc']['reference_scope']
        self.assertIn('Human-reference-only comparison', scope)
        for text in (scope, self.manifest['references']['human']['reference_scope']):
            for name in ('chrEBV (AC:AJ507799.2)', 'lambda', 'T4', 'Xp12', 'pUC19'):
                self.assertIn(name, text)
        self.assertIn('exact same preprocessed FASTQ', self.manifest['evaluation']['dna_placement'])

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
            self.assertLessEqual({'original_study', 'matched'}, self.manifest['panels'][panel]['preprocessing'].keys())
        used = {run['run'] for run in self.runs(self.manifest['panels'])}
        excluded = self.manifest['excluded_or_separate_panels']
        self.assertIn('GSE248696', {entry['accession'] for entry in excluded})
        self.assertFalse(used & {run for entry in excluded for run in entry['runs']})

    def test_dna_panels(self):
        panels = self.manifest['panels']
        self.assertEqual({name for name in panels if name.endswith('_dna')}, set(evaluate.DNA_PANELS))
        self.assertEqual(panels['short_fragment_dna']['bioproject'], 'PRJNA1338699')
        insert = panels['short_fragment_dna']['insert_evidence']
        for text in ('500,000', 'full GRCh38', 'SRR35758676: median 167 bp', '167 with Bowtie 2 --local',
                     '166 with CITLALI', '51-55%', 'SRR35758675: 177, 176 and 175 bp', '34-39%', '1.1-1.2%', '2.4-3.2%'):
            self.assertIn(text, insert)
        self.assertNotIn('pending', insert)
        pairs = {run: [(row['min_mapq'], row['proper_pairs'], row['median']) for row in rows]
                 for run, rows in panels['short_fragment_dna']['insert_pairs'].items()}
        self.assertEqual(pairs, {
            'SRR35758676': [(30, 196511, 167), (30, 284874, 167), (20, 362389, 166), (30, 352865, 166)],
            'SRR35758675': [(30, 204680, 177), (30, 296566, 176), (20, 373876, 175), (30, 365339, 174)]})
        short = panels['short_read_dna']
        self.assertEqual([(run['geo_sample'], run['run'], run['mean_mate_length']) for run in short['runs']],
                         [('GSM3536510', 'SRR8383503', 25.0)])
        self.assertEqual((short['reference'], short['original_analysis']['assembly']), ('human', 'UCSC hg19'))
        bed = short['original_analysis']['processed_file']
        self.assertTrue(bed['url'].endswith('/GSM3536510_K562_H3K27me3_600.bed.gz'))
        self.assertIn('Never ground-truth', bed['use'])

    def test_insert_command_needs_both_mates_at_the_mapq(self):
        panel = self.manifest['panels']['short_fragment_dna']
        command = panel['insert_command']
        readme = (HERE / 'README.md').read_text()
        self.assertIn(command, readme)
        for run in panel['insert_pairs'].values():
            for row in run:
                self.assertIn(f"| {row['proper_pairs']:,} | {row['median']} bp |", readme)
        for text in ('evaluate.py dna --min-mapq does not filter pairs',
                     'both at MAPQ', 'flag 0x2', 'without clipped bases'):
            self.assertIn(text, panel['insert_method'])
        self.assertTrue(command.startswith('samtools view -F 0x900 {bam} | python3 -c '))
        code = command.split("'")[1]

        def pair(name, first, second, flags=(99, 147), contigs=('chr1', 'chr1')):
            return [sam(name, flag, pos, mapq, cigar, contig=contig)
                    for flag, contig, (pos, cigar, mapq) in zip(flags, contigs, (first, second))]

        lines = [
            *pair('kept', (101, '5S50M2D48M', 30), (151, '100M', 20)),  # 101 to 250: 150 bp, clip not counted
            *pair('long', (101, '100M', 30), (201, '100M', 30)),  # 200 bp
            *pair('one_low_mate', (101, '10M', 30), (101, '10M', 19)),
            *pair('not_proper', (101, '10M', 30), (101, '10M', 30), flags=(65, 129)),
            *pair('two_contigs', (101, '10M', 30), (101, '10M', 30), contigs=('chr1', 'chr2'))]
        result = subprocess.run([sys.executable, '-c', code, '20'], input='\n'.join(lines) + '\n', text=True,
                                capture_output=True, check=True)
        self.assertEqual(result.stdout, 'pairs 2 median 150 at most 167 bp 1\n')

    def strings(self, node):
        if isinstance(node, str):
            yield node
        elif isinstance(node, (dict, list)):
            for value in node.values() if isinstance(node, dict) else node:
                yield from self.strings(value)

    def test_every_bismark_alignment_uses_icpc(self):
        commands = [text for text in self.strings(self.manifest) if text.startswith('bismark --genome')]
        self.assertEqual(len(commands), 7)
        for command in commands:
            self.assertIn(' --icpc ', command)
        self.assertIn('-p 2', self.manifest['commands']['bismark_pe_se_rescue']['threads'])

    def test_mouse_pbat_2_is_non_directional(self):
        panels = self.manifest['panels']
        self.assertEqual((panels['mouse_pbat_1']['direction'], panels['mouse_pbat_2']['direction']),
                         ('pbat', 'non-directional'))
        for text in ('SRR3088017', '60.0%', 'SRR3088015', '61.8%', '500k', 'full GRCm38.p3', '63.0%', '37.0%',
                     '62.8%', '37.2%', '65.4%', '34.6%', '99.7%'):
            self.assertIn(text, panels['mouse_pbat_2']['direction_basis'])
        commands = panels['mouse_pbat_2']['non_directional_commands']
        self.assertIn(' -d non-directional ', commands['citlali'])
        bismark = [step for step in commands['bismark'] if step.startswith('bismark --genome')]
        self.assertEqual(len(bismark), 3)
        self.assertTrue(all(' --non_directional --icpc ' in step for step in bismark))
        self.assertIn('unsorted', commands['note'])
        self.assertTrue(commands['bismark_evaluate_sam'].startswith('nondir={out}/pair/pair_pe.bam 1='))
        align, pileup = commands['biscuit']
        self.assertIn(' -b 0 {fasta} {r1} {r2} ', align)
        self.assertNotIn(' -p ', pileup)
        self.assertNotIn('swap=', commands['biscuit_evaluate_sam'])

    def test_preprocessing_and_environment_notes(self):
        panels, tools = self.manifest['panels'], self.manifest['tools']
        passes = panels['epiqc']['preprocessing']['original_study']['commands']
        for i, command in enumerate(passes, 1):
            self.assertIn(f'-j {{out}}/fastp_pass{i}.json -h {{out}}/fastp_pass{i}.html', command)
        documented = panels['mouse_pbat_1']['preprocessing']['documented_per_tool']['bismark_biscuit_scbsmap']
        self.assertIn('--poly_g', documented.replace('--no_poly_g', ''))
        for text in ('320 of 500,000', 'byte-identical', '20,258', '1,506', 'sample size'):
            self.assertIn(text, documented)
        self.assertIn('zlib', tools['environments'])
        self.assertIn('2.2.1', tools['environments'])
        self.assertIn('mapping_summary.counts.search', self.manifest['evaluation']['search_limited'])
        readme = (HERE / 'README.md').read_text()
        for text in (*self.strings(self.manifest), readme):
            self.assertNotRegex(text, r'(?<!mapping_summary\.)counts\.search')

    def test_smoke_test_observations(self):
        self.assertIn('91.2%', self.manifest['panels']['hairpin_bs']['smoke_test'])

    def test_calibrated_lengths(self):
        def lengths(*values, **extra):
            return dict(zip(('clip5_r1', 'clip5_r2', 'clip3_r1', 'clip3_r2'), values), **extra)

        preprocessing = {name: self.manifest['panels'][name]['preprocessing']
                         for name in ('epiqc', 'mouse_pbat_1', 'mouse_pbat_2')}
        matched = {name: arms['matched'] for name, arms in preprocessing.items()}
        self.assertEqual(matched['epiqc']['lengths'], {
            'wgbs': lengths(3, 20, 0, 0, extra_trim_galore=''),
            'em_seq': lengths(0, 3, 0, 0, extra_trim_galore='--trim-n')})
        self.assertIn(' {EXTRA_TRIM_GALORE} ', matched['epiqc']['command'])
        for panel in ('mouse_pbat_1', 'mouse_pbat_2'):
            self.assertEqual(matched[panel]['lengths'], lengths(10, 10, 0, 0))
            self.assertNotIn('EXTRA_TRIM_GALORE', matched[panel]['command'])
        expected = {
            'epiqc': ('500,000 pairs', 'full GRCh38', '50f4aed', 'Bismark 3.6.0', 'after inspecting the curves',
                      'does not recommend lengths', '2.3% CHH', '0.4% plateau', '0.8%', '52.3% to 77.0%',
                      '3,881', '343,956 to 347,837', 'coordinate-sorted', 'chr1:0.8-9.9 Mb', '3 holds genome-wide'),
            'mouse_pbat_1': ('500,000 pairs', 'full GRCm38.p3', 'after cycle 9', 'borderline', '25.1% to 43.0%',
                             '9 points', 'sensitivity check with 15'),
            'mouse_pbat_2': ('500,000 pairs', 'full GRCm38.p3', '15.6% to 22.1%', 'sensitivity check with 15')}
        for panel, texts in expected.items():
            basis = ' '.join(self.strings(matched[panel]['lengths_basis']))
            for text in texts:
                self.assertIn(text, basis)

        # No 3-prime clips; the mirrored ones are only an optional sensitivity analysis
        rates = {'epiqc': ('0.8%', '2.8%', '77.0% against 81.4%', '72.8% against 72.6%'),
                 'mouse_pbat_1': ('12.7%', '43.0% against 44.2%'), 'mouse_pbat_2': ('3.9%', '22.1% against 24.1%')}
        for panel, arm in matched.items():
            for text in ('No 3-prime clips', 'never measured', 'from calibration runs only, before any evaluation run',
                         'on the pairs that survive trimming in both arms', 'of the same 500,000 raw pairs',
                         'limited to the condition without 3-prime clips',
                         'no bias as long as the 5-prime one', 'last base left after trimming',
                         'do not show that a bias at the physical fragment end was removed', *rates[panel]):
                self.assertIn(text, arm['lengths_basis']['clip3_decision'])
            self.assertIn('CLIP3_R1 and CLIP3_R2 are 0', arm['lengths_rule'])
            sensitivity = arm['optional_sensitivity_mirrored_3p']
            for text in ('Optional sensitivity analysis', 'same trimmed FASTQ for all tools', 'not a measurement'):
                self.assertIn(text, sensitivity['use'])
            pairs = ([(arm['lengths'][assay], sensitivity['lengths'][assay]) for assay in ('wgbs', 'em_seq')]
                     if panel == 'epiqc' else [(arm['lengths'], sensitivity['lengths'])])
            for clip, mirrored in pairs:
                self.assertEqual((clip['clip3_r1'], clip['clip3_r2']), (0, 0))
                self.assertEqual(mirrored, {'clip3_r1': max(1, clip['clip5_r2']), 'clip3_r2': max(1, clip['clip5_r1'])})

        # The documented arm gives CITLALI the same 5-prime lengths and no 3-prime clip
        def options(values):
            return '--trim {clip5_r1},{clip5_r2} --trim-3p 0'.format(**values)

        documented = {name: arms['documented_per_tool'] for name, arms in preprocessing.items()}
        for assay, values in matched['epiqc']['lengths'].items():
            self.assertIn(options(values), documented['epiqc']['citlali'][assay])
            self.assertIn('without --no_poly_g', documented['epiqc']['bismark_biscuit_scbsmap'][assay])
        self.assertIn('--trim-n', documented['epiqc']['bismark_biscuit_scbsmap']['em_seq'])
        self.assertNotIn('--trim-n', documented['epiqc']['bismark_biscuit_scbsmap']['wgbs'])
        for panel in ('mouse_pbat_1', 'mouse_pbat_2'):
            self.assertIn(options(matched[panel]['lengths']), documented[panel]['citlali'])

    def test_clip3_check(self):
        basis = {name: self.manifest['panels'][name]['preprocessing']['matched']['lengths_basis']['clip3_check']
                 for name in ('epiqc', 'mouse_pbat_1', 'mouse_pbat_2')}
        checks = {'wgbs': basis['epiqc']['wgbs'], 'em_seq': basis['epiqc']['em_seq'],
                  'pbat_1': basis['mouse_pbat_1'], 'pbat_2': basis['mouse_pbat_2']}
        # Whole processing: lengths and Bismark unique pairs, CLIP3 = 0 and then mirrored
        expected = {
            'wgbs': (('3,20,0,0', 385237), ('3,20,20,3', 407198)),
            'em_seq': (('0,3,0,0', 364020), ('0,3,3,1', 362991)),
            'pbat_1': (('10,10,0,0', 215137), ('10,10,10,10', 221084)),
            'pbat_2': (('10,10,0,0', 110603), ('10,10,10,10', 120714))}
        readme = (HERE / 'README.md').read_text()
        for name, arms in expected.items():
            self.assertIn('whole processing', checks[name].get('setup', basis['epiqc']['setup']))
            for arm, numbers in zip(('clip3_zero', 'mirrored'), arms):
                found = checks[name][arm]
                self.assertEqual((found['lengths'], found['bismark_unique_pairs']), numbers)
                self.assertFalse([key for key in found if key.startswith('citlali')])
                self.assertIn(f'{numbers[1]:,}', readme)
                self.assertEqual(found['bismark_unique_percent_of_raw_pairs'], round(numbers[1] / 5000, 1))
                self.assertGreaterEqual(found['bismark_unique_percent_of_pairs_left'], found['bismark_unique_percent_of_raw_pairs'])
        # Same raw pairs: raw, dropped in each arm, dropped only when mirrored, in both arms, CpG calls there, one-arm calls
        expected = {
            'wgbs': (100000, 48, 54, 6, 99946, 147507, 143445, -2.8, 6),
            'em_seq': (100109, 109, 109, 0, 100000, 194432, 192960, -0.8, 0),
            'pbat_1': (100000, 880, 2070, 1190, 97930, 93949, 82054, -12.7, 251),
            'pbat_2': (100000, 10273, 12643, 2370, 87357, 124872, 120013, -3.9, 1893)}
        for name, numbers in expected.items():
            same = checks[name]['same_pairs']
            dropped, both, one = same['dropped_by_trim_galore'], same['pairs_in_both_arms'], same['pairs_only_in_clip3_zero']
            calls = both['clip3_zero']['cpg_calls'], both['mirrored']['cpg_calls']
            self.assertEqual((same['raw_pairs'], dropped['clip3_zero'], dropped['mirrored'], dropped['only_mirrored'],
                              both['pairs'], *calls, both['cpg_call_change_percent'], one['cpg_calls']), numbers)
            self.assertEqual((dropped['only_clip3_zero'], same['pairs_only_in_mirrored']), (0, 0))
            # The numbers add up
            self.assertEqual(both['pairs'], same['raw_pairs'] - dropped['mirrored'])
            self.assertEqual(one['pairs'], dropped['only_mirrored'])
            self.assertEqual(both['clip3_zero']['mapped_pairs'] + one['mapped_pairs'], same['mapped_pairs']['clip3_zero'])
            self.assertEqual(both['mirrored']['mapped_pairs'], same['mapped_pairs']['mirrored'])
            self.assertEqual(both['cpg_call_change'], calls[1] - calls[0])
            self.assertEqual(round(100 * (calls[1] / calls[0] - 1), 1), both['cpg_call_change_percent'])
            self.assertIn(f"{calls[0]:,} → {calls[1]:,} | {both['cpg_call_change']:,} ({numbers[7]}%)", readme)
            self.assertIn(f'{-numbers[7]}% of its CpG calls', checks[name]['finding'])
        ends = [checks['wgbs'][arm]['last_base_fragment_end'] for arm in ('clip3_zero', 'mirrored')]
        self.assertEqual([end['r1_chh_percent'] for end in ends], [41.9, 0.7])

    def test_genome_wide_emseq_sample(self):
        sample = self.manifest['panels']['epiqc']['preprocessing']['calibration_sample']
        self.assertEqual((sample['run'], sample['pairs_in_run'], sample['pairs_sampled'], sample['seed']),
                         ('SRR13051147', 170047747, 500000, 72))
        source = sample['source']
        self.assertEqual((source['bytes'], source['md5']), (21361932001, '7c06c927611fc8057529516f796aa186'))
        self.assertIn('SRA, not ENA', source['archive'])
        self.assertEqual(sample['sha256'], {
            'R1': 'b0330f0eb15c7c5730844ea142f2435e0ddbe58e2bc33f428fc69a6c5358b329',
            'R2': '87caf43166feee8ecb180a9dba68c4abb6f93719891ec49ebf7c5856654869c5'})
        for text in ('0.28%', '99.9%', 'chr1:0.8-9.9 Mb'):
            self.assertIn(text, sample['contig_spread'])

    def test_calibration_warnings(self):
        notes = ' '.join(self.manifest['panels']['epiqc']['notes'])
        for text in ('SRR13051147', 'coordinate-sorted', '99.9%', 'chr1:0.8-9.9 Mb', 'N-masked', 'sort order',
                     'uniformly from the whole file'):
            self.assertIn(text, notes)
        for text in ('SRR19268564', '3.38%', '16,900', '99.40%', '0.67%', '67.69%'):
            self.assertIn(text, self.manifest['evaluation']['poly_g'])

    def test_readme_repeats_the_calibration(self):
        readme = (HERE / 'README.md').read_text()
        self.assertIn(self.manifest['tools']['citlali']['commit'], readme)
        self.assertIn(self.manifest['tools']['citlali']['binary_sha256'], readme)
        panels = self.manifest['panels']
        epiqc = panels['epiqc']['preprocessing']['matched']['lengths']
        rows = {'EpiQC WGBS': epiqc['wgbs'], 'EpiQC EM-seq': epiqc['em_seq'],
                'Mouse PBAT 1': panels['mouse_pbat_1']['preprocessing']['matched']['lengths'],
                'Mouse PBAT 2': panels['mouse_pbat_2']['preprocessing']['matched']['lengths']}
        for name, values in rows.items():
            cells = ' | '.join(str(values[key]) for key in ('clip5_r1', 'clip5_r2', 'clip3_r1', 'clip3_r2'))
            self.assertIn(f'| {name} | {cells} |', readme)
        for text in ('--trim-n', 'sorted by coordinate', 'uniformly', '3.38%', '99.40%', '0.67%', '67.69%', '20,258',
                     '63.0%', '62.8%', '65.4%', '51–56%', '34–39%', 'do not rebuild',
                     '0.28%', 'seed 72', 'SRA, not ENA', 'no 3′ clips', 'not a measurement',
                     'Optional sensitivity analysis', 'before any evaluation run'):
            self.assertIn(text, readme)

    def test_hairpin_sequence(self):
        self.assertEqual(self.manifest['panels']['hairpin_bs']['hairpin']['sequence'], hairpin_proxy.HAIRPIN)


if __name__ == '__main__':
    unittest.main()
