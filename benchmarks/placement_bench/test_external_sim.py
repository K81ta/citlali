#!/usr/bin/env python3
"""The adapters of external_sim.py on hand-made simulator files. No simulator is needed.

The fixtures follow the real formats: SAM and headers of ART 2016.06.05 and Mason 2.0.13, and
read names and `positional_changes.txt` of Sherman at commit c6f1c9b.
"""

import gzip
import random
import re
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

import external_sim as ext
import score
from common import TRUTH_COLUMNS, Alignment, Fasta, parse_segments, read_fastq, revcomp, rows

READ = 40


def convert(bases, keep=()):
    """Bisulfite conversion of a strand read 5' to 3', except at the offsets in `keep`."""
    return ''.join('T' if b == 'C' and i not in keep else b for i, b in enumerate(bases))


def fastq(path, records):
    path.write_text(''.join(f'@{name}\n{bases}\n+\n{quality}\n' for name, bases, quality in records))


class Case(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.temp = Path(temp.name)
        rng = random.Random(3)
        bases = rng.choices('ACGT', k=2000)
        bases[110:112] = bases[180:182] = 'CG'
        self.genome = ''.join(bases)
        path = self.temp / 'ref.fa'
        path.write_text('>chr:1\n' + ''.join(self.genome[i:i + 60] + '\n' for i in range(0, 2000, 60))
                        + '>gap\n' + 'ACGTTGCA' * 10 + 'N' * 10 + 'GATTACAG' * 10 + '\n')
        self.fasta = Fasta(path)

    def fragment(self, start, end, reverse=False):
        bases = self.genome[start:end]
        return revcomp(bases) if reverse else bases

    def write(self, pairs, simulator, mode, count=None):
        """Write a panel and return (truths of the scorer, rows, counts)."""
        pairs, out = list(pairs), self.temp / 'panel'
        report = ext.write_panel(pairs, len(pairs) if count is None else count, simulator, mode, self.fasta, out)
        return score.load_truth(out, self.fasta), list(rows(out / 'truth.tsv.gz')), report

    def mapped(self, truth, shift=0):
        """A perfect mapper, or one that is off by `shift`, on the strands of the truth."""
        records = []
        for mate, read in enumerate(truth.reads):
            blocks = []
            for b in truth.blocks(0, mate):
                first, end = max(b.query, 0), min(b.query + b.length, len(read))
                if first < end:
                    start = b.start + (b.query + b.length - end if b.reverse else first - b.query)
                    blocks.append(b._replace(query=first, length=end - first, start=start + shift))
            records.append(Alignment(truth.name, mate + 1, False, False, False, 60, blocks[0].reverse,
                                     blocks[0].chemistry, blocks, ''))
        return records

    def check_scoring(self, truths):
        for shift, label in ((0, 'correct'), (7, 'separable_wrong')):
            found = {name: self.mapped(t, shift) for name, t in truths.items()}
            result, _ = score.score_placement(truths, found)
            count, total = result['bases'][label]
            self.assertEqual(count, total, result['bases'])
            self.assertEqual(total, sum(len(r) for t in truths.values() for r in t.reads)
                             - sum(int(n) for t in truths.values() for n in re.findall(r'(\d+)I', t.row['segments'])))
        self.assertEqual(result['fragments']['any_wrong'], [len(truths)] * 2)


class SamTest(Case):
    def test_columns_are_0_based(self):
        self.assertEqual(ext.sam_columns(101, '3='), [100, 101, 102])
        self.assertEqual(ext.sam_columns(101, '1=1X2I1=2D1='), [100, 101, None, None, 102, 105])
        with self.assertRaisesRegex(ValueError, 'CIGAR'):
            ext.sam_columns(1, '5S10M')

    def test_cigar_of_columns(self):
        for cigar in ('30=', '10=2I18=', '10=3D20=', '1I5=1D4='):
            self.assertEqual(ext.column_cigar(ext.sam_columns(51, cigar))[2], cigar)
        self.assertEqual(ext.column_cigar(ext.sam_columns(51, '10=1X4=')), (50, 65, '15='))

    def test_join_mates(self):
        left = ext.sam_columns(101, '10=')
        self.assertEqual(ext.join_mates(left, ext.sam_columns(116, '10=')), list(range(100, 125)))
        self.assertEqual(ext.join_mates(left, ext.sam_columns(106, '10=')), list(range(100, 115)))
        self.assertEqual(ext.join_mates(left, left), left)
        # The same indel in both mates is one path. An indel in one of them is not.
        gapped = ext.sam_columns(101, '6=2D6=')
        self.assertEqual(ext.join_mates(gapped, ext.sam_columns(104, '3=2D9=')), ext.sam_columns(101, '6=2D9='))
        self.assertIsNone(ext.join_mates(gapped, ext.sam_columns(104, '12=')))
        self.assertIsNone(ext.join_mates(ext.sam_columns(101, '6=1I6='), ext.sam_columns(104, '12=')))
        self.assertIsNone(ext.join_mates(ext.sam_columns(101, '12=1I'), ext.sam_columns(104, '12=')))
        # Reads that run past each other's 5' ends are not one fragment.
        self.assertIsNone(ext.join_mates(ext.sam_columns(105, '10='), ext.sam_columns(101, '10=')))
        # Outside the overlap, an indel belongs to one mate alone.
        self.assertEqual(ext.join_mates(ext.sam_columns(101, '3=1D7='), ext.sam_columns(107, '10=')),
                         ext.sam_columns(101, '3=1D12='))


class ArtTest(Case):
    def files(self, pairs):
        """Pairs as (name, reverse, ((contig, 1-based position, CIGAR, forward bases), the same of mate 2))."""
        sam, reads = ['@HD\tVN:1.4\tSO:unsorted\n'], ([], [])
        for name, reverse, mates in pairs:
            for mate, (contig, position, cigar, bases) in enumerate(mates):
                flipped = reverse != bool(mate)
                flag = 3 + (64, 128)[mate] + (16 if flipped else 32)
                quality = ''.join(chr(40 + i % 30) for i in range(len(bases)))
                sam.append(f'{name}\t{flag}\t{contig}\t{position}\t99\t{cigar}\t=\t1\t0\t{bases}\t{quality}\n')
                reads[mate].append((f'{name}/{mate + 1}', revcomp(bases) if flipped else bases,
                                    quality[::-1] if flipped else quality))
        paths = self.temp / 'reads.sam', self.temp / 'reads1.fq', self.temp / 'reads2.fq'
        paths[0].write_text(''.join(sam))
        for path, records in zip(paths[1:], reads):
            fastq(path, records)
        return paths

    def whole(self, start):
        return 'chr:1', start + 1, f'{READ}=', self.fragment(start, start + READ)

    def test_strands_and_coordinates(self):
        paths = self.files([('chr:1-2', False, (self.whole(100), self.whole(200))),
                            ('chr:1-1', True, (self.whole(700), self.whole(600)))])
        truths, table, report = self.write(ext.parse_art(*paths, self.fasta), 'art', 'dna')
        self.assertEqual({r['segments'] for r in table},
                         {'chr:1:100-240:+:DNA:140=', 'chr:1:600-740:-:DNA:140='})
        for r in table:
            self.assertEqual(tuple(r), TRUTH_COLUMNS)
            self.assertEqual((r['mode'], r['strand_protocol'], r['true_fragment_len'], r['cpg_truth']),
                             ('dna', 'DNA', '140', '.'))
        for truth in truths.values():
            [segment] = truth.segments
            template = self.fragment(segment.start, segment.end, segment.reverse)
            self.assertEqual(truth.reads, [template[:READ], revcomp(template)[:READ]])
        self.assertEqual(report, {'simulated': 2, 'written': 2, 'left_out': {}})
        self.check_scoring(truths)

    def test_indels(self):
        deletion = self.genome[100:115] + self.genome[118:143]
        insertion = self.genome[200:210] + 'GG' + self.genome[210:238]
        mates = ('chr:1', 101, '15=3D25=', deletion), ('chr:1', 201, '10=2I28=', insertion)
        for reverse in (False, True):
            paths = self.files([('chr:1-1', reverse, mates[::-1] if reverse else mates)])
            truths, [row], _ = self.write(ext.parse_art(*paths, self.fasta), 'art', 'dna')
            # CIGARs stay in reference order, also for R1 on the reverse strand.
            self.assertEqual(row['segments'], f'chr:1:100-238:{"-" if reverse else "+"}:DNA:15=3D92=2I28=')
            self.assertEqual(row['true_fragment_len'], '137')
            self.check_scoring(truths)

    def test_mismatches_are_errors(self):
        contig, position, _, bases = self.whole(100)
        wrong = 'A' if bases[5] != 'A' else 'C'
        changed = bases[:5] + wrong + bases[6:]
        good = self.files([('r-1', False, ((contig, position, '5=1X34=', changed), self.whole(200)))])
        _, [row], _ = self.write(ext.parse_art(*good, self.fasta), 'art', 'dna')
        self.assertEqual(row['segments'], 'chr:1:100-240:+:DNA:140=')
        for cigar, start in (('40=', position), ('5=1X34=', position + 1)):
            bad = self.files([('r-1', False, ((contig, start, cigar, changed), self.whole(200)))])
            with self.assertRaisesRegex(ValueError, 'contradicts the reference'):
                list(ext.parse_art(*bad, self.fasta))

    def test_unusable_pairs_are_counted(self):
        start = 100
        gapped = 'chr:1', start + 1, '20=1D20=', self.genome[start:start + 20] + self.genome[start + 21:start + 41]
        near_n = 'gap', 1, '40=', 'ACGTTGCA' * 5
        across = 'gap', 111, '40=', self.fasta.fetch('gap', 110, 150)
        paths = self.files([('a-1', False, (gapped, self.whole(110))), ('a-2', False, (near_n, across)),
                            ('a-3', False, (self.whole(300), self.whole(310)))])
        pairs = list(ext.parse_art(*paths, self.fasta))
        _, table, report = self.write(pairs, 'art', 'dna', 1)
        self.assertEqual(report, {'simulated': 3, 'written': 1,
                                  'left_out': {'mates_disagree': 1, 'ambiguous_reference': 1}})
        self.assertEqual(table[0]['segments'], 'chr:1:300-350:+:DNA:50=')
        with self.assertRaisesRegex(ValueError, '1 usable pairs of 2'):
            self.write(pairs, 'art', 'dna', 2)

    def test_names_are_neutral_and_shuffled(self):
        starts = range(100, 1700, 40)
        paths = self.files([(f'chr:1-{s}', bool(s % 80), (self.whole(s + 90), self.whole(s))[::1 if s % 80 else -1])
                            for s in starts])
        _, table, _ = self.write(ext.parse_art(*paths, self.fasta), 'art', 'dna')
        names = [f'ext_{i}' for i in range(len(starts))]
        self.assertEqual([r['read_name'] for r in table], names)
        for mate in (1, 2):
            panel = self.temp / 'panel' / f'R{mate}.fastq.gz'
            self.assertEqual([n for n, _, _ in read_fastq(panel)], names)
            with gzip.open(panel, 'rt') as lines:
                for header in list(lines)[::4]:
                    self.assertRegex(header, r'^@ext_\d+\n$')
        # The simulator went through the genome in order. The names must not repeat that order.
        order = [parse_segments(r['segments'])[0].start for r in table]
        self.assertEqual(sorted(order), list(starts))
        self.assertNotEqual(order, sorted(order))


class MasonTest(Case):
    def files(self, start, end, reverse, chemistry, keep=(), changes=None):
        """One pair. `keep` holds unconverted positions; `changes` edits (header CIGAR, SAM, bases) of mate 1."""
        top = ''.join(b if p in keep else {'C2T': {'C': 'T'}, 'G2A': {'G': 'A'}, 'DNA': {}}[chemistry].get(b, b)
                      for p, b in enumerate(self.genome[start:end], start))
        sam, paths = '', (self.temp / 'reads.sam', self.temp / 'reads1.fq', self.temp / 'reads2.fq')
        for mate in (0, 1):
            flipped = reverse != bool(mate)
            position = end - READ if flipped else start
            forward = top[position - start:position - start + READ]
            fields = {'cigar': f'{READ}M', 'template': forward, 'bases': forward, 'position': position + 1,
                      'sam_cigar': f'{READ}M', 'begin': position}
            if changes and not mate:
                fields |= changes(fields, top)
            template, bases = (revcomp(s) if flipped else s for s in (fields['template'], fields['bases']))
            header = (f'simulated.1/{mate + 1} SEQUENCE=0 HAPLOTYPE=0 BEGIN_POS={fields["begin"]} '
                      f'SAMPLE_SEQUENCE={template} CIGAR={fields["cigar"]} STRAND={"FR"[flipped]} '
                      'NUM_SNPS=0 NUM_INDELS=0')
            fastq(paths[1 + mate], [(header, bases, 'I' * len(bases))])
            sam += (f'simulated.1\t{3 + (64, 128)[mate] + (16 if flipped else 32)}\tchr:1\t{fields["position"]}\t255\t'
                    f'{fields["sam_cigar"]}\t=\t1\t0\t{fields["bases"]}\t{"I" * len(bases)}\tNM:i:0\n')
        paths[0].write_text(sam)
        return paths

    def test_strand_protocols(self):
        for protocol, reverse, chemistry in (('OT', False, 'C2T'), ('OB', True, 'G2A'),
                                             ('CTOT', True, 'C2T'), ('CTOB', False, 'G2A')):
            cytosine = 110 if chemistry == 'C2T' else 111
            for state, keep in (('M', {cytosine}), ('U', ())):
                paths = self.files(100, 220, reverse, chemistry, keep)
                truths, [row], _ = self.write(ext.parse_mason(*paths, self.fasta, 'non-directional'),
                                              'mason', 'non-directional')
                self.assertEqual(row['strand_protocol'], protocol)
                self.assertEqual(row['segments'], f'chr:1:100-220:{"-" if reverse else "+"}:{chemistry}:120=')
                self.assertIn(f'chr:1:{cytosine}:{"+" if chemistry == "C2T" else "-"}:{state}',
                              row['cpg_truth'].split(','))
                self.check_scoring(truths)
        # A complementary strand cannot come from a directional library.
        with self.assertRaisesRegex(ValueError, 'contradicts the reference'):
            list(ext.parse_mason(*paths, self.fasta, 'directional'))

    def test_dna(self):
        paths = self.files(100, 220, True, 'DNA')
        _, [row], _ = self.write(ext.parse_mason(*paths, self.fasta, 'dna'), 'mason', 'dna')
        self.assertEqual((row['segments'], row['strand_protocol'], row['cpg_truth']),
                         ('chr:1:100-220:-:DNA:120=', 'DNA', '.'))

    def test_sequencing_errors_do_not_change_the_state(self):
        def error(fields, _):
            # The unconverted cytosine at 110 is read as T.
            bases = fields['bases']
            self.assertEqual(bases[10], 'C')
            return {'bases': bases[:10] + 'T' + bases[11:], 'cigar': '10M1X29M'}

        paths = self.files(100, 220, False, 'C2T', {110}, error)
        _, [row], _ = self.write(ext.parse_mason(*paths, self.fasta, 'directional'), 'mason', 'directional')
        self.assertIn('chr:1:110:+:M', row['cpg_truth'].split(','))

    def test_path_with_fewer_edits(self):
        """The simulated path of R1 on the reverse strand, listed 5' to 3' in the read name."""
        def deletion(sam_cigar, shift):
            def change(fields, top):
                begin = fields['begin'] - 1
                template = top[begin - 100:begin - 100 + READ + 1]
                return {'begin': begin, 'template': template, 'bases': template[:15] + template[16:],
                        'cigar': '25M1D15M', 'sam_cigar': sam_cigar, 'position': begin + 1 + shift}
            return change

        for sam_cigar, shift in (('15M1D25M', 0), ('40M', 1)):
            paths = self.files(100, 220, True, 'G2A', (), deletion(sam_cigar, shift))
            truths, [row], _ = self.write(ext.parse_mason(*paths, self.fasta, 'directional'), 'mason', 'directional')
            self.assertEqual(row['segments'], 'chr:1:100-220:-:G2A:94=1D25=')
            self.check_scoring(truths)

    def test_contradictions(self):
        def silent(fields, _):
            return {'bases': fields['bases'].translate(str.maketrans('ACGT', 'CATG'))}

        paths = self.files(100, 220, False, 'C2T', (), silent)
        with self.assertRaisesRegex(ValueError, 'lists 0 errors'):
            list(ext.parse_mason(*paths, self.fasta, 'directional'))
        paths = self.files(100, 220, False, 'C2T', (), lambda fields, _: {'begin': fields['begin'] + 1})
        with self.assertRaisesRegex(ValueError, 'contradicts the reference'):
            list(ext.parse_mason(*paths, self.fasta, 'directional'))


class ShermanTest(Case):
    def files(self, fragments, bwa=False):
        """Fragments as (start, end, original strand, swapped, {unconverted positions})."""
        reads, changes = ([], []), []
        for number, (start, end, strand, swapped, keep, *errors) in enumerate(fragments, 1):
            step = 1 if strand == '+' else -1
            bases = self.genome[start - 1:end + 1]
            if strand == '-':
                bases = revcomp(bases)
            bases = bases[1:]  # 5' to 3' on the original strand, and one base more
            positions = range(start, end + 1) if step > 0 else range(end - 1, start - 2, -1)
            converted = []
            size = end - start
            for first in (0, size - READ):
                window = range(first, first + READ + 1)
                shown = ''
                for i in window:
                    change = bases[i] == 'C' and positions[i] not in keep
                    shown += 'T' if change else bases[i]
                    if change:
                        changes.append(f'chr:1\t{positions[i] + 1}\tconverted_CH\n')
                converted.append(shown[:-1])
            one, two = converted[0], revcomp(converted[1])
            if swapped:
                one, two = two, one
            for i in errors:
                one = one[:i] + ('A' if one[i] != 'A' else 'G') + one[i + 1:]
            for mate, read in enumerate((one, two), 1):
                suffix = f'/{mate}' if bwa else f'_R{mate}'
                reads[mate - 1].append((f'{number}_chr:1:{start + 1}-{end}{suffix}', read, 'I' * READ))
        paths = self.temp / 's1.fq', self.temp / 's2.fq', self.temp / 'positional_changes.txt'
        for path, records in zip(paths, reads):
            fastq(path, records)
        paths[2].write_text(''.join(changes))
        return paths

    def test_strand_protocols(self):
        for bwa in (False, True):
            for protocol, strand, swapped, segment in (('OT', '+', False, '+:C2T'), ('OB', '-', False, '-:G2A'),
                                                       ('CTOT', '+', True, '-:C2T'), ('CTOB', '-', True, '+:G2A')):
                cytosine = 110 if strand == '+' else 111
                for state, keep in (('M', {cytosine}), ('U', set())):
                    paths = self.files([(100, 220, strand, swapped, keep, 4)], bwa)
                    truths, [row], _ = self.write(ext.parse_sherman(*paths, self.fasta, 'non-directional'),
                                                  'sherman', 'non-directional')
                    self.assertEqual((row['strand_protocol'], row['segments']),
                                     (protocol, f'chr:1:100-220:{segment}:120='))
                    self.assertIn(f'chr:1:{cytosine}:{strand}:{state}', row['cpg_truth'].split(','))
                    self.check_scoring(truths)

    def test_only_covered_cpgs_of_the_converted_strand(self):
        paths = self.files([(100, 220, '+', False, {180})])
        _, [row], _ = self.write(ext.parse_sherman(*paths, self.fasta, 'directional'), 'sherman', 'directional')
        covered = [*range(100, 140), *range(180, 220)]
        expected = [f'chr:1:{p}:+:{"M" if p == 180 else "U"}' for p in covered if self.genome[p:p + 2] == 'CG']
        self.assertEqual(row['cpg_truth'].split(','), expected)

    def test_truth_set_is_divided_among_adjacent_fragments(self):
        """The second fragment continues the run of the first one inside its last window."""
        for strand, second in (('+', (190, 330)), ('-', (1, 131))):
            fragments = [(100, 220, strand, False, set(range(195, 220) if strand == '+' else range(100, 125))),
                         (*second, strand, False, set()), (600, 720, '+', False, {610})]
            pairs = list(ext.parse_sherman(*self.files(fragments), self.fasta, 'directional'))
            for pair, (_, _, _, _, keep) in zip(pairs, fragments, strict=True):
                reported = {p for m in pair.mates for p in m.columns}
                original = 'C' if pair.chemistry == 'C2T' else 'G'
                self.assertEqual(pair.converted & reported,
                                 {p for p in reported if self.genome[p] == original and p not in keep})

    def test_contradictions(self):
        paths = self.files([(100, 220, '+', False, set())])
        with open(paths[2], 'a') as changes:
            changes.write('chr:1\t1500\tconverted_CH\n')
        with self.assertRaisesRegex(ValueError, 'fits no read'):
            list(ext.parse_sherman(*paths, self.fasta, 'directional'))
        paths = self.files([(100, 100 + 2 * READ, '+', False, set())])
        with self.assertRaisesRegex(ValueError, 'overlapping mates'):
            list(ext.parse_sherman(*paths, self.fasta, 'directional'))


if __name__ == '__main__':
    unittest.main()
