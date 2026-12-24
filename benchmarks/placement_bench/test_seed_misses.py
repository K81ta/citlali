import tempfile
import unittest
from pathlib import Path

from common import Fasta, parse_segments, read_fastq, revcomp
from seed_misses import example, competitor, region_evidence


def span(contig, start, end):
    return dict(contig=contig, start=start, end=end, orientation='+', comparison='DNA')


class SeedMissTests(unittest.TestCase):
    r1 = span('truth', 32, 64)
    r2 = span('truth', 270, 302)
    decoy = span('decoy', 48, 80)
    truth, = parse_segments('truth:32-302:+:DNA:270=')

    def test_example_origin_and_decoy_are_independent_of_mapper_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            panel = Path(tmp) / 'reads'
            example(panel)
            reads = {name: revcomp(bases) for name, bases, _ in read_fastq(panel / 'R2.fastq.gz')}
            ref = Fasta(panel / 'genome.fa')
            self.addCleanup(ref.data.close)
            source, decoy = ref.fetch('truth', 270, 302), ref.fetch('decoy', 48, 80)
            self.assertEqual(source, reads['control'])
            self.assertEqual([i for i, (a, b) in enumerate(zip(source, reads['probe'])) if a != b], [7, 15, 23, 31])
            self.assertEqual(sum(a != b for a, b in zip(decoy, reads['probe'])), 5)
            self.assertEqual(decoy[:15], reads['probe'][:15])

    def test_look_at_the_failed_mate_not_its_correct_partner(self):
        top = dict(score=10, components=[self.r1, self.decoy])
        anchor = self.r1 | dict(origin='primary')
        seen = [(270, 302)]
        self.assertEqual(region_evidence(self.truth, seen, [anchor], [top]), ('no_anchor_or_ranked_span', '.'))
        self.assertEqual(region_evidence(self.truth, seen, [self.r2 | dict(origin='rescue')], [top]),
                         ('anchor_no_ranked_span', 'rescue'))
        # A placement may reach the region even without an anchor on it.
        rival = dict(score=7, components=[self.r2])
        self.assertEqual(region_evidence(self.truth, seen, [], [top, rival]), ('lower_score_span', '.'))
        rival['score'] = top['score']
        self.assertEqual(region_evidence(self.truth, seen, [], [top, rival]), ('top_score_span', '.'))

    def test_report_tied_alternatives_and_missing_witnesses_separately(self):
        witnesses = [dict(score=9, components=[self.r1, self.decoy]), dict(score=7, components=[self.r1])]
        self.assertEqual(competitor(dict(best_competitor_score=7), witnesses),
                         ('subset_of_selected', 'truth:32-64:+:DNA'))
        witnesses.append(dict(score=7, components=[self.r2]))
        self.assertEqual(competitor(dict(best_competitor_score=7), witnesses)[0], 'different_spans+subset_of_selected')
        self.assertEqual(competitor(dict(best_competitor_score=8), witnesses)[0], 'untraced_at_score')
        self.assertEqual(competitor(dict(best_competitor_score=None), witnesses)[0], 'none')
