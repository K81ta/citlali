import unittest

from competitor_counts import compare

NAT = 1 << 32


def replay(scores, second, q=21, *, limited=False, unresolved=False, tied=False):
    report = dict(mapq=q, search_limited=limited, equal_best_distinct_identity=tied,
                  mapq_evidence=dict(best_score=scores[0] * NAT,
                                     best_competitor_score=None if second is None else second * NAT,
                                     competitor_absent_censored=second is None, unresolved_competitor=unresolved,
                                     observed_competitors=len(scores) - 1))
    return compare(report, [dict(score=s * NAT) for s in scores])


class CompetitorCountsTest(unittest.TestCase):
    def test_second_equal_rival_costs_three_phred(self):
        self.assertEqual(replay([100, 95, 95], 95), ('witnessed', 2, 21, 21, 18))
        self.assertEqual(replay([100, 95, 95], 95, 11, limited=True)[-1], 8)
        self.assertEqual(replay([100, 95, 70], 95)[-1], 21)
        self.assertEqual(replay([100, 80, 80], 80, q=30)[-1], 30)

    def test_missing_and_bounded_scores_are_not_solved_identities(self):
        self.assertEqual(replay([100], None), ('no_score', 0, None, 21, 21))
        self.assertEqual(replay([100], 95), ('bound_only', 0, 21, 21, 21))
        self.assertEqual(replay([100, 94, 94], 95), ('bound_dominates', 2, 21, 21, 21))
        self.assertEqual(replay([100, 95, 95], 95, q=19, unresolved=True)[-1], 19)
        self.assertEqual(replay([100, 100, 100], 100, q=0, tied=True)[-1], 0)
