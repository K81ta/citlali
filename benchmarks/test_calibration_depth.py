import tempfile
import unittest
from pathlib import Path

from calibration_depth import summarize


class CalibrationDepth(unittest.TestCase):
    def test_untrimmed_end_uses_its_own_context_and_pools_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            report = Path(tmp)
            placements = report / "calibrate-placements.tsv"
            header = "placement\ttrim_r1_5p\ttrim_r2_5p\ttrim_r1_3p\ttrim_r2_3p\tpairs\n"
            placements.write_text(header + "0\t1\t0\t0\t0\t40\n1\t0\t0\t0\t0\t40\n")
            (report / "calibrate-cycles.tsv").write_text(
                "placement\tmate\tend\tdistance_bp\tcpg_m\tcpg_n\tchg_m\tchg_n\tchh_m\tchh_n\n"
                "0\tR1\t5p\t1\t8\t8\t1\t4\t0\t0\n"  # trimmed
                "1\tR1\t5p\t1\t1\t4\t1\t4\t0\t0\n"
                "1\tR1\t5p\t3\t2\t2\t0\t8\t0\t8\n"
                "1\tR1\t5p\t4\t1\t8\t0\t0\t0\t8\n"
                "1\tR1\tordinary-3p\t3\t5\t5\t5\t5\t5\t5\n"
                "1\tR2\t5p\t3\t5\t5\t5\t5\t5\t5\n")
            rows = {tuple(row[2:6]): row[6:] for row in summarize(report, 1, 3, 4)}
            self.assertEqual(rows["R1", "5p", "cpg", 1], (1, 4, 3, 10, "-5.00"))
            self.assertEqual(rows["R1", "5p", "chg", 1], (1, 4, 0, 8, "25.00"))
            self.assertEqual(rows["R1", "ordinary-3p", "cpg", 1], (0, 0, 5, 5, "NA"))
            self.assertEqual(rows["R1", "read-through-3p", "cpg", 1], (0, 0, 0, 0, "NA"))
            placements.write_text(header.replace("pairs", "reads") + "1\t0\t0\t0\t0\t40\n")
            self.assertEqual({row[2] for row in summarize(report, 1, 3, 4)}, {"R1"})
            placements.write_text(header + "0\t1\t0\t0\t0\t40\n")
            with self.assertRaisesRegex(ValueError, "no untrimmed placement"):
                list(summarize(report, 1, 3, 4))
