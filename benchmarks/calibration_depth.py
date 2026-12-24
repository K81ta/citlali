"""Compare individual end positions in untrimmed CITLALI calibration reports.

Only raw within-context counts enter the comparison. No trim or ignore length
is selected. See the calibration-depth example in benchmarks/README.md.
"""

import argparse
import csv
import sys
from pathlib import Path


CONTEXTS = ("cpg", "chg", "chh")
ENDS = ("5p", "ordinary-3p", "read-through-3p")
TRIMS = ("trim_r1_5p", "trim_r2_5p", "trim_r1_3p", "trim_r2_3p")


def summarize(report, edge, start, stop):
    with (report / "calibrate-placements.tsv").open() as stream:
        baseline = next((row for row in csv.DictReader(stream, delimiter="\t")
                         if all(row[key] == "0" for key in TRIMS)), None)
    if baseline is None:
        raise ValueError(f"{report}: no untrimmed placement")
    mates = ("R1", "R2") if "pairs" in baseline else ("R1",)
    fragments = baseline["pairs"] if "pairs" in baseline else baseline["reads"]
    counts = {}
    interior = {}
    with (report / "calibrate-cycles.tsv").open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["placement"] != baseline["placement"] or row["end"] not in ENDS:
                continue
            bp = int(row["distance_bp"])
            if bp > edge and not start <= bp <= stop:
                continue
            for ctx in CONTEXTS:
                key = row["mate"], row["end"], ctx
                m, n = int(row[f"{ctx}_m"]), int(row[f"{ctx}_n"])
                if bp <= edge:
                    counts[key, bp] = m, n
                else:
                    sm, sn = interior.get(key, (0, 0))
                    interior[key] = sm + m, sn + n
    for mate in mates:
        for end in ENDS:
            for ctx in CONTEXTS:
                key = mate, end, ctx
                sm, sn = interior.get(key, (0, 0))
                for bp in range(1, edge + 1):
                    m, n = counts.get((key, bp), (0, 0))
                    difference = f"{100 * (m / n - sm / sn):.2f}" if n and sn else "NA"
                    yield report, fragments, *key, bp, m, n, sm, sn, difference


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reports", nargs="+", type=Path, help="calibrate meth output directories")
    parser.add_argument("--edge", type=int, default=15, help="report positions 1..EDGE individually")
    parser.add_argument("--interior", nargs=2, type=int, metavar=("FIRST", "LAST"), required=True,
                        help="inclusive reference window, counted from the same end")
    args = parser.parse_args()
    first, last = args.interior
    if not 1 <= args.edge < first <= last:
        parser.error("require 1 <= edge < interior FIRST <= LAST")
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(("report", "fragments", "mate", "end", "context", "distance_bp", "m", "n",
                  "interior_m", "interior_n", "end_minus_interior_pp"))
    try:
        for report in args.reports:
            out.writerows(summarize(report, args.edge, first, last))
    except (OSError, ValueError, KeyError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
