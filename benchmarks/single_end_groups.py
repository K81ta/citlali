"""Compare two single-end grouping policies on a small, known-family panel.

Usage: python3 benchmarks/single_end_groups.py BASELINE TRIAL OUTPUT
Requires samtools on PATH. OUTPUT must not exist.
"""
import collections
import gzip
import json
import random
import re
import subprocess
import sys
from itertools import combinations
from tempfile import TemporaryDirectory
from pathlib import Path


ADAPTER = "AGATCGGAAGAGCACACGTC"


def panel(out):
    rng = random.Random(112)
    ref = ["".join(rng.choice("ACGT") for _ in range(2500)) for _ in range(2)]
    (out / "ref.fa").write_text("".join(f">chr{i+1}\n{s}\n" for i, s in enumerate(ref)))
    records = []

    def add(name, seq, methylated, adapter=True, quality="I"):
        seq = "".join("T" if b == "C" and not (methylated and seq[i:i+2] == "CG")
                      else b for i, b in enumerate(seq)) + (ADAPTER if adapter else "")
        records.append((name, f"@{name}\n{seq}\n+\n{quality * len(seq)}\n"))

    def reverse(s):
        return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]

    # The part before the dot identifies the original molecule. rep is the
    # higher-quality full observation or the first one when quality is tied.
    add("A.rep", ref[0][100:181], True)
    add("A.copy", ref[0][100:181], True, quality="?")
    add("B.rep", ref[0][100:216], False)
    add("C.rep", reverse(ref[0][431:510]), False)
    add("C.copy", reverse(ref[0][431:510]), False, quality="?")
    add("D.rep", reverse(ref[0][402:510]), True)
    # A shorter observation of E ends before the adapter of either E or F.
    add("E.rep", ref[0][700:792], True)
    add("E.copy", ref[0][700:774], True, adapter=False)
    add("F.rep", ref[0][700:816], False)
    # Equal lengths do not distinguish independent molecules.
    add("G.rep", ref[0][1000:1093], False)
    add("H.rep", ref[0][1000:1093], True)
    # Near-terminal insertion: same reference endpoints, different raw length.
    template = ref[0][1250:1350]
    add("I.rep", template, True)
    add("J.rep", template[:-8] + "A" + template[-8:], True)
    # Both read-through molecules share the same two-arm junction.
    left = ref[0][1500:1572]
    add("K.rep", left + ref[1][200:263], True)
    add("K.copy", left + ref[1][200:263], True, quality="?")
    add("L.rep", left + ref[1][200:278], False)
    # None of these has evidence of the 3' end. Different read lengths
    # do not establish different physical lengths.
    add("M.rep", ref[0][1830:1933], True, adapter=False)
    add("M.copy", ref[0][1830:1912], True, adapter=False)
    add("Q.rep", ref[0][1830:1922], False, adapter=False)
    # A read insertion from sequencing error, not a second molecule.
    template = ref[0][2070:2170]
    add("N.rep", template, True)
    add("N.copy", template[:-8] + "A" + template[-8:], True, quality="?")
    # A deletion near the adapter gives the shorter physical molecule
    # the same reference span as its undeleted counterpart.
    template = ref[1][550:650]
    add("O.rep", template, True)
    add("P.rep", template[:-9] + template[-8:], False)
    # An unaligned overhang immediately before the adapter at the reference end.
    tail = ref[0][-98:]
    add("R.rep", tail, False)
    add("S.rep", tail + "GA", True)
    for path, rows in (("all.fq", records), ("representatives.fq",
                      [(n, r) for n, r in records if n.endswith(".rep")])):
        (out / path).write_text("".join(r for _, r in rows))
    return dict(records)


def sam(directory):
    text = subprocess.check_output(["samtools", "view", directory / "alignments.bam"], text=True)
    return [line.split("\t") for line in text.splitlines()]


def primary(rows):
    return [row for row in rows if not int(row[1]) & (0x100 | 0x800)]


def reference_span(row):
    length = sum(int(n) for n, op in re.findall(r"(\d+)([A-Z=])", row[5]) if op in "MDN=X")
    return row[2], int(row[3]), length


def tables(directory):
    cov, pat = collections.Counter(), collections.Counter()
    for name, counter in (("cov", cov), ("pat", pat)):
        with gzip.open(directory / f"methylation.{name}.gz", "rt") as stream:
            for line in stream:
                fields = line.rstrip().split("\t")
                if name == "cov":
                    for state, count in zip("MU", fields[4:6]):
                        counter[fields[0], fields[1], state] += int(count)
                else:
                    counter[tuple(fields[:-1])] += int(fields[-1])
    return cov, pat


def run(binary, out, fq, name, extra=(), archive=None):
    dest = out / name
    common = ["-r", out / "ref", "-e", "bam,coverage,pat", "-t", "1", "-m", "384MiB"]
    subprocess.run([binary, "run", "meth", "-1", out / fq, "-d", "directional",
                    "--adapter1", ADAPTER, "-o", dest, *common, *extra], check=True)
    replay = out / (name + "-export")
    # Replaying the trial from the baseline archive also checks that length
    # evidence survives storage; the trial never needs to remap to recover it.
    if archive is None:
        archive = dest / "mapping.citlali-fragments"
    subprocess.run([binary, "export", archive,
                    "-o", replay, *common], check=True)
    rows = sam(dest)
    assert rows == sam(replay), name + ": replay changed BAM records"
    for suffix in ("cov", "pat"):
        path = f"methylation.{suffix}.gz"
        assert (dest / path).read_bytes() == (replay / path).read_bytes(), path
    return rows, tables(dest)


def mismatched_pairs(binary, out, records, *, with_length):
    # BAM flags identify representatives, not group IDs. Test each pair that
    # shares a planted 5′ end in isolation to identify false merges and splits.
    merges, splits = [], []
    for locus in ("AB", "CD", "EF", "GH", "IJ", "KL", "MQ", "N", "OP", "RS"):
        members = [n for n in records if n.split(".")[0] in locus]
        for a, b in combinations(members, 2):
            with TemporaryDirectory(dir=out) as tmp:
                work = Path(tmp)
                fq = work / "pair.fq"
                fq.write_text(records[a] + records[b])
                subprocess.run([binary, "run", "meth", "-1", fq, "-d", "directional",
                                "--adapter1", ADAPTER, "-r", out / "ref", "-o", work / "run",
                                "-e", "bam", "--no-fragments", "-t", "1", "-m", "384MiB"],
                               check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
                reads = primary(sam(work / "run"))
            assert len(reads) == 2 and {r[0] for r in reads} == {a, b}, (a, b)
            assert all(not int(r[1]) & 4 and "ZD:Z:unresolved" not in r[11:] for r in reads)
            duplicate_count = sum(bool(int(r[1]) & 0x400) for r in reads)
            assert duplicate_count in (0, 1), (a, b, duplicate_count)
            grouped = duplicate_count == 1
            if (a, b) == ("A.rep", "A.copy"):
                assert grouped, "copies of the same measured molecule must group"
            if (a, b) == ("A.rep", "B.rep"):
                assert grouped == (not with_length), "wrong grouping policy: check the supplied binaries"
            same_family = a.split(".")[0] == b.split(".")[0]
            if grouped != same_family:
                (merges if grouped else splits).append((a, b))
    return merges, splits


def main():
    base, trial, dest = sys.argv[1:]
    out = Path(dest).resolve()
    out.mkdir(parents=True)
    records = panel(out)
    subprocess.run([base, "prepare", out / "ref.fa", "-o", out / "ref", "-i", "meth",
                    "-t", "1", "-m", "384MiB"], check=True)
    _, truth = run(base, out, "representatives.fq", "known-families", ["--no-dedup"])
    print("policy\tfalse-merge pairs\tfalse-split pairs\tmissing families\tsplit families\trepresentatives\tCpG missing/extra\tPAT missing/extra")
    for label, binary in (("one-end", base), ("adapter-length", trial)):
        archive = out / "one-end" / "mapping.citlali-fragments" if label == "adapter-length" else None
        rows, values = run(binary, out, "all.fq", label, archive=archive)
        reads = primary(rows)
        assert sorted(r[0] for r in reads) == sorted(records)
        assert all(not int(r[1]) & 4 for r in reads)
        assert all(int(r[1]) & 0x10 for r in reads if r[0][0] in "CD")
        assert any("I" in r[5] for r in reads if r[0] == "J.rep")
        assert "D" in next(r[5] for r in reads if r[0] == "P.rep")
        by_name = {r[0]: r for r in reads}
        for first, second in [("I.rep", "J.rep"), ("O.rep", "P.rep"), ("R.rep", "S.rep")]:
            assert reference_span(by_name[first]) == reference_span(by_name[second]), (first, second)
        assert {r[0] for r in rows if int(r[1]) & 0x800} == {"K.rep", "K.copy", "L.rep"}
        assert all((int(r[1]) & 0x400) == (int(by_name[r[0]][1]) & 0x400) for r in rows)
        kept = sorted(r[0] for r in reads if not int(r[1]) & 0x400)
        counts = collections.Counter(n.split(".")[0] for n in kept)
        expected = {n.split(".")[0] for n in records}
        missing = sorted(expected - counts.keys())
        split = sorted(n for n, count in counts.items() if count > 1)
        merges, splits = mismatched_pairs(binary, out, records, with_length=label == "adapter-length")
        print(f"{label}: false merges {merges}; false splits {splits}", file=sys.stderr)
        print(label, len(merges), len(splits), ",".join(missing) or "-", ",".join(split) or "-", ",".join(kept),
              *(f"{sum((t-v).values())}/{sum((v-t).values())}" for t, v in zip(truth, values)), sep="\t")
        summary = json.loads((out / label / "citlali.json").read_text())
        assert summary["execution_summary"]["molecule_summary"]["eligible_fragments"] == len(records)
        print(f"{label}: {len(records)} reads; {summary['mapping_summary']['fragment_lengths']['resolved']} measured ends", file=sys.stderr)


if __name__ == "__main__":
    main()
