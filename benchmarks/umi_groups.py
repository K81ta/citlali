"""Small paired-end grouping experiment. Requires Python 3.11+ and samtools.

Usage: python3 benchmarks/umi_groups.py CITLALI Bismark OUTPUT
Bismark is the v3.5.1 suite binary; OUTPUT must not exist.
"""
from collections import Counter, defaultdict
from dataclasses import dataclass
import gzip
from pathlib import Path
import random
import subprocess
import sys


READ = 72
INSERT = 108


@dataclass(frozen=True)
class Pair:
    name: str
    family: str
    library: str
    start: int
    umi: str | None
    umi_q: int | None
    read_q: int
    methylated: bool
    true_umi: str | None = None

    @property
    def qname(self):
        return f"{self.name}:{self.umi}" if self.umi is not None else self.name


# A.copy is first in its family and has a PCR substitution at one of the
# overlapping CpGs. UMI quality is external, not part of aligned BAM QUAL.
PANEL = (
    Pair("A.copy", "A", "lib-a", 100, "AACCGGTT", 30, 30, True),
    Pair("A.rep", "A", "lib-a", 100, "AACCGGTT", 30, 40, True),
    Pair("A.missing", "A", "lib-a", 100, None, None, 32, True),
    Pair("B.rep", "B", "lib-a", 100, "CCAATTGG", 30, 40, False),
    Pair("B.copy", "B", "lib-a", 100, "CCAATTGG", 30, 30, False),
    Pair("C.rep", "C", "lib-a", 450, "AACCGGTT", 30, 40, True),
    Pair("D.rep", "D", "lib-b", 100, "AACCGGTT", 30, 40, False),
    Pair("E.rep", "E", "lib-a", 100, None, None, 38, False),
    Pair("F.rep", "F", "lib-a", 800, "GGGAACAT", 30, 40, True),
    Pair("F.copy-low", "F", "lib-a", 800, "GGGAACAT", 19, 30, True),
    # Independent molecule; a tag base error at Q19 makes it read as F's tag.
    Pair("G.rep", "G", "lib-a", 800, "GGGAACAT", 19, 39, False, true_umi="GGGAACAA"),
    Pair("H.rep", "H", "lib-a", 100, None, None, 38, True),
)
LIBRARIES = ("lib-a", "lib-b")
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def process(*argv, expect_ok=True):
    result = subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if expect_ok and result.returncode != 0:
        raise RuntimeError(f"{argv}: {result.stderr}")
    return result


def read_bam(path):
    header, records = [], defaultdict(list)
    for line in process("samtools", "view", "--no-PG", "-h", path).stdout.splitlines():
        if line.startswith("@"):
            header.append(line)
        else:
            fields = line.split("\t")
            records[fields[0]].append(fields)
    for name, rows in records.items():
        assert len(rows) == 2 and all(not int(row[1]) & 0x904 for row in rows), name
        rows.sort(key=lambda row: int(row[1]) & 0x80)
        assert [int(row[1]) & 0xC0 for row in rows] == [0x40, 0x80], name
    return header, records


def write_fastq(path, ref, pairs):
    with path.open("w") as fq:
        for pair in pairs:
            template = ref[pair.start:pair.start + INSERT]
            converted = ["T" if b == "C" and not (pair.methylated and template[i:i+2] == "CG")
                         else b for i, b in enumerate(template)]
            if pair.name == "A.copy":
                overlap = template.index("CG", INSERT - READ, READ)
                converted[overlap] = "T"
            seq = "".join(converted)
            for bases in (seq[:READ], seq[-READ:].translate(COMPLEMENT)[::-1]):
                fq.write(f"@{pair.qname}\n{bases}\n+\n{chr(33 + pair.read_q) * READ}\n")


def run(citlali, root, ref, lib, pairs, label):
    dest = root / label / lib
    dest.parent.mkdir(exist_ok=True)
    fq = dest.with_suffix(".fq")
    write_fastq(fq, ref, pairs)
    process(citlali, "run", "meth", "-r", root / "ref", "--interleaved", fq, "-o", dest,
            "-d", "directional", "--adapter1", "none", "--adapter2", "none",
            "--sample", "fixture", "--library", lib, "--rg", lib, "--no-dedup",
            "-e", "bam,coverage,pat", "-t", "1", "-m", "384MiB")
    return dest


def export(citlali, root, source, dest, *flags):
    process(citlali, "export", source / "mapping.citlali-fragments",
            "-r", root / "ref", "-o", dest, "-e", "bam,coverage,pat", "-t", "1",
            "-m", "384MiB", *flags)
    return dest


def bismark_dedup(bismark, root, label, bam, pairs, *, expect_ok=True):
    dest = root / label
    dest.mkdir()
    libraries = dict.fromkeys(pair.library for pair in pairs)
    first = pairs[0].library
    # Keep the original placements. The Bismark parser requires XM;
    # a dot for each base supplies the tag without adding methylation calls.
    # Only the selected QNAMEs are used from Bismark; never its XM output.
    header = [line for line in bam[first][0] if not line.startswith(("@HD", "@RG"))]
    for lib in libraries:
        header.extend(line for line in bam[lib][0] if line.startswith("@RG"))
    sam = dest / "paired.sam"
    sam.write_text("\n".join(["@HD\tVN:1.6\tSO:unsorted", *header,
                             *("\t".join(row + ["XM:Z:" + "." * len(row[9])]) for pair in pairs
                               for row in bam[pair.library][1][pair.qname])]) + "\n")
    outcome = process(bismark, "dedup", "--paired", "--barcode", "--umi_mismatches", "0",
                      "--output_dir", dest,
                      "--outfile", "retained", sam, expect_ok=expect_ok)
    if not expect_ok:
        assert outcome.returncode != 0 and 'failed to extract from qname="A.missing"' in outcome.stderr, outcome.stderr
        return outcome.stderr
    _, records = read_bam(dest / "retained.deduplicated.bam")
    assert records.keys() <= {pair.qname for pair in pairs}
    return set(records)


def retained_by_tag(bam, *, min_tag_q=None, first=False):
    kept = {}
    for pair in PANEL:
        rows = bam[pair.library][1][pair.qname]
        # The panel asserts ungapped, forward/R1 reverse/R2 directional pairs.
        # Their positions suffice to recover both 5' endpoints.
        position = tuple((r[2], r[3]) for r in rows)
        has_tag = pair.umi is not None and (min_tag_q is None or pair.umi_q >= min_tag_q)
        key = (pair.library, position, pair.umi) if has_tag else pair.qname
        if key not in kept or (not first and pair.read_q > kept[key].read_q):
            kept[key] = pair
    return {pair.qname for pair in kept.values()}


def output_counts(dirs):
    cov, pat = Counter(), Counter()
    for lib, directory in dirs.items():
        for kind, count in (("cov", cov), ("pat", pat)):
            with gzip.open(directory / f"methylation.{kind}.gz", "rt") as f:
                for line in f:
                    fields = line.split()
                    if kind == "cov":
                        for state, n in zip("MU", fields[4:6]):
                            count[lib, fields[0], int(fields[1]), state] += int(n)
                    else:
                        count[lib, *fields[:3]] += int(fields[3])
    return cov, pat


def replay_check(citlali, root, directory):
    replay = export(citlali, root, directory, directory.with_suffix(".export"))
    assert read_bam(directory / "alignments.bam")[1] == read_bam(replay / "alignments.bam")[1]
    for kind in ("cov", "pat"):
        name = f"methylation.{kind}.gz"
        assert (directory / name).read_bytes() == (replay / name).read_bytes(), name


def main():
    citlali, bismark, dest = sys.argv[1:]
    version = process(bismark, "--version").stdout
    assert "v3.5.1 (a4ed403" in version, version
    root = Path(dest).resolve()
    root.mkdir(parents=True)
    rng = random.Random(145)
    ref = "".join(rng.choice("ACGT") for _ in range(1400))
    fasta = root / "ref.fa"
    fasta.write_text(f">chr1\n{ref}\n")
    process(citlali, "prepare", fasta, "-i", "meth", "-o", root / "ref", "-t", "1", "-m", "384MiB")
    native = {lib: run(citlali, root, ref, lib, [p for p in PANEL if p.library == lib], "all")
              for lib in LIBRARIES}
    bam = {lib: read_bam(native[lib] / "alignments.bam") for lib in LIBRARIES}
    for pair in PANEL:
        r1, r2 = bam[pair.library][1][pair.qname]
        assert [int(r[3]) for r in (r1, r2)] == [pair.start + 1, pair.start + INSERT - READ + 1]
        assert all(r[2] == "chr1" and r[5] == f"{READ}M" and "XG:Z:CT" in r[11:]
                   for r in (r1, r2))
        assert not int(r1[1]) & 0x10 and int(r2[1]) & 0x10

    coords = {lib: export(citlali, root, native[lib], root / f"coordinates-{lib}", "--dedup")
              for lib in LIBRARIES}
    coordinate = {name for lib in LIBRARIES
                  for name, rows in read_bam(coords[lib] / "alignments.bam")[1].items()
                  if not int(rows[0][1]) & 0x400}
    tagged = [p for p in PANEL if p.umi is not None]
    for pair in tagged:
        if pair.true_umi is not None:
            assert sum(a != b for a, b in zip(pair.umi, pair.true_umi, strict=True)) == 1
    missing = {p.qname for p in PANEL if p.umi is None}
    bismark_keep = set.union(*(bismark_dedup(bismark, root, f"bismark-{lib}", bam,
                                            [p for p in tagged if p.library == lib])
                               for lib in LIBRARIES))
    bismark_keep |= missing  # untouched, outside the barcode-aware command
    assert bismark_keep == retained_by_tag(bam, first=True)
    pooled = bismark_dedup(bismark, root, "bismark-pooled", bam, tagged)
    assert bismark_keep - missing - pooled == {"D.rep:AACCGGTT"} and pooled <= bismark_keep
    error = bismark_dedup(bismark, root, "bismark-missing", bam,
                         [p for p in PANEL if p.library == "lib-a"], expect_ok=False)
    print("Bismark missing-tag test:", error.splitlines()[-1])

    control = {p.qname for p in PANEL if p.name.endswith(".rep")}
    best = retained_by_tag(bam)
    q20 = retained_by_tag(bam, min_tag_q=20)
    assert (best - bismark_keep, bismark_keep - best) == ({"A.rep:AACCGGTT"}, {"A.copy:AACCGGTT"})
    assert q20 - best == {"F.copy-low:GGGAACAT", "G.rep:GGGAACAT"} and best <= q20
    print("policy\tretained\tmissing families\textra copies in families\tCpG missing/extra\tPAT missing/extra\tretained read names")
    output = {}
    for label, keep in (("control", control), ("no-dedup", set(p.qname for p in PANEL)),
                        ("coordinates", coordinate), ("exact", best), ("exact-q20", q20),
                        ("bismark", bismark_keep)):
        dirs = {}
        copy_counts = Counter()
        for lib in LIBRARIES:
            pairs = [p for p in PANEL if p.library == lib and p.qname in keep]
            copy_counts.update(p.family for p in pairs)
            dirs[lib] = native[lib] if label == "no-dedup" else run(citlali, root, ref, lib, pairs, label)
            observed = read_bam(dirs[lib] / "alignments.bam")[1]
            assert observed == {p.qname: bam[lib][1][p.qname] for p in pairs}, (label, lib)
            replay_check(citlali, root, dirs[lib])
        counts = output_counts(dirs)
        if label == "coordinates":
            assert counts == output_counts(coords)
        output[label] = counts
        expected = output["control"]
        lost = sorted(set(p.family for p in PANEL) - copy_counts.keys())
        extra = sorted(k for k, n in copy_counts.items() if n > 1)
        print(label, len(keep), lost, extra,
              *(f"{sum((t-v).values())}/{sum((v-t).values())}" for t, v in zip(expected, counts)),
              " ".join(sorted(keep)), sep="\t")

    template = ref[100:100 + INSERT]
    overlap_cpg = 101 + template.index("CG", INSERT - READ, READ)
    counts = [output[k][0] for k in ("control", "exact", "bismark")]
    overlap = [(c["lib-a", "chr1", overlap_cpg, "M"], c["lib-a", "chr1", overlap_cpg, "U"])
               for c in counts]
    assert overlap == [(2, 2), (3, 2), (2, 3)]
    print(f"Shared CpG chr1:{overlap_cpg} (control, exact, Bismark): {overlap}")


if __name__ == "__main__":
    main()
