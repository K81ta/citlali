"""Validate the actual run/export BAMs with samtools and Picard (Linux CI)."""

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

FIXTURES = Path(__file__).resolve().parent / "fixtures"
MEMORY = ("-t", "1", "-m", "512MiB")
READ_GROUP = {"ID": "fixture", "SM": "fixture-sample", "LB": "fixture-library",
              "PL": "ILLUMINA"}

# SAM flags, reference names and 1-based starts of the known fixture placements.
# The higher-quality WGBS fragment is retained; both reads of its copy are marked.
PAIRED = [
    ("wgbs_fragment", 99, "left", 55),
    ("wgbs_fragment", 147, "left", 71),
    ("wgbs_copy", 99 | 0x400, "left", 55),
    ("wgbs_copy", 147 | 0x400, "left", 71),
    # The placed mate has the same 5' end as the complete pairs, so both reads are
    # marked. The unmapped mate shares its coordinate, not its mapped status.
    ("partial", 0x49 | 0x400, "left", 55),
    ("partial", 0x85 | 0x400, "left", 55),
]
SINGLE = [
    ("unique", 0, "c0", 11),
    ("split", 0, "c0", 173),
    ("split", 0x800, "c1", 50),
    ("unmapped", 0x4, "*", 0),
]


def run(*args, cwd, capture=False):
    return subprocess.run(args, cwd=cwd, check=True, text=True,
                          stdout=subprocess.PIPE if capture else None).stdout


def single_end_reads(fasta):
    # Use the existing chimera reference; a read spans two distinct contigs.
    contigs = {}
    for entry in fasta.read_text().split(">")[1:]:
        name, *lines = entry.splitlines()
        contigs[name] = "".join(lines)
    c0, c1 = contigs["c0"], contigs["c1"]
    reads = [("unique", c0[10:80]), ("split", c0[172:232] + c1[49:109]),
             ("unmapped", "N" * 40)]
    return "".join(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n" for name, seq in reads)


def validate(bam, fasta, picard, expected, regions, root, g2a_fragments):
    # Sequential decode: every record, no filters and no index query.
    lines = run("samtools", "view", "--no-PG", "-h", bam, cwd=root, capture=True).splitlines()
    groups = [
        dict(item.split(":", 1) for item in line.split("\t")[1:])
        for line in lines if line.startswith("@RG\t")
    ]
    assert groups == [READ_GROUP], (bam, groups)
    records = [line for line in lines if not line.startswith("@")]
    paired = bool(expected[0][1] & 0x1)
    counts = Counter()
    spans = []
    split = []
    for line in records:
        name, flag, chrom, pos, mapq, cigar, rnext, pnext, tlen, _, _, *tags = line.split("\t")
        flag, pos = int(flag), int(pos)
        counts[(name, flag, chrom, pos)] += 1
        fields = {tag: (kind, value) for tag, kind, value in (field.split(":", 2) for field in tags)}
        tags = {tag: value for tag, (_, value) in fields.items()}
        assert "ZC" not in tags and "ZY" not in tags, (bam, line)
        assert tags.get("RG") == READ_GROUP["ID"], (bam, line)
        assert tags.get("ZT") == "0", (bam, line)
        assert tags.get("ZD") in {"singleton", "resolved_group", "unresolved"}, (bam, line)
        if not paired:
            assert (rnext, pnext, tlen) == ("*", "0", "0") and "MC" not in tags, (bam, line)
        else:
            assert rnext == "=", (bam, line)
            assert tags.get("MC") == (None if flag & 0x8 else "42M"), (bam, line)
        if paired and not (flag & 0x4):
            g2a = name in g2a_fragments
            assert fields.get("YD") == ("Z", "r" if g2a else "f"), (bam, line)
            assert tags.get("XG") == ("GA" if g2a else "CT"), (bam, line)
            assert tags.get("XR") == ("GA" if g2a != bool(flag & 0x10) else "CT"), (bam, line)
        else:
            assert not {"XG", "XR", "YD"} & tags.keys(), (bam, line)
        if name == "split":
            split.append((f"{chrom},{pos},+,{cigar},{mapq},{tags['NM']};", tags.get("SA")))
            assert tags.get("ZK") == ("component=0" if chrom == "c0" else "component=1"), (bam, line)
        else:
            assert "ZK" not in tags, (bam, line)
        if not (flag & 0x4):
            assert "NM" in tags and "MD" in tags, (bam, line)
        if chrom != "*":
            # Placed unmapped mates occupy one reference base for indexed lookup.
            length = sum(int(n) for n in re.findall(r"(\d+)[MDN=X]", cigar))
            spans.append((chrom, pos, pos + max(length, 1) - 1, line))
    assert counts == Counter(expected), (bam, counts)
    if not paired:
        assert len(split) == 2 and split[0] == split[1][::-1], (bam, split)

    # Query the index produced by CITLALI, not a rebuilt index. Include empty
    # windows and windows starting at the last aligned base and just after it.
    for chrom, lo, hi in regions:
        region = f"{chrom}:{lo}-{hi}"
        sequential = [line for ref, start, end, line in spans
                      if ref == chrom and start <= hi and end >= lo]
        indexed = run("samtools", "view", bam, region, cwd=root, capture=True).splitlines()
        assert indexed == sequential, (bam, region, indexed, sequential)
    run("java", "-jar", picard, "ValidateSamFile", "--INPUT", bam,
        "--REFERENCE_SEQUENCE", fasta, "--MODE", "SUMMARY", cwd=root)
    print(f"{bam}: validated {len(records)} records and {len(regions)} indexed queries", flush=True)
    return records


def prepare(citlali, root, kind, source):
    fasta = root / f"{kind}.fa"
    fasta.write_bytes(source.read_bytes())
    reference = root / f"ref-{kind}"
    run("samtools", "faidx", fasta, cwd=root)
    run(citlali, "prepare", fasta, "-o", reference, *MEMORY, cwd=root)
    return fasta, reference


def check(citlali, picard, root, kind, prepared, reads, expected, regions, g2a_fragments=()):
    fasta, reference = prepared
    source, replay = root / "run", root / "export"
    common = ("-r", reference, "-e", "bam", *MEMORY)
    run(citlali, "run", kind, *reads, "-o", source, *common, "--rg", READ_GROUP["ID"],
        "--sample", READ_GROUP["SM"], "--library", READ_GROUP["LB"], "--platform", READ_GROUP["PL"], cwd=root)
    run(citlali, "export", f"{source}/mapping.citlali-fragments", "-o", replay, *common, cwd=root)
    stored = validate(f"{source}/alignments.bam", fasta, picard, expected, regions, root, g2a_fragments)
    exported = validate(f"{replay}/alignments.bam", fasta, picard, expected, regions, root, g2a_fragments)
    assert exported == stored, f"{root.name}: exported alignment records differ from run"


def read_pair_fixture(root, pairs):
    for mate in (0, 1):
        (root / f"R{mate + 1}.fq").write_text("".join(
            f"@{name}\n{reads[mate]}\n+\n{'I' * len(reads[mate])}\n"
            for name, reads in pairs
        ))


def paired_cases(root, paired, prepared):
    target = root / "meth-directional"
    target.mkdir()
    for role in ["R1", "R2"]:
        original = (paired / f"wgbs_{role}.fastq").read_text()
        _, seq, _, qual = original.splitlines()[:4]
        if role == "R2":
            seq = "N" * len(seq)
        (target / f"{role}.fq").write_text(f"{original}@partial\n{seq}\n+\n{qual}\n")
    mates = ("-1", "R1.fq", "-2", "R2.fq")
    yield (target, "meth", prepared, ("-d", "directional", *mates), PAIRED,
           [("left", 55, 55), ("left", 96, 96), ("left", 97, 97), ("left", 112, 112),
            ("left", 113, 113), ("right", 1, 250)])

    directional = tuple(
        (paired / f"wgbs_R{mate}.fastq").read_text().splitlines()[1]
        for mate in (1, 2)
    )
    # Swapping the original-top fixture's mates gives R1 from the
    # complementary-top strand without changing the genomic source.
    target = root / "meth-pbat"
    target.mkdir()
    read_pair_fixture(target, [("ctot", directional[::-1])])
    yield (target, "meth", prepared, ("-d", "pbat", *mates),
           [("ctot", 83, "left", 71), ("ctot", 163, "left", 55)],
           [("left", 55, 55), ("left", 112, 112), ("right", 1, 250)])

    # Mix original-top and complementary-bottom sources in one
    # non-directional library. The latter uses the G-to-A search space.
    fasta = (paired / "reference.fa").read_text()
    right = "".join(fasta.split(">right\n")[1].splitlines()).replace("G", "A")
    converted = (right[54:96], right[70:112].translate(str.maketrans("ACGT", "TGCA"))[::-1])
    target = root / "meth-non-directional"
    target.mkdir()
    read_pair_fixture(target, [("ot", directional), ("ctob", converted)])
    yield (target, "meth", prepared, ("-d", "non-directional", *mates),
           [("ot", 99, "left", 55), ("ot", 147, "left", 71),
            ("ctob", 99, "right", 55), ("ctob", 147, "right", 71)],
           [("left", 55, 55), ("right", 55, 55), ("right", 112, 112), ("right", 113, 113)],
           {"ctob"})


def main():
    citlali, picard = (Path(arg).resolve(strict=True) for arg in sys.argv[1:])
    paired = FIXTURES / "paired-workflows"
    with TemporaryDirectory(prefix="citlali-bam-interop-") as directory:
        root = Path(directory)
        meth = prepare(citlali, root, "meth", paired / "reference.fa")
        cases = list(paired_cases(root, paired, meth))
        fasta = FIXTURES / "candidate-chimera.fa"
        dna = prepare(citlali, root, "dna", fasta)
        target = root / "dna-single"
        target.mkdir()
        (target / "single.fq").write_text(single_end_reads(fasta))
        cases.append((target, "dna", dna, ("-1", "single.fq"), SINGLE,
                      [("c0", 80, 80), ("c0", 81, 81), ("c0", 230, 232),
                       ("c1", 100, 109), ("c1", 110, 110)]))

        with ThreadPoolExecutor(max_workers=4) as pool:
            futures = [pool.submit(check, citlali, picard, *case) for case in cases]
            for future in futures:
                future.result()


if __name__ == "__main__":
    main()
