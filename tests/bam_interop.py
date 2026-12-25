"""Validate the actual run/export BAMs with samtools and Picard (Linux CI)."""

from collections import Counter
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
    # The unmapped mate shares the mapped mate's coordinate, not its mapped status.
    ("partial", 0x49, "left", 55),
    ("partial", 0x85, "left", 55),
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


def validate(bam, fasta, picard, expected, regions, root):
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
            assert fields.get("YD") == ("Z", "f") and tags.get("XG") == "CT", (bam, line)
            assert tags.get("XR") == ("GA" if flag & 0x10 else "CT"), (bam, line)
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


def check(citlali, picard, root, kind, fasta, reads, expected, regions):
    run("samtools", "faidx", fasta, cwd=root)
    run(citlali, "prepare", fasta, "-o", "ref-" + kind, *MEMORY, cwd=root)
    source, replay = f"{kind}-run", f"{kind}-export"
    common = ("-r", "ref-" + kind, "-e", "bam", *MEMORY, "--platform", READ_GROUP["PL"])
    run(citlali, "run", kind, *reads, "-o", source, *common, "--rg", READ_GROUP["ID"],
        "--sample", READ_GROUP["SM"], "--library", READ_GROUP["LB"], cwd=root)
    run(citlali, "export", f"{source}/mapping.citlali-fragments", "-o", replay, *common, cwd=root)
    stored = validate(f"{source}/alignments.bam", fasta, picard, expected, regions, root)
    exported = validate(f"{replay}/alignments.bam", fasta, picard, expected, regions, root)
    assert exported == stored, f"{kind}: exported alignment records differ from run"


def main():
    citlali, picard = (Path(arg).resolve(strict=True) for arg in sys.argv[1:])
    paired = FIXTURES / "paired-workflows"
    with TemporaryDirectory(prefix="citlali-bam-interop-") as directory:
        root = Path(directory)
        (root / "paired.fa").write_bytes((paired / "reference.fa").read_bytes())
        for role in ["R1", "R2"]:
            original = (paired / f"wgbs_{role}.fastq").read_text()
            _, seq, _, qual = original.splitlines()[:4]
            if role == "R2":
                seq = "N" * len(seq)
            (root / f"paired_{role}.fq").write_text(f"{original}@partial\n{seq}\n+\n{qual}\n")
        check(citlali, picard, root, "meth", "paired.fa",
              ("-d", "directional", "-1", "paired_R1.fq", "-2", "paired_R2.fq"), PAIRED,
              [("left", 55, 55), ("left", 96, 96), ("left", 97, 97), ("left", 112, 112),
               ("left", 113, 113), ("right", 1, 250)])
        fasta = FIXTURES / "candidate-chimera.fa"
        (root / "single.fa").write_bytes(fasta.read_bytes())
        (root / "single.fq").write_text(single_end_reads(fasta))
        check(citlali, picard, root, "dna", "single.fa", ("-1", "single.fq"), SINGLE,
              [("c0", 80, 80), ("c0", 81, 81), ("c0", 230, 232),
               ("c1", 100, 109), ("c1", 110, 110)])


if __name__ == "__main__":
    main()
