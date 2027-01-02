"""Compare native strand-specific counts and original read cycles with simulated truth."""

import gzip
import subprocess
from collections import Counter

from simulate import open_text, revcomp


def load_truth(panel):
    """Expected coordinates for every read base, and M/U molecule counts per cytosine."""
    expected, calls = {}, Counter()
    with gzip.open(panel / 'truth.tsv.gz', 'rt') as rows:
        next(rows)
        for row in rows:
            name, original, clip, segments, cpgs = row.rstrip('\n').split('\t')
            template = []
            for segment in segments.split(','):
                contig, interval, strand = segment.rsplit(':', 2)
                start, end = map(int, interval.split('-'))
                positions = range(start, end) if strand == '+' else range(end - 1, start - 1, -1)
                template += [(contig, position, strand) for position in positions]
            other = [(c, p, '-' if s == '+' else '+') for c, p, s in reversed(template)]
            expected[name] = int(clip), (template, other)
            if name == original and cpgs != '.':
                for cpg in cpgs.split(','):
                    contig, position, state = cpg.rsplit(':', 2)
                    calls[contig, int(position), state] += 1
    return expected, calls


def load_reads(panel, mates):
    reads = {}
    for mate in range(1, mates + 1):
        with gzip.open(panel / f'R{mate}.fastq.gz', 'rt') as lines:
            for name in lines:
                reads.setdefault(name[1:].strip(), []).append(next(lines).strip())
                next(lines), next(lines)
    return reads


def aligned_bases(bams, reads, *, abismal=False, swapped=False):
    """Yield (name, mate, read offset, (contig, position, strand), MAPQ), primary alignments first."""
    for selection in ('-F 0x904', '-f 0x800 -F 0x4'):
        for bam in bams:
            view = subprocess.Popen(['samtools', 'view', *selection.split(), str(bam)], stdout=subprocess.PIPE, text=True)
            for line in view.stdout:
                name, flag, contig, position, mapq, cigar, _, _, _, sequence = line.split('\t')[:10]
                name = name.removesuffix('/1').removesuffix('/2')
                position, mapq = int(position) - 1, int(mapq)
                # Abismal writes the original FASTQ sequence even on reverse alignments.
                # Bismark may invert flags for converted reads. Resolve the sequenced
                # mate by sequence, using flags to break ties on overlapping inserts.
                reverse = bool(int(flag) & 16)
                preferred = int(bool(int(flag) & 128) ^ swapped)
                mates = sorted(range(len(reads[name])), key=lambda i: i != preferred)
                candidates = (False,) if abismal else (reverse, not reverse)
                mate, rc, first = next(
                    (mate, rc, reads[name][mate].index(shown))
                    for mate in mates for rc in candidates
                    for shown in (revcomp(sequence) if rc else sequence,)
                    if shown in reads[name][mate])
                if not abismal:
                    reverse = rc
                offset, digits = 0, ''
                for char in cigar:
                    if char.isdigit():
                        digits += char
                        continue
                    length, digits = int(digits), ''
                    if char in 'M=X':
                        for i in range(length):
                            at = offset + i
                            at = first + (len(sequence) - 1 - at if reverse else at)
                            yield name, mate, at, (contig, position + i, '-' if reverse else '+'), mapq
                    offset += length if char in 'MIS=X' else 0
                    position += length if char in 'MDN=X' else 0
            view.stdout.close()
            if view.wait():
                raise RuntimeError(f'samtools view failed on {bam}')


def observations(path, fmt):
    """Yield zero-based cytosine positions and M/U counts, keeping the strands separate."""
    with open_text(path) as rows:
        for line in rows:
            f = line.split()
            if fmt == 'bedgraph' and line.startswith('track '):
                continue
            if fmt in ('coverage', 'bedgraph'):
                yield f[0], int(f[1]) - (fmt == 'coverage'), int(f[4]), int(f[5])
            elif fmt == 'dnmtools':
                if f[3].startswith('CpG'):
                    depth = int(f[5])
                    m = round(float(f[4]) * depth)
                    yield f[0], int(f[1]), m, depth - m
            elif fmt in ('cgmap', 'methratio'):
                if fmt == 'methratio' and f[1] == 'pos':
                    continue
                if f[3] == 'CG':
                    yield f[0], int(f[2 if fmt == 'cgmap' else 1]) - 1, int(f[6]), int(f[7]) - int(f[6])
            elif fmt == 'mextr':
                if f[0] == 'Contig':
                    continue
                # Strand-specific mextr emits two rows per inferred CpG, even
                # for a non-CG reference genotype. Anchor both to the C row.
                other = next(rows).split()
                if (f[3], other[3]) == ('C', 'G'):
                    yield f[0], int(f[1]), int(f[7]), int(f[8])
                    yield f[0], int(f[1]) + 1, int(other[7]), int(other[8])
            else:
                raise ValueError(fmt)


def load_calls(path, fmt='bedgraph'):
    calls = Counter()
    for contig, start, m, u in observations(path, fmt):
        if m:
            calls[contig, start, 'M'] += m
        if u:
            calls[contig, start, 'U'] += u
    return calls


def score(panel, bams, calls, fmt, mates, *, swapped=False, rrbs=False):
    expected, truth = load_truth(panel)
    reads = load_reads(panel, mates)
    # MspI fill-in occupies the last two template bases, the first two on R2.
    def bounds(name, mate):
        clip, templates = expected[name]
        length = len(templates[mate])
        if rrbs:
            return (0, length - 2) if mate == 0 else (2, length)
        return clip, length

    total = 0
    for name, sequences in reads.items():
        for mate, sequence in enumerate(sequences):
            start, end = bounds(name, mate)
            total += max(0, min(len(sequence), end) - start)
    seen, correct, ambiguous = set(), 0, 0
    placements = aligned_bases(bams, reads, abismal=fmt == 'dnmtools', swapped=swapped)
    for name, mate, at, placed, mapq in placements:
        _, templates = expected[name]
        start, end = bounds(name, mate)
        if at < start or end <= at < len(templates[mate]) or (name, mate, at) in seen:
            continue
        seen.add((name, mate, at))
        if at < len(templates[mate]) and templates[mate][at] == placed:
            correct += 1
        elif mapq == 0:
            ambiguous += 1
    result = dict(bases=total, bases_correct=correct, bases_wrong=len(seen) - correct - ambiguous,
                  bases_wrong_mapq0=ambiguous)
    if calls is not None:
        observed = load_calls(calls, fmt)
        matched = (truth & observed).total()
        result.update(cpgs=truth.total(), cpgs_correct=matched, cpgs_wrong=observed.total() - matched)
    return result
