#!/usr/bin/env python3
"""Evaluate mappers on real libraries: sites, recovery, gains, true 3' ends, DNA placement and poly-G tails.

Every report is JSON. None of them treats agreement between tools as the truth for a read.
"""

import argparse
import gzip
import json
import math
import re
import subprocess
import sys
from array import array
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict, namedtuple
from itertools import accumulate, zip_longest

import endpoints

CIGAR = re.compile(r'(\d+)([MIDNSHP=X])')
MATE_SUFFIX = re.compile(r'(?:[ _][12]:[YN]:.*|[ _]?/[12]|_[12]/[12])$')

Alignment = namedtuple('Alignment', 'name mate flag contig position mapq cigar tags')


def open_text(path):
    return gzip.open(path, 'rt') if str(path).endswith('.gz') else open(path)


def ratio(numerator, denominator):
    return numerator / denominator if denominator else None


# Reads


def read_name(name):
    """The name shared by both mates. Bismark joins the FASTQ comment to it, such as x_1:N:0:ACGT or x_1/1."""
    return MATE_SUFFIX.sub('', name)


def sam_lines(path):
    if not str(path).endswith('.bam'):
        with open_text(path) as lines:
            yield from lines
        return
    with subprocess.Popen(['samtools', 'view', path], stdout=subprocess.PIPE, text=True) as process:
        yield from process.stdout
    if process.returncode:
        raise RuntimeError(f'samtools view failed on {path}')


COMPLEMENT = str.maketrans('ACGT', 'TGCA')


def sequenced_mate(name, flag, sequence, pairs):
    """Mate of a record of a non-directional Bismark pair, from its bases.

    Bismark flags R1 of a CTOT or CTOB pair as the second mate, and R1 of an OT or OB pair as the first. SEQ is on the
    forward reference strand, so it gives back the read, which is then looked up in the FASTQ that Bismark read.
    """
    if not flag & 1:
        raise ValueError(f'{name}: nondir= is for paired files; give single-end files as 1= or 2=')
    flagged = 2 if flag & 0x80 else 1
    if flag & 4:
        return flagged
    if name not in pairs:
        raise unmatched_names([(name, flagged)], 'the FASTQ given for nondir=')
    read = sequence.translate(COMPLEMENT)[::-1] if flag & 16 else sequence
    mates = [mate for mate, bases in enumerate(pairs[name], 1) if bases == read]
    if not mates:
        raise ValueError(f'{name}: SEQ is neither R1 nor R2 of the FASTQ given for nondir=. '
                         'Give the exact FASTQ that Bismark read, after trimming')
    # Both match only if R1 and R2 are the same sequence. Then the bases cannot tell, for either record of the pair.
    return mates[0] if len(mates) == 1 else flagged


def alignments(source, pairs=None):
    """Primary records, mapped or not, and mapped supplementary records.

    `1=path` and `2=path` give the mate of a single-end file. `swap=path` exchanges the mates of a paired file:
    Bismark flags R1 of a PBAT pair as the second mate, and BISCUIT reads PBAT mates in reverse order.
    `nondir=path` is a Bismark --non_directional paired file, which mixes both. It needs `pairs`, name -> (R1, R2).
    """
    marked = source.startswith(('1=', '2=', 'swap=', 'nondir='))
    prefix, _, path = source.partition('=') if marked else ('', '', source)
    first, second = {'1': (1, 1), '2': (2, 2), 'swap': (2, 1)}.get(prefix, (1, 2))
    if prefix == 'nondir' and pairs is None:
        raise ValueError(f'{source}: nondir= needs the paired FASTQ that Bismark read')
    for line in sam_lines(path):
        if line.startswith('@'):
            continue
        f = line.rstrip('\n').split('\t')
        flag = int(f[1])
        if flag & 0x100 or flag & 0x804 == 0x804:
            continue
        tags = {tag[:2]: tag[5:] for tag in f[11:]}
        name, mate = read_name(f[0]), second if flag & 0x80 else first
        if prefix == 'nondir':
            mate = sequenced_mate(name, flag, f[9].upper(), pairs)
        yield Alignment(name, mate, flag, f[2], int(f[3]) - 1, int(f[4]),
                        [(int(n), op) for n, op in CIGAR.findall(f[5])], tags)


def primary_alignments(source):
    return (record for record in alignments(source) if not record.flag & 0x800)


def read_length(record):
    """Bases of the original read, hard-clipped ones included."""
    return sum(n for n, op in record.cigar if op in 'MIS=XH')


def record_reverse(record):
    """Whether the read aligns to the reverse strand, so that CIGAR and SEQ run from its 3' end.

    Flag 0x10 says so, except in single-end Bismark records of a G>A converted read (XR:Z:GA, from --pbat or
    --non_directional): there it gives the original strand, the opposite. A C>T read on the C>T genome and a G>A read
    on the G>A genome are forward, the other two reverse. Tools that set the flag as SAM defines it agree with this,
    CITLALI included, so their records keep their strand.
    """
    read, genome = record.tags.get('XR'), record.tags.get('XG')
    if not record.flag & 1 and read == 'GA' and genome in ('CT', 'GA'):
        return read != genome
    return bool(record.flag & 16)


def cigar_positions(contig, reverse, position, cigar, length):
    """{offset from the 5' end of the original read of `length` bases: (contig, reverse, reference position)}"""
    query, reference, places = 0, position, {}
    for n, op in cigar:
        if op in 'M=X':
            for i in range(n):
                offset = query + i
                places[length - 1 - offset if reverse else offset] = contig, reverse, reference + i
        query += n if op in 'MIS=XH' else 0
        reference += n if op in 'MDN=X' else 0
    return places


def template_positions(record):
    return cigar_positions(record.contig, record_reverse(record), record.position, record.cigar, read_length(record))


def query_masks(record):
    """(aligned, inserted) as bit masks over offsets from the 5' end of the original read."""
    length, query, masks = read_length(record), 0, {'aligned': 0, 'inserted': 0}
    reverse = record_reverse(record)
    for n, op in record.cigar:
        if op in 'M=XI':
            start = length - query - n if reverse else query
            masks['inserted' if op == 'I' else 'aligned'] |= ((1 << n) - 1) << start
        query += n if op in 'MIS=XH' else 0
    return masks['aligned'], masks['inserted']


def read_masks(primary, supplementaries=()):
    """(aligned, inserted) masks of one read over all of its records. A base aligned by several records counts once. A
    base that no record aligns is inserted if a record places it in an insertion, and clipped otherwise."""
    length = read_length(primary)
    aligned = inserted = 0
    for record in (primary, *supplementaries):
        if read_length(record) != length:
            raise ValueError(f'{record.name}: CIGARs of one read describe different read lengths')
        a, i = query_masks(record)
        aligned |= a
        inserted |= i
    return aligned, inserted & ~aligned


def base_split(read, start, end):
    """Aligned, inserted and clipped bases among the offsets start to end of the original read."""
    window = (1 << end) - (1 << start)
    aligned, inserted = (read.aligned & window).bit_count(), (read.inserted & window).bit_count()
    return {'aligned': aligned, 'inserted': inserted, 'clipped': end - start - aligned - inserted}


def alignment_class(record, supplementaries=(), min_clip=1):
    """Split when SA or a supplementary record gives another piece; soft-clipped when bases are only left out."""
    if record.flag & 4:
        return UNMAPPED
    if 'SA' in record.tags or supplementaries:
        return 'split'
    clipped = sum(n for n, op in record.cigar if op in 'SH')
    return 'soft_clipped' if clipped >= min_clip else 'full_length'


def evidence_class(record):
    """Reading of ZT and MAPQ. A limited search without a known competitor cannot exceed MAPQ 20, nor can an
    unresolved competitor exceed 19. The BAM has no flag for a limited search, so that class is a proxy: it also
    holds low score margins, and a limited search with a wide margin counts as clear."""
    if record.tags.get('ZT') == '1' or record.mapq == 0:
        return 'ambiguous'
    return 'clear' if record.mapq > 20 else 'search_limited_proxy'


def load_reads(sources, summarize, mapper_fastq=()):
    """(name, mate) -> summarize(primary, supplementaries), or None for a read with only unmapped records.

    The first file with a mapped primary is adopted for a read, with the supplementary records of that file only.
    `mapper_fastq` is the FASTQ that the mapper read. Only nondir= files need it, and only then is it loaded.
    """
    reads, pairs = {}, None
    if mapper_fastq and any(source.startswith('nondir=') for source in sources):
        pairs = {name: (r1, r2) for name, r1, r2 in fastq_pairs(mapper_fastq)}
    for source in sources:
        primaries, supplementaries = {}, defaultdict(list)
        for record in alignments(source, pairs):
            key = record.name, record.mate
            if reads.get(key) is not None:
                continue
            if record.flag & 0x800:
                supplementaries[key].append(record)
            elif key not in primaries or primaries[key].flag & 4:
                primaries[key] = record
        for key, record in primaries.items():
            reads[key] = None if record.flag & 4 else summarize(record, supplementaries.get(key, ()))
    return reads


UNMAPPED = 'unmapped_by_mapper'
MISSING = 'missing_from_output'
REMOVED = 'removed_by_preprocessing'
NOT_PLACED = {UNMAPPED, MISSING, REMOVED}


def fastq_files(sources):
    """[(mate, path)]. Files are R1 then R2, or any number of `1=path` and `2=path`."""
    if not all(source.startswith(('1=', '2=')) for source in sources):
        if len(sources) > 2 or any(source.startswith(('1=', '2=')) for source in sources):
            raise ValueError('give R1 and R2, or mark every FASTQ with 1= or 2=')
        return list(enumerate(sources, 1))
    return [(int(source[0]), source[2:]) for source in sources]


def fastq_cohort(sources):
    """(name, mate) of every read."""
    cohort = set()
    for mate, path in fastq_files(sources):
        for name, *_ in fastq(path):
            if (name, mate) in cohort:
                raise ValueError(f'{name} (R{mate}) occurs twice in the FASTQ input')
            cohort.add((name, mate))
    return cohort


def unmatched_names(keys, where):
    """The error for output reads that no FASTQ read explains. Counting them would report placements as lost."""
    message = f'{len(keys)} output reads are not in {where}, such as ' + ', '.join(map(str, sorted(keys)[:5]))
    if any('_' in name for name, _ in keys):
        message += '. Bismark joins the FASTQ comment to the name with "_": run it with --icpc'
    return ValueError(message)


def mapper_fastqs(input_fastq=(), trimmed_fastq=(), baseline_trimmed_fastq=()):
    """(FASTQ that the tested mapper read, FASTQ that the baseline read)"""
    test = trimmed_fastq or input_fastq
    return test, baseline_trimmed_fastq or test


class Cohort:
    """The reads that a report counts, and why each unplaced one is unplaced."""

    def __init__(self, *outputs, input_fastq=(), trimmed_fastq=(), baseline_trimmed_fastq=()):
        self.fixed = bool(input_fastq)
        if not self.fixed and (trimmed_fastq or baseline_trimmed_fastq):
            raise ValueError('a trimmed FASTQ needs the input FASTQ')
        seen = set().union(*outputs)
        self.reads = fastq_cohort(input_fastq) if self.fixed else seen
        if outside := seen - self.reads:
            raise unmatched_names(outside, 'the input FASTQ')
        self.trimmed = fastq_cohort(trimmed_fastq) if trimmed_fastq else None
        self.baseline_trimmed = fastq_cohort(baseline_trimmed_fastq) if baseline_trimmed_fastq else self.trimmed
        for trimmed in (self.trimmed, self.baseline_trimmed):
            if trimmed is not None and not trimmed <= self.reads:
                raise ValueError('the trimmed FASTQ has reads that the input FASTQ lacks')

    def status(self, key, output, name, trimmed):
        """`name` turns the summary of a mapped read into its class. Output records win over the trimmed FASTQ."""
        if key in output:
            return UNMAPPED if output[key] is None else name(output[key])
        return REMOVED if trimmed is not None and key not in trimmed else MISSING

    def report(self, counts):
        result = {
            'denominator_source': 'input_fastq_cohort' if self.fixed else 'sam_union_only',
            'denominator_reads': len(self.reads),
        }
        if self.fixed:
            result['output_reads_outside_input'] = 0  # Cohort refuses anything else
            if self.trimmed is None:
                result['caveat'] = f'No trimmed FASTQ: {MISSING} also holds reads removed by preprocessing.'
        else:
            result['caveat'] = ('Reads absent from every SAM or BAM are not counted, so losses in preprocessing '
                                'or output are hidden and fractions have no fixed denominator.')
        return result | {'reads': dict(counts)}


def gains_and_losses(moves):
    """Changes of placement in a Counter of (baseline status, test status)."""
    changes = {key: Counter() for key in ('gained', 'gained_from', 'lost', 'lost_to')}
    for (before, after), n in sorted(moves.items()):
        if before in NOT_PLACED and after not in NOT_PLACED:
            changes['gained'][after] += n
            changes['gained_from'][before] += n
        elif before not in NOT_PLACED and after in NOT_PLACED:
            changes['lost'][before] += n
            changes['lost_to'][after] += n
    return {key: dict(value) for key, value in changes.items()}


RecoveredRead = namedtuple('RecoveredRead', 'kind incomplete length aligned inserted')


def recovered_reads(sources, min_clip=1, mapper_fastq=()):
    def summarize(primary, supplementaries):
        listed = primary.tags.get('SA', '').count(';')
        return RecoveredRead(alignment_class(primary, supplementaries, min_clip), listed > len(supplementaries),
                             read_length(primary), *read_masks(primary, supplementaries))

    return load_reads(sources, summarize, mapper_fastq)


def read_kind(read):
    return read.kind


def recovery_counts(cohort, keys, reads, before, compare):
    """(classes of the reads in `keys`, the rest of the recovery report)"""
    counts, moves, incomplete = Counter(), Counter(), 0
    bases = defaultdict(lambda: Counter(aligned=0, inserted=0, clipped=0))
    for key in keys:
        after = cohort.status(key, reads, read_kind, cohort.trimmed)
        counts[after] += 1
        if compare:
            moves[cohort.status(key, before, read_kind, cohort.baseline_trimmed), after] += 1
        read = reads.get(key)
        if read is not None:
            incomplete += read.incomplete
            bases[after].update(base_split(read, 0, read.length))
    report = {
        'bases': {name: dict(value) for name, value in bases.items()},
        'split_reads_with_missing_supplementary': incomplete,
    }
    if incomplete:
        report['split_caveat'] = 'SA lists pieces without a record in the file. Their bases count as clipped.'
    if compare:
        report |= gains_and_losses(moves)
        report['both_mapped'] = {f'{a}->{b}': n for (a, b), n in sorted(moves.items())
                                 if a not in NOT_PLACED and b not in NOT_PLACED}
    return counts, report


def recovery_report(test, baseline=(), min_clip=1, **fastqs):
    """Reads recovered by soft clipping, by a split, or by a full-length alignment, each counted separately."""
    test_fastq, baseline_fastq = mapper_fastqs(**fastqs)
    reads = recovered_reads(test, min_clip, test_fastq)
    before = recovered_reads(baseline, min_clip, baseline_fastq)
    cohort = Cohort(reads, before, **fastqs)
    counts, report = recovery_counts(cohort, cohort.reads, reads, before, bool(baseline))
    return cohort.report(counts) | report


def gains_report(citlali, baseline, **fastqs):
    """Reads CITLALI places and the baseline does not, by the strength of CITLALI's own evidence."""
    test_fastq, baseline_fastq = mapper_fastqs(**fastqs)
    reads = load_reads(citlali, lambda primary, extra: (evidence_class(primary), alignment_class(primary, extra)),
                       test_fastq)
    before = load_reads(baseline, lambda primary, extra: 'mapped', baseline_fastq)
    cohort = Cohort(reads, before, **fastqs)
    counts, moves, by_alignment = Counter(), Counter(), Counter()
    for key in cohort.reads:
        after = cohort.status(key, reads, lambda value: value[0], cohort.trimmed)
        earlier = cohort.status(key, before, str, cohort.baseline_trimmed)
        counts[after] += 1
        moves[earlier, after] += 1
        if after not in NOT_PLACED and earlier in NOT_PLACED:
            by_alignment['/'.join(reads[key])] += 1
    changes = gains_and_losses(moves)
    return cohort.report(counts) | {
        'gained': {name: changes['gained'].get(name, 0) for name in ('clear', 'ambiguous', 'search_limited_proxy')},
        'gained_from': changes['gained_from'],
        'gained_by_alignment': dict(sorted(by_alignment.items())),
        'lost': sum(changes['lost'].values()),
        'lost_to': changes['lost_to'],
    }


# True 3' ends


def fastq_pairs(sources):
    """(name, R1, R2) of every pair. Several files of one mate follow each other in the given order."""
    files = fastq_files(sources)
    first, second = ([path for mate, path in files if mate == m] for m in (1, 2))
    if not first or len(first) != len(second):
        raise ValueError('this report needs an R2 file for every R1 file')
    for r1, r2 in zip(first, second):
        for a, b in zip_longest(fastq(r1), fastq(r2)):
            if a is None or b is None or a[0] != b[0]:
                raise ValueError(f'{r1} and {r2} do not hold the same reads in the same order')
            yield a[0], a[1], b[1]


def fragment_end_counts(pairs, reads):
    """Bases before and beyond the fragment end. Offsets hold only for records with the untrimmed read length."""
    count = Counter()
    bases = {side: Counter(aligned=0, inserted=0, clipped=0) for side in ('insert_bases', 'beyond_end_bases')}
    for name, (end, sizes) in pairs.items():
        for mate, size in enumerate(sizes, 1):
            read = reads.get((name, mate))
            if read is None or end.length is None or end.length > size:
                continue
            if read.length != size:
                count['trimmed'] += 1
                continue
            count['assessed'] += 1
            count['aligned'] += read.aligned >> (end.length - 1) & 1
            bases['insert_bases'].update(base_split(read, 0, end.length))
            bases['beyond_end_bases'].update(base_split(read, end.length, size))
    return {'assessed_reads': count['assessed'], 'not_assessed_trimmed_reads': count['trimmed'],
            'last_insert_base_aligned': count['aligned'], **{side: dict(value) for side, value in bases.items()}}


def endpoints_report(test, baseline=(), min_clip=1, adapters=(None, None), min_overlap=20, min_adapter=12,
                     max_mismatch=0.1, *, input_fastq, **fastqs):
    """Recovery, separately for pairs whose sequences show the true 3' end of the fragment and for the others."""
    adapters = tuple(adapter and adapter.upper() for adapter in adapters)
    for adapter in filter(None, adapters):
        if len(adapter) < min_adapter or set(adapter) - set('ACGT'):
            raise ValueError(f'{adapter}: an adapter needs at least {min_adapter} bases, all A, C, G or T')
    test_fastq, baseline_fastq = mapper_fastqs(input_fastq, **fastqs)
    reads = recovered_reads(test, min_clip, test_fastq)
    before = recovered_reads(baseline, min_clip, baseline_fastq)
    cohort = Cohort(reads, before, input_fastq=input_fastq, **fastqs)
    pairs = {kind: {} for kind in endpoints.CLASSES}
    for name, r1, r2 in fastq_pairs(input_fastq):
        end = endpoints.classify(r1, r2, adapters, min_overlap, min_adapter, max_mismatch)
        pairs[end.kind][name] = end, (len(r1), len(r2))

    def summary(keys):
        counts, report = recovery_counts(cohort, keys, reads, before, bool(baseline))
        return {'reads': dict(counts)} | report

    strata = {}
    for kind, members in pairs.items():
        strata[kind] = {
            'pairs': len(members),
            'evidence': dict(sorted(Counter(end.evidence for end, _ in members.values()).items())),
            'denominator_reads': 2 * len(members),
        } | summary([(name, mate) for name in members for mate in (1, 2)])
    strata[endpoints.TRUE_3P]['fragment_end'] = {
        tool: fragment_end_counts(pairs[endpoints.TRUE_3P], output)
        for tool, output in (('test', reads), ('baseline', before)) if tool == 'test' or baseline}
    counts, everything = recovery_counts(cohort, cohort.reads, reads, before, bool(baseline))
    report = {
        'subset_rule': 'FASTQ sequences only: mate overlap and the given adapters. Not a truth for placement.',
        'settings': {'adapter1': adapters[0], 'adapter2': adapters[1], 'min_overlap': min_overlap,
                     'min_adapter': min_adapter, 'max_mismatch': max_mismatch},
    }
    if not any(adapters):
        report['subset_caveat'] = (f'No adapter given: fragments below {min_overlap} bases are not recognised and '
                                   'count as ambiguous (no_overlap_or_adapter), and an overlap is not checked '
                                   'against the adapter.')
    return report | {'all': cohort.report(counts) | everything, 'strata': strata}


# DNA placement


DNA_PANELS = ('standard_dna', 'short_fragment_dna', 'short_read_dna')
MAPQ_BINS = ((0, '0'), (9, '1-9'), (19, '10-19'), (29, '20-29'), (39, '30-39'), (49, '40-49'), (59, '50-59'),
             (254, '60-254'), (255, 'unavailable'))
QUANTILES = (1, 5, 25, 50, 75, 95, 99)

Piece = namedtuple('Piece', 'contig reverse start end clip_left clip_right cigar')
PlacedRead = namedtuple('PlacedRead', 'kind mapq proper length pieces')


def piece(record):
    """Aligned reference span of a record, the clipped bases on its left and right, and its CIGAR."""
    span = sum(n for n, op in record.cigar if op in 'MDN=X')
    aligned = [i for i, (_, op) in enumerate(record.cigar) if op not in 'SHP']
    left, right = (sum(n for n, op in part if op in 'SH')
                   for part in (record.cigar[:aligned[0]], record.cigar[aligned[-1] + 1:]))
    return Piece(record.contig, bool(record.flag & 16), record.position, record.position + span, left, right,
                 tuple(record.cigar))


def placed_read(primary, supplementaries):
    length = read_length(primary)
    if any(read_length(record) != length for record in supplementaries):
        raise ValueError(f'{primary.name}: CIGARs of one read describe different read lengths')
    return PlacedRead(alignment_class(primary, supplementaries), primary.mapq, bool(primary.flag & 2), length,
                      tuple(piece(record) for record in (primary, *supplementaries)))


def pair_class(first, second):
    """Class of a pair from the primary records of its mates. 0x2 follows the rule of the tool that set it."""
    if first and second:
        return 'properly_paired' if first.proper and second.proper else 'discordant'
    return 'single_mate_mapped' if first or second else 'neither_mapped'


def quantiles(sizes):
    """Nearest-rank quantiles of a Counter of integers."""
    total, ordered, result = sizes.total(), sorted(sizes), {}
    ranks = list(accumulate(sizes[size] for size in ordered))
    for percent in QUANTILES if total else ():
        result[f'p{percent}'] = ordered[bisect_left(ranks, -(-percent * total // 100))]
    return result


def placement_agreement(a, b, tolerance):
    """How two placements of one read relate. The first piece is the primary record."""
    def one_end_agrees(x, y):
        """Equal at either end once clipped bases are added back. The bases in between may still be placed apart or
        by one tool only, which base_agreement counts."""
        return (x.contig, x.reverse) == (y.contig, y.reverse) and (
            abs((x.start - x.clip_left) - (y.start - y.clip_left)) <= tolerance
            or abs((x.end + x.clip_right) - (y.end + y.clip_right)) <= tolerance)

    x, y = a.pieces[0], b.pieces[0]
    if (x.contig, x.reverse) == (y.contig, y.reverse) and max(abs(x.start - y.start), abs(x.end - y.end)) <= tolerance:
        return 'same_span'
    if one_end_agrees(x, y):
        return 'one_end_agrees'
    if any(one_end_agrees(p, q) for p in a.pieces for q in b.pieces):
        return 'only_another_piece_agrees'
    if x.contig == y.contig and x.reverse != y.reverse and x.start < y.end and y.start < x.end:
        return 'opposite_strand'
    return 'different_locus'


AGREEMENT = ('same_span', 'one_end_agrees', 'only_another_piece_agrees', 'opposite_strand', 'different_locus',
             'only_citlali', 'only_baseline', 'neither')
CONFLICT = 'conflict'
ALIGNED_BASES = ('same_coordinate', 'different_coordinate', 'only_citlali', 'only_baseline')
BASE_AGREEMENT = (*ALIGNED_BASES, 'neither_aligned')


def base_places(read):
    """{offset from the 5' end of the original read: place, or CONFLICT where pieces of the read disagree}"""
    places = {}
    for part in read.pieces:
        for offset, place in cigar_positions(part.contig, part.reverse, part.start, part.cigar, read.length).items():
            if places.setdefault(offset, place) != place:
                places[offset] = CONFLICT
    return places


def base_agreement(a, b):
    """Counter of BASE_AGREEMENT over every base of a read of equal length in both tools. There is no tolerance."""
    ours, theirs, counts = base_places(a), base_places(b), Counter()
    for offset in range(a.length):
        x, y = ours.get(offset), theirs.get(offset)
        if x is None or y is None:
            counts['only_citlali' if x else 'only_baseline' if y else 'neither_aligned'] += 1
        else:
            counts['same_coordinate' if x == y != CONFLICT else 'different_coordinate'] += 1
    return counts


def base_agreement_summary(counts):
    same = counts['same_coordinate']
    keys = 'assessed_both_mapped_reads', 'uncomparable_length_reads', *BASE_AGREEMENT
    return {key: counts[key] for key in keys} | {
        'same_coordinate_fraction_of_read_bases': ratio(same, sum(counts[key] for key in BASE_AGREEMENT)),
        'same_coordinate_fraction_of_union_aligned': ratio(same, sum(counts[key] for key in ALIGNED_BASES)),
    }


def dna_report(panel, citlali, baseline, baseline_name='baseline', tolerance=5, min_mapq=20, *, input_fastq, **fastqs):
    """Placements of two DNA mappers on one fixed set of pairs. Neither is the truth."""
    outputs = {'citlali': load_reads([citlali], placed_read), 'baseline': load_reads([baseline], placed_read)}
    cohort = Cohort(*outputs.values(), input_fastq=input_fastq, **fastqs)
    names = {name for name, _ in cohort.reads}
    if len(cohort.reads) != 2 * len(names):
        raise ValueError('the input FASTQ has reads without a mate')

    tools = {}
    for tool, reads in outputs.items():
        trimmed = cohort.trimmed if tool == 'citlali' else cohort.baseline_trimmed
        kinds = Counter(cohort.status(key, reads, read_kind, trimmed) for key in cohort.reads)
        pairs, sizes, mapqs = Counter(), Counter(), Counter()
        for name in names:
            first, second = mates = [reads.get((name, mate)) for mate in (1, 2)]
            kind = pair_class(first, second)
            pairs[kind] += 1
            for read in filter(None, mates):
                mapqs[next(label for top, label in MAPQ_BINS if read.mapq <= top)] += 1
            if kind == 'properly_paired' and first.pieces[0].contig == second.pieces[0].contig:
                a, b = first.pieces[0], second.pieces[0]
                sizes[max(a.end, b.end) - min(a.start, b.start)] += 1
        tools[tool] = {
            'reads': {kind: kinds[kind] for kind in ('full_length', 'soft_clipped', 'split', UNMAPPED, MISSING, REMOVED)},
            'pairs': {kind: pairs[kind] for kind in ('properly_paired', 'discordant', 'single_mate_mapped',
                                                     'neither_mapped')},
            'insert_size': {'pairs': sizes.total(), 'quantiles': quantiles(sizes)},
            'mapq': {label: mapqs[label] for _, label in MAPQ_BINS},
        }
    tools['baseline'] = {'name': baseline_name} | tools['baseline']

    ours, theirs = outputs.values()
    agreement, confident, reasons, pair_moves = Counter(), defaultdict(Counter), defaultdict(Counter), Counter()
    bases = defaultdict(Counter)
    for key in cohort.reads:
        a, b = ours.get(key), theirs.get(key)
        if a and b:
            kind = placement_agreement(a, b, tolerance)
            sides = [side for side, read in (('citlali', a), ('baseline', b)) if min_mapq <= read.mapq < 255]
            confident[kind]['both' if len(sides) == 2 else f'only_{sides[0]}' if sides else 'neither'] += 1
            if a.length == b.length:
                bases[kind]['assessed_both_mapped_reads'] += 1
                bases[kind].update(base_agreement(a, b))
            else:
                bases[kind]['uncomparable_length_reads'] += 1
        elif a:
            kind = 'only_citlali'
            reasons[kind][cohort.status(key, theirs, read_kind, cohort.baseline_trimmed)] += 1
        elif b:
            kind = 'only_baseline'
            reasons[kind][cohort.status(key, ours, read_kind, cohort.trimmed)] += 1
        else:
            kind = 'neither'
        agreement[kind] += 1
    for name in names:
        before, after = (pair_class(*(reads.get((name, mate)) for mate in (1, 2))) for reads in (theirs, ours))
        pair_moves[f'{before}->{after}'] += 1

    accounting = cohort.report({})
    del accounting['reads']
    return {
        'panel': panel,
        'use': 'Comparison of two mappers. Neither is ground truth, and agreement does not confirm a placement.',
        **accounting,
        'denominator_pairs': len(names),
        'tools': tools,
        'agreement': {
            'tolerance': tolerance,
            'reads': {kind: agreement[kind] for kind in AGREEMENT},
            'bases': base_agreement_summary(sum(bases.values(), Counter())),
            'bases_by_stratum': {kind: base_agreement_summary(bases[kind]) for kind in AGREEMENT if kind in bases},
            'other_tool_status': {kind: dict(sorted(value.items())) for kind, value in sorted(reasons.items())},
            f'reads_with_mapq_at_least_{min_mapq}': {kind: dict(sorted(confident[kind].items()))
                                                     for kind in AGREEMENT if kind in confident},
            'pairs_baseline_to_citlali': dict(sorted(pair_moves.items())),
        },
        'definitions': {
            'properly_paired': 'Both mates have flag 0x2. Each tool sets it by its own rule, such as a maximum insert.',
            'insert_size': 'Outer aligned span of the primary records of properly paired mates, without clipped bases.',
            'mapq': 'Primary records of mapped reads. The scales of the tools are not the same.',
        },
    }


# Poly-G


def fastq(path):
    with open_text(path) as lines:
        for header in lines:
            bases = next(lines).rstrip('\n').upper()
            next(lines)
            yield read_name(header[1:].split()[0]), bases, next(lines).rstrip('\n')


def tail_length(bases, base, min_run=10):
    """Longest 3' tail that ends inward on `base` and is at least 90% `base`; 0 below `min_run`."""
    if bases[-min_run:].count(base) * 10 < min_run * 9:
        return 0
    best = matches = 0
    for length, observed in enumerate(reversed(bases), 1):
        if observed == base:
            matches += 1
            if matches * 10 >= length * 9:
                best = length
        elif (length - matches) * 10 > len(bases):
            break
    return best if best >= min_run else 0


def polyg_report(paths, sam=(), min_run=10, min_length=20, min_mapq=20, trimmed_fastq=()):
    """Tails per mate. The other three bases give the background expected from real sequence.

    Reads with a tail often map at MAPQ 0 only, so confident placements are counted apart from mapped reads.
    """
    def confident(primary, supplementaries):
        return primary.mapq >= min_mapq and primary.tags.get('ZT') != '1'

    mapped = load_reads(sam, confident, trimmed_fastq or paths) if sam else None
    outside = {key for key in mapped or () if key[1] <= len(paths)}
    report = {}
    for mate, path in enumerate(paths, 1):
        tails, count, placed, sure = Counter(), Counter(), Counter(), Counter()
        lengths = Counter()
        for name, bases, qualities in fastq(path):
            count['reads'] += 1
            count['bases'] += len(bases)
            for base in 'ACT':
                tails[base] += tail_length(bases, base, min_run) > 0
            length = tail_length(bases, 'G', min_run)
            group = 'with_tail' if length else 'without_tail'
            count[group] += 1
            if mapped is not None:
                outside.discard((name, mate))
                value = mapped.get((name, mate))  # None is unmapped, False is mapped without confidence
                placed[group] += value is not None
                sure[group] += value is True
            if length:
                lengths[length // 10 * 10] += 1
                count['tail_bases'] += length
                count['tail_quality'] += sum(map(ord, qualities[-length:])) - 33 * length
                count['too_short'] += len(bases) - length < min_length
        report[f'R{mate}'] = {
            'reads': count['reads'],
            'polyg_reads': count['with_tail'],
            'polyg_fraction': ratio(count['with_tail'], count['reads']),
            'polyg_base_fraction': ratio(count['tail_bases'], count['bases']),
            'polyg_mean_quality': ratio(count['tail_quality'], count['tail_bases']),
            'reads_below_min_length_without_tail': count['too_short'],
            'polyg_length_bins': dict(sorted(lengths.items())),
            'other_base_tail_reads': dict(tails),
        }
        if mapped is not None:
            for name, counts in (('mapped_fraction', placed), ('confident_mapped_fraction', sure)):
                report[f'R{mate}'][name] = {
                    group: ratio(counts[group], count[group]) for group in ('with_tail', 'without_tail')}
    if outside:
        raise unmatched_names(outside, 'the FASTQ')
    if mapped is not None:
        report['confident_rule'] = f'primary record has MAPQ >= {min_mapq} and not ZT:i:1'
    return report


# CpG sites. Positions are the 0-based forward coordinate of the C; both strands are summed.


def site_rows(path, kind):
    with open_text(path) as lines:
        for line in lines:
            if line.startswith(('track', '#', 'browser')) or not line.strip():
                continue
            f = line.split()
            start, end = int(f[1]), int(f[2])
            if kind == 'bedmethyl':
                # modkit: m rows count 5mC in column 12 and 5hmC in column 14. Bisulfite and EM-seq read both as C.
                if f[3] == 'm':
                    yield f[0], start - (f[5] == '-'), int(f[11]) + int(f[13]), int(f[12])
                continue
            if kind == 'cov':
                start -= 1
            if end - start != 2:
                raise ValueError(f'{path}: not strand-merged at {f[0]}:{f[1]}-{f[2]}')
            if kind == 'biscuit':
                depth = int(f[4])
                methylated = round(float(f[3]) * depth) if depth else 0
                yield f[0], start, methylated, depth - methylated
            else:
                yield f[0], start, int(f[4]), int(f[5])


def collect_sites(rows, contigs=None):
    """contig -> {position: (methylated, unmethylated)} in compact, sorted arrays; repeated positions are summed."""
    raw = defaultdict(lambda: tuple(array('I') for _ in range(3)))
    for contig, *values in rows:
        if contigs is None or contig in contigs:
            for column, value in zip(raw[contig], values):
                column.append(value)
    return dict(raw)


def load_sites(paths, kind, contigs=None):
    return collect_sites((row for path in paths for row in site_rows(path, kind)), contigs)


EPIC_SCALE = 10_000


def load_epic(matrix, manifest, samples, contigs=None):
    """Mean array beta over `samples`, stored as counts out of EPIC_SCALE. An array has no sequencing depth."""
    place = {}
    with open_text(manifest) as lines:
        column = {name: i for i, name in enumerate(next(lines).rstrip('\n').split('\t'))}
        for line in lines:
            f = line.rstrip('\n').split('\t')
            contig, start, end = (f[column[name]] for name in ('CpG_chrm', 'CpG_beg', 'CpG_end'))
            masked = 'MASK_general' in column and f[column['MASK_general']] == 'TRUE'
            if start.isdigit() and int(end) - int(start) == 2 and not masked:
                place[f[column['probeID']]] = contig, int(start)

    def rows():
        with open_text(matrix) as lines:
            header = next(lines).rstrip('\n').split('\t')
            columns = [header.index(sample) for sample in samples]
            for line in lines:
                f = line.rstrip('\n').split('\t')
                betas = [float(f[i]) for i in columns if f[i] not in ('NA', 'NaN', '')]
                if f[0] in place and betas:
                    methylated = round(sum(betas) / len(betas) * EPIC_SCALE)
                    yield *place[f[0]], methylated, EPIC_SCALE - methylated

    return collect_sites(rows(), contigs)


def covered(sites, contig, min_depth):
    total = {}
    for position, methylated, unmethylated in zip(*sites.get(contig, ((), (), ()))):
        m, u = total.get(position, (0, 0))
        total[position] = m + methylated, u + unmethylated
    return {position: counts for position, counts in total.items() if sum(counts) >= max(min_depth, 1)}


def load_variants(path, contigs=None):
    """contig -> {0-based position: kind} for the alleles that the genotype carries."""
    variants = defaultdict(dict)
    with open_text(path) as lines:
        for line in lines:
            if line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            if contigs is not None and f[0] not in contigs:
                continue
            position, ref, alts = int(f[1]) - 1, f[3].upper(), f[4].upper().split(',')
            if len(f) > 9:
                genotype = re.split(r'[/|]', f[9].split(':')[0])
                alts = [alts[int(i) - 1] for i in set(genotype) - {'0', '.'}]
            if not alts:
                continue
            if len(ref) == 1 and all(len(alt) == 1 for alt in alts):
                kind = {('C', 'T'): 'C/T', ('G', 'A'): 'G/A'}.get((ref, *alts), 'other_snp')
                variants[f[0]][position] = kind
            else:
                for i in range(position, position + len(ref)):
                    variants[f[0]].setdefault(i, 'indel')
    return variants


def load_regions(path):
    regions = defaultdict(list)
    with open_text(path) as lines:
        for line in lines:
            f = line.split()
            regions[f[0]].append((int(f[1]), int(f[2])))
    return {contig: sorted(spans) for contig, spans in regions.items()}


def stratum(contig, position, variants, regions):
    """Stratification only: a benchmark variant says nothing about where a read came from."""
    spans = regions.get(contig, ())
    i = bisect_right(spans, (position, math.inf)) - 1
    if i < 0 or position + 2 > spans[i][1]:
        return 'not_assessed'
    kinds = {variants.get(contig, {}).get(i) for i in (position, position + 1)}
    return next((kind for kind in ('C/T', 'G/A', 'other_snp', 'indel') if kind in kinds), 'non_snp')


class Difference:
    """Differences in methylation level over a set of sites."""

    def __init__(self, tolerance):
        self.tolerance, self.n, self.sum, self.absolute, self.square, self.discordant = tolerance, 0, 0.0, 0.0, 0.0, 0

    def add(self, a, b):
        d = level(a) - level(b)
        self.n += 1
        self.sum += d
        self.absolute += abs(d)
        self.square += d * d
        self.discordant += abs(d) > self.tolerance

    def report(self):
        return {'sites': self.n, 'mean_difference': ratio(self.sum, self.n),
                'mean_absolute_difference': ratio(self.absolute, self.n),
                'rms_difference': math.sqrt(self.square / self.n) if self.n else None,
                'discordant_sites': self.discordant}


def level(counts):
    return counts[0] / sum(counts)


def concordance(counts, truth, tolerance):
    """Agreement in level with an orthogonal assay. It does not confirm where the reads came from."""
    if truth is None:
        return 'no_truth'
    return 'concordant' if abs(level(counts) - level(truth)) <= tolerance else 'discordant'


def site_report(calls, truth, comparator=None, variants=None, regions=None, fragments=None,
                min_depth=5, truth_min_depth=10, tolerance=0.2):
    """Compare calls, and optionally a second tool on the same input, with an orthogonal assay."""
    comparator_given, comparator = comparator is not None, comparator or {}
    differences = defaultdict(lambda: defaultdict(lambda: Difference(tolerance)))
    counts = defaultdict(Counter)
    for contig in sorted(calls.keys() | truth.keys() | comparator.keys()):
        all_ours = covered(calls, contig, 1)
        ours = {p: c for p, c in all_ours.items() if sum(c) >= min_depth}
        theirs, reference = covered(comparator, contig, min_depth), covered(truth, contig, truth_min_depth)
        for position in all_ours.keys() | theirs.keys() | reference.keys():
            a, b, t = ours.get(position), theirs.get(position), reference.get(position)
            strata = ['all']
            if variants is not None:
                strata.append(stratum(contig, position, variants, regions))
            for name in strata:
                count, difference = counts[name], differences[name]
                count['depth'] += sum(all_ours.get(position, ()))
                count['covered_sites'] += position in all_ours
                count['usable_sites'] += a is not None
                count['truth_sites_missing'] += t is not None and a is None
                if a and t:
                    difference['calls_vs_truth'].add(a, t)
                if not comparator_given:
                    continue
                if a and b:
                    difference['calls_vs_comparator'].add(a, b)
                    if t:
                        difference['shared_calls_vs_truth'].add(a, t)
                        difference['shared_comparator_vs_truth'].add(b, t)
                elif a:
                    count['additional', concordance(a, t, tolerance)] += 1
                elif b:
                    count['missing', concordance(b, t, tolerance)] += 1

    def summary(name):
        count = counts[name]
        result = {key: count[key] for key in ('covered_sites', 'usable_sites', 'depth', 'truth_sites_missing')}
        if fragments:
            result['depth_per_million_fragments'] = count['depth'] * 1e6 / fragments
            result['usable_sites_per_million_fragments'] = count['usable_sites'] * 1e6 / fragments
        result |= {key: value.report() for key, value in differences[name].items()}
        if comparator_given:
            for side in ('additional', 'missing'):
                result[side] = {key: count[side, key] for key in ('concordant', 'discordant', 'no_truth')}
        return result

    report = {'site_use': 'concordance with an orthogonal assay; not confirmed placement', 'min_depth': min_depth,
              'truth_min_depth': truth_min_depth, 'tolerance': tolerance, 'all': summary('all')}
    if variants is not None:
        report['strata_use'] = 'stratification only; not per-read origin truth'
        report['strata'] = {name: summary(name) for name in sorted(counts) if name != 'all'}
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)

    sites = commands.add_parser('sites', help='CpG sites against ONT or EPIC array levels')
    kinds = ('cov', 'bedgraph', 'biscuit', 'bedmethyl')
    sites.add_argument('--calls', nargs='+', required=True)
    sites.add_argument('--calls-format', choices=kinds, default='cov')
    sites.add_argument('--truth', nargs='+', required=True, help='files are summed; for epic, one beta matrix')
    sites.add_argument('--truth-format', choices=(*kinds, 'epic'), default='bedmethyl')
    sites.add_argument('--epic-manifest')
    sites.add_argument('--epic-samples', nargs='+')
    sites.add_argument('--comparator', nargs='+')
    sites.add_argument('--comparator-format', choices=kinds, default='cov')
    sites.add_argument('--vcf')
    sites.add_argument('--confident-bed')
    sites.add_argument('--contigs', nargs='+', help='limit memory by evaluating some contigs')
    sites.add_argument('--fragments', type=int, help='input fragments, before trimming')
    sites.add_argument('--min-depth', type=int, default=5)
    sites.add_argument('--truth-min-depth', type=int, default=10)
    sites.add_argument('--tolerance', type=float, default=0.2)

    recovery = commands.add_parser('recovery', help='soft-clipped and split placements, from CIGAR and SA')
    recovery.add_argument('--test', nargs='+', required=True,
                          help='SAM or BAM; 1=FILE or 2=FILE for single-end, swap=FILE for swapped mates, '
                               'nondir=FILE for a Bismark --non_directional pair')
    recovery.add_argument('--baseline', nargs='+', default=[])
    recovery.add_argument('--min-clip', type=int, default=1)

    gains = commands.add_parser('gains', help='clear, ambiguous and search-limited gains of CITLALI')
    gains.add_argument('--citlali', nargs='+', required=True)
    gains.add_argument('--baseline', nargs='+', required=True)

    ends = commands.add_parser('endpoints', help="recovery of pairs that reach the true 3' end, found in the FASTQ")
    ends.add_argument('--test', nargs='+', required=True, help='as in recovery')
    ends.add_argument('--baseline', nargs='+', default=[])
    ends.add_argument('--min-clip', type=int, default=1)
    ends.add_argument('--adapter1', help="adapter at the 3' end of R1, such as AGATCGGAAGAGC")
    ends.add_argument('--adapter2', help="adapter at the 3' end of R2")
    ends.add_argument('--min-overlap', type=int, default=20)
    ends.add_argument('--min-adapter', type=int, default=12)
    ends.add_argument('--max-mismatch', type=float, default=0.1, help='fraction of the compared bases')

    dna = commands.add_parser('dna', help='placements of CITLALI run dna and another DNA mapper; neither is the truth')
    dna.add_argument('--panel', choices=DNA_PANELS, required=True)
    dna.add_argument('--citlali', required=True, help='paired SAM or BAM')
    dna.add_argument('--baseline', required=True, help='paired SAM or BAM of BWA-MEM2 or Bowtie 2')
    dna.add_argument('--baseline-name', default='baseline')
    dna.add_argument('--tolerance', type=int, default=5, help='bases between two starts or ends that still agree')
    dna.add_argument('--min-mapq', type=int, default=20)

    for command in (recovery, gains, ends, dna):
        command.add_argument('--input-fastq', nargs='+', default=[], required=command in (ends, dna),
                             help='untrimmed R1 and R2, or 1=FILE and 2=FILE; fixes the denominator')
        command.add_argument('--trimmed-fastq', nargs='+', default=[], help='the FASTQ that the mappers read')
        command.add_argument('--baseline-trimmed-fastq', nargs='+', default=[],
                             help='for the baseline only, if it read another FASTQ')

    polyg = commands.add_parser('polyg', help="3' poly-G tails in FASTQ")
    polyg.add_argument('fastq', nargs='+', help='R1, then R2')
    polyg.add_argument('--sam', nargs='+', default=[], help='alignments of the same untrimmed names')
    polyg.add_argument('--trimmed-fastq', nargs='+', default=[],
                       help='the FASTQ that the mapper read, if trimmed; only nondir=FILE needs it')
    polyg.add_argument('--min-run', type=int, default=10)
    polyg.add_argument('--min-length', type=int, default=20)
    args = parser.parse_args()
    if args.command in ('recovery', 'gains', 'endpoints', 'dna'):
        fastqs = {name: getattr(args, name) for name in ('input_fastq', 'trimmed_fastq', 'baseline_trimmed_fastq')}

    if args.command == 'sites':
        if bool(args.vcf) != bool(args.confident_bed):
            parser.error('--vcf and --confident-bed go together')
        if args.truth_format == 'epic':
            if not (args.epic_manifest and args.epic_samples and len(args.truth) == 1):
                parser.error('epic needs one --truth matrix, --epic-manifest and --epic-samples')
            truth = load_epic(args.truth[0], args.epic_manifest, args.epic_samples, args.contigs)
        else:
            truth = load_sites(args.truth, args.truth_format, args.contigs)
        result = site_report(
            load_sites(args.calls, args.calls_format, args.contigs), truth,
            load_sites(args.comparator, args.comparator_format, args.contigs) if args.comparator else None,
            load_variants(args.vcf, args.contigs) if args.vcf else None,
            load_regions(args.confident_bed) if args.vcf else None,
            args.fragments, args.min_depth, args.truth_min_depth, args.tolerance)
    elif args.command == 'recovery':
        result = recovery_report(args.test, args.baseline, args.min_clip, **fastqs)
    elif args.command == 'gains':
        result = gains_report(args.citlali, args.baseline, **fastqs)
    elif args.command == 'endpoints':
        result = endpoints_report(args.test, args.baseline, args.min_clip, (args.adapter1, args.adapter2),
                                  args.min_overlap, args.min_adapter, args.max_mismatch, **fastqs)
    elif args.command == 'dna':
        result = dna_report(args.panel, args.citlali, args.baseline, args.baseline_name, args.tolerance, args.min_mapq,
                            **fastqs)
    else:
        if len(args.fastq) > 2:
            parser.error('give R1, or R1 and R2')
        result = polyg_report(args.fastq, args.sam, args.min_run, args.min_length,
                              trimmed_fastq=args.trimmed_fastq)
    json.dump(result, sys.stdout, indent=2)
    print()


if __name__ == '__main__':
    main()
