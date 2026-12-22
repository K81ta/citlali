"""File formats and coordinates shared by the generator, the oracle and the scorer."""

import gzip
import mmap
import re
import struct
from collections import namedtuple
from pathlib import Path

COMPLEMENT = str.maketrans('ACGTN', 'TGCAN')

TRUTH_COLUMNS = (
    'read_name',  # identical in every FASTQ
    'original_molecule_id',  # shared by the PCR copies of one molecule
    'panel',
    'mode',  # dna, directional, pbat or non-directional
    'strand_protocol',  # OT, OB, CTOT, CTOB (first segment) or DNA
    'primer_trim',  # bases at both fragment ends without genomic evidence
    'adapter_start_r1',  # first adapter base in the read, or .
    'adapter_start_r2',
    'true_fragment_len',
    'segments',  # contig:start-end:R1 strand:chemistry:CIGAR; joined by ; with ins:N between
    'breakpoint_microhomology_bp',  # one width per junction, comma-separated, or .
    'cpg_truth',  # contig:pos:strand:M|U of each reference CpG that the reads cover
    'variant_cpgs',  # contig:pos:strand of reference CpGs that the molecule does not have
    'rival_loci',  # contig:start-end:strand of known copies of the source
    'focus_cpgs',  # the diverged CpG of a paralog pair
    'control_tag',
    'note',
)

# An ungapped piece. `query` counts from the 5' end of the fragment (truth) or of the read (BAM).
Block = namedtuple('Block', 'query length contig start reverse chemistry')
Segment = namedtuple('Segment', 'contig start end reverse chemistry blocks')


def revcomp(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def rows(path):
    """Rows of a tab-separated table with a header, as dictionaries."""
    with gzip.open(path, 'rt') as lines:
        header = next(lines).rstrip('\n').split('\t')
        for line in lines:
            yield dict(zip(header, line.rstrip('\n').split('\t'), strict=True))


def write_gzip(path, text):
    Path(path).write_bytes(gzip.compress(text.encode(), 6, mtime=0))


def items(field, separator=','):
    return [] if field == '.' else field.split(separator)


def read_fastq(path):
    with gzip.open(path, 'rt') as lines:
        for name in lines:
            bases = next(lines).rstrip('\n')
            next(lines)
            yield name[1:].split()[0], bases, next(lines).rstrip('\n')


class Fasta:
    """Random access to an uncompressed FASTA with lines of one width per contig."""

    def __init__(self, path):
        self.path = Path(path)
        with open(path, 'rb') as handle:
            self.data = mmap.mmap(handle.fileno(), 0, access=mmap.ACCESS_READ)
        self.contigs, self.layout = {}, {}
        header = self.data.find(b'>')
        while header >= 0:
            first = self.data.find(b'\n', header) + 1
            width = self.data.find(b'\n', first) - first
            following = self.data.find(b'>', first)
            size = (len(self.data) if following < 0 else following) - first
            name = self.data[header + 1:first].split()[0].decode()
            self.contigs[name] = size - (size + width) // (width + 1)
            self.layout[name] = first, width
            header = following

    def fetch(self, contig, start, end):
        first, width = self.layout[contig]
        start, end = max(start, 0), min(end, self.contigs[contig])
        raw = self.data[first + start + start // width:first + end + end // width]
        return raw.replace(b'\n', b'').decode().upper()


def parse_segments(text):
    """The truth alignment as segments in R1 order, with blocks in fragment coordinates."""
    segments, query = [], 0
    for field in text.split(';'):
        if field.startswith('ins:'):
            query += int(field[4:])
            continue
        contig, interval, strand, chemistry, cigar = field.rsplit(':', 4)
        start, end = map(int, interval.split('-'))
        pieces, position = [], start
        for length, op in re.findall(r'(\d+)([=XID])', cigar):
            length = int(length)
            if op in '=X' and pieces and pieces[-1][1] is not None and sum(pieces[-1]) == position:
                pieces[-1] = pieces[-1][0] + length, pieces[-1][1]
            elif op in '=X':
                pieces.append((length, position))
            elif op == 'I':
                pieces.append((length, None))
            if op != 'I':
                position += length
        blocks = []
        for length, position in reversed(pieces) if strand == '-' else pieces:
            if position is not None:
                blocks.append(Block(query, length, contig, position, strand == '-', chemistry))
            query += length
        segments.append(Segment(contig, start, end, strand == '-', chemistry, blocks))
    return segments


def expand(blocks):
    """Map each query position of the blocks to its (contig, position)."""
    places = {}
    for b in blocks:
        for i in range(b.length):
            places[b.query + i] = b.contig, b.start + (b.length - 1 - i if b.reverse else i)
    return places


Alignment = namedtuple('Alignment', 'name mate secondary supplementary duplicate mapq reverse chemistry blocks bases')
NIBBLES = str.maketrans('0123456789abcdef', '=ACMGRSVTWYHKDBN')


def _tags(data, offset):
    sizes = {'A': 1, 'c': 1, 'C': 1, 's': 2, 'S': 2, 'i': 4, 'I': 4, 'f': 4}
    tags = {}
    while offset < len(data):
        tag, kind = data[offset:offset + 2].decode(), chr(data[offset + 2])
        offset += 3
        if kind in 'ZH':
            end = data.index(b'\0', offset)
            tags[tag] = data[offset:end].decode()
            offset = end + 1
        elif kind == 'B':
            subtype, count = chr(data[offset]), struct.unpack_from('<I', data, offset + 1)[0]
            offset += 5 + count * sizes[subtype]
        elif kind == 'A':
            tags[tag] = chr(data[offset])
            offset += 1
        else:
            offset += sizes[kind]
    return tags


def read_bam(path):
    """Mapped records of a BAM. Read offsets count from the first sequenced base."""
    with gzip.open(path, 'rb') as stream:
        stream.read(4)
        stream.read(struct.unpack('<i', stream.read(4))[0])
        names = []
        for _ in range(struct.unpack('<i', stream.read(4))[0]):
            names.append(stream.read(struct.unpack('<i', stream.read(4))[0])[:-1].decode())
            stream.read(4)
        while size := stream.read(4):
            data = stream.read(struct.unpack('<i', size)[0])
            ref, pos, name_size, mapq, _, ops, flag, bases = struct.unpack_from('<iiBBHHHi', data)
            if flag & 4:
                continue
            name = data[32:31 + name_size].decode()
            cigar = struct.unpack_from(f'<{ops}I', data, 32 + name_size)
            packed = 32 + name_size + 4 * ops
            sequence = data[packed:packed + (bases + 1) // 2].hex().translate(NIBBLES)[:bases]
            tags = _tags(data, packed + (bases + 1) // 2 + bases)
            strand = tags.get('XG') or {'f': 'CT', 'r': 'GA'}.get(tags.get('YD'))
            chemistry = {'CT': 'C2T', 'GA': 'G2A'}.get(strand)
            reverse = bool(flag & 16)
            total = sum(op >> 4 for op in cigar if op & 15 in (0, 1, 4, 5, 7, 8))
            blocks, query = [], 0
            for op in cigar:
                length, code = op >> 4, op & 15
                if code in (0, 7, 8):
                    first = total - query - length if reverse else query
                    blocks.append(Block(first, length, names[ref], pos, reverse, chemistry))
                query += length if code in (0, 1, 4, 5, 7, 8) else 0
                pos += length if code in (0, 2, 3, 7, 8) else 0
            yield Alignment(re.sub(r'/[12]$', '', name), 2 if flag & 128 else 1, bool(flag & 256),
                            bool(flag & 2048), bool(flag & 1024), mapq, reverse, chemistry, blocks, sequence)
