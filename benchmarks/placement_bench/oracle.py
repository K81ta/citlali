"""Exhaustive placement on a small reference, and evidence comparisons on any reference.

Nothing here comes from CITLALI: no index, score, affine recurrence or MAPQ. Evidence is
a count of edits. A bisulfite T over C (or A over G) is a match, because the read
cannot tell the two references apart.

The exhaustive search covers a small reference, ungapped placements, and at most
MAX_EDITS edits. Within that scope, a rival that needs as many edits as the truth makes
the source ambiguous, and one that needs fewer beats it, whatever a tool reports.
`path_cost` compares two given paths on any reference. It says nothing about the rest of
the genome.
"""

from bisect import bisect_right

from common import expand, revcomp

# R1 orientation and converted strand allowed by each library type.
ROUTES = {
    'dna': [(False, 'DNA'), (True, 'DNA')],
    'directional': [(False, 'C2T'), (True, 'G2A')],
    'pbat': [(True, 'C2T'), (False, 'G2A')],
    'non-directional': [(False, 'C2T'), (True, 'G2A'), (True, 'C2T'), (False, 'G2A')],
}
CONVERT = {'C2T': str.maketrans('C', 'T'), 'G2A': str.maketrans('G', 'A'), 'DNA': {}}
MAX_EDITS = 12


def compatible(base, reference, chemistry):
    """Whether a forward-strand read base is explained by the reference base."""
    return (base == reference or base == 'N'
            or (chemistry == 'C2T' and base == 'T' and reference == 'C')
            or (chemistry == 'G2A' and base == 'A' and reference == 'G'))


def mismatches(bases, reference, chemistry):
    if bases == reference:
        return 0
    return (abs(len(bases) - len(reference))
            + sum(not compatible(b, r, chemistry) for b, r in zip(bases, reference)))


class SmallReference:
    """Every ungapped placement with at most k edits, by the pigeonhole principle.

    Cut a query into k + 1 pieces. A placement with k edits leaves one piece intact, so
    finding every exact copy of every piece finds every placement. Searching the
    converted alphabet only adds candidates, and each one is then verified.
    """

    def __init__(self, fasta):
        self.names, self.starts, parts, offset = [], [], [], 0
        for name, length in fasta.contigs.items():
            self.names.append(name)
            self.starts.append(offset)
            parts.append(fasta.fetch(name, 0, length))
            offset += length + 1
        self.text = '#'.join(parts)
        self.converted = {c: self.text.translate(table) for c, table in CONVERT.items()}

    def placements(self, bases, chemistry, limit):
        """{global start: edits} for a query already oriented to the forward strand."""
        text, query, n = self.converted[chemistry], bases.translate(CONVERT[chemistry]), len(bases)
        candidates = set()
        cuts = [i * n // (limit + 1) for i in range(limit + 2)]
        for first, end in zip(cuts, cuts[1:]):
            piece = query[first:end]
            if 'N' in piece:
                # N matches anything, so it cannot anchor. Try its definite parts instead.
                piece, first = max(((p, first + piece.find(p)) for p in piece.split('N')), key=lambda x: len(x[0]))
            if not piece:
                raise ValueError('a query piece has no definite base')
            at = text.find(piece)
            while at >= 0:
                if at >= first:
                    candidates.add(at - first)
                at = text.find(piece, at + 1)
        found = {}
        for start in candidates:
            window = self.text[start:start + n]
            if len(window) == n and '#' not in window:
                edits = mismatches(bases, window, chemistry)
                if edits <= limit:
                    found[start] = edits
        return found

    def locate(self, position):
        i = bisect_right(self.starts, position) - 1
        return self.names[i], position - self.starts[i]

    def rivals(self, queries, mode, limit, max_gap=1000):
        """All placements of the mates of one source with at most `limit` edits in total.

        `queries` holds one (fragment offset, bases in fragment orientation) per mate. Two
        mates must keep their order and leave no more than `max_gap` unread bases.
        Returns every (contig, start of the first query, start of the second or None, reverse,
        chemistry, edits). Two placements that differ in one mate only are two placements.
        """
        result = []
        for reverse, chemistry in ROUTES[mode]:
            hits = [self.placements(revcomp(bases) if reverse else bases, chemistry, limit) for _, bases in queries]
            if len(queries) == 1:
                pairs = [(start, None, edits) for start, edits in hits[0].items()]
            else:
                # An overlap fixes the distance between the mates. Otherwise it is unknown.
                shift = queries[1][0] - queries[0][0]
                sizes = [len(bases) for _, bases in queries]
                overlap = shift < sizes[0]
                pairs = []
                seconds = sorted(hits[1])
                for start, edits in hits[0].items():
                    if overlap:
                        other = start + sizes[0] - shift - sizes[1] if reverse else start + shift
                        mates = [other] if other in hits[1] else []
                    elif reverse:
                        mates = [s for s in seconds if 0 <= start - s - sizes[1] <= max_gap]
                    else:
                        mates = [s for s in seconds if 0 <= s - start - sizes[0] <= max_gap]
                    pairs.extend((start, s, edits + hits[1][s]) for s in mates
                                 if self.locate(s)[0] == self.locate(start)[0])
            result.extend((*self.locate(start), None if second is None else self.locate(second)[1],
                           reverse, chemistry, edits) for start, second, edits in pairs if edits <= limit)
        return sorted(result, key=lambda r: (*r[:2], r[2] or 0, *r[3:]))


def path_cost(fetch, reads, blocks, offsets, chemistry=None):
    """Edits needed to explain the read bases at `offsets` on the path of `blocks`.

    `reads` is the sequence in read orientation. The outer blocks are extended along their
    diagonals over clipped bases, so a short local match cannot look as good as a full one.
    """
    if not blocks or not offsets:
        return 0
    lowest, highest = min(offsets), max(offsets) + 1
    # Gaps outside the compared bases do not count.
    blocks = (sorted(b for b in blocks if b.query < highest and b.query + b.length > lowest)
              or [min(blocks, key=lambda b: max(b.query - highest, lowest - b.query - b.length))])
    cost, reverse = len(blocks) - 1, blocks[0].reverse
    for i, b in enumerate(blocks):
        first = min(b.query, lowest) if i == 0 else b.query
        end = max(b.query + b.length, highest) if i == len(blocks) - 1 else b.query + b.length
        before, after = b.query - first, end - b.query - b.length
        start = b.start - (after if reverse else before)
        reference = fetch(b.contig, start, start + end - first)
        if len(reference) != end - first:
            # The extension leaves the contig.
            cost += end - first - len(reference)
            reference = reference.rjust(end - first, '#') if start < 0 else reference.ljust(end - first, '#')
        for q in range(max(first, lowest), min(end, highest)):
            if q in offsets:
                at = end - 1 - q if reverse else q - first
                base = revcomp(reads[q]) if reverse else reads[q]
                cost += not compatible(base, reference[at], chemistry or b.chemistry)
    return cost


def equivalent_shifts(fetch, fragment, segments):
    """Fragment positions that fit the neighbouring block equally well at each breakpoint.

    `fragment` holds the error-free bases in R1 orientation. Moving a breakpoint across these
    positions keeps every base explained, so no aligner can place the cut. Returns
    ({position: {(contig, coordinate, reverse, chemistry)}}, [width of each junction between segments]).
    """
    alternatives, widths = {}, []
    blocks = [(i, b) for i, s in enumerate(segments) for b in s.blocks]
    for (i, left), (j, right) in zip(blocks, blocks[1:]):
        width = 0
        for block, positions in ((left, range(left.query + left.length, right.query + right.length)),
                                 (right, range(right.query - 1, left.query - 1, -1))):
            for q in positions:
                step = q - block.query
                at = block.start + (block.length - 1 - step if block.reverse else step)
                reference = fetch(block.contig, at, at + 1) if at >= 0 else ''
                base = revcomp(fragment[q]) if block.reverse else fragment[q]
                if not reference or not compatible(base, reference, block.chemistry):
                    break
                alternatives.setdefault(q, set()).add((block.contig, at, block.reverse, block.chemistry))
                width += 1
        if i != j:
            widths.append(width)
    return alternatives, widths


def truth_places(segments):
    """{fragment position: (segment index, contig, coordinate)}"""
    return {q: (i, *place) for i, s in enumerate(segments) for q, place in expand(s.blocks).items()}
