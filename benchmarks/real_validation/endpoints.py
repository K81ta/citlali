"""Which read pairs reach the 3' end of their fragment, from the FASTQ sequences alone.

R1 and R2 read the two ends of one PCR product, so where they overlap, R1 equals the reverse complement of R2. This
also holds after bisulfite conversion. If the fragment is no longer than a read, that read ends at the true 3' end of
the fragment or runs past it into the adapter. No aligner and no CITLALI output is used.
"""

from collections import namedtuple

TRUE_3P = 'true_3p_endpoint'
LONGER = 'non_read_through'
AMBIGUOUS = 'ambiguous'
CLASSES = (TRUE_3P, LONGER, AMBIGUOUS)

# `length` is the fragment length when the evidence gives a single one, else None.
Endpoint = namedtuple('Endpoint', 'kind evidence length')

COMPLEMENT = str.maketrans('ACGT', 'TGCA')
IS_BASE = [str.maketrans({c: str(int(c == base)) for c in 'ACGTN'}) for base in 'ACGT']


def base_masks(bases):
    """One bit mask per base over the offsets in the sequence. N and other codes are in none."""
    backwards = ''.join(b if b in 'ACGT' else 'N' for b in reversed(bases)) or 'N'
    return [int(backwards.translate(table), 2) for table in IS_BASE]


class Overlap:
    """Comparison of R1 with the reverse complement of R2 at any assumed fragment length."""

    def __init__(self, r1, r2, max_mismatch):
        self.sizes, self.max_mismatch = (len(r1), len(r2)), max_mismatch
        self.first, self.second = base_masks(r1), base_masks(r2.translate(COMPLEMENT)[::-1])
        self.called = [sum(masks) for masks in (self.first, self.second)]  # the four masks are disjoint

    def compare(self, length):
        """(compared bases, whether they agree). R2 covers the last bases of the fragment."""
        shift = length - self.sizes[1]

        def place(mask):
            return mask << shift if shift >= 0 else mask >> -shift

        compared = (self.called[0] & place(self.called[1])).bit_count()
        matches = sum((a & place(b)).bit_count() for a, b in zip(self.first, self.second))
        return compared, compared - matches <= self.max_mismatch * compared

    def lengths(self, min_overlap):
        """Every fragment length at which at least `min_overlap` compared bases agree."""
        result = []
        for length in range(min_overlap, sum(self.sizes) - min_overlap + 1):
            compared, agree = self.compare(length)
            if agree and compared >= min_overlap:
                result.append(length)
        return result


def adapter_start(bases, adapter, min_adapter, max_mismatch):
    """First offset where the adapter, or as much of it as the read holds, begins; None without one."""
    for start in range(len(bases) - min_adapter + 1):
        observed = bases[start:start + len(adapter)]
        allowed = int(max_mismatch * len(observed))
        for a, b in zip(observed, adapter):
            if a != b:
                allowed -= 1
                if allowed < 0:
                    break
        else:
            return start
    return None


def classify(r1, r2, adapters=(None, None), min_overlap=20, min_adapter=12, max_mismatch=0.1):
    """Endpoint of one pair. Contradictory, untestable or absent evidence is ambiguous, never a guess."""
    overlap = Overlap(r1, r2, max_mismatch)
    lengths = overlap.lengths(min_overlap)
    starts = {adapter_start(bases, adapter, min_adapter, max_mismatch)
              for bases, adapter in zip((r1, r2), adapters) if adapter} - {None}
    if starts:
        length = min(starts)
        if len(starts) > 1:
            return Endpoint(AMBIGUOUS, 'adapters_disagree', None)
        if not length:
            return Endpoint(AMBIGUOUS, 'no_insert', None)
        if not overlap.compare(length)[1]:
            return Endpoint(AMBIGUOUS, 'overlap_adapter_conflict', None)
        return Endpoint(TRUE_3P, 'overlap_and_adapter' if length in lengths else 'adapter', length)

    reaching = [length for length in lengths if length <= max(len(r1), len(r2))]
    if reaching:
        if len(reaching) < len(lengths):
            return Endpoint(AMBIGUOUS, 'several_overlaps', None)
        # No adapter was found. That contradicts an overlap which leaves a tail long enough to show it.
        if all(any(adapter and len(bases) - length >= min_adapter for bases, adapter in zip((r1, r2), adapters))
               for length in reaching):
            return Endpoint(AMBIGUOUS, 'overlap_adapter_conflict', None)
        return Endpoint(TRUE_3P, 'overlap', reaching[0] if len(reaching) == 1 else None)
    if lengths:
        return Endpoint(LONGER, 'overlap_of_longer_fragment', None)
    if min(called.bit_count() for called in overlap.called) < min_overlap:
        return Endpoint(AMBIGUOUS, 'too_few_bases', None)
    # Long fragments, short ones without a recognised adapter and poor reads all look like this.
    return Endpoint(AMBIGUOUS, 'no_overlap_or_adapter', None)
