# Fragment placement

CITLALI places R1 and R2 together, as two observations of one fragment. DNA and WGBS use the same procedure. WGBS searches converted indexes and scores candidates against the original reference with strand-specific conversion rules.

## Finding the fragment ends

Mate overlap and adapter sequence show where the fragment ends. When the end is known, read bases beyond it are treated as technical sequence, such as adapter. The BAM and the fragment file still keep the original reads.

An apparent overlap can be wrong: a long fragment with two similar genomic copies can have matching sequence at its opposite ends. The overlap alone is not enough when

- the overlapping bases disagree substantially, weighted by quality; or
- it would discard a read end long enough to check for an adapter.

CITLALI then checks for an adapter and can use the reference to decide between the remaining possibilities.

An overlap accepted without adapter evidence is still checked after placement. CITLALI searches the mates again as separated reads if the placement of the overlap

- is missing, split, gapped or clipped, not counting trimmed bases;
- is less than 20 Phred ahead of a competitor; or
- scores at least one substitution below a perfect match.

If the overlap is on one source without a gap, is at least 20 Phred ahead of its competitors, has at most 12 clipped bases at each end and lies less than three substitutions below a perfect match, a quick search comes first. It looks up only words from separate windows of the reads that occur at most 64 times with their next six bases, and adds the places that the overlap search found. The overlap is confirmed if this search was not cut off and every other relation that it finds is at least 20 Phred behind, or 30 if the overlap search was limited. Otherwise the complete search of the separated mates follows, and the placements from the quick search compete with its own. The quick search can miss a competitor that shares no such word with the reads.

The placements from both searches then compete under the same score. If the overlap wins, only the limits reached by its own search affect its confidence.

When fragment lengths are compared, a match within a class that conversion can merge (C/T or G/A) counts half as much as a four-base match. Non-directional libraries use the average of the two orientations.

## Using both mates

- **Overlapping mates:** the search uses the shared sequence of both reads. Base qualities from both reads count at each shared position.
- **Separated or unresolved mates:** CITLALI combines compatible R1 and R2 hits to select places in the reference. It can compare separated placement with the overlap lengths that the hits and the reads support.

The middle of a separated pair stays unsequenced. On one genomic source, the reference gap between the aligned inner ends of the mates must not exceed `--max-mate-gap` (default: 1,000 bp). For example, with two fully aligned 100 bp reads and 1,200 unsequenced bp between them, the inner gap is 1,200 bp and the outer fragment length is 1,400 bp. Set `--max-mate-gap 1200` or higher to allow this placement. See [mates far apart](limitations.md#mates-far-apart-are-not-placed-as-one-pair).

## Searching for candidates

CITLALI looks up short words from the reads in the index and joins compatible hits.

- Space is reserved for parts of the fragment that have no hit yet.
- Repeated hits on the same stretch are merged to make room for other copies.
- When the two ends are searched separately, they share one pool of candidates. A pair of hits can identify a copy even when each end alone is repetitive, so CITLALI keeps both ends of such a pair first.
- If there are more than 48 chains of compatible hits, the leading 512 are ranked again by comparing all their bases with the reference, including bases between and beyond the hits. Competitors beyond these 512 are not examined, and the search then counts as limited.
- Once every part of the fragment has its best hits, four more competitors are kept in any case. Further ones must come within 20 bits of the best kept chain on the same bases. A match counts two bits, or one if conversion merges the base, and a mismatch costs five. If only one mate has a hit at a place, the other mate counts as a perfect match.

When the mates are searched separately, one mate can have hits at a place where the other has none. CITLALI then looks for the other mate nearby, within the distance that `--max-mate-gap` allows (at most 4,096 bp of gap). It does this at up to four places per mate and keeps up to two distinct placements at each. The result is marked as uncertain if

- more placements compete at that place;
- a competing place was not searched; or
- the hit at that place was itself chosen from copies that were not all kept or examined.

A source supported by such a hit has an [unresolved competitor](bam.md#estimated-mapq), so its MAPQ is at most 19.

A well-supported interval can start an extra search for a shorter piece of the fragment. This search uses exact words and words with one substitution. It is skipped if the leading pair of hits, or the leading hit of a resolved fragment, already matches at least 60 bits of each mate. Otherwise it needs

- enough unexplained sequence: six sampling periods of the index and 45 bits in a partly explained block, or one period in a wholly unexplained block; and
- words that have at most one sequencing error with a probability of at least 0.8, by their base qualities.

Shorter pieces can still be placed from the first hits or by extending a nearby alignment, also across a gap.

The selected places are then aligned with affine gap costs. CITLALI records which base-to-reference matches are common to the applicable best alignments.

## Split fragments

CITLALI compares contiguous and split placements. The score includes insertions, deletions, unassigned bases and a cost for each additional genomic source.

A chimeric fragment can have several sources, in fragment order. Either or both mates can support each one. The BAM shows additional pieces of a read as supplementary alignments. A very short or repetitive piece can stay unassigned, and bases between pieces can appear soft-clipped. A split describes how the sequenced fragment was placed.

At a junction, inserted bases can come from a short periodic pattern or from another genomic place. CITLALI compares both explanations with leaving the bases unassigned. The genomic placement must reach the reporting threshold without help from a periodic pattern. A true repetitive source can be hard to tell from an insert. Unique flanking bases help.

## Limits of the search

The search is heuristic, so a better place can be missed. It limits

- the index entries examined for repetitive words: 256 for each word, and 8 for each word with a substitution;
- the chains compared: 512 per search;
- the hits kept: 48 per search, plus 4 for unexplained ends and 16 for mates found near the other mate;
- the competing placements kept.

The search counts as limited if index entries were left unexamined, if competitors beyond the leading 512 chains were not examined, or if hits were dropped at the limit of 48 or 4. Competitors that are too far behind to be kept do not count. For a very frequent word, CITLALI first uses the bases that follow it to rule out entries that match worse. These entries do not count as unexamined.

After a limited search, the [estimated MAPQ](bam.md#estimated-mapq) allows for a competitor that was not seen. If several best placements tie, CITLALI always reports the same one, with MAPQ 0. The [JSON report](reports.md#other-counts) gives the search counts.
