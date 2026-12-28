# Fragment placement

CITLALI places R1 and R2 together, as two observations of one fragment. DNA and WGBS use the same procedure. WGBS searches converted indexes and scores candidates against the original reference with strand-specific conversion rules.

## Finding the fragment ends

Mate overlap and adapter sequence show where the fragment ends. When the end is known, read bases beyond it are treated as technical sequence, such as adapter. The BAM and the fragment file still keep the original reads.

CITLALI compares R1 with the reverse complement of R2 at each possible fragment length. At least 12 pairs of unambiguous bases with Phred quality 10 or higher must contribute. A match scores 12; a mismatch subtracts twice the lower Phred score minus 8. The best length needs a score of at least 120 and a lead of at least 60 over the next length. This comparison uses the raw bases, including those later excluded by `--trim`.

A clear overlap identifies the fragment end even if the adapter is unknown. If a configured adapter matches at that exact boundary in either mate, it provides independent support for the length. If neither mate has a six-base tail beyond the proposed end, and mismatches cost at least 120 points relative to a perfect match at the informative positions, CITLALI leaves an adapter-unsupported length open for placement against the reference. If there is no clear overlap, CITLALI looks for the earliest adapter match in each read. If both mates supply one, they must indicate the same length; the overlapping bases at that length must score at least zero. Both adapter checks require at least six bases and allow up to 10% mismatches. A read made entirely of adapter contributes no template bases; its mate can still map.

In the general search, CITLALI checks an overlap accepted without adapter evidence after placement. It searches the mates again as separated reads if any of the following holds.

- The overlap placement is missing, split or gapped.
- At an unaligned end, the mate has bases the other mate did not read and fewer than 12 of those bases are aligned.
- The placement is less than 20 Phred ahead of a competitor.

Trimmed bases are excluded from the end check. Mismatches with the reference affect placement scores but do not by themselves trigger another search.

The placements from both searches then compete under the same score. If the overlap wins, only the limits reached by its own search affect its confidence.

When fragment lengths are compared, a match within a class that conversion can merge (C/T or G/A) counts half as much as a four-base match. Non-directional libraries use the average of the two orientations.

## Using both mates

- **Overlapping mates:** the search uses the shared sequence of both reads. Base qualities from both reads count at each shared position.
- **Separated or unresolved mates:** CITLALI combines compatible R1 and R2 hits to select places in the reference. It can compare separated placement with the overlap lengths that the hits and the reads support. For each pair of hits, a proposed overlap must have positive agreement between the reads and fall within 6 nats of the best agreement for that pair (`OVERLAP_DROP`).

The middle of a separated pair stays unsequenced. On one genomic source, the reference gap between the aligned inner ends of the mates must not exceed `--max-mate-gap` (default 1,000 bp, maximum 1,073,741,824 bp). For example, with two fully aligned 100 bp reads and 1,200 unsequenced bp between them, the inner gap is 1,200 bp and the outer fragment length is 1,400 bp. Set `--max-mate-gap 1200` or higher to allow this placement. See [mates far apart](limitations.md#mates-far-apart-are-not-placed-as-one-pair).

## Searching for candidates

All methylation modes use the general search for both single reads and pairs. The search collects matches across the read, extends compatible matches in both directions and compares split and continuous alignments. A match at one end does not settle the other end. A read T can match a reference C on the C2T route, and a read A can match a reference G on the G2A route. The reverse substitutions count as mismatches when checking the original reference.

Paired DNA reads can first use the ungapped fast path (Tier 1). It probes disjoint windows on each mate or on their combined sequence when they overlap, then checks concordant placements against the original reference. Tier 1 requires at least two complete windows on each search sequence. An arm with more than two mismatches requires three. Every Tier 1 placement counts as a limited search. With two complete windows, MAPQ cannot exceed 33.

Tier 1 uses a fixed mismatch penalty. Base qualities only choose between overlapping mates. A sole hit or an exact tie can finish in Tier 1. A tie gives MAPQ 0. A positive lead below 14 half-nat score units sends the pair to general search. A larger lead, including the threshold itself, can finish in Tier 1.

In DNA mode, a sole winner or a winner with a positive lead gets one more check. For each clipped end of 15 to 20 bases, CITLALI compares the entire clip with the same contig one to four bases away in either direction. A shift must leave at most two mismatches and gain at least five matches over the unshifted clip. Exact ties skip this check.

When a shift meets both conditions, the general search keeps its usual candidates and adds any missing alignment diagonal from the original Tier 1 placement. This adds at most one anchor for a merged sequence or one per independent mate. Each original diagonal retains every qualifying shift, even when a seed already supplies the diagonal. After proposing its usual terminal extensions, refinement also tests those shifts in matching windows, including overlaps inferred from independent mates. The shifts supply no seed support and create no windows or further extensions. Clips and competing placements still receive their usual scores. A merged anchor and its shifts do not carry into a separate search of the mates.

If Tier 1 cannot settle a DNA pair, the general search still uses the merged sequence for a supported overlap and can reopen the mates as [described above](#finding-the-fragment-ends). Single reads start with the general search.

The general search normally probes every second word start, beginning at position zero. On sparse indexes (reference stride `s > 1`), separate DNA mates of at least 100 bp use every fourth start. Methylation searches keep step 2 even for long mates. Independent searches, including a merged sequence, keep step 2 for long queries. Short sequences below `2 × (k + 2s − 1)` use every start, where `k` is the word length.

For query step `q` and odd reference stride `s`, every exact stretch of `k + qs − 1` definite bases contains an indexed word at a queried start. On a human-sized reference, DNA steps 1, 2 and 4 require 16, 21 and 31 bases. Converted steps 1 and 2 require 20 and 25 bases. A 50-base piece with one substitution still has an intact 25-base interval. An indexed word can still be discarded during candidate selection.

For each examined occurrence, CITLALI scores prefixes extending outward from the word on both sides (+1 per match, −2 per mismatch). It keeps the occurrences tied for the highest sum of the two best prefix scores. Converted words use up to seven bases on each side, stopping at missing or ambiguous bases. A converted 16-base word requires a flank score of at least four. This lets a 20-base exact match qualify while giving a 30-base exact match the full 14 points. DNA uses up to eight bases per side. For DNA and shorter converted words the minimum score is `min(6, q × s − 1)`.

CITLALI joins compatible hits. A match scores +1 and a mismatch scores −2 when ranking seeds and joining them into chains, counting only newly covered positions. The base-by-base chain comparison and alignment still penalize a read C against reference T (G against A in G2A). When ranking complete chains or searching a nearby mate, an ambiguous read base adds no score or mismatch penalty on either strand. Alignment still scores the original IUPAC observation.

- In DNA mode CITLALI skips words with more than 256 index entries when two disjoint stretches of the required length for the current sampling step have every sampled word within the occurrence limit. A place that matches such a stretch has an examined posting. For converted words, complete windows elsewhere in the read never cause this skip. For a frequent word, CITLALI finds a range of entries that match a prefix on the right. The budget is 256 entries if this range fits, or 32 if it is still too large. DNA searches only that range. Converted searches also sample outside it because a strong left match can outweigh a mismatch on the right. They use up to 32 spare slots for this, reserving up to 16 slots if necessary, within the same budget. Sampling is evenly spaced within each part. It can miss the correct copy.
- A single-end read or a pair searched as one sequence can have many hits for one word. Above eight hits (two when the flank score is below three), CITLALI spaces these probes at least `s + 1` bases apart and keeps up to `8 × (s + 1)` hits per probe, or `2 × (s + 1)` for a weak flank. On a human-sized reference the higher limit is 48 hits in both search spaces. When converted hits tie above the retention limit, CITLALI ranks their original bases before cutting the list. Dropping excess hits marks the retained hits. Skipping a word to maintain the spacing does not mark another hit or set the search-limit flag.
- Hits share a pool across the oriented search sequences. When the pool is compacted, overlapping hits on the same diagonal are merged and the best 16 hits per base of search sequence are retained in total.
- When the two ends are searched separately, they share one pool of candidates. A pair of hits can identify a copy even when each end alone is repetitive, so CITLALI keeps both ends of such a pair first.
- Up to 256 leading chains of compatible hits are ranked again by comparing them with the reference, including bases between and beyond the hits. Competitors beyond these 256 are not examined, and the search then counts as limited.
- The first selection pass looks for chains that cover at least eight previously uncovered query bases. A chain whose score, including its mate’s contribution, is below 26 can enter the competitor pass only if it covers at least eight bases covered by exactly one retained chain. These are chain scores, not counts of exact matches.
- The coverage test in the competitor pass applies only to chains scoring below 26. Of the eligible competitors, the first four do not need to pass a score margin. Further ones must come within 20 bits of the best kept chain on the same bases. A match counts two bits, or one if conversion merges the base, and a mismatch costs five. If only one mate has a hit at a place, the other mate counts as a perfect match. In methylation mode, a chain that fails this margin gets a second comparison allowing all retained C bases to convert to T (G to A on the opposite route). Both mates contribute when paired. This only determines whether to keep the competitor for alignment. The original scores still decide rank.

When the mates are searched separately, one mate can have hits at a place where the other has none. CITLALI then looks for the other mate nearby, within the distance that `--max-mate-gap` allows (at most 4,096 bp of gap). The nearby search compares positions that share an exact 8-base word in DNA, or a 10-base word in the converted alphabet for methylation data. It searches one rescue corridor per mate and keeps up to two distinct placements there. The result is marked as uncertain if

- more placements compete at that place;
- the next competing place was left unsearched; or
- the hit at that place was itself chosen from copies that were not all kept or examined.

A hit can also be marked during the initial search if some occurrences were not examined or equally good hits were discarded. When overlapping hits on the same diagonal are merged, one fully examined, unmarked hit clears the mark on that merged hit. If the shared candidate hit pool was truncated, every surviving hit is marked after this merge and before selection of up to 24 primary anchors. Merging cannot clear this mark. An anchor added by the Tier 1 DNA clip check carries no mark of its own and leaves any existing mark on the same diagonal intact.

A source supported by any marked hit has an [unresolved competitor](bam.md#estimated-mapq), even if another supporting hit is unmarked. A short periodic sequence that explains the source nearly as well as the reference also sets this flag. In either case the source MAPQ is at most 19.

The general search uses a validity floor that reflects the information needed to specify a genomic position and orientation. For a reference of `N` bases, CITLALI starts with `ceil(log2(N))` bits. It adds one bit for DNA, directional methylation or PBAT, and two bits for non-directional methylation. It converts the result to nats and applies a minimum of 4 nats.

The amount by which a source’s alignment score exceeds this floor limits its [MAPQ](bam.md#estimated-mapq). Even a unique match can fall below MAPQ 20 for a [short converted single-end read](limitations.md#short-converted-reads-can-fall-below-a-mapq-filter). For a short source in a split fragment, the competitor margin can be tighter than this limit. For example, a placement that omits the short source may score almost as well as the full split placement.

Further pieces of a split fragment are placed from the same hits or by extending a nearby alignment, also across a gap.

When there are at least three candidate reference windows and the sequence being placed spans at most 4,096 bases, CITLALI first compares the windows by estimated score. The memory budget does not change these thresholds. Windows that are at least 60 Phred behind the best one (70 after a limited search) are not aligned, and count as competitors only by this estimate. The others are then aligned with affine gap costs. CITLALI records which base-to-reference matches are common to the applicable best alignments.

Exact words require definite bases. In alignment scoring, an IUPAC read symbol such as `R` supplies evidence for its allowed bases (`A` or `G`), not for one base chosen from that set. `N` supplies no evidence. An ambiguous reference base supplies no genomic score.

### Position of an insertion

In a homopolymer or a repeat, an insertion fits several positions almost equally well, and small quality differences between the bases would decide between them. After the best alignment is found, CITLALI slides each insertion along the matches next to it. It can touch a deletion but not cross it, and it does not join another insertion. A position is plausible if its likelihood is less than 19 times lower than that of the best alignment, with all other gaps in place.

- The BAM shows the leftmost plausible position on the reference, on either strand.
- Read bases between the outermost plausible positions have no certain coordinate and give no [methylation evidence](methylation.md#bases-without-a-certain-coordinate).

The first and the last match of each placed piece never move, so its ends stay the same. Where overlapping mates form one piece, an insertion can still slide past the inner end of a mate, which changes the position or the soft clip of that mate. The score and MAPQ remain those of the best alignment.

## Split fragments

CITLALI compares contiguous and split placements. The score includes insertions, deletions, unassigned bases and a cost for each additional genomic source.

A chimeric fragment can have several sources, in fragment order. Either or both mates can support each one. The BAM shows additional pieces of a read as supplementary alignments. A very short or repetitive piece can stay unassigned, and bases between pieces can appear soft-clipped. A split describes how the sequenced fragment was placed.

At a junction, inserted bases can come from another genomic place. CITLALI compares that explanation with leaving the bases unassigned. Unassigned bases score the same whatever their sequence, so an inserted short repeat (such as a poly-A or `CACACA` tract) can be placed at a copy elsewhere as a further source. A true repetitive source can be hard to tell from an insert. The [periodic sequence check](#searching-for-candidates) limits the MAPQ of a source that a short repeated pattern explains nearly as well as the reference. Unique flanking bases help.

## Limits of the search

The general search is heuristic, so a better place can be missed. CITLALI limits

- the number of index entries examined per word to 256, with the sampling rule above
- the number of chains compared per search to 256
- the number of hits retained per search to 24 primary anchors, up to four anchors from nearby mate searches, and up to two extra anchors from the Tier 1 DNA clip check
- the competing placements kept to the best 16 placements, including the selected one. If all of them keep a source of the selected placement [at the same locus](bam.md#estimated-mapq), the best further one found that moves this source is kept as well. So is the best further one that changes any of its bases, if none of the 16 does.

The search counts as limited if a fragment is settled by the ungapped fast path (Tier 1), if index entries were left unexamined, if competitors beyond the leading 256 chains were not examined, or if hits were dropped at the limit of 24. Competitors that are too far behind to be kept do not count. For DNA, entries outside the right prefix range do not count as unexamined. For converted words they count if they could still tie or beat the best examined flank score. CITLALI bounds this score using the available bases on the left, the longest matching right prefix outside the range and the penalty for extending through a mismatch. A full list of competing placements does not make the search limited. If close ones may have been left out, a [shared interval](methylation.md#confidence-of-the-placement) is recorded only for sources that no close competitor changes, whether it was kept or left out. A source has no interval if this is not known, for example because a relation between the mates was not searched and its best possible score is close. The kept competitors of each source set its MAPQ, but they are not an exhaustive list.

After a limited search, CITLALI subtracts 10 Phred from the competitor margin when calculating [MAPQ](bam.md#estimated-mapq). In the general search, this deduction applies only when a competitor score is available. An equally good copy beyond the 256 compared chains can therefore stay unseen while the next copy that was seen lies far behind, and the fragment then gets a high MAPQ although its origin is ambiguous. If several best placements tie, CITLALI always reports the same one, with MAPQ 0 for the sources that tie. The [JSON report](reports.md#other-counts) counts fragments with a limited search.
