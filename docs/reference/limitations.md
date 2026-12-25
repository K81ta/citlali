# Known limitations

These limits affect how to interpret a finished run.

## Distinct molecules can be counted as one

CITLALI identifies PCR copies by their fragment ends, orientation and conversion strand. It does not use unique molecular identifiers (UMIs). Two different molecules with the same ends on the same strand are therefore merged and counted once. This matters most at very high depth and in fixed-end libraries such as RRBS or targeted amplicons. On these libraries, `--no-dedup` avoids collapsing independent fragments, at the cost of counting true PCR copies too. Molecules from opposite converted strands stay separate. See [duplicate marking](bam.md#duplicate-marking).

Single-end reads have only one sequenced 5′ end for coordinate deduplication. Without read-through into a recognizable adapter, the opposite physical end and insert length are unknown.

## Mates far apart are not placed as one pair

When the unsequenced gap between two mates exceeds `--max-mate-gap` (default: 1,000 bp) on the reference, CITLALI does not place them as one contiguous fragment. It can still map each mate, but as separate genomic sources of a split fragment and without the proper-pair flag. Raise the limit for a long-insert library; this also allows more distant, same-contig hits to compete as one source. Mates on different contigs cannot form a proper pair regardless of the limit.

## A repeat can hide the true origin

When a fragment fits several places equally well, the BAM shows one of them with MAPQ 0 and `ZT:i:1`. That place may not be the true origin. The candidate search is also limited in repetitive sequence, so a better or an equally good place can be missed. MAPQ allows for this only by a [fixed reduction](bam.md#estimated-mapq), so a fragment from a large repeat family can occasionally have a high MAPQ at the wrong copy. MAPQ ranks confidence but is not a calibrated error probability. Filter by MAPQ before treating a BAM position as unique. CpG counting applies its own [confidence check](methylation.md#confidence-of-the-placement).

## Calls next to a junction can be withheld

In a chimeric fragment, inserted bases can look like unconverted genomic cytosines. CITLALI withholds calls when retained non-CpG cytosines cluster at the junction. True non-CpG methylation there can be lost, together with nearby CpG calls. See [bases next to a junction](methylation.md#bases-next-to-a-junction).

## Similar copies can reduce methylation coverage

A retained cytosine can distinguish a genomic source from a similar copy that carries T instead of C (or A instead of G on the other conversion route). The converted observation may fit both copies. When a retained alternative makes the source's confidence depend on cytosine retention, CITLALI withholds its native CG, CHG and CHH calls. This reduces coverage in some repeats and paralogs. Copies that the search did not retain cannot be checked this way. See [sources that count only when cytosine is retained](methylation.md#sources-that-count-only-when-cytosine-is-retained).

## Outside the current scope

CITLALI does not call variants, and it does not support TAPS or other chemistries that convert methylated cytosines.
