# Known limitations

These limits affect how to interpret a finished run.

## Distinct molecules can be counted as one

CITLALI identifies PCR copies by their fragment ends, orientation and conversion strand. It does not use unique molecular identifiers (UMIs). Two different molecules with the same ends on the same strand are therefore merged and counted once. This matters most at very high depth and in fixed-end libraries such as RRBS or targeted amplicons. On these libraries, `--no-dedup` avoids collapsing independent fragments, at the cost of counting true PCR copies too. In WGBS, molecules from opposite converted strands stay separate. In DNA mode, pairs with the same ends are merged [whichever mate read which end](bam.md#duplicate-marking). See [duplicate marking](bam.md#duplicate-marking).

Single-end reads have only one sequenced 5′ end for coordinate deduplication. Without read-through into a recognizable adapter, the opposite physical end and insert length are unknown, and molecules that share the 5′ end are merged. With read-through, the length separates them.

## Copies in a repeat can stay separate

When one mate lies entirely in a repeat, duplicate marking uses the displayed one of its equally good placements. Identical copies get the same one. A sequencing error or a [search limit](placement.md#limits-of-the-search) can occasionally change the set of placements for one copy, so that it is displayed at another place and counted as a separate molecule. If every genomic source of a fragment is tied, its duplicate status stays [unresolved](bam.md#duplicate-marking).

## Mates far apart are not placed as one pair

When the unsequenced gap between two mates exceeds `--max-mate-gap` (default: 1,000 bp) on the reference, CITLALI does not place them as one contiguous fragment. It can still map each mate, but as separate genomic sources of a split fragment and without the proper-pair flag. Raise the limit for a long-insert library; this also allows more distant, same-contig hits to compete as one source. Mates on different contigs cannot form a proper pair regardless of the limit.

## Short converted reads can fall below a MAPQ filter

On a human-sized reference, directional single-end reads after conversion often fall below MAPQ 20 when shorter than about 28–30 bp. In one test with 10,000 reads per length, 105 reads at 22 bp, 1,950 at 25 bp, 5,076 at 28 bp and 6,798 at 32 bp reached MAPQ 20 or higher. There is no fixed length cutoff. The [support cap](bam.md#estimated-mapq) depends on the aligned sequence and reference size, and competing placements can further reduce MAPQ.

## A repeat can hide the true origin

When a fragment fits several places equally well, the BAM shows one of them with `ZT:i:1`. The genomic sources that differ between the places have MAPQ 0. That place may not be the true origin. The candidate search is also limited in repetitive sequence, so a better or an equally good place can be missed. MAPQ allows for this only by a [fixed reduction](bam.md#estimated-mapq), so a fragment from a large repeat family can occasionally have a high MAPQ at the wrong copy. MAPQ ranks confidence but is not a calibrated error probability. Filter by MAPQ before treating a BAM position as unique. CpG counting applies its own [confidence check](methylation.md#confidence-of-the-placement).

## Unconverted inserts can appear methylated

In a chimeric fragment, bases inserted at the junction can match the neighboring reference by chance. If they were not converted, CITLALI counts their cytosines as methylated. It does not look for such inserts, so a library with many long unconverted inserts can show too much methylation next to junctions. See [inserted bases at a junction](methylation.md#inserted-bases-at-a-junction).

## Similar copies can reduce CpG coverage

Where another copy of a sequence has TpG or CpA in place of a CpG, only methylated molecules may be placed with confidence. If the search retained such a copy as a competing placement, CITLALI withholds the CpG calls of the source to avoid a bias toward methylation. Similar repeats and paralogs can therefore have little or no CpG coverage. A copy that the search did not retain has no effect, so this does not exclude every such CpG in the genome. See [CpGs that count only when methylated](methylation.md#cpgs-that-count-only-when-methylated).

## Outside the current scope

CITLALI does not call variants, and it does not support TAPS or other chemistries that convert methylated cytosines.
