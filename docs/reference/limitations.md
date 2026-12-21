# Known limitations

These limits affect how to interpret a finished run.

## Distinct molecules can be counted as one

CITLALI identifies PCR copies by their fragment ends, orientation and conversion strand. It does not use unique molecular identifiers (UMIs). Two different molecules with the same ends on the same strand are therefore merged and counted once. This matters most at very high depth and in libraries cut at fixed positions. Molecules from opposite converted strands stay separate. See [duplicate marking](bam.md#duplicate-marking).

## A repeat can hide the true origin

When a fragment fits several places equally well, the BAM shows one of them with MAPQ 0 and `ZT:i:1`. That place may not be the true origin. The candidate search is also limited in repetitive sequence, so a better place can be missed. MAPQ ranks confidence but is not a calibrated error probability. Filter by MAPQ before treating a BAM position as unique. CpG counting applies its own [confidence check](methylation.md).

## Calls next to a junction can be withheld

In a chimeric fragment, inserted bases can look like unconverted genomic cytosines. CITLALI withholds calls when retained non-CpG cytosines cluster at the junction. True non-CpG methylation there can be lost, together with nearby CpG calls. See [methylation coverage](methylation.md).

## Outside the current scope

CITLALI takes paired-end reads only. It does not call variants, and it does not support TAPS or other chemistries that convert methylated cytosines.
