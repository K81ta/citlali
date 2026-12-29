# How CITLALI works

CITLALI treats a read pair as two observations of a physical DNA fragment. Placement asks where that fragment came from. Methylation analysis then asks what the original bases reveal about each cytosine. Keeping those questions separate matters because conversion changes the sequence used for alignment.

## Reconstruct the fragment

A DNA insert can be shorter than one read, long enough for partial overlap, or long enough to leave an unsequenced gap. CITLALI examines the reads for adapter sequence and agreement between mates in opposite orientations. This helps identify the template sequence and, when the evidence allows, its physical length.

For a short insert, the sequence after the fragment boundary is excluded from the genomic evidence. In an overlap, both observations retain their original base qualities and read positions. For separated mates, the reference can help place the two ends together, but the missing interval has no observed bases. CITLALI makes no methylation calls in that gap from this pair.

Single-end analysis uses the same distinction between observed sequence and physical extent. An adapter can reveal the far end of a short insert even when only one read is available.

## Place converted DNA

In bisulfite sequencing, an unmethylated cytosine generally appears as T after conversion and amplification. A protected cytosine can remain C. On the complementary strand the corresponding comparison involves G and A. An ordinary DNA comparison would penalize many expected changes and could preferentially retain methylated molecules.

CITLALI uses conversion-neutral comparisons when looking for placements. For the relevant strand, C and T can support the same reference cytosine, or G and A the corresponding reverse-strand observation. The library orientation limits which strand interpretations are possible. Ordinary DNA mapping uses the original alphabet without this allowance.

Conversion also makes some genomic sequences harder to distinguish. CITLALI evaluates competing locations and the agreement of the mates. A mapped fragment can still have a tie or carry little evidence for a particular position. The BAM records where sequence was placed. Methylation calling requires sufficient support for the individual bases used.

## Account for split fragments

A library molecule can join pieces from separate genomic regions. Chimeric products are a particular concern in random-primed PBAT libraries. When the evidence supports separate origins, CITLALI can place pieces independently. A read split across regions can produce a primary alignment and supplementary alignments.

Only supported sequence contributes to methylation. A split read does not establish physical continuity in the genome. For example, two pieces aligning to different chromosomes in a PBAT library can reflect library preparation. A reported split alone is insufficient evidence for a structural variant.

## Count one vote per molecule and cytosine

By default, CITLALI groups eligible fragments by genomic endpoints. A group represents one inferred original molecule. The program chooses a representative using placement confidence and base quality, marks duplicates in the BAM and uses the representative for methylation. Fragments with tied locations or unresolved endpoints can be ineligible for grouping.

For each strand-specific cytosine, the program checks the reference context and applies the read-end exclusions. It combines the remaining observations using their quality. When both mates agree, the evidence is stronger, but coverage increases by one. Conflicting observations can leave the state unresolved. These no-calls are excluded from the methylated and unmethylated totals.

For example, suppose three read pairs share endpoints and all six reads cover a CpG cytosine. A fourth pair with different endpoints covers it once. With coordinate grouping and confident calls, these data contribute two votes. If one is methylated and the other unmethylated, the estimate is 50%. Turning off grouping lets each pair contribute separately. Overlapping mates still share one vote.

## Scope and limitations

- **Read technology.** CITLALI is designed for short Illumina reads and a linear reference. PacBio and Oxford Nanopore long reads, including direct modified-base signals, are outside its scope.
- **Molecule identity.** Matching coordinates are a proxy for a common origin. Independent molecules can have the same endpoints, especially after restriction digestion or when only one end is known. Retaining every fragment can instead overcount PCR copies.
- **Genetic variation.** There is no built-in site-level SNP genotyping. A C-to-T variant can resemble conversion, and a variant can remove a reference CpG. Consider independent genotype information when interpreting differences between individuals.
- **Mapping bias.** Conversion-neutral placement reduces one source of bias. Repeats, short pieces and mixed orientations can still change which molecules are recovered. Compare depth and callable sites across groups alongside methylation estimates.
- **Chemical specificity.** A retained C reports protection under the chosen chemistry. Interpretation depends on the assay and its controls. Check [conversion and end bias](guide/results.md) before assigning a biological explanation.
