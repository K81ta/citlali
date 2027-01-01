# How CITLALI works

CITLALI treats a read pair as two observations of a physical DNA fragment. Placement asks where that fragment came from. Methylation analysis then asks what the original bases reveal about each cytosine. Keeping those questions separate matters because conversion changes the sequence used for alignment.

## Reconstruct the fragment

A DNA insert can be shorter than one read, long enough for partial overlap, or long enough to leave an unsequenced gap. CITLALI examines the reads for adapter sequence and agreement between mates in opposite orientations. This helps identify the template sequence and, when the evidence allows, its physical length.

For a short insert, the sequence after the fragment boundary is excluded from the genomic evidence. In an overlap, both observations retain their original base qualities and read positions. When the reads do not meet, the length of the intervening DNA is unknown. Its possible extent constrains where the two ends can lie. The unobserved interval contributes no sequence score, deletion penalty or methylation calls.

After the requested end trims, CITLALI excludes runs of `N` with Phred quality 0 at either boundary of the observed sequence. All candidate placements use those same boundaries. An instrument no-call at the end therefore cannot favor one proposed fragment length over another by changing the clipping penalty. The original cycles remain available for read QC.

Single-end analysis uses the same distinction between observed sequence and physical extent. An adapter can reveal the far end of a short insert even when only one read is available.

## Place converted DNA

In bisulfite sequencing, an unmethylated cytosine generally appears as T after conversion and amplification. A protected cytosine can remain C. On the complementary strand the corresponding comparison involves G and A. An ordinary DNA comparison would penalize many expected changes and could preferentially retain methylated molecules.

CITLALI uses conversion-neutral comparisons when looking for placements. For the relevant strand, C and T can support the same reference cytosine, or G and A the corresponding reverse-strand observation. The library orientation limits which strand interpretations are possible. Ordinary DNA mapping uses the original alphabet without this allowance. A partial IUPAC call in a DNA read can support any of the bases it represents during scoring. For example, `R` supports A or G in both gapped and ungapped alignments. Exact DNA search keys require unambiguous bases.

In non-directional mode the original conversion is unknown. Each candidate uses one conversion in fragment order, including across a change of genomic origin. A change of reference strand can therefore change the comparison on the reference. Choose the known library direction when possible. Switching a C to a T in the input can affect the competing interpretation, even when both bases are equivalent under the true conversion.

## Find and compare fragment placements

CITLALI selects short sequence keys across the observed parts of the fragment. The index gives the ordered positions of each key. An isolated key can occur at many copies of a repeat. Two keys from opposite ends may fit together at just one copy.

The mapper considers key frequency and base quality across the fragment. It matches lists of positions on the same contig using the allowed orientation and distance between the ends. A key from either end can identify a range of positions to examine for the other. An overlap inferred from the reads can also be checked against placements with a different physical length.

Before limiting the number of placements to verify, the mapper considers nearby partners and partners from a different genomic region. It charges for a change of origin in both candidate selection and final scoring. The two ends of a proposal compete together for space. The mapper reassesses partners using the measured sequence matches before allocating the more expensive gapped alignments.

A single sequencing error can affect several overlapping keys. When a converted sequence has many possible placements, the mapper favors rare, high-quality keys and keeps taking keys until three cover mutually disjoint parts of the sequence. If it cannot find three, it keeps the available keys. It does this separately for each orientation and each representation of the observed sequence. Two substitutions can disrupt at most two of the three disjoint keys. The search still has a finite budget for examining the positions of each key.

For frequent keys, the mapper searches compatible windows directly and samples positions across long lists. It can also check copies against the entire observed sequence, using up to two disjoint keys per representation and orientation. Exact matches and matches with one or two substitutions have separate allowances. These candidates enter the same fragment comparison. Sampling is deterministic.

A short fragment may have no usable key at its true location. In a long repeat the search may miss the correct copy even when a key matches there. If no part of the fragment supplies any matching index key, the fragment remains unmapped. This also applies to very short DNA sequences on small references.

For a non-directional library, each possible original conversion has its own search budget from key lookup through fragment assembly. Both ends compete together within each search. The mapper then compares the measured fragment placements from both searches. A repetitive key under one conversion cannot use up the alignment slots for the other conversion.

The mapper scores the original observations along the proposed fragment path. Both measurements in an overlap inform the score. A shared sequence variant or gap is charged once. When prioritizing candidates for gapped alignment, the mapper considers both the whole fragment and how much sequence each candidate can explain from either end. In directional and PBAT libraries a close ungapped match can skip this step. This saves work but can miss a small insertion, deletion or an alternative alignment near the end of a read.

The mapper uses the best fragment score measured so far to decide which alignment paths to reconstruct and combine. For a path covering just one end, it assumes the mate could match perfectly and the pair could recover the penalty for clipping at the inner edge. Where the reads overlap, it accounts for both observations. Discarding a weak path can remove the starting point for a local split alignment or change the order in which the mapper searches a limited number of nearby regions for the mate.

## Interpret placement confidence

The search is heuristic. The mapper can skip positions in long lists and limit how many paths it aligns. MAPQ describes support for the selected placement relative to alternatives actually evaluated. An unvisited position supplies no competing score. A high MAPQ can still accompany a missed alternative, especially in repeated sequence. Changing the order of contigs in a reference can change which copies of a frequent key are sampled.

The score difference to the best competing placement is measured in half a natural-log unit per point. The mapper multiplies this difference by approximately 2.17 to estimate MAPQ, with a ceiling of 60 and a further limit from the number of aligned physical columns. A tie between distinct placements gives zero. Without an observed competitor the support ceiling applies. These heuristic estimates can overstate confidence, particularly for short or split fragments.

Non-directional mapping also checks how well the selected fragment distinguishes the two conversions. It compares their losses only where the original observations have a fixed correspondence to the reference. Overlapping observations contribute a joint loss. If these columns favor the opposite conversion or give a tie, the fragment remains unmapped. A positive difference limits MAPQ, and methylation requires a difference of at least six points.

The mapper compares the winning fragment with every evaluated competitor fewer than six points behind it. It checks where the same original read cycles agree on a reference position, orientation and conversion. The outermost agreements bound the reported alignment for each piece. An end can remain mapped when its mate has several plausible locations. A disputed piece needs at least 12 aligned physical columns inside its supported span. If no piece qualifies, the fragment remains unmapped.

Methylation requires at least 20 aligned physical columns in the reported piece. Each cytosine must itself pass the agreement check. A disputed base inside the span can therefore appear in the BAM while contributing no methylation call. Applying a uniform MAPQ threshold to the BAM can give different counts.

## Account for split fragments

A library molecule can join pieces from separate genomic regions. Chimeric products are a particular concern in random-primed PBAT libraries. A placement with several origins competes with continuous placements of the same fragment. A read split across regions can produce a primary alignment and supplementary alignments.

For a change of origin between separated ends, the score accounts for the number of possible positions on both strands relative to the allowed range of mate positions. A junction inside observed sequence must also explain where the alignment breaks. Both cases require a minimum amount of evidence for the second origin. This distinction applies across libraries.

Only supported sequence contributes to methylation. A split read does not establish physical continuity in the genome. For example, two pieces aligning to different chromosomes in a PBAT library can reflect library preparation. A reported split alone is insufficient evidence for a structural variant.

## Count each molecule once per cytosine

By default, CITLALI groups eligible fragments by genomic endpoints. A group represents one inferred original molecule. The program chooses a representative using placement confidence and base quality, marks duplicates in the BAM and uses the representative for methylation. Fragments with tied locations or unresolved endpoints can be ineligible for grouping.

For each strand-specific cytosine, the program checks the reference context and applies the read-end exclusions. It combines the remaining observations using their quality. When both mates agree, the evidence is stronger, but coverage increases by one. Conflicting observations can leave the state unresolved. These no-calls are excluded from the methylated and unmethylated totals.

For example, suppose three read pairs share endpoints and all six reads cover a CpG cytosine. A fourth pair with different endpoints covers it once. With coordinate grouping and confident calls, these data contribute two observations. If one is methylated and the other unmethylated, the estimate is 50%. Turning off grouping lets each pair contribute separately. Overlapping mates still contribute at most one observation per cytosine.

## Evaluate retention after choosing a representative

The caller combines repeated observations at the same reference position and cytosine strand before counting retained (M) and converted (U) calls. Stronger evidence can resolve a disagreement. Withheld or uncertain positions, excluded read ends, unresolved contexts and no-calls contribute neither M nor U to the retention test. All eligible pieces of a split representative contribute, including pieces on different contigs.

For the chosen context, let N = M + U. A minimum of k retained calls and a rate of a/b require N > 0, M ≥ k and M × b ≥ N × a. CITLALI compares integer products without rounding. With the default thresholds, 5 of 10 qualifies and 5 of 11 does not. The fixed CH and CpY indicators are recorded before applying any custom rule.

With filtering enabled, a failing representative loses all methylation calls, including CpG calls, before writing any methylation product. Its duplicate copies remain duplicates. With `--no-dedup`, each mapped fragment is evaluated independently. The filter leaves placement, duplicate selection, the saved archive and raw-cycle M-bias unchanged.

## Scope and limitations

- **Read technology.** CITLALI is designed for short Illumina reads and a linear reference. PacBio and Oxford Nanopore long reads, including direct modified-base signals, are outside its scope.
- **Length of the observed sequence.** For a continuous span longer than 384 bases, the mapper checks successive tiles at the same offset from the reference. It cannot place an internal gap or a change of origin within that span. This limit applies to an individual observed span, including a reconstructed overlap. The unsequenced interval between separated reads does not count toward it.
- **Molecule identity.** Matching coordinates are a proxy for a common origin. Independent molecules can have the same endpoints, especially after restriction digestion or when only one end is known. Retaining every fragment can instead overcount PCR copies.
- **Genetic variation.** There is no built-in site-level SNP genotyping. A C-to-T variant can resemble conversion, and a variant can remove a reference CpG. Consider independent genotype information when interpreting differences between individuals.
- **Mapping bias.** Conversion-neutral placement reduces one source of bias. Repeats, short pieces and mixed orientations can still change which molecules are recovered. Compare depth and callable sites across groups alongside methylation estimates.
- **Chemical specificity.** A retained C reports protection under the chosen chemistry. Interpretation depends on the assay and its controls. Check [conversion and end bias](guide/results.md) before assigning a biological explanation.
