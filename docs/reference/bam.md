# BAM & Tags

When BAM output is selected, `run` and `export` project coordinate-sorted BAM from finalized fragment records. The standard projection is `alignments.bam` with a BAI or CSI index chosen for the reference.

The `@PG` entry records the CITLALI version that wrote the BAM. The [mapping summary](reports.md#mapping_summary) records the version that mapped the fragments.

Use `--platform` on `run dna`, `run meth`, or `export` to set the read group's `PL` field. Supply the sequencing technology, for example `--platform ILLUMINA` for Illumina reads. Leave it unset if the technology is unknown or absent from the [SAM platform list](https://github.com/samtools/hts-specs/blob/master/SAMv1.tex#L303-L307). Some validators, including [HTSJDK's SamFileValidator](https://github.com/samtools/htsjdk/blob/master/src/main/java/htsjdk/samtools/SamFileValidator.java#L640-L648), require this field.

The option requires BAM output and applies to the current BAM header. Supply it again on export to reproduce that header.

## Placement projection

| Mapping state | Projection |
| --- | --- |
| Mapped without an observed tie | Deterministic representative alignment and MAPQ 1–60 |
| Mapped with distinct equal-best | Deterministic mapped representative, MAPQ 0 and `ZT:i:1` |
| Unmapped | Unmapped record with MAPQ 0 |

When only one mate is mapped, the unmapped mate takes the reference name and position of its mate's primary alignment, as the SAM specification recommends. Sorting keeps the two together and a region query returns both. When neither mate is mapped, both records have no position and come last in the file.

Reverse-strand records emit reverse-complemented SEQ and reversed QUAL as required by SAM. Additional mapped pieces from one read are supplementary and connected with `SA`. The BAM contains the deterministic representative of any equal-best placements.

Each mapped record soft-clips bases outside its displayed genomic alignment, including unassigned bases at read ends and between genomic sources. A retained insertion assigned to the displayed genomic source uses an `I` operation. Both projections calculate `NM`, `MD`, and `SA` from the displayed alignments.

In the standard projection, each mate's primary alignment carries the whole-fragment MAPQ. Supplementary alignments carry MAPQ for their selected genomic source. CITLALI [estimates MAPQ](#estimated-mapq) from the score margin over the best competing placement. Distinct equal-best fragments receive MAPQ 0 for every alignment. Each `SA` entry carries the MAPQ of the referenced alignment.

### Estimated MAPQ

The estimate starts from the score margin over the best competing placement, in Phred units. It cannot exceed the number of aligned, seed-supported positions, or the following maximum:

| Situation | Estimate |
| --- | --- |
| Complete search with a known competitor | Margin, at most 60 |
| Search stopped at a limit, with a known competitor | Margin minus 10, at most 60. A margin of 20 or more is not reduced below 20. |
| Complete search without a competitor | At most 30 |
| Search stopped at a limit, without a competitor | At most 20 |
| Another placement may compete but was not resolved | At most 19 |

The reduction of 10 allows for a competitor that a [limited search](placement.md) did not examine. It is a general rule and was not fitted to a data set. A MAPQ of 20 or more is the [threshold for CpG counting](methylation.md).

For paired input, mate coordinates and flags derive from the finalized representative alignment. The proper-pair flag requires one genomic source, one mapped piece per mate, and expected mate order for the source orientation. TLEN spans the outer reference coordinates of the two primary mates on the same contig, including split projections. The leftmost primary has positive TLEN and its mate has negative TLEN. For equal starts, R1 has positive TLEN. Intercontig pairs, missing primary mates, and supplementary records have TLEN zero.

`NM` and `MD` describe literal differences against the canonical reference, including methylation-equivalent C/T or G/A differences.

## Duplicate marking

DNA and WGBS runs group fragments by their template 5′ endpoints, orientations and WGBS chemistry, independently of MAPQ. The endpoints must agree across the best placements. Export recomputes groups from the saved fragment evidence using the stored grouping policy.

For chimeras, the genomic sources must agree in fragment order. At each junction, CITLALI compares the correspondence between the read and reference on both sides.

- When a mate spans the junction, the cut can fall anywhere between the nearest aligned bases. All members of a group must share at least one possible cut at each observed junction. A shift that preserves the read-to-reference correspondence can therefore leave the group unchanged.
- When neither mate spans the junction, both reference boundaries facing the junction must agree exactly.

Within a set of matching sources and correspondences, CITLALI orders candidates by the upper bounds of the cuts, then by the lower bounds, in fragment order. It groups compatible candidates in that order. With multiple observed junctions it checks the remaining candidates before closing a group, even if an intervening candidate belongs to a different group. Distinct molecules with indistinguishable endpoints and junctions can still be grouped together.

The representative has the greatest summed eligible template Phred evidence, with the lowest fragment ordinal resolving ties. Other members receive the duplicate flag on all records, including supplementary alignments. A fragment without a complete identity has unresolved duplicate status and its duplicate flag is clear.

For artifacts with grouping set to `none`, export leaves duplicate status unresolved. Eligible individual WGBS fragments contribute methylation coverage. For complete coordinate groups, the selected BAM representative also supplies the group's native methylation evidence. [Molecular counting rules](methylation.md)

## CITLALI-specific fields

CITLALI-specific fields below are SAM/BAM string (`Z`) values except the integer (`i`) tie flag `ZT`. `RG` is a standard SAM tag used by CITLALI. `XG` and `XR` follow Bismark.

| Tag | Presence | Current value |
| --- | --- | --- |
| `ZC` | Every projected record | Mapping state `mapped` or `unmapped` |
| `ZT` | Every projected record | `1` for distinct equal-best identities, otherwise `0` |
| `ZY` | Every projected record | Chemistry summary such as `unresolved=0;tuples=c2t+g2a`. The unresolved flag is `0` or `1`. The chemistry list uses `+` between resolved values, or `none` when empty. |
| `ZP` | Every projected record | Source provenance as `source=<source_id>` |
| `ZD` | Every projected record | `singleton`, `resolved_group`, or `unresolved` in either analysis mode |
| `ZM` | Every projected record | Lowercase SHA-256 digest of the complete group identity under the CITLALI domain prefix, or `unavailable` |
| `ZK` | Mapped multi-source projections | Selected component, such as `component=0`. The zero-based index follows the ordered selected placement. |
| `ZE` | Quantification projection when an original mate origin disappears | `component` (see [Quantification projection](#quantification-projection)) |
| `XG` | Mapped methylation records | Genome conversion `CT` or `GA` (see [Conversion tags](#conversion-tags)) |
| `XR` | Mapped methylation records | Read conversion `CT` or `GA` |
| `RG` | Every projected record | Explicit read-group ID or generated `citlali-source-<source_id>` |

`NM`, `MD`, `SA`, and `MC` are emitted when applicable with their standard SAM meanings. `MC` is the CIGAR of the mate's primary record and is present whenever that mate is mapped.

The `@PG` header line records the CITLALI version (`VN`) and the command that wrote the file (`CL`). `CL` contains the paths given on the command line, so check it before sharing a BAM file publicly. It is also the only difference between BAM files written by equivalent commands.

A query-only mate is emitted unmapped with its raw SEQ/QUAL, even when the fragment has a mapped anchor in the other mate. Query-only insertions create no mapped position, reference correspondence or methylation evidence. The molecule key remains unavailable when the required physical endpoint is not established.

### Conversion tags

In both projections, mapped methylation records carry Bismark-compatible `XG:Z` (genome conversion) and `XR:Z` (read conversion) from the displayed component. For R1, the `(XG, XR)` values are `(CT, CT)` for OT, `(GA, CT)` for OB, `(CT, GA)` for CTOT, and `(GA, GA)` for CTOB. R2 has its mate’s XG and the opposite XR. DNA records and unmapped records omit these fields.

## Quantification projection

`citlali export --projection quantification` writes `quantification.bam` and its coordinate index when BAM output is selected. A shared aligned physical nucleotide is represented in one mate's CIGAR. The representative fragment correspondence identifies the paired observations of a shared nucleotide, including insertions.

For partial overlap, R1 retains the shared sequence when R2 has a separate aligned 5′ end. If only R1 has a separate aligned 5′ end, R2 retains the overlap. When both 5′ ends lie in the overlap, the preferred cut is the midpoint of the shared aligned span in R1 coordinates. For both partial and complete overlaps, the exporter moves the cut as little as possible to keep insertions and deletions with both aligned flanks in one mate. If the 5′ endpoints preclude retaining every indel in one mate, it selects the cut that retains the most complete indels. Each mate retains its 5′ part and soft-clips the redundant 3′ part. If the only aligned physical base is shared, R1 retains it and R2 is emitted unmapped. A deletion contributes to the CIGAR when the retained piece spans its flanks.

Both mates keep their original sequence, read identity and orientation. An agreeing pair of observations contributes the greater Phred quality to the retained copy. A disagreement contributes quality zero with the retained base unchanged. Aligned technical observations also receive quality zero. An extractor with a positive minimum base quality excludes those positions. Soft-clipped observations retain their original qualities. Mate coordinates, TLEN, NM, MD, SA, MC and the coordinate index describe the exported pieces. The original pair geometry and molecule grouping determine proper-pair and duplicate eligibility.

The exporter preserves each raw primary component and its strand-specific 5′ alignment coordinate when that origin survives clipping. If only another piece of the same component survives, it selects that component before considering other components. If an original mate origin disappears, both mapped primaries carry `ZE:Z:component`. Their MAPQ and the MAPQ in each corresponding SA entry then refer to the component actually displayed. A placement tie retains MAPQ 0.

Both BAM projections omit the per-read `XM` methylation string required by the Bismark methylation extractor. For molecular counts, use CITLALI’s [CpG coverage](methylation.md) from `run meth` or `export --emit coverage`.
