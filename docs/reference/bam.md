# BAM & Tags

`run` and `export` write a coordinate-sorted `alignments.bam` with a BAI or CSI index, chosen for the reference. For external base-counting tools, `export` can write the [quantification projection](#quantification-projection) instead.

## Header

The `@PG` line records the CITLALI version (`VN`) and the command (`CL`) that wrote the BAM. `CL` contains the paths from the command line, so check it before you share a BAM publicly. It is also the only difference between BAM files written by equivalent commands. The version that mapped the fragments is in the [mapping summary](reports.md#mapping_summary).

The `@RG` line includes `SM` only if you supplied `--sample`, and `LB` only if you supplied `--library`. Each name is preserved when you export the saved fragments. The read group and the record-level `RG` tag are present even when both names are omitted. Tools such as [bcftools mpileup](https://samtools.github.io/bcftools/bcftools.html#mpileup) use `SM` to identify samples, so use the same name across files only when they belong to the same biological sample.

When writing BAM, `--rg`, `--sample`, and `--library` must use printable ASCII. Spaces are allowed. A read name is taken from the first FASTQ header token, without the initial `@` or a trailing `/1` or `/2`. For BAM it must contain 1 to 254 graphic ASCII characters, with no `@`; a bare `*` is reserved for a missing name. These BAM restrictions do not change which saved fragments can be exported to methylation files.

If a BAM-producing run rejects a read name or read-group field, it stops before publishing a fragment archive. Correct the FASTQ names or mapping options and rerun. To write methylation coverage without BAM, use `--emit coverage`. If BAM export rejects a name or field in a saved archive, the archive is unchanged. You can still export methylation coverage from it with `--emit coverage`. To get BAM, map the FASTQs again with valid names and read-group fields. `--rg`, `--sample`, and `--library` are mapping options, not export options.

`--platform` sets the read group's `PL` field, for example `--platform ILLUMINA`. For [Picard ValidateSamFile](https://broadinstitute.github.io/picard/command-line-overview.html#ValidateSamFile), supply the actual sample and platform when mapping, for example `--sample NAME --platform ILLUMINA`. Leave it unset if the technology is unknown or absent from the [SAM platform list](https://github.com/samtools/hts-specs/blob/master/SAMv1.tex#L303-L307). The option requires BAM output. Give it again on `export`, because it applies only to the BAM being written.

Single-end records have no paired, proper-pair, mate or read-number flags, no mate position or `MC` tag, and a template length of zero. Supplementary alignments of split reads retain these single-end conventions.

## Placement projection

| Fragment | Records |
| --- | --- |
| Mapped, no tie seen | One representative alignment, MAPQ 1–60 |
| Mapped, several equally good placements | One representative alignment, MAPQ 0 and `ZT:i:1` |
| Unmapped | Unmapped records, MAPQ 0 |

The choice of the representative is deterministic: the same input gives the same alignment.

- **Reverse strand:** SEQ is reverse-complemented and QUAL is reversed, as SAM requires.
- **Split reads:** additional pieces of a read are supplementary alignments, connected with `SA`. On a supplementary record, the first `SA` entry points to the primary alignment.
- **Soft clips:** bases outside the displayed alignment are soft-clipped. This includes unassigned bases at read ends and between genomic sources.
- **Insertions:** an insertion assigned to the displayed source uses an `I` operation.
- **One mate mapped:** the unmapped mate takes the reference name and position of its mate's primary alignment, as the SAM specification recommends. A region query returns both.
- **No mate mapped:** both records have no position and come last in the file.

A mate without any base aligned to a reference position is written unmapped with its original sequence and qualities, even when the other mate is mapped. Inserted bases have no reference position and give no methylation evidence.

### Pair fields

Mate coordinates and flags come from the representative alignment.

- **Proper pair** requires one genomic source, one mapped piece per mate, and the expected mate order for the orientation.
- **TLEN** spans the outer coordinates of the two primary alignments when they are on the same contig, also for split fragments. The leftmost mate is positive and the other is negative. If both start at the same position, R1 is positive.
- **TLEN is zero** for pairs on different contigs, for a missing primary mate, and for supplementary records.

### Estimated MAPQ

A primary alignment carries the MAPQ of the whole fragment. A supplementary alignment carries the MAPQ of its own genomic source. Each `SA` entry gives the MAPQ of the alignment it refers to. If placements tie, every alignment has MAPQ 0.

The estimate starts from the score margin over the best competing placement, in Phred units. When no competitor score is available, it starts from the number of aligned, seed-supported positions instead. The estimate cannot exceed that support or any applicable cap:

| Situation | Estimate |
| --- | --- |
| Complete search with a known competitor | Margin, at most 60 |
| Search stopped at a limit, with a known competitor | Margin minus 10, at most 60 |
| Complete search without a competitor | At most 30 |
| Search stopped at a limit, without a competitor | At most 20 |
| Another placement may compete but was not resolved | As above, and at most 19 |

The reduction of 10 allows for a competitor that a [limited search](placement.md#limits-of-the-search) did not examine. It is a general rule and was not fitted to a data set. It also applies at MAPQ 20, the usual [threshold for methylation counting](methylation.md#confidence-of-the-placement). A single substitution at a high-quality base gives a margin of about 21.7. It can therefore reach MAPQ 20 only after a complete search. After a limited search, the margin must be at least 30.

## Duplicate marking

Fragments are grouped as duplicates if they have the same mapped template 5′ ends and orientations and, for WGBS, the same conversion strand. [Chimeric fragments](#chimeric-fragments) must also agree on their sources and junctions. Paired-end input requires both reads’ 5′ ends. Single-end input uses only the read’s own 5′ end, even if an adapter reveals the fragment length. MAPQ plays no role. A tie between distinct placement identities makes duplicate status unresolved before the endpoints are checked. For other mapped fragments, each required endpoint must be supported by all optimal alignments.

One fragment represents each group: the one with the greatest sum of base qualities over its eligible template bases. In a tie, the first in the input is used. All records of the other fragments receive the duplicate flag, including supplementary alignments. BAM exposes duplicate status through the duplicate flag and the `ZD` tag, but does not assign a public per-group ID. The representative also supplies the [methylation calls](methylation.md#pcr-copies) of the group.

If the identity of a fragment is incomplete, for example because one mate’s required 5′ end is unresolved, the duplicate flag is not set and `ZD` is `unresolved`. A fragment with a complete key and no matching copy has `ZD:Z:singleton`. Every member of a resolved group, including its retained representative, has `ZD:Z:resolved_group`. To exclude duplicate copies without discarding the representative, filter on the BAM duplicate flag, not `ZD:Z:resolved_group`. Different molecules with matching keys cannot be told apart and are grouped together.

For fixed-end libraries such as RRBS or amplicons, distinct molecules can have identical ends. Use `--no-dedup` on `run dna` or `run meth` to keep every fragment separate. No BAM records are marked as duplicates; their `ZD` tag is `unresolved` because grouping was not attempted. This also keeps real PCR copies.

`export` uses the grouping policy saved by the run. To change it without remapping, use `export --dedup` to enable coordinate grouping or `export --no-dedup` to disable it. The saved artifact is unchanged.

### Chimeric fragments

The genomic sources must agree, in fragment order. Each junction is then compared.

- **A mate spans the junction:** the cut can lie anywhere between the nearest aligned bases. All members of a group must share at least one possible cut at each such junction. A shift that keeps the same base-to-reference matches can therefore leave the group unchanged.
- **No mate spans the junction:** both reference boundaries that face the junction must agree exactly.

Fragments with matching sources are ordered by the upper bounds of their cuts, then by the lower bounds, in fragment order. Compatible fragments are grouped in that order. With several observed junctions, all remaining candidates are checked before a group closes, even if a fragment in between belongs to another group.

## CITLALI-specific fields

These tags are strings (`Z`), except the integer (`i`) tag `ZT`. `RG` is a standard SAM tag. `XG` and `XR` follow Bismark; `YD` follows [BISCUIT](https://huishenlab.github.io/biscuit/docs/alignment/understand_bam.html).

| Tag | Presence | Value |
| --- | --- | --- |
| `ZC` | Every record | `mapped` or `unmapped` |
| `ZT` | Every record | `1` if different placements tie, otherwise `0` |
| `ZY` | Every record | Conversion summary, such as `unresolved=0;tuples=c2t+g2a`. The unresolved flag is `0` or `1`. The list joins resolved values with `+`, or is `none`. |
| `ZD` | Every record | `singleton`, `resolved_group` or `unresolved`, for DNA and WGBS |
| `ZK` | Mapped split fragments | Displayed genomic source, such as `component=0`. Counting starts at zero, in fragment order. |
| `ZE` | Quantification projection, when a mate loses its original primary piece | `component` (see [below](#mapq-and-primary-pieces)) |
| `XG` | Mapped methylation records | Genome conversion, `CT` or `GA` |
| `XR` | Mapped methylation records | Read conversion, `CT` or `GA` |
| `YD` | Mapped methylation records | Bisulfite strand: `f` for `XG:Z:CT`, `r` for `XG:Z:GA` |
| `RG` | Every record | Read-group ID from `--rg`, or `citlali` |

`NM`, `MD`, `SA` and `MC` have their standard SAM meanings and describe the displayed alignments. `NM` and `MD` count every difference from the reference, including C/T and G/A differences caused by conversion. Only identical A, C, G and T bases count as matches; even two copies of the same ambiguous base count as a difference. `MC` is the CIGAR of the mate's primary record and is present whenever that mate is mapped.

### Conversion tags

In both BAM projections, `XG`, `XR` and `YD` describe the displayed alignment, including supplementary alignments. `YD` identifies the genome conversion strand, not the orientation of the read. DNA records and unmapped records omit all three tags.

| Strand | R1 `XG` | R1 `XR` | R2 `XG` | R2 `XR` |
| --- | --- | --- | --- | --- |
| OT | `CT` | `CT` | `CT` | `GA` |
| OB | `GA` | `CT` | `GA` | `GA` |
| CTOT | `CT` | `GA` | `CT` | `CT` |
| CTOB | `GA` | `GA` | `GA` | `CT` |

Neither projection has the per-read `XM` string that the Bismark methylation extractor needs. For molecular counts, use CITLALI's [methylation outputs](methylation.md).

## Quantification projection

`citlali export --projection quantification` writes `quantification.bam` and its index. Each base that both mates cover is aligned in only one of them, so an external tool does not count it twice.

### Which mate keeps the overlap

Each mate keeps its 5′ part, and the redundant 3′ part is soft-clipped.

| Overlap | Kept by |
| --- | --- |
| R2 has a separate aligned 5′ end | R1 |
| Only R1 has a separate aligned 5′ end | R2 |
| Both 5′ ends lie in the overlap | Split at the midpoint of the shared aligned span, in R1 coordinates |
| The only aligned base is shared | R1; R2 is written unmapped |

The cut moves as little as possible to keep each insertion or deletion, with both aligned flanks, in one mate. If that is impossible for all of them, the cut keeps the most complete ones. A deletion is in the CIGAR when the kept piece spans both flanks. Shared inserted bases are treated like other shared bases.

### Base qualities

Both mates keep their original sequence, name and orientation.

- **The mates agree:** the kept base has the higher of the two qualities.
- **The mates disagree:** the kept base is unchanged and has quality zero.
- **Aligned technical bases** have quality zero.
- **Soft-clipped bases** keep their original qualities.

Set a positive minimum base quality in the external tool to skip the bases with quality zero.

### MAPQ and primary pieces

Coordinates, TLEN, `NM`, `MD`, `SA`, `MC` and the index describe the clipped alignments. The proper-pair flag also requires that the original pair was proper. Duplicate flags are the same as in the standard BAM.

A mate keeps its original primary source and 5′ alignment coordinate when they survive clipping. If only another piece of the same source survives, that piece becomes primary. Other sources come last. If a mate loses its original primary piece, both mapped primaries carry `ZE:Z:component`. Their MAPQ, also in `SA`, then refers to the genomic source that is displayed. Ties keep MAPQ 0.
