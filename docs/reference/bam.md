# BAM & Tags

`run` and `export` write a coordinate-sorted `alignments.bam` with a BAI or CSI index, chosen for the reference.

## Header

The `@PG` line records the CITLALI version (`VN`) and the command (`CL`) that wrote the BAM. `CL` contains the paths from the command line, so check it before you share a BAM publicly. It is also the only difference between BAM files written by equivalent commands. The version that mapped the fragments is in the [mapping summary](reports.md#mapping_summary).

The `@RG` line includes `SM` only if you supplied `--sample`, and `LB` only if you supplied `--library`. `PL` is included only if you supplied `--platform`, for example `--platform ILLUMINA`. The read-group ID is `citlali` unless you supplied `--rg`. The read group and the record-level `RG` tag are present even when all four options are omitted. Tools such as [bcftools mpileup](https://samtools.github.io/bcftools/bcftools.html#mpileup) use `SM` to identify samples, so use the same name across files only when they belong to the same biological sample.

The saved fragments keep these four fields, and `export` writes them again. To replace a field, give its option on `export`. Omitted options keep the saved values:

```bash
citlali export results/sample/mapping.citlali-fragments -r refs/meth -e bam --sample NAME --platform ILLUMINA -o results/renamed
```

The archive itself does not change. The reports of that export show the new sample and library names.

When writing BAM, `--rg`, `--sample`, and `--library` must use printable ASCII. Spaces are allowed. A read name is taken from the first FASTQ header token, without the initial `@` or a trailing `/1` or `/2`. For BAM it must contain 1 to 254 graphic ASCII characters, with no `@`; a bare `*` is reserved for a missing name. These BAM restrictions do not change which saved fragments can be exported to methylation files. A value given on `export` must always be printable ASCII; otherwise export stops before it reads any fragment.

If a BAM-producing run rejects a read name or read-group field, it stops before publishing a fragment archive. Correct the FASTQ names or mapping options and rerun. To write methylation coverage without BAM, use `--emit coverage`. If BAM export rejects a name or field in a saved archive, the archive is unchanged. You can still export methylation coverage from it with `--emit coverage`. To get BAM, replace a rejected read-group field on `export`. For a rejected read name, map the FASTQs again with valid names.

For [Picard ValidateSamFile](https://broadinstitute.github.io/picard/command-line-overview.html#ValidateSamFile), supply the actual sample and platform, for example `--sample NAME --platform ILLUMINA`. Leave `--platform` unset if the technology is unknown or absent from the [SAM platform list](https://github.com/samtools/hts-specs/blob/master/SAMv1.tex#L303-L307).

Single-end records have no paired, proper-pair, mate or read-number flags, no mate position or `MC` tag, and a template length of zero. Supplementary alignments of split reads retain these single-end conventions.

## Placement projection

| Fragment | Records |
| --- | --- |
| Mapped, no tie seen | One representative alignment, MAPQ 1–60 |
| Mapped, several equally good placements | One representative alignment and `ZT:i:1`. Its tied genomic sources have MAPQ 0. |
| Unmapped | Unmapped records, MAPQ 0 |

The choice of the representative is deterministic: the same input gives the same alignment.

- **Reverse strand:** SEQ is reverse-complemented and QUAL is reversed, as SAM requires.
- **Split reads:** additional pieces of a read are supplementary alignments, connected with `SA`. On a supplementary record, the first `SA` entry points to the primary alignment.
- **Soft clips:** bases outside the displayed alignment are soft-clipped. This includes unassigned bases at read ends and between genomic sources.
- **Insertions:** an insertion assigned to the displayed source uses an `I` operation. In a repeat it is [left-aligned](placement.md#position-of-an-insertion) on the reference, on either strand.
- **One mate mapped:** the unmapped mate takes the reference name and position of its mate's primary alignment, as the SAM specification recommends. A region query returns both.
- **No mate mapped:** both records have no position and come last in the file.

A mate without any base aligned to a reference position is written unmapped with its original sequence and qualities, even when the other mate is mapped. Inserted bases have no reference position and give no methylation evidence.

### Pair fields

Mate coordinates and flags come from the representative alignment.

- **Proper pair** requires one genomic source, one mapped piece per mate, and the expected mate order for the orientation.
- **TLEN** spans the outer coordinates of the two primary alignments when they are on the same contig, also for split fragments. The leftmost mate is positive and the other is negative. If both start at the same position, R1 is positive.
- **TLEN is zero** for pairs on different contigs, for a missing primary mate, and for supplementary records.

### Estimated MAPQ

Every alignment, primary or supplementary, carries the MAPQ of its own genomic source. Both mates have the same MAPQ when they belong to the same source. Each `SA` entry gives the MAPQ of the alignment it refers to.

Only competing placements that move the source count against it. A competitor is at the same locus, and does not count, if it places at least half of the aligned bases of **each mate** in the source at the same reference coordinates, on the same strand and with the same conversion. A long unique piece therefore keeps a high MAPQ when only a short piece elsewhere in the fragment is uncertain, when a clipped tail could be placed as a further source, or when a junction can shift by a few bases. The mates are judged apart. If one mate of a pair on a single source is unique but the other fits a second copy nearby, that copy counts, and both records get the low MAPQ of the source.

The coordinates of a competing placement are known only if its alignment cannot contain a gap. If the competitor or the source could have one, the piece counts as unmoved only when the same bases are aligned between the same two ends. This includes ungapped pieces with so many mismatches that two gaps would cost no more. A gapped placement of the same locus with other ends therefore still lowers the MAPQ.

A high MAPQ does not vouch for every base. Methylation calls have a [stricter rule for each base](methylation.md#confidence-of-the-placement).

The MAPQ is 0 only if the source itself ties. The tag `ZT:i:1` marks every record of a fragment with tied placements, including the records of its sources that do not tie. To select well-placed alignments, filter by MAPQ and not by `ZT`.

In the general search, two score differences determine the estimate. CITLALI uses fixed-point scores with 32 fractional bits. For a difference of `d` in these fixed-point units, CITLALI computes `(d × 4343) / (1000 × 2^32)` using integer division toward zero. This converts nats to Phred and truncates only the final result. CITLALI does not empirically calibrate MAPQ against observed error rates.

- **Source evidence.** CITLALI sums the alignment scores of the pieces belonging to this source and subtracts the [validity floor](placement.md#searching-for-candidates) once. The sum includes aligned bases outside the seeds and excludes penalties for clipping the ends of the fragment. CITLALI converts the difference to Phred and clamps it to the range 0–60. This gives the support cap for that source.
- **Competition.** When a competitor score is available, CITLALI compares the whole fragment score with the best score of a placement that moves this source. After a [limited search](placement.md#limits-of-the-search), it subtracts 10 Phred from this margin to allow for unseen competitors. The deduction never applies to the source evidence.

CITLALI takes the smaller of the support cap and the adjusted margin. If no competitor score is available, it uses the support cap alone. A tied source gets MAPQ 0. Every other mapped source gets at least 1, even if the support cap is zero or the adjusted margin is negative. The maximum drops from 60 to 19 in either of the following cases.

- A competitor remains unresolved, for example because a short repeated pattern explains the source almost as well as the reference.
- The fragment ties after a limited search and no single piece of the source covers the entire template part of either read. Other copies of a short piece may have gone unseen.

The fragment as a whole has a separate MAPQ. It uses the lowest support cap among its sources and the best competing fragment placement. A tie anywhere in the fragment gives it MAPQ 0, and an unresolved competitor for any source limits it to 19. Each BAM record still uses its own source’s MAPQ, including the limited-search rule above.

For example, a margin of 5 nats over a competitor gives 21 Phred after truncation (5 × 4.343 = 21.715). A limited search reduces this to 11. The same 5 nats above the validity floor still give 21 Phred of source evidence in either search.

The DNA [ungapped fast path](placement.md#searching-for-candidates) (Tier 1) uses the same evidence for the fragment and its single source. The support cap is the number of aligned columns after clipping, up to 60. Mismatches count, and a merged overlap counts once. Tier 1 always supplies a margin and counts as a limited search. With two complete windows, the margin is at most 10 nats, even for a sole hit. This gives at most 43 Phred before the deduction of 10, so a filter requiring MAPQ above 33 excludes all such placements.

The MAPQ is calculated during mapping and [stored in the fragment file](fragment-artifact.md#placement-and-confidence). `export` writes the saved values unchanged and reads only the current format. To apply newer MAPQ rules, map the FASTQs again.

## Duplicate marking

Fragments are grouped as duplicates if their mates have the same **unclipped 5′ ends** and orientations and, for WGBS, the same conversion strands. The unclipped end is where the first base of the read would lie if every base before the first aligned one were aligned as well: `position - offset` for a read on the forward strand, and `position + 1 + offset` for a read on the reverse strand. Copies whose 5′ ends are soft-clipped by different lengths, for example at a tail, a primer or a sequencing error, therefore stay together. The end can lie outside the contig.

For a pair with two placed mates, both ends must match. The ends come from the displayed alignment. MAPQ and [withheld methylation calls](methylation.md#when-placement-depends-on-cytosine-conversion) play no role in the comparison.

Single-end input uses the read’s own 5′ end and, if the read runs into an adapter, the resolved fragment length. Molecules that start at the same base but end at different ones, such as 72 bp and 88 bp cell-free DNA fragments, then stay separate. Reads without a resolved length, because they end inside the fragment or were trimmed beforehand, are compared only with each other. A sequencing error in the adapter can hide the length of one copy, which is then counted as a separate molecule.

A pair with only one placed mate has one known end. If a pair with two placed mates has the same end for that mate, it represents the fragment, which is marked as a duplicate whatever its base qualities are. Otherwise, fragments with the same single end form a group of their own. Fragments that lost different mates share no known end and stay separate unless a complete pair connects them. Picard MarkDuplicates and samtools markdup treat such fragments in a similar way.

In DNA mode, it does not matter which mate read which end. PCR copies both strands of a double-stranded fragment, and in a standard Y-adapter library the copies of one strand have R1 where those of the other have R2. The two ends are therefore compared by contig, position and the read’s own strand. Pairs that face each other, point away from each other or point in the same direction stay separate. Tn5-based assays such as ATAC-seq and CUT&Tag fix which end carries which adapter in each molecule. There, two pairs with the same ends but swapped mates come from different molecules, and they are still merged. In WGBS the read role and the conversion strand stay part of the comparison, so OT, OB, CTOT and CTOB molecules are never merged.

[Split fragments](placement.md) follow the same rule. Only the two outer ends are compared, each with its own contig, orientation and conversion strand. The sources and junctions between them are not, because copies can differ in how much of the junction their reads cover.

If placements tie, the fragment can still be grouped when at least one of its genomic sources does not tie, or when all [close competitors](methylation.md#confidence-of-the-placement) share a part of a source that does. Each mate then takes its end from its first base aligned in a source that is not tied, extended outward in the same way. Molecules that start in the same repeat but continue in different unique sequence therefore stay separate. If every source of a mate is tied, the displayed placement supplies its end. It is chosen in the same way for identical copies, and the other mate still has to match. If every source of the fragment is tied and none has a shared part, the duplicate status is unresolved. A DNA tie settled by the ungapped fast path has no shared part, so its duplicate status is unresolved.

Copies with a mate in a tied repeat can still be separated. A sequencing error or a search limit occasionally changes the set of tied placements of one copy, and with it the displayed one. See [known limitations](limitations.md#copies-in-a-repeat-can-stay-separate).

One fragment represents each group. It is chosen in this order:

1. A fragment with a confident source, that is, at least one genomic source with a [MAPQ](#estimated-mapq) of 20 or more, comes before one without. Only this yes-or-no property counts, not the MAPQ itself. Methylation calls are not used to rank copies.
2. The greatest sum of base qualities over the eligible template bases of the placed mates. An unplaced mate does not count, because it supports no calls.
3. The first in the input.

Without the first rule, a copy with a sequencing error at a base that separates two similar places could represent the group because its other bases have slightly better qualities. The whole group would then give no calls, and it would disappear if the BAM is filtered by MAPQ.

All records of the other fragments receive the duplicate flag, including supplementary alignments. BAM exposes duplicate status through the duplicate flag and the `ZD` tag, but does not assign a public per-group ID. The representative also supplies the [methylation calls](methylation.md#pcr-copies) of the group.

If a fragment is unmapped, or all its sources are tied without a shared part, the duplicate flag is not set and `ZD` is `unresolved`. A fragment without a matching copy has `ZD:Z:singleton`. So does a complete pair whose only copies have one placed mate, because several pairs can share that end. Every member of a resolved group, including its retained representative, has `ZD:Z:resolved_group`. To exclude duplicate copies without discarding the representative, filter on the BAM duplicate flag, not `ZD:Z:resolved_group`. Different molecules with matching keys cannot be told apart and are grouped together.

For fixed-end libraries such as RRBS or amplicons, distinct molecules can have identical ends. Use `--no-dedup` on `run dna` or `run meth` to keep every fragment separate. No BAM records are marked as duplicates; their `ZD` tag is `unresolved` because grouping was not attempted. This also keeps real PCR copies.

`export` uses the grouping policy saved by the run. To change it without remapping, use `export --dedup` to enable coordinate grouping or `export --no-dedup` to disable it. The saved artifact is unchanged.

## CITLALI-specific fields

These tags are strings (`Z`), except the integer (`i`) tag `ZT`. `RG` is a standard SAM tag. `XG` and `XR` follow Bismark; `YD` uses the [bwa-meth](https://github.com/brentp/bwa-meth/blob/master/bwameth.py) string form, which [BISCUIT accepts](https://github.com/zhou-lab/biscuit/blob/master/src/bsstrand.c).

| Tag | Presence | Value |
| --- | --- | --- |
| `ZT` | Every record | `1` if different placements of the fragment tie, otherwise `0`. A record with `1` can have a high [MAPQ](#estimated-mapq). |
| `ZD` | Every record | `singleton`, `resolved_group` or `unresolved`, for DNA and WGBS |
| `ZK` | Mapped split fragments | Displayed genomic source, such as `component=0`. Counting starts at zero, in fragment order. |
| `XG` | Mapped methylation records | Genome conversion, `CT` or `GA` |
| `XR` | Mapped methylation records | Read conversion, `CT` or `GA` |
| `YD` | Mapped methylation records | Bisulfite strand: `f` for `XG:Z:CT`, `r` for `XG:Z:GA` |
| `RG` | Every record | Read-group ID from `--rg`, or `citlali` |

Use flag `0x4` to check whether a record is unmapped and, for a paired record, flag `0x8` to check the mate. An unmapped mate may have the position of the mapped mate without being mapped itself.

`NM`, `MD`, `SA` and `MC` have their standard SAM meanings and describe the displayed alignments. `NM` and `MD` count every difference from the reference, including C/T and G/A differences caused by conversion. Only identical A, C, G and T bases count as matches; even two copies of the same ambiguous base count as a difference. `MC` is the CIGAR of the mate's primary record and is present whenever that mate is mapped.

### Conversion tags

`XG`, `XR` and `YD` describe the displayed alignment, including supplementary alignments. `YD` identifies the genome conversion strand, not the orientation of the read. DNA records and unmapped records omit all three tags.

| Strand | R1 `XG` | R1 `XR` | R2 `XG` | R2 `XR` |
| --- | --- | --- | --- | --- |
| OT | `CT` | `CT` | `CT` | `GA` |
| OB | `GA` | `CT` | `GA` | `GA` |
| CTOT | `CT` | `GA` | `CT` | `CT` |
| CTOB | `GA` | `GA` | `GA` | `CT` |

CITLALI does not write the per-read `XM` string required by the Bismark methylation extractor. Use CITLALI's [methylation outputs](methylation.md) for native molecular counts.

### Counting with an external caller

The BAM displays both mates, including their overlap. Use an external caller that handles overlapping mates, and check its MAPQ, base-quality, duplicate, supplementary-alignment, and end filters for your library. For example, [MethylDackel](https://github.com/dpryan79/MethylDackel#a-note-on-overlapping-reads) can count from a coordinate-sorted BAM and the matching indexed FASTA without double-counting overlapping mates.

External callers use their own counting rules. The BAM does not encode all of CITLALI's per-base confidence checks, methylation-only end exclusions, or masks. To recover the native counts at different ignore lengths without remapping, use `citlali export --emit coverage` or select another [native methylation output](methylation.md).
