# Methylation outputs

This page helps you choose a file, describes the columns of each file, and then gives the counting rules.

## Choose a file

Select files with `-e` / `--emit` on `run meth` or on `export` of a methylation run.

| You want | Select | File |
| --- | --- | --- |
| Counts for each covered CpG cytosine (default) | `coverage` | [`methylation.cov.gz`](#cpg-coverage) |
| One row per CpG, both strands summed | `merged-coverage` | [`methylation.merged_CpG.cov.gz`](#strand-merged-coverage) |
| Reference CpGs including uncovered sites, for tools such as bsseq | `cpg-report` | [`methylation.CpG_report.txt.gz`](#cpg-report) |
| Covered cytosines in CG, CHG and CHH | `cx-report` | [`methylation.CX_report.txt.gz`](#cx-report) |
| CpG patterns of single molecules, for wgbstools | `pat` | [`methylation.pat.gz`](#molecular-cpg-patterns) and its index |
| Final CpG calls by physical fragment length | `fragment-length-methylation` (export only) | [`methylation.fragment-length.tsv`](#cpg-calls-by-fragment-length) |

All files count **molecules**, not reads. They follow the same [counting rules](#counting-rules). No file applies a minimum depth. The [JSON report](reports.md#methylation_details) gives totals for CG, CHG, CHH and unresolved contexts.

## CpG coverage

`methylation.cov.gz` has six columns and no header. The layout and coordinates match the default Bismark coverage file.

| Column | Meaning |
| --- | --- |
| 1 | Chromosome |
| 2 | 1-based start |
| 3 | 1-based end, equal to the start |
| 4 | Methylation percentage |
| 5 | Methylated molecule count |
| 6 | Unmethylated molecule count |

- Each row is one cytosine. The two cytosines of a CpG are on opposite strands and have separate, adjacent rows.
- C2T calls use the position of the reference C. G2A calls use the position of the reference G.
- A cytosine collects calls from both fragment placement directions.
- A row needs at least one methylated or unmethylated call. A NoCall adds nothing to the counts or to the percentage.
- If no site has a call, the file is empty after decompression.

## Strand-merged coverage

`methylation.merged_CpG.cov.gz` has one row per covered CpG. The six columns are the same, but the start is the C and the end is the G of the CpG on the forward strand. The counts are summed over both strands, and the percentage is calculated from the sums.

This matches the file from Bismark's `coverage2cytosine --merge_CpGs`, except that Bismark leaves out a CpG that ends a contig.

Merging assumes that both strands have the same methylation. Keep the strands separate to study hemimethylation or to look for a C/T variant, which affects only one strand.

## CpG report

`methylation.CpG_report.txt.gz` uses the layout of Bismark's `coverage2cytosine` report. It has no header.

| Column | Meaning |
| --- | --- |
| 1 | Chromosome |
| 2 | 1-based position |
| 3 | Strand of the cytosine |
| 4 | Methylated molecule count |
| 5 | Unmethylated molecule count |
| 6 | Context, always `CG` |
| 7 | Trinucleotide on that strand, such as `CGT` |

The report lists CpGs in reference order, with separate rows for each strand. Uncovered cytosines have zero counts. Counts for covered cytosines match `methylation.cov.gz`. A human genome gives nearly 60 million rows.

Both cytosine reports omit rows whose trinucleotide would cross a contig boundary. They also omit a reverse-strand cytosine at the last base of a contig. A CpG that starts a contig therefore loses its reverse row, and one that ends a contig loses both rows. These omissions do not affect `methylation.cov.gz` or the [coverage denominator](reports.md#methylation_details).

In both reports, column 7 uses the IUPAC complement on the reverse strand. For example, at position 3 of `RCGT`, the reverse trinucleotide is `CGY`. [Bismark 3.6.0](https://github.com/FelixKrueger/Bismark/blob/bismark-rust-v3.6.0/rust/bismark/src/coverage2cytosine/report.rs#L133-L146) leaves ambiguity codes unchanged and gives `CGR` here. This difference affects only the annotation.

## CX report

`methylation.CX_report.txt.gz` uses the same seven columns and contig-end rules as the [CpG report](#cpg-report). It lists covered cytosines in the `CG`, `CHG` and `CHH` contexts separately by strand.

Like Bismark with `--coverage_threshold 1`, the CX report requires at least one methylated or unmethylated call. CITLALI also omits unresolved contexts. For example, `CNG` yields no row, while `CGN` is reported as `CG`.

## Molecular CpG patterns

`methylation.pat.gz` has a Tabix CSI index, `methylation.pat.gz.csi`. It follows the [wgbstools PAT layout](https://github.com/nloyfer/wgbs_tools/blob/6f24bed05ea3d5f0a2121a50e1abee2bf35edf9d/docs/pat_format.md).

| Column | Meaning |
| --- | --- |
| 1 | Contig |
| 2 | Number of the first called CpG in the pattern |
| 3 | Pattern: `C` methylated, `T` unmethylated, `.` unknown, unobserved or excluded |
| 4 | Number of molecules with this pattern |

**CpG numbers are not base-pair coordinates.** They start at 1 and count the CpGs of the whole reference, in contig order and forward coordinate order. The index uses the number of the first CpG, as in wgbstools.

- Each eligible molecule contributes at most one pattern. Both mates of a paired-end fragment use the same conversion, and their evidence is combined before calling. Reverse-strand calls use the forward cytosine's CpG number.
- A single-end or paired-end fragment must map to one genomic source with no tie between distinct best placements. Calls shared by all tied placements can contribute to site counts, but the fragment produces no PAT row. Split fragments can also contribute to site counts and are ineligible for PAT.
- A pattern starts and ends with a called CpG. Excluded, uncalled or unobserved CpGs between them are dots.
- A fragment without a called CpG has no pattern.
- A pattern longer than 4,096 CpGs from its first call to its last is omitted, not cut. Dots between calls count toward the limit; uncalled positions outside them do not. The report counts these omissions.

### Using PAT with wgbstools

Use the same FASTA for both tools. A reference prepared with the methylation indexes includes `reference/cpg-dictionary.tsv`, with one row per FASTA contig in input order. Its columns are contig name, CpG count and the 1-based ordinal of the first CpG. A contig with no CpGs has count `0` and first ordinal `.`; it occupies no ordinals.

[The wgbstools initializer](https://github.com/nloyfer/wgbs_tools/blob/6f24bed05ea3d5f0a2121a50e1abee2bf35edf9d/src/python/init_genome.py#L111-L161) writes the contig names and counts to `CpG.chrome.size`. Its `--no_sort` retains FASTA order **only among supported names**. For example, if `chr1` contains three CpGs and a scaffold between `chr1` and `chr2` contains one, the first CpG on `chr2` is number 5 in CITLALI but number 4 if wgbstools drops the scaffold.

Compare the dictionaries **before converting PAT**. Set `CITLALI_REF` to the prepared reference directory and `WGBS_REF` to the `references/my_reference` directory printed by wgbstools. Do not sort either table.

```bash
wgbstools init_genome my_reference --fasta_path reference.fa --no_sort --no_default
awk 'NR > 1 {print $1 "\t" $2}' "$CITLALI_REF/reference/cpg-dictionary.tsv" > citlali-cpg-counts.tsv
head -n "$(wc -l < "$WGBS_REF/CpG.chrome.size")" citlali-cpg-counts.tsv |
    diff -u "$WGBS_REF/CpG.chrome.size" -
```

An empty diff means the wgbstools contigs match the start of the CITLALI dictionary in order and CpG count. Extra contigs after that matching prefix do not shift any retained CpG ordinal. For `pat2beta`, those trailing contigs are left out of the beta file; no new CITLALI reference or PAT is needed. This check requires the same FASTA, since counts alone do not prove that CpGs occur at the same positions in different FASTAs.

If the prefix differs, check the omitted contigs and the order before converting. An omitted contig with CpGs before a retained contig shifts later ordinals; deleting its PAT rows does not renumber those later sites. Use a downstream dictionary that retains the full reference, or prepare both tools from the same filtered FASTA and regenerate PAT. If an older prepared reference lacks the TSV, run `prepare` on the same FASTA in a new output directory to obtain it.

```bash
wgbstools view --genome my_reference methylation.pat.gz
wgbstools pat2beta --genome my_reference methylation.pat.gz
```

See [wgbstools' reference setup](https://github.com/nloyfer/wgbs_tools/blob/master/docs/init_genome_ref_wgbs.md). Its [beta format](https://github.com/nloyfer/wgbs_tools/blob/master/docs/beta_format.md) holds methylated and covered counts per site, not patterns.

### Querying overlapping patterns

Use a matching CpG dictionary for the queried contigs. The CSI index records only pattern starts, so a query can miss a pattern that starts upstream and extends into the requested interval. In wgbstools revision `6f24bed`, the search range depends on the query.

- [`view -r` and `view -s`](https://github.com/nloyfer/wgbs_tools/blob/6f24bed05ea3d5f0a2121a50e1abee2bf35edf9d/src/python/cview.py#L25-L38) search for starts up to [150 CpGs upstream by default](https://github.com/nloyfer/wgbs_tools/blob/6f24bed05ea3d5f0a2121a50e1abee2bf35edf9d/src/python/utils_wgbs.py#L38). With `--nanopore`, the search extends 100,000 CpGs upstream, enough to cover the longest CITLALI pattern (4,096 CpGs).
- When [`view -L` uses the index](https://github.com/nloyfer/wgbs_tools/blob/6f24bed05ea3d5f0a2121a50e1abee2bf35edf9d/src/python/cview.py#L82-L96), it [extends each BED interval upstream by 100 CpGs](https://github.com/nloyfer/wgbs_tools/blob/6f24bed05ea3d5f0a2121a50e1abee2bf35edf9d/src/cview/extend_blocks.sh#L3-L12), even with `--nanopore`.

For complete BED overlap results with long patterns, convert the intervals to CpG ordinals using the same reference and contig order. Scan every PAT row and intersect its span with the intervals on that contig. The half-open span is `[start, start + length(pattern))`, where `start` is column 2 and the length includes dots in column 3.

## CpG calls by fragment length

Use this optional summary to see how much final CpG evidence comes from short fragments. The ordinary fragment-length histogram describes mapped input fragments before duplicate grouping; this table describes CpG calls that survive counting. Length is the inferred physical fragment length, not either mate's read length or the BAM alignment span.

```bash
citlali export results/sample/mapping.citlali-fragments -r refs/meth \
  -e coverage,fragment-length-methylation -o results/sample-length-qc
```

The same [counting rules](#counting-rules), end settings, and duplicate policy apply to both outputs. Use `-e fragment-length-methylation` to write only the TSV and the usual run reports. Nothing is remapped, and the saved fragment file is unchanged.

The first version uses four fixed physical-length bins: below 100 bp, 100–149 bp, 150–299 bp, and 300 bp or more. A few fixed bins keep the table small and comparable across samples without another option. These are QC boundaries, not biological thresholds. For example, a 150 bp read can pass the far end of a fragment shorter than 150 bp; a different read length changes where that can happen, not how this table groups fragments.

| Column | Meaning |
| --- | --- |
| `fragment_length_bin` | `<100`, `100-149`, `150-299`, `>=300` (bp), or `unknown_length` |
| `contributing_complete_groups` | Duplicate groups with at least one methylated or unmethylated CpG call; with `--no-dedup`, each eligible fragment is a group. |
| `methylated_cpg_calls` | Number of final methylated CpG cytosine calls |
| `unmethylated_cpg_calls` | Number of final unmethylated CpG cytosine calls |
| `methylated_fraction` | Methylated calls divided by total calls in the row (0 to 1), or `.` if there are none |

`unknown_length` is for groups whose representative lacks a physical length. With `--no-dedup`, each accepted fragment supplies its own calls and is counted by its inferred length if known. Summing both count columns over all rows gives the same methylated and unmethylated totals as `coverage`. NoCall contributes to neither total.

## M-bias

The HTML report plots the methylation of CpG, CHG and CHH by position in the read. Use `--no-mbias` to omit the plots and the corresponding JSON data. This does not change methylation calls. Paired-end data have four charts; single-end data have the two R1 charts:

- **R1 and R2, 5′ end** count from the first base of the read.
- **R1 and R2, actual 3′ end** count back from the last base of the fragment, before the adapter. Only reads that reach this base are included.

The other mate starts at the actual 3′ end, but the two charts need not count the same reads. R2's 5′ chart can include observations even when R1 stops inside the fragment. R1's actual 3′ chart uses only R1 reads that reach the fragment end. Look for a stretch with a fairly steady methylation level further inside the same curve and compare the end with it. A sustained rise or fall near an end often points to library preparation bias. Before excluding bases, hover over the affected positions to check their methylated and total observation counts. The table below the charts shows percentages, including for positions omitted from the plotted lines because they have less than one quarter of the observations at the deepest position for that context and read end.

The charts count compatible cytosine observations with a confident saved correspondence, including [observations from tied placements that qualify](#tied-placements). With coordinate grouping, fragments whose [duplicate status is unresolved](bam.md#duplicate-marking) do not contribute. Among observations that qualify, overlapping mates and PCR copies can both contribute before end exclusions and molecule-site counting. The charts include observations whose own quality can support a call (currently Phred 9 or above). This applies only to the profiles: observations with lower quality can still support a molecule call when two mates agree.

Shading shows the end positions excluded from methylation counting. A base left out by `--trim` can appear in a chart only if it still has a usable saved correspondence. The report does not suggest trim lengths. See the [JSON fields](reports.md#mbias).

## Counting rules

A molecule gives at most one call per site: methylated, unmethylated or NoCall.

### PCR copies

Copies are grouped as in [BAM duplicate marking](bam.md#duplicate-marking). One representative fragment supplies the calls of the group, and it is the same fragment that the BAM leaves unmarked. A copy with a genomic source of MAPQ 20 or more is preferred, then the one with the greatest sum of base qualities, then the first in the input. Methylation calls are not used to rank copies. Qualities from different copies are never added together to reach a call.

With `--no-dedup`, each fragment supplies its qualifying observations separately even if another has identical ends. Two mates covering the same cytosine still supply a single call per fragment.

### Both mates at one position

Where R1 and R2 cover the same base of the fragment, their bases and qualities are combined into one call. Primer and adapter bases give no methylation evidence.

### End exclusions

`--trim` and `--ignore` count from the first base of each read. `--trim-3p` and `--ignore-3p` count back from the last base of each read, or from the last base before the adapter if the read runs into it. A read that ends inside a longer fragment is therefore also cut at its own 3′ end. With `--end-3p fragment`, they leave out only bases within that distance of a known fragment end. At each end, `ignore` starts just inside `trim`.

Each length applies to one read. If only one mate leaves out a position, the base of the other mate gives the call. See the [options and examples](../guide/run.md#read-ends-and-fragment-intervals).

### Confidence of the placement

A base counts only when its position in the reference is certain enough: **every close competitor must place it at the same reference coordinate**, on the same strand and with the same conversion. A competing fragment placement is close if it ties or if the truncated score margin is below 20 Phred, or below 30 Phred after a [limited search](placement.md#limits-of-the-search). If there is none, all bases of the source pass this coordinate test.

This rule is separate from the [MAPQ of the BAM record](bam.md#estimated-mapq), which describes a source as a whole. A source can have a high MAPQ although a close competitor moves a few of its bases, for example at a junction that can shift by three bases. Those bases do not count. In the other direction, the bases that all close competitors share can count although the MAPQ is low.

The source must also meet these conditions:

- The [support cap](bam.md#estimated-mapq) must be at least 20 before competition and the limited-search deduction. In the general search, the sum of the source’s piece scores must exceed the [validity floor](placement.md#searching-for-candidates) by at least 20 Phred after truncation. On the ungapped fast path, at least 20 aligned columns must remain after clipping. Mismatches count, and a merged overlap counts once.
- The source has no [unresolved competitor](placement.md#searching-for-candidates).
- If the fragment ties after a limited search, one piece of the source must cover the entire template part of at least one read.

Some bases are left out to be safe:

- Coordinates inside a competing alignment are known only if it cannot contain a gap. If it or the source could have one, they share either all bases of a piece, when the same bases are aligned between the same two ends, or none.
- One continuous interval is recorded for each aligned piece. If the shared bases of a piece form several, the longest one counts.
- If the [list of competitors](placement.md#limits-of-the-search) was full and close ones may have been left out, a source counts only if no close competitor that was kept changes any of its bases, and none that was left out could.

### Tied placements

Equally good placements are close competitors, so the [same rule](#confidence-of-the-placement) applies. A genomic source that ties has MAPQ 0 in the BAM. Another source of the same fragment can still contribute to cytosine counts and M-bias if no close competitor moves its bases. So can the part of a tied source that all close competitors share, such as a unique mate whose partner fits two copies nearby. The general search records these shared intervals even for a source with MAPQ 0, and the same support requirements apply. A tie settled by the [ungapped fast path](placement.md#searching-for-candidates) records no shared part and contributes no calls. Bases that differ between the placements never contribute.

The rule for each base is the same for single-end and paired reads, with coordinate grouping and with `--no-dedup`. Qualifying observations from either mate can contribute in CpG and non-CpG contexts. These rules do not change the BAM placement or PAT eligibility.

### When placement depends on cytosine conversion

A retained C can distinguish a reference C from a T in another copy of the sequence. After conversion to T, the same read may fit both copies. Counting only the reads that distinguish the copies would bias the estimate toward methylation. This can happen in any cytosine context, including CG, CHG and CHH.

For each genomic source, the winning alignment determines which read bases to change for the conversion check. Where a retained read C aligns to a reference C, CITLALI scores the read as if it had a T there. It makes all such changes together. For G-to-A comparison, it changes each retained read G aligned to a reference G into A. Each competitor is scored with the **same changes to the same read observations**, even when it aligns them to different reference bases. The reference and the original reads stay unchanged.

The [ungapped fast path](placement.md#searching-for-candidates) (Tier 1) rechecks competing starts scored during the original search. It applies its usual mismatch penalties and ungapped end clipping to the changed sequence. The changes preserve the winner’s score. If a rival ties or comes within the limited-search threshold (a truncated margin below 30 Phred), only arms that keep the same start, orientation and conversion can supply calls. For a merged overlap, Tier 1 treats the combined sequence as one arm.

The general search rescores only the alignments it retained. A competitor that gains ground and comes within the confidence threshold can restrict calls. A tie or a truncated margin below 20 Phred qualifies, or below 30 Phred after a [limited search](placement.md#limits-of-the-search). A base must pass the original confidence test and keep its coordinate, strand and conversion across the close alternatives after rescoring. For example, if only R2 moves between copies, the shared positions of R1 can still count. If no coordinates remain shared, the source gives no calls. Rescoring can never restore a base rejected by the original test. If a competitor ties or overtakes the winner after a limited search, one piece of the source must still cover the entire template part of at least one read. A truncated competitor list can also leave too little evidence to establish a shared interval.

Neither search looks for new placements during this check. For example, an alternate copy may appear only as part of a split alignment. The full copy can then escape the conversion check even if it would tie after conversion.

The same restrictions apply to CpG calls, all three contexts in the CX report, M-bias and calibration evidence. The [fragment file](fragment-artifact.md#placement-and-confidence) stores the surviving ranges for `export`. A source flagged for complete withholding contributes no calls, regardless of its stored coordinate support. The BAM alignment and MAPQ stay unchanged. [Duplicate marking](bam.md#duplicate-marking) uses the original shared coordinates and physical 5′ ends, even if the first raw base gives no call.

### Bases without a certain coordinate

A read base counts only if its reference coordinate is certain. CITLALI withholds bases, but still shows them in the BAM, in these cases among others:

- **Next to an insertion in a repeat:** the base would get another coordinate if the insertion moved to another [plausible position](placement.md#position-of-an-insertion). In a CG repeat, this can apply to all CpGs of the repeat.
- **Next to unassigned bases:** the end of the alignment could be left unassigned as well, because the evidence for aligning it is below 19 to 1. An insertion or deletion within that end counts against it with its gap cost. For example, seven high-quality matches between a one-base deletion and a soft clip are withheld. The same holds if the gap lies in a repeat next to these matches. Whether the end is certain is judged on the best alignment, not on the displayed position of an insertion.
- **At a junction with an equal shift:** the first bases of one source can fit the reference next to the other source equally well. The junction could then lie on either side of them.
- **Beyond a disrupted 3′ end:** see [below](#bases-beyond-a-disrupted-3-end).

The fragment file stores these decisions, so `export` uses the ones made during mapping. The checks in the last three points serve methylation counting alone, so DNA mode skips them. They do not affect the BAM or duplicate marking.

### Bases beyond a disrupted 3′ end

Late sequencing cycles can fail, so that the 3′ end of a read is mostly errors. A few bases of such an end can still fit the reference by chance. CITLALI looks for the last place where the read is well supported, and withholds the aligned bases after it when the evidence between that place and the 3′ end is poor.

For each mate, starting from its 5′ end within an aligned part of a source:

1. The **anchor** is the end of the last run of at least 8 consecutive bases that fit the reference, counting converted cytosines as a fit. A mismatch, an N, an insertion or a deletion ends a run.
2. The costs of all mismatches, insertions and deletions after the anchor are added up. A mismatch costs less when its base quality is low. Bases left unassigned at the 3′ end add the cost of a one-base gap, regardless of how many bases are unassigned.
3. If this sum is at least the cost of starting another genomic source, the aligned bases after the anchor are withheld.

A single mismatch or a short gap near the end is therefore not enough. The rule does not apply if the mate has no anchor in that part, or if the mate continues in another part after it. A base that the other mate also covers stays when it lies within the anchored part of that mate.

This can remove correct calls together with wrong ones. The BAM still shows the alignment.

### Inserted bases at a junction

In a chimeric fragment, bases inserted at the junction can match the neighboring reference by chance. If they were not converted, their cytosines look methylated. **CITLALI does not detect such inserts, so an unconverted insert can appear methylated** in the counts of CpG and non-CpG sites. It affects only bases that are aligned to the reference; inserted bases that are left unassigned give no calls.

### From base qualities to a call

Only bases that fit the methylated or the unmethylated state count. Each base with Phred quality `Q` has an integer weight `W_Q`.

```text
e_Q = 10^(-Q/10)

if 1 - e_Q <= e_Q / 3:
    W_Q = 0
else:
    W_Q = round(2^32 * ln((1-e_Q)/(e_Q/3)))
```

Q0 and Q1 have zero weight. Q2 through Q93 have positive weights. `M_Q` and `U_Q` are the numbers of methylated and unmethylated bases of quality `Q` for one molecule at one site, from both mates.

```text
T = sum_Q (M_Q - U_Q) * W_Q
```

| Result | Call |
| --- | --- |
| `T >= 12646269121` | Methylated |
| `T <= -12646269121` | Unmethylated |
| `abs(T) < 12646269121` or no informative base | NoCall |

The threshold is `round(2^32 * ln 19)`. It corresponds to a 95% posterior probability with equal priors and this simple model of sequencing errors. The calculation trusts the given qualities and does not correct for conversion efficiency.
