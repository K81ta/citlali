# Methylation Coverage

`run meth` and WGBS `export` write `methylation.cov.gz` when CpG coverage is selected. The workflow writes an empty coverage stream if no site has a methylated or unmethylated call.

Complete coordinate groups use the same representative as [BAM duplicate marking](bam.md#duplicate-marking). Export recomputes these groups from the stored evidence, including the range of possible cuts at each observed chimeric junction. When an exported artifact records grouping as `none`, each eligible fragment contributes independently.

A fragment with exactly one resolved endpoint can supply partial evidence, including when it spans more than one genomic source. Its BAM duplicate status stays unresolved. A complete group sharing the endpoint blocks this evidence. Otherwise, only positions shared by all candidates at that endpoint are eligible. The highest-ranked copy supplies the observations.

- When the reads overlap, a molecular position is identified by its measured fragment length, offset and orientation. Evidence can come from either mate.
- When the reads are separated, the read with the resolved endpoint identifies positions by read, offset and orientation. The other read can contribute if both reads have confident, disjoint alignments to the same genomic source. CITLALI uses these alignments to bound the shortest possible physical fragment. Even at that length the observation must clear the opposite end's exclusions and fall in the half nearest its own end. R1 takes the middle base of an odd-length fragment. The unknown length of the unread middle stays unset.

For a call from the read without a resolved endpoint, the nearer end and distance identify the physical position. This prevents two copies read to different lengths from contributing the same position through opposite reads. An existing observation from a resolved end or an overlapping fragment takes precedence if the lengths could match. Distinct confirmed endpoints on the same side identify separate groups. Positions near an uncertain midpoint can be lost.

A mismatch elsewhere in the template does not suppress an agreed site. At a shared position, the reference cytosine, strand and direction of methylation support must agree. If candidates that lost opposite ends describe the same position in overlapping fragments, the strongest individual support contributes at most once. A conflict withholds that site. Copies never pool their base qualities to pass the calling threshold. This conservative rule can undercount distinct molecules with indistinguishable partial observations.

Quantification uses finalized cytosine correspondences. The confidence check normally requires MAPQ of at least 20 at the fragment level for a single source or for the relevant component of a multi-source fragment. A shared interval supported by nearby retained competitors can also contribute when the selected component has sufficient aligned and seed-supported positions and no flagged unresolved competitor.

At an observed WGBS junction, a non-genomic insert can match a neighboring reference sequence. CITLALI checks each flank for a run of retained non-CpG cytosines concentrated at the junction. It uses the strand-specific conversion and the two reads' joint evidence at each physical position. It ignores primer and technical bases, requires local likelihood odds of at least 19 to 1 between retained and converted states, and stops at a gap, an uncertain correspondence or an incompatible substitution.

The mapper withholds a correspondence if the run extends farther into the flank and remains unusual after leaving out the tested cytosine. For CpGs it uses only non-CpG evidence, discounting one retained observation. The cutoff is a conditional tail probability below 0.01 under random ordering of the observed retention states on that flank. This heuristic can withhold genuine calls where non-CpG methylation clusters near a junction. A converted insert can also be indistinguishable from a longer genomic flank. The representative BAM alignment stays visible. The saved fragment records which correspondences were retained, so exporting an existing artifact uses the mapping decision made when it was created.

When distinct placements tie, BAM records keep MAPQ 0. Coordinate grouping can still use partial evidence when exactly one endpoint remains identifiable. Each contributing source must have the same span, strand, chemistry and raw observations in every retained best placement. Its quality against competitors that change that source must reach 20. If the search reached its anchor limit or left occurrences unlocated, the source must also cover the entire continuous template interval of at least one read. A tie between genomic copies of the contributing source always excludes it.

## Six-column layout

| Column | Meaning |
| --- | --- |
| 1 | Chromosome |
| 2 | 1-based start |
| 3 | 1-based end |
| 4 | Methylation percentage |
| 5 | Methylated molecule count |
| 6 | Unmethylated molecule count |

Each row represents one canonical cytosine coordinate, so start equals end. Both coordinates are 1-based inclusive, matching default Bismark coverage. C2T calls use the canonical C position and G2A calls use the canonical G position. Complementary cytosines in a CpG remain at adjacent separate positions. The same canonical cytosine accumulates calls from both fragment placement directions.

Counts reflect at most one call per molecular observation per site after grouping. R1 and R2 bases at the same physical position contribute their base and quality evidence jointly. Primer and technical observations supply no methylation-state evidence. At each named end the additional `ignore` interval starts just inside its `trim` interval. The union of all four end intervals excludes methylation evidence from either mate at the same fragment positions. A read-through 3′ end is anchored at the last template base, not the adapter or the last sequenced cycle. At an ordinary 3′ end inside the fragment, the other mate is excluded only where it covers the same interval. See [end options and examples](../guide/run.md).

A row is emitted when it has one or more Methylated or Unmethylated molecular calls. NoCall contributes zero to M/U counts and to the percentage denominator. The core output applies no minimum-depth filter.

Coverage contains CpG calls. The [JSON report](reports.md#methylation_details) includes counts for CG, CHG, CHH, and unresolved sequence contexts.

## Optional strand-merged coverage

By default the two cytosines of a CpG have separate rows. Select `merged-coverage`
in `--emit` on `run meth` or `export` to write `methylation.merged_CpG.cov.gz`,
which has one row per covered CpG. Add `coverage` to the selection to keep the
separate rows as well.

The six columns are the same, but start is the C and end is the G of the CpG on
the forward strand. The counts are summed over both strands and the percentage is
recalculated from the sums. This matches the file from Bismark's
`coverage2cytosine --merge_CpGs`, except that Bismark leaves out a CpG that ends a
contig. Merging assumes that both strands
have the same methylation. Keep the strands separate to study hemimethylation or
to look for a C/T variant, which affects only one strand.

## Optional M-bias report

When WGBS is quantified, the report compares two rates in the offline HTML report by physical mate, raw 1-based sequencing cycle, sequence context, and conversion chemistry. Use `--no-mbias` to omit this section. The before-exclusion rate uses confidently placed, interpretable raw observations; its depth is raw M + U. The final-support rate uses one representative observation for each final M or U molecule-site call; its depth is molecular M + U. Overlaps can therefore count twice before exclusions but only once in final support.

The table shows the configured end lengths. Correspondences removed during mapping cannot be recreated by the report. The report does not infer trim lengths, remap reads, or change methylation calls. See [the JSON fields and attribution rule](reports.md#mbias).

## Integer calling rule

For Phred value `Q`, the caller computes weight `W_Q`.

```text
e_Q = 10^(-Q/10)

if 1 - e_Q <= e_Q / 3:
    W_Q = 0
else:
    W_Q = round(2^32 * ln((1-e_Q)/(e_Q/3)))
```

Q0 and Q1 have zero weight. Q2 through Q93 have positive integer weights. The caller sums the signed weights for one molecular observation at one site.

```text
T = sum_Q (M_Q - U_Q) * W_Q
```

For complete coordinate groups, `M_Q` and `U_Q` count raw observations from the selected representative fragment, including evidence from both reads at a shared position. Export uses the saved grouping policy.

| Result | Call |
| --- | --- |
| `T >= 12646269121` | Methylated |
| `T <= -12646269121` | Unmethylated |
| `abs(T) < 12646269121` or no informative non-primer observation | NoCall |

Only bases consistent with the selected conversion's methylated or unmethylated state enter M and U counts. The threshold is round(Q32 ln 19), corresponding to 95% posterior probability under equal priors and the simplified sequencing-error model. The calculation assumes the given Phred qualities and applies no conversion-efficiency correction.


## Optional molecular CpG patterns

Select `pat` in `--emit` on `run meth` or `export` to write
`methylation.pat.gz` and its Tabix CSI index. The file follows the
[wgbstools PAT layout](https://github.com/nloyfer/wgbs_tools/blob/6f24bed05ea3d5f0a2121a50e1abee2bf35edf9d/docs/pat_format.md):
contig, 1-based global CpG ordinal, pattern, and independent molecule count.
Ordinals enumerate canonical CG dinucleotides in prepared-reference contig
order and forward coordinate order. They are not base-pair coordinates.
The index uses the starting CpG ordinal, as in wgbstools indexing. Methylation-prepared references reuse the [optional CpG rank table](reference-artifact.md#optional-cpg-rank-component); references without one produce the same PAT and CSI output.

The selected representative of a coordinate-resolved group contributes once.
When molecule grouping is disabled, each confidently placed fragment contributes
once. A pattern must come from one genomic source on one contig. Split-source
and partial-end groups may contribute to site coverage where allowed, but
are omitted from PAT because a single independent contiguous pattern is not
established. Evidence for the same physical observation from both mates is
already combined. CpG calls on opposite strands share a single ordinal;
discordant callable states are unknown. The symbols are `C` (methylated),
`T` (unmethylated), and `.` (unknown, unobserved, or excluded). Patterns span the first and last confidently positioned CpGs of the fragment,
including known end exclusions as dots. Unobserved interior CpGs are also
dots. No pattern is written without an informative call.
A span over 4,096 CpGs is omitted rather than truncated or split and counted
again. The report records these omissions. These optional files do not
change Bismark-compatible coverage or the saved fragment format.

### Using PAT with wgbstools

Use the same FASTA as for `citlali prepare`. A dictionary from a different
assembly or one that drops or reorders contigs changes the meaning of a
global CpG ordinal. The wgbstools initializer filters contig names outside
its supported naming convention. Confirm that the
registered CpG dictionary matches before conversion. Initializing a reference
sets the default in wgbstools; the commands below also select it explicitly.

```bash
wgbstools init_genome my_reference --fasta_path /path/to/reference.fa --no_sort
wgbstools view --genome my_reference methylation.pat.gz
wgbstools pat2beta --genome my_reference methylation.pat.gz
```

See [wgbstools' reference setup](https://github.com/nloyfer/wgbs_tools/blob/master/docs/init_genome_ref_wgbs.md).
PAT preserves contiguous molecule patterns. The optional
[beta format](https://github.com/nloyfer/wgbs_tools/blob/master/docs/beta_format.md)
contains per-site methylated and covered counts rather than patterns.

## Optional stranded cytosine table

For WGBS, select `cytosines` in `--emit` on `run meth` or
`export`. It adds `methylation.cytosines.tsv.gz` without changing the
default six-column CpG-only `methylation.cov.gz`.

The tab-separated header is `contig position strand context methylated unmethylated depth percent`.
Each row represents one callable cytosine: its 1-based reference coordinate
is a C on the forward strand (`+`) or the complementary G on the reverse
strand (`-`). The two strands are not merged. Context is `CG`, `CHG` or
`CHH`; ambiguous contexts and sites with no methylated or unmethylated call
are omitted. Counts are molecular calls after grouping and exclusions.
Depth is methylated plus unmethylated calls, and percent is the methylated
percentage rounded to six decimal places. Summing counts and callable
rows by context reproduces the corresponding report counts.

## Optional genome-wide CpG report

For WGBS, select `cpg-report` in `--emit` on `run meth` or `export` to write
`methylation.CpG_report.txt.gz`. It uses the layout of Bismark's
`coverage2cytosine` report, which tools such as bsseq read directly. The file has no header.

| Column | Meaning |
| --- | --- |
| 1 | Chromosome |
| 2 | 1-based position |
| 3 | Strand of the cytosine |
| 4 | Methylated molecule count |
| 5 | Unmethylated molecule count |
| 6 | Context, always `CG` |
| 7 | Trinucleotide on that strand, such as `CGT` |

The report lists both cytosines of every CpG in the prepared reference, in
reference order. Uncovered cytosines have zero counts. As in Bismark, a cytosine
whose trinucleotide would cross a contig end is omitted, and so are both
cytosines of a CpG that ends a contig. The counts equal those in
`methylation.cov.gz`. A human genome gives nearly 60 million rows, so the file is
not written by default.
